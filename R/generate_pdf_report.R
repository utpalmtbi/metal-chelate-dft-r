#!/usr/bin/env Rscript
# ==============================================================================
# generate_pdf_report.R
# Generalized base-R PDF report generator + output bundler for ORCA DFT results.
# Reads dft_master_summary.csv & ORCA job folders, copies all referenced outputs
# into output_view_folder/, and generates a multi-page publication/beginner PDF.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- grep(paste0("^", flag, "="), args, value = TRUE)
  if (length(hit) > 0) sub(paste0("^", flag, "="), "", hit[1]) else default
}

results_dir <- get_arg("--dir", "./dft_results")
out_dir     <- get_arg("--outdir", "./output_view_folder")
prepped_dir <- get_arg("--prepped", "./prepped2")
pdf_name    <- get_arg("--pdf", "dft_publication_report.pdf")

csv_path <- file.path(results_dir, "dft_master_summary.csv")
txt_path <- file.path(results_dir, "dft_scientific_report.txt")

if (!file.exists(csv_path)) stop("Missing dft_master_summary.csv in: ", results_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(csv_path, stringsAsFactors = FALSE)
if (nrow(df) == 0) stop("dft_master_summary.csv is empty.")

# --- 1. Copy All Referenced Output Files into out_dir -------------------------
copy_if_exists <- function(src, dest_name = basename(src)) {
  if (file.exists(src)) {
    file.copy(src, file.path(out_dir, dest_name), overwrite = TRUE)
    return(dest_name)
  }
  NULL
}

copied_files <- character(0)
copied_files <- c(copied_files, copy_if_exists(csv_path))
copied_files <- c(copied_files, copy_if_exists(txt_path))
if (dir.exists(prepped_dir)) {
  copied_files <- c(copied_files, copy_if_exists(file.path(prepped_dir, "qc_precheck_summary.csv")))
  copied_files <- c(copied_files, copy_if_exists(file.path(prepped_dir, "qc_precheck_report.txt")))
}

transition_metals <- c("Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ru","Rh","Pd","Pt","Ir")

parse_metal_info <- function(tag) {
  xyz_f <- file.path(results_dir, tag, "01_opt_freq", "job.xyz")
  sp_f  <- file.path(results_dir, tag, "02_sp_props", "job.out")
  opt_f <- file.path(results_dir, tag, "01_opt_freq", "job.out")

  coord_str <- "No transition metal / XYZ unavailable"
  if (file.exists(xyz_f)) {
    lines <- readLines(xyz_f, warn = FALSE)
    n_at <- suppressWarnings(as.integer(trimws(lines[1])))
    if (!is.na(n_at) && length(lines) >= 2 + n_at) {
      parts <- strsplit(trimws(lines[3:(2 + n_at)]), "\\s+")
      els <- vapply(parts, `[`, character(1), 1)
      coords <- cbind(
        as.numeric(vapply(parts, `[`, character(1), 2)),
        as.numeric(vapply(parts, `[`, character(1), 3)),
        as.numeric(vapply(parts, `[`, character(1), 4))
      )
      m_idx <- which(els %in% transition_metals)
      if (length(m_idx) > 0) {
        dmat <- as.matrix(dist(coords))
        m_i <- m_idx[1]
        dists <- dmat[m_i, ]
        ligs <- which(dists <= 2.55 & els != "H" & seq_len(n_at) != m_i)
        ligs <- ligs[order(dists[ligs])]
        coord_str <- sprintf("%s(#%d) CN=%d: %s", els[m_i], m_i, length(ligs),
                             paste(sprintf("%s(#%d)=%.3fA", els[ligs], ligs, dists[ligs]), collapse = ", "))
      }
    }
  }

  spin_str <- "N/A"
  out_use <- if (file.exists(sp_f)) sp_f else opt_f
  if (file.exists(out_use)) {
    otxt <- readLines(out_use, warn = FALSE)
    m_hdr <- grep("MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS", otxt)
    if (length(m_hdr) > 0) {
      blk <- otxt[(tail(m_hdr, 1) + 2):min(length(otxt), tail(m_hdr, 1) + 120)]
      blk <- blk[seq_len(which(trimws(blk) == "")[1] - 1)]
      tm_lns <- blk[grepl(paste0("\\b(", paste(transition_metals, collapse = "|"), ")\\b"), blk)]
      if (length(tm_lns) > 0) {
        toks <- strsplit(trimws(tm_lns[1]), "\\s+")[[1]]
        if (length(toks) >= 4) spin_str <- sprintf("q=%.3f, spin=%.3f", as.numeric(toks[3]), as.numeric(toks[4]))
      }
    }
  }
  list(coord = coord_str, mulliken = spin_str)
}

metal_details <- list()
for (i in seq_len(nrow(df))) {
  tag <- sprintf("%s_chg%d_mult%d", df$molecule[i], df$charge[i], df$multiplicity[i])
  copied_files <- c(copied_files,
                    copy_if_exists(file.path(results_dir, tag, "01_opt_freq", "job.xyz"), paste0(tag, "_opt_final.xyz")),
                    copy_if_exists(file.path(results_dir, tag, "01_opt_freq", "job_trj.xyz"), paste0(tag, "_opt_trj.xyz")))
  metal_details[[tag]] <- parse_metal_info(tag)
}

# Extract method line from txt report if available
method_line <- "ORCA 6 DFT Pipeline (Opt+Freq -> Triple-Zeta SP -> TD-DFT)"
if (file.exists(txt_path)) {
  tlines <- readLines(txt_path, warn = FALSE)
  mh <- grep("^Method:", tlines, value = TRUE)
  if (length(mh) > 0) method_line <- mh[1]
}

# --- 2. Build Multi-Page PDF Report -------------------------------------------
pdf_path <- file.path(out_dir, pdf_name)
pdf(pdf_path, width = 11, height = 8.5, onefile = TRUE)

draw_header <- function(title, subtitle) {
  par(mar = c(0.4, 0.5, 0.4, 0.5))
  plot.new()
  plot.window(xlim = c(0, 100), ylim = c(0, 100))
  rect(0, 88, 100, 100, col = "#0f172a", border = NA)
  text(2.5, 95.5, title, adj = 0, col = "#ffffff", cex = 1.35, font = 2)
  text(2.5, 91.0, subtitle, adj = 0, col = "#cbd5e1", cex = 0.85)
}

draw_table <- function(x0, y_top, col_widths, headers, rows, row_h = 3.6, cex_txt = 0.72) {
  x_pos <- c(x0, x0 + cumsum(col_widths))
  # Header
  rect(x0, y_top - row_h, tail(x_pos, 1), y_top, col = "#e2e8f0", border = "#94a3b8")
  for (c_i in seq_along(headers)) {
    text(x_pos[c_i] + 0.8, y_top - row_h / 2, headers[c_i], adj = 0, cex = cex_txt, font = 2, col = "#0f172a")
  }
  # Rows
  for (r_i in seq_along(rows)) {
    yt <- y_top - r_i * row_h
    yb <- yt - row_h
    bg <- if (r_i %% 2 == 0) "#f8fafc" else "#ffffff"
    rect(x0, yb, tail(x_pos, 1), yt, col = bg, border = "#cbd5e1")
    for (c_i in seq_along(rows[[r_i]])) {
      text(x_pos[c_i] + 0.8, (yt + yb) / 2, rows[[r_i]][c_i], adj = 0, cex = cex_txt, col = "#1e293b")
    }
  }
  y_top - (length(rows) + 1) * row_h
}

# === PAGE 1: Executive Summary & Beginner's Guide =============================
draw_header("ORCA DFT Scientific Report & Beginner's Guide", method_line)
text(2.5, 84, sprintf("Generated: %s | Molecules evaluated: %s",
                      format(Sys.time(), "%Y-%m-%d %H:%M"),
                      paste(unique(df$molecule), collapse = ", ")),
     adj = 0, cex = 0.85, col = "#475569")

# Ground state summary per molecule
y_cur <- 79
rect(2.5, y_cur - 13, 97.5, y_cur, col = "#f0fdf4", border = "#16a34a", lwd = 1.5)
text(4, y_cur - 2.8, "Executive Summary (Lowest Gibbs Free Energy Ground State per Molecule)",
     adj = 0, cex = 0.95, font = 2, col = "#15803d")
y_line <- y_cur - 6.2
for (m in unique(df$molecule)) {
  sub_df <- df[df$molecule == m & !is.na(df$G_final_Eh), ]
  if (nrow(sub_df) > 0) {
    best <- sub_df[which.min(sub_df$G_final_Eh), ]
    msg <- sprintf("- %s (Chg=%d): Ground state = Mult %d (G_final = %.6f Eh, Imag Freq = %s, <S^2> = %.4f, Gap = %.3f eV, UV-Vis = %.1f nm)",
                   best$molecule, best$charge, best$multiplicity, best$G_final_Eh,
                   best$n_imag_freq, best$S2_calc, best$Gap_eV, best$TDDFT_lambda_max_nm)
  } else {
    msg <- sprintf("- %s: No completed TZVP G_final found yet.", m)
  }
  text(4, y_line, msg, adj = 0, cex = 0.78, col = "#1e293b")
  y_line <- y_line - 3.2
}

text(2.5, 61.5, "Beginner's Guide: How to Read Every Metric", adj = 0, cex = 1.05, font = 2, col = "#0f172a")
glossary_rows <- list(
  c("multiplicity (2S+1)", "Unpaired electrons + 1 (e.g., 2=Doublet/1 e-, 4=Quartet/3 e-, 6=Sextet/5 e-).", "Compare all plausible spin states; lowest G wins."),
  c("opt_ok & n_imag_freq", "Whether geometry optimization converged & count of negative frequencies.", "opt_ok = TRUE and n_imag_freq = 0 (true minimum)."),
  c("E_SVP / E_TZVP (Eh)", "Electronic energy in Hartrees (1 Eh = 627.509 kcal/mol). Lower = more stable.", "Use relative differences (Delta_G), not raw Eh."),
  c("G_final & Delta_G", "G_final = E_TZVP + G_corr_SVP; Delta_G = energy above ground state (kcal/mol).", "Delta_G = 0.00 is the most stable spin state."),
  c("<S^2> vs Ideal S(S+1)", "Spin purity check (Ideal: M=2 -> 0.75, M=3 -> 2.00, M=4 -> 3.75, M=6 -> 8.75).", "Within ~10% of ideal indicates clean spin state."),
  c("HOMO / LUMO / Gap", "Highest occupied & lowest empty orbital (eV). Gap = LUMO - HOMO.", "Larger gap = higher kinetic stability."),
  c("Hardness / Electrophil.", "eta = Gap/2 (resistance to charge change); omega = mu^2/(2*eta) (e- acceptance).", "Used for reactivity & ligand-binding trends."),
  c("TD-DFT lambda_max / f", "Strongest UV-Vis absorption wavelength (nm) and oscillator strength (f).", "Compare directly with experimental UV-Vis.")
)
draw_table(2.5, 59, c(22, 46, 27), c("Metric", "What It Means", "Target / Interpretation"), glossary_rows, row_h = 4.6, cex_txt = 0.72)

# === PAGE 2: Energetics, Thermodynamics & Relative Stability Plot =============
draw_header("Energetics, Thermodynamics & Spin-State Stability", method_line)
text(2.5, 83, "Complete Energy & Frequency Summary (1 Hartree = 627.509 kcal/mol)", adj = 0, cex = 1.0, font = 2, col = "#0f172a")

e_rows <- lapply(seq_len(nrow(df)), function(i) {
  r <- df[i, ]
  c(sprintf("%s (C=%d, M=%d)", r$molecule, r$charge, r$multiplicity),
    as.character(r$opt_ok),
    sprintf("%s (%.1f)", r$n_imag_freq, r$min_freq_cm1),
    sprintf("%.6f", r$E_SVP_Eh),
    sprintf("%.6f", r$E_TZVP_Eh),
    sprintf("%.6f", r$G_final_Eh),
    sprintf("%.2f", r$Delta_G_kcal))
})
y_after <- draw_table(2.5, 80, c(20, 8, 13, 14, 14, 14, 12),
                      c("System", "OptOK", "Imag (min)", "E_SVP (Eh)", "E_TZVP (Eh)", "G_final (Eh)", "Delta_G (kcal)"),
                      e_rows, row_h = 4.0, cex_txt = 0.70)

# Plot Delta G bar chart in lower half of Page 2
par(fig = c(0.08, 0.92, 0.08, 0.48), new = TRUE, mar = c(4, 5, 3, 1))
dg_vals <- ifelse(is.na(df$Delta_G_kcal), 0, df$Delta_G_kcal)
lbls <- sprintf("%s\n(M=%d)", df$molecule, df$multiplicity)
cols <- ifelse(dg_vals == 0, "#16a34a", "#2563eb")
bp <- barplot(dg_vals, names.arg = lbls, col = cols, border = NA,
              ylab = expression(Delta*G ~ "(kcal/mol)"),
              main = "Relative Gibbs Free Energy (Lower = More Stable; 0.00 = Ground State)",
              ylim = c(0, max(dg_vals, 1) * 1.25), cex.names = 0.85, cex.main = 0.95)
text(bp, dg_vals + max(dg_vals, 1) * 0.05, labels = sprintf("%.2f kcal/mol", dg_vals), cex = 0.8, font = 2)
par(fig = c(0, 1, 0, 1))

# === PAGE 3: Electronic Structure, Metal Coordination & Frontier Orbitals =======
draw_header("Electronic Structure, Metal Coordination & UV-Vis", method_line)
text(2.5, 83, "Spin Purity, Frontier Orbitals, Reactivity & TD-DFT", adj = 0, cex = 1.0, font = 2, col = "#0f172a")

p_rows <- lapply(seq_len(nrow(df)), function(i) {
  r <- df[i, ]
  c(sprintf("%s (M=%d)", r$molecule, r$multiplicity),
    sprintf("%.4f (%.2f)", r$S2_calc, r$S2_ideal),
    sprintf("%.3f / %.3f", r$HOMO_eV, r$LUMO_eV),
    sprintf("%.3f", r$Gap_eV),
    sprintf("%.3f / %.3f", r$Hardness_eV, r$Electrophil_eV),
    sprintf("%.1f nm (f=%.4f)", r$TDDFT_lambda_max_nm, r$TDDFT_f_max))
})
y_after3 <- draw_table(2.5, 80, c(16, 16, 18, 10, 16, 19),
                       c("System", "<S^2> (Ideal)", "HOMO / LUMO (eV)", "Gap (eV)", "eta / omega (eV)", "UV-Vis (lambda_max)"),
                       p_rows, row_h = 4.0, cex_txt = 0.70)

text(2.5, y_after3 - 3, "Metal Coordination Geometry & Mulliken Spin/Charge", adj = 0, cex = 1.0, font = 2, col = "#0f172a")
m_rows <- lapply(seq_len(nrow(df)), function(i) {
  r <- df[i, ]
  tag <- sprintf("%s_chg%d_mult%d", r$molecule, r$charge, r$multiplicity)
  md <- metal_details[[tag]]
  c(sprintf("%s (M=%d)", r$molecule, r$multiplicity), md$mulliken, md$coord)
})
draw_table(2.5, y_after3 - 5.5, c(16, 22, 57), c("System", "Metal Mulliken", "Coordination Bonds (<= 2.55 A)"),
           m_rows, row_h = 4.5, cex_txt = 0.68)

# HOMO-LUMO diagram at bottom of Page 3
if (any(!is.na(df$HOMO_eV))) {
  par(fig = c(0.10, 0.90, 0.06, 0.38), new = TRUE, mar = c(3, 5, 2.5, 1))
  yr <- range(c(df$HOMO_eV, df$LUMO_eV), na.rm = TRUE)
  plot(NA, xlim = c(0.5, nrow(df) + 0.5), ylim = c(yr[1] - 0.8, yr[2] + 0.8),
       xaxt = "n", xlab = "", ylab = "Energy (eV)", main = "Frontier Molecular Orbital (HOMO-LUMO) Levels", cex.main = 0.95)
  axis(1, at = seq_len(nrow(df)), labels = sprintf("%s (M=%d)", df$molecule, df$multiplicity), cex.axis = 0.85)
  for (i in seq_len(nrow(df))) {
    segments(i - 0.25, df$HOMO_eV[i], i + 0.25, df$HOMO_eV[i], col = "#2563eb", lwd = 4)
    segments(i - 0.25, df$LUMO_eV[i], i + 0.25, df$LUMO_eV[i], col = "#dc2626", lwd = 4)
    arrows(i, df$HOMO_eV[i], i, df$LUMO_eV[i], code = 3, length = 0.08, col = "#475569", lty = 2)
    text(i + 0.28, (df$HOMO_eV[i] + df$LUMO_eV[i]) / 2, sprintf("%.2f eV", df$Gap_eV[i]), adj = 0, cex = 0.78, font = 2)
  }
  legend("topright", legend = c("LUMO", "HOMO"), col = c("#dc2626", "#2563eb"), lwd = 4, bty = "n", cex = 0.8)
  par(fig = c(0, 1, 0, 1))
}

# === PAGE 4: Attached Files Manifest & Scientific Checklist ===================
draw_header("Bundled Output Files & Scientific Checklist", method_line)
text(2.5, 83, sprintf("All files bundled in: %s", basename(normalizePath(out_dir))), adj = 0, cex = 1.0, font = 2, col = "#0f172a")

all_out_files <- sort(list.files(out_dir))
f_rows <- lapply(all_out_files, function(fn) {
  desc <- if (grepl("\\.pdf$", fn)) "This publication-ready summary & beginner guide PDF"
  else if (grepl("master_summary\\.csv$", fn)) "Master CSV table of all DFT energies, orbitals & TD-DFT"
  else if (grepl("scientific_report\\.txt$", fn)) "Plain-text summary of Steps 2-5"
  else if (grepl("qc_precheck", fn)) "Step 1 pre-DFT structure & charge QC report"
  else if (grepl("_final_3d\\.gif$", fn)) "360-deg rotating animation of final optimized 3D structure"
  else if (grepl("_opt_movie\\.gif$", fn)) "Step-by-step geometry optimization trajectory movie"
  else if (grepl("_interactions\\.gif$", fn)) "360-deg view highlighting metal-ligand & H-bond contacts"
  else if (grepl("_interactions_summary\\.txt$", fn)) "Exact metal-ligand & H-bond distance table (Angstroms)"
  else if (grepl("_opt_final\\.xyz$", fn)) "Final optimized 3D coordinates (open in GaussView/Avogadro)"
  else if (grepl("_opt_trj\\.xyz$", fn)) "Full optimization trajectory coordinates (open in Avogadro/VMD)"
  else "Supporting output file"
  c(fn, desc)
})
draw_table(2.5, 80, c(40, 55), c("File Name", "Description"), f_rows, row_h = 3.5, cex_txt = 0.68)

dev.off()
cat("Generated PDF report:", pdf_path, "\n")
cat("Bundled", length(all_out_files), "files in:", normalizePath(out_dir), "\n")
