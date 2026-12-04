#!/usr/bin/env Rscript
# ==============================================================================
# run_orca_pipeline.R
# Steps 2-5: Spin-State Screening, Opt+Freq, Triple-Zeta SP, & Properties/TD-DFT
# General-purpose ORCA 6 automation in R for organic & transition-metal systems
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- grep(paste0("^", flag, "="), args, value = TRUE)
  if (length(hit) > 0) sub(paste0("^", flag, "="), "", hit[1]) else default
}
has_flag <- function(flag) any(args == flag)

input_dir <- get_arg("--dir", "./prepped2")
out_dir   <- get_arg("--outdir", "./dft_results")
charge    <- as.integer(get_arg("--charge", "0"))
mults_arg <- get_arg("--mults", NULL)
func      <- get_arg("--func", "B3LYP")
disp      <- get_arg("--disp", "D3BJ")
opt_basis <- get_arg("--opt_basis", "def2-SVP")
sp_basis  <- get_arg("--sp_basis", "def2-TZVP")
solvent   <- get_arg("--solvent", "none")
nprocs    <- as.integer(get_arg("--nprocs", "8"))
maxcore   <- as.integer(get_arg("--maxcore", "2000"))
run_tddft <- !has_flag("--no-tddft")
nroots    <- as.integer(get_arg("--nroots", "20"))
dry_run   <- has_flag("--dry-run")
resume    <- has_flag("--resume")

if (!dir.exists(input_dir)) stop("Input directory does not exist: ", input_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

orca_bin <- Sys.which("orca")
if (!dry_run && orca_bin == "") {
  stop("ORCA binary not found on PATH. Run: conda activate dft_env")
}

# --- Atomic Numbers for Electron Parity Check ---------------------------------
atomic_numbers <- c(
  H=1, He=2, Li=3, Be=4, B=5, C=6, N=7, O=8, F=9, Ne=10,
  Na=11, Mg=12, Al=13, Si=14, P=15, S=16, Cl=17, Ar=18,
  K=19, Ca=20, Sc=21, Ti=22, V=23, Cr=24, Mn=25, Fe=26, Co=27, Ni=28, Cu=29, Zn=30,
  Ga=31, Ge=32, As=33, Se=34, Br=35, Kr=36,
  Rb=37, Sr=38, Y=39, Zr=40, Nb=41, Mo=42, Tc=43, Ru=44, Rh=45, Pd=46, Ag=47, Cd=48,
  In=49, Sn=50, Sb=51, Te=52, I=53, Xe=54,
  Cs=55, Ba=56, La=57, Hf=72, Ta=73, W=74, Re=75, Os=76, Ir=77, Pt=78, Au=79, Hg=80
)
transition_metals <- c(
  "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
  "Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
  "La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg"
)

# --- Helper Functions ---------------------------------------------------------
read_xyz_info <- function(xyz_path) {
  lines <- readLines(xyz_path, warn = FALSE)
  n_atoms <- as.integer(trimws(lines[1]))
  coord_lines <- trimws(lines[3:(2 + n_atoms)])
  parts <- strsplit(coord_lines, "\\s+")
  elems <- vapply(parts, `[`, character(1), 1)
  list(n_atoms = n_atoms, elements = elems, coord_lines = coord_lines)
}

select_input_xyzs <- function(dir_path) {
  # Top-level .xyz only (ignores subdirectories like fault_do_not_use or *_xtb_tmp)
  all_xyz <- list.files(dir_path, pattern = "\\.xyz$", full.names = TRUE, recursive = FALSE)
  if (length(all_xyz) == 0) return(character(0))

  bnames <- basename(all_xyz)
  # If both <stem>_xtbopt.xyz and <stem>_init.xyz exist, prefer _xtbopt.xyz
  xtb_stems <- sub("_xtbopt\\.xyz$", "", bnames[grepl("_xtbopt\\.xyz$", bnames)])
  keep <- !(grepl("_init\\.xyz$", bnames) & sub("_init\\.xyz$", "", bnames) %in% xtb_stems)
  sort(all_xyz[keep])
}

determine_multiplicities <- function(elems, charge, mults_arg) {
  z_vals <- atomic_numbers[elems]
  if (any(is.na(z_vals))) stop("Unknown element in XYZ: ", paste(elems[is.na(z_vals)], collapse = ", "))
  n_elec <- sum(z_vals) - charge
  is_even <- (n_elec %% 2 == 0)

  if (!is.null(mults_arg)) {
    m <- as.integer(strsplit(mults_arg, ",")[[1]])
    valid <- if (is_even) (m %% 2 == 1) else (m %% 2 == 0)
    if (any(!valid)) {
      stop(sprintf("Invalid multiplicity for %d electrons (charge=%d): %s",
                   n_elec, charge, paste(m[!valid], collapse = ",")))
    }
    return(m)
  }

  has_tm <- any(elems %in% transition_metals)
  if (!has_tm) {
    return(if (is_even) 1L else 2L)
  } else {
    return(if (is_even) c(1L, 3L, 5L) else c(2L, 4L, 6L))
  }
}

build_route <- function(keywords) {
  disp_kw <- if (tolower(disp) == "none") "" else disp
  solv_kw <- if (tolower(solvent) == "none") "" else sprintf("CPCM(%s)", solvent)
  paste(c("!", func, disp_kw, keywords, solv_kw), collapse = " ") |>
    gsub("\\s+", " ", x = _) |> trimws()
}

write_orca_inp <- function(inp_path, route_line, nprocs, maxcore, charge, mult,
                           xyz_file_or_coords, extra_blocks = NULL) {
  lines <- c(
    route_line,
    sprintf("%%pal nprocs %d end", nprocs),
    sprintf("%%maxcore %d", maxcore)
  )
  if (!is.null(extra_blocks)) lines <- c(lines, extra_blocks)
  if (length(xyz_file_or_coords) == 1 && grepl("\\.xyz$", xyz_file_or_coords, ignore.case = TRUE)) {
    lines <- c(lines, sprintf("* xyzfile %d %d %s", charge, mult, xyz_file_or_coords))
  } else {
    lines <- c(lines, sprintf("* xyz %d %d", charge, mult), xyz_file_or_coords, "*")
  }
  writeLines(lines, inp_path)
}

run_orca_job <- function(workdir, inp_name = "job.inp", out_name = "job.out") {
  old_wd <- getwd()
  setwd(workdir)
  on.exit(setwd(old_wd), add = TRUE)
  rc <- system2(orca_bin, args = shQuote(inp_name), stdout = out_name, stderr = "job.err")
  rc
}

# --- ORCA Output Parsers ------------------------------------------------------
parse_orca_out <- function(out_path) {
  if (!file.exists(out_path)) return(list(terminated = FALSE))
  txt <- readLines(out_path, warn = FALSE)

  terminated <- any(grepl("ORCA TERMINATED NORMALLY", txt, fixed = TRUE))
  opt_conv   <- any(grepl("THE OPTIMIZATION HAS CONVERGED", txt, fixed = TRUE))

  # Final single point energy (last occurrence)
  e_hits <- grep("FINAL SINGLE POINT ENERGY", txt, value = TRUE)
  e_final <- if (length(e_hits) > 0) {
    as.numeric(tail(strsplit(trimws(tail(e_hits, 1)), "\\s+")[[1]], 1))
  } else NA_real_

  # ZPE and G - E(el)
  zpe_hits <- grep("Zero point energy", txt, value = TRUE)
  zpe <- if (length(zpe_hits) > 0) {
    toks <- strsplit(trimws(tail(zpe_hits, 1)), "\\s+")[[1]]
    eh_idx <- which(toks == "Eh")
    if (length(eh_idx) > 0) as.numeric(toks[eh_idx[1] - 1]) else NA_real_
  } else NA_real_

  gcorr_hits <- grep("G-E\\(el\\)", txt, value = TRUE)
  g_corr <- if (length(gcorr_hits) > 0) {
    toks <- strsplit(trimws(tail(gcorr_hits, 1)), "\\s+")[[1]]
    eh_idx <- which(toks == "Eh")
    if (length(eh_idx) > 0) as.numeric(toks[eh_idx[1] - 1]) else NA_real_
  } else NA_real_

  # Vibrational frequencies (count imaginary < -1e-3, excluding 0.00 modes)
  n_imag <- NA_integer_
  min_freq <- NA_real_
  f_hdr <- grep("^VIBRATIONAL FREQUENCIES", txt)
  if (length(f_hdr) > 0) {
    start_i <- tail(f_hdr, 1) + 4
    end_i   <- min(length(txt), start_i + 400)
    f_block <- txt[start_i:end_i]
    blank_i <- which(trimws(f_block) == "")
    if (length(blank_i) > 0 && blank_i[1] > 1) f_block <- f_block[1:(blank_i[1] - 1)]
    f_vals <- suppressWarnings(as.numeric(sub("^\\s*\\d+:\\s*([-0-9.]+)\\s*cm.*", "\\1", f_block)))
    f_vals <- f_vals[!is.na(f_vals) & abs(f_vals) > 1e-3]
    if (length(f_vals) > 0) {
      n_imag <- sum(f_vals < 0)
      min_freq <- min(f_vals)
    }
  }

  # Spin contamination <S^2>
  s2_hits <- grep("Expectation value of <S\\*\\*2>", txt, value = TRUE)
  s2_val <- if (length(s2_hits) > 0) {
    as.numeric(tail(strsplit(trimws(tail(s2_hits, 1)), "\\s+")[[1]], 1))
  } else NA_real_

  # Orbital energies (HOMO / LUMO in eV)
  homo_ev <- NA_real_; lumo_ev <- NA_real_
  orb_hdr <- grep("^ORBITAL ENERGIES", txt)
  if (length(orb_hdr) > 0) {
    o_start <- tail(orb_hdr, 1) + 4
    o_end   <- min(length(txt), o_start + 1500)
    o_block <- txt[o_start:o_end]
    # Stop at next blank line or SPIN DOWN section
    stop_i <- which(trimws(o_block) == "" | grepl("^SPIN DOWN|^---", o_block))
    if (length(stop_i) > 0 && stop_i[1] > 1) o_block <- o_block[1:(stop_i[1] - 1)]
    occ_vals <- numeric(0); ev_vals <- numeric(0)
    for (ln in o_block) {
      toks <- strsplit(trimws(ln), "\\s+")[[1]]
      if (length(toks) >= 4 && suppressWarnings(!is.na(as.numeric(toks[1])))) {
        occ_vals <- c(occ_vals, as.numeric(toks[2]))
        ev_vals  <- c(ev_vals,  as.numeric(toks[4]))
      }
    }
    if (length(occ_vals) > 0) {
      occ_idx   <- which(occ_vals > 0)
      unocc_idx <- which(occ_vals == 0)
      if (length(occ_idx) > 0)   homo_ev <- max(ev_vals[occ_idx])
      if (length(unocc_idx) > 0) lumo_ev <- min(ev_vals[unocc_idx])
    }
  }

  # TD-DFT strongest UV-Vis band (lambda_max in nm, f_osc)
  lambda_max <- NA_real_; f_max <- NA_real_
  td_hdr <- grep("ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", txt)
  if (length(td_hdr) > 0) {
    t_start <- tail(td_hdr, 1) + 5
    t_end   <- min(length(txt), t_start + 100)
    t_block <- txt[t_start:t_end]
    stop_i  <- which(trimws(t_block) == "")
    if (length(stop_i) > 0 && stop_i[1] > 1) t_block <- t_block[1:(stop_i[1] - 1)]
    lambdas <- numeric(0); fosc <- numeric(0)
    for (ln in t_block) {
      toks <- strsplit(trimws(ln), "\\s+")[[1]]
      if (length(toks) >= 7 && toks[2] == "->" && suppressWarnings(!is.na(as.numeric(toks[6])))) {
        lambdas <- c(lambdas, as.numeric(toks[6]))
        fosc    <- c(fosc,    as.numeric(toks[7]))
      } else if (length(toks) >= 4 && suppressWarnings(!is.na(as.numeric(toks[3])))) {
        lambdas <- c(lambdas, as.numeric(toks[3]))
        fosc    <- c(fosc,    as.numeric(toks[4]))
      }
    }
    if (length(fosc) > 0) {
      best <- which.max(fosc)
      lambda_max <- lambdas[best]
      f_max      <- fosc[best]
    }
  }

  list(
    terminated = terminated, opt_conv = opt_conv,
    e_final = e_final, zpe = zpe, g_corr = g_corr,
    n_imag = n_imag, min_freq = min_freq, s2 = s2_val,
    homo_ev = homo_ev, lumo_ev = lumo_ev,
    lambda_max = lambda_max, f_max = f_max
  )
}

# --- Main Pipeline ------------------------------------------------------------
xyz_files <- select_input_xyzs(input_dir)
if (length(xyz_files) == 0) stop("No .xyz files found in: ", input_dir)

cat(sprintf("Found %d input geometry file(s) in %s\n", length(xyz_files), input_dir))
if (dry_run) cat("[DRY-RUN MODE] Generating inputs only; ORCA will not be executed.\n")

all_results <- list()

for (xyz_path in xyz_files) {
  mol_name <- sub("(_xtbopt|_init)$", "", tools::file_path_sans_ext(basename(xyz_path)))
  xyz_info <- read_xyz_info(xyz_path)
  mults    <- determine_multiplicities(xyz_info$elements, charge, mults_arg)

  cat(sprintf("\n>>> Molecule: %s (%d atoms) | Charge=%d | Spin Multiplicities: %s\n",
              mol_name, xyz_info$n_atoms, charge, paste(mults, collapse = ", ")))

  for (mult in mults) {
    tag      <- sprintf("%s_chg%d_mult%d", mol_name, charge, mult)
    job_root <- file.path(out_dir, tag)
    dir_opt  <- file.path(job_root, "01_opt_freq")
    dir_sp   <- file.path(job_root, "02_sp_props")
    dir_td   <- file.path(job_root, "03_tddft")
    dir.create(dir_opt, recursive = TRUE, showWarnings = FALSE)
    dir.create(dir_sp,  recursive = TRUE, showWarnings = FALSE)
    if (run_tddft) dir.create(dir_td, recursive = TRUE, showWarnings = FALSE)

    # Step 3: Opt + Freq (Double-Zeta)
    res_opt_prev <- if (resume) parse_orca_out(file.path(dir_opt, "job.out")) else list(terminated = FALSE)
    if (!(resume && res_opt_prev$terminated && file.exists(file.path(dir_opt, "job.xyz")))) {
      route_opt <- build_route(c("Opt", "Freq", opt_basis, "RIJCOSX", "def2/J", "TightSCF"))
      write_orca_inp(
        file.path(dir_opt, "job.inp"), route_opt, nprocs, maxcore, charge, mult,
        normalizePath(xyz_path)
      )
    }

    # Step 4 & 5a: Single-Point + Electronic Properties (Triple-Zeta)
    opt_xyz_out <- file.path(normalizePath(dir_opt), "job.xyz")
    res_sp_prev <- if (resume) parse_orca_out(file.path(dir_sp, "job.out")) else list(terminated = FALSE)
    if (!(resume && res_sp_prev$terminated)) {
      route_sp <- build_route(c("SP", sp_basis, "RIJCOSX", "def2/J", "TightSCF", "Hirshfeld", "PrintMOs"))
      write_orca_inp(
        file.path(dir_sp, "job.inp"), route_sp, nprocs, maxcore, charge, mult,
        opt_xyz_out
      )
    }

    # Step 5b: TD-DFT UV-Vis (Triple-Zeta)
    res_td_prev <- if (resume && run_tddft) parse_orca_out(file.path(dir_td, "job.out")) else list(terminated = FALSE)
    if (run_tddft && !(resume && res_td_prev$terminated)) {
      route_td <- build_route(c("SP", sp_basis, "RIJCOSX", "def2/J", "TightSCF"))
      td_block <- c("%tddft", sprintf("  nroots %d", nroots), "  tda true", "end")
      write_orca_inp(
        file.path(dir_td, "job.inp"), route_td, nprocs, maxcore, charge, mult,
        opt_xyz_out, extra_blocks = td_block
      )
    }

    if (dry_run) {
      cat(sprintf("  [dry-run] Prepared %s\n", tag))
      next
    }

    # Execute Step 3
    if (resume && res_opt_prev$terminated && file.exists(file.path(dir_opt, "job.xyz"))) {
      cat(sprintf("  [%s] Step 3 (Opt + Freq) already completed; skipping (--resume).\n", tag))
      res_opt <- res_opt_prev
    } else {
      cat(sprintf("  [%s] Running Step 3 (Opt + Freq)...\n", tag))
      run_orca_job(dir_opt)
      res_opt <- parse_orca_out(file.path(dir_opt, "job.out"))
    }

    res_sp <- list(terminated = FALSE, e_final = NA_real_, s2 = NA_real_, homo_ev = NA_real_, lumo_ev = NA_real_)
    res_td <- list(terminated = FALSE, lambda_max = NA_real_, f_max = NA_real_)

    if (res_opt$terminated && file.exists(file.path(dir_opt, "job.xyz"))) {
      # Execute Step 4 + 5a
      if (resume && res_sp_prev$terminated) {
        cat(sprintf("  [%s] Step 4 (SP + Props) already completed; skipping (--resume).\n", tag))
        res_sp <- res_sp_prev
      } else {
        cat(sprintf("  [%s] Running Step 4 (Triple-Zeta SP + Properties)...\n", tag))
        run_orca_job(dir_sp)
        res_sp <- parse_orca_out(file.path(dir_sp, "job.out"))
      }

      # Execute Step 5b
      if (run_tddft) {
        if (resume && res_td_prev$terminated) {
          cat(sprintf("  [%s] Step 5 (TD-DFT) already completed; skipping (--resume).\n", tag))
          res_td <- res_td_prev
        } else {
          cat(sprintf("  [%s] Running Step 5 (TD-DFT UV-Vis)...\n", tag))
          run_orca_job(dir_td)
          res_td <- parse_orca_out(file.path(dir_td, "job.out"))
        }
      }
    } else {
      cat(sprintf("  [WARNING] %s Opt+Freq did not terminate normally; skipping SP/TD-DFT.\n", tag))
    }

    g_final <- if (!is.na(res_sp$e_final) && !is.na(res_opt$g_corr)) res_sp$e_final + res_opt$g_corr else NA_real_
    gap_ev  <- if (!is.na(res_sp$lumo_ev) && !is.na(res_sp$homo_ev)) res_sp$lumo_ev - res_sp$homo_ev else NA_real_
    mu_ev   <- if (!is.na(gap_ev)) (res_sp$homo_ev + res_sp$lumo_ev) / 2 else NA_real_
    eta_ev  <- if (!is.na(gap_ev)) gap_ev / 2 else NA_real_
    omega_ev <- if (!is.na(eta_ev) && eta_ev > 0) (mu_ev^2) / (2 * eta_ev) else NA_real_

    S_val    <- (mult - 1) / 2
    s2_ideal <- S_val * (S_val + 1)

    all_results[[length(all_results) + 1]] <- data.frame(
      molecule      = mol_name,
      charge        = charge,
      multiplicity  = mult,
      opt_ok        = res_opt$terminated && res_opt$opt_conv,
      n_imag_freq   = res_opt$n_imag,
      min_freq_cm1  = res_opt$min_freq,
      E_SVP_Eh      = res_opt$e_final,
      G_corr_SVP_Eh = res_opt$g_corr,
      sp_ok         = res_sp$terminated,
      E_TZVP_Eh     = res_sp$e_final,
      G_final_Eh    = g_final,
      S2_calc       = res_sp$s2,
      S2_ideal      = s2_ideal,
      HOMO_eV       = res_sp$homo_ev,
      LUMO_eV       = res_sp$lumo_ev,
      Gap_eV        = gap_ev,
      Hardness_eV   = eta_ev,
      Electrophil_eV = omega_ev,
      TDDFT_lambda_max_nm = res_td$lambda_max,
      TDDFT_f_max   = res_td$f_max,
      stringsAsFactors = FALSE
    )
  }
}

# --- Save Summary CSV & Scientific Report -------------------------------------
if (!dry_run && length(all_results) > 0) {
  df <- do.call(rbind, all_results)
  # Relative Delta G (kcal/mol) within each molecule
  df$Delta_G_kcal <- NA_real_
  for (m in unique(df$molecule)) {
    idx <- which(df$molecule == m & !is.na(df$G_final_Eh))
    if (length(idx) > 0) {
      g_min <- min(df$G_final_Eh[idx])
      df$Delta_G_kcal[idx] <- round((df$G_final_Eh[idx] - g_min) * 627.509474, 2)
    }
  }

  csv_out <- file.path(out_dir, "dft_master_summary.csv")
  write.csv(df, csv_out, row.names = FALSE)

  rep_lines <- c(
    "================================================================================",
    "ORCA DFT PUBLICATION SUMMARY REPORT (STEPS 2-5)",
    sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("Method: %s-%s | Opt/Freq: %s | SP/TD-DFT: %s | Solvent: %s",
            func, disp, opt_basis, sp_basis, solvent),
    "================================================================================",
    ""
  )
  for (i in seq_len(nrow(df))) {
    r <- df[i, ]
    rep_lines <- c(
      rep_lines,
      sprintf("%s (Charge=%d, Mult=%d):", r$molecule, r$charge, r$multiplicity),
      sprintf("  Opt+Freq OK : %s | Imag Freqs: %s (min=%.2f cm^-1)", r$opt_ok, r$n_imag_freq, r$min_freq_cm1),
      sprintf("  G_final     : %.6f Eh | Delta_G = %.2f kcal/mol", r$G_final_Eh, r$Delta_G_kcal),
      sprintf("  <S^2>       : %.4f (ideal: %.4f)", r$S2_calc, r$S2_ideal),
      sprintf("  HOMO / LUMO : %.3f / %.3f eV | Gap = %.3f eV | eta = %.3f eV | omega = %.3f eV",
              r$HOMO_eV, r$LUMO_eV, r$Gap_eV, r$Hardness_eV, r$Electrophil_eV),
      sprintf("  UV-Vis (TD) : lambda_max = %.1f nm (f = %.4f)", r$TDDFT_lambda_max_nm, r$TDDFT_f_max),
      ""
    )
  }
  rep_out <- file.path(out_dir, "dft_scientific_report.txt")
  writeLines(rep_lines, rep_out)
  cat("\nSaved:", csv_out, "\nSaved:", rep_out, "\n")
}
