#!/usr/bin/env Rscript
# ==============================================================================
# prep_and_inspect.R
# General-purpose R script for 3D structure conversion & pre-DFT quality checks
# Supports: .cdx, .mol, .sdf, .mol2, .pdb, .xyz, .gjf
# Requires: Open Babel (obabel) on PATH; optional: xtb on PATH
# ==============================================================================

# --- Parse CLI Arguments ------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- grep(paste0("^", flag, "="), args, value = TRUE)
  if (length(hit) > 0) sub(paste0("^", flag, "="), "", hit[1]) else default
}
has_flag <- function(flag) any(args == flag)

input_dir <- get_arg("--dir", ".")
out_dir   <- get_arg("--outdir", file.path(input_dir, "prepped"))
use_xtb   <- !has_flag("--no-xtb")
chg_arg   <- get_arg("--charge", NULL)
uhf_arg   <- get_arg("--uhf", NULL)

if (!dir.exists(input_dir)) stop("Input directory does not exist: ", input_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Check External Tools -----------------------------------------------------
obabel_bin <- Sys.which("obabel")
xtb_bin    <- Sys.which("xtb")

if (obabel_bin == "") {
  stop("Open Babel ('obabel') not found on PATH. Activate your conda env (e.g., conda activate dft_env).")
}

# --- Reference Tables ---------------------------------------------------------
transition_metals <- c(
  "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
  "Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd",
  "La","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg"
)

# --- Helper Functions ---------------------------------------------------------
read_xyz <- function(xyz_path) {
  lines <- readLines(xyz_path, warn = FALSE)
  if (length(lines) < 3) stop("Invalid XYZ file: ", xyz_path)
  n_atoms <- as.integer(trimws(lines[1]))
  coord_lines <- trimws(lines[3:(2 + n_atoms)])
  parts <- strsplit(coord_lines, "\\s+")
  df <- data.frame(
    idx     = seq_len(n_atoms),
    element = vapply(parts, `[`, character(1), 1),
    x       = as.numeric(vapply(parts, `[`, character(1), 2)),
    y       = as.numeric(vapply(parts, `[`, character(1), 3)),
    z       = as.numeric(vapply(parts, `[`, character(1), 4)),
    stringsAsFactors = FALSE
  )
  df
}

format_formula <- function(elements) {
  tab <- table(elements)
  order_pref <- c("C", "H")
  others <- sort(setdiff(names(tab), order_pref))
  ordered <- c(intersect(order_pref, names(tab)), others)
  paste0(vapply(ordered, function(el) {
    cnt <- as.integer(tab[[el]])
    if (cnt == 1) el else paste0(el, cnt)
  }, character(1)), collapse = "")
}

parse_mol_v2000 <- function(mol_path) {
  lines <- readLines(mol_path, warn = FALSE)
  if (length(lines) < 4) return(NULL)
  counts <- lines[4]
  n_atoms <- suppressWarnings(as.integer(substr(counts, 1, 3)))
  n_bonds <- suppressWarnings(as.integer(substr(counts, 4, 6)))
  if (is.na(n_atoms) || is.na(n_bonds) || length(lines) < 4 + n_atoms + n_bonds) return(NULL)

  atom_lines <- lines[5:(4 + n_atoms)]
  bond_lines <- if (n_bonds > 0) lines[(5 + n_atoms):(4 + n_atoms + n_bonds)] else character(0)

  # V2000 charge codes in columns 37-39: 0=0, 1=+3, 2=+2, 3=+1, 5=-1, 6=-2, 7=-3
  chg_map <- c("0"=0, "1"=3, "2"=2, "3"=1, "4"=0, "5"=-1, "6"=-2, "7"=-3)

  atoms <- data.frame(
    idx     = seq_len(n_atoms),
    element = trimws(substr(atom_lines, 32, 34)),
    chg_code = trimws(substr(atom_lines, 37, 39)),
    stringsAsFactors = FALSE
  )
  atoms$charge <- ifelse(atoms$chg_code %in% names(chg_map), unname(chg_map[atoms$chg_code]), 0L)

  # Override charges from "M  CHG" lines if present (standard for >0 or formal charges)
  chg_lines <- grep("^M\\s+CHG", lines, value = TRUE)
  if (length(chg_lines) > 0) {
    atoms$charge <- 0L
    for (cl in chg_lines) {
      toks <- strsplit(trimws(cl), "\\s+")[[1]]
      if (length(toks) >= 5) {
        pairs <- suppressWarnings(as.integer(toks[4:length(toks)]))
        for (k in seq(1, length(pairs) - 1, by = 2)) {
          a_idx <- pairs[k]
          a_chg <- pairs[k + 1]
          if (!is.na(a_idx) && !is.na(a_chg) && a_idx >= 1 && a_idx <= n_atoms) {
            atoms$charge[a_idx] <- a_chg
          }
        }
      }
    }
  }

  bonds <- if (n_bonds > 0) {
    data.frame(
      a1    = as.integer(substr(bond_lines, 1, 3)),
      a2    = as.integer(substr(bond_lines, 4, 6)),
      order = as.integer(substr(bond_lines, 7, 9)),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(a1 = integer(0), a2 = integer(0), order = integer(0))
  }

  list(atoms = atoms, bonds = bonds)
}

inspect_functional_groups <- function(mol_data) {
  if (is.null(mol_data)) return(list(total_charge = NA, summary = "MOL table unavailable"))
  atoms <- mol_data$atoms
  bonds <- mol_data$bonds
  n <- nrow(atoms)

  # Build adjacency list with bond orders
  nbrs <- vector("list", n)
  for (i in seq_len(nrow(bonds))) {
    u <- bonds$a1[i]; v <- bonds$a2[i]; ord <- bonds$order[i]
    nbrs[[u]] <- rbind(nbrs[[u]], c(v, ord))
    nbrs[[v]] <- rbind(nbrs[[v]], c(u, ord))
  }

  oh_count <- 0L; nh_count <- 0L; cooh_count <- 0L; coo_minus <- 0L; sh_count <- 0L
  for (i in seq_len(n)) {
    el <- atoms$element[i]
    nb <- nbrs[[i]]
    if (is.null(nb)) next
    nb_els <- atoms$element[nb[, 1]]
    h_cnt  <- sum(nb_els == "H")

    if (el == "O" && h_cnt >= 1 && !("H" %in% nb_els && sum(nb_els == "H") == 2)) {
      # Check if attached to C=O (carboxyl)
      c_idx <- nb[nb_els == "C", 1]
      is_cooh <- FALSE
      for (ci in c_idx) {
        c_nb <- nbrs[[ci]]
        if (!is.null(c_nb)) {
          if (any(atoms$element[c_nb[, 1]] == "O" & c_nb[, 2] == 2)) is_cooh <- TRUE
        }
      }
      if (is_cooh) cooh_count <- cooh_count + 1L else oh_count <- oh_count + 1L
    }
    if (el == "O" && atoms$charge[i] == -1) {
      c_idx <- nb[nb_els == "C", 1]
      for (ci in c_idx) {
        c_nb <- nbrs[[ci]]
        if (!is.null(c_nb) && any(atoms$element[c_nb[, 1]] == "O" & c_nb[, 2] == 2)) {
          coo_minus <- coo_minus + 1L
        }
      }
    }
    if (el == "N" && h_cnt >= 1) nh_count <- nh_count + 1L
    if (el == "S" && h_cnt >= 1) sh_count <- sh_count + 1L
  }

  list(
    total_charge = sum(atoms$charge),
    oh = oh_count,
    cooh = cooh_count,
    coo_minus = coo_minus,
    nh = nh_count,
    sh = sh_count
  )
}

check_geometry <- function(xyz_df, metal_cutoff = 2.4, clash_cutoff = 0.75) {
  coords <- as.matrix(xyz_df[, c("x", "y", "z")])
  dmat <- as.matrix(dist(coords))
  diag(dmat) <- Inf

  # Clashes
  clash_idx <- which(dmat < clash_cutoff, arr.ind = TRUE)
  clash_idx <- clash_idx[clash_idx[, 1] < clash_idx[, 2], , drop = FALSE]

  # Metal coordination (exclude H from donor count)
  metal_rows <- which(xyz_df$element %in% transition_metals)
  metal_info <- list()
  for (m_i in metal_rows) {
    dists <- dmat[m_i, ]
    lig_idx <- which(dists <= metal_cutoff & xyz_df$element != "H")
    lig_idx <- lig_idx[order(dists[lig_idx])]
    metal_info[[length(metal_info) + 1]] <- data.frame(
      metal_idx = m_i,
      metal     = xyz_df$element[m_i],
      lig_idx   = lig_idx,
      lig_elem  = xyz_df$element[lig_idx],
      dist_A    = round(dists[lig_idx], 3),
      stringsAsFactors = FALSE
    )
  }

  list(n_clashes = nrow(clash_idx), clash_pairs = clash_idx, metal_info = metal_info)
}

check_filename_metal_mismatch <- function(fname, elements) {
  base <- tools::file_path_sans_ext(basename(fname))
  tokens <- unlist(strsplit(base, "[^A-Za-z]+"))
  mentioned_metals <- intersect(tokens, transition_metals)
  present_metals   <- intersect(unique(elements), transition_metals)
  warnings <- character(0)
  for (m in mentioned_metals) {
    if (!(m %in% present_metals)) {
      warnings <- c(warnings, sprintf(
        "Filename mentions '%s', but '%s' is NOT in the structure (found metals: %s).",
        m, m, if (length(present_metals) == 0) "none" else paste(present_metals, collapse = ", ")
      ))
    }
  }
  warnings
}

# --- Discover Input Molecules -------------------------------------------------
supported_ext <- c("cdx", "mol", "sdf", "mol2", "pdb", "xyz", "gjf")
all_files <- list.files(input_dir, full.names = TRUE)
mol_files <- all_files[tolower(tools::file_ext(all_files)) %in% supported_ext]
mol_files <- sort(mol_files)

if (length(mol_files) == 0) {
  stop("No supported molecule files found in: ", input_dir)
}

# --- Process Each Molecule ----------------------------------------------------
report_lines <- c(
  "================================================================================",
  "PRE-DFT STRUCTURE PREPARATION & QUALITY CHECK REPORT",
  sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("Input Dir: %s", normalizePath(input_dir)),
  sprintf("Output Dir: %s", normalizePath(out_dir)),
  sprintf("Open Babel: %s", obabel_bin),
  sprintf("xTB (GFN2): %s", if (xtb_bin != "") xtb_bin else "NOT FOUND (skipping xTB pre-opt)"),
  "================================================================================",
  ""
)

summary_rows <- list()

for (fpath in mol_files) {
  fname <- basename(fpath)
  ext   <- tolower(tools::file_ext(fname))
  stem  <- gsub("[^A-Za-z0-9_-]+", "_", trimws(tools::file_path_sans_ext(fname)))
  stem  <- gsub("^_+|_+$", "", stem)

  xyz_init <- file.path(out_dir, paste0(stem, "_init.xyz"))
  mol_init <- file.path(out_dir, paste0(stem, "_init.mol"))

  # Convert to 3D XYZ and MOL
  if (ext == "xyz") {
    file.copy(fpath, xyz_init, overwrite = TRUE)
    system2(obabel_bin, args = c(shQuote(fpath), "-O", shQuote(mol_init)),
            stdout = FALSE, stderr = FALSE)
  } else {
    system2(obabel_bin, args = c(shQuote(fpath), "-O", shQuote(xyz_init), "--gen3d"),
            stdout = FALSE, stderr = FALSE)
    system2(obabel_bin, args = c(shQuote(fpath), "-O", shQuote(mol_init), "--gen3d"),
            stdout = FALSE, stderr = FALSE)
  }

  if (!file.exists(xyz_init)) {
    report_lines <- c(report_lines, sprintf("[ERROR] Failed to convert %s to 3D XYZ.", fname), "")
    next
  }

  # Generate SMILES for quick functional group/charge reference
  smi_out <- tryCatch(
    system2(obabel_bin, args = c(shQuote(fpath), "-osmi"), stdout = TRUE, stderr = FALSE),
    error = function(e) character(0)
  )
  smi_str <- if (length(smi_out) > 0) trimws(strsplit(smi_out[1], "\t|\\s+")[[1]][1]) else "N/A"

  xyz_df   <- read_xyz(xyz_init)
  formula  <- format_formula(xyz_df$element)
  mol_data <- if (file.exists(mol_init)) parse_mol_v2000(mol_init) else NULL
  fg       <- inspect_functional_groups(mol_data)
  geom     <- check_geometry(xyz_df)
  fn_warns <- check_filename_metal_mismatch(fname, xyz_df$element)

  # Optional xTB GFN2 pre-optimization
  xtb_status <- "Skipped (xtb not installed)"
  xyz_final  <- xyz_init
  geom_post  <- NULL

  if (use_xtb && xtb_bin != "") {
    xtb_workdir <- file.path(out_dir, paste0(stem, "_xtb_tmp"))
    dir.create(xtb_workdir, recursive = TRUE, showWarnings = FALSE)
    chg_val <- if (!is.null(chg_arg)) chg_arg else if (!is.na(fg$total_charge)) as.character(fg$total_charge) else "0"
    xtb_args <- c(normalizePath(xyz_init), "--opt", "--gfn", "2", "--chrg", chg_val)
    if (!is.null(uhf_arg)) xtb_args <- c(xtb_args, "--uhf", uhf_arg)

    old_wd <- getwd()
    setwd(xtb_workdir)
    rc <- system2(xtb_bin, args = xtb_args, stdout = "xtb.log", stderr = "xtb.err")
    setwd(old_wd)

    xtb_opt_file <- file.path(xtb_workdir, "xtbopt.xyz")
    if (rc == 0 && file.exists(xtb_opt_file)) {
      xyz_final <- file.path(out_dir, paste0(stem, "_xtbopt.xyz"))
      file.copy(xtb_opt_file, xyz_final, overwrite = TRUE)
      geom_post <- check_geometry(read_xyz(xyz_final))
      xtb_status <- sprintf("Converged -> %s", basename(xyz_final))
    } else {
      xtb_status <- "Failed/Unconverged (check _xtb_tmp/xtb.log; metal complexes may need --uhf)"
    }
  }

  # Format report section
  el_tab <- table(xyz_df$element)
  el_str <- paste(sprintf("%s:%d", names(el_tab), as.integer(el_tab)), collapse = "  ")

  report_lines <- c(
    report_lines,
    sprintf("Molecule: %s", fname),
    sprintf("  Formula       : %s  (Total atoms: %d)", formula, nrow(xyz_df)),
    sprintf("  Elements      : %s", el_str),
    sprintf("  SMILES        : %s", smi_str),
    sprintf("  Formal Charge : %s", ifelse(is.na(fg$total_charge), "Unknown", as.character(fg$total_charge))),
    sprintf("  Ionizable/Coord Groups: -OH=%d, -COOH=%d, -COO-=%d, -NH/-NH2=%d, -SH=%d",
            fg$oh, fg$cooh, fg$coo_minus, fg$nh, fg$sh),
    sprintf("  Init Clashes (<0.75 A): %d", geom$n_clashes),
    sprintf("  xTB Pre-Opt   : %s", xtb_status)
  )

  if (length(fn_warns) > 0) {
    for (w in fn_warns) {
      report_lines <- c(report_lines, sprintf("  [WARNING] %s", w))
    }
  }

  active_geom <- if (!is.null(geom_post)) geom_post else geom
  if (length(active_geom$metal_info) > 0) {
    for (mi in active_geom$metal_info) {
      m_lbl <- sprintf("%s(#%d)", mi$metal[1], mi$metal_idx[1])
      lig_str <- paste(sprintf("%s(#%d)=%.3f A", mi$lig_elem, mi$lig_idx, mi$dist_A), collapse = ", ")
      report_lines <- c(report_lines, sprintf("  Metal Center %s [CN=%d]: %s", m_lbl, nrow(mi), lig_str))
      if (any(mi$dist_A < 1.5)) {
        report_lines <- c(report_lines, "  [WARNING] Very short metal-ligand bond (<1.5 A) detected!")
      }
    }
  } else {
    report_lines <- c(report_lines, "  Metal Center  : None detected")
  }

  report_lines <- c(report_lines, "")

  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    file           = fname,
    formula        = formula,
    total_atoms    = nrow(xyz_df),
    formal_charge  = fg$total_charge,
    oh_groups      = fg$oh,
    cooh_groups    = fg$cooh,
    nh_groups      = fg$nh,
    init_clashes   = geom$n_clashes,
    xtb_status     = xtb_status,
    warnings       = paste(fn_warns, collapse = "; "),
    output_xyz     = basename(xyz_final),
    stringsAsFactors = FALSE
  )
}

report_path <- file.path(out_dir, "qc_precheck_report.txt")
csv_path    <- file.path(out_dir, "qc_precheck_summary.csv")

writeLines(report_lines, report_path)
if (length(summary_rows) > 0) {
  write.csv(do.call(rbind, summary_rows), csv_path, row.names = FALSE)
}

cat(paste(report_lines, collapse = "\n"), "\n")
cat("Saved report to:", report_path, "\n")
cat("Saved CSV summary to:", csv_path, "\n")
