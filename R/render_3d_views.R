#!/usr/bin/env Rscript
# ==============================================================================
# render_3d_views.R
# Base R + ffmpeg 3D molecular renderer for ORCA DFT outputs:
#   1) Final Modified 3D Structure (360-deg rotating GIF from job.xyz)
#   2) Step-by-Step Optimization Movie (animated GIF from job_trj.xyz)
#   3) Intermolecular & Metal-Ligand Interactions View (360-deg GIF + distance table)
# Saves all outputs into output_view_folder/
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- grep(paste0("^", flag, "="), args, value = TRUE)
  if (length(hit) > 0) sub(paste0("^", flag, "="), "", hit[1]) else default
}

results_dir <- get_arg("--dir", "./dft_results")
out_dir     <- get_arg("--outdir", "./output_view_folder")
n_rot       <- as.integer(get_arg("--frames", "36"))

if (!dir.exists(results_dir)) stop("Results directory does not exist: ", results_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ffmpeg_bin <- Sys.which("ffmpeg")
if (ffmpeg_bin == "") stop("ffmpeg not found on PATH.")

# --- Element Styling (CPK Colors & Radii) -------------------------------------
el_colors <- c(
  H="#e2e8f0", C="#475569", N="#2563eb", O="#dc2626", S="#eab308",
  P="#f97316", F="#22c55e", Cl="#16a34a", Br="#991b1b", I="#7e22ce",
  Co="#db2777", Mn="#9333ea", Fe="#ea580c", Cu="#d97706", Ni="#0d9488", Zn="#6366f1"
)
el_radii <- c(
  H=0.32, C=0.68, N=0.65, O=0.62, S=0.95, P=0.95, F=0.55, Cl=0.90,
  Co=1.15, Mn=1.18, Fe=1.15, Cu=1.12, Ni=1.12, Zn=1.12
)
cov_radii <- c(
  H=0.31, C=0.76, N=0.71, O=0.66, S=1.05, P=1.07, F=0.57, Cl=1.02, Br=1.20, I=1.39,
  Co=1.26, Mn=1.39, Fe=1.32, Cu=1.32, Ni=1.24, Zn=1.22
)
transition_metals <- c("Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ru","Rh","Pd","Pt","Ir")

get_col <- function(el) ifelse(el %in% names(el_colors), el_colors[el], "#64748b")
get_rad <- function(el) ifelse(el %in% names(el_radii),  el_radii[el],  0.75)
get_cov <- function(el) ifelse(el %in% names(cov_radii), cov_radii[el], 1.10)

# --- XYZ / Trajectory Parsers -------------------------------------------------
read_xyz_frames <- function(path) {
  lines <- readLines(path, warn = FALSE)
  frames <- list()
  i <- 1
  n_lines <- length(lines)
  while (i <= n_lines) {
    n_at <- suppressWarnings(as.integer(trimws(lines[i])))
    if (is.na(n_at) || i + 1 + n_at > n_lines) break
    comment <- trimws(lines[i + 1])
    block <- trimws(lines[(i + 2):(i + 1 + n_at)])
    parts <- strsplit(block, "\\s+")
    df <- data.frame(
      idx = seq_len(n_at),
      el  = vapply(parts, `[`, character(1), 1),
      x   = as.numeric(vapply(parts, `[`, character(1), 2)),
      y   = as.numeric(vapply(parts, `[`, character(1), 3)),
      z   = as.numeric(vapply(parts, `[`, character(1), 4)),
      stringsAsFactors = FALSE
    )
    frames[[length(frames) + 1]] <- list(comment = comment, atoms = df)
    i <- i + 2 + n_at
  }
  frames
}

find_bonds_and_interactions <- function(atoms) {
  coords <- as.matrix(atoms[, c("x", "y", "z")])
  dmat <- as.matrix(dist(coords))
  n <- nrow(atoms)

  cov_bonds <- list()
  coord_bonds <- list()
  hbonds <- list()

  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      d <- dmat[i, j]
      ei <- atoms$el[i]; ej <- atoms$el[j]
      is_metal_pair <- (ei %in% transition_metals) || (ej %in% transition_metals)

      if (is_metal_pair) {
        if (ei != "H" && ej != "H" && d <= 2.55) {
          coord_bonds[[length(coord_bonds) + 1]] <- c(i, j, d)
        }
      } else {
        cutoff <- get_cov(ei) + get_cov(ej) + 0.42
        if (d <= cutoff) {
          cov_bonds[[length(cov_bonds) + 1]] <- c(i, j, d)
        } else if (((ei == "H" && ej %in% c("O","N","F","S")) ||
                    (ej == "H" && ei %in% c("O","N","F","S"))) && d >= 1.35 && d <= 2.55) {
          hbonds[[length(hbonds) + 1]] <- c(i, j, d)
        }
      }
    }
  }
  list(cov = cov_bonds, coord = coord_bonds, hbond = hbonds)
}

# --- 3D Projection & Frame Renderer -------------------------------------------
rotate_coords <- function(coords, theta_y, theta_x = 0.35) {
  # Center at origin
  ctr <- colMeans(coords)
  c0 <- sweep(coords, 2, ctr, "-")
  cy <- cos(theta_y); sy <- sin(theta_y)
  cx <- cos(theta_x); sx <- sin(theta_x)
  Ry <- matrix(c(cy, 0, sy,  0, 1, 0,  -sy, 0, cy), 3, 3, byrow = TRUE)
  Rx <- matrix(c(1, 0, 0,  0, cx, -sx,  0, sx, cx), 3, 3, byrow = TRUE)
  t(Rx %*% Ry %*% t(c0))
}

render_frame <- function(atoms, interactions, theta_y, title_txt, subtitle_txt,
                         show_interactions = FALSE, lim = NULL) {
  coords <- as.matrix(atoms[, c("x", "y", "z")])
  rot <- rotate_coords(coords, theta_y)
  if (is.null(lim)) lim <- max(abs(rot[, 1:2])) * 1.22 + 0.5

  par(mar = c(1.2, 1.2, 3.2, 1.2), bg = "#0f172a")
  plot(NA, xlim = c(-lim, lim), ylim = c(-lim, lim), asp = 1,
       axes = FALSE, xlab = "", ylab = "")
  mtext(title_txt, side = 3, line = 1.6, col = "#f8fafc", cex = 1.15, font = 2)
  mtext(subtitle_txt, side = 3, line = 0.4, col = "#94a3b8", cex = 0.85)

  # Draw covalent bonds
  for (b in interactions$cov) {
    i <- b[1]; j <- b[2]
    segments(rot[i, 1], rot[i, 2], rot[j, 1], rot[j, 2], col = "#94a3b8", lwd = 2.2)
  }

  # Draw metal-ligand coordination bonds
  for (b in interactions$coord) {
    i <- b[1]; j <- b[2]; d <- b[3]
    segments(rot[i, 1], rot[i, 2], rot[j, 1], rot[j, 2],
             col = "#2dd4bf", lwd = if (show_interactions) 2.8 else 2.0, lty = 2)
    if (show_interactions) {
      mx <- (rot[i, 1] + rot[j, 1]) / 2
      my <- (rot[i, 2] + rot[j, 2]) / 2
      text(mx, my, sprintf("%.2f A", d), col = "#5eead4", cex = 0.72, font = 2)
    }
  }

  # Draw H-bonds / intermolecular contacts
  if (show_interactions) {
    for (b in interactions$hbond) {
      i <- b[1]; j <- b[2]; d <- b[3]
      segments(rot[i, 1], rot[i, 2], rot[j, 1], rot[j, 2],
               col = "#f59e0b", lwd = 2.6, lty = 3)
      mx <- (rot[i, 1] + rot[j, 1]) / 2
      my <- (rot[i, 2] + rot[j, 2]) / 2
      text(mx, my, sprintf("%.2f A", d), col = "#fcd34d", cex = 0.70, font = 2)
    }
  }

  # Depth-sort atoms (back to front)
  ord <- order(rot[, 3])
  for (k in ord) {
    el <- atoms$el[k]
    r_pt <- get_rad(el) * 2.5
    points(rot[k, 1], rot[k, 2], pch = 21, bg = get_col(el), col = "#020617", cex = r_pt, lwd = 1.0)
    if (el != "H" && (el %in% transition_metals || show_interactions)) {
      lbl <- if (el %in% transition_metals) sprintf("%s%d", el, k) else ""
      if (lbl != "") text(rot[k, 1], rot[k, 2], lbl, col = "#ffffff", cex = 0.65, font = 2)
    }
  }

  if (show_interactions) {
    legend("bottomleft",
           legend = c("Metal-Ligand Coord.", "H-bond / Close Contact"),
           col = c("#2dd4bf", "#f59e0b"), lty = c(2, 3), lwd = 2.5,
           bty = "n", text.col = "#e2e8f0", cex = 0.78)
  }
}

make_gif <- function(frame_pattern, gif_path, fps = 10) {
  cmd <- sprintf(
    '%s -y -framerate %d -i "%s" -vf "split[s0][s1];[s0]palettegen[p];[s1][p]paletteuse" "%s"',
    shQuote(ffmpeg_bin), fps, frame_pattern, gif_path
  )
  rc <- system(cmd, ignore.stdout = TRUE, ignore.stderr = TRUE)
  if (rc != 0) warning("ffmpeg failed for: ", gif_path)
}

# --- Process All Job Folders --------------------------------------------------
opt_dirs <- list.dirs(results_dir, recursive = TRUE, full.names = TRUE)
opt_dirs <- opt_dirs[basename(opt_dirs) == "01_opt_freq"]

if (length(opt_dirs) == 0) stop("No 01_opt_freq folders found inside: ", results_dir)

for (d in opt_dirs) {
  tag <- basename(dirname(d))
  xyz_file <- file.path(d, "job.xyz")
  trj_file <- file.path(d, "job_trj.xyz")
  tmp_dir  <- file.path(out_dir, paste0("_tmp_", tag))
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  if (file.exists(xyz_file)) {
    cat(sprintf("Rendering %s...\n", tag))
    final_frame <- read_xyz_frames(xyz_file)[[1]]
    atoms <- final_frame$atoms
    inter <- find_bonds_and_interactions(atoms)
    lim_fixed <- max(abs(sweep(as.matrix(atoms[, c("x","y","z")]), 2,
                               colMeans(as.matrix(atoms[, c("x","y","z")])), "-"))) * 1.35 + 0.5

    # 1) Final Modified 3D Structure GIF
    for (f in seq_len(n_rot)) {
      ang <- 2 * pi * (f - 1) / n_rot
      png(file.path(tmp_dir, sprintf("final_%03d.png", f)), width = 640, height = 560, res = 100)
      render_frame(atoms, inter, ang,
                   sprintf("%s — Final Optimized 3D Structure", tag),
                   sprintf("%d atoms | 360-deg rotation", nrow(atoms)),
                   show_interactions = FALSE, lim = lim_fixed)
      dev.off()
    }
    make_gif(file.path(tmp_dir, "final_%03d.png"), file.path(out_dir, paste0(tag, "_final_3d.gif")), fps = 12)

    # 3) Intermolecular & Metal-Ligand Interactions GIF + Text Summary
    for (f in seq_len(n_rot)) {
      ang <- 2 * pi * (f - 1) / n_rot
      png(file.path(tmp_dir, sprintf("inter_%03d.png", f)), width = 640, height = 560, res = 100)
      render_frame(atoms, inter, ang,
                   sprintf("%s — Coordination & Intermolecular Interactions", tag),
                   sprintf("Metal-Ligand: %d | H-bonds/Contacts: %d", length(inter$coord), length(inter$hbond)),
                   show_interactions = TRUE, lim = lim_fixed)
      dev.off()
    }
    make_gif(file.path(tmp_dir, "inter_%03d.png"), file.path(out_dir, paste0(tag, "_interactions.gif")), fps = 10)

    # Save interactions summary text
    sum_lines <- c(
      sprintf("Interactions Summary for %s", tag),
      "============================================================",
      "Metal-Ligand Coordination Bonds (<= 2.55 A):"
    )
    if (length(inter$coord) > 0) {
      for (b in inter$coord) {
        sum_lines <- c(sum_lines, sprintf("  %s(#%d) -- %s(#%d) : %.3f A",
                                          atoms$el[b[1]], b[1], atoms$el[b[2]], b[2], b[3]))
      }
    } else {
      sum_lines <- c(sum_lines, "  None")
    }
    sum_lines <- c(sum_lines, "", "Hydrogen Bonds / Close Intermolecular Contacts (1.35 - 2.55 A):")
    if (length(inter$hbond) > 0) {
      for (b in inter$hbond) {
        sum_lines <- c(sum_lines, sprintf("  %s(#%d) ... %s(#%d) : %.3f A",
                                          atoms$el[b[1]], b[1], atoms$el[b[2]], b[2], b[3]))
      }
    } else {
      sum_lines <- c(sum_lines, "  None")
    }
    writeLines(sum_lines, file.path(out_dir, paste0(tag, "_interactions_summary.txt")))
  }

  # 2) Step-by-Step Optimization Movie GIF
  if (file.exists(trj_file)) {
    trj_frames <- read_xyz_frames(trj_file)
    n_trj <- length(trj_frames)
    if (n_trj > 0) {
      for (f in seq_len(n_trj)) {
        at_f <- trj_frames[[f]]$atoms
        inter_f <- find_bonds_and_interactions(at_f)
        png(file.path(tmp_dir, sprintf("opt_%03d.png", f)), width = 640, height = 560, res = 100)
        render_frame(at_f, inter_f, theta_y = 0.55,
                     sprintf("%s — Optimization Movie (Step %d / %d)", tag, f, n_trj),
                     trj_frames[[f]]$comment,
                     show_interactions = FALSE, lim = lim_fixed)
        dev.off()
      }
      make_gif(file.path(tmp_dir, "opt_%03d.png"), file.path(out_dir, paste0(tag, "_opt_movie.gif")), fps = 6)
    }
  }

  unlink(tmp_dir, recursive = TRUE)
}

cat("All 3D GIFs and interaction summaries saved to:", normalizePath(out_dir), "\n")
