# CLI Flag Reference & Pre-DFT Checklist

## 1. Step 1 Pre-DFT Checklist (`R/prep_and_inspect.R`)

Run structure preparation:
```bash
conda activate dft_env
Rscript R/prep_and_inspect.R --dir=./mol --outdir=./prepped2
```

Before running ORCA, inspect `prepped2/qc_precheck_summary.csv` and `prepped2/qc_precheck_report.txt`:
- `total_atoms`: do not proceed to routine DFT if too large (e.g., `> 100` atoms) without adjusting basis/resources.
- `formal_charge`: verify it matches your expected complex charge (e.g., `0`).
- `oh_groups` / `cooh_groups` / `nh_groups`: verify protonation state matches your chemical formula.
- `init_clashes`: should be `0`.
- `warnings`: should be empty; confirm in `qc_precheck_report.txt` that the metal center has your desired metal (`Co` vs. `Mn`).

---

## 2. `R/run_orca_pipeline.R` — Dry-Run & Execution

Always run with `--dry-run` first to generate `.inp` files and verify multiplicities without launching ORCA:
```bash
Rscript R/run_orca_pipeline.R \
  --dir=./prepped2 \
  --outdir=./dft_results \
  --charge=0 \
  --mults=2,4 \
  --solvent=Water \
  --nprocs=8 \
  --maxcore=2000 \
  --dry-run
```
Remove `--dry-run` when ready to execute ORCA.

---

## 3. Complete Flag Reference

| Flag | Default | Description & When to Use |
| :--- | :--- | :--- |
| `--dir=<path>` | `./prepped2` | Folder containing top-level `.xyz` geometries. Subdirectories (such as `fault_do_not_use`) are ignored; `*_xtbopt.xyz` is automatically preferred over `*_init.xyz`. |
| `--outdir=<path>` | `./dft_results` | Output directory for job subfolders, `dft_master_summary.csv`, and `dft_scientific_report.txt`. Change per project or solvent (e.g., `--outdir=./dft_results_dmso`). |
| `--charge=<int>` | `0` | Total molecular charge. Keep `0` for neutral complexes; set to `1`, `-1`, etc. for cationic/anionic complexes or deprotonated ligands. |
| `--mults=<list>` | *Auto* | Comma-separated spin multiplicities ($2S + 1$). If omitted, auto-tests `2,4,6` (odd electrons) or `1,3,5` (even electrons) for transition metals, or `1`/`2` for organics. Set `--mults=2,4` for Co(II) to skip unlikely sextet (`6`), or `--mults=2,4,6` for Mn(II). |
| `--func=<name>` | `B3LYP` | DFT functional. `B3LYP` is standard for coordination complexes; use `PBE0` or `TPSSh` when benchmarking spin-state gaps, or `wB97X-D3` for charge-transfer / non-covalent systems. |
| `--disp=<name>` | `D3BJ` | Dispersion correction. Keep `D3BJ` for publication accuracy; set `--disp=none` only if using a functional with built-in dispersion (such as `wB97X-D3`). |
| `--opt_basis=<name>` | `def2-SVP` | Basis set for Step 3 (`Opt + Freq`). `def2-SVP` is the standard fast/accurate choice for 40–60 atom complexes. |
| `--sp_basis=<name>` | `def2-TZVP` | Basis set for Step 4 (`Single-Point`) and Step 5 (`TD-DFT`). `def2-TZVP` is journal-standard; use `def2-TZVPP` only if extra polarization on H/heavy atoms is needed. |
| `--solvent=<name>` | `none` | Implicit CPCM solvent model (e.g., `Water`, `DMSO`, `Methanol`, `Acetonitrile`, `CH2Cl2`). Keep `none` for gas-phase; set to match your experimental UV-Vis or synthesis solvent. |
| `--nprocs=<int>` | `8` | CPU cores per ORCA job. `8` leaves plenty of headroom on a 16-core / 24-thread CPU so you can use your PC normally meanwhile. |
| `--maxcore=<int>` | `2000` | Memory per core in MB (`8 × 2000 MB = 16 GB` total). Increase to `3000`–`4000` for larger molecules (`> 80` atoms) or `def2-TZVPP` jobs. |
| `--no-tddft` | *Off* | Skips Step 5 TD-DFT UV-Vis calculations. Use this if your paper does not report UV-Vis spectra and you want faster runs. |
| `--nroots=<int>` | `20` | Number of excited states in TD-DFT. Keep `20` for small complexes; increase to `30`–`50` if you need deep-UV bands (`< 220 nm`). |
| `--resume` | *Off* | Skips any step (`01_opt_freq`, `02_sp_props`, `03_tddft`) whose `job.out` already terminated normally, and re-runs only pending/failed steps. |
| `--dry-run` | *Off* | Generates all folders and `.inp` files without running ORCA. Always use this first on new molecules to verify settings before running. |
