# ORCA DFT Pipeline in R (Transition-Metal & Small-Molecule Workflow)

An R-based automation pipeline for preparing 3D molecular structures, validating coordination geometries, and running ORCA 6 DFT calculations (spin-state screening, geometry optimization + frequency, triple-zeta single-point energies, electronic reactivity descriptors, and TD-DFT UV-Vis spectra).

Designed for 3d transition-metal complexes (e.g., `Co`, `Mn` phytochemical–metal chelates) as well as general organic/small-molecule systems.

---

## Repository Structure

```text
.
├── R/
│   ├── prep_and_inspect.R     # Step 1: 2D->3D conversion, element/charge/coordination QC, optional xTB pre-opt
│   ├── run_orca_pipeline.R    # Steps 2-5: Spin-state screening, Opt+Freq, TZVP SP, TD-DFT & summary report
│   ├── render_3d_views.R      # 3D GIF animations (final structure, opt movie, coordination/H-bond views)
│   └── generate_pdf_report.R  # Multi-page PDF report & output bundler into output_view_folder/
├── docs/
│   ├── workflow_guide.md      # Scientific workflow, journal validation checks & chelation roadmap
│   └── flags_reference.md     # Complete CLI flag reference & pre-DFT checklist
├── .gitignore
└── LICENSE
```

---

## Prerequisites

- **R** (`Rscript`, base R only — no extra CRAN packages required)
- **Open Babel** (`obabel` on `PATH`)
- **ORCA 6.x** (`orca` on `PATH`, with matching OpenMPI)
- **xTB** *(optional)*: for fast GFN2-xTB 3D pre-optimization in Step 1

Example Conda environment setup (WSL / Linux):
```bash
conda create -n dft_env -c conda-forge python=3.11 openbabel openmpi=4.1.6 xtb -y
conda activate dft_env
```

---

## Quick Start

### Step 1: Structure Preparation & Quality Check
Converts `.cdx`, `.mol`, `.sdf`, `.mol2`, `.pdb`, `.xyz`, or `.gjf` files to 3D `.xyz`, checks element/filename consistency, formal charge, ionizable groups, atom clashes, and metal coordination geometry:

```bash
conda activate dft_env
Rscript R/prep_and_inspect.R --dir=./molecules --outdir=./prepped
```

**Pre-DFT Checklist** (inspect `prepped/qc_precheck_summary.csv` & `prepped/qc_precheck_report.txt`):
- `total_atoms`: verify size (e.g., `<= 100` for routine DFT)
- `formal_charge`: confirm expected total charge
- `oh_groups` / `cooh_groups` / `nh_groups`: verify protonation state
- `init_clashes`: should be `0`
- `warnings`: should be empty; verify the expected metal is at the metal center

### Steps 2–5: Run ORCA DFT Pipeline
First run a safe `--dry-run` to generate `.inp` files and verify spin multiplicities without executing ORCA:

```bash
Rscript R/run_orca_pipeline.R \
  --dir=./prepped \
  --outdir=./dft_results \
  --charge=0 \
  --mults=2,4 \
  --solvent=Water \
  --nprocs=8 \
  --maxcore=2000 \
  --dry-run
```

Remove `--dry-run` to execute ORCA:
```bash
Rscript R/run_orca_pipeline.R \
  --dir=./prepped \
  --outdir=./dft_results \
  --charge=0 \
  --mults=2,4 \
  --solvent=Water \
  --nprocs=8 \
  --maxcore=2000
```

Outputs are written to `dft_results/`:
- `dft_master_summary.csv` — energies, $G_{\text{final}} = E_{\text{TZVP}} + G_{\text{corr, SVP}}$, $\Delta G$ (kcal/mol), imaginary frequency count, $\langle S^2 \rangle$, HOMO/LUMO, gap, hardness ($\eta$), electrophilicity ($\omega$), and TD-DFT $\lambda_{\max}$
- `dft_scientific_report.txt` — human-readable publication summary

*(Use `--resume` on `run_orca_pipeline.R` to skip already-completed steps and only run pending ones.)*

### Step 6: 3D Animations & Publication PDF Bundle
Generate 360° 3D GIFs, optimization movies, interaction views, and a multi-page PDF report (with all referenced files bundled into `output_view_folder/`):
```bash
Rscript R/render_3d_views.R --dir=./dft_results --outdir=./output_view_folder
Rscript R/generate_pdf_report.R --dir=./dft_results --outdir=./output_view_folder --prepped=./prepped
```

---

## Documentation

- [Computational Workflow & Scientific Analysis Guide](docs/workflow_guide.md)
- [Complete CLI Flag Reference](docs/flags_reference.md)

---

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE).
