# RNA distance-dependent potential (M2 GENIOMHE TP)

This project implements an objective function to estimate the Gibbs free energy
of RNA 3D conformations using distance-dependent statistical potentials
computed from known RNA structures.

## 1. Project structure

- `utils_rna.py` – shared utilities:
  - parse PDB files and extract C3' atom coordinates (per chain)
  - build base pairs (AA, AU, ..., GG)
  - distance computation and binning

- `train_potential.py` – training script:
  - input: a dataset of RNA PDB files
  - computes C3'–C3' intrachain distances
  - only pairs with sequence separation ≥ 4 (i, i+4, i+5, …)
  - only distances ≤ 20 Å
  - builds 10 distance distributions (AA, AU, AC, AG, UU, UC, UG, CC, CG, GG)
  - builds reference distribution XX
  - computes pseudo-energies:

    \[
    \bar{u}_{ij}(r) = -\log \left( \frac{f^{\mathrm{OBS}}_{ij}(r)}{f^{\mathrm{REF}}_{XX}(r)} \right)
    \]

  - caps maximum values at 10
  - output: 10 files of 20 lines each (`potentials/AA.txt`, ..., `potentials/GG.txt`)

- `plot_profiles.py` – plotting script:
  - reads the potential files
  - plots score vs distance (0–20 Å) for each base pair
  - output: PNG figures in `plots/` (`AA_potential.png`, etc.)

- `score_structure.py` – scoring script:
  - input: one RNA PDB structure + the precomputed potentials
  - recomputes all valid intrachain C3'–C3' pairs (same thresholds)
  - for each distance, obtains a scoring value by **linear interpolation**
    between the two nearest distance bins
  - sums all scores to estimate the Gibbs-like energy of the conformation
  - prints:
    - number of pairs used
    - total score
    - average score per pair

## 2. Dependencies

- Python 3
- `matplotlib` for plotting (`pip install matplotlib` if needed)

## 3. Usage

### 3.1 Train the potentials

Place all training PDB files in `data_pdb/` and run:

```bash
python train_potential.py --pdb-dir data_pdb --out-dir potentials

