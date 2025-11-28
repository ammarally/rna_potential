#!/usr/bin/env python3
"""
Train distance-dependent potentials for RNA C3' atoms.

Usage:
    python train_potential.py --pdb-dir data_pdb --out-dir potentials
"""

import os
import math
import argparse
from collections import defaultdict

from utils_rna import (
    MAX_DIST, N_BINS, PAIR_TYPES,
    distance_to_bin,
    parse_pdb_c3_atoms,
    generate_pairs_from_chains
)

def compute_histograms(pdb_dir):
    """
    Loop over all PDB files in pdb_dir and build histograms:

    - hist[pair_type][bin_index] = count
    - hist_ref[bin_index]        = count for reference XX
    """
    hist = {pair: [0] * N_BINS for pair in PAIR_TYPES}
    hist_ref = [0] * N_BINS

    pdb_files = [
        f for f in os.listdir(pdb_dir)
        if f.lower().endswith(".pdb")
    ]

    if not pdb_files:
        raise RuntimeError(f"No PDB files found in directory: {pdb_dir}")

    for fname in pdb_files:
        path = os.path.join(pdb_dir, fname)
        print(f"Processing {path} ...")

        chains = parse_pdb_c3_atoms(path)
        pairs = generate_pairs_from_chains(chains)

        for pair_type, d in pairs:
            bin_idx = distance_to_bin(d)
            if bin_idx is None:
                continue
            hist[pair_type][bin_idx] += 1
            hist_ref[bin_idx] += 1

    return hist, hist_ref

def counts_to_frequencies(counts):
    """Convert list of counts into list of frequencies."""
    total = sum(counts)
    if total == 0:
        return [0.0] * len(counts)
    return [c / total for c in counts]

def compute_potentials(hist, hist_ref):
    """
    Convert histograms to pseudo-energies:

    u_ij(r) = -log( f_ij_obs(r) / f_xx_ref(r) )

    Cap maximum value at 10.
    If freq is zero, set score = 10.
    """
    freq_ref = counts_to_frequencies(hist_ref)

    potentials = {}

    for pair in PAIR_TYPES:
        freq_obs = counts_to_frequencies(hist[pair])
        scores = []

        for f_obs, f_ref in zip(freq_obs, freq_ref):
            if f_obs <= 0.0 or f_ref <= 0.0:
                score = 10.0
            else:
                ratio = f_obs / f_ref
                score = -math.log(ratio)
                if score > 10.0:
                    score = 10.0
                if score < 0.0:
                    score = 0.0
            scores.append(score)

        potentials[pair] = scores

    return potentials

def write_potentials(potentials, out_dir):
    """
    Write 10 files: AA.txt, AU.txt, ..., GG.txt.
    Each file: 20 lines, one score per line.
    """
    os.makedirs(out_dir, exist_ok=True)

    for pair, scores in potentials.items():
        out_path = os.path.join(out_dir, f"{pair}.txt")
        with open(out_path, "w") as f:
            for s in scores:
                f.write(f"{s:.6f}\n")
        print(f"Written: {out_path}")

def main():
    parser = argparse.ArgumentParser(
        description="Train RNA distance-based potential from PDB dataset."
    )
    parser.add_argument(
        "--pdb-dir", required=True,
        help="Directory containing training PDB files."
    )
    parser.add_argument(
        "--out-dir", required=True,
        help="Directory where potential files will be written."
    )

    args = parser.parse_args()

    hist, hist_ref = compute_histograms(args.pdb_dir)
    potentials = compute_potentials(hist, hist_ref)
    write_potentials(potentials, args.out_dir)

if __name__ == "__main__":
    main()

