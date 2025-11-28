#!/usr/bin/env python3
"""
Plot distance-dependent potentials for each RNA base pair.

Usage:
    python plot_profiles.py --pot-dir potentials --out-dir plots
"""

import os
import argparse

import matplotlib.pyplot as plt

from utils_rna import (
    MAX_DIST, N_BINS, BIN_WIDTH, PAIR_TYPES
)

def load_potential_file(path):
    """Read a potential file (20 lines) and return list of floats."""
    scores = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            scores.append(float(line))
    return scores

def build_distance_axis():
    """
    Create the distance values corresponding to each bin.

    We use bin centers:
        bin 0  => 0.5 Å
        bin 1  => 1.5 Å
        ...
        bin 19 => 19.5 Å
    """
    distances = []
    for i in range(N_BINS):
        d_center = (i + 0.5) * BIN_WIDTH
        distances.append(d_center)
    return distances

def plot_pair_profile(pair, scores, distances, out_dir):
    """Plot score vs distance for one base pair and save as PNG."""
    plt.figure()
    plt.plot(distances, scores, marker="o")
    plt.xlabel("C3'–C3' distance (Å)")
    plt.ylabel("Pseudo-energy (arb. units)")
    plt.title(f"Distance-dependent potential for {pair}")
    plt.grid(True)

    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{pair}_potential.png")
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved plot: {out_path}")

def main():
    parser = argparse.ArgumentParser(
        description="Plot distance-dependent potentials for RNA base pairs."
    )
    parser.add_argument(
        "--pot-dir", required=True,
        help="Directory containing AA.txt, AU.txt, ..., GG.txt"
    )
    parser.add_argument(
        "--out-dir", required=True,
        help="Directory to save potential plots (PNG)."
    )

    args = parser.parse_args()

    distances = build_distance_axis()

    for pair in PAIR_TYPES:
        pot_path = os.path.join(args.pot_dir, f"{pair}.txt")
        if not os.path.isfile(pot_path):
            print(f"Warning: missing potential file for {pair}: {pot_path}")
            continue

        scores = load_potential_file(pot_path)
        if len(scores) != N_BINS:
            print(f"Warning: {pot_path} has {len(scores)} lines, expected {N_BINS}")
        plot_pair_profile(pair, scores, distances, args.out_dir)

if __name__ == "__main__":
    main()

