#!/usr/bin/env python3
"""
Score an RNA structure using precomputed distance-dependent potentials.

Usage:
    python score_structure.py --pdb path/to/structure.pdb --pot-dir potentials

The script:
  - extracts C3' atoms per chain
  - builds intrachain pairs with seq separation >= 4 and distance <= 20 Å
  - for each pair, retrieves a potential value using linear interpolation
  - sums all contributions to give a total "Gibbs-like" score
"""

import os
import argparse

from utils_rna import (
    MAX_DIST, N_BINS, BIN_WIDTH, PAIR_TYPES,
    distance_to_bin,
    parse_pdb_c3_atoms,
    generate_pairs_from_chains
)

def load_potentials(pot_dir):
    """
    Load AA.txt, AU.txt, ..., GG.txt from pot_dir.

    Returns: dict
        potentials[pair_type] = [score_0, score_1, ..., score_19]
    """
    potentials = {}
    for pair in PAIR_TYPES:
        path = os.path.join(pot_dir, f"{pair}.txt")
        if not os.path.isfile(path):
            raise FileNotFoundError(f"Missing potential file for {pair}: {path}")

        scores = []
        with open(path, "r") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                scores.append(float(line))

        if len(scores) != N_BINS:
            raise ValueError(
                f"Potential file {path} has {len(scores)} lines, expected {N_BINS}"
            )

        potentials[pair] = scores

    return potentials

def interpolate_score(potentials, pair_type, distance):
    """
    Get a potential value for given pair_type and distance using linear interpolation
    between the two nearest bins.

    - If distance > MAX_DIST: return 0.0 (should not happen if we filter before).
    - If distance is below bin 0 center or above last: clamp to nearest bin.
    """
    if distance < 0.0 or distance > MAX_DIST:
        return 0.0

    scores = potentials[pair_type]

    # fractional bin index in [0, N_BINS)
    # example: BIN_WIDTH=1.0, d=3.2 -> idx=3.2
    idx = distance / BIN_WIDTH

    if idx <= 0.0:
        return scores[0]
    if idx >= N_BINS - 1:
        return scores[-1]

    low_bin = int(idx)
    high_bin = low_bin + 1
    alpha = idx - low_bin  # in [0, 1)

    # Linear interpolation between scores[low_bin] and scores[high_bin]
    s_low = scores[low_bin]
    s_high = scores[high_bin]
    s = (1.0 - alpha) * s_low + alpha * s_high

    return s

def score_structure(pdb_path, potentials):
    """
    Compute total score for one PDB structure.

    Returns:
        total_score (float),
        n_pairs (int)
    """
    chains = parse_pdb_c3_atoms(pdb_path)
    pairs = generate_pairs_from_chains(chains)

    total_score = 0.0
    n_pairs = 0

    for pair_type, d in pairs:
        if d > MAX_DIST:
            continue
        if pair_type not in potentials:
            # should not happen if PAIR_TYPES consistent
            continue

        s = interpolate_score(potentials, pair_type, d)
        total_score += s
        n_pairs += 1

    return total_score, n_pairs

def main():
    parser = argparse.ArgumentParser(
        description="Score an RNA PDB structure using distance-dependent potentials."
    )
    parser.add_argument(
        "--pdb", required=True,
        help="Path to the RNA PDB file to score."
    )
    parser.add_argument(
        "--pot-dir", required=True,
        help="Directory containing AA.txt, AU.txt, ..., GG.txt."
    )

    args = parser.parse_args()

    print(f"Loading potentials from: {args.pot_dir}")
    potentials = load_potentials(args.pot_dir)

    print(f"Scoring structure: {args.pdb}")
    total_score, n_pairs = score_structure(args.pdb, potentials)

    if n_pairs == 0:
        avg_score = 0.0
    else:
        avg_score = total_score / n_pairs

    print("====================================")
    print(f"Number of pairs used   : {n_pairs}")
    print(f"Total score            : {total_score:.4f}")
    print(f"Average score per pair : {avg_score:.4f}")
    print("====================================")

if __name__ == "__main__":
    main()

