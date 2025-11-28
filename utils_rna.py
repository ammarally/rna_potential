#!/usr/bin/env python3
"""
Shared utilities for RNA distance-based potential.

- Parse PDB files and extract C3' atom coordinates per chain
- Build pair types (AA, AU, ..., GG)
- Map distances to bins
"""

import math
from collections import defaultdict

MAX_DIST = 20.0       # Å
N_BINS = 20           # 0–20 Å in 20 bins => 1 Å per bin
BIN_WIDTH = MAX_DIST / N_BINS

# The 10 unordered base pairs
PAIR_TYPES = [
    "AA", "AU", "AC", "AG",
    "UU", "UC", "UG",
    "CC", "CG",
    "GG"
]

def distance(p1, p2):
    """Euclidean distance between two 3D points."""
    return math.sqrt(
        (p1[0] - p2[0]) ** 2 +
        (p1[1] - p2[1]) ** 2 +
        (p1[2] - p2[2]) ** 2
    )

def distance_to_bin(d):
    """
    Map a distance d (Å) into a bin index [0, N_BINS-1].
    Return None if d > MAX_DIST (we ignore such pairs).
    """
    if d < 0.0 or d > MAX_DIST:
        return None
    idx = int(d / BIN_WIDTH)
    if idx >= N_BINS:
        idx = N_BINS - 1
    return idx

def normalize_base(resname):
    """
    Convert residue name from PDB to single-letter base (A, U, C, G).
    Assumes standard RNA naming.
    """
    res = resname.strip().upper()
    if res.startswith("R"):
        res = res[1:]
    if res not in {"A", "U", "C", "G"}:
        return None
    return res

def make_pair_type(base1, base2):
    """
    Make unordered pair type (AU == UA).
    Returns e.g. 'AC', 'GG', etc., or None if invalid.
    """
    if base1 is None or base2 is None:
        return None
    pair = "".join(sorted([base1, base2]))
    if pair in PAIR_TYPES:
        return pair
    return None

def parse_pdb_c3_atoms(pdb_path):
    """
    Parse a PDB file and return a dict:
    {
        chain_id: [
            (seq_idx, base, (x, y, z)),
            ...
        ]
    }

    Only keeps C3' atoms, intrachain.
    seq_idx is the order in the chain (0, 1, 2, ...).
    """
    chains = defaultdict(list)

    with open(pdb_path, "r") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue

            atom_name = line[12:16].strip()
            if atom_name != "C3'":
                continue

            res_name = line[17:20]
            chain_id = line[21].strip()
            base = normalize_base(res_name)
            if base is None:
                continue

            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue

            seq_idx = len(chains[chain_id])
            chains[chain_id].append((seq_idx, base, (x, y, z)))

    return chains

def generate_pairs_from_chains(chains):
    """
    From chains dict returned by parse_pdb_c3_atoms, generate all valid
    intrachain pairs (distance <= 20 Å, separated by >= 3 positions on sequence).

    Returns a list of tuples:
    [
        (pair_type, distance),
        ...
    ]
    """
    pairs = []

    for chain_id, residues in chains.items():
        n = len(residues)
        for i in range(n):
            seq_i, base_i, coord_i = residues[i]
            for j in range(i + 1, n):
                seq_j, base_j, coord_j = residues[j]

                # separated by at least 3 positions on the sequence
                if abs(seq_j - seq_i) < 4:
                    continue

                d = distance(coord_i, coord_j)
                if d > MAX_DIST:
                    continue

                pair_type = make_pair_type(base_i, base_j)
                if pair_type is None:
                    continue

                pairs.append((pair_type, d))

    return pairs

