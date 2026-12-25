"""Calculate an unrooted Robinson-Foulds distance matrix for Newick trees."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from ete3 import Tree


def calculate_rf_distance_matrix(tree_files: list[Path], output_file: Path) -> np.ndarray:
    """Return and write a symmetric matrix of unnormalised unrooted RF distances."""
    if len(tree_files) < 2:
        raise ValueError("At least two Newick tree files are required.")
    missing = [str(path) for path in tree_files if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing tree file(s): " + ", ".join(missing))

    trees = [Tree(str(path), quoted_node_names=True) for path in tree_files]
    names = [path.name for path in tree_files]
    matrix = np.zeros((len(trees), len(trees)), dtype=int)

    for i, first in enumerate(trees):
        for j in range(i + 1, len(trees)):
            rf, max_rf, common_leaves, *_ = first.robinson_foulds(
                trees[j], unrooted_trees=True
            )
            if not common_leaves:
                raise ValueError(f"No common leaf labels: {names[i]} vs {names[j]}")
            matrix[i, j] = matrix[j, i] = int(rf)
            print(f"{names[i]} vs {names[j]}: RF={rf}; maximum RF={max_rf}")

    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open("w", encoding="utf-8", newline="") as handle:
        handle.write("tree\t" + "\t".join(names) + "\n")
        for name, row in zip(names, matrix):
            handle.write(name + "\t" + "\t".join(str(value) for value in row) + "\n")
    return matrix


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trees", nargs="+", type=Path, help="Newick tree files")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("output") / "rf_distance_matrix.tsv",
        help="Output tab-separated matrix",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    calculate_rf_distance_matrix(args.trees, args.output)
