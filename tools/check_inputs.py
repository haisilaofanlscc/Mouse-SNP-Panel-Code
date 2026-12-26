"""Command line interface for the supplementary input checks."""
import argparse
from pathlib import Path
import numpy as np
from scipy.io import loadmat, savemat
from prepare import check_names, convert, validate


def check_trees(paths, names):
    from ete3 import Tree
    if len(paths) < 2:
        raise ValueError("Provide at least two trees")
    for path in paths:
        labels = Tree(str(path), quoted_node_names=True).get_leaf_names()
        check_names(labels)
        if set(labels) != set(names):
            raise ValueError(f"Tree labels differ from MAT sample IDs: {path}")
    print(f"Validated all leaf labels in {len(paths)} trees")


def check_intervals(path, converted=None):
    data = loadmat(path)
    ids, intervals = data["hgen_id"], data["hgen_line"]
    if not ids.size or intervals.shape != (3, ids.size) or not np.isfinite(intervals).all():
        raise ValueError("Expected a finite 3 x N interval matrix and N IDs")
    if np.any(intervals[1] < 1) or np.any(intervals[2] <= intervals[1]):
        raise ValueError("Invalid hSNP intervals")
    legacy = intervals[0] == 40
    if legacy.any() and converted is None:
        raise ValueError("Check chrX: legacy gff3_to_mat.m represents X as 40. See README.")
    if converted is not None:
        if not legacy.any() or converted.suffix != ".mat":
            raise ValueError("Expected legacy X=40 and a new .mat filename")
        intervals[0, legacy] = ord("X")
        with converted.open("xb") as out:
            savemat(out, {"hgen_id": ids, "hgen_line": intervals})
        print(f"Wrote a separate interval file: {converted}")
    print(f"Checked dimensions and bounds for {ids.size} intervals")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mat", type=Path, help="MAT to check or create")
    p.add_argument("--from-vcf", type=Path, help="Create a new MAT from a PLINK VCF")
    p.add_argument("--samples", type=Path, help="Ordered sample IDs, one per line")
    p.add_argument("--loci", type=int)
    p.add_argument("--trees", nargs="+", type=Path)
    p.add_argument("--intervals", type=Path)
    p.add_argument("--copy-legacy-x", type=Path, help="Write a separate hSNP MAT mapping confirmed GFF X=40 to 88")
    args = p.parse_args()
    order = args.samples.read_text(encoding="utf-8-sig").splitlines() if args.samples else None
    if args.from_vcf:
        convert(args.from_vcf, args.mat, order, args.loci)
    names = validate(args.mat, order, args.loci)
    if args.copy_legacy_x and not args.intervals:
        p.error("--copy-legacy-x requires --intervals")
    if args.intervals:
        check_intervals(args.intervals, args.copy_legacy_x)
    if args.trees:
        check_trees(args.trees, names)
