"""Prepare PLINK-exported mouse SNPs for the original MATLAB screening script."""
import gzip
from pathlib import Path
import re

import numpy as np
from scipy.io import loadmat, savemat


def check_names(names):
    if len(names) < 3 or len(set(names)) != len(names) or any(not s or s.strip() != s for s in names):
        raise ValueError("Expected at least three unique nonempty sample IDs without outer spaces")


def encode(gt):
    alleles = re.split(r"[|/]", gt)
    if len(alleles) not in (1, 2) or set(alleles) - {"0", "1", "."}:
        raise ValueError("Unsupported biallelic GT: " + gt)
    if "." in alleles:
        if set(alleles) != {"."}:
            raise ValueError("Resolve partial missing calls before conversion: " + gt)
        return 0.5
    return float(all(a == "1" for a in alleles))


def convert(source, target, order=None, loci=None):
    names = None
    calls, coords, refs, alts = [], [], [], []
    seen = set()
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="utf-8-sig") as handle:
        for line_no, line in enumerate(handle, 1):
            if line.startswith("##") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if f[0] == "#CHROM":
                if names is not None or f[:9] != "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split():
                    raise ValueError("Invalid or duplicate header")
                names = f[9:]
                check_names(names)
                if order is not None and names != order:
                    raise ValueError("Sample names or order differ from the expected list")
                continue
            if names is None or len(f) != 9 + len(names):
                raise ValueError(f"Missing header or wrong column count at line {line_no}")
            chrom = f[0].removeprefix("chr")
            if chrom in ("X", "23"):
                chrom = str(ord("X"))  # PhylogeneticsTree.m tests chrom(k)=='X'
            elif chrom not in map(str, range(1, 20)):
                raise ValueError(f"Line {line_no}: expected 1-19 or X (23 for the recorded PLINK convention)")
            key = (int(chrom), int(f[1]))
            ref, alt = f[3:5]
            if key in seen or key[1] <= 0 or not re.fullmatch("[ACGT]{2}", ref+alt) or ref == alt:
                raise ValueError(f"Duplicate position or invalid SNP at line {line_no}")
            seen.add(key)
            fmt = f[8].split(":")
            if fmt.count("GT") != 1:
                raise ValueError(f"Expected one GT field at line {line_no}")
            col = fmt.index("GT")
            try:
                calls.append([encode(s.split(":")[col]) for s in f[9:]])
            except (IndexError, ValueError) as exc:
                raise ValueError(f"Check GT at line {line_no}: {exc}") from exc
            coords.append(key)
            refs.append(ref)
            alts.append(alt)
    if not calls or (loci is not None and len(calls) != loci):
        raise ValueError(f"Unexpected locus count: {len(calls)}")
    if target.suffix != ".mat":
        raise ValueError("Choose a .mat output")
    target.parent.mkdir(parents=True, exist_ok=True)
    chrom, pos = np.asarray(coords, dtype=float).T
    with target.open("xb") as out:
        savemat(out, dict(snpv=np.asarray(calls, dtype=float), chrom=chrom, snpp=pos,
                          snpREF="".join(refs), snpALT="".join(alts),
                          SampleName=np.asarray(names, dtype=object)), oned_as="row")
    validate(target, names, len(calls))


def validate(path, order=None, loci=None):
    mat = loadmat(path, chars_as_strings=False)
    for key in ("snpv", "chrom", "snpp", "snpREF", "snpALT", "SampleName"):
        if key not in mat:
            raise ValueError("Missing variable: " + key)
    values = mat["snpv"]
    n, m = values.shape
    if not n or (loci is not None and n != loci) or values.dtype.kind != "f" or not np.isin(values, [0, 0.5, 1]).all():
        raise ValueError("Check matrix size, type or genotype states")
    samples = mat["SampleName"]
    if samples.dtype.kind != "O" or samples.size != m:
        raise ValueError("Expected one MATLAB cell per sample")
    names = ["".join(s.ravel()) for s in samples.ravel()]
    check_names(names)
    if order is not None and names != order:
        raise ValueError("Unexpected sample order")
    ch, pos, ref, alt = [mat[k].ravel() for k in ("chrom", "snpp", "snpREF", "snpALT")]
    if any(len(a) != n for a in (ch, pos, ref, alt)):
        raise ValueError("Locus metadata length mismatch")
    if not np.isin(ch, [*range(1,20), ord("X")]).all() or not np.all(np.isfinite(pos) & (pos >= 1) & (pos == np.floor(pos))):
        raise ValueError("Invalid coordinates or chromosome encoding")
    if len(set(zip(ch, pos))) != n or np.any(ref == alt) or any(not np.isin(a,list("ACGT")).all() for a in (ref,alt)):
        raise ValueError("Duplicate coordinate or invalid allele")
    print(f"Validated {n} loci x {m} samples")
    return names
