#!/usr/bin/env python3
"""Annotate binary mouse SNP panel rows with GRCm39 Ensembl rsIDs.

Input is a tab-delimited VCF-like file containing #CHROM, POS, ID, REF, ALT,
QUAL, FILTER, INFO, FORMAT and one 0/1/. column per strain. Output is the flat
table used for public supplementary data. The program deliberately stops if the
reference base matches neither allele or if more than one rsID matches exactly.
"""

from __future__ import annotations

import argparse
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

REST = "https://rest.ensembl.org"


def request_json(url: str, *, attempts: int = 8):
    for attempt in range(attempts):
        req = urllib.request.Request(
            url,
            headers={"Accept": "application/json", "User-Agent": "mouse-panel-rsid-annotation/1.0"},
        )
        try:
            with urllib.request.urlopen(req, timeout=60) as response:
                return json.loads(response.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == attempts - 1:
                raise
            retry_after = float(exc.headers.get("Retry-After", 0) or 0)
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            if attempt == attempts - 1:
                raise
            retry_after = 0
        time.sleep(max(retry_after, min(45.0, 1.5 * (2**attempt))))
    raise RuntimeError("Request failed without an exception")


def annotate(chrom: str, pos: int):
    region = urllib.parse.quote(f"{chrom}:{pos}..{pos}:1", safe=":.")
    seq_url = (
        f"{REST}/sequence/region/mus_musculus/{region}"
        "?coord_system_version=GRCm39"
    )
    reference = request_json(seq_url)["seq"].upper()
    overlap_region = urllib.parse.quote(f"{chrom}:{pos}-{pos}", safe=":-")
    records = request_json(
        f"{REST}/overlap/region/mus_musculus/{overlap_region}?feature=variation"
    )
    return reference, records


def load_cache(path: Path):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def save_cache(path: Path, cache):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(cache, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(temporary, path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cache", type=Path, default=Path("ensembl_cache.json"))
    args = parser.parse_args()
    lines = [line.rstrip("\n") for line in args.input.read_text(encoding="utf-8").splitlines()]
    header_index = next(i for i, line in enumerate(lines) if line.startswith("#CHROM\t"))
    header = lines[header_index].split("\t")
    if header[:9] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]:
        raise ValueError("Unexpected VCF-like header")
    samples = header[9:]
    cache = load_cache(args.cache)
    output_rows = [[
        "Chromosome", "Position_GRCm39", "Marker_ID", "rsID_status", "REF", "ALT",
        "Missing_calls", "Nonmissing_calls", "ALT_count", "Panel_MAF", "Informative", *samples,
    ]]
    for line in lines[header_index + 1:]:
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        chrom = "X" if fields[0] == "23" else fields[0].removeprefix("chr")
        pos = int(fields[1])
        input_ref, input_alt = fields[3].upper(), fields[4].upper()
        calls = fields[9:]
        key = f"{chrom}:{pos}"
        if key not in cache:
            reference, records = annotate(chrom, pos)
            cache[key] = {"reference": reference, "records": records}
            save_cache(args.cache, cache)
            time.sleep(0.08)
        reference = cache[key]["reference"]
        records = cache[key]["records"]
        if reference == input_ref:
            ref, alt, flip = input_ref, input_alt, False
        elif reference == input_alt:
            ref, alt, flip = input_alt, input_ref, True
        else:
            raise RuntimeError(f"{key}: GRCm39 reference {reference} matches neither {input_ref}/{input_alt}")
        normalised_calls = []
        for call in calls:
            if call in ("", "."):
                normalised_calls.append("")
            elif call in ("0", "1"):
                normalised_calls.append(str(1 - int(call)) if flip else call)
            else:
                raise RuntimeError(f"{key}: unsupported genotype {call!r}; expected 0, 1 or .")
        matches = sorted({
            str(record["id"]).lower()
            for record in records
            if record.get("assembly_name") == "GRCm39"
            and str(record.get("id", "")).lower().startswith("rs")
            and len(record.get("alleles", [])) >= 2
            and str(record["alleles"][0]).upper() == ref
            and alt in [str(a).upper() for a in record["alleles"][1:]]
        })
        if len(matches) > 1:
            raise RuntimeError(f"{key}: multiple exact rsID matches require manual review: {matches}")
        if matches:
            marker_id, status = matches[0], "Matched"
        else:
            marker_id, status = f"GRCm39:{chrom}:{pos}:{ref}>{alt}", "Not assigned in Ensembl"
        missing = sum(call == "" for call in normalised_calls)
        nonmissing = len(normalised_calls) - missing
        alt_count = sum(int(call) for call in normalised_calls if call != "")
        alt_frequency = alt_count / nonmissing if nonmissing else 0.0
        maf = min(alt_frequency, 1.0 - alt_frequency) if nonmissing else 0.0
        informative = "Yes" if 0 < alt_count < nonmissing else "No"
        output_rows.append([
            chrom, str(pos), marker_id, status, ref, alt, str(missing), str(nonmissing),
            str(alt_count), f"{maf:.12g}", informative, *normalised_calls,
        ])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join("\t".join(row) for row in output_rows) + "\n", encoding="utf-8")
    print(f"Wrote {len(output_rows) - 1} annotated loci to {args.output}")


if __name__ == "__main__":
    main()
