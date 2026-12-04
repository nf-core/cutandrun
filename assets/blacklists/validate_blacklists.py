#!/usr/bin/env python3
"""Validate blacklist BED files for 0-based coordinates, contig names, and contig bounds."""

import argparse
import json
import os
import sys
import urllib.request


def fetch_text(url: str, cache_path: str | None) -> str:
    if cache_path and os.path.exists(cache_path):
        with open(cache_path, encoding="utf-8") as fh:
            return fh.read()
    with urllib.request.urlopen(url, timeout=30) as resp:
        text = resp.read().decode("utf-8")
    if cache_path:
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        with open(cache_path, "w", encoding="utf-8") as fh:
            fh.write(text)
    return text


def load_ucsc_sizes(genome: str, cache_dir: str | None) -> dict[str, int]:
    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/bigZips/{genome}.chrom.sizes"
    cache = os.path.join(cache_dir, f"{genome}.chrom.sizes") if cache_dir else None
    sizes: dict[str, int] = {}
    for line in fetch_text(url, cache).splitlines():
        if not line.strip():
            continue
        contig, length = line.split("\t")[:2]
        sizes[contig] = int(length)
    return sizes


def load_ensembl_sizes(url: str, cache_name: str, cache_dir: str | None) -> dict[str, int]:
    cache = os.path.join(cache_dir, cache_name) if cache_dir else None
    data = json.loads(fetch_text(url, cache))
    return {region["name"]: int(region["length"]) for region in data["top_level_region"]}


def load_mm39_refseq_aliases(cache_dir: str | None) -> dict[str, str]:
    url = "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chromAlias.txt"
    cache = os.path.join(cache_dir, "mm39.chromAlias.txt") if cache_dir else None
    aliases: dict[str, str] = {}
    lines = fetch_text(url, cache).splitlines()
    for line in lines[1:]:
        cols = line.split("\t")
        if len(cols) >= 5 and cols[4]:
            aliases[cols[4]] = cols[0]
    return aliases


def validate_file(
    bed_path: str,
    sizes: dict[str, int],
    aliases: dict[str, str] | None = None,
) -> tuple[int, list[str], list[str], list[str]]:
    missing_contigs: set[str] = set()
    refseq_contigs: set[str] = set()
    errors: list[str] = []
    count = 0

    with open(bed_path, encoding="utf-8") as fh:
        for line_num, raw in enumerate(fh, 1):
            count += 1
            parts = raw.rstrip("\n").split("\t")
            if len(parts) != 3:
                errors.append(f"line {line_num}: expected 3 columns, got {len(parts)}")
                continue
            contig, start_s, end_s = parts
            start, end = int(start_s), int(end_s)

            resolved = contig
            if contig not in sizes and aliases and contig in aliases:
                resolved = aliases[contig]
                refseq_contigs.add(contig)

            if resolved not in sizes:
                missing_contigs.add(contig)
                continue

            contig_len = sizes[resolved]
            if start < 0 or end > contig_len or start >= end:
                errors.append(
                    f"line {line_num}: {contig}:{start}-{end} outside [0, {contig_len})"
                )

    return count, sorted(missing_contigs), sorted(refseq_contigs), errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cache-dir",
        default=None,
        help="Optional directory to cache downloaded chrom.sizes / assembly metadata",
    )
    args = parser.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))

    hg19_sizes = load_ucsc_sizes("hg19", args.cache_dir)
    hg38_sizes = load_ucsc_sizes("hg38", args.cache_dir)
    mm10_sizes = load_ucsc_sizes("mm10", args.cache_dir)
    mm39_sizes = load_ucsc_sizes("mm39", args.cache_dir)
    mm39_aliases = load_mm39_refseq_aliases(args.cache_dir)

    grch37_sizes = load_ensembl_sizes(
        "https://grch37.rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json",
        "grch37_assembly.json",
        args.cache_dir,
    )
    grch38_sizes = load_ensembl_sizes(
        "https://rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json",
        "grch38_assembly.json",
        args.cache_dir,
    )
    grcm38_sizes = {
        ("MT" if k == "chrM" else k[3:]): v
        for k, v in mm10_sizes.items()
        if k.startswith("chr")
    }
    grcm39_sizes = load_ensembl_sizes(
        "https://rest.ensembl.org/info/assembly/mus_musculus?content-type=application/json",
        "grcm39_assembly.json",
        args.cache_dir,
    )
    grcm39_aliases: dict[str, str] = {}
    if mm39_aliases:
        url = "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chromAlias.txt"
        cache = os.path.join(args.cache_dir, "mm39.chromAlias.txt") if args.cache_dir else None
        for line in fetch_text(url, cache).splitlines()[1:]:
            cols = line.split("\t")
            if len(cols) >= 5 and cols[4] and cols[2]:
                grcm39_aliases[cols[4]] = cols[2]

    targets = [
        ("hg19-blacklist.bed", hg19_sizes, None),
        ("GRCh37-blacklist.bed", grch37_sizes, None),
        ("hg38-blacklist.bed", hg38_sizes, None),
        ("GRCh38-blacklist.bed", grch38_sizes, None),
        ("mm10-blacklist.bed", mm10_sizes, None),
        ("GRCm38-blacklist.bed", grcm38_sizes, None),
        ("mm39-blacklist.bed", mm39_sizes, mm39_aliases),
        ("GRCm39-blacklist.bed", grcm39_sizes, grcm39_aliases),
    ]

    failed = False
    for fname, sizes, aliases in targets:
        path = os.path.join(script_dir, fname)
        count, missing, refseq, errors = validate_file(path, sizes, aliases)
        status = "PASS" if (not missing and not errors) else "FAIL"
        if status == "FAIL":
            failed = True
        note = f" (RefSeq NT_/NW_ contigs verified via alias: {len(refseq)})" if refseq else ""
        print(f"[{status}] {fname}: {count} intervals{note}")
        if missing:
            print(f"  missing contigs: {missing}")
        for err in errors:
            print(f"  error: {err}")

    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
