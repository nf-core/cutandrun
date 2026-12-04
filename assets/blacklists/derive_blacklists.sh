#!/usr/bin/env bash
# Reproducibly derive and validate all 8 blacklist BED files in assets/blacklists/
# directly from their original upstream sources:
#   1. Nordin et al. (2023) Genome Biology, Suppl. File 2 (MOESM2_ESM.xlsx)
#      sheets hg38, mm10, mm39
#   2. ENCODE/UCSC hg19 DAC blacklist (wgEncodeDacMapabilityConsensusExcludable.bed.gz)
#
# Usage:
#   ./derive_blacklists.sh [--check] [--cache-dir DIR]
#
# Options:
#   --check          Compare generated files against assets/blacklists/*.bed without overwriting
#   --cache-dir DIR  Cache downloaded source lists and genome contig metadata in DIR

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHECK_ONLY=false
CACHE_DIR=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --check)
            CHECK_ONLY=true
            shift
            ;;
        --cache-dir)
            CACHE_DIR="$2"
            shift 2
            ;;
        *)
            echo "Unknown option: $1" >&2
            exit 1
            ;;
    esac
done

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

MOESM2_URL="https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-023-03027-3/MediaObjects/13059_2023_3027_MOESM2_ESM.xlsx"
HG19_DAC_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/wgEncodeDacMapabilityConsensusExcludable.bed.gz"

fetch_file() {
    local url="$1"
    local filename="$2"
    local dest="${TMP_DIR}/${filename}"
    if [[ -n "$CACHE_DIR" && -f "${CACHE_DIR}/${filename}" ]]; then
        cp "${CACHE_DIR}/${filename}" "$dest"
        return
    fi
    curl -fsSL "$url" -o "$dest"
    if [[ -n "$CACHE_DIR" ]]; then
        mkdir -p "$CACHE_DIR"
        cp "$dest" "${CACHE_DIR}/${filename}"
    fi
}

fetch_file "$MOESM2_URL" "13059_2023_3027_MOESM2_ESM.xlsx"
fetch_file "$HG19_DAC_URL" "wgEncodeDacMapabilityConsensusExcludable.bed.gz"

# Extract hg38, mm10, mm39 sheets from MOESM2_ESM.xlsx (stdlib only) and decompress hg19
python3 - "$TMP_DIR" <<'PYEOF'
import gzip
import os
import sys
import xml.etree.ElementTree as ET
import zipfile

tmp_dir = sys.argv[1]
xlsx_path = os.path.join(tmp_dir, "13059_2023_3027_MOESM2_ESM.xlsx")
ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}

with zipfile.ZipFile(xlsx_path) as zf:
    strings = []
    if "xl/sharedStrings.xml" in zf.namelist():
        sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        for si in sroot.findall("m:si", ns):
            strings.append(
                "".join(
                    t.text or ""
                    for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                )
            )
    wb = ET.fromstring(zf.read("xl/workbook.xml"))
    sheets = [s.attrib["name"] for s in wb.findall(".//m:sheet", ns)]
    for target in ("hg38", "mm10", "mm39"):
        idx = sheets.index(target) + 1
        ws = ET.fromstring(zf.read(f"xl/worksheets/sheet{idx}.xml"))
        out_path = os.path.join(tmp_dir, f"raw_{target}.bed")
        with open(out_path, "w", encoding="utf-8") as out:
            for row in ws.findall(".//m:row", ns):
                vals = []
                for c in row.findall("m:c", ns):
                    t = c.attrib.get("t")
                    v = c.find("m:v", ns)
                    val = v.text if v is not None else ""
                    if t == "s" and val != "":
                        val = strings[int(val)]
                    vals.append(val)
                out.write("\t".join(vals) + "\n")

hg19_gz = os.path.join(tmp_dir, "wgEncodeDacMapabilityConsensusExcludable.bed.gz")
with gzip.open(hg19_gz, "rt", encoding="utf-8") as src, open(
    os.path.join(tmp_dir, "raw_hg19.bed"), "w", encoding="utf-8"
) as dst:
    dst.write(src.read())
PYEOF

# 1. hg19: drop cols 4-6 (name, score, strand) and subtract 1 from start/end
awk -v OFS='\t' '{print $1, $2-1, $3-1}' \
    "${TMP_DIR}/raw_hg19.bed" > "${TMP_DIR}/hg19-blacklist.bed"

# 2. GRCh37: as hg19, with Ensembl contig names and MT end clamped to 16569 (rCRS length)
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") $1 = "MT"
    s = $2 - 1
    e = $3 - 1
    if ($1 == "MT" && e > 16569) e = 16569
    print $1, s, e
}' "${TMP_DIR}/raw_hg19.bed" > "${TMP_DIR}/GRCh37-blacklist.bed"

# 3. hg38: from Nordin et al. 2023 Suppl. File 2 (sheet hg38)
awk -v OFS='\t' '{print $1, $2, $3}' \
    "${TMP_DIR}/raw_hg38.bed" > "${TMP_DIR}/hg38-blacklist.bed"

# 4. GRCh38: hg38 with Ensembl contig names
awk -v OFS='\t' '{
    sub(/^chr(([0-9]+|Un)_)?/, "", $1)
    sub(/_random$/, "", $1)
    sub(/v/, ".", $1)
    if ($1 == "M") $1 = "MT"
    print $1, $2, $3
}' "${TMP_DIR}/raw_hg38.bed" > "${TMP_DIR}/GRCh38-blacklist.bed"

# 5. mm10: from Nordin et al. 2023 Suppl. File 2 (sheet mm10)
awk -v OFS='\t' '{print $1, $2, $3}' \
    "${TMP_DIR}/raw_mm10.bed" > "${TMP_DIR}/mm10-blacklist.bed"

# 6. GRCm38: mm10 with Ensembl contig names
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") $1 = "MT"
    print $1, $2, $3
}' "${TMP_DIR}/raw_mm10.bed" > "${TMP_DIR}/GRCm38-blacklist.bed"

# 7. mm39: from Nordin et al. 2023 Suppl. File 2 (sheet mm39), fixing chrM start 1 -> 0
awk -v OFS='\t' '{
    if ($1 == "chrM" && $2 == 1) $2 = 0
    print $1, $2, $3
}' "${TMP_DIR}/raw_mm39.bed" > "${TMP_DIR}/mm39-blacklist.bed"

# 8. GRCm39: mm39 with Ensembl contig names for primary/MT contigs, fixing MT start 1 -> 0
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") {
        $1 = "MT"
        if ($2 == 1) $2 = 0
    }
    print $1, $2, $3
}' "${TMP_DIR}/raw_mm39.bed" > "${TMP_DIR}/GRCm39-blacklist.bed"

for f in \
    hg19-blacklist.bed \
    GRCh37-blacklist.bed \
    hg38-blacklist.bed \
    GRCh38-blacklist.bed \
    mm10-blacklist.bed \
    GRCm38-blacklist.bed \
    mm39-blacklist.bed \
    GRCm39-blacklist.bed
do
    if $CHECK_ONLY; then
        diff -u "${SCRIPT_DIR}/${f}" "${TMP_DIR}/${f}"
        echo "OK: ${f} matches derived output"
    else
        cp "${TMP_DIR}/${f}" "${SCRIPT_DIR}/${f}"
        echo "Wrote: ${SCRIPT_DIR}/${f}"
    fi
done

# Validate BED3 format, 0-based bounds [0, contig_length), and contig names
python3 - "$SCRIPT_DIR" "$CACHE_DIR" <<'PYEOF'
import json
import os
import sys
import urllib.request

bed_dir = sys.argv[1]
cache_dir = sys.argv[2] or None


def fetch_text(url: str, cache_name: str) -> str:
    cache_path = os.path.join(cache_dir, cache_name) if cache_dir else None
    if cache_path and os.path.exists(cache_path):
        with open(cache_path, encoding="utf-8") as fh:
            return fh.read()
    with urllib.request.urlopen(url, timeout=30) as resp:
        text = resp.read().decode("utf-8")
    if cache_path:
        os.makedirs(cache_dir, exist_ok=True)
        with open(cache_path, "w", encoding="utf-8") as fh:
            fh.write(text)
    return text


def load_ucsc_sizes(genome: str) -> dict[str, int]:
    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/bigZips/{genome}.chrom.sizes"
    return {
        line.split("\t")[0]: int(line.split("\t")[1])
        for line in fetch_text(url, f"{genome}.chrom.sizes").splitlines()
        if line.strip()
    }


def load_ensembl_sizes(url: str, cache_name: str) -> dict[str, int]:
    data = json.loads(fetch_text(url, cache_name))
    return {r["name"]: int(r["length"]) for r in data["top_level_region"]}


def load_mm39_aliases() -> tuple[dict[str, str], dict[str, str]]:
    url = "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chromAlias.txt"
    ucsc_map: dict[str, str] = {}
    ens_map: dict[str, str] = {}
    for line in fetch_text(url, "mm39.chromAlias.txt").splitlines()[1:]:
        cols = line.split("\t")
        if len(cols) >= 5 and cols[4]:
            ucsc_map[cols[4]] = cols[0]
            if cols[2]:
                ens_map[cols[4]] = cols[2]
    return ucsc_map, ens_map


def validate_file(
    bed_path: str, sizes: dict[str, int], aliases: dict[str, str] | None = None
) -> tuple[int, list[str], int, list[str]]:
    missing: set[str] = set()
    refseq: set[str] = set()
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
                refseq.add(contig)
            if resolved not in sizes:
                missing.add(contig)
                continue
            contig_len = sizes[resolved]
            if start < 0 or end > contig_len or start >= end:
                errors.append(f"line {line_num}: {contig}:{start}-{end} outside [0, {contig_len})")
    return count, sorted(missing), len(refseq), errors


hg19_sizes = load_ucsc_sizes("hg19")
hg38_sizes = load_ucsc_sizes("hg38")
mm10_sizes = load_ucsc_sizes("mm10")
mm39_sizes = load_ucsc_sizes("mm39")
mm39_ucsc_aliases, mm39_ens_aliases = load_mm39_aliases()

grch37_sizes = load_ensembl_sizes(
    "https://grch37.rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json",
    "grch37_assembly.json",
)
grch38_sizes = load_ensembl_sizes(
    "https://rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json",
    "grch38_assembly.json",
)
grcm38_sizes = {
    ("MT" if k == "chrM" else k[3:]): v for k, v in mm10_sizes.items() if k.startswith("chr")
}
grcm39_sizes = load_ensembl_sizes(
    "https://rest.ensembl.org/info/assembly/mus_musculus?content-type=application/json",
    "grcm39_assembly.json",
)

targets = [
    ("hg19-blacklist.bed", hg19_sizes, None),
    ("GRCh37-blacklist.bed", grch37_sizes, None),
    ("hg38-blacklist.bed", hg38_sizes, None),
    ("GRCh38-blacklist.bed", grch38_sizes, None),
    ("mm10-blacklist.bed", mm10_sizes, None),
    ("GRCm38-blacklist.bed", grcm38_sizes, None),
    ("mm39-blacklist.bed", mm39_sizes, mm39_ucsc_aliases),
    ("GRCm39-blacklist.bed", grcm39_sizes, mm39_ens_aliases),
]

failed = False
for fname, sizes, aliases in targets:
    count, missing, refseq_n, errors = validate_file(
        os.path.join(bed_dir, fname), sizes, aliases
    )
    status = "PASS" if (not missing and not errors) else "FAIL"
    if status == "FAIL":
        failed = True
    note = f" (RefSeq NT_/NW_ contigs verified via alias: {refseq_n})" if refseq_n else ""
    print(f"[{status}] {fname}: {count} intervals{note}")
    if missing:
        print(f"  missing contigs: {missing}")
    for err in errors:
        print(f"  error: {err}")

sys.exit(1 if failed else 0)
PYEOF
