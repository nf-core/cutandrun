#!/usr/bin/env bash
# Reproducibly derive and validate all 9 blacklist BED files in assets/blacklists/
# directly from their original upstream sources:
#   1. Nordin et al. (2023) Genome Biology, Suppl. File 2 (MOESM2_ESM.xlsx)
#      sheets hg38, mm10, mm39, T2T
#   2. ENCODE/UCSC hg19 DAC blacklist (wgEncodeDacMapabilityConsensusExcludable.bed.gz)
#   3. UCSC mm39.chromAlias.txt (maps mm39 RefSeq NT_/NW_ accessions to UCSC/Ensembl names)
#
# Usage:
#   ./derive_blacklists.sh [--check]
#
# Options:
#   --check  Compare generated files against assets/blacklists/*.bed without overwriting

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHECK_ONLY=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --check)
            CHECK_ONLY=true
            shift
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
MM39_ALIAS_URL="https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chromAlias.txt"

curl -fsSL "$MOESM2_URL" -o "${TMP_DIR}/13059_2023_3027_MOESM2_ESM.xlsx"
curl -fsSL "$HG19_DAC_URL" -o "${TMP_DIR}/wgEncodeDacMapabilityConsensusExcludable.bed.gz"
curl -fsSL "$MM39_ALIAS_URL" -o "${TMP_DIR}/mm39.chromAlias.txt"

# Extract hg38, mm10, mm39, T2T sheets from MOESM2_ESM.xlsx (stdlib only) and decompress hg19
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
    for target in ("hg38", "mm10", "mm39", "T2T"):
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

# 1. hg19: drop cols 4-6 (name, score, strand) and fix chrM start 1 -> 0 (0..16571)
awk -v OFS='\t' '{
    s = $2
    e = $3
    if ($1 == "chrM" && s == 1) s = 0
    print $1, s, e
}' "${TMP_DIR}/raw_hg19.bed" > "${TMP_DIR}/hg19-blacklist.bed"

# 2. GRCh37: as hg19, with Ensembl contig names and MT clamped to 0..16569 (rCRS length)
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") $1 = "MT"
    s = $2
    e = $3
    if ($1 == "MT") {
        if (s == 1) s = 0
        if (e > 16569) e = 16569
    }
    print $1, s, e
}' "${TMP_DIR}/raw_hg19.bed" > "${TMP_DIR}/GRCh37-blacklist.bed"

# 3. hg38: from Nordin et al. 2023 Suppl. File 2 (sheet hg38)
awk -v OFS='\t' '{print $1, $2, $3}' \
    "${TMP_DIR}/raw_hg38.bed" > "${TMP_DIR}/hg38-blacklist.bed"

# 4. GRCh38: hg38 with Ensembl contig names (matches Homo_sapiens.GRCh38.dna.toplevel.fa)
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
#    and mapping RefSeq NT_/NW_ accessions to UCSC contig names via mm39.chromAlias.txt
awk -F'\t' -v OFS='\t' '
    NR == FNR { if (/^#/) next; if ($5 != "") ucsc[$5] = $1; next }
    {
        if ($1 in ucsc) $1 = ucsc[$1]
        if ($1 == "chrM" && $2 == 1) $2 = 0
        print $1, $2, $3
    }
' "${TMP_DIR}/mm39.chromAlias.txt" "${TMP_DIR}/raw_mm39.bed" > "${TMP_DIR}/mm39-blacklist.bed"

# 8. GRCm39: mm39 with Ensembl contig names (matches Mus_musculus.GRCm39.dna.toplevel.fa),
#    fixing MT start 1 -> 0 and mapping RefSeq NT_/NW_ accessions to Ensembl names
awk -F'\t' -v OFS='\t' '
    NR == FNR { if (/^#/) next; if ($5 != "" && $3 != "") ens[$5] = $3; next }
    {
        if ($1 in ens) $1 = ens[$1]
        else sub(/^chr/, "", $1)
        if ($1 == "M") $1 = "MT"
        if ($1 == "MT" && $2 == 1) $2 = 0
        print $1, $2, $3
    }
' "${TMP_DIR}/mm39.chromAlias.txt" "${TMP_DIR}/raw_mm39.bed" > "${TMP_DIR}/GRCm39-blacklist.bed"

# 9. CHM13: from Nordin et al. 2023 Suppl. File 2 (sheet T2T), fixing chrM start 1 -> 0 (0..16569)
awk -v OFS='\t' '{
    if ($1 == "chrM" && $2 == 1) $2 = 0
    print $1, $2, $3
}' "${TMP_DIR}/raw_T2T.bed" > "${TMP_DIR}/CHM13-blacklist.bed"

check_failed=0
for f in \
    hg19-blacklist.bed \
    GRCh37-blacklist.bed \
    hg38-blacklist.bed \
    GRCh38-blacklist.bed \
    mm10-blacklist.bed \
    GRCm38-blacklist.bed \
    mm39-blacklist.bed \
    GRCm39-blacklist.bed \
    CHM13-blacklist.bed
do
    if $CHECK_ONLY; then
        if diff -u "${SCRIPT_DIR}/${f}" "${TMP_DIR}/${f}"; then
            echo "OK: ${f} matches derived output"
        else
            echo "FAIL: ${f} differs from derived output" >&2
            check_failed=1
        fi
    else
        cp "${TMP_DIR}/${f}" "${SCRIPT_DIR}/${f}"
        echo "Wrote: ${SCRIPT_DIR}/${f}"
    fi
done

# Validate BED3 format, 0-based bounds [0, contig_length), and exact FASTA contig names
validation_failed=0
python3 - "$SCRIPT_DIR" <<'PYEOF' || validation_failed=1
import os
import sys
import urllib.request

bed_dir = sys.argv[1]


def fetch_sizes(url: str) -> dict[str, int]:
    with urllib.request.urlopen(url, timeout=30) as resp:
        text = resp.read().decode("utf-8")
    return {
        line.split("\t")[0]: int(line.split("\t")[1])
        for line in text.splitlines()
        if line.strip()
    }


def validate_file(bed_path: str, sizes: dict[str, int]) -> tuple[int, list[str], list[str]]:
    missing: set[str] = set()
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
            if not contig or contig != contig.strip():
                errors.append(f"line {line_num}: invalid contig name {contig!r}")
                continue
            try:
                if start_s != start_s.strip() or end_s != end_s.strip():
                    raise ValueError("unexpected whitespace")
                start, end = int(start_s), int(end_s)
            except ValueError:
                errors.append(f"line {line_num}: non-integer coordinates ({start_s!r}, {end_s!r})")
                continue
            if contig not in sizes:
                missing.add(contig)
                continue
            contig_len = sizes[contig]
            if start < 0 or end > contig_len or start >= end:
                errors.append(f"line {line_num}: {contig}:{start}-{end} outside [0, {contig_len})")
    if count == 0:
        errors.append("file is empty")
    return count, sorted(missing), errors


igen_hg19 = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg19/Sequence/WholeGenomeFasta/genome.fa.fai"
)
igen_grch37 = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/Ensembl/GRCh37/Sequence/WholeGenomeFasta/genome.fa.fai"
)
igen_hg38 = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/hg38/Sequence/WholeGenomeFasta/genome.fa.fai"
)
igen_grch38_ncbi = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/NCBI/GRCh38/Sequence/WholeGenomeFasta/genome.fa.fai"
)
ens_grch38 = fetch_sizes(
    "https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna_index/Homo_sapiens.GRCh38.dna.toplevel.fa.gz.fai"
)
igen_mm10 = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Mus_musculus/UCSC/mm10/Sequence/WholeGenomeFasta/genome.fa.fai"
)
igen_grcm38 = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Mus_musculus/Ensembl/GRCm38/Sequence/WholeGenomeFasta/genome.fa.fai"
)
ucsc_mm39 = fetch_sizes(
    "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.chrom.sizes"
)
ens_grcm39 = fetch_sizes(
    "https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/dna_index/Mus_musculus.GRCm39.dna.toplevel.fa.gz.fai"
)
igen_chm13 = fetch_sizes(
    "https://ngi-igenomes.s3.amazonaws.com/igenomes/Homo_sapiens/UCSC/CHM13/Sequence/WholeGenomeFasta/genome.fa.fai"
)
ucsc_hs1 = fetch_sizes(
    "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.chrom.sizes"
)

targets = [
    ("hg19-blacklist.bed (iGenomes UCSC hg19)", "hg19-blacklist.bed", igen_hg19),
    ("GRCh37-blacklist.bed (iGenomes Ensembl GRCh37)", "GRCh37-blacklist.bed", igen_grch37),
    ("hg38-blacklist.bed (iGenomes UCSC hg38)", "hg38-blacklist.bed", igen_hg38),
    ("hg38-blacklist.bed (iGenomes NCBI GRCh38)", "hg38-blacklist.bed", igen_grch38_ncbi),
    ("GRCh38-blacklist.bed (Ensembl GRCh38 toplevel)", "GRCh38-blacklist.bed", ens_grch38),
    ("mm10-blacklist.bed (iGenomes UCSC mm10)", "mm10-blacklist.bed", igen_mm10),
    ("GRCm38-blacklist.bed (iGenomes Ensembl GRCm38)", "GRCm38-blacklist.bed", igen_grcm38),
    ("mm39-blacklist.bed (UCSC mm39)", "mm39-blacklist.bed", ucsc_mm39),
    ("GRCm39-blacklist.bed (Ensembl GRCm39 toplevel)", "GRCm39-blacklist.bed", ens_grcm39),
    ("CHM13-blacklist.bed (iGenomes UCSC CHM13)", "CHM13-blacklist.bed", igen_chm13),
    ("CHM13-blacklist.bed (UCSC hs1 / T2T-CHM13v2.0)", "CHM13-blacklist.bed", ucsc_hs1),
]

failed = False
for label, fname, sizes in targets:
    count, missing, errors = validate_file(os.path.join(bed_dir, fname), sizes)
    status = "PASS" if (not missing and not errors) else "FAIL"
    if status == "FAIL":
        failed = True
    print(f"[{status}] {label}: {count}/{count} intervals match" if status == "PASS" else f"[{status}] {label}")
    if missing:
        print(f"  missing contigs: {missing}")
    for err in errors:
        print(f"  error: {err}")

sys.exit(1 if failed else 0)
PYEOF

if [[ $check_failed -ne 0 || $validation_failed -ne 0 ]]; then
    exit 1
fi
