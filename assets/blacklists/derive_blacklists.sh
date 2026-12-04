#!/usr/bin/env bash
# Reproducibly derive all 8 blacklist BED files in assets/blacklists/
# from the pre-PR #288 repository commit (default: 6e1125d4).
#
# Usage:
#   ./derive_blacklists.sh [--check] [git-ref]
#
# With --check, compares generated output against the current files in
# assets/blacklists/ without overwriting them.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHECK_ONLY=false
if [[ "${1:-}" == "--check" ]]; then
    CHECK_ONLY=true
    shift
fi
GIT_REF="${1:-6e1125d4}"

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

for src in hg19-blacklist.bed hg38-blacklist.bed GRCm38-blacklist.bed GRCm39-blacklist.bed; do
    git show "${GIT_REF}:assets/blacklists/${src}" > "${TMP_DIR}/src_${src}"
done

# 1. hg19: drop cols 4-6 (name, score, strand) and subtract 1 from start/end
awk -v OFS='\t' '{print $1, $2-1, $3-1}' \
    "${TMP_DIR}/src_hg19-blacklist.bed" > "${TMP_DIR}/hg19-blacklist.bed"

# 2. GRCh37: as hg19, with Ensembl contig names and MT end clamped to 16569 (rCRS length)
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") $1 = "MT"
    s = $2 - 1
    e = $3 - 1
    if ($1 == "MT" && e > 16569) e = 16569
    print $1, s, e
}' "${TMP_DIR}/src_hg19-blacklist.bed" > "${TMP_DIR}/GRCh37-blacklist.bed"

# 3. hg38: unchanged from Nordin et al. 2023 Suppl. File 2 (sheet hg38)
awk -v OFS='\t' '{print $1, $2, $3}' \
    "${TMP_DIR}/src_hg38-blacklist.bed" > "${TMP_DIR}/hg38-blacklist.bed"

# 4. GRCh38: hg38 with Ensembl contig names
awk -v OFS='\t' '{
    sub(/^chr(([0-9]+|Un)_)?/, "", $1)
    sub(/_random$/, "", $1)
    sub(/v/, ".", $1)
    if ($1 == "M") $1 = "MT"
    print $1, $2, $3
}' "${TMP_DIR}/src_hg38-blacklist.bed" > "${TMP_DIR}/GRCh38-blacklist.bed"

# 5. mm10: from Nordin et al. 2023 Suppl. File 2 (sheet mm10), already 0-based
awk -v OFS='\t' '{print $1, $2, $3}' \
    "${TMP_DIR}/src_GRCm38-blacklist.bed" > "${TMP_DIR}/mm10-blacklist.bed"

# 6. GRCm38: mm10 with Ensembl contig names
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") $1 = "MT"
    print $1, $2, $3
}' "${TMP_DIR}/src_GRCm38-blacklist.bed" > "${TMP_DIR}/GRCm38-blacklist.bed"

# 7. mm39: from Nordin et al. 2023 Suppl. File 2 (sheet mm39), fixing chrM start 1 -> 0
awk -v OFS='\t' '{
    if ($1 == "chrM" && $2 == 1) $2 = 0
    print $1, $2, $3
}' "${TMP_DIR}/src_GRCm39-blacklist.bed" > "${TMP_DIR}/mm39-blacklist.bed"

# 8. GRCm39: mm39 with Ensembl contig names for primary/MT contigs, fixing MT start 1 -> 0
awk -v OFS='\t' '{
    sub(/^chr/, "", $1)
    if ($1 == "M") {
        $1 = "MT"
        if ($2 == 1) $2 = 0
    }
    print $1, $2, $3
}' "${TMP_DIR}/src_GRCm39-blacklist.bed" > "${TMP_DIR}/GRCm39-blacklist.bed"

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
