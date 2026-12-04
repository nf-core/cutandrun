# Blacklist BED files

All blacklist files in `assets/blacklists/` are 3-column, 0-based, half-open (`[start, end)`) BED files.

## Sources and derivation

The files were derived from the pre-PR #288 repository files (commit `6e1125d4`), whose underlying primary sources are:

- **Human (`hg38`, `GRCh38`) and Mouse (`mm10`, `GRCm38`, `mm39`, `GRCm39`)**: Nordin et al. (2023), _The CUT&RUN suspect list of problematic regions of the genome_ ([doi:10.1186/s13059-023-03027-3](https://doi.org/10.1186/s13059-023-03027-3)), Supplementary File 2 (`13059_2023_3027_MOESM2_ESM.xlsx`, sheets `hg38`, `mm10`, `mm39`).
- **Human (`hg19`, `GRCh37`)**: ENCODE/UCSC DAC blacklist (`wgEncodeDacMapabilityConsensusExcludable.bed`).

In commit `6e1125d4`, `hg38-blacklist.bed`, `GRCm38-blacklist.bed`, and `GRCm39-blacklist.bed` matched the Nordin et al. (2023) `hg38`, `mm10`, and `mm39` sheets respectively (except `GRCm38` and `GRCm39` still used `chr`-prefixed UCSC contig names), whereas `GRCh38-blacklist.bed`, `mm10-blacklist.bed`, `mm39-blacklist.bed`, and `GRCh37-blacklist.bed` had coordinates shifted by `+1`.

| Target file            | Source in `6e1125d4`   | Primary source               | Transformation                                                                                                       |
| ---------------------- | ---------------------- | ---------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `hg19-blacklist.bed`   | `hg19-blacklist.bed`   | ENCODE DAC `hg19`            | Drop columns 4–6 (name, score, strand) and shift start/end by `-1` (brings `chrM` from `1..16571` to `0..16570`)     |
| `GRCh37-blacklist.bed` | `hg19-blacklist.bed`   | ENCODE DAC `hg19`            | As `hg19`, strip `chr` prefix, rename `M` to `MT`, and clamp `MT` end to `16569` (Ensembl `GRCh37` rCRS `MT` length) |
| `hg38-blacklist.bed`   | `hg38-blacklist.bed`   | Nordin et al. (`hg38` sheet) | Kept unchanged (already 0-based, UCSC contig names, `chrM` `0..16569`)                                               |
| `GRCh38-blacklist.bed` | `hg38-blacklist.bed`   | Nordin et al. (`hg38` sheet) | Convert UCSC contig names to Ensembl (`chr` / `chr*_` / `_random` stripped, `v` -> `.`, `M` -> `MT`)                 |
| `mm10-blacklist.bed`   | `GRCm38-blacklist.bed` | Nordin et al. (`mm10` sheet) | Kept coordinates (`chrM` `0..16299`) and UCSC contig names                                                           |
| `GRCm38-blacklist.bed` | `GRCm38-blacklist.bed` | Nordin et al. (`mm10` sheet) | Strip `chr` prefix and rename `M` to `MT`                                                                            |
| `mm39-blacklist.bed`   | `GRCm39-blacklist.bed` | Nordin et al. (`mm39` sheet) | Fix `chrM` start `1` -> `0` (`0..16299`); retain `NT_*`/`NW_*` RefSeq contig names from Supplementary File 2         |
| `GRCm39-blacklist.bed` | `GRCm39-blacklist.bed` | Nordin et al. (`mm39` sheet) | Strip `chr` prefix, rename `M` to `MT`, fix `MT` start `1` -> `0` (`0..16299`); retain `NT_*`/`NW_*` names           |

## Reproduction and validation

To verify or regenerate all 8 files from `6e1125d4`:

```bash
chmod +x assets/blacklists/derive_blacklists.sh assets/blacklists/validate_blacklists.py
./assets/blacklists/derive_blacklists.sh --check
```

To verify that every interval is 3-column BED, within `[0, contig_length)`, and matches its reference assembly contigs:

```bash
./assets/blacklists/validate_blacklists.py
```

Note on `mm39-blacklist.bed` and `GRCm39-blacklist.bed`: the 18 unplaced/random contigs (`NT_*` / `NW_*`) retain the NCBI RefSeq accessions from Nordin et al. (2023) Supplementary File 2 (`mm39` sheet); `validate_blacklists.py` maps them via UCSC `mm39.chromAlias.txt` to check bounds against UCSC `mm39` and Ensembl `GRCm39`.
