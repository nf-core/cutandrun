# Blacklist BED files

All blacklist files in `assets/blacklists/` are 3-column, 0-based, half-open (`[start, end)`) BED files whose contig names match their target genome FASTA files.

## Sources and derivation

The files are derived directly from their original upstream sources:

- **Human (`hg38`, `GRCh38`, `CHM13`) and Mouse (`mm10`, `GRCm38`, `mm39`, `GRCm39`)**: Nordin et al. (2023), _The CUT&RUN suspect list of problematic regions of the genome_ ([doi:10.1186/s13059-023-03027-3](https://doi.org/10.1186/s13059-023-03027-3)), Supplementary File 2 (`13059_2023_3027_MOESM2_ESM.xlsx`, sheets `hg38`, `mm10`, `mm39`, `T2T`).
- **Human (`hg19`, `GRCh37`)**: ENCODE/UCSC DAC blacklist (`wgEncodeDacMapabilityConsensusExcludable.bed.gz`).
- **Mouse `mm39` / `GRCm39` scaffold mapping**: UCSC `mm39.chromAlias.txt` (maps the 18 NCBI RefSeq `NT_*` / `NW_*` scaffold accessions in Nordin et al.'s `mm39` sheet to UCSC `chr*` and Ensembl GenBank accessions so all 565 intervals match their target FASTA files).

Relative to the pre-PR #288 repository files (commit `6e1125d4`), `hg38-blacklist.bed`, `GRCm38-blacklist.bed`, and `GRCm39-blacklist.bed` matched the Nordin et al. (2023) `hg38`, `mm10`, and `mm39` sheets respectively (except `GRCm38` and `GRCm39` still used `chr`-prefixed UCSC contig names), and `hg19-blacklist.bed` matched `wgEncodeDacMapabilityConsensusExcludable.bed.gz`, whereas `GRCh38-blacklist.bed`, `mm10-blacklist.bed`, `mm39-blacklist.bed`, and `GRCh37-blacklist.bed` in `6e1125d4` had coordinates shifted by `+1`.

| Target file            | Upstream source              | Transformation                                                                                                                |
| ---------------------- | ---------------------------- | ----------------------------------------------------------------------------------------------------------------------------- |
| `hg19-blacklist.bed`   | ENCODE DAC `hg19`            | Drop columns 4–6 (name, score, strand) and fix `chrM` start `1` -> `0` (`0..16571`)                                           |
| `GRCh37-blacklist.bed` | ENCODE DAC `hg19`            | Strip `chr` prefix, rename `M` to `MT`, fix `MT` start `1` -> `0`, and clamp `MT` end to `16569` (Ensembl `GRCh37` rCRS `MT`) |
| `hg38-blacklist.bed`   | Nordin et al. (`hg38` sheet) | Kept unchanged (already 0-based, UCSC/NCBI contig names, `chrM` `0..16569`)                                                   |
| `GRCh38-blacklist.bed` | Nordin et al. (`hg38` sheet) | Convert UCSC contig names to Ensembl (`chr` / `chr*_` / `_random` stripped, `v` -> `.`, `M` -> `MT`)                          |
| `mm10-blacklist.bed`   | Nordin et al. (`mm10` sheet) | Kept coordinates (`chrM` `0..16299`) and UCSC contig names                                                                    |
| `GRCm38-blacklist.bed` | Nordin et al. (`mm10` sheet) | Strip `chr` prefix and rename `M` to `MT`                                                                                     |
| `mm39-blacklist.bed`   | Nordin et al. (`mm39` sheet) | Fix `chrM` start `1` -> `0` (`0..16299`); map RefSeq `NT_*`/`NW_*` accessions to UCSC contig names via `mm39.chromAlias.txt`  |
| `GRCm39-blacklist.bed` | Nordin et al. (`mm39` sheet) | Strip `chr` prefix, rename `M` to `MT`, fix `MT` start `1` -> `0` (`0..16299`); map `NT_*`/`NW_*` to Ensembl GenBank names    |
| `CHM13-blacklist.bed`  | Nordin et al. (`T2T` sheet)  | Fix `chrM` start `1` -> `0` (`0..16569`); UCSC `chr` contig names matching `T2T-CHM13v2.0` / `hs1`                            |

## Reproduction and validation

To regenerate or verify all 9 files from their upstream sources and validate that every interval is 3-column BED, within `[0, contig_length)`, and matches the target assembly FASTA `.fai` / `chrom.sizes` contigs directly:

```bash
./assets/blacklists/derive_blacklists.sh --check
```
