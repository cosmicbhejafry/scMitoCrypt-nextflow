Here's a reference list, by number of files per SRR after `fastq-dump --split-files`.

## 1 FASTQ

| Contents | Clue | Action |
|---|---|---|
| BAM-only submission (aligned cDNA) | "Original format" on SRA is a `.bam` | `bamtofastq` on the original BAM |
| R1 and R2 uploaded as **separate SRRs** | one SRR ~28bp, its partner ~90bp | pair the SRRs by hand |
| R1+R2 **joined** in one read | length ≈ 28 + 90 = 118 (or 26 + 98) | split at position 28 (or 26) |
| R2 only (no barcodes) | ~90bp, no partner SRR | unusable, drop |

## 2 FASTQ, the most common

| Contents | Clue | Action |
|---|---|---|
| R1 + R2 (standard) | 26/28bp + longer | normal |
| R1 + R2 in **swapped order** | `_1` is the long one | assign by content, not by name |
| R1 + R2, **same length** (e.g. 150/150) | length can't separate them | whitelist test (below) |
| Non-10x paired-end (Smart-seq, Drop-seq...) | neither file matches the whitelist | not 10x, drop or handle separately |

## 3 FASTQ

| Contents | Clue | Action |
|---|---|---|
| I1 + R1 + R2, **in any order** | one file 8 or 10bp | drop the index file, then treat as 2 FASTQ |

## 4 FASTQ

| Contents | Clue | Action |
|---|---|---|
| I1 + I2 + R1 + R2 (dual index) | two files of 8/10bp | drop both index files, then treat as 2 FASTQ |
| scATAC (I1 + R1 + R2 + R3) | a 16bp file (barcode) + two ~50bp files | not scRNA; out of scope for now |

## Validation checks, cheap, on the first ~10k reads per file

1. **Maximum read length per file.** Index = 8/10, R1 = 26/28, R2 = the longest (usually ≥ 50).
2. **10x whitelist match:** the fraction of reads whose first 16bp are in the 10x barcode list. The real R1 is ~90%; everything else ~0%. This works when lengths are ambiguous and also tells you v2 vs v3.
3. **PolyT after the barcode+UMI**, for long R1s: in a 150bp R1, bases ~29–40 are mostly T. That confirms it's R1 and shows where to trim.
4. **Equal read counts** across the files of one SRR. Always true from `fastq-dump`; if not, a file is truncated or corrupt.

**Rule for the rename step:** after dropping index files, there must be **exactly one** file that passes as R1 and **exactly one** R2. Anything else, **fail** with the lengths and match rates in the error message. Don't guess.

For your manual SRA check at the metadata stage, the two things to look at are **spot length** (1 file at 118bp → joined; ~90bp → R2-only or a separated pair) and the **"Original format"** files.

---

Most of the file-count list above still applies, since 5' libraries use the same R1/R2/I1 layout. The differences are in what R1 contains, which chemistry to pass, and the extra VDJ libraries.

## How 5' differs from 3'

| | 3' | 5' |
|---|---|---|
| R1 minimum | 16bp barcode + 10/12bp UMI → **26/28bp** | same, **26bp** (5' v1/v2) or **28bp** (5' v3 / GEM-X) |
| What follows the UMI in R1 | **polyT** | **TSO** (template switch oligo, `TTTCTTATATGGG`), then cDNA |
| Long R1 (e.g. 150bp) | barcode + UMI + polyT; don't align it | barcode + UMI + TSO + **cDNA**; Cell Ranger *does* use it (paired-end mode) |
| Barcode whitelist | v2: 737K / v3: 3M | 5' v1/v2 use the **same 737K list as 3' v2**; 5' v3 has its own list |
| Cell Ranger `--chemistry` | `SC3Pv2`, `SC3Pv3` | `SC5P-PE`, `SC5P-R2` (and `-v3` versions) |

The consequence: **read length and the whitelist can't tell 3' v2 from 5'**. Both have a 26bp R1 matching the 737K list.

## Extra validation checks for 5'

1. **PolyT vs TSO after the UMI.** Only works when R1 is longer than 26/28bp. Mostly T → 3'. Starts with the TSO sequence → 5'. That confirms the assay and the chemistry.
2. **With a short R1, rely on metadata and Cell Ranger.** Cell Ranger's auto-detection separates 3' from 5' by read orientation after mapping, which usually works. If it fails, pass `--chemistry SC5P-R2` (short R1) or `SC5P-PE` (long R1) based on the metadata.
3. **Put the assay in the samplesheet.** A column like `assay: 3p/5p` makes it an explicit, checked decision rather than an inference.

## The main 5' trap: VDJ libraries

5' datasets often include **TCR/BCR (VDJ) libraries**, and sometimes feature barcoding (ADT), under the same GSM as separate SRRs. They look like normal R1/R2 pairs with the same 26bp R1 and the same whitelist, so the file checks won't catch them. The rename step would happily merge them with GEX as "extra lanes", and the GEX results would be quietly contaminated.

To catch them:
- **Metadata:** check library strategy and the run titles (`VDJ`, `TCR`, `BCR`, `ADT`, `HTO`) and set a `library_type` column. Only `gex` goes to `cellranger count`.
- **Cheap check on the data:** VDJ R2 reads map mostly to TCR/IG constant regions, and a VDJ library run through `cellranger count` gives a very low "reads mapped to transcriptome" and very few genes per cell. The metrics check after alignment would flag it.
