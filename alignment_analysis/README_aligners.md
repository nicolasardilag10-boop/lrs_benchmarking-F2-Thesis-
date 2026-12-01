# Long-Read Alignment Summary

This directory contains the script used to create one combined alignment
summary table for Oxford Nanopore (ONT) and PacBio HiFi reads.

The script summarizes results from the following aligners:

| Read technology | Aligners/configurations |
|---|---|
| ONT | minimap2, pbmm2, VACMap and VG Giraffe |
| PacBio HiFi | minimap2, pbmm2, VACMap and VG Giraffe |

The script does not run the aligners. It reads the statistics files that have
already been generated and combines them into a single TSV table.

## Repository and server locations

The script is version-controlled in the repository:

```text
lrs_benchmarking/
└── alignment_analysis/
    ├── scripts/
    │   └── build_alignment_summary.py
    ├── tables/
    │   ├── alignment_summary.tsv
    │   ├── *.samtools_stats.txt
    │   ├── *.stats.txt
    │   └── *.stats
    └── README.md
```

The alignment files and additional statistics are stored on the UKW server:

```text
/data/genmedbfx/schilling_m/repos/lrs_benchmarking/
├── cram/
│   ├── *.cram
│   ├── *.cram.crai
│   ├── *.cram.stats
│   ├── *.cram.flagstat
│   └── *.cram.idxstats
└── alignment_analysis/
    └── tables/
        ├── *.samtools_stats.txt
        ├── *.stats.txt
        └── alignment_summary.tsv
```

The script searches recursively in both:

```text
alignment_analysis/tables/
cram/
```

When executed on the server, these paths correspond to:

```text
/data/genmedbfx/schilling_m/repos/lrs_benchmarking/alignment_analysis/tables/
/data/genmedbfx/schilling_m/repos/lrs_benchmarking/cram/
```

Large CRAM, CRAI and FASTQ files should remain on the server and should not be
committed to GitHub. The script, README and final summary table can be tracked
in the repository.

## Input files

The script reads `samtools stats` reports containing records that begin with
`SN` and have the following structure:

```text
SN\tmetric name:\tvalue
```

It recognizes statistics files ending in:

```text
*.samtools_stats.txt
*.cram.stats
*.stats.txt
*.stats
```

The sample and technology are detected from the filename. The filename should
contain `HG002`, `HG003` or `HG004`, and either `.ont.` or `.pb.`.

## Supported filename patterns

The script recognizes these method tags:

```text
mm2-ont        minimap2 using the ONT preset
mm2-pb         minimap2 using the PacBio HiFi preset
pbmm2-ont      pbmm2 using the ONT/SUBREAD configuration
pbmm2-subread  pbmm2 using the ONT/SUBREAD configuration
pbmm2-ccs      pbmm2 using the PacBio CCS configuration
vacmap-ont     VACMap for ONT reads
vacmap-pb      VACMap for PacBio reads
vg-ont         VG Giraffe for ONT reads
vg-pb          VG Giraffe for PacBio reads
```

Examples of valid files are:

```text
HG002.ont.1k.mm2-ont.samtools_stats.txt
HG002.pb.1k.pbmm2-ccs.samtools_stats.txt
HG003.ont.30x.vacmap-ont.cram.stats
HG004.pb.30x.vg-pb.cram.stats
```

The script infers the aligner, preset and configuration from the method tag.
For example:

| Method tag | Aligner | Preset | Configuration |
|---|---|---|---|
| `mm2-ont` | minimap2 | `map-ont` | `mm2-ont` |
| `mm2-pb` | minimap2 | `map-hifi` | `mm2-pb` |
| `pbmm2-subread` | pbmm2 | `SUBREAD` | `pbmm2-ont` |
| `pbmm2-ccs` | pbmm2 | `CCS/HIFI` | `pbmm2-pb` |
| `vacmap-ont` | VACMap | `vacmap-ont` | `vacmap-ont` |
| `vacmap-pb` | VACMap | `vacmap-pb` | `vacmap-pb` |
| `vg-ont` | VG Giraffe | `vg-ont` | `vg-ont` |
| `vg-pb` | VG Giraffe | `vg-pb` | `vg-pb` |

## File-selection behavior

The script creates one row for each combination of:

```text
sample × read technology × alignment method
```

If multiple statistics files describe the same combination, the script keeps
one file. A filename containing `.1k.` is preferred over another filename for
the same sample, technology and method. Therefore, do not keep production and
test files with indistinguishable naming if both should be included in the
same comparison.

If a statistics file does not contain a recognized sample, technology or method
tag, it is skipped. A warning is printed when a selected statistics file lacks
the required `raw total sequences` or `reads mapped` fields.

## Output file

The script writes:

```text
alignment_analysis/tables/alignment_summary.tsv
```

Each row represents one available sample/technology/aligner combination. The
current output columns are:

| Column | Description |
|---|---|
| `sample` | HG002, HG003 or HG004. |
| `read_technology` | ONT or PacBio. |
| `aligner` | minimap2, pbmm2, VACMap or VG Giraffe. |
| `preset` | Alignment preset used. |
| `configuration` | Internal method tag used for sorting and identification. |
| `statistics_file` | Relative path to the statistics report. |
| `raw_total_sequences` | Total reads included in the statistics report. |
| `reads_mapped` | Reads with an alignment. |
| `reads_unmapped` | Reads without an alignment. |
| `mapped_reads_percent` | Mapped reads divided by total reads, multiplied by 100. |
| `total_length` | Total length of the input reads. |
| `bases_mapped` | Read bases assigned to mapped alignments. |
| `bases_mapped_cigar` | Bases represented by aligned CIGAR operations. |
| `mapped_bases_percent` | Mapped bases divided by total read bases, multiplied by 100. |
| `mismatches` | Mismatching aligned bases reported by `samtools stats`. |
| `error_rate` | Error rate reported by `samtools stats`. |
| `error_percent` | Error rate multiplied by 100. |
| `insertions` | Reserved output field; currently not extracted from the `SN` section. |
| `deletions` | Reserved output field; currently not extracted from the `SN` section. |
| `average_length` | Average read length. |
| `maximum_length` | Maximum read length. |
| `non_primary_alignments` | Non-primary alignments reported by `samtools stats`. |

The current script does not yet calculate MQ0 reads, MAPQ distributions,
secondary alignments, supplementary alignments, soft-clipped bases, coverage,
runtime or peak RAM. Those metrics require additional BAM/CRAM parsing,
coverage files or workflow benchmark files and should be added as separate
columns only after the corresponding extraction code is implemented.

Likewise, `insertions` and `deletions` are currently written as empty values.
They should not be interpreted as zero.

## Running the script on the UKW server

Copy or pull the script into the repository and run it from the server
repository root:

```bash
cd /data/genmedbfx/schilling_m/repos/lrs_benchmarking

python3 alignment_analysis/scripts/build_alignment_summary.py \
    --project /data/genmedbfx/schilling_m/repos/lrs_benchmarking \
    --out /data/genmedbfx/schilling_m/repos/lrs_benchmarking/alignment_analysis/tables/alignment_summary.tsv
```

The command reads all available statistics for minimap2, pbmm2, VACMap and VG
from the server and writes one combined table. It does not run any aligner and
does not modify the CRAM files.

If the script is run from the server repository root, the shorter command is:

```bash
python3 alignment_analysis/scripts/build_alignment_summary.py
```

The explicit `--project` and `--out` options are recommended because they make
the input and output locations unambiguous.

## Checking the output

```bash
test -s alignment_analysis/tables/alignment_summary.tsv
head -n 2 alignment_analysis/tables/alignment_summary.tsv
column -t -s $'\t' alignment_analysis/tables/alignment_summary.tsv | less -S
```

To check the number of rows and the detected aligners:

```bash
python3 - <<'PY'
import csv

path = "alignment_analysis/tables/alignment_summary.tsv"
with open(path, newline="", encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

print(f"Rows: {len(rows)}")
print(sorted({row["aligner"] for row in rows}))
for row in rows:
    print(row["sample"], row["read_technology"], row["aligner"])
PY
```

## Local test

For a local test, the same script can scan a local clone or a small test
fixture. Provide the local repository explicitly:

```bash
cd ~/lrs_benchmarking_wgs_clean

python3 alignment_analysis/scripts/build_alignment_summary.py \
    --project ~/lrs_benchmarking_wgs_clean \
    --out ~/lrs_benchmarking_wgs_clean/alignment_analysis/tables/alignment_summary.tsv
```

The local test only detects files that are present locally. It cannot include
server-only CRAM or statistics files.

## Interpretation

Mapping percentage describes how many reads align, while mapped-base percentage
describes how much read sequence is represented in alignments. Mismatches and
error rate describe alignment disagreement with the reference. Non-primary
alignments indicate that additional alignments were reported for some reads.

These metrics should be compared across the same sample, technology, reference,
read subset and filtering policy. A high mapping percentage alone does not prove
that an aligner is more accurate. The complete TSV should be retained as the
source table for downstream plots and statistical comparisons.
