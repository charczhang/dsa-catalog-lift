# GRCh38 region annotations

Used only to label loci in step 4 (`region_types` column: `segdup`, `satellite`). They never remove a locus.

| File | Source (UCSC GRCh38 database table) | Lines |
|---|---|---|
| `GRCh38_segdups_ucsc.bed` | `genomicSuperDups` (segmental duplications): chrom, start, end, other copy (`chrom:start`), score, strand | 69,894 |
| `GRCh38_satellites_ucsc.bed` | `rmsk` (RepeatMasker), rows with `repClass` = `Satellite`: chrom, start, end, repeat name, Smith-Waterman score, strand | 9,133 |

These are the files used in the study. `scripts/make_annotation_beds.sh <dir>` rebuilds them from
https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/. On 2026-12-01 it produced the same lines in a different
order. Line order does not matter to the pipeline.
