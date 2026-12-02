#!/bin/bash
# Rebuild the GRCh38 region annotations used for step 4 labels (segdup, satellite) from the UCSC GRCh38 database tables.
#
# Usage: bash scripts/make_annotation_beds.sh <output directory>
#
# Output (BED6, as shipped in annotations/):
#   GRCh38_segdups_ucsc.bed     genomicSuperDups: chrom, chromStart, chromEnd, name (other copy, chrom:start), score, strand
#   GRCh38_satellites_ucsc.bed  rmsk rows with repClass "Satellite": genoName, genoStart, genoEnd, repName, swScore, strand
#
# The shipped files contain the same lines as this script's output (checked on 2026-12-01; line order differs, which
# does not affect the pipeline). The UCSC tables may be updated over time.

set -eo pipefail
out=${1:?usage: bash scripts/make_annotation_beds.sh <output directory>}
mkdir -p "${out}"
url=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database

# genomicSuperDups.txt.gz columns: bin chrom chromStart chromEnd name score strand ...
curl -fsSL "${url}/genomicSuperDups.txt.gz" | gzip -dc \
    | awk -F'\t' -v OFS='\t' '{print $2, $3, $4, $5, $6, $7}' \
    | sort -k1,1 -k2,2n > "${out}/GRCh38_segdups_ucsc.bed"

# rmsk.txt.gz columns: bin swScore milliDiv milliDel milliIns genoName genoStart genoEnd genoLeft strand repName
#                      repClass repFamily ...
curl -fsSL "${url}/rmsk.txt.gz" | gzip -dc \
    | awk -F'\t' -v OFS='\t' '$12 == "Satellite" {print $6, $7, $8, $11, $2, $10}' \
    | sort -k1,1 -k2,2n > "${out}/GRCh38_satellites_ucsc.bed"

wc -l "${out}"/GRCh38_segdups_ucsc.bed "${out}"/GRCh38_satellites_ucsc.bed
