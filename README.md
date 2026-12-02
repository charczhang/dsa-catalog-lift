# Direct-alignment lift of a GRCh38 tandem repeat catalog to donor-specific assembly haplotypes (v1.0)

This Snakemake pipeline places each locus of a GRCh38 tandem repeat (TR) catalog on each haplotype of a donor-specific
assembly (DSA), so that TRGT can genotype reads aligned to the DSA. Loci that cannot be placed reliably are **flagged
with a reason and get no coordinate**.

Each DSA haplotype is processed separately (GRCh38 vs. haplotype 1, GRCh38 vs. haplotype 2). A donor's results
therefore do not depend on other donors. The pipeline writes one catalog per haplotype, and combining the two
haplotypes is left to downstream analysis.

## Contents

| Path | Contents |
|---|---|
| `snakemake/Snakefile` | The workflow. Its header lists every output and config key. |
| `scripts/` | Python scripts called by the rules (one per step), and `make_annotation_beds.sh` (see `annotations/`) |
| `configs/example.yaml` | Run configuration with placeholder paths and the settings used in the study |
| `configs/resources.yaml` | Threads, memory, runtime and Slurm partition for each rule |
| `run_snakemake.slurm` | Slurm controller job |
| `annotations/` | GRCh38 segmental duplication and satellite BEDs (UCSC), used for information-only region labels |
| `alignment_summary_columns.txt` | Column definitions of `alignment_summary.tsv` |
| `environment.yml` | Software versions used in the study |

## Installation

```bash
conda env create -f environment.yml
conda activate dsa-catalog-lift
```

| Software | Version used |
|---|---|
| minimap2 | 2.31-r1302 |
| samtools | 1.24 |
| Snakemake | 9.27.1, with snakemake-executor-plugin-slurm 2.8.0 |
| Python | 3.14.8, with numpy 2.5.4 (the scripts otherwise use only the standard library) |

## Inputs

- **GRCh38 FASTA** (`GRCh38_fa`), uncompressed (not `.gz`), with a `samtools faidx` index next to it. The study used
  GRCh38 without alt contigs.
- **Catalog BED** (`catalog_bed`) in TRGT format, tab-separated: `chrom`, `start`, `end`,
  `ID=<id>;MOTIFS=<m1>[,<m2>...];STRUC=<TR>`, with `ID=` first in the fourth column and a unique ID for every locus.

  The catalog used in this study is the GRCh38 short tandem repeat (STR) catalog of Hujoel et al.
  (2026), *Nature* 650, 920–929 (https://doi.org/10.1038/s41586-025-09886-z), which comprises 2–6-bp autosomal STRs
  that are polymorphic in the 1000 Genomes EUR population, together with 18 disease-associated STRs, for a total of
  356,131 loci. It was shared with us directly by the study's authors; to obtain it, contact the authors of
  Hujoel et al.
- **DSA haplotype FASTAs** (`dsas`): for each DSA, the paths of its two haplotype FASTAs (uncompressed), listed
  explicitly. The sample name is used in output folder and file names:

  ```yaml
  dsas:
    SAMPLE_A:
      haplotype1: /path/to/SAMPLE_A.hap1.fa
      haplotype2: /path/to/SAMPLE_A.hap2.fa
  ```

  If the contig names follow PanSN (`<sample>#<haplotype>#<contig>`), the pipeline checks that a file listed as
  `haplotype1` has `#1#` contigs (and `haplotype2` has `#2#`), and stops if the two are swapped. File labels such as
  hapX/hapY don't always correspond to haplotype 1/2. To see which haplotype a FASTA holds, look at its first contig
  name: `head -1 <FASTA>` (e.g. `>SAMPLE_A#1#haplotype1-0000001` is haplotype 1).

Chromosome names must be the same in the GRCh38 FASTA, the catalog and the annotation BEDs (the shipped annotations
use `chr1`, `chr2`, ...).

The pipeline builds everything else, including the GRCh38 minimap2 indexes (asm5 and map-hifi, about 5.8 GB each),
the GRCh38 gap list and the catalog flanks. These are written once to `reference/` and shared by all runs.

## Running

1. Copy `configs/example.yaml` to `configs/<run>.yaml`, set `run_name`, and replace the `/path/to/...` entries with
   absolute paths. Leave the settings blocks unchanged to reproduce the study.
2. Set the Slurm partitions for your cluster:
   - `configs/resources.yaml`: each step's `slurm_partition`, the `partition_limits` (maximum CPUs, memory and run
     time of each partition) and the `fallback_partition`;
   - `run_snakemake.slurm`: the controller job's own `#SBATCH --partition` line (it needs a partition that allows
     the controller's 2-day time limit).

   Without Slurm, skip this step.
3. Dry run from the pipeline directory:
   ```bash
   snakemake -s snakemake/Snakefile --configfile configs/<run>.yaml configs/resources.yaml \
       --directory work_dirs/<run_name> -n
   ```
4. Run:
   - On Slurm: `sbatch run_snakemake.slurm configs/<run>.yaml [max concurrent jobs]`. Optionally set the environment
     variables `CONDA_ENV` and `SLURM_ACCOUNT`. Resubmitting the same command resumes the run.
   - Without Slurm: run the dry-run command without `-n`, adding `--cores <N> --resources mem_mb=<memory in MB>`.
     Setting the memory limit stops Snakemake from running jobs together whose combined memory requests exceed the
     machine's; each haplotype-to-GRCh38 alignment requests 48 GB.

In the study, a DSA took about 1–2 h with its jobs running in parallel. The largest jobs are the haplotype-to-GRCh38
alignments (about 35 GB of memory and 45 min each). Disk space: about 12 GB for the shared GRCh38 indexes and
catalog flanks in `reference/`, plus about 2.5 GB of outputs per DSA.

Outputs go to `output_folder/<run_name>/<sample>/`, with one numbered folder per step. Three run-level files sit in
`output_folder/<run_name>/`:

| File | Contents |
|---|---|
| `run_info.tsv` | Record of the run: pipeline version, minimap2 preset, date, every setting used (defaults filled in), the two haplotype FASTAs used for each sample, the catalog's md5, and software versions |
| `alignment_summary.tsv` | Alignment statistics per sample and haplotype (columns in `alignment_summary_columns.txt`) |
| `final_summary.tsv` | Loci kept at each step, per sample and haplotype |

## Steps

### 1. Align each haplotype to GRCh38 and keep the 1:1 part (`0_haplotypes/`, `1_alignments/`)
- `minimap2 -cx asm5 --cs --secondary=no` aligns the haplotype to GRCh38. The run-level
  `alignment_summary.tsv` reports divergence, MAPQ and aligned fractions per haplotype.
- `one_to_one.py` keeps only regions where each GRCh38 base maps to at most one haplotype base and vice versa. It uses
  primary alignments with MAPQ ≥ 5 and length ≥ 10 kb, and drops bases covered by more than one alignment on
  either side and bases in inversion alignments. It writes two files to `1_alignments/`:
  - `<sample>_haplotype{1,2}.one_to_one.bed`: the 1:1 **blocks**, one gapless aligned stretch per line. Blocks with
    the same `segment_id` form a **segment**: a run of blocks from one alignment that stays 1:1, which may contain
    indels between blocks. Step 2 requires both flanks of a locus to be in the same segment.
  - `<sample>_haplotype{1,2}.non_one_to_one.bed`: every other GRCh38 base, with the reason it is not 1:1
    (`multiple_alignments`, `inversion`, `alignment_deletion`, `haplotype_multiple_alignments`, `low_mapq`,
    `short_alignment` or `unaligned`).

### 2. Lift each locus by its flanks (`2_catalog/`)
`lift_catalog.py` looks up the GRCh38 base just before and just after the locus in the 1:1 blocks. The converted
interval is everything between them, so expansions and contractions of the repeat are measured, not rejected.
- If a flank base is not in a 1:1 block (e.g. it is deleted on the haplotype), the nearest aligned base further out
  is used instead, at most 10 bases away (`max_anchor_shift`).
- An indel just outside a locus that is equivalent to one inside it (same sequences) is moved into the locus. Each
  indel is assigned to one locus only.
- Every indel between the flanks is classified by its sequence:
  - **STR**: copies of the motif, or motif fraction ≥ 0.8 with a match at the motif's own period ≥ 0.85;
  - **short**: under 20 bp (allowed);
  - **compound**: a tandem repeat of another or longer unit;
  - **non-repeat**: anything else.
- A locus is accepted only if:
  - both flanks are in the same 1:1 segment;
  - every indel is STR or short;
  - the locus is longer than 0 bp and at most 10 kb on the haplotype.

### 3. Independent check by flank sequence (`3_flank_check/`)
- **Mapping:** 500 bp of GRCh38 on each side of every locus is mapped directly to the haplotype
  (`minimap2 -cx map-hifi`).
- **Requirements for each flank:** a unique hit (MAPQ ≥ 20, no second hit ≥ 95% of the best) with ≤ 2% divergence
  and ≥ 90% of the flank aligned. Both flanks must be on the same contig and strand.
- **Anchoring:** each flank is anchored at its last aligned base. Bases that minimap2 left unaligned at the locus
  end widen the allowed range rather than being guessed across.

A locus is confirmed when step 2's interval is:
- **exact**: within the range the flanks allow (± 10 bp); or
- **bracketed**: enclosed by the flanks with each end at most 50 bp further inside. This covers a neighbouring repeat
  that changes length, and step 5 then checks the exact bases.

The `*_disagreements_*.tsv` files list the loci where steps 2 and 3 do not agree: only one of them placed the locus,
they placed it on different contigs or strands, or step 2's boundaries fall outside what the flanks allow. The
`disagreement` column gives the reason.

### 4. Flag, don't force (`4_flags/`)
`flag_loci.py` records every reason not to trust a locus:
- not converted in step 2;
- not confirmed in step 3;
- within 10 kb of a haplotype contig end or a run of ≥ 10 Ns;
- within 500 bp of a GRCh38 N gap.

Loci whose locus or flanks (± 500 bp) overlap a segmental duplication or satellite are labelled `segdup` or
`satellite`. These labels are for information only and never remove a locus. **Any flag removes the locus from the
final catalog.**

### 5. QC of converted loci (`5_qc/`)
`qc_loci.py` checks every converted locus:
- **Round trip:** the 500 bp haplotype flanks of the converted interval are mapped back to GRCh38. They must return
  uniquely to the original boundaries (± 10 bp, allowing for unaligned flank-end bases).
- **Flanks:** the 10 bp next to each end of the interval match GRCh38's flanks with at most 2 edits per side.
- **Motif:** the interval contains at least 2 consecutive copies of the strand-adjusted motif, and the reverse
  complement does not fit better. Loci too short to hold 2 copies even in GRCh38 are "not testable" and pass.

The run-level `final_summary.tsv` counts the loci kept at each step.

## Final outputs (`6_final/`)

| File | Contents |
|---|---|
| `<sample>_final_haplotype{1,2}.bed` | **Final catalog** (TRGT input). Loci with no step 4 flag that pass every step 5 check, as 4 columns in haplotype coordinates. Motifs are strand-adjusted, and `ID=` keeps the GRCh38 identifier. |
| `<sample>_unmapped_haplotype{1,2}.bed` | Every other catalog locus: a `#reason` line, then the original GRCh38 line. |

**Strand-adjusted motifs.** For loci placed on the "−" strand of a contig, every motif in `MOTIFS=` is
reverse-complemented (e.g. `AAC` becomes `GTT`), so it matches the contig sequence as written, which is what TRGT
reads.

Every catalog locus is in exactly one of the two files. Unmapped reasons:

| Reason begins with | Failed at | Examples |
|---|---|---|
| `#not_converted:` | step 2 | `Compound repeat in haplotype`, `Alignment deletion in haplotype`, `Multiple alignments in haplotype`, `Split in haplotype` |
| `#not_confirmed:` | step 3 | `... two near-equal hits`, `flank alignments overlap (flanks in a tandem array)`, `boundary outside the flanks by N bp` |
| `#near_contig_end`, `#near_haplotype_gap`, `#near_GRCh38_gap` | step 4 | |
| `#QC failed:` | step 5 | `round trip: ...`, `flanks: 0,3 edits`, `motif: motif not present` |

## Reproducibility

The published catalogs were made with this code, the versions above, and the settings in
`configs/example.yaml`. The same settings were used for every DSA. All runs used the minimap2 asm5 preset and the
GRCh38 no-alt reference.

Each run's `run_info.tsv` records the settings and software it used. Output file names don't include the minimap2
preset, so give runs with different presets different `run_name`s.

Snakemake reruns a step when its inputs or settings change, but not when only a script in `scripts/` changes. After
editing a script, force that step and the steps after it, e.g. `--forcerun flank_check`.

## License and citation

MIT License (see `LICENSE`). To cite this software, use the Zenodo record (metadata in `CITATION.cff`).
