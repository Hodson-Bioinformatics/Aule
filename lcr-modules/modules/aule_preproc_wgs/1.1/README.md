# AULE preprocessing for whole-genome (sWGS) data

Aligns paired-end whole-genome reads to the reference, marks duplicates and
recalibrates base qualities over the whole genome. Output: one BAM per sample
in `99-outputs/{seq_type}--{genome_build}/`.

## Steps

1. `FastqToSam`: R1/R2 to an unmapped BAM, read group from the sample sheet
   (`library_id` -> library, `sample_meta` -> comment).
2. UMI step, only if `umi` is not `"none"` (below).
3. `MarkIlluminaAdapters`, `SamToFastq` (adapters clipped), `bwa mem`,
   `MergeBamAlignment`, `SetNmMdAndUqTags`.
4. `MarkDuplicates --BARCODE_TAG RX`.
5. `BaseRecalibrator` over the whole genome (no interval list) and `ApplyBQSR`.

## UMI handling: the `umi` option

| `umi` | UMI from | Duplicates marked by | Sample sheet needs |
|---|---|---|---|
| `"none"` (default) | not used | position only | `sample_fastq_R1`, `sample_fastq_R2` |
| `"fastq"` | separate UMI FASTQ, fgbio `AnnotateBamWithUmis` (RX, base qualities in RQ) | position + UMI | also `sample_fastq_UMI` |
| `"inline"` | start of each read, fgbio `ExtractUmisFromBam` with `options: read_structure` (default `5M2S+T 5M2S+T`; no RQ) | position + UMI | R1, R2 |

`MarkDuplicates` is always given `--BARCODE_TAG RX`. With `"none"` no read
carries RX, so it marks duplicates by position only.

`"inline"` does not check the library layout: on reads without that structure
it trims the first bases and treats them as a UMI, with no error. Use it only
when you know the read structure; otherwise use `"none"`.

## Differences from 1.0

- `umi` option added. `"none"` runs the same commands as 1.0, which made the
  DIRECT sWGS BAMs (Oct 2024).
- Read group from `library_id` / `sample_meta` (1.0: DIRECT's `CMDL_ID` /
  `seq_batch`), as in `aule_preprocessing`.
- Known-sites VCFs are `__UPDATE__` placeholders (1.0: a path relative to the
  DIRECT run folder); set them in your project config.
- Conda environments are those of `aule_preprocessing/1.0` (1.0 lists `psutil`
  under pip in the GATK environment; same tool versions).
- `pairing_config` lists `genome` first; `capture` is kept.
