# Pedigree validation, inheritance phasing, and methylation

- **Validation.** Each run checks the PED, sample IDs, WDL release, reference,
  artifact headers and indexes, and output collisions before processing.
  Tapestry builds the manifest from miniwdl's `outputs.json`, prints the
  effective settings, and saves `resolved-manifest.json`, `resolved-run.json`,
  and `validation-report.json` under `pipeline_info/`.
- **Inheritance phasing.** Tapestry normalizes the family joint VCF.
  `gtg-ped-map` infers inheritance blocks from sites with called genotypes
  across the family. `gtg-concordance` uses those blocks to phase variants in
  the all-site VCF.
- **Haplotype matching.** For each selected sample, Tapestry compares HiPhase
  and inheritance-phased alleles at shared heterozygous SNVs within each
  overlap of a read-backed phase set and an inheritance block. The better
  match assigns the read-backed methylation calls to paternal and maternal
  founder haplotypes. Sites that disagree with that assignment feed the
  mismatch annotations.
- **Methylation outputs.** The all-CpG BED combines reference CpGs with sites
  from the coverage-filtered combined model BED and adds founder-phased calls
  where available. A sample with status `no_inheritance_phase` can still have
  combined methylation measurements. Founder labels and phased measurements
  are null for that sample. Founder phasing runs chromosome by chromosome.
  BigWigs omit null values and collapse repeated intervals with identical
  values. Conflicting values at the same interval cause BigWig writing to fail.
  On completion, Nextflow prints the results manifest path and sample status
  counts.

## Inheritance and transmission QC options

| Option | Default | Purpose |
|---|---|---|
| `--map-min-qual` | `20` | Minimum site quality for `gtg-ped-map` |
| `--map-min-depth` | `10` | Minimum depth for `gtg-ped-map` |
| `--min-run-markers` | `10` | Minimum marker run for `gtg-ped-map` |
| `--concordance-min-qual` | `20` | Minimum site quality for `gtg-concordance` |
| `--concordance-min-depth` | `5` | Minimum depth for `gtg-concordance` |
| `--qc-discordance-threshold` | `0.4` | Absolute parent–child methylation difference at or above which a pair of calls counts as discordant |
| `--qc-min-paired-cpgs` | `100` | Minimum contributing CpGs for reporting transmission agreement and inherited specificity |
