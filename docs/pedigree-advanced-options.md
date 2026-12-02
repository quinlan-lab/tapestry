# Advanced pedigree options

Use these flags to tune inheritance phasing and transmission QC for
`-entry pedigree`. [Pedigree run command and common options](../README.md#pedigree-workflow)

| Option | Default | Purpose |
|---|---|---|
| `--map-min-qual` | `20` | Minimum site quality for `gtg-ped-map` |
| `--map-min-depth` | `10` | Minimum depth for `gtg-ped-map` |
| `--min-run-markers` | `10` | Minimum marker run for `gtg-ped-map` |
| `--concordance-min-qual` | `20` | Minimum site quality for `gtg-concordance` |
| `--concordance-min-depth` | `5` | Minimum depth for `gtg-concordance` |
| `--qc-discordance-threshold` | `0.4` | Absolute parent–child methylation difference at or above which a pair of calls counts as discordant |
| `--qc-min-paired-cpgs` | `100` | Minimum contributing CpGs for reporting transmission agreement and inherited specificity |
