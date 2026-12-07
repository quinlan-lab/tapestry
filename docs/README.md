# Supporting documentation

See the [main README](../README.md) for current Nextflow commands, shared-image
setup, and workflow inputs.

## Trio workflow

- [Trio output column definitions](trio-output-columns.md)
- [Trio phasing, crossover screening, and methylation](trio-phasing-and-crossovers.md)
- Run the checked-in chr22 example [locally with Docker](trio-chr22-example-local.md) or [on CHPC with Apptainer and Slurm](trio-chr22-example-chpc.md).
- [Run all of chr22 on an HPC interactive node](trio-full-chr22-hpc.md)
- [Run the trio autosomes on HPC](trio-autosomes-hpc.md)

## Pedigree workflow

- [Advanced pedigree options](pedigree-advanced-options.md)
- [Pedigree output column definitions](pedigree-output-columns.md)
- [Pedigree validation, inheritance phasing, and methylation](pedigree-phasing-and-methylation.md)
- [Explore ancestry and transmission QC](pedigree-ancestry-and-transmission-qc.md)
- [Run the pedigree autosomes on HPC](pedigree-autosomes-hpc.md)

## Additional documentation

- [Dependency guide](dependencies.md): runtime, developer, and CI environments,
  with the audit of the former full-environment requirements file.
- [Legacy shell workflows](../legacy/README.md): manual tool installation,
  the [archived wrappers](../legacy/), their Nextflow replacements,
  site-specific pipelines, example figures, and remote IGV access.
- Legacy pedigree workflow diagram ([image](pedigree_workflow.png),
  [Mermaid source](pedigree_workflow.mmd)): data flow from read-backed phasing
  and methylation calling through inheritance mapping and all-CpG expansion.
- [WhatsHap recombination evidence](whatshap_recombination_evidence.md): what
  crossover reports establish and how they relate to parental haplotype matching.
- [Human review ledger](human-reviews.md): review questions and completion
  records scoped to specific repository revisions.
