# Run the pedigree autosomes on HPC

Follow the [single-node Slurm submission pattern](trio-autosomes-hpc.md).
Set `launch_command` to the [pedigree workflow command](../README.md#pedigree-workflow)
with `-profile apptainer,pedigree_genomewide` and
`--container "$HOME/containers/tapestry-dev.sif"`. Omit `--regions` to run
all 22 autosomes.

The profile requests 64 GB for `gtg` inheritance and 48 GB for all-CpG
expansion, based on the settings from the CHPC run.
[Brent Pedersen's CHPC run notes](https://gist.github.com/brentp/e5d08d13c23aed4064b54dec9154a2a4)
