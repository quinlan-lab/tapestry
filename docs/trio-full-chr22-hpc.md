# Run all of chr22 on an HPC interactive node

The [CHPC whole-chr22 launcher](../hpc/trio/interactive/run_full_chr22_chpc.sh) uses the
[CEPH 1463 trio PED](../hpc/trio/ceph1463.ped), the shared Palladium VCF and BAMs,
and the shared indexed GRCh38 analysis-set FASTA. Set
`TAPESTRY_REFERENCE_FASTA` to an absolute path to use another indexed reference.
The launcher uses `$HOME/containers/tapestry-dev.sif` and starts Nextflow in
the background. It prints the PID and path to the launch log.

From the Tapestry checkout, run the launcher.

```bash
bash -l hpc/trio/interactive/run_full_chr22_chpc.sh
```
