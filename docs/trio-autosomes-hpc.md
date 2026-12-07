# Run the trio autosomes on HPC

Use the full indexed GRCh38 reference and the trio's genome-wide joint VCF and
BAMs. For CEPH 1463, use the [trio PED](../hpc/trio/ceph1463.ped). On CHPC,
open the Tapestry checkout on a Redwood submission host and use
`mychpc batch` to find your Slurm account, partition and QoS. The example
submits one job to the `ucgd-rw` owner CPU partition, with at least 32 CPUs
and the node's full memory. Nextflow runs the chromosome tasks concurrently
on that one node. The three-day wall time is a starting request. Use a shared
PE project or scratch directory for work files and published outputs.
[Redwood user guide](https://www.chpc.utah.edu/documentation/guides/redwood.php)

```bash
module load nextflow/24.10 apptainer

repo="$PWD"
run_dir=/path/to/shared/pe-storage/trio-autosomes
mkdir -p "$run_dir"
autosomes=$(printf 'chr%s,' {1..22})

printf -v launch_command '%q ' nextflow run "$repo" \
  -entry trio -profile apptainer,trio_genomewide \
  --container "$HOME/containers/tapestry-dev.sif" \
  --ped /path/to/trio.ped \
  --joint-vcf /path/to/joint.vcf.gz \
  --reference-fasta /path/to/GRCh38.fa \
  --child-bam /path/to/child.bam \
  --father-bam /path/to/father.bam \
  --mother-bam /path/to/mother.bam \
  --chromosomes "${autosomes%,}" \
  --outdir "$run_dir/results" \
  -work-dir "$run_dir/work" \
  -resume

sbatch --partition=ucgd-rw --account=ucgd-rw --qos=ucgd-rw \
  --job-name=tapestry-trio --nodes=1 --ntasks=1 --cpus-per-task=32 \
  --mem=0 --time=3-00:00:00 --chdir="$run_dir" \
  --output="$run_dir/slurm-%j.log" --wrap="$launch_command"
```

Add `--test-only` to `sbatch` to have Slurm validate the request without
submitting it. The trio task requests are starting estimates. Use
`.nextflow-reports/trace.tsv` to check memory and elapsed time.
