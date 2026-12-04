# Run the checked-in chr22 example on CHPC

This runs the [same trio fixture as the local Docker example](trio-chr22-example-local.md)
in CHPC's Protected Environment (PE). Start in the root of your Tapestry
checkout. For the batch option on Redwood, keep the checkout and SIF on storage
that the Slurm compute nodes can read. [Redwood user guide](https://www.chpc.utah.edu/documentation/guides/redwood.php)

## Check the checkout and container

```bash
git log -1 --oneline
module load nextflow/24.10 apptainer
type -a nextflow
nextflow -version
apptainer --version
```

Tapestry requires Nextflow 24.04.2 or newer. If the shell still finds an older
launcher, `type -a nextflow` shows the order in which it resolves executables.
Use `module spider nextflow` or `module spider apptainer` to see available
module versions.

If you already have `$HOME/containers/tapestry-dev.sif`, reuse it. For a first
pull, create the directory and pull the published image:

```bash
mkdir -p "$HOME/containers"
apptainer pull "$HOME/containers/tapestry-dev.sif" \
  docker://ghcr.io/quinlan-lab/tapestry:dev
```

Apptainer can reuse cached layers or a matching SIF. Check the actual revision
label even if the pull completes immediately:

```bash
apptainer inspect --labels "$HOME/containers/tapestry-dev.sif" \
  | grep -F 'org.opencontainers.image.revision'
```

## Prepare the chr22 reference

If `trio_dev_data/input/chr22.fa` or its `.fai` is missing, run the reference
helper once from the checkout root on a PE node that can reach UCSC:

```bash
apptainer exec --bind "$PWD:/work" --pwd /work "$HOME/containers/tapestry-dev.sif" \
  bash ./trio_dev_data/scripts/trio_dev_data_get_ref.sh trio_dev_data
```

You can also transfer the prepared `chr22.fa` and `chr22.fa.fai` into
`trio_dev_data/input/`. [CHPC transfer options](https://chpc.utah.edu/documentation/data_services.php)

## Run the chr22 example

Both options below use the [trio runner](../trio_dev_data/scripts/run_chr22_chpc.sh)
with `-profile apptainer,trio_example` from [nextflow.config](../nextflow.config).
Start them from the checkout root after loading the modules above. The runner
takes the chosen run directory as its argument and puts `work/` and `results/`
under it. For full chromosomes, use the
[whole-autosome Slurm command](../README.md#run-the-trio-autosomes-on-chpc).

### Option 1. Run directly on an interactive node

From the checkout root on your CHPC interactive node, run the script in the
foreground. Nextflow's local executor runs all tasks on that node through
Apptainer so you can watch progress in the terminal. Each fixture task requests
2 CPUs and 2 GB of memory.

```bash
run_dir="$PWD/trio_dev_data/output/nextflow-trio-chpc-interactive"
trio_dev_data/scripts/run_chr22_chpc.sh "$run_dir"
```

### Option 2. Submit one Slurm job on one node

From the login node, use the same `ucgd-rw` whole-node submission as the main
README. `sbatch` starts the runner in the batch run directory, and Nextflow
runs all fixture tasks locally on that node through Apptainer. The chr22
fixture requests two hours. For another allocation, check `mychpc batch`
and update the `sbatch` options below.
[Redwood scheduling guidance](https://www.chpc.utah.edu/documentation/guides/redwood.php)

```bash
repo="$PWD"
run_dir="$repo/trio_dev_data/output/nextflow-trio-chpc-batch"
mkdir -p "$run_dir"
printf -v launch_command '%q ' "$repo/trio_dev_data/scripts/run_chr22_chpc.sh" "$run_dir"

sbatch --partition=ucgd-rw --account=ucgd-rw --qos=ucgd-rw \
  --job-name=tapestry-trio-chr22 --nodes=1 --ntasks=1 --cpus-per-task=32 \
  --mem=0 --time=02:00:00 --chdir="$run_dir" \
  --output="$run_dir/slurm-%j.log" --wrap="$launch_command"
```

Replace `JOB_ID` with the number printed by `sbatch` to follow the run:

```bash
squeue -u "$USER"
tail -f "$run_dir/slurm-JOB_ID.log"
```

## Open the session in IGV

The completed run writes `results/igv/chr22/trio.xml` under the chosen run directory.
Follow [View in IGV](../README.md#view-in-igv) for the server and SSH tunnel.
From the same checkout on CHPC, use a `.venv` with `requirements-dev.txt`
installed so the server has `aiohttp`. If you open a new shell, set `run_dir`
to the same directory you used to launch the workflow:

```bash
.venv/bin/python src/serve_data_for_igv.py \
  --data-dir "$run_dir/results"
```

With the tunnel open, load `http://127.0.0.1:8000/igv/chr22/trio.xml` in IGV
Desktop with the **hg38** genome. Zoom to `chr22:20950000-20970000` to inspect the
isolated paternal crossover.
