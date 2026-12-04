# tapestry

[![CI](https://github.com/quinlan-lab/tapestry/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/quinlan-lab/tapestry/actions/workflows/ci.yml?query=branch%3Amain)
[![Container: GHCR dev](https://img.shields.io/badge/GHCR-dev-blue?logo=docker)](https://github.com/orgs/quinlan-lab/packages/container/package/tapestry)

Nextflow workflows to trace PacBio HiFi CpG methylation to parental and founder haplotypes.

| Workflow | Inputs | Entry point |
|---|---|---|
| [Trio](#trio-workflow) | Trio PED, joint VCF, three BAMs, reference | `nextflow run . -entry trio` |
| [Pedigree](#pedigree-workflow) | Completed family-WDL `outputs.json`, PED, GRCh38 reference | `nextflow run . -entry pedigree` |

Nextflow orchestrates the maintained Python commands and shared modules in
[`src/`](src/README.md).

### Choose a runtime profile

The same profiles work with both entry points. Use the profile for the host
where you run Nextflow.

| Where you run | Nextflow options |
|---|---|
| Local machine with Docker | `-profile docker` |
| CHPC interactive node | `-profile apptainer --container /path/to/tapestry.sif` |
| [CHPC whole-autosome trio run on one Slurm node](#run-the-trio-autosomes-on-chpc) | `-profile apptainer,trio_genomewide --container /path/to/tapestry.sif` |
| [CHPC whole-autosome pedigree run on one Slurm node](#run-the-pedigree-autosomes-on-chpc) | `-profile apptainer,pedigree_genomewide --container /path/to/tapestry.sif` |

For the one-node batch runs, `sbatch` allocates the node. Nextflow then runs
tasks locally on that node with Apptainer.

The Docker and Apptainer profiles default to the published image. Use
`--container` to select an image tag, digest, or local image. For CHPC module
setup and Slurm account and partition settings, see the
[CHPC chr22 walkthrough](docs/trio-chr22-example-chpc.md).

## Trio workflow

Supply a six-column PED defining one trio, an indexed joint VCF, three indexed
BAMs with read-group `SM` tags matching the PED IDs, and an indexed reference.
BAMs must contain `MM`/`ML` methylation tags. The trio workflow uses
pb-CpG-tools as its methylation caller to turn these tags into
haplotype-specific CpG methylation scores. Preserve these tags during
alignment and BAM processing. Keep `.bai`/`.csi` BAM indexes,
`.tbi`/`.csi` VCF indexes, and the reference `.fai` beside their files; a BGZF
FASTA also needs its `.gzi`.

Local Docker example. On CHPC, use the options under [Choose a runtime profile](#choose-a-runtime-profile).

```bash
nextflow run . -entry trio -profile docker \
  --ped /path/to/trio.ped \
  --joint-vcf /path/to/joint.vcf.gz \
  --reference-fasta /path/to/GRCh38.fa \
  --child-bam /path/to/child.bam \
  --father-bam /path/to/father.bam \
  --mother-bam /path/to/mother.bam \
  --chromosomes chr22 \
  --outdir /path/to/trio-results \
  -resume
```

The workflow runs WhatsHap pedMEC, screens crossovers, matches parental
haplotypes, haplotags all three BAMs, calls model-based methylation with pb-CpG-tools,
and expands to reference and sample CpGs. Trio labels are child hap1=paternal,
hap2=maternal; father hap1/hap2=A/B; mother hap1/hap2=C/D.

| Option | Default / purpose |
|---|---|
| `--chromosomes chr1,chr2,...` | Required for whole-chromosome runs. Multiple chromosomes are processed in parallel. |
| `--region chr22:20500000-21500000` | One-based inclusive interval. If you also supply `--chromosomes`, it must contain only the chromosome named in the interval. |
| `--min-coverage` | `10` |
| `--min-mapq` | `1` |
| `--crossover-distance-bp` | `10000` bp; groups predicted crossover intervals separated by this distance or less. Parental haplotype assignments are left unresolved across each group for the affected parent(s). |

Outputs are chromosome-specific under `--outdir`:

| Directory | Contents |
|---|---|
| `per_chrom_phased/` | Indexed phased VCF, raw recombination report, screened crossover TSV/BED |
| `per_chrom_hap_maps/CHROM/` | Paternal/maternal maps, indexed SNV match/mismatch BEDs, full-precision `*.hap-map.tsv` with child and parent phase-set IDs, `merged-hap-map.tsv` and `inferred-crossovers.tsv` |
| `per_chrom_calling/CHROM/` | Indexed haplotagged BAMs and pb-CpG-tools caller outputs |
| `per_chrom_methylation/CHROM/` | `trio.dna-methylation.all_cpgs.sorted.bed.gz` and `.tbi`, six haplotype and three combined BigWigs, `trio.model.qc.json` |
| `igv/CHROM/` | `trio.xml` session, `trio.display.vcf.gz` with family roles appended to sample IDs, and three per-member `SAMPLE.allele-specific-cpgs.bed.gz` tracks. The VCF and BED tracks have `.tbi` indexes. |

- [Trio output column definitions](docs/trio-output-columns.md)
- [Trio phasing, crossover screening, and methylation](docs/trio-phasing-and-crossovers.md)
- Run the checked-in chr22 example [locally with Docker](docs/trio-chr22-example-local.md) or [on CHPC with Apptainer and Slurm](docs/trio-chr22-example-chpc.md).

### Run the trio autosomes on CHPC

Use the full indexed GRCh38 reference and the trio's genome-wide joint VCF and
BAMs. From the Tapestry checkout on a Redwood submission host, use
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

### View in IGV

Each trio run publishes one IGV Desktop session per chromosome at
`<outdir>/igv/CHROM/trio.xml`, linking phased variants, haplotagged reads,
haplotype maps, model-based methylation BigWigs (0–1 scale), and allele-specific CpG
tracks. The child's paternal and maternal **SNV matches and mismatches** tracks show
green for a match and red for a mismatch against the parent's assigned
haplotype. Each track includes only the SNVs used in its bit-vector comparisons.
The same BEDs supply the mismatch locations for CpG proximity annotations.

The BigWigs show model-based methylation levels at individual CpG sites.
In `denovo` mode, pb-CpG-tools selects a site when the combined pileup or
either haplotype has a `CG` consensus. It then scores each haplotype that
meets the minimum read coverage, even if those reads carry no 5mC calls at
that position.
[Site selection and scoring in pb-CpG-tools](https://github.com/PacificBiosciences/pb-CpG-tools/blob/v3.0.0/src/meth_read_processor.rs#L727-L805)
The pileup model uses read-level modification probabilities at the selected
site and nearby sites. It can return a small positive methylation level even
when the reads supply no 5mC calls at the selected position; if a variant
removes the CpG on that haplotype, CpG methylation there is inapplicable.
[How pb-CpG-tools computes model scores](https://github.com/PacificBiosciences/pb-CpG-tools/blob/v3.0.0/src/meth_read_processor.rs#L541-L609)

After the workflow finishes:

1. From the repository root on a host with access to the results, start the server:

   ```bash
   .venv/bin/python src/serve_data_for_igv.py --data-dir /path/to/trio-results
   ```

2. On your laptop, tunnel to **the host running the server**:

   ```bash
   ssh -N -L 127.0.0.1:8000:127.0.0.1:8000 USER@CHPC_HOST
   ```

   For a compute node, add `-J USER@LOGIN_HOST` and target `USER@COMPUTE_HOST`.
   Keep the allocation, server, and tunnel running.

3. In IGV Desktop, use **hg38**, choose **File > Load from URL**, and paste the
   chromosome's session URL printed by the server, for example:

   ```text
   http://127.0.0.1:8000/igv/chr22/trio.xml
   ```

Zoom to a short interval to see the hg38 reference bases above the phased
variants and compare them with the reads and CpGs. Select base-modification
coloring on a BAM to view methylation instead of phase-set coloring.

Tracks load through the tunnel without downloads. Keep the XML under
`igv/CHROM/` so its relative track links resolve. To change ports, set the
server's `--port` and use the same port in the tunnel and URL.

<details>
<summary><strong>IGV example of an allele-specific CpG site</strong></summary>

A variant on chr1 creates a CpG on one haplotype in each parent. The legacy
screenshot shows the allele-specific site alongside the trio's haplotagged
reads and count-based (not model-based) methylation tracks.

![IGV view of a chr1 variant and allele-specific CpG methylation in a trio](images/tapestry.trio.allele-specific-methylation.png)

</details>

## Pedigree workflow

Supply `outputs.json` from a completed miniwdl run of the PacBio HiFi human WGS
`family` WDL **v3.3.0 or v3.3.1**, a six-column PED with the same sample IDs,
and a **GRCh38** FASTA with its `.fai`.

[PacBio HiFi human WGS WDL](https://github.com/PacificBiosciences/HiFi-human-WGS-WDL)

Local Docker example. On CHPC, use the options under [Choose a runtime profile](#choose-a-runtime-profile).

```bash
nextflow run . -entry pedigree -profile docker \
  --outputs-json /path/to/miniwdl-run/outputs.json \
  --ped /path/to/family.ped \
  --reference-fasta /path/to/GRCh38.fa \
  --outdir /path/to/pedigree-results \
  -resume
```

The workflow validates inputs, infers inheritance blocks with `gtg`, and
reconciles HiPhase read-backed phase with pedigree inheritance to assign the
WDL's model-based methylation calls to founder haplotypes.

| Option | Default / purpose |
|---|---|
| `--samples CHILD1,CHILD2` | All PED members with both parents listed in the PED |
| `--regions chr1,chr2` | All GRCh38 autosomes (`chr1`–`chr22`). Accepts whole chromosomes. |
| `--reference-index PATH` | `<reference-fasta>.fai` |
| `--min-coverage` | `10` reads per CpG call |
| `--mismatch-window-bp` | `50` bp around phasing mismatches |
| `--bigwig false` | Disables BigWigs (enabled by default) |

[Advanced pedigree options for inheritance phasing and transmission QC](docs/pedigree-advanced-options.md)

Outputs are organized under `--outdir`:

| Path | Contents |
|---|---|
| `samples/SAMPLE/` | Indexed `SAMPLE.dna-methylation.all-cpgs.bed.gz`, paternal and maternal BigWigs, haplotype maps, indexed SNV match/mismatch BED, and QC |
| `reference/`, `inheritance/` | Reference CpGs and inheritance-phasing outputs |
| `visualizations/` | Offline haplotype ancestry and transmission QC views |
| `pipeline_info/` | Validated inputs, `resolved-run.json` settings, and provenance |
| `results-manifest.json` | Published relative paths, indexes, and sample statuses. Schema version 2 lists the combined BED as `founder_phasing.snv_match_status_bed`. |

- [Pedigree output column definitions](docs/pedigree-output-columns.md)
- [Pedigree validation, inheritance phasing, and methylation](docs/pedigree-phasing-and-methylation.md)

### Run the pedigree autosomes on CHPC

Use the same [single-node submission pattern](#run-the-trio-autosomes-on-chpc)
and put the pedigree command in `launch_command` with `-profile apptainer,pedigree_genomewide`
and `--container "$HOME/containers/tapestry-dev.sif"`. Omit `--regions` to
run all 22 autosomes. The profile requests 64 GB for `gtg` inheritance and
48 GB for all-CpG expansion, based on the effective settings from Brent's run.
[Brent Pedersen's CHPC run notes](https://gist.github.com/brentp/e5d08d13c23aed4064b54dec9154a2a4)

### Visualization

In IGV Desktop, load `samples/SAMPLE/SAMPLE.bit-vector-sites-match-status.bed.gz`
with its `.tbi` alongside it. Green SNVs agree between read-backed and
inheritance-backed phasing after the block's haplotype assignment. Red SNVs
disagree. Only SNVs used in the bit-vector comparison appear.
The feature name shows the classification and the REF-to-ALT change. The same
BED supplies the mismatch locations for CpG proximity annotations.

<details>
<summary><strong>IGV example of founder-phased methylation</strong></summary>

This legacy view shows paternal and maternal
methylation tracks above the haplotagged reads and founder haplotype blocks
at the bottom. The mismatch track marks sites where read-backed and
inheritance-backed phasing disagree.

![IGV view of paternal and maternal methylation, haplotagged reads, phasing mismatches, and founder haplotype blocks on chr1](images/tapestry.pedigree.png)

</details>

Open `<outdir>/visualizations/haplotype-ancestry/index.html` in a browser.
Select a sample and click an inheritance block to trace its founder haplotype
and compare methylation across the two haplotypes. Open **Transmission QC**
to compare methylation between parents and children selected for processing.

[Explore ancestry and transmission QC](docs/pedigree-ancestry-and-transmission-qc.md)

## Further reading

- Prior art in genetic phasing: [Eberle et al. (2017)](https://genome.cshlp.org/content/27/1/157.full.pdf)
  ([supplement](https://genome.cshlp.org/content/suppl/2016/11/25/gr.210500.116.DC1/Supplementary_Information.pdf))
  and [Kronenberg et al. (2024 preprint)](https://www.biorxiv.org/content/10.1101/2024.10.02.616333v1.full.pdf)
  phase variants using inheritance vectors. They infer those vectors with Merlin
  and an HMM, respectively, rather than `gtg-ped-map`.
- [Supporting documentation](docs/README.md)
- [Wiki](wiki/): scientific walkthroughs.
- [Analysis index](analysis/README.md): reproducible experiments and figures.
- [Roadmap](ROADMAP.md) and [completed work](completed.md): release gates,
  decisions, and verification evidence.
- [Developer tests](tests/README.md): container and workflow regression checks.
