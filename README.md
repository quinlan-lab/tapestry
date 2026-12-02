# tapestry

[![CI](https://github.com/quinlan-lab/tapestry/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/quinlan-lab/tapestry/actions/workflows/ci.yml?query=branch%3Amain)
[![Container: GHCR dev](https://img.shields.io/badge/GHCR-dev-blue?logo=docker)](https://github.com/orgs/quinlan-lab/packages/container/package/tapestry)

Nextflow workflows to trace PacBio HiFi CpG methylation to parental and founder haplotypes.

| Workflow | Inputs | Command |
|---|---|---|
| [Trio](#trio-workflow) | Trio PED, joint VCF, three BAMs, reference | `nextflow run . -entry trio -profile docker ...` |
| [Pedigree](#pedigree-workflow) | Completed family-WDL `outputs.json`, PED, GRCh38 reference | `nextflow run . -entry pedigree -profile docker ...` |

Nextflow orchestrates the maintained Python commands and shared modules in
[`src/`](src/README.md).
Both workflows use our published image by default. Use `--container` to pin a
specific image version, select a local development build, or provide an Apptainer
SIF file.

## Trio workflow

Supply a six-column PED defining one trio, an indexed joint VCF, three indexed
BAMs with read-group `SM` tags matching the PED IDs, and an indexed reference.
BAMs must contain `MM`/`ML` methylation tags, which pb-CpG-tools uses to calculate
haplotype-specific CpG methylation scores. Preserve these tags during alignment
and BAM processing. Keep `.bai`/`.csi` BAM indexes,
`.tbi`/`.csi` VCF indexes, and the reference `.fai` beside their files; a BGZF
FASTA also needs its `.gzi`.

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
| `per_chrom_hap_maps/CHROM/` | Paternal/maternal maps, mismatch BEDs/VCFs, headers/indexes, full-precision `*.hap-map.tsv` |
| `per_chrom_calling/CHROM/` | Indexed haplotagged BAMs and pb-CpG-tools caller outputs |
| `per_chrom_methylation/CHROM/` | `trio.dna-methylation.all_cpgs.sorted.bed.gz` and `.tbi`, six haplotype and three combined BigWigs, `trio.model.qc.json` |
| `igv/CHROM/` | `trio.xml` session and three per-member `SAMPLE.allele-specific-cpgs.bed.gz` tracks with `.tbi` indexes |

- [Trio output column definitions](docs/trio-output-columns.md)
- [Trio phasing, crossover screening, and methylation](docs/trio-phasing-and-crossovers.md)
- [Run the checked-in chr22 example](docs/trio-chr22-example.md)

### View in IGV

Each trio run publishes one IGV Desktop session per chromosome at
`<outdir>/igv/CHROM/trio.xml`, linking phased variants, haplotagged reads,
haplotype maps, model-based methylation BigWigs (0–1 scale), and allele-specific CpG
tracks.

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

Zoom to a short interval to inspect reads and CpGs. Select base-modification
coloring on a BAM to view methylation instead of phase-set coloring.

Tracks load through the tunnel without downloads. Keep the XML under
`igv/CHROM/` so its relative track links resolve. To change ports, set the
server's `--port` and use the same port in the tunnel and URL.

## Pedigree workflow

Use completed miniwdl outputs from the PacBio HiFi human WGS `family` WDL
**v3.3.0 or v3.3.1**, a six-column PED, and an indexed **GRCh38** FASTA.
Methylation calling has already run upstream. This workflow consumes the WDL's
HiPhase and model methylation outputs,
reconciles them with pedigree inheritance, and publishes founder-phased
methylation for `chr1`–`chr22`. PED members with both parents present are
selected by default.

```bash
nextflow run . -entry pedigree -profile docker \
  --outputs-json /path/to/miniwdl-run/outputs.json \
  --ped /path/to/family.ped \
  --reference-fasta /path/to/GRCh38.fa \
  --outdir /path/to/pedigree-results \
  -resume
```

### Pedigree options and validation

| Option | Default / purpose |
|---|---|
| `--samples CHILD1,CHILD2` | All PED members with both parents present |
| `--regions chr1,chr2` | All GRCh38 autosomes |
| `--reference-index PATH` | `<reference-fasta>.fai` |
| `--min-coverage` | `10` |
| `--mismatch-window-bp` | `50` |
| `--bigwig false` | Disable BigWigs; enabled by default |
| `--map-min-qual`, `--map-min-depth`, `--min-run-markers` | `20`, `10`, `10` |
| `--concordance-min-qual`, `--concordance-min-depth` | `20`, `5` |
| `--qc-discordance-threshold`, `--qc-min-paired-cpgs` | `0.4`, `100` |

Every pedigree run first calls [`prepare_pedigree_run.py`](src/prepare_pedigree_run.py)
to validate the PED, sample sets, WDL release, reference, artifact headers/indexes,
and output collisions, then resolve the input manifest and run settings. Settings are printed and saved
in `pipeline_info/resolved-run.json`; canonical inputs and the validation report
are saved alongside it. Users do not prepare an intermediate manifest.

### Pedigree results

| Path under `--outdir` | Contents |
|---|---|
| `samples/` | Per-sample all-CpG BEDs, indexes, BigWigs, and QC |
| `reference/`, `inheritance/` | Reference CpGs and inheritance-phasing outputs |
| `visualizations/` | Offline haplotype ancestry and transmission QC views |
| `pipeline_info/` | Validated inputs, settings, and provenance |
| `results-manifest.json` | Published relative paths, indexes, and sample statuses |

The pedigree workflow uses model methylation only; count mode is disabled.
Completion prints the manifest path and sample status counts. Processing is
chromosome-wise to bound memory. BigWigs collapse repeated intervals only when
their non-null values agree; conflicts fail.

- [Pedigree output column definitions](docs/pedigree-output-columns.md)
- [Explore ancestry and transmission QC](docs/pedigree-ancestry-and-transmission-qc.md)

## Further reading

- Prior art in genetic phasing: [Eberle et al. (2017)](https://genome.cshlp.org/content/27/1/157.full.pdf)
  ([supplement](https://genome.cshlp.org/content/suppl/2016/11/25/gr.210500.116.DC1/Supplementary_Information.pdf))
  and [Kronenberg et al. (2024 preprint)](https://www.biorxiv.org/content/10.1101/2024.10.02.616333v1.full.pdf)
  phase variants using inheritance vectors. They infer those vectors with Merlin
  and an HMM, respectively, rather than `gtg-ped-map`.
- [Supporting documentation](docs/README.md): the pedigree diagram, WhatsHap
  evidence, and human review records.
- [Wiki](wiki/): scientific walkthroughs.
- [Analysis index](analysis/README.md): reproducible experiments and figures.
- [Roadmap](ROADMAP.md) and [completed work](completed.md): release gates,
  decisions, and verification evidence.
- [Developer tests](tests/README.md): container and workflow regression checks.
