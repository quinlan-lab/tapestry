# Tapestry repository guide

Tapestry phases PacBio HiFi CpG methylation onto inherited haplotypes. It
combines variant phasing, haplotagged reads, and per-CpG methylation calls to
produce BED/BigWig outputs in which methylation is traced to a founder or parent
haplotype.

The legacy scripts target the CEPH 1463/Palladium data set and GRCh38. Many
top-level shell scripts contain CHPC `/scratch/...` paths, fixed filename
patterns, tool locations, sample IDs, chromosome lists, and resource settings.
Treat those as a worked deployment, not portable API contracts.

Tapestry now includes a generic downstream workflow for the
[PacBio HiFi human WGS WDL](https://github.com/PacificBiosciences/HiFi-human-WGS-WDL),
driven directly by miniwdl `outputs.json`, a six-column PED, and a GRCh38
reference. Validation generates the canonical WDL-output manifest and resolved
run as pipeline records. Current commands are in `README.md`,
remaining work is in `ROADMAP.md`, and completed decisions and evidence are in
`completed.md`. `impl.md` is the original detailed implementation plan. The
legacy site-specific shell paths remain available but are not the generic API.
Scientific choices are Nextflow parameters and are recorded in the normalized
run. Fixed pedigree/GRCh38/`gtg`/model constraints are inserted internally.

`main.nf` uses explicit entry points: `-entry trio` for the trio workflow and
`-entry pedigree` for the WDL-output pedigree workflow, which validates inputs
before processing.
Both modes share one container image; `--container` selects a version or SIF.
Parameter defaults and entry points live in `main.nf`; workflow implementations
live in `workflows/trio.nf` and `workflows/pedigree.nf`.

### Generic pedigree/model-only path

`workflows/pedigree.nf` validates the contract, normalizes the family VCF, runs pinned
`gtg-ped-map`/`gtg-concordance`, filters WDL model BEDs, reconciles HiPhase and
inheritance phase per selected sample, generates reference-autosome CpGs, and
publishes all-CpG tables, BigWigs, QC, provenance, and a results manifest. The
generic path is GRCh38 `chr1`-`chr22` only and supports WDL v3.3.0/v3.3.1 by
default. Other releases are rejected until they are audited and added.

## Historical shell workflows

The original full-pedigree and trio paths share methylation-processing concepts
but use different phasing sources. Their eight wrappers are archived in
`legacy/`; neither current Nextflow entry point invokes them. See
`legacy/README.md` for the replacement map and count-mode caveats.

### Pedigree-wise

1. `legacy/run-hiphase.sh` — read-backed phasing and haplotagging per sample (HiPhase).
2. `legacy/build-iht-based-haplotype-map-and-phase-variants.sh` — `gtg-ped-map`/
   `gtg-concordance` derive inheritance blocks and a pedigree-wide,
   inheritance-phased VCF.
3. `legacy/aligned_bam_to_cpg_scores.sh` — pb-CpG-tools in `count` and `model` modes on
   haplotagged BAMs.
4. `legacy/phase_meth_to_founder_haps.sh` → `src/phase_meth_to_founder_haps.py`.
   Reconciles read-backed and inheritance-backed phase, builds haplotype-map
   blocks, records mismatch sites, and re-labels hap1/hap2 methylation with
   parental and founder haplotypes.
5. `legacy/expand_to_all_cpgs.sh` → `legacy/src/expand_to_all_cpgs.py`. Joins phased and
   unphased methylation to the full reference CpG set, annotates CpGs affected by
   variants, computes QC, writes final BED/BigWig.

### Trio-wise

1. `legacy/run-whatshap.sh` — pedigree-aware WhatsHap/pedMEC phasing, then haplotags
   child, father, mother BAMs.
2. `legacy/aligned_bam_to_cpg_scores.sh -t ...` — count/model methylation for the three
   samples.
3. `legacy/phase_meth_to_parent_haps.sh` → `src/phase_meth_to_parent_haps.py`. Compares
   the child's phased alleles with each parent's, builds paternal/maternal
   haplotype maps, assigns methylation to parent haplotypes.
4. `legacy/expand_to_all_cpgs.trio.sh` → `src/expand_to_all_cpgs_trio.py`. Adds all
   reference/sample CpGs, per-member unphased methylation, allele-specific
   annotations, QC, visualization tracks.

`trio_dev_data/` is a small checked-in example used by the trio `--dev-dir`
paths. Fixture-preparation scripts and their shared configuration live in
`trio_dev_data/scripts/`; data-creation scripts still depend on site-local source data.

## Repository map

- `main.nf`: parameter defaults and the named trio and pedigree entry points.
- `workflows/trio.nf`, `workflows/pedigree.nf`: workflow-specific helpers,
  processes, validation, and orchestration. Workflow settings are explicit inputs.
- `workflows/common.nf`: shared file validation, index discovery, path resolution,
  and shell argument quoting used by the workflow modules.
- `nextflow.config`: local/Docker/Apptainer/Slurm profiles; executor and resource
  policy belong here or in site-specific profiles.
- `ROADMAP.md`, `completed.md`, `impl.md`: remaining work, completed work, and
  the archived detailed implementation plan, respectively. Do not copy current
  interface details into planning documents.
- `src/prepare_pedigree_run.py`: converts family-WDL miniwdl `outputs.json`, PED,
  and direct workflow settings into private canonical contracts, then performs
  strict manifest, reference, artifact-header/index, release, and
  output-collision validation. It avoids genome-wide record scans; consuming
  stages own record-level checks.
- `src/normalize_joint_vcf.py`, `src/run_gtg_inheritance.py`: deterministic
  all-site/complete-family VCF branches and pinned `gtg` orchestration.
- `src/filter_model_beds.py`, `src/generate_reference_cpgs.py`,
  `src/expand_model_to_all_cpgs.py`: generic model-only filtering and all-CpG
  publication.
- `Dockerfile`, `requirements.txt`, `container-build/gtg.Cargo.lock`: pinned
  shared runtime; do not update the `gtg` commit or Cargo lock independently.
- `.github/workflows/ci.yml`, `requirements-ci.txt`, `pyrightconfig.json`: the
  small GitHub CI contract. It runs targeted static checks, builds the pinned
  image, runs all containerized tests, and exercises the nine-stage workflow
  twice to prove complete `-resume` caching. Keep actions and CI-only tools
  pinned; do not add a runtime matrix without a supported compatibility need.
- `README.md`: authoritative user-facing description, workflow details, and
  final output-column definitions.
- `docs/pedigree_workflow.mmd`: pedigree workflow/data-flow diagram.
- `src/phasing_pedigree.py`, `src/hap_map_pedigree.py`: fetch indexed HiPhase
  and inheritance VCFs by chromosome, reconcile phasing, and build compact
  founder haplotype maps.
- `src/phasing_trio.py`, `src/hap_map_trio.py`: parse per-sample phase sets and
  build paternal/maternal maps for a trio.
- `src/phase_meth_to_founder_haps.py`, `src/phase_meth_to_parent_haps.py`: main
  phase-to-methylation programs. The generic founder path reconciles indexed
  VCFs, reads indexed model BEDs, and publishes methylation chromosome by
  chromosome to bound peak memory; preserve canonical chromosome ordering and
  existing overlap multiplicity.
- `src/expand_to_all_cpgs_trio.py`: shared trio expansion, variant annotation,
  QC, and output helpers imported by `src/trio_model_methylation.py`; its
  historical CLI remains available to the archived wrapper.
- `src/get_meth_hap1_hap2.py`: combines hap1/hap2 pb-CpG-tools BEDs.
- `src/util/`: shared BED/VCF I/O, hap-map output, sorting/indexing, logging
  (`logging.sh` for shell, `logging_util.py` for Python), phase helpers,
  diagnostics.
- `legacy/*.sh`: archived site-specific pipeline wrappers and diagnostic/figure drivers.
- `legacy/src/`: superseded pedigree expansion and reference-CpG commands,
  site-specific sample/diagnostic utilities, and historical notebooks with figures.
  See `src/README.md` for the maintained commands and shared dependencies.
- `trio_dev_data/scripts/*.sh`: fixture preparation and shared configuration.
- `tests/`: unit and regression coverage for validation, normalization,
  inheritance, phasing, all-CpG publication, and nested phase-set handling;
  `tests/run_nextflow_e2e.sh` runs the informative Docker/resume fixture.
- `wiki/`: code-linked conceptual walkthrough with reproducible figures.
- `manuscript/`: paper text, analyses, figure sources; not pipeline code.

## Data contracts and invariants

- BED coordinates are zero-based, half-open; VCF positions are one-based.
  Preserve explicit conversions at file boundaries.
- Chromosome ordering must be version/natural, not lexical; use the existing
  version-sort and sort/compress/index helpers.
- bgzipped BED/VCF outputs generally need tabix/CSI indexes. Do not silently
  change established output columns or filenames without updating downstream
  scripts and `README.md`.
- A variant belongs to the phase set named by that sample's VCF `FORMAT/PS`
  value. Do not infer membership only by overlapping block spans: block spans can
  nest. Each informative SNV must contribute to exactly one `(child phase set,
  parent phase set)` group. The trio hap-map regression tests protect this.
- Trio labels: child hap1 = paternal, child hap2 = maternal; father hap1/hap2 =
  A/B; mother hap1/hap2 = C/D. A/B/C/D identify fixed parental haplotypes, not
  transmitted/non-transmitted status.
- Pedigree path: hap1/hap2 are read-backed labels that must be reconciled with
  paternal/maternal inheritance labels before attaching founder IDs.
- Retain unphasable/uncovered CpGs with null measurements where the all-CpG data
  model calls for them. A left/full join is often biologically meaningful, not an
  accident.
- Bit-vector disagreement sites are QC outputs feeding the `within 50 bp of
  mismatch` annotations. Keep paternal and maternal mismatch tracks separate in
  the trio workflow.
- Count-based and model-based methylation are distinct measurements. Never
  conflate them.
- In generic code, derive reference-dependent filenames from
  `config.reference.name`. A completed sample may still have phasing status
  `no_inheritance_phase`; preserve that status and the valid null-founder
  outputs.
- Large inputs are normal. Prefer Polars/lazy or streaming operations, avoid
  unnecessary pandas conversions, and do not materialize genome-wide Cartesian
  joins.

## Development conventions

- Python 3.11; the repo expects a local `.venv` installed from
  `requirements-dev.txt`, which includes the shared `requirements.txt` runtime
  and CI tooling from `requirements-ci.txt`. See `docs/dependencies.md` for the
  dependency audit. This repo predates uv adoption and has no `pyproject.toml`;
  use the `.venv` form here rather than migrating it.
- Imports rely on both `src` and `src/util` being on `PYTHONPATH`:

  ```bash
  PYTHONPATH=src:src/util .venv/bin/python <script> ...
  ```

- Use Polars for pipeline tables. Keep any bioframe/pandas conversions (interval
  or BigWig APIs) localized.
- Follow existing logging: announce inputs/arguments, dataframe sizes, output
  paths, and completion.
- Reuse `src/util` readers/writers, hap-map writers, and sorting/indexing helpers
  instead of introducing subtly different formats.
- Shell entry points: add `-h/--help`, quote paths, fail on unknown arguments,
  fail fast on missing prerequisites.
- Keep generated data, indexes, logs, and large genomic outputs out of git.
  Small deterministic fixtures belong in `tests/` or `examples/` (note
  `examples/` already holds `apex_trio_relabeling/`).
- Update `README.md` and tests whenever user-facing inputs, output records,
  labels, or workflow commands change.
  Update wiki/manuscript only when
  the corresponding scientific explanation or figure source changes.
- Keep the full workflow for each mode as the primary command. The pedigree
  workflow always validates first. Preserve the compact validation and completion
  summaries when changing process outputs.

## Verification

Run the checks that match the change. The generic suite is designed for the
pipeline container:

```bash
docker run --rm -v "$PWD:/work" -w /work \
  -e PYTHONDONTWRITEBYTECODE=1 \
  -e PYTHONPATH=/work/src:/work/src/util \
  tapestry:dev python -m unittest discover -v -s tests -p 'test_*.py'
```

For workflow changes, run `tests/run_nextflow_e2e.sh`; it executes the synthetic
informative family twice and requires every process to be cached on `-resume`.
On CI failure, its synthetic fixture and lifecycle reports are retained under
`.test-work/e2e.*` for artifact upload; successful and ordinary local runs clean
up automatically. Fixture generation and scientific tests run in the pipeline
container, so the GitHub runner does not become a second scientific runtime.
Real WDL v3.3.0/v3.3.1 CEPH parity and cluster-runtime checks remain release
gates as listed in `ROADMAP.md`. The deterministic
`pyBigWig`/`bedGraphToBigWig` migration test uses the checksum-pinned UCSC binary
in the container and must not be skipped.

For Python changes, also run `.venv/bin/pyright`. For changed shell entry points,
run `bash -n <script>`. For workflow changes, prefer the smallest
`trio_dev_data` region that exercises the modified stages (external tools and the
reference fixture must be installed first). Do not launch the hard-coded
production scripts or large background jobs merely as a test.

For scientific transformations, test invariants rather than only row snapshots:
unique phase-set assignment, no duplicate hap-map blocks, stable coordinate
conventions, expected null preservation, correct haplotype labels, and
sorted/indexable output.
