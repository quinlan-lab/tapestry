# Trio fixture preparation

Run these commands from the repository root. The scripts take an explicit data
directory; the checked-in fixture uses `trio_dev_data/input/`.

| Script | Purpose |
|---|---|
| [trio_dev_data_config.sh](trio_dev_data_config.sh) | Shared GRCh38 region and trio sample IDs; sourced by the preparation scripts and crossover analysis. |
| [trio_dev_data_create.sh](trio_dev_data_create.sh) | Subset source VCF/BAMs into a trio fixture. Requires CHPC source data or `TAPESTRY_SOURCE_VCF` and `TAPESTRY_SOURCE_BAM_DIR` overrides. Archives existing inputs and outputs. |
| [trio_dev_data_get_ref.sh](trio_dev_data_get_ref.sh) | Download and index the full fixture chromosome reference, preserving genomic coordinates. Used by CI and trio smoke tests. |
| [trio_dev_data_create_pedigree.sh](trio_dev_data_create_pedigree.sh) | Extract matching original HiPhase/inheritance outputs into `input/pedigree/`. Requires original pedigree outputs or `TAPESTRY_READ_PHASED_DIR` and `TAPESTRY_INHERITANCE_DIR` overrides. |

For an existing fixture, prepare its reference with:

```bash
bash trio_dev_data/scripts/trio_dev_data_get_ref.sh trio_dev_data
```

When source data are available, create or replace the fixture with:

```bash
bash trio_dev_data/scripts/trio_dev_data_create.sh trio_dev_data
bash trio_dev_data/scripts/trio_dev_data_get_ref.sh trio_dev_data
bash trio_dev_data/scripts/trio_dev_data_create_pedigree.sh trio_dev_data
```

See the [main README](../../README.md#trio-workflow) for Nextflow commands and
[trio smoke tests](../../tests/README.md) for verification.
