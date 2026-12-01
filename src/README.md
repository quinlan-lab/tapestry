# Pipeline implementation

Nextflow stages and runs the Python commands here; this directory remains part
of the runtime. The workflow definitions in `workflows/` own orchestration,
dependencies, resources, and publication.

| Role | Commands and modules |
|---|---|
| Trio preparation and phasing | `prefilter_whatshap_vcf.py`, `report_whatshap_crossovers.py`, `phase_meth_to_parent_haps.py` |
| Trio model publication | `trio_model_methylation.py` |
| Trio implementation modules | `phasing_trio.py`, `hap_map_trio.py`, `expand_to_all_cpgs_trio.py` |
| Optional read-based crossover investigation | `filter_whatshap_crossovers_by_reads.py` (tested standalone tool, outside the default workflows) |
| Pedigree input preparation | `prepare_pedigree_run.py`, `normalize_joint_vcf.py`, `run_gtg_inheritance.py`, `filter_model_beds.py` |
| Pedigree phasing and publication | `phase_meth_to_founder_haps.py`, `generate_reference_cpgs.py`, `expand_model_to_all_cpgs.py` |
| Pedigree summaries and provenance | `capture_versions.py`, `summarize_haplotype_methylation.py`, `summarize_transmission_methylation.py`, `write_results_manifest.py` |
| Pedigree visualization | `build_interactive_pedigree.py`, `plot_static_pedigree.py`, `plot_transmission_qc.py` |
| IGV access | `trio_model_methylation.py` writes allele-specific CpG tracks; the Nextflow `CREATE_TRIO_IGV_SESSION` stage uses `create_trio_igv_session.py` to build XML sessions; `serve_data_for_igv.py` serves data over HTTP and prints session URLs for local or SSH-tunneled access |
| Pedigree implementation modules | `phasing_pedigree.py`, `hap_map_pedigree.py` |
| Utilities used by both workflows | `get_meth_hap1_hap2.py` and shared helpers in `util/` |

`expand_to_all_cpgs_trio.py` retains its historical CLI, but also supplies expansion
and annotation functions imported by `trio_model_methylation.py`.
`phase_meth_to_parent_haps.py` is both a direct Nextflow command and an imported
methylation-assignment implementation. Preserve these modules and their shared
readers even though their original shell wrappers are archived.

Run Python commands from the repository root with both import directories set:

```bash
PYTHONPATH=src:src/util .venv/bin/python src/<command>.py --help
```

Historical standalone commands and notebooks live in
[`legacy/src/`](../legacy/src/). See the
[archive guide](../legacy/README.md#archived-python-and-notebooks) for their
replacements and execution assumptions.
