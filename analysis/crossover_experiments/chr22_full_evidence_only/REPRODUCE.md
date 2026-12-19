# Reproduce the full chr22 crossover analyses

This is the read-only reproduction of the completed CEPH 1463 GRCh38 run. Child NA12879's first haplotype is paternal and the second is maternal. Candidate coordinates and IGV loci are one-based. BED spans and pedigree block intervals are zero-based and half-open. The [standalone comparison guide](STANDALONE.md) gives the audit thresholds, marker-selection rules and map semantics. [Speaker notes](SPEAKER_NOTES.md) follow the Dec 16 deck.

## Run from the repository root

```bash
experiment=analysis/crossover_experiments/chr22_full_evidence_only
dec11="$HOME/.codex/visualizations/2026/12/11/01a2667e-23ce-7d41-a736-a0f87238f1a0"
bash "$experiment/reproduce.sh" "$dec11" --full
```

The command prints a fresh ignored `trio_dev_data/output/chr22_full_evidence_only/reproduction.*` directory and compares deterministic results with the saved artifacts. Allow roughly 2 GB for the driver runs and correction outputs. Omit `--full` to derive the candidate index from the saved correction table and skip fresh methylation calling and the end-to-end timing series. Both invocations rerun the original and corrected-orientation WhatsHap haplotagging. Each driver benchmark alternates split and evidence three times, in fresh processes. `CHR22_PYTHON` can override the default repository `.venv/bin/python` with an absolute path.

The verified local environment used Python 3.13, pysam 0.23.3, Polars 1.36.1, WhatsHap 2.8 and Pillow. Timing scripts use macOS `wait4` RSS units. The full run uses Docker Desktop, the cached Linux amd64 `ghcr.io/quinlan-lab/tapestry:dev` image (ID `sha256:13390feefa6c1fc5662901c36eac809a166ccd203c425ae2528a05af791523ba`) and pb-CpG-tools 3.0.0. The container uses no network and mounts only its new correction directory. The original and corrected calls use model mode, minimum caller coverage 10, MAPQ 1 and four threads. The comparison uses minimum usable coverage 5 on both alleles. The audit applies its own mapping and base quality filters.

### Input locations

Paths beginning with `saved/` below are relative to `trio_dev_data/output/chr22_full_evidence_only/`, the ignored prior-session output directory.

| Input | Purpose |
|---|---|
| `saved/chr22.recombination.txt`, `saved/chr22.crossovers.tsv`, `saved/inferred-crossovers.tsv` and `saved/{paternal,maternal,merged}.hap-map.tsv` | Raw WhatsHap and hap-map-inferred brackets from the published run |
| `saved/{stage3,stage3_markers}/cache/` | Per-stage phased VCF and TBI, six methylation model BEDs and TBIs, trio BAMs and BAIs, and raw bracket records |
| `saved/hp_pilot/cache/` | BAM ranges for the ten sampled windows |
| `saved/stage3_markers/correction/window.bam{,.bai}` and `saved/stage3_markers/correction/check/` | Padded maternal correction window, original and corrected regression baselines |
| `hpc/trio/ceph1463.ped`, `trio_dev_data/input/chr22.fa{,.fai}` | Trio relationships and reference for haplotagging and IGV |
| `trio_dev_data/input/pedigree/` and `trio_dev_data/output/nextflow-trio/per_chrom_phased/chr22.phased.vcf.gz` | IHT table, inheritance and HiPhase VCF fixtures, and the separate 1 Mb WhatsHap solver fixture |
| `$dec11/chr22-segmental-duplication-pairs.tsv`, `$dec11/chr22-crossover-overlap.tsv`, `$dec11/chr22-crossover-segdups.{png,pdf}` | Saved chr22 subset of UCSC hg38 genomicSuperDups, expected bracket overlap, and slide 1 figure |
| `saved/igv_candidate_snapshots/` | Published trio session and indexed display VCF, original screenshots and OCR transcript |

**Sparse BAM caches have data only for the staged windows.** Use the exact-stage cache for exact endpoints, the revised cache for revised endpoints and the background cache for the ten sampled windows. The correction starts from a separate extracted BAM. A whole-BAM scan or query outside the staged ranges requires the published inputs.

## Analyses and their outputs

Outputs below are relative to the printed reproduction directory unless prefixed by `saved/`.

| Analysis | Code under this directory | Outputs and checks |
|---|---|---|
| Raw and inferred duplication overlap | `src/report_whatshap_crossovers.py`, `src/infer_trio_crossovers.py`, `segdup_overlap.py` | `chr22-crossover-overlap.tsv` matches the Dec 11 table byte for byte across all 83 brackets. Uses both chr22 arms of the saved pairs, counts union bases and preserves orientation and pair IDs. Raw overlap is 35/62 (14/25 paternal, 21/37 maternal), and inferred is 14/21 (7/10 paternal, 7/11 maternal). Regenerating the raw crossover TSV, merged hap map and inferred crossover TSV from the saved reports and maps also gave byte-identical tables. The Dec 11 PDF/PNG is the original visualization. Replaying the intersection starts from the normalized duplication-pair table. |
| Exact anchors and flanking markers | `exact/compare.py`, `compare.py`, `marker_pairs.py`, `markers/{changes,check_results,candidate_summary}.py` | The exact stage audited 26 and supported five crossovers. The revised stage audited 42, supported seven crossovers plus one phase correction, and left 54 unresolved. Seventeen informative brackets changed, 16 audited calls used a marker outside the raw bracket, and three candidates have three distinct complete pairs. Per-run `junctions.tsv`, `intervals.tsv`, `clusters.tsv`, `audit/*.tsv`, CpG tables and the revised `comparison.tsv` and `candidate-summary.tsv` match saved results. The audit JSON differs in the recorded PED path, with the same hash and evidence. |
| Linkage and joint-molecule checks | `exact/verify.py`, `markers/verify.py`, `igv/check_clusters.py` | `controls.tsv` and `holdout.tsv` in both stages and `igv_candidate_snapshots/review/joint-molecules.tsv` match. Exact-stage training recovered five decisions and three had parental holdout support. Revised training recovered all eight and six had parental holdout support. The hash split holds out only transmitting-parent molecules from the audit; the published VCF may have used them. Joint checks support the four-marker paternal pattern at 18.35 Mb (21 child molecules), the switch-and-return pattern at 18.74 Mb (nine) and the later artifact assessment at maternal 44.68 Mb (zero for the predicted three-marker maternal pattern). |
| Haplotag disagreement | `haplotags/measure.py`, `haplotags/stage.py` | `haplotag-all/{candidates,candidate-anchors,sampled-markers,sampled-windows}.tsv`. The all-candidate calculation matches slide 4. **30/42** candidates had a mismatch and **971/8,415** observations disagreed after deduplicating sample–marker pairs. The older `--pilot` calculation reproduces its 21 preflagged candidates and four saved tables. Its published 1,136/6,446 pools candidate-anchor rows, including shared parent–marker pairs. The background is **242/26,418**, with 201 discrepancies at 12,702,801. Two windows had no assessable markers. MAPQ/base quality ≥20, unique primary read name per sample and marker. A marker is assessable at ten tagged observations. The pooled counts include all quality-filtered tagged observations. The same molecule can be counted at different markers. |
| Maternal 10.71 Mb deletion | `igv/check_deletion.py` | `igv_candidate_snapshots/review/deletion.tsv`. At the right SNV (10,709,579), 266 primary maternal alignments carry G at the required quality. A deletion spans the left SNV (10,706,416) on 209 and the other 57 start after it. The two-marker maternal audit counts were 95 T–T, 146 G–T, zero G–G. The candidate stays unresolved. |
| 45.23 Mb phase and methylation | `markers/tags.py`, `markers/correction/{window,retag,overlay}.py`, `full.py` | Reverses maternal GT orientation in PS 10595745 from the informative insertion at 45,229,317, then strips HP/PS/PC and re-haplotags the padded window. Original orientation reproduced the saved tags on 436 alignments and the original model tables. At least one flank changed membership for 54 reads. Over BED [45,206,954, 45,248,528), 193 of 205 scored CpG differences changed, with median absolute change 2.1 percentage points, 13 nonpositive-to-positive and seven positive-to-nonpositive. `stage3_markers/full/2-evidence/correction/{window,mother.cpg}.tsv` contain the corrected local results and chromosome-wide comparison with the local overlay. |
| IGV gallery | `igv/{prepare,gallery,verify,check_coordinates}.py`, `igv/check_headers.swift` | Rebuilt the 62-row snapshot plan, 20 close-up requests, HTML and interpretations. Checked all 82 saved PNGs for content and uniqueness. Matched the 79 readable OCR loci and independently checked the other three labels on the original PNGs. `igv_candidate_snapshots/{index.html,interpretations.tsv,snapshot-index.tsv,all.batch}` describe the original published tracks. Annotated audit support and later biological assessment are both covered in the speaker notes. |
| Runtime and CpG metrics | `benchmark.py`, `full.py`, `exact/metrics.py`, `markers/{metrics,summarize}.py` | `stage3/benchmark.tsv`, `stage3_markers/{benchmark,full,benchmark-comparison,outcomes}.tsv`. Both maps use the same 590,488 modeled starts; the revised comparison assigned 587,682 paternal and 587,876 maternal sites and scored 225,916 and 232,122. Regeneration changed values at the correction without adding scorable sites. All six full-run result checks passed. |
| Trio versus pedigree markers | `phasing/{count_markers,reconstruct_whatshap_counts,compare_density}.py` | All four tables under `phasing-marker-comparison/` matched exactly. Over four disjoint IHT blocks (2,925,706 bp), the pedigree used **4,874 markers** (1,665.92/Mb). The trio's prefiltered input had **9,283 sites** (3,172.91/Mb) and its phased-heterozygous output had **5,183 sites** (1,771.54/Mb). IHT marker identities are unavailable in the fixture. This comparison uses block totals on matched spans. |

The marker-density input count uses the variants retained in the WhatsHap output VCF, which carries the prefiltered records forward. Solver eligibility is a separate count. The reconstruction found 62,663 eligible full-chr22 sites and 62,662 phased output positions with a phased heterozygote in at least one trio member. The one eligible position without such output was chr22:11,842,730. In the 1 Mb solver fixture both counts were 1,314. The saved solver log reports two markers skipped for Mendelian conflicts during eligibility filtering. The saved WhatsHap log is `saved/phasing-marker-comparison/whatshap-solver-counts.txt`. In the same 1 Mb slice of the full-chr22 trio output, the union of phased-heterozygous positions was 1,314 (1,163 biallelic SNVs). The corresponding HiPhase and pedigree inheritance VCF unions were 2,939 and 1,417.

### Verified timings

Times are local median split/evidence wall seconds from three iterations per mode. The audit requested 156 windows for exact anchors and 252 for flanking markers. End-to-end evidence includes the local correction and regeneration, excludes network staging, and uses cached inputs with uncontrolled OS page cache. The reproduction values below are from the sequential verification in `saved/reproduction.SSGSQS/`. The initial replay in `saved/reproduction.h1TcJh/` also reproduced the outputs, with some overlap between its driver timing series.

| Series | Saved | Reproduced |
|---|---:|---:|
| Exact driver | 3.50 / 18.86 | 3.29 / 19.15 |
| Revised driver | 3.31 / 30.08 | 3.48 / 31.02 |
| Revised end to end | 3.50 / 34.84 | 3.44 / 34.50 |

Peak RSS is per process and excludes the Docker VM. These measurements cover post-processing one chromosome on this host.

## Published input staging and IGV rendering

The saved inventory describes the read-only file service rooted at the CHPC results tree, `/scratch/ucgd/lustre-labs/quinlan/data-shared/tapestry/trio-chr22-full/results/`. `inventory.py` captures the small reports and HTTP file sizes. `query.py` checks indexed inputs. `fetch.py` stages published VCF/models and audited BAM ranges into the current stage directory, using `../files.tsv` or the absolute path in `CHR22_INVENTORY`. Run `python -m fetch` with `PYTHONPATH` beginning with `$experiment/exact:$experiment` for the original selection and with `$experiment` for the revised selection. Use absolute paths for these entries when changing directories. Follow with `python -m extra` for the independent control SNVs. Run `haplotags/stage.py` in a fresh sibling directory to stage the background windows, and `markers/correction/window.py` inside a fresh revised-stage `correction/` directory to extract the padded maternal window. These acquisition scripts write caches in the current directory and should be run in fresh directories.

The tunnel at `http://127.0.0.1:8000/igv/chr22/trio.xml` was unavailable during the reproduction. The saved snapshots were sufficient to rebuild and verify the gallery. Fresh renders require the tunnel and IGV Desktop 2.19.9. In a fresh gallery folder, place `trio.xml` and the display VCF plus TBI, then run `igv/prepare.py` with the sibling candidate summary and raw crossover TSV. Create a real `images/` directory, then invoke IGV with `-g /absolute/path/to/chr22.fa -b /absolute/path/to/all.batch`. Run `igv/gallery.py` and `igv/verify.py` from that folder. On macOS, extract printed loci with `swift /path/to/igv/check_headers.swift images > rendered-coordinates.tsv`, then run `igv/check_coordinates.py all.batch rendered-coordinates.tsv`. Use the saved manual checks only with the original images and OCR transcript.

## Verification record

Results are under `trio_dev_data/output/chr22_full_evidence_only/reproduction.h1TcJh/` (referenced by the speaker notes) and `trio_dev_data/output/chr22_full_evidence_only/reproduction.SSGSQS/` (sequential benchmark verification). The 9 historical comparison, 13 revised comparison, 10 read-audit, 6 hap-map and 2 hap-map crossover inference fixture tests passed. Reproduced deterministic outputs include the overlap table, audit and map TSVs, held-out read counts, joint molecule counts, both haplotag populations, regenerated haplotype BED rows, corrected CpG scores, the gallery and all four marker tables. Provenance JSON records an absolute PED path on the rerun. The duplication-pair table and original figure are saved inputs. The upstream full UCSC annotation and cytoband source files were unavailable locally. The Nextflow workflow and source deck were used read-only.
