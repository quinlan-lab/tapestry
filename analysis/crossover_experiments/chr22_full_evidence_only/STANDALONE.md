# Standalone comparison

Run from the repository root with the Tapestry environment. The tests build an indexed synthetic trio and invoke the driver in separate processes. They require no CHPC access.

```bash
experiment=analysis/crossover_experiments/chr22_full_evidence_only
.venv/bin/python "$experiment/test_compare.py" -v
```

To keep a fresh example run, use an unused directory under ignored local outputs.

```bash
PYTHONPATH="$experiment" .venv/bin/python - <<'PY'
from pathlib import Path
from test_compare import fixture, execute
root = Path("trio_dev_data/output/chr22_full_evidence_only/demo")
fixture(root)
print(execute(root))
PY
```

For existing inputs, point the driver at one trio and one chromosome. Supply the complete parent-specific TSV produced by report_whatshap_crossovers.py before any exclusions. The driver assumes an oriented child (hap1 paternal, hap2 maternal). It expects the workflow filenames {kid,dad,mom}.haplotagged.bam and {kid,dad,mom}.hap{1,2}.bed.gz with indexes. Use a new output directory for every run.

```bash
.venv/bin/python "$experiment/compare.py" --mode both --chrom chr22 \
  --crossovers "$fixture/raw.tsv" --ped "$fixture/family.ped" \
  --vcf "$fixture/trio.vcf.gz" --models "$fixture" --bams "$fixture" \
  --diagnostics "$fixture/tracks.tsv" --min-coverage 5 --output "$out"
```

Set `fixture` and `out` first. Omit --diagnostics when no tracks are available. A diagnostic TSV has columns chrom, start, end, track, version, sample, parent. Supply one interval per row, using father, mother or both for scope and a dot for a sample-independent annotation. The driver copies coordinates and provenance to diagnostics.tsv and adds overlapping track names after deciding junctions. An absent track means unknown coverage of that annotation.

## Three marker pairs

Both methods write the following one-based positions in junctions.tsv. Join to the raw TSV, audit-input.tsv and audit/calls.tsv by event_id. The latter two files contain only the selected SNV pairs. A blank coordinate means that search had no safe result.

| Fields | Meaning |
|---|---|
| position1, position2 | Original WhatsHap positions. The event ID and supplied proximity flag stay unchanged |
| informative_left, informative_right | Closest informative variants at or outside the original endpoints. These define crossover uncertainty |
| audit_left, audit_right | Closest compatible single-base variants at or beyond the informative markers. These determine the two read queries |

A marker must be a unique biallelic sequence variant with PASS or missing FILTER, a phased heterozygous transmitting parent and a known child allele for that parent. A homozygous child is informative. A homozygous parent cannot distinguish homologs. Retain suitable endpoints independently. Insertions and deletions can inform the map at their VCF POS. Only SNVs enter the molecule audit.

Search outwards without consulting read counts. Stop at the edge of a unique parent and child phase-set intersection or the nearest same-parent candidate, allowing a shared endpoint. Never search past a change in the local transmitted label for a more distant SNV. A missing informative pair leaves the original boundary in place. A missing audit pair, an incompatible transmission pattern or a phase boundary leaves the evidence decision unresolved. The selection and boundary_source fields distinguish these cases. No audit threshold changes with the search distance.

## Interpretation

- **Coordinates.** Raw markers are one-based inclusive. Both modes use the same BED interval [informative_left − 1, informative_right) when available, otherwise the raw bracket. The bracket_start and bracket_end fields store this effective interval. Both boundary markers are excluded from flank voting. Bracket interiors remain unscored even when their flanks share a block. The exact phase change within a bracket is unknown.
- **Split.** Every bracket breaks that parent's map. Standalone --mode split needs no BAM access. All its boundaries are unadjudicated for short-interval reporting.
- **Evidence.** The shared audit runs with default thresholds and no masks or spacing exclusions. A retained call ends the block as a crossover. A parental phase disagreement can establish relative continuity only if the clean spanning pairs support both reciprocal alternatives (at least three per alternative and 90% combined concordance), the child carries the matching pattern and passes audit, and both local labels match those anchors within a single phase-set pair. All other cases remain unresolved. The original audit reasons and counts stay in audit/ even when the final orientation changes. These same reads provide decision evidence, not independent validation.
- **Maps.** A local label requires a strict majority of informative parent-heterozygous SNV votes in a unique child and parent phase-set intersection. A single vote suffices in this prototype. Phase extents run from first to last phased heterozygous variant. Overlapping phase sets, missing support and ties are conservatively unassigned. A block ID joins consecutive supported flanks only across continuity decisions. Orientation is relative to the block's first local label. It resets at a break. A/B and C/D address the original dad and mom model files. No read changes membership in this comparison. Within-sample rephasing and methylation regeneration are outside this driver's capabilities.
- **Proximity.** The raw clustered column in junctions.tsv preserves the supplied cross-parent flag. The interval flag uses successive unresolved brackets on one parental side with at most 10,000 intervening bases. clusters.tsv also records touching or overlapping pairs with zero available bases. The raw_start and raw_end fields and short-intervals.tsv retain the original intervening sequence even when widening removes all assignable space. Intervening supported boundaries remain effective.
- **CpGs.** Both modes use the union of the six model start coordinates. Assigned means a local label exists. Scored requires usable levels and minimum coverage on the child's corresponding allele and the locally matched parental allele. Blank delta_pp means unscored. Positive values are child minus parent in percentage points. Five reads is a fixture choice. Neither statistical significance nor a gain across an unresolved boundary is inferred.
- **Timing.** In both mode the input preparation and model load are shared. Timing JSON reports component wall times and two anchor fetches per trio member per audited candidate. Use separate split and evidence invocations for future benchmarking. No full-chromosome runtime estimates follow from this fixture.

## Interpreting a supported orientation correction

Check read membership before using the score table for a corrected block. A spanning read has a single HP tag and may agree with local phase on only one flank. In that case the comparison from unchanged model files is provisional. Reproduce the published model on the affected interval, reorient the parental VCF phase set, re-haplotag overlapping reads, regenerate the affected models and compare the same CpG coordinates. Keep the raw score tables for comparison.

The full chr22 rerun used a separate, window-specific post-processing step for the maternal correction. See [the local report](../../../trio_dev_data/output/chr22_full_evidence_only/stage3_markers/report.md) and [benchmark wrapper](full.py) when the ignored outputs are present. This step has no genome-wide implementation.
