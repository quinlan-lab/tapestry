# Speaker notes for the Dec 16 chr22 update

## 1. Full chr22 run on chpc: Some predicted crossovers overlap seg dups

Duplicated sequence intersects 35 of 62 raw WhatsHap brackets and 14 of 21 brackets inferred from the hap map. For WhatsHap, the counts are 21 of 37 maternal and 14 of 25 paternal. For hap-map inference, they are 7 of 11 maternal and 7 of 10 paternal. The figure marks a bracket as overlapping if any part intersects a UCSC GRCh38 duplication arm. The arcs connect the midpoints of paired copies on chr22. A bracket can hit more than one copy, so overlap bases were counted over the union. Overlap flags a locus for review. The duplication annotation alone cannot establish whether a crossover occurred.

**Script** `analysis/crossover_experiments/chr22_full_evidence_only/segdup_overlap.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/reproduction.h1TcJh/chr22-crossover-overlap.tsv`. The original figure and paired-arm annotation are catalogued in `analysis/crossover_experiments/chr22_full_evidence_only/REPRODUCE.md`.

## 2. Phase switch errors

A child whose paternal alleles match local label A on the left and local label B on the right could have inherited two different homologs across a crossover. The same pattern could come from one homolog whose VCF labels switched. The diagram is illustrative. Both explanations fit even with perfect matches on each flank, so we look for molecules that link informative bases across the gap. We leave linkage unresolved when the bridge is weak and retain the local assignments where supported.

**Script** `analysis/crossover_experiments/chr22_full_evidence_only/compare.py` and `analysis/crossover_experiments/chr22_full_evidence_only/markers/verify.py`

**Evidence** `analysis/crossover_experiments/chr22_full_evidence_only/assets/unresolved-junction-bitvectors.png` and `trio_dev_data/output/chr22_full_evidence_only/stage3_markers/controls.tsv`.

## 3. Disagreement between vcf phase (used in bitvector matching) and bam haplotags (used to retrieve methylation)

A tagged read–marker observation compares the base on one read with the phased VCF allele indexed by that read's HP tag. A read can contribute observations at several markers. We use primary alignments, require mapping and base quality of at least 20, and count a read name once per sample and marker. A mismatch shows that the read's tag and the local allele disagree. The confirmed case at 45.23 Mb demonstrates the downstream effect. After local phase correction, re-haplotagging and model regeneration, 193 of 205 scored maternal CpG differences changed. The score coverage was the same.

**Scripts** `analysis/crossover_experiments/chr22_full_evidence_only/haplotags/measure.py` and `analysis/crossover_experiments/chr22_full_evidence_only/markers/correction/overlay.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/reproduction.h1TcJh/haplotag-all/candidate-anchors.tsv` and `trio_dev_data/output/chr22_full_evidence_only/stage3_markers/correction/check/window.tsv`.

## 4. Disagreement is common at crossover candidates

Of the 42 candidates that entered the revised read audit, 30 had at least one parental HP–VCF mismatch at a selected SNV. One qualified as a phase-label reversal. When the same parent and marker appear in multiple candidate brackets, count that marker's reads once in the pooled total. This gives 971 of 8,415 observations, or 11.5%. The candidate count gives every bracket equal weight, whereas the pooled rate gives more weight to markers with more tagged reads. Both describe the audited subset of this trio.

**Script** `analysis/crossover_experiments/chr22_full_evidence_only/haplotags/measure.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/reproduction.h1TcJh/haplotag-all/candidates.tsv` and `trio_dev_data/output/chr22_full_evidence_only/reproduction.h1TcJh/haplotag-all/candidate-anchors.tsv`.

## 5. Disagreement is rare elsewhere

We centered one 10-kb window in each of ten equal strata along chr22 and checked all three individuals. Eight windows had assessable phased markers. There were 242 mismatches in 26,418 observations, or 0.92%. Chr22:12,702,801 accounted for 201 of the 242 mismatches (83%). All 201 were HP2 observations carrying G in disagreement with the VCF, with zero opposite observations in HP1. The discrepancy was one-sided and its cause remains unresolved. This is a sampled baseline from 80 kb of assessable sequence in one trio.

**Scripts** `analysis/crossover_experiments/chr22_full_evidence_only/haplotags/stage.py` and `analysis/crossover_experiments/chr22_full_evidence_only/haplotags/measure.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/hp_pilot/sampled-windows.tsv` and `trio_dev_data/output/chr22_full_evidence_only/hp_pilot/sampled-markers.tsv`.

## 6. Possible origin of phase disagreements

WhatsHap's pedigree model balances read agreement with recombination costs and Mendelian inheritance across a phase block. That trade-off is one possible explanation for a local mismatch. The local read counts do not establish how the solver reached the published phasing.

For a concrete example, the maternal IGV view at chr22:45,228,939–45,229,669 shows the original HP groups, VCF markers and published methylation tracks at the 45,229,289–45,229,317 bracket. The selected right SNV is 45,229,319. Across the two SNVs, 28 and 22 maternal molecules supported the reciprocal phase, and 10 child molecules carried the implied transmitted pattern. The held-out maternal subset supported the same reversal. The displayed methylation tracks are from the published orientation. The corrected local models come from the separate regeneration.

**Scripts** `analysis/crossover_experiments/chr22_full_evidence_only/markers/verify.py`, `analysis/crossover_experiments/chr22_full_evidence_only/markers/correction/retag.py` and `analysis/crossover_experiments/chr22_full_evidence_only/igv/prepare.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/igv_candidate_snapshots/images/57_mother_45229289-45229317.png` and `trio_dev_data/output/chr22_full_evidence_only/stage3_markers/holdout.tsv`.

## 7. Breakdown of whatshap crossover candidates

The 59 recombination rows expand to 62 parent-specific candidates, 25 paternal and 37 maternal. The exact-anchor audit evaluated 26 and supported five crossovers. The revised audit evaluated 42 candidate pairs, 16 using at least one marker outside the raw bracket. The closest informative variants define the uncertainty bracket, and compatible flanking SNVs define the read queries. This recovered two more maternal crossovers and the 45.23 Mb phase-label reversal. Of the 54 unresolved, 34 had inconclusive read audits and 20 lacked a suitable marker pair. Here, “audited” means a suitable pair was evaluated. Some pairs had inadequate spanning evidence.

**Scripts** `analysis/crossover_experiments/chr22_full_evidence_only/compare.py`, `analysis/crossover_experiments/chr22_full_evidence_only/marker_pairs.py` and `analysis/crossover_experiments/chr22_full_evidence_only/markers/candidate_summary.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/stage3_markers/candidate-summary.tsv` and `trio_dev_data/output/chr22_full_evidence_only/stage3_markers/comparison.tsv`.

## 8. Read-supported crossover calls

Seven candidates passed the two-marker audit. The later review examined nearby calls together and left four credible candidates for the conventional crossover count. The strongest were paternal 20.96 Mb and maternal 26.90 and 45.10 Mb, all with held-out parental phase support. Paternal 18.35 Mb remained credible because 21 child molecules carried the expected four-marker pattern, although one paternal homolog had only five spanning molecules. At paternal 18.74 Mb, nine child molecules carried a switch-and-return pattern across four markers and the intervening tract had one informative marker. We held those two out of the conventional crossover count pending further evidence. At maternal 44.68 Mb, zero child molecules spanning all three checked markers carried the predicted maternal pattern. Review favored an artifact there despite the two-marker audit support. The original phasing may have used the held-out reads.

The gallery shows the child and transmitting parent, original HP groupings, marker pairs, published hap maps and methylation. Overview loci for the strongest three are chr22:20,958,480–20,962,842, chr22:26,895,574–26,905,360 and chr22:45,100,956–45,102,472. The paternal 18.35 Mb view is chr22:18,351,250–18,359,100. The two 18.74 Mb views cover chr22:18,737,317–18,738,115 and chr22:18,737,483–18,742,665. The maternal 44.68 Mb audit-supported view is chr22:44,674,687–44,680,248. The numerical tract checks come from the spanning-molecule table, since displayed reads can be downsampled.

**Scripts** `analysis/crossover_experiments/chr22_full_evidence_only/igv/check_clusters.py`, `analysis/crossover_experiments/chr22_full_evidence_only/igv/gallery.py` and `analysis/crossover_experiments/chr22_full_evidence_only/markers/verify.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/igv_candidate_snapshots/review/joint-molecules.tsv`, `trio_dev_data/output/chr22_full_evidence_only/igv_candidate_snapshots/snapshot-index.tsv` and `trio_dev_data/output/chr22_full_evidence_only/stage3_markers/holdout.tsv`.

## 9. Finite length of long reads drive unresolved crossover calls

Depth at one marker can hide missing linkage across the two markers. In the maternal IGV view chr22:10,705,362–10,710,633, the selected SNVs are 10,706,416 and 10,709,579. Of 266 quality-filtered maternal primary alignments with G at the right marker, 209 have a deletion over the left marker and 57 start after it. This makes the two-marker count selective for right-marker T even though the right pileup shows many G reads. The read track and orange marker positions show the geometry. The CIGAR check establishes the counts. The predicted child pair received zero spanning support and the junction stayed unresolved. At nearby calls, check the entire cluster on the same molecules, as in the 18.74 and 44.68 Mb examples.

**Scripts** `analysis/crossover_experiments/chr22_full_evidence_only/igv/check_deletion.py`, `analysis/crossover_experiments/chr22_full_evidence_only/igv/check_clusters.py` and `analysis/crossover_experiments/chr22_full_evidence_only/igv/prepare.py`

**Evidence** `trio_dev_data/output/chr22_full_evidence_only/igv_candidate_snapshots/images/02_mother_10707534-10709579.png`, `trio_dev_data/output/chr22_full_evidence_only/reproduction.h1TcJh/igv_candidate_snapshots/review/deletion.tsv` and `trio_dev_data/output/chr22_full_evidence_only/igv_candidate_snapshots/review/joint-molecules.tsv`.

## 10. Next Steps [Aaron]

The inset shows filters for `recombinator.py`. The trio workflow's WhatsHap input filter is a separate step. It checks PASS or unset, site QUAL ≥20 and complete trio genotypes with GQ ≥20 and DP ≥10. The published input retained short indels. The proposed SNV-only and blacklist exclusions are follow-up experiments. When comparing marker density, specify the denominator. Over the same four disjoint inheritance blocks, the pedigree table reports 4,874 input markers, the trio's prefiltered VCF carries 9,283 sites and its phased output has 5,183 positions heterozygous and phased in at least one trio member. These counts describe different stages.

**Scripts** `src/prefilter_whatshap_vcf.py` and `analysis/crossover_experiments/chr22_full_evidence_only/phasing/compare_density.py`

**Evidence** `workflows/trio.nf`, `trio_dev_data/input/pedigree/CEPH1463.GRCh38.iht.sorted.txt` and `trio_dev_data/output/chr22_full_evidence_only/phasing-marker-comparison/marker-density.tsv`.
