# Trio phasing, crossover rules, and output details

- **Phasing.** WhatsHap pedMEC phases each chromosome from scratch. Before
  phasing, the workflow keeps PASS or `.` sites with called genotypes in all
  three samples and applies site quality (QUAL), genotype quality (GQ), and
  depth (DP) thresholds.
  [Prefilter expression and thresholds](../src/prefilter_whatshap_vcf.py)
- **Crossovers.** WhatsHap reports a candidate switch when the inferred
  haplotype transmitted by a parent changes between two markers.
  If both parents switch between the same
  markers, the workflow records one candidate per parent.

  For each child and chromosome, the workflow compares crossover candidates from both
  parents. A candidate
  is flagged `clustered` if its smallest gap to another candidate is at most
  `--crossover-distance-bp`. Linked candidates form one cluster even if the
  first and last candidates are farther apart than the cutoff.

  The workflow leaves the child's assignment to each parent's
  haplotype unresolved from the cluster's first marker through its last marker,
  including both endpoints and any gaps between candidate crossover.

  For example, with `--crossover-distance-bp 20`, paternal candidates at
  100–110 and 160–170 and a maternal candidate at 130–140 form one cluster.
  Each consecutive gap is 20 bp, so both parental assignments are unresolved
  across positions 100–170, inclusive.

  [Workflow default](../main.nf) ·
  [chr22 crossover experiment](../analysis/crossover_experiments/README.md)
- **Reports.** The raw WhatsHap report accompanies the screened TSV and BED.
  The TSV uses one-based marker positions and leaves `nearest_gap_bp` blank
  when there is no other event for that child and chromosome. The BED uses
  zero-based half-open intervals and shows missing gaps as `.`.
- **Haplotagging and methylation calling.** The workflow removes existing BAM
  `HP` and `PS` tags, then uses WhatsHap to assign new tags from the phased
  variants. It preserves the `MM` and `ML` tags that pb-CpG-tools uses to call
  methylation in model mode.
- **Methylation outputs.** Unresolved sides have null haplotype measurements
  and coverage. Combined calls remain available. The output retains reference CpGs
  (including uncovered sites) and sample-only CpGs from combined calls.
  Allele-specific CpG annotations use the original joint calls. Region selection
  uses the cytosine coordinate and annotation includes the following G. BED
  intervals span both bases, and BigWigs span the cytosine and use a 0–1 scale.
