# Trio phasing, crossover rules, and output details

- **Phasing.** WhatsHap pedMEC phases each chromosome from scratch. Before
  phasing, the workflow keeps PASS or `.` sites with called genotypes in all
  three samples and applies site quality (QUAL), genotype quality (GQ), and
  depth (DP) thresholds. The workflow replaces BAM HP/PS tags, preserves MM/ML,
  and calls methylation with pb-CpG-tools in model mode.
  [Prefilter expression and thresholds](../src/prefilter_whatshap_vcf.py)
- **Crossovers.** Each parental switch spans both flanking markers. Compare
  interval edges across both parents for the same child and chromosome.
  Overlapping intervals and shared markers have zero gap. Each event within
  `--crossover-distance-bp` of another is flagged `clustered`.
  Clusters can chain across multiple switches. The full span of each cluster
  or isolated switch is unresolved for every parent with a switch in it.
  [Workflow default](../main.nf) ·
  [chr22 crossover experiment](../analysis/crossover_experiments/README.md)
- **Reports.** The raw WhatsHap report accompanies the screened TSV and BED.
  The TSV uses one-based marker positions and leaves `nearest_gap_bp` blank
  when there is no other event for that child and chromosome. The BED uses
  zero-based half-open intervals and shows missing gaps as `.`.
- **Methylation.** Unresolved sides have null haplotype measurements and
  coverage. Combined calls remain available. The output retains reference CpGs
  (including uncovered sites) and sample-only CpGs from combined calls.
  Allele-specific CpG annotations use the original joint calls. Region selection
  uses the cytosine coordinate and annotation includes the following G. BED
  intervals span both bases, and BigWigs span the cytosine and use a 0–1 scale.
