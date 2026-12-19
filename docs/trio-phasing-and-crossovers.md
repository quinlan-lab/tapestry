# Trio phasing, crossover detection, and methylation

- **Phasing.** WhatsHap pedMEC phases each chromosome from scratch. Before
  phasing, the workflow keeps PASS or `.` sites with called genotypes in all
  three samples and applies site quality (QUAL), genotype quality (GQ), and
  depth (DP) thresholds.
  [Prefilter expression and thresholds](../src/prefilter_whatshap_vcf.py)
- **Crossover candidates.** WhatsHap reports a candidate when the inferred
  transmitted haplotype changes between two markers. The report records one
  candidate per parent when both switch at the same marker pair. See the
  [chr22 reproduction guide](../analysis/crossover_experiments/chr22_full_evidence_only/REPRODUCE.md)
  for the experimental evidence-only comparison.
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

## Audit crossover reports after a trio run

The [crossover read audit](../analysis/crossover_experiments/audit_whatshap_crossovers_by_reads.py)
accepts either the WhatsHap report or the haplotype-map report. Run it on
published results with the original indexed HiFi BAMs or their corresponding
indexed IGV BAMs.

1. Exclude brackets that intersect a segmental duplication arm or an optional
   assembly-matched blacklist. The audit counts overlap across the whole
   bracket and merges overlapping annotation records before counting bases.
2. Flag brackets within 10 kb of another call for the same child and chromosome
   with the example setting below. This includes calls from either parent, and
   a masked call can still flag a nearby call. The cutoff is provisional.
3. Require a phased biallelic SNV pair that can distinguish the transmitting
   parent's two haplotypes and that predicts a recombinant child haplotype. For
   haplotype-map calls, check the gap's two boundary SNVs first. If those fail
   the phase check, seek the nearest compatible pair within 2 kb outside the
   gap. Both approaches require matching phase sets and unmasked sequence.
4. Audit the remaining marker pairs in the indexed BAMs. The audit checks for
   conflicting bases from the same molecule and counts high-quality,
   primary-alignment reads spanning both markers. A retained call needs at
   least three reads per parental haplotype and three child reads carrying the
   recombinant pattern. It also needs at least 90% concordance with the
   phased allele pairs in both samples. Low coverage or unresolved phase goes
   to review. A read spanning both markers can be unavailable for wide brackets.

The WhatsHap maintainer identifies segmental duplications and nearby calls as
common sources of false positives. The same duplicated arms can be excluded
when interpreting HiFi methylation, where reads can be assigned to the wrong
copy. [WhatsHap issue discussion](https://github.com/whatshap/whatshap/issues/295#issuecomment-801200899)

For GRCh38 chr22, convert the UCSC `genomicSuperDups.txt.gz` table to BED.
Use a mask whose contig names match the run. Include all chromosomes for a
multi-chromosome call set.

```bash
gzip -dc genomicSuperDups.txt.gz | awk 'BEGIN {OFS="\t"} $2=="chr22" {print $2,$3,$4}' > chr22.segdup.bed

results=/path/to/trio-chr22-full/results
alignments="$results/per_chrom_calling/chr22/haplotagged"
phased="$results/per_chrom_phased"
audit=analysis/crossover_experiments/audit_whatshap_crossovers_by_reads.py
common=(
  --phased-vcf "$phased/chr22.phased.vcf.gz"
  --ped hpc/trio/ceph1463.ped
  --segdup-bed chr22.segdup.bed
  --blacklist-bed hg38-blacklist.v2.bed.gz
  --cluster-distance-bp 10000
  --bam NA12879 "$alignments/kid.haplotagged.bam"
  --bam NA12877 "$alignments/dad.haplotagged.bam"
  --bam NA12878 "$alignments/mom.haplotagged.bam"
)
PYTHONPATH="$PWD/src" python3 "$audit" "${common[@]}" \
  --crossovers "$phased/chr22.crossovers.tsv" --output-dir "$results/crossover-filter/whatshap"
PYTHONPATH="$PWD/src" python3 "$audit" "${common[@]}" --inferred-child NA12879 \
  --crossovers "$results/per_chrom_hap_maps/chr22/inferred-crossovers.tsv" \
  --output-dir "$results/crossover-filter/hap-map"
```

Annotation downloads are available from [UCSC segmental duplications](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz)
and the [ENCODE blacklist repository](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/hg38-blacklist.v2.bed.gz).

`calls.tsv` lists every bracket with its reason codes. `retained.tsv`,
`flagged.tsv`, and `unresolved.tsv` are subsets. `anchor-evidence.tsv` lists
per-marker molecule counts for audited calls. The original bracket columns
are zero-based and half-open. The audited marker columns are one-based.
The results are evidence for candidate review. The thresholds have no
independent sensitivity or precision estimates.

When a segmental duplication mask is supplied, the audit writes its merged
coordinates to `segdup-mask.bed`. Load it in IGV alongside the methylation
tracks or use `bedtools intersect -v -a <cpg.bed.gz> -b <segdup-mask.bed>`
to exclude overlapping CpGs from a downstream analysis. The audit runs
after phasing and methylation calling.
