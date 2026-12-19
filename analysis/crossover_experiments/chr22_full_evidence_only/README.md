# Full chr22 evidence-only stitching experiment

[Reproduction commands and verified results](REPRODUCE.md) · [Speaker notes](SPEAKER_NOTES.md)

Start with the crossover brackets predicted by WhatsHap in the completed CEPH 1463 GRCh38 run (child NA12879, father NA12877, mother NA12878). Use the raw brackets before any cluster-based exclusions and audit eligible candidates individually. Build the parental hap maps using evidence-only stitching, so each block represents a span with supported linkage.

## What makes a junction unresolved

Even when the child’s paternal alleles are known on both flanks, their bit vectors can match the father’s A on the left and B on the right with perfect concordance under two explanations. A true crossover changes the inherited homolog. A paternal phase-switch error changes the label of the same homolog. More matching SNPs on either flank does not distinguish those explanations. **An independent method must anchor the father’s labels across the gap**, for example held-out paternal molecules spanning both sides or an independently phased paternal assembly.

![At an unresolved junction, identical A-to-B matches fit either a true crossover or a paternal phase-switch error. Colors show the physical paternal homolog.](assets/unresolved-junction-bitvectors.png)

If both flanks show higher methylation in the child than on their locally matched paternal alleles, report the gains by block after checking allelic coverage. At each CpG, require enough confidently assigned reads with usable methylation calls on both the child’s paternal haplotype and the father’s locally matched haplotype. Leave the comparison unscored if either falls below the minimum coverage threshold. Across the unresolved junction, the child may be compared with two different paternal homologs or with one homolog carrying two labels. A tract-wide gain relative to one inherited homolog requires independent linkage evidence.

![Illustrative local methylation gains of 60 and 55 percentage points on opposite sides of an unresolved junction.](assets/unresolved-junction-methylation.png)

## Evidence-only stitching

- **Supported crossover.** End that parent’s transmitted-haplotype block and record the switch.
- **Resolved as continuity.** If the evidence establishes a phase-label switch and supports inheritance of the same homolog across the junction, correct the relative orientation and stitch.
- **Unresolved junction.** If the audit is inconclusive or cannot evaluate the candidate, keep the junction unresolved unless independent evidence establishes linkage. Break that parent’s hap map at the bracket and preserve supported local assignments on both sides. Evaluate the other parent separately.

**Retain and flag short intervals between nearby unresolved junctions.** For each parent, flag the interval as `clustered` when successive unresolved brackets are within 10 kb. Keep it as a separate interval with its coordinates, marker support, and assignment status. Report a local haplotype where the evidence supports one and leave the interval unassigned otherwise. Each unresolved junction remains a linkage boundary. Preserve the original brackets, proximity flags, and audit outcomes so users can decide how to handle flagged intervals.

Annotate low-coverage stretches, marker deserts, segmental duplications, and ENCODE blacklist overlaps separately for diagnostics. Record their coordinates, sample or parental side where applicable, and track versions. Keep these annotations separate from the break decision so their effect on linkage and CpG coverage can be evaluated.

## Implementation stages

### 1. Verify access and inventory inputs

Use the full CHPC run at `/scratch/ucgd/lustre-labs/quinlan/data-shared/tapestry/trio-chr22-full/results`. Inventory the pre-exclusion WhatsHap bracket TSV, original phased VCF and index, trio BAMs and indexes, pedigree, per-haplotype CpG models with coverage, and diagnostic tracks. Check that sample IDs, assembly, and contig names agree and that indexed queries work. Keep published hap maps for comparison.

Treat the published CHPC run as read-only. Verify whether the full analysis can run on a CHPC compute node with indexed input access and stream its results back to a local output directory. IGV can display the results afterward. [IGV server](../../../tools/serve_data_for_igv.py)

> **Prompt.** Verify CHPC access and inventory the full chr22 inputs. Report which files are available, where they live, what was verified, and what is missing or inaccessible. If CHPC access is blocked, stop and report the blocker.

### 2. Build the post-processing prototype

Put the experimental driver and comparison code in this directory, `analysis/crossover_experiments/chr22_full_evidence_only/`. Reuse the sibling [read-audit CLI](../audit_whatshap_crossovers_by_reads.py) and existing hap-map and methylation code where their interfaces fit. Save audit tables, hap maps, CpG outputs, and benchmark logs in a local output directory outside version control. Audit eligible raw brackets individually and use proximity only to flag retained short intervals. Write per-parent junction decisions and hap-map intervals with evidence, coordinates, and diagnostic flags. If existing read-to-haplotype assignments are valid within the interval, use the corrected map to match the child’s existing CpG calls to the correct parental haplotype. If the correction changes which haplotype a sample’s reads belong to, update the haplotags and regenerate the affected methylation calls.

> **Prompt.** Implement the split-at-every-candidate baseline and evidence-only stitching as a post-processing comparison from raw brackets. Preserve audit evidence, record the three junction outcomes, and retain flagged short intervals. Test a supported crossover, a supported orientation correction, an unresolved junction, and parent-specific boundary and interval behavior using local fixtures.

### 3. Validate and benchmark on CHPC

Run both modes on the full chr22 inputs. Check the paternal crossover at 20.96 Mb, the maternal crossover at 45.10 Mb, and the maternal phase disagreement at 45.23 Mb programmatically from indexed reads. Compare independently checked junction accuracy, informative-marker concordance, per-parent assigned CpGs, complete tracts, and supported allele-specific gains. Use the same evaluable loci and report method-specific coverage. Record the number of flagged intervals and their assigned and unassigned CpG counts. Follow the runtime benchmark below. Successful validation on full chr22 qualifies the method for genome-wide deployment.

> **Prompt.** Run the two modes on CHPC, verify the controls, score held-out linkage evidence and methylation outcomes when available, and benchmark runtime. Report what evidence-only stitching resolves, its errors and unresolved cases, and how much time the BAM audit adds.

### 4. Deploy as the genome-wide trio workflow default

Once the full chr22 comparison validates the method, move reusable code into `src/` and make evidence-only stitching the default for all chromosomes in the [trio Nextflow workflow](../../../workflows/trio.nf). Take the raw bracket report and indexed trio reads after phasing. Feed the audited per-parent hap maps into methylation expansion and publish junction evidence and interval flags for IGV. Reuse methylation models for relative transmission-map corrections. Where a verified correction changes within-sample phase, propagate it through the phased VCF, haplotags, and affected methylation models.

> **Prompt.** Make the chr22-validated method the genome-wide default in the trio Nextflow workflow. Check that the standalone and workflow results agree on the same fixture, including junction decisions, flagged intervals, and CpG assignments. Run an end-to-end smoke test of the new default.

## Runtime benchmark

On CHPC, time evidence-only stitching and the split-at-every-candidate baseline from the same published inputs through the same hap-map and CpG outputs. Run each mode at least three times in interleaved order with the same CPU allocation, indexed BAMs, and storage. Record cache conditions. Include any required re-haplotagging or methylation regeneration in the end-to-end total.

Report median and range of wall time, CPU time, and peak memory. Time candidate preparation, BAM auditing, and hap-map and CpG assignment separately. For the BAM audit, record calls audited, windows queried, and bytes read where measurable. Include the full audit cost in the evidence-only total and report audit reuse savings separately. Record the time to stream results back locally separately when measurable.
