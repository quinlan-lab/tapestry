# Legacy shell workflows

Run commands from the repository root. These instructions describe the original
site-specific deployment; the [README](../README.md) is the entry point for the
shared-container Nextflow workflows.

## Status and Nextflow replacements

The eight original pipeline wrappers are archived in this directory.
Neither Nextflow entry point invokes them. Run archived commands from the
repository root, for example `bash legacy/run-whatshap.sh --dev-dir trio_dev_data`.
They retain site-specific paths, tool assumptions, and historical output layouts;
archiving them does not establish compatibility with current fixtures or tools.

[`trio.ped`](./trio.ped) is the original CEPH1463 production trio pedigree used
by the archived wrappers. The current development fixture has its own pedigree
at `trio_dev_data/input/trio.ped`.

Both Nextflow paths currently process **model methylation only**. The archived
pipelines also called and processed count methylation, so they are not exact
end-to-end equivalents. Keep the archive for that behavior and the real-data
parity work tracked in [ROADMAP.md](../ROADMAP.md).

### Trio wrappers

| Archived script | Current replacement |
|---|---|
| [`run-whatshap.sh`](./run-whatshap.sh) | `PHASE_TRIO_CHROMOSOME` phases each target; `MATCH_TRIO_BIT_VECTORS` generates per-member block lists; `CALL_TRIO_MODEL` haplotags the three BAMs. Nextflow also filters input variants and screens crossovers. |
| [`aligned_bam_to_cpg_scores.sh`](./aligned_bam_to_cpg_scores.sh) (trio mode) | `CALL_TRIO_MODEL` calls pb-CpG-tools in model mode for all three members. Count calling is outside the current workflow. |
| [`phase_meth_to_parent_haps.sh`](./phase_meth_to_parent_haps.sh) | `MATCH_TRIO_BIT_VECTORS` calls `src/phase_meth_to_parent_haps.py --skip-methylation` to build maps/mismatch tracks; `EXPAND_TRIO_MODEL` assigns model methylation through `src/trio_model_methylation.py`. |
| [`expand_to_all_cpgs.trio.sh`](./expand_to_all_cpgs.trio.sh) | `EXPAND_TRIO_MODEL` calls `src/trio_model_methylation.py` for reference CpGs, expansion, variant/allele-specific annotations, mismatch proximity, indexed BED, nine model BigWigs, and QC. |

`src/trio_model_methylation.py` consumes already-called model BEDs and already-built
parental maps. Its work previously spanned the methylation-assignment part of
`src/phase_meth_to_parent_haps.py` (launched by `phase_meth_to_parent_haps.sh`)
and the expansion/publication work in `src/expand_to_all_cpgs_trio.py` (launched
by `expand_to_all_cpgs.trio.sh`, which also ran `legacy/src/write_all_cpgs_in_reference.py`).
It performs those tasks per chromosome/target and writes model-only outputs.

**Those Python modules are still active dependencies.** The new driver imports
`phase_meth_to_parent_haplotypes` from `src/phase_meth_to_parent_haps.py`, expansion
and annotation functions from `src/expand_to_all_cpgs_trio.py`, and BED readers
from `src/get_meth_hap1_hap2.py`. The matcher also remains a direct Nextflow CLI.
The archived shell wrappers are superseded for Nextflow runs; their underlying
Python implementations must not be removed merely because the wrappers moved.

### Pedigree wrappers

| Archived script | Current replacement |
|---|---|
| [`run-hiphase.sh`](./run-hiphase.sh) | Upstream PacBio family WDL supplies HiPhase VCFs and block lists. Pedigree Nextflow consumes these artifacts; it does not run HiPhase or haplotag BAMs. |
| [`aligned_bam_to_cpg_scores.sh`](./aligned_bam_to_cpg_scores.sh) (pedigree mode) | Upstream WDL supplies model BEDs; `FILTER_MODEL_BEDS` applies Tapestry's coverage policy. Pedigree Nextflow does not call methylation from BAMs. |
| [`build-iht-based-haplotype-map-and-phase-variants.sh`](./build-iht-based-haplotype-map-and-phase-variants.sh) | `NORMALIZE_JOINT_VCF` and `RUN_GTG_INHERITANCE`, using `src/normalize_joint_vcf.py` and `src/run_gtg_inheritance.py`. |
| [`phase_meth_to_founder_haps.sh`](./phase_meth_to_founder_haps.sh) | `PHASE_MODEL_TO_FOUNDERS` still calls `src/phase_meth_to_founder_haps.py`, with model inputs and explicit workflow settings. |
| [`expand_to_all_cpgs.sh`](./expand_to_all_cpgs.sh) | `GENERATE_REFERENCE_CPGS` and `EXPAND_MODEL_TO_ALL_CPGS`, using `src/generate_reference_cpgs.py` and `src/expand_model_to_all_cpgs.py`. |

The generic pedigree path adds contract validation, provenance, summaries, and a
results manifest. It does not invoke the old `legacy/src/expand_to_all_cpgs.py` CLI.
That legacy expansion code is archived as a historical/count-mode reference.

### Archived Python and notebooks

`legacy/src/` preserves code with no imports or command calls from the current
Nextflow workflows or their Python dependencies:

| Archived source | Current replacement or purpose |
|---|---|
| `expand_to_all_cpgs.py` | Pedigree model publication uses `src/expand_model_to_all_cpgs.py`; retain the old count/model implementation for historical parity work. |
| `write_all_cpgs_in_reference.py` | Pedigree reference generation uses `src/generate_reference_cpgs.py`; trio publication generates CpGs in `src/trio_model_methylation.py`. |
| `util/get_id_to_paths.py`, `util/get_palladium_prefixes.py` | Historical CEPH/Palladium sample lookup used by archived wrappers. |
| `util/inspect_hifi_kinetics.py`, `util/print_fraction_cpg_sites.py` | Site-specific BAM inspection and log summaries. |
| `util/check_hap_map_blocks.py`, `util/check_ps_matches_blocks.py` | Haplotype-map and WhatsHap phase-set diagnostics. |
| `util/compress-index-vcf` | Compresses and indexes the sorted inheritance VCF for the archived pedigree wrapper. |
| `util/write_deduced_haplotype_markers_vcf.py` | Exports a standalone marker VCF from inheritance marker tables. |
| `*.ipynb`, `images/` | Historical exploratory notebooks and their local figures. |

Run archived shell wrappers from the repository root. For the relocated Python
commands that use maintained modules, set `PYTHONPATH=src:src/util`, for example:

```bash
PYTHONPATH=src:src/util .venv/bin/python -m memory_profiler \
  legacy/src/write_all_cpgs_in_reference.py --help
```

These profiling commands require the development environment from
`requirements-dev.txt`, including `memory-profiler`; the model-only pipeline
container does not include that legacy dependency.

The notebooks retain historical outputs and site-specific inputs; launch their
kernel from `legacy/src/` to preserve local figure paths. The two notebooks with
relative repository discovery now account for that location. Archiving does not
establish compatibility with current fixtures or tools. No scientific functions
were removed from the maintained modules listed in [src/README.md](../src/README.md).

### Archived diagnostic and figure drivers

Two additional site-specific drivers are retained here. Run them from the
repository root:

- [`check_ps_precondition.sh`](check_ps_precondition.sh) checks the historical
  CEPH1463 trio's VCF/phase-block agreement, with optional `--dev-dir trio_dev_data`.
- [`plot_pedigree_haplotypes.sh`](plot_pedigree_haplotypes.sh) reproduces three
  historical CEPH1463 plot variants using fixed CHPC inputs and a chr22 window.
  `BUILD_HAPLOTYPE_ANCESTRY` uses the plotting Python module's layout code through
  the ancestry visualizer; it does not invoke this shell driver.

The redundant site-specific markers-VCF shell wrapper was removed. Its Python
utility remains available with explicit inputs and output location:

```bash
PYTHONPATH=src:src/util .venv/bin/python legacy/src/util/write_deduced_haplotype_markers_vcf.py \
  --markers /path/to/family.markers.sorted.txt \
  --sample NA12879 \
  --out-dir /path/to/igv-tracks
```

Repeat `--sample` to pool samples. The utility compresses and indexes the VCF
using `bgzip` and `tabix` by default; `--no-index` leaves a plain VCF.

### Scripts kept outside the archive

- `trio_dev_data/scripts/trio_dev_data_config.sh`, `trio_dev_data/scripts/trio_dev_data_create.sh`,
  `trio_dev_data/scripts/trio_dev_data_get_ref.sh`, and `trio_dev_data/scripts/trio_dev_data_create_pedigree.sh` prepare or
  describe fixtures. The reference downloader is used by current CI and trio
  smoke tests; the config is also used by the crossover analysis.
- `tests/run_nextflow_*.sh` and `analysis/*/reproduce.sh` exercise or reproduce
  current workflows and analyses.
- `src/util/logging.sh` and `src/util/trio_ped.sh` are live Nextflow helpers.

### Dependencies

The shell workflows below assume the following command-line tools are in the
user's PATH:

* `bgzip`, `tabix`, `bcftools`
* `gtg-ped-map`, `gtg-concordance` (https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Inheritance/blob/e12aca6b49ee7208952467db4a2a9e2f79b98efb/HAPLOTYPING.md)
* `hiphase` (https://github.com/PacificBiosciences/HiPhase)
* `aligned_bam_to_cpg_scores` (https://github.com/PacificBiosciences/pb-CpG-tools)

### Installation

Install the python dependencies:

```
/path/to/python3.11 -m venv .venv
source .venv/bin/activate

# https://github.com/brentp/cyvcf2?tab=readme-ov-file#github-building-htslib-and-cyvcf2-from-source
cd $HOME
git clone --recursive https://github.com/brentp/cyvcf2
cd cyvcf2
pip install -r requirements.txt
CYVCF2_HTSLIB_MODE=EXTERNAL python setup.py install

cd /path/to/tapestry
pip install -r requirements-dev.txt
```

Install `bedGraphToBigWig` into the virtual environment's bin directory:

```
# Choose the binary for your platform from the official UCSC downloads. Linux
# x86_64 example:
curl -O https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bedGraphToBigWig
chmod +x bedGraphToBigWig
mv bedGraphToBigWig .venv/bin/
```

## Legacy pedigree shell workflow

1. Phase variants:
   - Phase variants using read-backed phasing with the `run-hiphase.sh` script.
   - Build an inheritance-based haplotype map and inheritance-phase variants using the `build-iht-based-haplotype-map-and-phase-variants.sh` script.
2. Use `aligned_bam_to_cpg_scores.sh` to generate count- and model-based methylation levels from the haplotagged BAM files produced in step 1.
3. Phase count- and model-based methylation data to founder haplotypes using the `phase_meth_to_founder_haps.sh` script, which uses the data produced in steps 1 and 2.
4. Use `expand_to_all_cpgs.sh` script to generalize tapestry's output to include all CpG sites in the reference and sample genome, and unphased count- and model-based methylation levels, where available. This step also uses heterozygous SNVs to flag CpG sites that are "allele-specific", i.e., exist in only one of the haplotypes in the sample in question. Uses output of steps 2 and 3.

### Step 3 of pedigree workflow: Phasing count- and model-based DNA methylation to founder haplotypes

The `phase_meth_to_founder_haps.sh` script calls a CL tool called `src/phase_meth_to_founder_haps.py`:

```
vcf_read_phased="${read_phased_dir}/${uid}.GRCh38.deepvariant.glnexus.phased.vcf.gz" # single-sample vcf from hiphase
tsv_read_phase_blocks="${read_phased_dir}/${uid}.GRCh38.hiphase.blocks.tsv" # single-sample tsv from hiphase
vcf_iht_phased="${iht_phased_dir}/CEPH1463.GRCh38.pass.sorted.vcf.gz" # joint-called multi-sample vcf from gtg-ped-map/gtg-concordance
txt_iht_blocks="${iht_phased_dir}/CEPH1463.GRCh38.iht.sorted.txt" # multi-sample iht blocks file from gtg-ped-map/gtg-concordance
bed_meth_count_hap1="${meth_count_read_phased_dir}/${uid}.GRCh38.haplotagged.hap1.bed.gz" # bed file of count-based methylation from aligned_bam_to_cpg_scores for hap1
bed_meth_count_hap2="${meth_count_read_phased_dir}/${uid}.GRCh38.haplotagged.hap2.bed.gz" # bed file of count-based methylation from aligned_bam_to_cpg_scores for hap2
bed_meth_model_hap1="${meth_model_read_phased_dir}/${uid}.GRCh38.haplotagged.hap1.bed.gz" # bed file of model-based methylation from aligned_bam_to_cpg_scores for hap1
bed_meth_model_hap2="${meth_model_read_phased_dir}/${uid}.GRCh38.haplotagged.hap2.bed.gz" # bed file of model-based methylation from aligned_bam_to_cpg_scores for hap2
regions="chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22"

nohup python src/phase_meth_to_founder_haps.py \
    --uid ${uid} \
    --vcf_read_phased ${vcf_read_phased} \
    --tsv_read_phase_blocks ${tsv_read_phase_blocks} \
    --vcf_iht_phased ${vcf_iht_phased} \
    --txt_iht_blocks ${txt_iht_blocks} \
    --bed_meth_count_hap1 ${bed_meth_count_hap1} \
    --bed_meth_count_hap2 ${bed_meth_count_hap2} \
    --bed_meth_model_hap1 ${bed_meth_model_hap1} \
    --bed_meth_model_hap2 ${bed_meth_model_hap2} \
    --regions ${regions} \
    --output_dir ${output_dir} \
    > ${output_dir}/${uid}.log 2>&1 &

```

The tool writes founder-phased methylation, haplotype maps, mismatch sites, and
BigWigs for visualization in IGV:

<img src="../images/tapestry.pedigree.png" alt="XXX" width="900"/>

### Step 4 of pedigree workflow: Expanding the dataset to include all CpG sites in the reference and the sample genome, and to include unphased DNA methylation, and to flag CpGs as "allele-specific"

We would like to be aware of the existence of all CpG sites in the reference genome, irrespective of whether phased or unphased methylation levels are reported for those sites. Additionally, DNA methylation levels are computed at all CpG sites in the sample's haplotypes, even if those CpG sites are not in the reference genome (an example of a variant "creating" a CpG site in the sample). Conversely, CpG sites can be destroyed by mutation, and therefore a methylation level is not reported at that site on the corresponding haplotype. We call such CpG sites "allele-specific". Finally, this step of the workflow reports various QC statistics, e.g., the percentage of CpG sites (in reference and sample genomes, and on phasable chromosomes) at which count-based methylation is phased to at least one parental haplotype. See `https://github.com/quinlan-lab/tapestry/blob/main/legacy/src/expand_to_all_cpgs.200081.ipynb` for examples of all these things.

### Output format of pedigree workflow

The BED header records the script and arguments in `##source=` and lists column
names on the final `#chrom` line. BED coordinates are zero-based, half-open.

Definitions of column headings:

Column | Definition
:--- | :---
chrom | chromosome on which CpG site is found
start_cpg | start coordinate of CpG dinucleotide
end_cpg | end coordinate of CpG dinucleotide
total_read_count | total number of HiFi reads overlapping CpG site
methylation_level_count | methylation level: fraction of reads that are methylated (inferred from sequencing kinetics) at given CpG site, c.f., https://github.com/PacificBiosciences/pb-CpG-tools?tab=readme-ov-file#output-modes-and-option-details
methylation_level_model | methylation level: neural network maps sequencing kinetics at multiple CpG sites to methylation probability at a central CpG site, c.f., "Methods" section of https://www.pacb.com/wp-content/uploads/poster_saunders.pdf
start_hap_map_block | start of hap-map block (a genomic interval in which parental phasing of reads can be performed)
end_hap_map_block | end of hap-map block
haplotype_concordance_in_hap_map_block | the degree of similarity (on a scale of 0 to 1, with 1 representing perfect similarity) of the bit vectors: sequences of alleles observed at heterozygous sites on haplotypes inferred by read-backed vs inheritance-backed phasing
num_het_SNVs_in_hap_map_block | number of heterozygous sites in the given hap-map block
total_read_count_pat | number of reads from the (deduced) paternal haplotype
total_read_count_mat | number of reads from the (deduced) maternal haplotype
founder_haplotype_pat | a label indicating which of the haplotypes in a founder of the pedigree the paternal haplotype in the given individual was descended from
founder_haplotype_mat | a similar label corresponding to the maternal haplotype of the sample
methylation_level_pat_count | count-based methylation level on the paternal haplotype (fraction of paternal reads that are methylated)
methylation_level_mat_count | count-based methylation level on the maternal haplotype (fraction of maternal reads that are methylated)
methylation_level_pat_model | model-based methylation level on the paternal haplotype (deep-learning estimated methylation using only the paternal reads)
methylation_level_mat_model | model-based methylation level on the maternal haplotype (deep-learning estimated methylation using only the maternal reads)
cpg_is_within_50bp_of_mismatch_site | is the given CpG site within 50bp of a heterozygous site at which the read-based and inheritance-based bit vectors (allele sequences corresponding to each haplotype) are mismatched
cpg_overlaps_at_least_one_snv | does the CpG dinucleotide overlap an SNV?
snv_genotypes | are the SNVs (if any) that overlap CpG dinucleotide `hom` or `het`?
cpg_is_allele_specific | does the CpG dinucleotide appear in the reads corresponding to one haplotype, but not the reads of the other haplotype?

## Legacy trio shell workflow

### Crossover-aware trio haplotype maps

For a phased chromosome VCF, generate a WhatsHap block list for each trio
member and run the matcher in hap-map-only mode. If screening used a cutoff
other than 10,000 bp, pass the same `--crossover-distance-bp` to the matcher.

```bash
# Set chrom, kid, dad, and mom to the chromosome and sample IDs.
for sample in "$kid" "$dad" "$mom"; do
  .venv/bin/whatshap stats --sample "$sample" --block-list "$sample.blocks.tsv" \
    "$chrom.phased.vcf.gz"
done
PYTHONPATH=src:src/util .venv/bin/python src/phase_meth_to_parent_haps.py \
  --kid_id "$kid" --dad_id "$dad" --mom_id "$mom" \
  --vcf_pedmec_phased "$chrom.phased.vcf.gz" --crossovers-tsv "$chrom.crossovers.tsv" \
  --blocks_tsv_kid "$kid.blocks.tsv" --blocks_tsv_dad "$dad.blocks.tsv" \
  --blocks_tsv_mom "$mom.blocks.tsv" --output_dir hap-maps --skip-methylation
```

The matcher compares the child’s paternal and maternal alleles with the
corresponding parent’s alleles within each `FORMAT/PS` pair. A homozygous
child with no PS contributes its allele to the widest overlapping child
block. Each parent’s comparisons are split at its isolated crossover
brackets. Nearby brackets connect into clusters across both parents. The
entire span of each cluster, including intervening gaps, is excluded for
every parent with a call in that cluster. Both flanking markers are excluded
from each bracket or cluster. Each remaining segment with informative SNVs
gets its own haplotype label, concordance and mismatch sites. The script
writes separate paternal and maternal hap-map BEDs with tabix indexes and
mismatch sites in BED and indexed VCF formats.

### Shell workflow

1. Phase variants using pedMEC-based trio phasing with the `run-whatshap.sh` script.
2. Use `aligned_bam_to_cpg_scores.sh` to generate count- and model-based methylation levels from the haplotagged BAM files produced in step 1, for each trio member (kid, dad, and mom).
3. Phase count- and model-based methylation data in kid to parental haplotypes (A/B in dad, C/D in mom) using the `phase_meth_to_parent_haps.sh` script, which uses the data produced in steps 1 and 2.
4. Use `expand_to_all_cpgs.trio.sh` to generalize tapestry's output to include all CpG sites in the reference and sample genomes, unphased count- and model-based methylation levels (for all three trio members, where available), and unphased bigwig files for IGV visualization. This step also uses heterozygous SNVs to flag CpG sites that are "allele-specific" for each family member individually. Uses output of steps 2 and 3. See `https://github.com/quinlan-lab/tapestry/blob/main/legacy/src/expand_to_all_cpgs.trio.ipynb` for examples.

### Step 3 of trio workflow: Phasing count- and model-based DNA methylation in kid to parental haplotypes

WhatsHap's optional `phase --recombination-list` report records putative crossovers
and flanking parental haplotype states, but does not identify transmitted
haplotypes in blocks without reported crossovers. See the
[source evidence and upstream test](../docs/whatshap_recombination_evidence.md).

The `phase_meth_to_parent_haps.sh` script calls `src/phase_meth_to_parent_haps.py`, which phases methylation levels in the kid to the corresponding haplotypes in the parents (A/B in dad, C/D in mom), and creates files for IGV visualization, e.g.,

<img src="../images/tapestry.trio.alignments.png" alt="Trio alignments in IGV" width="900"/>

<img src="../images/tapestry.trio.methylation.png" alt="Trio methylation in IGV" width="900"/>

### Step 4 of trio workflow: Expanding the dataset to include all CpG sites, unphased methylation, and per-member allele-specific CpG labeling

This step mirrors step 4 of the pedigree-wise workflow but is adapted for a trio. The key differences are:

- **Unphased methylation for all three members**: count- and model-based unphased methylation levels are included for kid, dad, and mom (rather than just a single sample).
- **Per-member allele-specific labeling**: CpG sites are flagged as allele-specific independently for each family member (kid, dad, and mom), since a variant may be heterozygous in one member but homozygous in another.
- **Separate paternal and maternal mismatch proximity**: proximity to mismatch sites is computed separately for the paternal and maternal sides.
- **Bigwig files**: unphased methylation bigwig files are written for each trio member for IGV visualization.

Informative example of allele-specific methylation resulting from a SNP in the trio:

<img src="../images/tapestry.trio.allele-specific-methylation.png" alt="Trio allele-specific methylation in IGV" width="900"/>

### Output format of trio workflow

Legacy shell BEDs include a header containing run metadata and column headings. The `##source=` line records the script path followed by `with args` and a dictionary of the command-line arguments passed to `src/expand_to_all_cpgs_trio.py`. The final header line lists the column names in the form "#col1 col2 col3...".

Column | Definition
:--- | :---
chrom | chromosome on which CpG site is found
start_cpg | start coordinate of CpG dinucleotide
end_cpg | end coordinate of CpG dinucleotide
total_read_count_kid | total number of HiFi reads overlapping CpG site in the kid
methylation_level_kid_count | count-based unphased methylation level in the kid
methylation_level_kid_model | model-based unphased methylation level in the kid
total_read_count_dad | total number of HiFi reads overlapping CpG site in dad
methylation_level_dad_count | count-based unphased methylation level in dad
methylation_level_dad_model | model-based unphased methylation level in dad
total_read_count_mom | total number of HiFi reads overlapping CpG site in mom
methylation_level_mom_count | count-based unphased methylation level in mom
methylation_level_mom_model | model-based unphased methylation level in mom
total_read_count_kid_pat | number of reads from the kid's paternal haplotype
methylation_level_kid_pat_count | count-based methylation level on the kid's paternal haplotype
total_read_count_kid_mat | number of reads from the kid's maternal haplotype
methylation_level_kid_mat_count | count-based methylation level on the kid's maternal haplotype
methylation_level_kid_pat_model | model-based methylation level on the kid's paternal haplotype
methylation_level_kid_mat_model | model-based methylation level on the kid's maternal haplotype
total_read_count_dad_A | number of reads from dad's haplotype A (hap1)
methylation_level_dad_A_count | count-based methylation level on dad's haplotype A
total_read_count_dad_B | number of reads from dad's haplotype B (hap2)
methylation_level_dad_B_count | count-based methylation level on dad's haplotype B
methylation_level_dad_A_model | model-based methylation level on dad's haplotype A
methylation_level_dad_B_model | model-based methylation level on dad's haplotype B
total_read_count_mom_C | number of reads from mom's haplotype C (hap1)
methylation_level_mom_C_count | count-based methylation level on mom's haplotype C
total_read_count_mom_D | number of reads from mom's haplotype D (hap2)
methylation_level_mom_D_count | count-based methylation level on mom's haplotype D
methylation_level_mom_C_model | model-based methylation level on mom's haplotype C
methylation_level_mom_D_model | model-based methylation level on mom's haplotype D
start_hap_map_block_pat | start of the paternal hap-map block
end_hap_map_block_pat | end of the paternal hap-map block
paternal_haplotype | which of dad's haplotypes (A or B) corresponds to the kid's paternal haplotype in this block
paternal_concordance | bit-vector concordance between the kid's paternal allele sequence and dad's assigned haplotype (A or B) over the het SNVs in the paternal hap-map block. Both vectors come from the same `whatshap phase --ped` run. The assigned haplotype is defined as whichever of dad's two haplotypes gives the higher concordance, so the value lies in `[0.5, 1.0]` by construction
num_het_SNVs_in_dad | number of heterozygous sites in dad within the paternal hap-map block
start_hap_map_block_mat | start of the maternal hap-map block
end_hap_map_block_mat | end of the maternal hap-map block
maternal_haplotype | which of mom's haplotypes (C or D) corresponds to the kid's maternal haplotype in this block
maternal_concordance | bit-vector concordance between the kid's maternal allele sequence and mom's assigned haplotype (C or D) over the het SNVs in the maternal hap-map block. Both vectors come from the same `whatshap phase --ped` run. The assigned haplotype is defined as whichever of mom's two haplotypes gives the higher concordance, so the value lies in `[0.5, 1.0]` by construction
num_het_SNVs_in_mom | number of heterozygous sites in mom within the maternal hap-map block
cpg_is_within_50bp_of_mismatch_site_pat | is the CpG site within 50bp of a het SNV in dad at which the kid's paternal allele disagrees with dad's assigned haplotype (a within-pedMEC bit-vector mismatch on the paternal side)
cpg_is_within_50bp_of_mismatch_site_mat | is the CpG site within 50bp of a het SNV in mom at which the kid's maternal allele disagrees with mom's assigned haplotype (a within-pedMEC bit-vector mismatch on the maternal side)
cpg_overlaps_at_least_one_snv | does the CpG dinucleotide overlap an SNV?
snv_genotypes_kid | are the SNVs (if any) that overlap the CpG dinucleotide `hom` or `het` in the kid?
cpg_is_allele_specific_kid | does the CpG dinucleotide appear in the reads of only one haplotype in the kid?
snv_genotypes_dad | are the SNVs (if any) that overlap the CpG dinucleotide `hom` or `het` in dad?
cpg_is_allele_specific_dad | does the CpG dinucleotide appear in the reads of only one haplotype in dad?
snv_genotypes_mom | are the SNVs (if any) that overlap the CpG dinucleotide `hom` or `het` in mom?
cpg_is_allele_specific_mom | does the CpG dinucleotide appear in the reads of only one haplotype in mom?

### Trio dev data

A small development dataset for the CEPH1463 trio can be used to test the trio workflow. The following files support this:

File | Description
:--- | :---
`trio_dev_data/scripts/trio_dev_data_config.sh` | Defines the genomic region (`DEV_REGION`) used by all other dev data scripts.
`trio_dev_data/scripts/trio_dev_data_create.sh` | Creates the dev dataset by subsetting the production VCF and BAM files to the dev region. Run on a machine with access to the production data: `./trio_dev_data/scripts/trio_dev_data_create.sh trio_dev_data`.
`trio_dev_data/scripts/trio_dev_data_get_ref.sh` | Downloads the reference FASTA for the dev region chromosome from UCSC. Only needs to be run once: `./trio_dev_data/scripts/trio_dev_data_get_ref.sh trio_dev_data`.

The checked-in trio fixture covers GRCh38 chr22:20,500,000–21,500,000.
The [WhatsHap crossover experiments](../analysis/crossover_experiments/README.md)
run locally on that fixture and link to the code and results for the slide
notes. For local fixture inspection in IGV, open the generated BEDs and
indexed phased VCFs directly.

The subsequent [trio model methylation analysis](../analysis/nextflow-trio-model/README.md)
records and reproduces the second deck's phase blocks, crossover-aware parental
maps, and child methylation figures. The [analysis index](../analysis/README.md)
maps both slide decks to their source and output directories.

The legacy methylation wrapper expects pb-CpG-tools v3.0.0 at a fixed CHPC
installation path. A portable workflow needs to supply that executable in its
runtime. PacBio publishes a Linux x86-64 build.

To run the trio workflow on the dev data, on CHPC:

```
# One-time setup: download the dev-region reference FASTA (see trio_dev_data/scripts/trio_dev_data_get_ref.sh above)
./trio_dev_data/scripts/trio_dev_data_get_ref.sh trio_dev_data

# Pipeline (pass --dev-dir trio_dev_data to each step):
./legacy/run-whatshap.sh --dev-dir trio_dev_data
./legacy/aligned_bam_to_cpg_scores.sh -t NA12879 NA12877 NA12878 --dev-dir trio_dev_data
./legacy/phase_meth_to_parent_haps.sh --dev-dir trio_dev_data
./legacy/expand_to_all_cpgs.trio.sh --dev-dir trio_dev_data
```

All output is written under `trio_dev_data/output/`.

### Open chr22 trio results on CHPC in IGV

For current **Nextflow** trio outputs (`per_chrom_*`), use the
[session generator and full CHPC run instructions](../README.md#view-a-full-chpc-trio-run-in-igv).
The paths below apply to the archived shell workflow.

Start the range server on the CHPC host that will be the SSH tunnel endpoint.
Give it the run's results directory containing `pedmec-phasing/` and
`dna-methylation/`:

```bash
.venv/bin/python src/serve_data_for_igv.py --data-dir /absolute/path/to/chr22-run/output
```

On your Mac, forward port 8000 to that same host:

```bash
ssh -N -L 127.0.0.1:8000:127.0.0.1:8000 hunnicutt
```

In IGV Desktop, load tracks using `http://127.0.0.1:8000/<relative-path>` URLs
under that results directory, keeping indexes beside the corresponding tracks.
Use **File > Save Session** to save a session for your legacy run. The current
session generator supports the Nextflow output layout only.

For remote pedigree data, the range server can still serve an explicit
directory. Start it on CHPC with
`.venv/bin/python src/serve_data_for_igv.py --data-dir /path/to/pedigree-data`,
then forward port 8000 with `ssh -L 8000:localhost:8000 <host>` and load the
track URLs in IGV.

## Remaining work

See [ROADMAP.md](../ROADMAP.md) for current release gates and planned work.

## Resources

- https://docs.google.com/document/d/1HGBhjqk4cqZaWIkh0GeAaBC_fcZYWRRnYO5cjiifKEY/edit?usp=sharing
