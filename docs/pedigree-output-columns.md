# Pedigree output column definitions

BED coordinates are zero-based, half-open. Read each file's header for its
emitted columns and metadata. The pedigree table contains model methylation;
count measurement fields are retained as nulls.

The BED header records run metadata in `##` lines and column names on the final
`#chrom` line. BED coordinates are zero-based, half-open.

Definitions of column headings:

Column | Definition
:--- | :---
chrom | chromosome on which CpG site is found
start_cpg | start coordinate of CpG dinucleotide
end_cpg | end coordinate of CpG dinucleotide
total_read_count | total number of HiFi reads overlapping CpG site
methylation_level_count | null; count methylation is not computed
methylation_level_model | methylation level: neural network maps sequencing kinetics at multiple CpG sites to methylation probability at a central CpG site, c.f., "Methods" section of https://www.pacb.com/wp-content/uploads/poster_saunders.pdf
start_hap_map_block | start of hap-map block (a genomic interval in which parental phasing of reads can be performed)
end_hap_map_block | end of hap-map block
haplotype_concordance_in_hap_map_block | the degree of similarity (on a scale of 0 to 1, with 1 representing perfect similarity) of the bit vectors: sequences of alleles observed at heterozygous sites on haplotypes inferred by read-backed vs inheritance-backed phasing
num_het_SNVs_in_hap_map_block | number of heterozygous sites in the given hap-map block
total_read_count_pat | number of reads from the (deduced) paternal haplotype
total_read_count_mat | number of reads from the (deduced) maternal haplotype
founder_haplotype_pat | a label indicating which of the haplotypes in a founder of the pedigree the paternal haplotype in the given individual was descended from
founder_haplotype_mat | a similar label corresponding to the maternal haplotype of the sample
methylation_level_pat_count | null; paternal count methylation is not computed
methylation_level_mat_count | null; maternal count methylation is not computed
methylation_level_pat_model | model-based methylation level on the paternal haplotype (deep-learning estimated methylation using only the paternal reads)
methylation_level_mat_model | model-based methylation level on the maternal haplotype (deep-learning estimated methylation using only the maternal reads)
cpg_is_within_mismatch_window | whether the CpG is within `--mismatch-window-bp` of a read-backed/inheritance bit-vector mismatch
cpg_overlaps_at_least_one_snv | does the CpG dinucleotide overlap an SNV?
snv_genotypes | are the SNVs (if any) that overlap CpG dinucleotide `hom` or `het`?
cpg_is_allele_specific | does the CpG dinucleotide appear in the reads corresponding to one haplotype, but not the reads of the other haplotype?
