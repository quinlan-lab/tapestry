# Explore ancestry and transmission QC

Open `<outdir>/visualizations/haplotype-ancestry/index.html` locally. Select a
sample and click an inheritance block to trace its founder haplotype through the
pedigree and compare mean methylation on the two haplotypes. Hover for counts
and QC details. Blank spans indicate missing inheritance blocks;
`inheritance map only` indicates no downstream methylation output. Neither
label describes sequencing coverage. Copy the entire `haplotype-ancestry/`
directory to move the offline visualization.

The **Transmission QC** link compares parent–child methylation, separating
completeness from concordance. Select both members for downstream processing to
obtain a concordance estimate. Click a pair for chromosome details and hover for
metrics and excluded-CpG counts. Colors show cohort-relative outlier severity;
scores stay blank when fewer than four pairs are available.

CpGs are paired by exact coordinates and matching transmitted founder labels,
excluding mismatch windows and ambiguous labels or values. Callable fraction
uses label-matched CpGs after exclusions as its denominator; inherited
specificity additionally requires a measurement on the parent's non-transmitted
haplotype. Ambiguous coordinates remain in shared-CpG counts but are excluded
from eligible and paired counts. These comparisons alone do not establish
inheritance of methylation state.
