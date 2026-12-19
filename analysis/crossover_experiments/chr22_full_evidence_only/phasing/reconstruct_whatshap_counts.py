"""Reconcile solver-accessible positions with the VCF from the WhatsHap 2.8 trio run."""
from pathlib import Path
import csv

from whatshap.cli.phase import find_phaseable_variants, setup_pedigree
from whatshap.vcf import VcfReader

out = Path.cwd()
dev = Path(__file__).resolve().parents[4] / 'trio_dev_data'
inputs = {
    '1 Mb fixture': dev / 'output/nextflow-trio/per_chrom_phased/chr22.phased.vcf.gz',
    'full chr22': out.parent / 'stage3_markers/cache/chr22.phased.vcf.gz',
}
with (out / 'whatshap-marker-reconstruction.tsv').open('w', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(['run', 'eligible_positions', 'eligible_homozygous_in_any_sample',
                     'phased_output_positions', 'eligible_positions_without_output_phase',
                     'unphased_positions_1_based'])
    for scope, path in inputs.items():
        with VcfReader(str(path), phases=True) as vcf:
            trios, samples = setup_pedigree(str(dev.parent/'hpc/trio/ceph1463.ped'), vcf.samples)
            table = next(chrom for chrom in vcf if chrom.chromosome == 'chr22')
            homozygous, eligible = find_phaseable_variants(sorted(samples), False, trios, table)
        variants = [variant.position for variant in eligible.variants]
        assert len(set(variants)) == len(variants)
        phases = [eligible.phases_of(sample) for sample in samples]
        phased = {pos for i, pos in enumerate(variants) if any(phase[i] is not None for phase in phases)}
        assert set(homozygous) <= phased
        missed = sorted(set(variants) - phased)
        if scope == '1 Mb fixture':
            assert len(phased) == len(variants) == 1314  # logged solver count
        writer.writerow([scope, len(variants), len(homozygous), len(phased), len(missed),
                         ','.join(str(p+1) for p in missed)])
