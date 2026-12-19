"""Compare phased heterozygous positions, before any hap-map matching."""
import csv
from pathlib import Path
import pysam

out = Path.cwd()
dev = Path(__file__).resolve().parents[4] / 'trio_dev_data'
fixture = dev / 'input/pedigree'
trio = out.parent / 'stage3_markers/cache/chr22.phased.vcf.gz'
born = ('NA12879', 'NA12877', 'NA12878')
window = (20499999, 21500000)
full_chr22 = (0, 50818468)

def count(files, region):
    phased = {sample: set() for sample in born}
    snvs = {sample: set() for sample in born}
    for file in files:
        with pysam.VariantFile(str(file)) as vcf:
            for record in vcf.fetch('chr22', *region):
                if not region[0] <= record.start < region[1]:
                    continue
                for sample in phased.keys() & set(vcf.header.samples):
                    call = record.samples[sample]
                    gt = call.get('GT')
                    if not call.phased or not gt or len(gt) != 2 or None in gt or gt[0] == gt[1]:
                        continue
                    phased[sample].add(record.pos)
                    if len(record.alleles) == 2 and set(record.alleles) <= set('ACGT'):
                        snvs[sample].add(record.pos)
    return ([len(phased[s]) for s in born] + [len(set.union(*phased.values()))],
            [len(snvs[s]) for s in born] + [len(set.union(*snvs.values()))])

cases = [
    ('WhatsHap trio', 'whole chr22', [trio], full_chr22),
    ('WhatsHap trio', 'chr22:20500000-21500000', [trio], window),
    ('Pedigree HiPhase', 'chr22:20500000-21500000',
     [fixture/f'{s}.GRCh38.deepvariant.glnexus.phased.vcf.gz' for s in born], window),
    ('Pedigree inheritance VCF', 'chr22:20500000-21500000',
     [fixture/'CEPH1463.GRCh38.pass.sorted.vcf.gz'], window),
]
with (out/'phased-positions.tsv').open('w', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(['method', 'scope', 'variant_type', *born, 'any_trio_member'])
    for method, scope, files, region in cases:
        for category, counts in zip(('all', 'biallelic_snv'), count(files, region)):
            writer.writerow([method, scope, category, *counts])

with (fixture/'CEPH1463.GRCh38.iht.sorted.txt').open() as source, (out/'inheritance-block-marker-counts.tsv').open('w') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(['chrom', 'start_0based', 'end_exclusive', 'block_marker_count', 'wholly_inside_1mb'])
    next(source)
    for line in source:
        chrom, start, end, *_samples, markers, _length, _positions = line.split()
        writer.writerow([chrom, start, end, markers, int(window[0] <= int(start) and int(end) <= window[1])])
