"""Compare variant positions at the same zero-based, half-open IHT spans."""
import csv
from pathlib import Path
import pysam

output = Path.cwd()
dev = Path(__file__).resolve().parents[4] / 'trio_dev_data'
iht = dev / 'input/pedigree/CEPH1463.GRCh38.iht.sorted.txt'
# WhatsHap emits the input VCF records with phase annotations added. The
# published VCF header records the full chr22 upstream bcftools prefilter.
trio_vcf = output.parent / 'stage3_markers/cache/chr22.phased.vcf.gz'
rows = []
from collections import Counter
totals = Counter()
with iht.open() as table, pysam.VariantFile(str(trio_vcf)) as vcf:
    header = next(table).lstrip('#').split()
    previous = -1
    for line in table:
        row = dict(zip(header, line.split()))
        chrom = row['chrom']
        start, end = int(row['start']), int(row['end'])
        bases = end - start
        assert bases == int(row['len']) and start >= previous
        previous = end
        records = [r for r in vcf.fetch(chrom, start, end) if start <= r.start < end]
        sites = {r.start for r in records}
        phased = {r.start for r in records if any(
            c.phased and (gt := c.get('GT')) and len(gt) == 2 and None not in gt and gt[0] != gt[1]
            for c in r.samples.values()
        )}
        counts = dict(bases=bases, pedigree_markers=int(row['marker_count']),
                      whatshap_prefilter_records=len(records), whatshap_prefilter_sites=len(sites),
                      whatshap_phased_het_sites=len(phased))
        rows.append(dict(chrom=chrom, start_0based=start, end_exclusive=end, **counts))
        totals.update(counts)
rows.append(dict(chrom='combined_disjoint_blocks', start_0based='', end_exclusive='', **totals))
for row in rows:
    for field in ('pedigree_markers', 'whatshap_prefilter_sites', 'whatshap_phased_het_sites'):
        row[f'{field}_per_mb'] = round(row[field] / row['bases'] * 1e6, 2)
with (output/'marker-density.tsv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, list(rows[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
