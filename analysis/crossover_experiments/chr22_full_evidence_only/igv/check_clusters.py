"""Count joint allele patterns at the two clusters using verified BAM windows."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import pysam

here = Path.cwd()
cache = here.parents[1] / 'stage3_markers/cache'
trio = {'child': 'NA12879', 'father': 'NA12877', 'mother': 'NA12878'}
files = {'child': 'kid', 'father': 'dad', 'mother': 'mom'}
clusters = [
    ('18.35 Mb paternal flanks', 'father', (18352820, 18357530, 18358748, 18358923)),
    ('18.74 Mb paternal pair', 'father', (18737667, 18737765, 18738519, 18741629)),
    ('44.68 Mb maternal pair', 'mother', (44674577, 44675799, 44679136)),
]

def clean(read):
    return not read.flag & (4 | 256 | 512 | 1024) and read.mapping_quality >= 20

def bases_at(read, positions):
    sequence, quality = read.query_sequence, read.query_qualities
    if sequence is None or quality is None:
        return {}
    return {reference: sequence[query]
            for query, reference in read.get_aligned_pairs(matches_only=True)
            if reference in positions and quality[query] >= 20 and sequence[query] in 'ACGT'}

def jointly_spanning(bam, positions):
    patterns = defaultdict(set)
    for read in bam.fetch('chr22', positions[0], positions[0] + 1):
        if not clean(read) or read.is_supplementary:
            continue
        bases = bases_at(read, positions)
        if len(bases) == len(positions):
            patterns[read.query_name].add('-'.join(bases[p] for p in positions))
    per_position = defaultdict(set)
    for position in positions:
        for read in bam.fetch('chr22', position, position + 1):
            if not clean(read) or read.query_name not in patterns:
                continue
            for pos, base in bases_at(read, (position,)).items():
                per_position[read.query_name, pos].add(base)
    return Counter(next(iter(pairs)) for name, pairs in patterns.items() if len(pairs) == 1
                   and all(len(per_position[name,p]) == 1 for p in positions))

with pysam.VariantFile(str(cache/'chr22.phased.vcf.gz')) as vcf, (here/'joint-molecules.tsv').open('w') as out:
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(['region','positions_1_based','sample','vcf_h1','vcf_h2','observed_pattern','molecules'])
    for region, parent, coordinates in clusters:
        alleles = [next(r for r in vcf.fetch('chr22',p-1,p) if r.pos == p
                        and len(r.alleles) == 2 and all(len(a) == 1 for a in r.alleles))
                   for p in coordinates]
        for role in (parent,'child'):
            labels = ['-'.join(r.samples[trio[role]].alleles[i] for r in alleles) for i in range(2)]
            with pysam.AlignmentFile(str(cache/f'{files[role]}.haplotagged.bam')) as bam:
                observed = jointly_spanning(bam,tuple(p-1 for p in coordinates))
            for pattern in sorted(set(labels) | set(observed)):
                writer.writerow([region,','.join(map(str,coordinates)),role,*labels,pattern,observed[pattern]])
