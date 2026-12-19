"""Small indexed trio, including two independent parental switch patterns."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare
from report_whatshap_crossovers import HEADER


def fixture(root):
    root.mkdir(parents=True, exist_ok=True)
    (root / 'family.ped').write_text('1 kid dad mom 1 0\n')
    events = [(101, 'father'), (201, 'father'), (251, 'mother'),
              (301, 'father'), (401, 'father'), (501, 'father')]
    positions = sorted([51, 151, 231, 281, 351, 551, 601] +
                       [p for left, _ in events for p in (left, left+20)])
    def state(pos, role):
        return sum(r == role and start < pos for start, r in events) % 2

    with (root / 'recombination.txt').open('w') as handle:
        print(*HEADER, file=handle)
        for left, _ in events:
            print('kid chr22', left, left+20, *(state(p, r) for r in ('father','mother')
                  for p in (left, left+20)), 40, file=handle)
    subprocess.run([sys.executable, str(compare.SRC / 'report_whatshap_crossovers.py'),
                    '--input', root / 'recombination.txt', '--chromosome', 'chr22',
                    '--tsv', root / 'raw.tsv', '--bed', root / 'raw.bed'], check=True)
    genotypes = {}
    with (root / 'trio.vcf').open('w') as vcf:
        print('##fileformat=VCFv4.2\n##contig=<ID=chr22,length=700>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
              '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="PS">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tdad\tmom', file=vcf)
        for pos in positions:
            pat = state(pos, 'father')
            mat = (1-pat) ^ state(pos, 'mother')
            genotypes[pos] = [pat, 0, mat]
            print('chr22', pos, '.', 'A', 'G', 60, 'PASS', '.', 'GT:PS',
                  *(f'{a}|{1-a}:{i+1}' for i,a in enumerate(genotypes[pos])), sep='\t', file=vcf)
    pysam.tabix_index(str(root / 'trio.vcf'), preset='vcf')
    for i, sample in enumerate(('kid', 'dad', 'mom')):
        path = root / f'{sample}.haplotagged.bam'
        header = {'HD': {'SO':'coordinate'}, 'SQ':[{'SN':'chr22','LN':700}],
                  'RG':[{'ID':sample,'SM':sample}]}
        with pysam.AlignmentFile(str(path),'wb',header=header) as bam:
            for left, _ in events[:3]:
                for j in range(12):
                    read = pysam.AlignedSegment()
                    read.query_name = f'{sample}-{left}-{j}'
                    bases = list('A'*31)
                    for pos in (left, left+20):
                        alternate = int(i == 1 and pos == 221)
                        bases[pos-left+5] = 'AG'[genotypes[pos][i] ^ (j%2) ^ alternate]
                    read.query_sequence = ''.join(bases)
                    read.query_qualities = [40]*31
                    read.reference_id = 0
                    read.reference_start = left-6
                    read.cigar = [(0,31)]
                    read.mapping_quality = 60
                    read.set_tag('RG',sample)
                    bam.write(read)
        pysam.index(str(path))
        for hap in (1,2):
            path = root / f'{sample}.hap{hap}.bed'
            with path.open('w') as f:
                print('##pileup-mode=model\n#chrom\tbegin\tend\tmod_score\ttype\tcov',file=f)
                for x in (60,110,160,210,235,260,290,310,340,345,350,360,450,560):
                    if sample == 'dad' and x == 360:
                        continue
                    cov = 2 if (sample,x) in [('kid',345),('dad',350)] else 8
                    value = 80 if sample=='kid' else 20*hap
                    print('chr22',x,x+1,value,f'hap{hap}',cov,sep='\t',file=f)
            pysam.tabix_index(str(path), preset='bed')
    (root / 'tracks.tsv').write_text(
        'chrom\tstart\tend\ttrack\tversion\tsample\tparent\n'
        'chr22\t100\t222\tsegdup\tv1\t.\tboth\n'
        'chr22\t200\t222\tblacklist\tv2\t.\tboth\n'
        'chr22\t330\t370\tlow_coverage\tv1\tdad\tfather\n'
        'chr22\t425\t490\tmarker_desert\tv1\tdad\tfather\n')


def execute(root, name='comparison', mode='both', tracks=True):
    cmd = [sys.executable, str(compare.HERE/'compare.py'), '--crossovers', root/'raw.tsv',
           '--ped', root/'family.ped', '--vcf', root/'trio.vcf.gz', '--models', root,
           '--output', root/name, '--mode', mode, '--min-coverage','5']
    if mode != 'split':
        cmd.extend(['--bams',root])
    if tracks:
        cmd.extend(['--diagnostics', root/'tracks.tsv'])
    subprocess.run(cmd,check=True)
    return root/name


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


class Comparison(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        fixture(cls.root)
        cls.out = execute(cls.root)

    def rows(self, name, role='father', mode='evidence'):
        return [r for r in read(self.out/mode/(name+'.tsv')) if r['parent']==role]

    def test_all_raw_candidates_audited_despite_masks_and_spacing(self):
        calls = self.rows('junctions')
        self.assertEqual(len(read(self.out/'audit/calls.tsv')),6)
        self.assertEqual(len(read(self.out/'audit/anchor-evidence.tsv')),36)
        self.assertEqual([c['outcome'] for c in calls],
                         ['crossover','continuity','unresolved','unresolved','unresolved'])
        self.assertEqual(calls[1]['alternate_counts'],'6,6')
        self.assertEqual(calls[1]['diagnostics'],'blacklist,segdup')
        self.assertTrue(all(c['clustered']=='1' for c in calls))

    def test_parent_specific_blocks_and_translation(self):
        for mode in compare.MODES:
            dad = {r['start']:r for r in self.rows('intervals', mode=mode)}
            self.assertNotEqual(dad['50']['block'],dad['121']['block'])
            self.assertEqual(dad['121']['block']==dad['221']['block'],mode=='evidence')
            self.assertEqual(dad['221']['local_label'],'A')
            self.assertEqual(dad['221']['linked_label'],'B' if mode=='evidence' else 'A')
            self.assertNotEqual(dad['221']['block'],dad['321']['block'])
            self.assertEqual(dad['321']['orientation'],'0')
            self.assertNotIn('250',dad)
            mom = self.rows('intervals','mother',mode)
            self.assertEqual([r['local_label'] for r in mom if r['block']],['C','D'])
            self.assertEqual(self.rows('junctions','mother',mode)[0]['outcome'],
                             'crossover' if mode=='evidence' else 'split')

    def test_retains_assigned_and_unassigned_short_intervals(self):
        short = [r for r in self.rows('intervals') if r['clustered']=='1']
        self.assertEqual([(r['start'],r['end'],r['markers'],r['local_label']) for r in short],
                         [('321','400','1','B'),('421','500','0','')])
        self.assertFalse(self.rows('clusters','mother'))

    def test_cpg_selection_and_bilateral_coverage(self):
        cpg = {r['start']:r for r in self.rows('father.cpg')}
        for pos in ('110','210','310','345','350','360','450'):
            self.assertEqual(cpg[pos]['delta_pp'],'')
        self.assertAlmostEqual(float(cpg['160']['delta_pp']),40)
        self.assertAlmostEqual(float(cpg['235']['delta_pp']),60)
        self.assertEqual(cpg['235']['linked_label'],'B')
        self.assertEqual(cpg['235']['local_label'],'A')
        self.assertTrue(cpg['260']['delta_pp'])
        self.assertFalse(self.rows('mother.cpg','mother')[5]['delta_pp'])

    def test_no_diagnostic_effect_and_standalone_baseline(self):
        plain = execute(self.root,'plain','evidence',False)
        split = execute(self.root,'alone','split')
        self.assertFalse((split/'audit').exists())
        for mode, run in [('evidence',plain),('split',split)]:
            for file in ('junctions','intervals','father.cpg','mother.cpg'):
                def strip(path):
                    return [{k:v for k,v in r.items() if k!='diagnostics'} for r in read(path)]
                self.assertEqual(strip(run/mode/(file+'.tsv')),strip(self.out/mode/(file+'.tsv')))

    def test_disagreement_alone_cannot_stitch(self):
        import json
        call = json.loads((self.out/'audit/filter.qc.json').read_text())['calls'][1]
        call['clean_primary_pair_counts']['dad'] = {'A-G':12}
        self.assertEqual(compare.decide(call)[0],'unresolved')
        call['clean_primary_pair_counts']['dad'] = {'A-G':6,'G-A':6}
        call['reasons'] += ';FLAG_CHILD_PHASE_DISAGREEMENT'
        self.assertEqual(compare.decide(call)[0],'unresolved')


    def test_phase_break_and_tied_votes(self):
        trio = ('kid','dad','mom')
        spans = {'kid': {'1':[0,100]}, 'dad': {'2':[0,40], '3':[40,100]}}
        votes = [(1,0,0,'1','2'), (2,1,0,'1','2'), (60,1,0,'1','3')]
        parts = compare.local_segments(100,spans,votes,[],trio,'father')
        self.assertEqual([(r['status'],r['local_label']) for r in parts],
                         [('tie',''),('assigned','B')])
        call = dict(bracket_start=30,bracket_end=50,event_id='x',
                    outcome='continuity',anchor_labels='AB')
        parts = compare.local_segments(100,spans,[votes[0],votes[2]],[call],trio,'father')
        compare.build_map('chr22','father',parts,[call])
        self.assertEqual(call['outcome'],'unresolved')

    def test_cluster_cutoff_and_shared_anchor(self):
        for gap, expected in [(10000,1),(10001,0),(-1,1)]:
            calls = [dict(event_id=str(i), outcome='unresolved', bracket_start=start,
                          bracket_end=start+5) for i,start in enumerate((5,10+gap))]
            parts = compare.local_segments(11000,{'kid':{},'dad':{}},[],calls,
                                           ('kid','dad','mom'),'father')
            rows, clusters = compare.build_map('chr22','father',parts,calls)
            self.assertEqual(len(clusters),expected)
            self.assertEqual(sum(r['end']-r['start'] for r in rows),11000)
            if expected:
                self.assertEqual(clusters[0]['gap_bp'],max(0,gap))

    def test_unavailable_phase_is_unresolved(self):
        self.assertEqual(compare.decide(dict(status='REVIEW_INSUFFICIENT_EVIDENCE',
                                             reasons='REVIEW_UNRESOLVED_PHASE'))[0],'unresolved')



    def test_three_pairs_end_to_end(self):
        # Homozygous dad at raw right, then a phased insertion and a phased SNP.
        import gzip
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture(root)
            with gzip.open(root/'trio.vcf.gz','rt') as f:
                records = f.readlines()
            with (root/'trio.vcf').open('w') as f:
                for line in records:
                    if line.startswith('chr22\t121\t'):
                        f.write('chr22\t121\t.\tA\tG\t60\tPASS\t.\tGT:PS\t1|0:1\t1/1:.\t0|1:3\n')
                        for pos, alt in [(122,'AG'),(123,'G')]:
                            f.write(f'chr22\t{pos}\t.\tA\t{alt}\t60\tPASS\t.\tGT:PS\t1|0:1\t0|1:2\t0|1:3\n')
                    else:
                        f.write(line)
            pysam.tabix_index(str(root/'trio.vcf'),preset='vcf',force=True)
            for role in ('kid','dad','mom'):
                path = root/f'{role}.haplotagged.bam'
                with pysam.AlignmentFile(str(path)) as bam:
                    reads = list(bam)
                    header = bam.header
                with pysam.AlignmentFile(str(path),'wb',header=header) as bam:
                    for r in reads:
                        if r.reference_start == 95:
                            seq = list(r.query_sequence)
                            seq[27] = seq[25]
                            if role=='dad':
                                seq[25] = 'G'
                            r.query_sequence = ''.join(seq)
                            r.query_qualities = [40]*31
                        bam.write(r)
                pysam.index(str(path))
            out = execute(root)
            for mode in compare.MODES:
                c = read(out/mode/'junctions.tsv')[0]
                self.assertEqual([c[k] for k in ('position1','position2','informative_left',
                                 'informative_right','audit_left','audit_right')],
                                 ['101','121','101','122','101','123'])
                self.assertEqual(c['outcome'], 'crossover' if mode=='evidence' else 'split')
                part = next(r for r in read(out/mode/'intervals.tsv') if r['events']==c['event_id'])
                self.assertEqual((part['start'],part['end']),('100','122'))
            self.assertEqual(read(out/'audit/calls.tsv')[0]['position2'],'123')

    def test_shared_indel_blocks_search_and_preserves_short_gap(self):
        from marker_pairs import Marker, select
        spans = {'kid': {'1':[0,100]},'dad': {'2':[0,100]}}
        def call(a,b):
            return dict(parent='father',parent_id='dad',position1=a,position2=b,
                        bracket_start=a-1,bracket_end=b,event_id=str(a),outcome='unresolved',
                        **{'#child_id':'kid'})
        calls = [call(10,20),call(30,40)]
        sites = [Marker(10,0,True),Marker(30,1,False),Marker(40,0,True)]
        select(calls,spans,{'father':sites})
        self.assertEqual([c['selection'] for c in calls],['missing_audit_flank']*2)
        self.assertIsNone(calls[0]['audit_right'])
        self.assertIsNone(calls[1]['audit_left'])
        parts = compare.local_segments(100,spans,[],calls,('kid','dad','mom'),'father')
        _, clusters = compare.build_map('chr22','father',parts,calls)
        self.assertEqual((clusters[0]['raw_start'],clusters[0]['raw_end'],clusters[0]['gap_bp']),
                         (20,29,0))

    def test_phase_sets_limit_search_on_both_samples(self):
        from marker_pairs import Marker, select
        for sample in ('kid','dad'):
            spans = {'kid': {'1':[0,100]},'dad': {'2':[0,100]}}
            spans[sample] = {'11':[0,25],'22':[25,100]}
            call = dict(parent='father',parent_id='dad',position1=10,position2=20,
                        bracket_start=9,bracket_end=20,**{'#child_id':'kid'})
            select([call],spans,{'father':[Marker(10,0,True),Marker(20,1,False),Marker(26,1,True)]})
            self.assertEqual(call['informative_right'],20)
            self.assertIsNone(call['audit_right'])
            call.update(position2=26,bracket_end=26)
            select([call],spans,{'father':[Marker(10,0,True),Marker(26,1,True)]})
            self.assertEqual(call['selection'],'phase_boundary')

    def test_all_exact_endpoints_preserved(self):
        for c in read(self.out/'evidence/junctions.tsv'):
            for prefix in ('audit','informative'):
                self.assertEqual((c['position1'],c['position2']),
                                 (c[prefix+'_left'],c[prefix+'_right']))

if __name__ == '__main__':
    unittest.main()
