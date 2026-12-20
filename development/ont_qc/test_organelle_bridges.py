"""Focused checks for the GetOrganelle / ONT development pilot."""
import random
from unittest.mock import mock_open, patch
import unittest

from organelle_bridges import score, windows, flip, unique_kmers, canonical, rc
from review_bridges import flank_check, state
from count_bridges import verify

class Bridges(unittest.TestCase):
    def test_full_input(self):
        sampling = {key:dict(reads=10,bp=10000) for key in ('correction','validation','unused')}
        self.assertEqual(verify("Input reads: 30 (30000bp)",sampling), (30,30000))
        for log in ["Input reads: 10 (10000bp)", "Input reads: 30 (29999bp)", ""]:
            with self.assertRaises(ValueError):
                verify(log,sampling)

    def test_anchor_context(self):
        seq = {'p+':'A'*200, 'a+':'C'*100, 'r+':'T'*300}
        ov = {('a+','r+'):10}
        self.assertEqual(flank_check((seq,ov),set())('a+','r+'),'short context')
        ov['p+','a+'] = 10
        self.assertEqual(flank_check((seq,ov),set())('a+','r+'),'no unique anchor')
        self.assertEqual(flank_check((seq,ov),{'A'*31})('a+','r+'),'possible')

    def test_untestable_routes_are_neutral(self):
        rows = {s:dict(status=s) for s in ('Unassessable','Supported','Zero')}
        for ids,expected in [([], 'Absent'), (['Unassessable'], 'Unassessable'),
                             (['Unassessable','Supported'],'All'), (list(rows),'Partial'),
                             (['Zero','Unassessable'],'Zero')]:
            self.assertEqual(state(ids,rows)['status'],expected)

    def test_direct_links(self):
        rng = random.Random(29)
        dna = ''.join(rng.choices('ACGT',k=927))
        seq = {'a+':dna[:527],'b+':dna[400:]}
        seq.update({s[0]+'-':rc(bases) for s,bases in list(seq.items())})
        edge = ('a+','b+')
        graphs = {'pt':(seq,{edge:127,flip(edge):127})}
        line = 'one\t927\t0\t927\t+\t>pt_a>pt_b\t927\t0\t927\t927\t927\t60\tcg:Z:927=\n'
        both = line+line.replace('>pt_a>pt_b','<pt_b<pt_a')
        with patch('builtins.open',mock_open(read_data=both)):
            counts,_ = score(graphs,unique_kmers(graphs),edges=True)
            self.assertEqual(counts['pt'],{edge:{'one'}})
        with patch('builtins.open',mock_open(read_data=both)):
            counts,_ = score(graphs,unique_kmers(graphs))
            self.assertFalse(counts['pt'])

    def test_circular_boundaries(self):
        p = ('a+','r+','b+','r-')
        for n in (3,5,7,9):
            expected = sorted(windows(p,n,True))
            self.assertEqual(len(expected),len(p))
            for i in range(len(p)):
                rotated = p[i:]+p[:i]
                self.assertEqual(expected,sorted(windows(rotated,n,True)))
                self.assertEqual(expected,sorted(windows(flip(rotated),n,True)))
        self.assertEqual(len(list(windows(p,3,False))),2)

    def test_alignment_filters(self):
        rng=random.Random(42)
        dna=''.join(rng.choices('ACGT',k=1200))
        seq={'a+':dna[:527],'r+':dna[400:800],'b+':dna[673:]}
        seq.update({s[0]+'-':rc(bases) for s,bases in list(seq.items())})
        graphs={'mt':(seq,{('a+','r+'):127,('r+','b+'):127})}
        route=('a+','r+','b+')
        def gaf(read,start=0,end=1200,mq=60,cigar='1200='):
            return f'{read}\t1200\t0\t{end-start}\t+\t>mt_a>mt_r>mt_b\t1200\t{start}\t{end}\t1150\t1200\t{mq}\tcg:Z:{cigar}\n'
        lines=gaf('spans')*2+gaf('left',151,cigar='1049=')+gaf('right',end=1049,cigar='1049=')
        lines+=gaf('ambiguous',mq=0)+gaf('unknown',mq=255)+gaf('gap',cigar='550=100D550=')
        with patch('builtins.open',mock_open(read_data=lines)):
            counts,_=score(graphs,unique_kmers(graphs))
            self.assertEqual(counts['mt'][canonical(route)],{'spans'})
            graphs['pt']=({'other+':dna[:400]}, {})
            counts,_=score(graphs,unique_kmers(graphs))
            self.assertFalse(counts['mt'])

if __name__ == '__main__':
    unittest.main()
