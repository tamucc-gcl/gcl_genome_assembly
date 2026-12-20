"""Focused checks for the GetOrganelle / ONT development pilot."""
import random
from unittest.mock import mock_open, patch
import unittest

from organelle_bridges import score, windows, flip, unique_kmers, canonical, rc

class Bridges(unittest.TestCase):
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
