"""Cross-check carrier-preserving accumulation against native ODGI permutations.

Set ODGI_TEST_BIN to the pinned ODGI 0.9.4 executable. No downloads are performed.
"""
from collections import defaultdict
import csv
import itertools
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_variability import carriers,fold_individuals,distribution


@unittest.skipUnless(os.environ.get('ODGI_TEST_BIN'),'Requires pinned native ODGI_TEST_BIN')
class NativeHeapsTests(unittest.TestCase):
    def test_grouped_permutations_match_exact_sequence_unions(self):
        binary=os.environ['ODGI_TEST_BIN']
        version=subprocess.check_output([binary,'version'],text=True)
        self.assertIn('0.9.4',version)
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);gfa=root/'tiny.gfa'
            gfa.write_text('S\t10\tAAAA\nS\t30\tCC\nS\t99\tGGG\nS\t200\tTTTTTTT\n'
                'L\t10\t+\t30\t+\t0M\nL\t30\t+\t10\t+\t0M\nL\t10\t+\t99\t+\t0M\n'
                'P\tA#1#chr1\t10+,30+,10+\t*\nP\tA#1#fragment\t10+\t*\n'
                'P\tA#2#chr1\t10+,99+\t*\nP\tB#1#chr1\t99+\t*\n')
            paths=['A#1#chr1','A#1#fragment','A#2#chr1','B#1#chr1']
            for unit,groups in [('haplotype',['A1','A1','A2','B1']),('individual',['A','A','A','B'])]:
                (root/f'{unit}.groups.tsv').write_text(''.join(p+'\t'+g+'\n' for p,g in zip(paths,groups)))
            weights,haplotypes,individuals,owners=carriers(gfa,root/'haplotype.groups.tsv',root/'individual.groups.tsv')
            self.assertEqual(weights,{0:7,1:2,3:4,6:3})
            subprocess.run([binary,'build','-g',str(gfa),'-o',str(root/'input.og')],check=True)
            # ODGI heaps 0.9.4 requires compact IDs. Only this disposable fixture is optimized.
            subprocess.run([binary,'sort','-i',str(root/'input.og'),'-o',str(root/'compact.og'),'-O'],check=True)
            for unit,n,current in [('haplotype',len(haplotypes),weights),
                ('individual',len(individuals),fold_individuals(weights,haplotypes,individuals,owners))]:
                native=subprocess.check_output([binary,'heaps','-i',str(root/'compact.og'),
                    '-p',str(root/f'{unit}.groups.tsv'),'-n','10000','-t','1'],text=True)
                observations=defaultdict(list)
                for row in csv.DictReader(native.splitlines(),delimiter='\t'):
                    observations[int(row['nth.genome'])].append(int(row['base.pairs']))
                exact,_=distribution(current,n)
                self.assertEqual(set(observations),set(range(1,n+1)))
                for row in exact:
                    m=row['cohort_size'];values=observations[m]
                    possible={sum(bp for mask,bp in current.items() if mask & sum(1<<j for j in combination))
                        for combination in itertools.combinations(range(n),m)}
                    self.assertEqual(len(values),10000)
                    self.assertEqual(set(values),possible)
                    # Stochastic native permutations: broad eight-standard-error check,
                    # rather than requiring a particular random seed or exact frequencies.
                    tolerance=max(1e-9,8*row['subset_sd_bp']/math.sqrt(len(values)))
                    self.assertLessEqual(abs(statistics.mean(values)-row['expected_bp']),tolerance)


if __name__=='__main__':unittest.main()
