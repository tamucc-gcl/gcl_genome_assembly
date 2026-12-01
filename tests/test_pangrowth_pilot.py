"""Independent known-answer checks against the pinned native Pangrowth executable."""
from collections import Counter
import gzip
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

REPO=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('pangrowth_pilot',REPO/'scripts/comparisons/pangrowth_pilot.py')
pilot=importlib.util.module_from_spec(spec);spec.loader.exec_module(pilot)


def reverse(seq):return seq.translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))[::-1]


def kmers(records,k):
    result=set()
    for record in records:
        seq=record.upper()
        for start in range(len(seq)-k+1):
            word=seq[start:start+k]
            if set(word)<=set('ACGT'):result.add(min(word,reverse(word)))
    return result


def histogram(records,k):
    counts=Counter(word for unit in records for word in kmers(unit,k))
    return [sum(value==i for value in counts.values()) for i in range(1,len(records)+1)]


def fixture():
    nodes={10:'ACGATTGCAACCGTATGGCATACCGTACGATTCAGGCTAACGTAGCTTCGATGACCTAGGTACGATC',
           20:'TTTACCGGATAACGTGCTTAGGACCGT',
           30:'NNACGTACGTTAGGCATGATCCTAGGATCAGTCGATAGCTAGCGTACCGATCGTAAN',
           40:'CCGATAGCTAGGATCCGATGCTAGCATGGTACCATCGTAGCATTCGATGATCGTAA'}
    paths={'REF_A1#0#chr1':[(10,False),(20,False),(10,False)],
           'REF_A1#0#fragment':[(20,True)],
           'IND_A#2#chr1':[(10,False),(30,True)],
           'IND_B#1#chr1':[(30,False),(40,False)]}
    spelled={name:''.join(reverse(nodes[i]) if rev else nodes[i] for i,rev in steps) for name,steps in paths.items()}
    by_hap={'A1':[spelled[p] for p in paths if p.startswith('REF_')],
            'A2':[spelled['IND_A#2#chr1']],'B1':[spelled['IND_B#1#chr1']]}
    by_ind={'A':by_hap['A1']+by_hap['A2'],'B':by_hap['B1']}
    return nodes,paths,spelled,{'haplotype':by_hap,'individual':by_ind}


class PangrowthTests(unittest.TestCase):
    def test_record_boundaries_ambiguity_and_canonicalization(self):
        self.assertEqual(kmers(['AAA','CCC'],4),set())
        self.assertEqual(kmers(['AAAANCCCC'],4),{'AAAA','CCCC'})
        self.assertEqual(kmers(['aaaacccc',reverse('AAAACCCC'),'AAAACCCC'],4),kmers(['AAAACCCC'],4))

    @unittest.skipUnless(os.environ.get('PANGROWTH_TEST_BIN'),'Requires pinned native binary')
    def test_native_histograms_match_independent_sets(self):
        _,_,_,groups=fixture()
        # Include small k, record boundaries, repeats, ambiguous bases, reverse complements,
        # and both production k values. One file is one biological unit.
        for k in [3,5,21,31]:
            for unit,members in groups.items():
                with self.subTest(k=k,unit=unit),tempfile.TemporaryDirectory() as tmp:
                    root=Path(tmp);ledger=[]
                    for j,(name,records) in enumerate(members.items()):
                        filename=f'{j}.fa.gz'
                        with gzip.open(root/filename,'wt') as handle:
                            for i,seq in enumerate(records):handle.write(f'>{i}\n{seq.lower()}\n')
                        ledger.append(dict(grouping=unit,unit=name,fasta=filename))
                    pilot.table(root/'units.tsv',ledger,['grouping','unit','fasta'])
                    pilot.native(os.environ['PANGROWTH_TEST_BIN'],root,unit,k,root/'native',2)
                    actual=[int(x) for x in (root/f'native/{unit}.k{k}.hist.txt').read_text().splitlines()]
                    self.assertEqual(actual,histogram(list(members.values()),k))

    def test_prepare_rejects_unknown_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/'ids.tsv').write_text('id\tsample\tgraph_name\nA1\tA\tREF_A1\n')
            (root/'expected.json').write_text('{}')
            with patch('sys.stdin',io.StringIO('>UNKNOWN#1#chr1\nACGT\n')):
                with self.assertRaisesRegex(ValueError,'Unknown native path'):
                    pilot.prepare(root/'ids.tsv',root/'expected.json',root/'out')


if __name__=='__main__':unittest.main()
