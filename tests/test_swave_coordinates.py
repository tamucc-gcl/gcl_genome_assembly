"""Exercise GREF coordinate handling with a small deterministic graph."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'py_scripts'))
from prepare_swave_region import prepare
from swave_pilot import fixtures,rows


class Coordinates(unittest.TestCase):
    def test_coordinate_accounting(self):
        (root/'comparisons').mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root/'comparisons') as temp:
            here=Path(temp)
            fixtures(here)
            vcf=here/'raw.vcf'
            text=vcf.read_text()
            record=next(line for line in text.splitlines() if line.startswith('ins\t'))
            manifest=here/'manifest.json'
            manifest.write_text(json.dumps(dict(taxid='1',variant_gfa_sha256='fixture',variants_raw_sha256='fixture',
                variant_gfa=str(here/'graph.gfa'),reference_id='REF',variants_raw=str(vcf),
                members=[dict(graph_name=n,id=n,sample=n,fasta=str(here/'reference.fasta')) for n in ('REF','SAMPLE.1','SAMPLE.2','MISSING')])))
            vcf.write_text(text+2*(record.replace('ins\t','ins_10007_alt\t',1)+'\n'))
            out=here/'prepared'
            prepare(manifest,out,True)
            plan=json.loads((out/'plan.json').read_text())
            self.assertEqual(plan['raw_records'],9)
            self.assertEqual(len(plan['parts']),7)
            self.assertEqual(plan['excluded_alternate_records'],2)
            self.assertEqual(rows(out/'alternate_coordinates.tsv'),[dict(coordinate='ins_10007_alt',reference='ins',records='2')])
            control=next(line for line in text.splitlines() if line.startswith('control\t'))
            fields=control.split('\t')
            fields[1]=str(int(fields[1])+1)
            fields[3]=fields[3][1:]
            fields[4]=fields[4][1:]
            unpadded='\t'.join(fields)
            vcf.write_text(text.replace(control,unpadded))
            prepare(manifest,here/'substitution',True)
            self.assertIn(unpadded,(here/'substitution/part00000/raw.selected.vcf').read_text())
            fields[4]=('C' if fields[4][0]=='A' else 'A')+fields[4][1:]
            vcf.write_text(text.replace(control,'\t'.join(fields)))
            with self.assertRaisesRegex(ValueError,'control:3001 .*allele=1'):
                prepare(manifest,here/'bad_alt',True)
            for bad in ('unexpected','unknown_1_alt'):
                vcf.write_text(text+record.replace('ins\t',bad+'\t',1)+'\n')
                with self.assertRaisesRegex(ValueError,bad):
                    prepare(manifest,here/'invalid',True)


if __name__=='__main__':
    unittest.main()
