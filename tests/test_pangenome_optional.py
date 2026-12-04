"""Optional scope refusal and native-report identity reconciliation."""
import csv,json,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_optional import sha,validate_swave,private_index

class OptionalEvidence(unittest.TestCase):
    def test_stale_graph_species_and_cohort_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for name in ['gfa','vcf','fasta']:(root/name).write_text(name)
            member=dict(id='A1',sample='A',graph_name='A.1',sha256=sha(root/'fasta'),fasta=str(root/'fasta'))
            with (root/'ledger').open('w') as f:
                w=csv.DictWriter(f,list(member),delimiter='\t');w.writeheader();w.writerow(member)
            m=dict(taxid='1',variant_gfa=str(root/'gfa'),variant_gfa_sha256=sha(root/'gfa'),
                variants_raw=str(root/'vcf'),variants_raw_sha256=sha(root/'vcf'),members=[member],start=0,end=1000,limit=24)
            (root/'manifest').write_text(json.dumps(m))
            validate=lambda taxid='1':validate_swave(root/'manifest',root/'gfa',root/'vcf',root/'ledger',taxid)
            validate()
            with self.assertRaisesRegex(ValueError,'species'):validate('2')
            (root/'gfa').write_text('changed')
            with self.assertRaisesRegex(ValueError,'current matched GREF'):validate()
            (root/'gfa').write_text('gfa');member['sample']='B'
            with (root/'ledger').open('w') as f:
                w=csv.DictWriter(f,list(member),delimiter='\t');w.writeheader();w.writerow(member)
            with self.assertRaisesRegex(ValueError,'cohort'):validate()

    def test_private_index_uses_scope_identity_not_staging_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for folder,focal in [('focal01','B'),('focal02','A')]:
                p=root/folder/'report';p.mkdir(parents=True)
                (p/'private_scope.json').write_text(json.dumps(dict(focal=focal)))
                (p/'private_evidence_report.md').write_text(focal)
                (p/'assembly_recovery.png').write_bytes(b'fixture')
            import os
            old=Path.cwd()
            try:
                os.chdir(root);private_index(['A','B'],root/'out')
            finally:os.chdir(old)
            self.assertEqual((root/'out/A/private_evidence_report.md').read_text(),'A')
            self.assertEqual((root/'out/B/private_evidence_report.md').read_text(),'B')

if __name__=='__main__':unittest.main()
