"""Native Swave IDs are not unique: retain allele-record/genotype joins exactly."""
import hashlib,json,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/comparisons'))
from swave_pilot_report import collect
from swave_pilot import rows

class NativeRecordKeys(unittest.TestCase):
    def test_repeated_ids_and_identical_rows_keep_distinct_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);prepared=root/'prepared';native=root/'native';prepared.mkdir();native.mkdir()
            (prepared/'scope.json').write_text(json.dumps(dict(limit=24,chromosome='chr1',start=0,end=10000)))
            (prepared/'site_ledger.tsv').write_text('source_id\tchromosome\tsource_vcf_pos\n>1>2\tchr1\t100\n>9>10\tchr1\t500\n')
            (native/'native_run.json').write_text(json.dumps(dict(exit_code=0)))
            header='##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n'
            one='chr1\t100\t>1>2_>1>2\t*\t>3\t.\tPASS\tEND=100;SVLEN=60;SVTYPE=INS;BKPS=INS_60_chr1_100_100\tGT\t1\n'
            two=one.replace('>3\t','>4\t').replace('\t1\n','\t0\n')
            content=header+one+two+one
            for name in ('swave.sample_level.split.vcf','swave.sample_level.vcf'):(native/name).write_text(content)
            collect(prepared,native,root/'out','real')
            events=rows(root/'out/native_events.tsv');genotypes=rows(root/'out/native_genotypes.tsv')
            self.assertEqual(len(events),3);self.assertEqual(len({r['native_id'] for r in events}),1)
            self.assertEqual(len({r['event_key'] for r in events}),3)
            self.assertEqual(events[0]['native_record_sha256'],events[2]['native_record_sha256'])
            self.assertEqual(events[0]['native_record_sha256'],hashlib.sha256(one.rstrip('\n').encode()).hexdigest())
            self.assertEqual([(r['event_key'],r['native_genotype']) for r in genotypes],[(r['event_key'],g) for r,g in zip(events,['1','0','1'])])
            self.assertEqual((root/'out'/'swave.sample_level.split.vcf').read_text(),content)
            outcomes=rows(root/'out/site_outcomes.tsv')
            self.assertEqual([r['native_split_records'] for r in outcomes],['3','0'])
            self.assertEqual(outcomes[1]['status'],'no_native_split_record')
            self.assertEqual({r['source_parent_id'] for r in events},{'>1>2'})

if __name__=='__main__':unittest.main()
