"""Focused boundary/provenance checks independent of native search sensitivity."""
import argparse,csv,gzip,hashlib,importlib.util,json,shlex,sys,tempfile,unittest
from pathlib import Path
REPO=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(REPO/'py_scripts'))
from pangenome_private_candidates import table,prepare
from pangenome_private_evidence import assembly,kmers,query_kmers
spec=importlib.util.spec_from_file_location('private_prepare',REPO/'scripts/comparisons/prepare_private_evidence_pilot.py')
preflight=importlib.util.module_from_spec(spec);spec.loader.exec_module(preflight)


class EvidenceChecks(unittest.TestCase):
    def test_ambiguous_columns_and_nn_match_the_native_contract(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'q.fa').write_text('>q\nACGTNNACGT\n')
            table(root/'regions.tsv',[dict(region_id='q',assembly='A1',individual='A',category='haplotype_private',control_for='')],['region_id','assembly','individual','category','control_for'])
            # Native --eqx represents N/N as '=' but PAF mlen/blen exclude it.
            for strand in '+-':
                (root/'a.paf').write_text(f'q\t10\t0\t10\t{strand}\tt\t10\t0\t10\t8\t8\t60\tnn:i:2\tcg:Z:10=\n')
                assembly(root/'a.paf',root/'q.fa',root/'regions.tsv',dict(id='A1',sample='A'),root)
                row=preflight.rows(root/'assembly_evidence.tsv')[0]
                self.assertEqual(float(row['matching_query_fraction']),.8)
                self.assertEqual(float(row['paired_query_fraction']),1)
                self.assertEqual(float(row['best_record_identity']),.8)
            # Also allow ambiguity in target/query gaps, while retaining strict
            # validation: no silent tolerance for a missing or wrong nn count.
            (root/'q.fa').write_text('>q\nACGTACGT\n')
            line='q\t8\t0\t8\t+\tt\t10\t0\t10\t8\t8\t60\tnn:i:2\tcg:Z:4=2D4=\n'
            (root/'a.paf').write_text(line)
            assembly(root/'a.paf',root/'q.fa',root/'regions.tsv',dict(id='A1',sample='A'),root)
            for wrong in [line.replace('nn:i:2','nn:i:1'),line.replace('\tnn:i:2','')]:
                (root/'a.paf').write_text(wrong)
                with self.assertRaisesRegex(ValueError,'block length plus nn'):
                    assembly(root/'a.paf',root/'q.fa',root/'regions.tsv',dict(id='A1',sample='A'),root)

    def test_edit_operations_unions_and_unavailable(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'q.fa').write_text('>q\nACGTACGTAC\n>n\nNNNNNNNNNN\n')
            table(root/'regions.tsv',[dict(region_id=n,assembly='A1',individual='A',category='haplotype_private',control_for='') for n in ('q','n')],['region_id','assembly','individual','category','control_for'])
            # Reverse record: 3=,1X,2I,2=,1D consumes 8 query bp, 7 target bp,
            # 9 columns, 5 matches; second record overlaps the query.
            (root/'a.paf').write_text('q\t10\t1\t9\t-\tt\t100\t10\t17\t5\t9\t255\tcg:Z:3=1X2I2=1D\nq\t10\t0\t4\t+\tt\t100\t20\t24\t4\t4\t20\tcg:Z:4=\n')
            assembly(root/'a.paf',root/'q.fa',root/'regions.tsv',dict(id='B1',sample='B'),root)
            data=preflight.rows(root/'assembly_evidence.tsv');q,n=data
            self.assertEqual(q['relation'],'other_individual');self.assertEqual(q['max_available_mapq'],'20')
            self.assertEqual(float(q['matching_query_fraction']),.7);self.assertEqual(float(q['paired_query_fraction']),.8)
            self.assertEqual(n['search_status'],'no_alignment_reported');self.assertEqual(n['best_record_identity'],'')
            (root/'stats.txt').write_text('Number of 3-mers that are:\n');(root/'counts.txt').write_text('ACG\t7\nGTA\t2\n')
            kmers(root/'counts.txt',root/'q.fa',root/'regions.tsv','A',3,root/'stats.txt',root)
            data=preflight.rows(root/'read_kmer_evidence.tsv');self.assertEqual(data[1]['status'],'no_valid_query_kmers');self.assertEqual(data[1]['fraction_observed'],'')
            with self.assertRaises(ValueError):kmers(root/'counts.txt',root/'q.fa',root/'regions.tsv','A',4,root/'stats.txt',root)

    def test_full_read_provenance_and_stable_configuration(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source=root/'production';graph=source/'pangenome/1';graph.mkdir(parents=True)
            (graph/'sharing').mkdir();(graph/'1.gfa').write_text('H\tVN:Z:1.1\n')
            for unit in ('haplotype','individual'):(graph/'sharing'/(unit+'.hist.tsv')).write_text('count\tbp\n0\t0\n1\t4\n')
            target=root/'A1.fa';target.write_text('>a\nACGT\n')
            table(graph/'pangenome_manifest.tsv',[dict(role='biological_gfa',graph='clip',file='1.gfa')],['role','graph','file'])
            table(graph/'pangenome_identity.tsv',[dict(id='A1',sample='A',fasta=str(target),sha256=preflight.sha(target),bases=4)],['id','sample','fasta','sha256','bases'])
            reads=source/'fastq/hifi';reads.mkdir(parents=True)
            with gzip.open(reads/'A.fastq.gz','wt') as f:f.write('@r\nACGT\n+\nIIII\n')
            task=root/'work/ab/cdef00';task.mkdir(parents=True);db=task/'A.meryl';db.mkdir();(db/'merylIndex').write_bytes(b'native-index-fixture')
            (task/'A.fastq.gz').symlink_to(reads/'A.fastq.gz')
            command=task/'.command.sh';command.write_text("# Build k-mer database from the sample's QC reads (not forward filtered).\n"
                'meryl count \\\n    k=21 \\\n    threads=4 memory=8 A.fastq.gz output A.meryl\n'
                # GString renders the escapes as literal tabs/newlines in the
                # actual shell script; the single-quoted format spans two lines.
                'printf \'meryl\t%s\n\' "$(meryl --version 2>&1 | sed \'s/meryl //\')" > versions.tsv\n')
            (source/'pipeline').mkdir();table(source/'pipeline/pipeline_trace.txt',[dict(name='BUILD_MERYL_DB (A)',status='CACHED',exit='0',hash='ab/cdef')],['name','status','exit','hash'])
            args=argparse.Namespace(project=root,source=source,taxid='1',focal='A',trace=None,out=root/'out',k=21,window=1000,quota=2,seed='test')
            preflight.prepare(args);manifest=args.out/'private_inputs.json';self.assertEqual(json.loads(manifest.read_text())['reads'][0]['status'],'available')
            stamp=manifest.stat().st_mtime_ns;preflight.prepare(args);self.assertEqual(manifest.stat().st_mtime_ns,stamp)
            # Real production uses copy-to-scratch; no staged FASTQ survives in work.
            (task/'A.fastq.gz').unlink();runner=task/'.command.run'
            original=reads/'A.fastq.gz'
            for mode in ('cp -fRL','ln -s'):
                runner.write_text('nxf_stage() {\n    true\n    # stage input files\n    '+mode+' '+shlex.quote(str(original))+' A.fastq.gz\n}\n')
                preflight.prepare(args);r=json.loads(manifest.read_text())['reads'][0]
                self.assertEqual(r['status'],'available');self.assertEqual(r['verification_method'],'retained_nextflow_staging')
                self.assertEqual(r['staging_record_sha256'],preflight.sha(runner))
            wrong=root/'other individual.fastq.gz';wrong.write_bytes(b'different read input')
            runner.write_text('nxf_stage() {\n    cp -fRL '+shlex.quote(str(wrong))+' A.fastq.gz\n}\n')
            args.require_read_evidence=True
            with self.assertRaisesRegex(ValueError,'preparation stopped before Nextflow'):preflight.prepare(args)
            self.assertIn('differs from database input',json.loads(manifest.read_text())['reads'][0]['reason'])
            args.require_read_evidence=False
            runner.write_text('nxf_stage() {\n    cp -fRL '+shlex.quote(str(original))+' A.fastq.gz\n}\n')
            command.write_text('meryl count forward k=21 A.fastq.gz output A.meryl\n')
            preflight.prepare(args);self.assertEqual(json.loads(manifest.read_text())['reads'][0]['status'],'not_assessed')
            target.write_text('>changed\nTGCA\n')
            with self.assertRaises(ValueError):preflight.prepare(args)


if __name__=='__main__':unittest.main()
