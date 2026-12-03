"""Known-answer tests for sampling and GAF denominators, independent of mapper success."""
import argparse
import csv
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

spec = importlib.util.spec_from_file_location('pilot', Path(__file__).parents[1] / 'scripts/comparisons/read_mapper_pilot.py')
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)


class Evidence(unittest.TestCase):
    def test_configure_contributors_and_relocated_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            graph=root/'source/pangenome/1';graph.mkdir(parents=True)
            (graph/'graph.gbz').write_bytes(b'identity-fixture')
            (graph/'pangenome_manifest.tsv').write_text('role\tgraph\tfile\nbiological_gbz\tclip\tgraph.gbz\n')
            (graph/'pangenome_identity.tsv').write_text('taxid\tsample\n1\tone\n1\tone\n1\ttwo\n')
            relocated=root/'relocated';relocated.mkdir()
            for sample in ('one','two'):
                (relocated/f'{sample}.fastq.gz').write_bytes(b'path-fixture')
            args=argparse.Namespace(source=root/'source',taxid='1',samples='',reads_dir=relocated,
                count=3,seed='fixed',out=root/'inputs')
            pilot.configure(args)
            scope=json.loads((root/'inputs/scope.json').read_text())
            self.assertEqual(scope['selected_samples'], ['one','two'])
            self.assertEqual(scope['gbz_sha256'],pilot.sha(graph/'graph.gbz'))
            args.samples='HiC_only'
            with self.assertRaises(ValueError):
                pilot.configure(args)

    def test_sampling_order_independent_and_full_file(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            records = [f'@read{i}\nACGT\n+\nIIII\n' for i in range(40)]
            for name, data in [('a', records), ('b', records[::-1])]:
                reads = root / f'{name}.fastq'
                reads.write_text(''.join(data))
                pilot.sample_reads(argparse.Namespace(reads=reads, count=7, seed='fixed', sample='sample', out=root/name))
            self.assertEqual((root/'a/reads.fastq').read_bytes(), (root/'b/reads.fastq').read_bytes())
            self.assertEqual(json.loads((root/'a/sampling.json').read_text())['available_reads'], 40)

    def test_duplicate_and_short_reads_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            reads = root/'input.fastq'
            reads.write_text('@same\nAC\n+\nII\n'*2)
            with self.assertRaises(Exception):
                pilot.sample_reads(argparse.Namespace(reads=reads, count=1, seed='x', sample='s', out=root/'dup'))
            reads.write_text('@one\nAC\n+\nII\n')
            with self.assertRaises(ValueError):
                pilot.sample_reads(argparse.Namespace(reads=reads, count=2, seed='x', sample='s', out=root/'short'))

    def test_gaf_unmapped_overlap_secondary_unknown_mapq(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root/'reads.tsv').write_text('read\tlength\na\t100\nb\t100\nc\t100\n')
            (root/'hits.gaf').write_text(
                '@HD\tVN:Z:1.0\n@RN\theader-fingerprint\n'
                'a\t100\t0\t70\t+\t>1\t100\t0\t70\t63\t70\t255\ttp:A:P\n'
                'a\t100\t50\t100\t+\t>2\t100\t0\t50\t40\t50\t20\ttp:A:S\n'
                'b\t100\t10\t30\t+\t>1\t100\t0\t20\t20\t20\t255\n'
                'c\t100\t0\t100\t*\t*\t*\t*\t*\t*\t*\t0\n')
            args=argparse.Namespace(reads=root/'reads.tsv',gaf=root/'hits.gaf',sample='sample',mapper='giraffe',out=root/'out')
            pilot.summarize(args)
            with open(root/'out/summary.tsv') as handle:
                row=next(csv.DictReader(handle,delimiter='\t'))
            self.assertAlmostEqual(float(row['mapped_fraction']), 2/3)
            self.assertAlmostEqual(float(row['aligned_query_fraction']), .4)
            self.assertAlmostEqual(float(row['record_weighted_identity']), 123/140)
            self.assertEqual(row['reads_without_available_mapq'], '1')
            self.assertEqual(row['untyped_records'], '1')
            with open(root/'out/per_read.tsv') as handle:
                details=list(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual(details[0]['aligned_query_bp'], '100')
            self.assertEqual(details[2]['mapped'], '0')
            (root/'hits.gaf').write_text('unknown\t100\t0\t10\t+\t>1\t100\t0\t10\t10\t10\t60\n')
            with self.assertRaises(ValueError):
                pilot.summarize(args)


if __name__ == '__main__':
    unittest.main()
