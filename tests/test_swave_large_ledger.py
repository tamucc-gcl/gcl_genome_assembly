import csv
import json
import sys
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'py_scripts'))
from swave_chromosome import projection_skips
from swave_pilot_report import collect


def test_large_ledger():
    (root/'comparisons').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=str(root/'comparisons')) as tmp:
        d = Path(tmp)
        ledger = d/'site_ledger.tsv'
        ledger.write_text('source_id\tchromosome\tsource_vcf_pos\tAT\n'
                          '>1>3\tchr3\t1\t>1' + '>2'*150000 + '>3\n>4>6\tchr3\t2\t>4>5>6\n')
        (d/'scope.json').write_text('{}')
        (d/'stdout.log').write_text('')
        warning = ("[WARNING] Skip generating for snarl >1>3. Error log: <class 'IndexError'>: "
                   "index 573 is out of bounds for axis 0 with size 573. Locate At: "
                   "[<FrameSummary file op_projection.py, line 281 in boost_diags>]\n"
                   "Swave call v1.6 successfully finished.\n")
        for name in ('stderr.log','swave.log'):
            (d/name).write_text(warning)
        for name in ('swave.sample_level.vcf','swave.sample_level.split.vcf'):
            (d/name).write_text('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        limit = csv.field_size_limit()
        skipped = projection_skips(d,d)
        assert skipped == ['>1>3'] and csv.field_size_limit() == limit
        (d/'native_run.json').write_text(json.dumps(dict(projection_skips=skipped)))
        _, outcomes = collect(d,d,d/'report','real','part_')
        assert [r['status'] for r in outcomes] == ['unassessed_projection_error','no_native_split_record']
        assert (d/'report'/ledger.name).read_bytes() == ledger.read_bytes()
        assert csv.field_size_limit() == limit


if __name__ == '__main__':
    test_large_ledger()
    print('PASS: large ledger, skipped-site validation, report and exact ledger copy')
