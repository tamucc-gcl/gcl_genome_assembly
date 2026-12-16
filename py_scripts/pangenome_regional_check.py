"""Check the staged regional adapter against known answers before processing a graph."""
import csv
from pathlib import Path
import tempfile

from pangenome_regional import aggregate, chromosome_label


def check_labels():
    for name, expected in (
        ('chr7_2', 'chr7'),
        ('chr7_1+chr12_1', 'composite:chr7_1+chr12_1'),
        ('scaffold_7', 'unplaced'),
    ):
        observed = chromosome_label(name)
        if observed != expected:
            raise ValueError(f'Regional label for {name}: expected {expected}, got {observed}')


def check_attribution():
    # Repeated visits and fragmented walks must contribute each segment only
    # once per reporting unit. Two chromosomes share segment 99.
    with tempfile.TemporaryDirectory(prefix='regional-check-') as tmp:
        root = Path(tmp)
        (root / 'g.gfa').write_text(
            'S\t10\tAAAA\nS\t30\tCC\nS\t99\tGGG\n'
            'W\tA\t1\tchr1_1\t0\t6\t>10>30>10\n'
            'W\tA\t1\tchr1_1\t6\t8\t>30\n'
            'W\tA\t1\tchr2_1\t0\t3\t>99\n'
            'P\tA#2#chr1_1\t10+,99+\t*\nP\tB#1#chr1_1\t10+\t*\n')
        (root / 'groups').write_text('A#1#chr1_1\tA1\nA#1#chr2_1\tA1\nA#2#chr1_1\tA2\nB#1#chr1_1\tB1\n')
        (root / 'totals').write_text('panacus\ttable\nbp\ttotal\n10\t3\n30\t1\n99\t2\n')
        (root / 'hist').write_text('count\tbp\n0\t0\n1\t2\n2\t3\n3\t4\n')
        inputs = (root / 'g.gfa', root / 'totals', root / 'groups', root / 'hist')
        aggregate(*inputs, root / 'out')
        with (root / 'out/regional_coverage.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        for scope, chromosome, expected in (
            ('haplotype', '', [2, 3, 4]),
            ('chromosome_haplotype', 'chr1', [2, 0, 4]),
        ):
            observed = [int(r['bp']) for r in rows if r['scope'] == scope and
                        r['haplotype'] == 'A1' and r['chromosome'] == chromosome]
            if observed != expected:
                raise ValueError(f'Regional {scope} bins: expected {expected}, got {observed}')

        # Deliberately disagree with the accepted histogram.
        (root / 'totals').write_text('panacus\ttable\nbp\ttotal\n10\t1\n30\t1\n99\t2\n')
        try:
            aggregate(*inputs, root / 'bad')
        except ValueError as exc:
            if 'reconcile' not in str(exc):
                raise
        else:
            raise ValueError('Regional attribution accepted inconsistent node coverage')


if __name__ == '__main__':
    check_labels()
    check_attribution()
