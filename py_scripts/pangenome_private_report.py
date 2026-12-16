"""Collect retained private/accessory measurements; no evidence is recalculated."""
import argparse,csv,json,shutil
from pathlib import Path


def rows(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))


def table(path,data):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)


def report(manifest,windows,out):
    out.mkdir(parents=True,exist_ok=True);m=json.loads(manifest.read_text());scope=json.loads((windows/'private_scope.json').read_text())
    for path in windows.glob('*.tsv'):shutil.copyfile(path,out/path.name)
    shutil.copyfile(windows/'private_scope.json',out/'private_scope.json')
    availability=[{k:r.get(k,'') for k in ('individual','status','reason','k','full_hifi_sha256')} for r in m['reads']]
    table(out/'read_availability.tsv',availability)
    alignments=[r for path in sorted(Path('.').glob('assembly*/evidence/assembly_evidence.tsv')) for r in rows(path)]
    kmers=[r for path in sorted(Path('.').glob('read*/evidence/read_kmer_evidence.tsv')) for r in rows(path)]
    n=len(rows(windows/'regions.tsv'))
    if n==0:
        if scope['status']!='no_eligible_windows' or alignments or kmers:
            raise ValueError('Inconsistent empty window scope')
        (out/'private_evidence_report.md').write_text(
            f"# Private and accessory sequence for {scope['focal']}\n\n"
            f"No eligible {m['window']:,} bp windows were found. Assembly and read comparisons were skipped.\n\n"
            "[Window selection](sampling_scope.tsv) · [Read availability](read_availability.tsv)\n")
        return
    if len(alignments)!=n*len(m['targets']):raise ValueError('Incomplete assembly evidence matrix')
    if len(kmers)!=n*sum(r['status']=='available' for r in m['reads']):raise ValueError('Incomplete read evidence matrix')
    table(out/'assembly_evidence.tsv',alignments)
    if kmers:table(out/'read_kmer_evidence.tsv',kmers)
    text=f"""# Private and accessory sequence: sampled windows

Focal individual: **{scope['focal']}**. Cohort: {scope['haplotypes']} observed haplotypes from {scope['individuals']} individuals.
These measurements describe sampled windows. They cannot establish novelty.

![Assembly sequence recovery](assembly_recovery.png)

Every point is one query-window/target-assembly pair. The y-axis is the union of query bases matching in reported alignments to that target, divided by query length. It can combine distinct loci. Source, sister-haplotype and other-individual comparisons are separate. Minimap2 uses asm20, base alignments and explicit =/X edits, with at most 50 secondary alignments; this is not an exhaustive absence test. [All assembly measurements](assembly_evidence.tsv).

## How windows were selected

H is the number of distinct observed haplotype carriers of a graph node; I is the number of distinct observed individual carriers; N is the number of cohort individuals.

- Haplotype-private: H=1.
- Individual-private, multiple haplotypes: I=1 and H>=2.
- Shared accessory: 1<I<N.
- Core comparison: I=N, irrespective of whether both haplotypes carry the node.

Graph membership is checked against every bin of the accepted Panacus haplotype and individual bp histograms. Repeated path visits do not create additional carriers. [Observed haplotypes per individual](haplotype_availability.tsv).

Select up to {m['quota']} windows per candidate class per focal assembly by seeded SHA-256 ranking (seed `{m['seed']}`). Windows are {m['window']} bp, nonoverlapping on a fixed grid within maximal runs of one membership class. Sampling gives each class the same upper limit regardless of biological importance. Short runs and run-end remainders are not sampled. Core controls are paired one-to-one within the same assembly, source sequence and length; missing controls are explicit. [Eligible and selected scope](sampling_scope.tsv), [missing controls](missing_controls.tsv), [region ledger](regions.tsv).

Coordinates are **0-based, half-open traversal offsets within the exact retained GFA path record**, not source FASTA coordinates. The record digest and orientation-correct query DNA are retained. FULL-only/clipped-out sequence is outside this graph's scope. Source assemblies are independently searched in full.

Distinct graph bp: {scope['graph_distinct_bp']:,}; H=1 bp: {scope['graph_haplotype_private_bp']:,}; I=1 bp (includes H=1): {scope['graph_individual_private_bp']:,}; shared accessory bp: {scope['graph_shared_accessory_bp']:,}. Sampled occurrences: {scope['sampled_occurrence_bp']:,} bp; distinct sampled graph bases: {scope['sampled_distinct_graph_bp']:,}. These are different denominators. [Machine-readable scope](private_scope.json).

## Full-read constituent k-mer evidence

{sum(r['status']=='available' for r in m['reads'])} of {len(m['reads'])} individual databases available. [Availability and source verification](read_availability.tsv).
"""
    if kmers:text+='\n![Full-read k-mer presence](read_kmers.png)\n\n[All read k-mer measurements](read_kmer_evidence.tsv).\n'
    else:text+='\nRead evidence is **not assessed**. No contributing individual has a HiFi read database for this graph.\n'
    text+="""
Each window uses distinct canonical ACGT k-mers (k and valid-position denominators are recorded); N-containing positions are excluded. Native meryl intersection retains the full-read database's counts. Missing valid mers have count zero; windows with no valid mers have unavailable fractions. Multiplicity summaries include zeros.

Presence supports constituent sequence in an individual's full reads, not locus identity, adjacency or haplotype phase. Repeats can share these k-mers. Non-detection is not proof of absence: inspect the matched core controls and read availability. No copy-number normalization or automatic private/novel/repeat verdict is applied.

Alignment files, tool versions, mapping logs and read counts are retained under `native/`. Query sequences are in `windows/queries.fasta`.
"""
    (out/'private_evidence_report.md').write_text(text)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('manifest','windows','out'):p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();report(a.manifest,a.windows,a.out)
