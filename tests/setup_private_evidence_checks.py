"""Known-answer sparse graph and native assembly/read fixtures for the bounded pilot."""
import csv,hashlib,json,random,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_private_candidates import table,rc,prepare,rows
from pangenome_private_evidence import fasta,query_kmers


def setup(root):
    root.mkdir(parents=True,exist_ok=True);(root/'sharing').mkdir(exist_ok=True)
    rng=random.Random(47)
    dna=lambda n:''.join(rng.choices('ACGT',k=n))
    nodes={10:dna(4000),1000000000:dna(2200),20:dna(2400),30:dna(2100),60:'ACGT'*500,70:dna(2200)}
    nodes[40]=nodes[1000000000] # Different graph nodes, identical DNA in a different individual.
    walks={'A1':[(10,True),(1000000000,True),(20,True),(60,True),(60,False),(70,True)],
        'A2':[(10,True),(20,True),(30,False)],'B1':[(10,True),(40,True),(70,True)],'B2':[(10,True)],'C1':[(10,True)]}
    ledger=[];sequences={};gfa=['H\tVN:Z:1.1\n']
    for node,seq in nodes.items():gfa.append(f'S\t{node}\t{seq}\n')
    for name,steps in walks.items():
        sample,hap=name[0],name[1];seq=''.join(nodes[n] if f else rc(nodes[n]) for n,f in steps);sequences[name]=seq
        target=root/(name+'.fa')
        # Additional source DNA outside the CLIP graph is still a valid alignment target.
        target.write_text('>chr1\n'+seq+('\n>outside_clip\n'+nodes[60] if name=='B2' else '')+'\n')
        ledger.append(dict(id=name,sample=sample,haplotype=hap,graph_name=sample+'.'+hap,is_reference='false',fasta=str(target),
            sha256=hashlib.sha256(target.read_bytes()).hexdigest(),sequence_count=1,bases=len(seq)+(2000 if name=='B2' else 0)))
        walk=''.join(('>' if forward else '<')+str(n) for n,forward in steps)
        # Mix P and W syntax and preserve reverse visits.
        if name=='A2':gfa.append('P\tA#2#chr1\t'+','.join(str(n)+('+' if f else '-') for n,f in steps)+'\t*\n')
        else:gfa.append(f'W\t{sample}\t{hap}\tchr1\t0\t{len(seq)}\t{walk}\n')
    gfa.append('W\tA\t1\tchr2\t0\t2200\t>1000000000\n')
    (root/'graph.gfa').write_text(''.join(gfa));table(root/'ledger.tsv',ledger,list(ledger[0]))
    # Independent hand-counted membership: 4000bp H5/I3, 2200+2100+2000+2200 H1/I1,
    # 2400 H2/I1, and 2200 H2/I2. Repeated A1 visits must not inflate membership.
    hist_h={0:0,1:8500,2:4600,3:0,4:0,5:4000};hist_i={0:0,1:10900,2:2200,3:4000}
    for unit,hist in [('haplotype',hist_h),('individual',hist_i)]:
        (root/'sharing'/(unit+'.hist.tsv')).write_text('count\tbp\n'+''.join(f'{k}\t{v}\n' for k,v in hist.items()))
    prepare(root/'graph.gfa',root/'ledger.tsv',root/'sharing','A',root/'expected_windows',1000,3,'test')
    r=rows(root/'expected_windows/regions.tsv');queries=fasta(root/'expected_windows/queries.fasta')
    bypath={hashlib.sha256(line.encode()).hexdigest():line for line in gfa if line.startswith(('W\t','P\t'))}
    for row in r:
        full=sequences[row['assembly']] if row['path_name']=='chr1' else nodes[1000000000]
        assert queries[row['region_id']]==full[int(row['walk_start']):int(row['walk_end'])]
        assert row['path_record'] in bypath
    assert {x['category'] for x in r}=={'haplotype_private','individual_private_multi_haplotype','shared_accessory','shared_control'}
    scope=json.loads((root/'expected_windows/private_scope.json').read_text())
    assert scope['graph_distinct_bp']==17100 and scope['graph_haplotype_private_bp']==8500 and scope['missing_controls']>0,scope
    for sample,copies in [('A',2),('B',4)]:
        (root/(sample+'.reads.fa')).write_text(''.join(f'>{name}_{i}\n{seq}\n' for name,seq in sequences.items() if name[0]==sample for i in range(copies)))
    assert query_kmers('ACGTNNNACGT',3)[1]==4 and len(query_kmers('ACGTNNNACGT',3)[0])==1
    (root/'ledger.json').write_text(json.dumps(ledger))
    print('PASS: sparse IDs, independent carrier bins, repeated visits, reverse P/W extraction, accessory class and missing controls')


def manifest(root):
    ledger=json.loads((root/'ledger.json').read_text());reads=[]
    for sample in 'ABC':
        db=root/(sample+'.meryl');row=dict(individual=sample,status='available' if sample!='C' else 'not_assessed',reason='' if sample!='C' else 'Fixture: no full-read database',k=21)
        if sample!='C':row.update(database=str(db),index_sha256=hashlib.sha256((db/'merylIndex').read_bytes()).hexdigest())
        reads.append(row)
    m=dict(gfa=str(root/'graph.gfa'),gfa_file_sha256=hashlib.sha256((root/'graph.gfa').read_bytes()).hexdigest(),
        ledger=str(root/'ledger.tsv'),ledger_sha256=hashlib.sha256((root/'ledger.tsv').read_bytes()).hexdigest(),sharing=str(root/'sharing'),
        focal='A',taxid='1',window=1000,quota=3,seed='test',k=21,targets=ledger,reads=reads)
    (root/'inputs.json').write_text(json.dumps(m,indent=2))


def verify(root):
    report=root/'results/report/report';rs=rows(report/'regions.tsv');a=rows(report/'assembly_evidence.tsv');k=rows(report/'read_kmer_evidence.tsv')
    assert len(a)==len(rs)*5 and len(k)==len(rs)*2
    assert any(r['category']=='haplotype_private' and r['relation']=='other_individual' and float(r['matching_query_fraction'])>.99 for r in a),'Graph-private DNA must be recoverable in another assembly'
    seqs=fasta(root/'expected_windows/queries.fasta')
    assert all(float(r['matching_query_fraction'])>.99 for r in a if r['relation']=='source_assembly' and len(query_kmers(seqs[r['region_id']],21)[0])>10)
    assert any(r['relation']=='source_assembly' and r['search_status']=='no_alignment_reported' for r in a),'Retain native low-complexity non-detection, rather than interpreting absence'
    assert all(float(r['fraction_observed'])==1 for r in k if r['read_individual']=='A')
    assert any(r['status']=='not_assessed' for r in rows(report/'read_availability.tsv'))
    # Independently count canonical A read k-mers, including repeats and zero counts.
    from collections import Counter
    counts=Counter()
    for seq in fasta(root/'A.reads.fa').values():
        for i in range(len(seq)-20):
            mer=seq[i:i+21];counts[min(mer,rc(mer))]+=1
    for row in k:
        if row['read_individual']!='A':continue
        mers,_=query_kmers(seqs[row['region_id']],21)
        assert abs(float(row['mean_read_multiplicity'])-sum(counts[m] for m in mers)/len(mers))<1e-8,row
    import re
    for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',(report/'private_evidence_report.md').read_text()):assert (report/target).is_file(),target
    print('PASS: native PAF counts, cross-individual identical DNA, canonical read multiplicities, explicit missing DB and report links')


if __name__=='__main__':
    root=Path(sys.argv[1]);command=sys.argv[2] if len(sys.argv)>2 else 'setup'
    {'setup':setup,'manifest':manifest,'verify':verify}[command](root)
