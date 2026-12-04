"""Native Minimap2 2.31 PAF counts versus independent sequence/CIGAR checks."""
import os,random,re,subprocess,sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_private_candidates import table,rows,rc
from pangenome_private_evidence import assembly

@unittest.skipUnless(os.environ.get('MINIMAP2_TEST_BIN'),'Set pinned native Minimap2 executable')
class NativeAmbiguity(unittest.TestCase):
    def test_query_target_both_and_gapped_ambiguity(self):
        tool=os.environ['MINIMAP2_TEST_BIN']
        self.assertTrue(subprocess.check_output([tool,'--version'],text=True).startswith('2.31'))
        rng=random.Random(104);dna=''.join(rng.choices('ACGT',k=1000))
        ambiguous=dna[:490]+'N'*8+dna[498:]
        cases=[('target',dna,ambiguous),('query',ambiguous,dna),('both',ambiguous,ambiguous),
               ('target_gap',dna,dna[:490]+'N'*8+dna[490:]),
               ('query_gap',dna[:490]+'N'*8+dna[490:],dna),('reverse',rc(ambiguous),ambiguous)]
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            for name,query,target in cases:
                (root/'query.fa').write_text('>q\n'+query+'\n');(root/'target.fa').write_text('>t\n'+target+'\n')
                call=subprocess.run([tool,'-x','asm20','-c','--eqx','--secondary=yes','-N','50',str(root/'target.fa'),str(root/'query.fa')],text=True,capture_output=True,check=True)
                (root/'a.paf').write_text(call.stdout)
                self.assertTrue(call.stdout,name)
                matched=[];ambiguity=[]
                for line in call.stdout.splitlines():
                    f=line.split('\t');tags={x.split(':',2)[0]:x.split(':',2)[-1] for x in f[12:]}
                    q=query[int(f[2]):int(f[3])];q=rc(q) if f[4]=='-' else q
                    t=target[int(f[7]):int(f[8])];qi=ti=cols=matches=nn=0
                    for length,op in re.findall(r'(\d+)([=XID])',tags['cg']):
                        n=int(length)
                        for _ in range(n):
                            qb=q[qi] if op!='D' else None;tb=t[ti] if op!='I' else None
                            nn+=int(any(b is not None and b not in 'ACGT' for b in (qb,tb)))
                            matches+=int(qb is not None and qb==tb and qb in 'ACGT')
                            qi+=int(op!='D');ti+=int(op!='I');cols+=1
                    self.assertEqual((qi,ti),(len(q),len(t)),name)
                    self.assertEqual(matches,int(f[9]),name)
                    self.assertEqual(nn,int(tags['nn']),name)
                    self.assertEqual(cols,int(f[10])+nn,name)
                    matched.append(matches);ambiguity.append(nn)
                self.assertGreater(max(ambiguity),0,name)
                table(root/'regions.tsv',[dict(region_id='q',assembly='A1',individual='A',category='haplotype_private',control_for='')],['region_id','assembly','individual','category','control_for'])
                assembly(root/'a.paf',root/'query.fa',root/'regions.tsv',dict(id='A1',sample='A'),root)
                result=rows(root/'assembly_evidence.tsv')[0]
                self.assertEqual(int(result['native_records']),len(matched))
                self.assertAlmostEqual(float(result['best_record_matching_fraction']),max(matched)/len(query))

if __name__=='__main__':unittest.main()
