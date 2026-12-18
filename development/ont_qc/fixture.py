"""Generate deterministic synthetic FASTQs for the read-only workflow smoke test."""
import gzip
import random
from pathlib import Path

rng = random.Random(23)
root = Path('inputs')
root.mkdir(exist_ok=True)
dna = "ACGT"
genome = "".join(rng.choices(dna, k=300000))
alt = "".join(rng.choice(dna) if rng.random()<.015 else x for x in genome)
rev = str.maketrans(dna, "TGCA")
with gzip.open(root/'R1.fastq.gz', 'wt') as a, gzip.open(root/'R2.fastq.gz','wt') as b:
    for i in range(60000):
        start = rng.randrange(len(genome)-380)
        frag = rng.choice([genome,alt])[start:start+380]
        for out,r,segment in ((a,1,frag[:150]),(b,2,frag[-150:].translate(rev)[::-1])):
            seq = "".join(rng.choice(dna) if rng.random()<.003 else x for x in segment)
            out.write(f"@f{i}/{r}\n{seq}\n+\n{'I'*150}\n")

for file in ('one','two'):
    for run in (1,2):
        with gzip.open(root/f'{file}.fq.gz', 'wt' if run==1 else 'at') as handle:
            for j in range(1000):
                n = min(200000, int(rng.lognormvariate(8.9,1.15)))
                start = rng.randrange(len(genome)-n)
                seq = genome[start:start+n]
                q = rng.randint(6,28)
                handle.write(f"@{file}_{run}_{j} runid=run{run} flow_cell_id=test sample_id={file} basecall_model_version_id=test_v1\n{seq}\n+\n{chr(33+q)*n}\n")
head = 'sample_id,taxid,ploidy,ont_fastq,sr_r1,sr_r2,haploid_genome_size\n'
one = 'one,1,2,one.fq.gz,R1.fastq.gz,R2.fastq.gz,auto\n'
two = 'two,2,2,two.fq.gz,,,auto\n'
(root/'mixed.csv').write_text(head+one+two)
(root/'ont.csv').write_text(head+two)
(root/'paired.csv').write_text(head+one)
(root/'bad.csv').write_text(head+one.replace('R2.fastq.gz',''))
(root/'both.csv').write_text('sample_id,ont_fastq,hifi_bam\nbad,one.fq.gz,reads.bam\n')
