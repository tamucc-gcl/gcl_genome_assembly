"""Deterministic diploid long reads for testing routing and output counts only."""
import gzip
import random
import subprocess
import shutil
from pathlib import Path

rng = random.Random(8467)
root = Path("reads")
root.mkdir()
bases = "ACGT"
a = "".join(rng.choices(bases, k=500000))
b = "".join(rng.choice(bases.replace(x, "")) if rng.random() < .014 else x for x in a)
complement = str.maketrans(bases, "TGCA")
with open("reads.sam", "w") as sam, gzip.open(root/"ont.fastq.gz", "wt") as fq:
    sam.write("@HD\tVN:1.6\tSO:unknown\n")
    for i in range(2000):
        length = rng.randint(12500, 19500)
        start = rng.randrange(len(a) - length)
        s = list((a, b)[i % 2][start:start + length])
        for j in rng.sample(range(length), length // 1000):
            s[j] = rng.choice(bases.replace(s[j], ""))
        seq = "".join(s)
        if rng.random() < .5:
            seq = seq.translate(complement)[::-1]
        quality = "?" * length
        sam.write(f"read{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{quality}\n")
        fq.write(f"@read{i}\n{seq}\n+\n{quality}\n")
subprocess.run(["samtools", "view", "-b", "-o", root/"reads.bam", "reads.sam"], check=True)
shutil.copyfile(root/"reads.bam", root/"paired.bam")
shutil.copyfile(root/"ont.fastq.gz", root/"default.fastq.gz")
(root/"samples.csv").write_text(
    "sample_id,taxid,ploidy,hifi_bam,ont_fastq,n_hap,dedup\n"
    "HiFiDefault,1,2,reads.bam,,,purge_dups\n"
    "HiFiPair,1,2,paired.bam,,2,none\n"
    "OntPair,1,2,,ont.fastq.gz,2,purge_dups\n")
# Parser checks only. No Hi-C mapping or scaffolding is performed here.
for m in (1, 2):
    with gzip.open(root/f"R{m}.fq.gz", "wt") as h:
        h.write(f"@pair/{m}\nACGT\n+\nIIII\n")
    shutil.copyfile(root/f"R{m}.fq.gz", root/f"H{m}.fq.gz")
(root/"defaults.csv").write_text(
    "sample_id,taxid,ploidy,hifi_bam,ont_fastq,hic_r1,hic_r2\n"
    "HiFiHiC,1,2,reads.bam,,R1.fq.gz,R2.fq.gz\n"
    "OntHiC,1,2,,ont.fastq.gz,H1.fq.gz,H2.fq.gz\n"
    "OntDefault,1,2,,default.fastq.gz,,\n")
