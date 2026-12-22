"""Check synthetic cross-platform runs or a phased ONT final-only run with shotgun QC."""
import argparse
import csv
import math
import re
from pathlib import Path

def check(ok, label):
    if not ok:
        raise ValueError(label)

def table(path, delimiter='\t'):
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter=delimiter))

def command(work, row):
    key = row["hash"]
    check(re.fullmatch(r'[a-f0-9]{2}/[a-f0-9]{6,}', key), "Invalid trace hash")
    matches = list(work.glob(key + "*/.command.sh"))
    check(len(matches) == 1, f"Expected a single command file for {key}")
    return matches[0].read_text()

def verify(run, phased):
    root = run / "results"
    trace = table(root/"pipeline/pipeline_trace.txt")
    check(trace and all(x["status"] in ("COMPLETED", "CACHED") for x in trace), "Missing or failed tasks")
    def tasks(name):
        return [x for x in trace if x["name"].split(" (")[0].split(":")[-1] == name]
    if phased:
        sheet = table(run/"samples.csv", ",")
        check(len(sheet)==1 and sheet[0]["n_hap"]=="2" and sheet[0]["ont_fastq"] and
              sheet[0]["sr_r1"] and sheet[0]["sr_r2"], "Expected one phased ONT sample with shotgun reads")
        sample = sheet[0]["sample_id"]
        cases = [(sample, True, 2)]
    else:
        cases = [("HiFiDefault", False, 1), ("HiFiPair", False, 2), ("OntPair", True, 2)]
    hifi = sum(not ont for _,ont,_ in cases)
    check(len(tasks("BAM_TO_FASTQ")) == len(tasks("HIFIASM")) == hifi, "HiFi route count")
    check(len(tasks("HIFIASM_ONT")) == 1, "ONT route count")
    check(len(tasks("ESTIMATE_GENOME_SIZE")) == (1 if phased else 2), "GenomeScope task count")
    asm = root/"assembly/contig/hifiasm"
    expected = {}
    for sid, ont, count in cases:
        log = (asm/f"{sid}.hifiasm.log").read_text()
        lines = [line.split("CMD: ",1)[1].split() for line in log.splitlines() if "CMD: hifiasm " in line]
        check(len(lines)==1, f"{sid} missing hifiasm command")
        cmd = lines[0]
        check(("--ont" in cmd)==ont and ("--primary" in cmd)==(count==1)
              and not {"--h1","--h2"}.intersection(cmd), f"{sid} wrong hifiasm mode")
        labels = ["primary"] if count==1 else ["hap1","hap2"]
        for ext in ("fasta","gfa"):
            wanted = {f"{sid}.{label}.p_ctg.{ext}" for label in labels}
            published = {f"{sid}.{tag}.p_ctg.{ext}" for tag in ("primary","hap1","hap2")}
            # HiFi retains additional raw bp.hapN graphs.
            check(all((asm/n).stat().st_size for n in wanted), f"{sid} empty {ext}")
            check({name for name in published if (asm/name).is_file()}==wanted, f"{sid} unexpected {ext}")
        for label in labels:
            expected[f"{sid}_{label}"] = "map-ont" if ont else "map-hifi"
        print(sid, "ONT" if ont else "HiFi", *labels)
    mappings = tasks("MAPPING_QC")
    check(len(mappings)==len(expected), "Unexpected mapping task count")
    for rec in mappings:
        key = rec["name"].split(" (")[-1].rstrip(")")
        check(key in expected and "-ax "+expected[key] in command(run/"work",rec), f"Wrong mapping for {key}")
    check({x["name"].split(" (")[-1].rstrip(")") for x in mappings}==set(expected), "Mapping IDs")
    if not phased:
        purges = tasks("PURGE_DUPS")
        selected = {"HiFiDefault_primary", "OntPair_hap1", "OntPair_hap2"}
        check(len(purges)==len(selected) and
              {r["name"].split(" (")[-1].rstrip(")") for r in purges}==selected, "Purge task routing")
        for key in selected:
            folder = root/"assembly/contig/purge_dups"
            summary, = table(folder/f"{key}.purge_summary.tsv")
            check(summary["assembly"]==key and summary["preset"]==expected[key], "Purge assembly and preset")
            check(int(summary["input_bp"]) - int(summary["retained_bp"]) == int(summary["net_removed_bp"]),
                  "Purged length accounting")
            for suffix in ("PB.stat", "cutoffs", "purged.fa"):
                check((folder/f"{key}.{suffix}").stat().st_size>0, f"Empty {key}.{suffix}")
            for suffix in ("dups.bed", "haplotigs.fa"):
                check((folder/f"{key}.{suffix}").is_file(), f"Missing {key}.{suffix}")
        print("PASS optional ONT and HiFi purge routing, evidence and lengths")
        raw = (root/"depth.tsv").read_text().splitlines()
        depth = dict(x.split("\t") for x in raw)
        check(len(raw)==len(expected) and set(depth)==set(expected) and
              all(math.isfinite(float(x)) and float(x)>0 for x in depth.values()), "Missing synthetic depth")
        print("PASS synthetic assembly, k-mer routing and mapped read support")
        return

    final = root/"assembly/final"
    check({p.stem for p in final.glob("*.fasta")}==set(expected), "Unexpected final FASTA membership")
    check(len(tasks("MERQURY"))==1 and len(tasks("BUILD_MERYL_DB"))==1, "Missing shared k-mer QC")
    qc = table(root/"qc/assembly/assembly_qc_metrics.csv", ",")
    for stage in ("contig","final"):
        records = table(root/f"assembly/{stage}/decontam/report/cohort_summary.tsv")
        check(len(records)==2 and {r["assembly"] for r in records}==set(expected) and
              all(r["fcs_status"]==r["adaptor_status"]=="completed" for r in records), f"{stage} screens")
    report = (root/"assembly_report.md").read_text()
    for key in expected:
        hp = key.rsplit("_",1)[1]
        fa = final/f"{key}.fasta"
        check(fa.stat().st_size and fa.name in report, f"Missing published {key}")
        lengths = {x["new_name"]:int(x["length"]) for x in table(final/f"{key}.name_map.tsv")}
        with (final/f"{key}.fasta.fai").open() as f:
            index = {a:int(b) for a,b,*rest in csv.reader(f, delimiter="\t")}
        check(lengths and lengths==index, f"{key} name map vs index")
        for analysis, metric in [("mapped_reads","coverage"),("quast","N50"),("busco","complete"),
                                 ("merqury","qv"),("merqury","kmer_completeness")]:
            vals = [x[hp] for x in qc if (x["sample_id"],x["stage"],x["analysis"],x["metric"])==
                    (sample,"final",analysis,metric)]
            check(len(vals)==1 and math.isfinite(float(vals[0])),f"{key} {analysis} {metric} {vals}")
        print(key, len(index), "sequences", sum(index.values()), "bp")
    print("PASS phased ONT assembly and final QC")

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["synthetic","phased"])
    p.add_argument("--run",type=Path,default=Path.cwd())
    a = p.parse_args()
    verify(a.run,a.mode=="phased")
