"""Check published read reports against summaries, thresholds, source counts and trace."""
import argparse
import csv
import json
import math
from pathlib import Path
import re


def read(path, delimiter="\t"):
    with path.open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def validate(root, sheet):
    base = root / "qc/ont"
    expected = {row["sample_id"]:row for row in read(sheet, ",")}
    combined = read(base/"read_qc.tsv")
    check(len(combined)==len(expected) and {x["sample"] for x in combined}==set(expected), "Sample membership")
    trace = read(root/"pipeline/pipeline_trace.txt")
    check(trace and all(r["status"] in ("CACHED","COMPLETED") for r in trace), "Trace incomplete or failed")
    check(sum("ONT_SCAN (" in r["name"] for r in trace)==len(expected), "Unexpected scan count")
    for doc in [base/"read_qc.md", *(base/s/"report/read_qc.md" for s in expected)]:
        for name in re.findall(r"\]\(([^)]+)\)",doc.read_text(encoding="utf8")):
            obj = doc.parent/name
            check(obj.is_dir() or (obj.is_file() and obj.stat().st_size),f"Missing {obj}")
    for row in combined:
        sample = row["sample"]
        folder = base/sample/"report"
        check([row]==read(folder/"summary.tsv"), f"{sample} summary disagreement")
        detail = json.loads((folder/"report.json").read_text())
        tools = {r["tool"] for r in read(folder/"plot_versions.tsv")}
        check({"R", "ggplot2", "patchwork"} <= tools, "Missing R plotting provenance")
        for stem in ("reads", "thresholds"):
            for ext, magic in (("png", b"\x89PNG"), ("pdf", b"%PDF")):
                with (folder/f"{stem}.{ext}").open("rb") as f:
                    check(f.read(4)==magic, f"Invalid {stem}.{ext}")
        bins = read(folder/"plot_bins.tsv")
        for field in ("reads", "bases"):
            check(sum(int(b[field]) for b in bins)==int(row[field]), f"Plot {field} mismatch")
        if detail["scan"]["sample_reads"]:
            check(len(read(folder/"sample_metrics.tsv"))==detail["scan"]["sample_reads"],
                  "Interactive sample size mismatch")
            check("plotly" in tools and "plotly" in (folder/"sample.html").read_text(encoding="utf8"),
                  "Missing interactive sample plot")
        check(detail["info"]["shotgun"]==bool(expected[sample].get("sr_r1")), "Wrong shotgun status")
        for key in ["reads","bases"]:
            n = int(row[key])
            check(n>0 and n==sum(int(r[key]) for r in read(folder/"sources.tsv"))==detail["scan"][key],
                  f"{sample} inconsistent {key}")
        check((folder/"read_qc.html").read_text(encoding="utf8").count("data:image/png;base64,")==2,
              "Incomplete standalone report")
        grid = read(folder/"thresholds.tsv")
        by_min = {(int(r["min_bp"]),int(r["min_read_q"])): r for r in grid}
        check(len(grid)==len(by_min)==80 and by_min[0,0]["bases"]==row["bases"],"Missing cutoffs")
        for (length,score),r in by_min.items():
            check(math.isclose(float(r["yield_pct"]),int(r["bases"])*100/int(row["bases"]),abs_tol=.000051),
                  "Yield disagrees with total")
            for key in ("reads","bases"):
                check(all(int(r[key])<=int(v[key]) for (x,y),v in by_min.items() if x<=length and y<=score),
                      f"{sample} non-monotone {key}")
            for d,g in (("depth_min","haploid_max_bp"),("depth_max","haploid_min_bp")):
                if row[g]=="NA":
                    check(r[d]=="NA","Depth without a denominator")
                else:
                    check(math.isclose(float(r[d]),int(r["bases"])/int(row[g]),abs_tol=.000051),"Depth mismatch")
        print(f"{sample}  {int(row['reads']):,} reads  {int(row['bases']):,} bp  N50 {int(row['n50_bp']):,} bp")
        print(row["model_status"]," / ",row["basecall_models"])
        if row["shotgun"]=="True" and "haploid_bp" not in detail["genomescope"]:
            print("WARNING - inspect GenomeScope fit log. No model-based depth available.")
    print(f"PASS - {len(combined)} samples, {len(trace)} tasks, {sum(t['status']=='CACHED' for t in trace)} cached")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--sheet",type=Path,required=True)
    args=p.parse_args()
    validate(args.results,args.sheet)
