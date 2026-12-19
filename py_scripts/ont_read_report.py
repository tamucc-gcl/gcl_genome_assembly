"""Build ONT QC from complete read metrics without rereading the FASTQ."""
import argparse
import base64
import csv
from html import escape
import json
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

LENGTHS = [0, 1000, 5000, 10000, 15000, 20000, 25000, 50000, 75000, 100000]
SCORES = [0, 7, 10, 12, 15, 18, 20, 25]


def table(path, rows):
    with path.open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def parse_model(folder):
    if not folder:
        return {}, "No shotgun reads supplied"
    source = folder if folder.is_file() else folder / "summary.txt"
    if not source.is_file() or (folder.is_dir() and (folder / "exitcode.txt").read_text().strip() != "0"):
        return {}, "No usable GenomeScope fit. Check the fit log"
    text = source.read_text()
    result = {}
    for name, key, unit in [("Genome Haploid Length", "haploid_bp", "bp"),
                            ("Genome Repeat Length", "repeat_bp", "bp"),
                            ("Heterozygous (ab)", "heterozygosity_pct", "%"),
                            ("Read Error Rate", "error_pct", "%")]:
        pair = re.findall(r"[\d,.]+\s*" + unit, next(
            (x for x in text.splitlines() if x.strip().startswith(name)), ""))
        if len(pair) == 2:
            lo, hi = [float(x.replace(",", "").replace(unit, "")) for x in pair]
            if 0 <= lo <= hi:
                result[key] = [int(lo), int(hi)] if unit == "bp" else [lo, hi]
    if not result.get("haploid_bp", [0])[0]:
        return result, "Haploid length unavailable. Inspect the GenomeScope summary"
    return result, "GenomeScope fit reported"


def modelled_kmers(folder):
    """Each GenomeScope percentage has its own k-mer multiplicity range."""
    if not folder:
        return {}
    source = folder if folder.is_file() else folder / "summary.txt"
    if not source.is_file():
        return {}
    return {label: {"percent":float(value), "range":bounds}
            for label,value,bounds in re.findall(
                r"Percent Kmers Modeled \(([^)]+)\)\s*=\s*([\d.]+)%[ \t]*(\[[^\]\n]+\])?",
                source.read_text())}


def boundaries(a, model):
    if a.size:
        parts = re.fullmatch(r"([1-9]\d*)([KMG]?)", a.size.upper())
        if not parts:
            raise ValueError("Expected a positive genome size in bases or with k/m/g suffix")
        bp = int(parts[1]) * {"": 1, "K": 1000, "M": 1000000, "G": 1000000000}[parts[2]]
        return bp, bp, "supplied haploid length"
    lo, hi = model.get("haploid_bp", (0, 0))
    return (lo, hi, "GenomeScope haploid length") if lo else (None, None, "unavailable")


def summarize(bp, scores, lower, upper):
    ordered = np.sort(bp)
    total = int(ordered.sum())
    split = np.searchsorted(ordered.cumsum(), total // 2, side="right")
    stats = dict(reads=len(bp), bases=total, n50_bp=int(ordered[split]),
                 median_bp=float(np.median(ordered)), mean_bp=round(float(bp.mean()), 2),
                 longest_bp=int(ordered[-1]), mean_read_q=round(float(scores.mean()), 3),
                 median_read_q=round(float(np.median(scores)), 3))
    # Applying the cutoffs to a 2-D histogram avoids rescanning each read 80 times.
    # Round only floating point noise at exact integer Phred thresholds.
    idx = np.searchsorted(LENGTHS, bp, side="right") - 1
    idy = np.searchsorted(SCORES, np.round(scores, 10), side="right") - 1
    shape = (len(LENGTHS), len(SCORES))
    counts = np.zeros(shape, dtype=np.int64)
    bases = np.zeros_like(counts)
    np.add.at(counts, (idx, idy), 1)
    np.add.at(bases, (idx, idy), bp.astype(np.int64))

    def cumulative(x):
        return x[::-1, ::-1].cumsum(0).cumsum(1)[::-1, ::-1]

    counts, bases = cumulative(counts), cumulative(bases)
    rows = []
    for i, length in enumerate(LENGTHS):
        for j, q in enumerate(SCORES):
            value = int(bases[i, j])
            rows.append(dict(min_bp=length, min_read_q=q, reads=int(counts[i, j]), bases=value,
                             yield_pct=round(100*value/total, 4),
                             depth_min=round(value/upper, 4) if upper else "NA",
                             depth_max=round(value/lower, 4) if lower else "NA"))
    if rows[0]["reads"] != len(bp) or rows[0]["bases"] != total:
        raise ValueError("Read count or yield did not reconcile")
    return stats, rows


def plot_inputs(out, scan, bp, q, sample_count):
    """Export complete bins and the chosen reservoir's scores without copying sequences."""
    edges = np.geomspace(max(1, bp.min()*.96), max(10, bp.max()*1.06), 85)
    max_q = max(31, int(np.ceil(q.max())) + 1)
    width = max_q * 2
    # Accumulate in chunks so plotting memory is independent of the dataset size.
    counts = np.zeros((len(edges)-1, width), dtype=np.int64)
    bases = np.zeros_like(counts)
    for offset in range(0, len(bp), 500000):
        part = slice(offset, offset+500000)
        ix = np.searchsorted(edges, bp[part], side="right")-1
        iy = np.floor(np.round(q[part], 10)*2).astype(int)
        np.add.at(counts, (ix, iy), 1)
        np.add.at(bases, (ix, iy), bp[part].astype(np.int64))
    if counts.sum() != len(bp) or bases.sum() != bp.sum():
        raise ValueError("Binned counts disagree with complete scan")
    table(out/"plot_bins.tsv", [
        dict(length_min=edges[i], length_max=edges[i+1], q_min=j/2,
             reads=counts[i,j], bases=bases[i,j])
        for i,j in np.ndindex(counts.shape)])
    if sample_count:
        # The retained reservoir uses 1-based input positions as anonymous IDs.
        indices = []
        with (scan/"sample.fastq").open("rb") as handle:
            for line in handle:
                match = re.fullmatch(rb"@read_(\d+)\s*", line)
                if not match or not all(handle.readline() for _ in range(3)):
                    raise ValueError("Invalid reservoir record")
                indices.append(int(match[1])-1)
        if (len(set(indices)) != sample_count or len(indices) != sample_count
                or min(indices) < 0 or max(indices) >= len(bp)):
            raise ValueError("Sample indices disagree with scan")
        table(out/"sample_metrics.tsv", [dict(length_bp=bp[i], read_q=q[i]) for i in indices])


def browser_report(out, info, model, rows, sources, depth, fastp):
    """Self-contained read summary, including the full-data plots, for offline review."""
    def image(stem):
        return "data:image/png;base64,"+base64.b64encode((out/(stem+".png")).read_bytes()).decode()

    def cells(*values):
        return "<tr>"+"".join(f"<td>{escape(str(v))}</td>" for v in values)+"</tr>"

    name = escape(info["sample"])
    source = escape(info["size_source"])
    limits = []
    for r in rows:
        if (not r["min_bp"] and r["min_read_q"] in (0,10,15,20)) or (
                not r["min_read_q"] and r["min_bp"] in (10000,25000,50000,100000)):
            rule = f"≥ {r['min_bp']//1000} kb" if r["min_bp"] else (
                f"≥ Q{r['min_read_q']}" if r["min_read_q"] else "All reads")
            limits.append(cells(rule, f"{r['reads']:,}", f"{r['bases']/1e9:,.3f}",
                                f"{r['yield_pct']:.1f}%", "—" if r["depth_min"]=="NA" else f"{r['depth_min']:.1f}×"))
    detail = ""
    if fastp:
        detail = "<h2>Shotgun evidence</h2><p>" + escape(info["model_status"]) + ".</p>"
        detail += "<table><tr><th>Illumina reads</th><th>Reads</th><th>Bases</th><th>Q30 bases</th></tr>"
        for key,label in (("before_filtering","Raw"),("after_filtering","After fastp")):
            f = fastp[key]
            detail += cells(label,f"{f['total_reads']:,}",f"{f['total_bases']:,}",f"{100*f['q30_rate']:.1f}%")
        detail += "</table>"
    elif info["shotgun"]:
        detail = "<h2>Shotgun evidence</h2><p>" + escape(info["model_status"]) + ".</p>"
    if model:
        detail += "<table><tr><th>GenomeScope</th><th>Minimum</th><th>Maximum</th></tr>"
        for field,(left,right) in model.items():
            detail += cells(field.replace("_"," ").replace("pct","%").capitalize(),f"{left:,}",f"{right:,}")
        detail += "</table>"
    for label, data in info.get("modelled_kmers", {}).items():
        detail += f"<p>{escape(label)} modelled {data['percent']:g}% · multiplicity {escape(data['range'])}</p>"
    header_rows = "".join(cells(r["sample_id"],r["flow_cell_id"],r["basecall_model_version_id"],
                                f"{int(r['reads']):,}",f"{int(r['bases'])/1e9:.3f}") for r in sources[:50])
    grid = ("Nominal depth uses total bases divided by the upper haploid size estimate or supplied size. "
            "It includes organelle reads and does not measure aligned nuclear depth."
            if info["depth_min"]!="NA" else "No usable genome size. Cells show the percentage of bases retained.")
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{name} · ONT read quality</title><style>
body{{background:#f1f5f6;color:#183246;margin:auto;max-width:1040px;font:16px/1.55 system-ui,sans-serif}}
main{{padding:4%;background:white}} h1,h2{{line-height:1.2}}h2{{margin-top:2em}}small{{font-weight:700;color:#056960;letter-spacing:.08em}}
img,table{{width:100%;margin:1em 0}}table{{border-collapse:collapse;font-size:.91em;overflow-wrap:anywhere}}
td,th{{text-align:right;padding:.45em;border-bottom:1px solid #cbdade;font-variant-numeric:tabular-nums}}
td:first-child,th:first-child{{text-align:left}}th{{background:#edf6f6}} .stats{{padding:1em;background:#153848;color:white;border-radius:6px}}
</style><main><small>OXFORD NANOPORE · READ QUALITY</small><h1>{name}</h1>
<div class="stats">{info['reads']:,} reads · {info['bases']/1e9:,.2f} Gb · N50 {info['n50_bp']:,} bp ·
Median Q{info['median_read_q']:.1f} · Nominal depth {depth}</div>
<p>All reads contribute to the plots. Read quality is calculated from the mean base error probability
across each complete read.</p><img src="{image('reads')}" alt="Read length, quality, density and yield">
<h2>How much sequence would remain?</h2><p>These are input reads before any assembler filtering.
Each table row considers one cutoff. The grid combines two cutoffs. {grid} Genome size source — {source}.</p>
<table><tr><th>Cutoff</th><th>Reads</th><th>Gb</th><th>Yield</th><th>Depth</th></tr>{''.join(limits)}</table>
<img src="{image('thresholds')}" alt="Yield after applying both thresholds">{detail}
<h2>Sequencing headers</h2><p>Showing {min(50,len(sources))} of {len(sources)} header combinations.
See sources.tsv for the full list and run IDs. Confirm unexpected sample names or models before assembly.</p>
<table><tr><th>Sample</th><th>Flow cell</th><th>Model</th><th>Reads</th><th>Gb</th></tr>{header_rows}</table>
</main></html>"""
    (out/"read_qc.html").write_text(html, encoding="utf8")


def report(a):
    out = a.out
    out.mkdir(exist_ok=True)
    scan = json.loads((a.scan/"scan.json").read_text())
    name = scan["sample"]
    with np.load(a.scan/"metrics.npz") as metrics:
        bp, q = metrics["bp"], metrics["q"]
    for file in ("sources.tsv", "scan.json", "pigz_version.txt"):
        shutil.copyfile(a.scan/file, out/file)
    with (out/"sources.tsv").open() as f:
        sources = list(csv.DictReader(f, delimiter="\t"))
    model, status = parse_model(a.model)
    lo, hi, source = boundaries(a, model)
    stats, rows = summarize(bp, q, lo, hi)
    for key in ("bases", "reads"):
        if stats[key] != scan[key] or sum(int(r[key]) for r in sources) != scan[key]:
            raise ValueError(f"Header and FASTQ {key} disagree")
    plot_inputs(out, a.scan, bp, q, scan["sample_reads"])
    table(out/"thresholds.tsv", rows)
    models = sorted({s["basecall_model_version_id"] for s in sources})
    info = dict(sample=name, platform="ONT", ploidy=a.ploidy, planned_outputs=a.outputs,
                **stats, haploid_min_bp=lo or "NA", haploid_max_bp=hi or "NA",
                size_source=source, depth_min=rows[0]["depth_min"], depth_max=rows[0]["depth_max"],
                basecall_models=",".join(models), model_status=status, shotgun=bool(a.model))
    for r in rows:
        if r["min_read_q"] == 0 or r["min_bp"] == 0:
            info[f"bases_min_{r['min_bp']}bp_Q{r['min_read_q']}"] = r["bases"]
    fits = modelled_kmers(a.model) if model else {}
    report_json = dict(info=info, genomescope=model, modelled_kmers=fits, scan=scan)
    depth = f"{stats['bases']/hi:.1f}–{stats['bases']/lo:.1f}×" if hi and hi!=lo else (
        f"{stats['bases']/hi:.1f}×" if hi else "Unavailable")
    lines = [f"# {name} · Oxford Nanopore reads", "",
             f"**{stats['bases']/1e9:,.2f} Gb** from **{len(bp):,} reads** · N50 **{stats['n50_bp']:,} bp** · nominal depth **{depth}**", "",
             "| Mean length | Median length | Longest read | Mean read Q | Median read Q |",
             "|---:|---:|---:|---:|---:|",
             f"| {bp.mean():,.0f} bp | {np.median(bp):,.0f} bp | {bp.max():,} bp | {q.mean():.2f} | {np.median(q):.2f} |", "",
             "![Read length, quality, joint density and cumulative yield](reads.png)", "",
             "## Yield at possible cutoffs", ""]
    if hi:
        lines += [f"Depth uses total qualifying bases divided by the {source}. "
                  f"The grid uses {hi:,} bp, the upper size estimate when a range is available. "
                  "Nominal depth includes all sequenced bases and can exceed aligned nuclear depth.", ""]
    else:
        lines += ["Genome size unavailable. The grid shows the percentage of input bases retained.", ""]
    lines += ["Each cell applies both minimums. These totals describe the input before any assembler filtering.",
              "", "![Yield by length and quality threshold](thresholds.png)", "",
              "[All cutoffs, read counts and bases](thresholds.tsv) · [Sample statistics](summary.tsv)", "",
              "## Read provenance", "", "[Counts and yield by header combination](sources.tsv)", ""]
    for key in ("sample_id", "basecall_model_version_id", "runid", "flow_cell_id"):
        vals = sorted({s[key] for s in sources})
        display = ", ".join(v.replace("\x60", "") for v in vals[:6])
        lines.append(f"- {key} ({len(vals)}) — {display}" + (" …" if len(vals)>6 else ""))
    if len(models)>1 or "unknown" in models or len({s["sample_id"] for s in sources})>1:
        lines += ["", "**Check metadata before assembly.** Multiple sample labels or mixed or missing model labels were found."]
    lines += ["", "Read Q is −10 log₁₀ of the mean base error probability across the whole read. "
              "The summary averages these per-read scores equally. Header labels do not certify read quality or sample identity."]
    if scan["sample_reads"]:
        lines += ["", f"[Interactive length and quality plot](sample.html) uses a uniform sample of "
                   f"{scan['sample_reads']:,} reads (seed {scan['sampling_seed']}). The plots above use all reads."]
    if a.fastp:
        fastp = json.loads(a.fastp.read_text())["summary"]
        report_json["fastp"] = fastp
        lines += ["", "## Paired shotgun reads", "",
                  "| Stage | Reads (both mates) | Bases | Q30 bases |", "|---|---:|---:|---:|"]
        for stage in ("before_filtering", "after_filtering"):
            s = fastp[stage]
            lines.append(f"| {stage.replace('_',' ').capitalize()} | {s['total_reads']:,} | {s['total_bases']:,} | {100*s['q30_rate']:.1f}% |")
        lines += ["", "[Raw MultiQC](../../../shortread/raw/multiqc_report.html) · "
                  "[Trimmed MultiQC](../../../shortread/trimmed/multiqc_report.html) · "
                  f"[fastp](../../../../fastq/shortread/trimmed/{name}_fastp.html)", ""]
    if a.model:
        stage = "trimmed" if a.fastp else "raw"
        source = f"{name}.summary.txt" if a.model.is_file() else f"{name}/model/"
        lines += ["", f"### GenomeScope · {stage} shotgun reads, k = {a.k}, ploidy = {a.ploidy}", "",
                  f"{status}. [Model results](../../../../est_genome_size/{source})", ""]
        for key, (left,right) in model.items():
            lines.append(f"- {key.replace('_',' ').replace('pct','%').capitalize()} — {left:,} to {right:,}")
        for label, data in fits.items():
            lines.append(f"- {label} modelled — {data['percent']:g}% at multiplicity {data['range']}")
        if not model:
            lines += ["", "**Check the fit log before making coverage decisions.**"]
    table(out/"summary.tsv", [info])
    subprocess.run(["Rscript", "--vanilla", str(a.plot_script), str(out)], check=True)
    lines.extend(["", "[Read profiles (PDF)](reads.pdf) · [Threshold grid (PDF)](thresholds.pdf)"])
    browser_report(out, dict(info, modelled_kmers=fits), model, rows, sources, depth, report_json.get("fastp"))
    (out/"report.json").write_text(json.dumps(report_json, indent=2)+"\n")
    (out/"read_qc.md").write_text("\n".join(lines)+"\n", encoding="utf8")


def overview(a):
    records = sorted((json.loads((d/"report.json").read_text())["info"] for d in a.overview),
                     key=lambda x: x["sample"])
    if len(records)!=a.expected or len({r["sample"] for r in records})!=a.expected:
        raise ValueError("Incomplete or duplicate ONT reports")
    table(a.out/"read_qc.tsv", records)
    lines = ["# Long-read quality", "", "[All measurements](read_qc.tsv)", "",
             "| Sample | ONT reads | Gb | N50 (kb) | Median Q | Shotgun reads | Nominal depth¹ |",
             "|---|---:|---:|---:|---:|---|---:|"]
    for r in records:
        name = r["sample"]
        depth = "Unavailable" if r["depth_min"]=="NA" else f"{r['depth_min']:.1f}×"
        lines.append(f"| [{name}]({name}/report/read_qc.md) | {r['reads']:,} | {r['bases']/1e9:.2f} | "
                     f"{r['n50_bp']/1000:.1f} | {r['median_read_q']:.1f} | {'Yes' if r['shotgun'] else 'No'} | {depth} |")
    lines += ["","¹ Total ONT yield divided by the upper haploid size estimate or supplied genome size. "
              "Open a sample to review read provenance, the model fit and possible length and quality cutoffs."]
    (a.out/"read_qc.md").write_text("\n".join(lines)+"\n", encoding="utf8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--scan", type=Path)
    mode.add_argument("--overview", type=Path, nargs="+")
    p.add_argument("--expected", type=int)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--model", type=Path)
    p.add_argument("--fastp", type=Path)
    p.add_argument("--ploidy", type=int)
    p.add_argument("--outputs", type=int)
    p.add_argument("--size")
    p.add_argument("--k", type=int)
    p.add_argument("--plot-script", type=Path, default=Path(__file__).resolve().parent.parent/"r_scripts/ont_read_qc.R")
    args = p.parse_args()
    (overview if args.overview else report)(args)
