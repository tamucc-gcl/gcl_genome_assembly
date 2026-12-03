# Component-to-chromosome assessment pilot

Built 2026-12-02; [full-size native acceptance](../planning_docs/component-chromosome-01-assessment.md)
passed 2026-12-03 (controller 1581099). The consumer is integrated into ordinary
enabled, non-validate-only pangenome QC. It is independent of growth/ordination
controls and runs once per species graph. Combined production publication/resume
acceptance remains pending; no new production run has been launched here.
It does not rebuild assemblies, modify the accepted OG, or add error calls.

## Evidence and counting policy

1. Verify the original OG SHA-256 against one accepted CLIP provenance record and
   its taxid. Export native GFA using ODGI 0.9.4. Separate unchanged topology from
   original P records. Reconcile nodes, edges, graph bp, paths and steps against
   the accepted ODGI YAML.
2. Build a temporary pathless topology OG and run native `odgi explode` on all
   weak components. Do not select only large components, optimize node IDs,
   remove pathless components or infer connectivity from chromosome names.
3. Reconcile all component node counts with the accepted native inventory, and
   account for every original node, edge and graph bp. Preserve original node IDs
   in compressed inclusive membership ranges. Component labels are ordered by
   minimum original node ID; their names have no chromosome meaning.
4. Assign all original path steps to those components. Retain contiguous segments
   in 0-based half-open **CLIP-path coordinates**, plus path/component traversal
   totals and audited assembly/individual identity. Repeated visits contribute
   repeatedly to traversal bp. Segments are not original FASTA-coordinate intervals.
5. Reuse the existing source-name/region policy: `chrN_part` becomes `chrN`,
   composites stay composite and other labels are unplaced. The matrix counts
   distinct node bp visited by each label across the cohort, deduplicating repeated
   visits and assemblies within that label. Different labels can share nodes, so
   cells are not an additive partition of component size.

The main figure combines actual component sizes with a matrix showing the fraction
of each label's distinct bp found in each component. Nonzero cells print Mb;
small amounts use significant digits rather than rounding to zero. The PNG shows
at most 40 largest components and 20 ordinary labels, explicitly stating its scope.
Paginated PDFs and TSVs retain all components/ordinary labels; composite labels
get a separate paginated PDF. These are display limits, not analysis filters.
Unvisited/pathless graph bp remain explicit in the component table.

Multiple ordinary chromosome labels in a component and a path spanning components
are descriptive observations. They do not by themselves establish a graph error,
chromosome fusion or assembly misjoin. Input path labels do not independently
validate homology.

## Native tool precautions and validation

Pinned ODGI 0.9.4's direct `explode` call on a small graph with a disconnected
walk terminated with SIGSEGV during testing. Separating original paths from
topology before native decomposition handles this case without changing edges
or discarding those path steps. Pinned `explode` also prepends `./` to its output
prefix; the workflow uses a relative prefix and checks that files were produced.
Neither behavior is patched in vendor code.

Seven known-answer tests cover shared chromosome labels, reverse/repeated node
visits, a path crossing components and returning, pathless nodes, more than 64
labels, unknown/duplicate nodes, dense/sparse original IDs and incorrect accepted
export counts. The real three-task Nextflow test
uses native ODGI and pinned R rendering, checks original graph identity, component
counts and bp, deduplicated matrix values, exact path segments and report links.
All three tasks cache on resume. Six launcher checks, including Slurm copied-job
execution, pass. Native rendered figures are inspected separately from successful
process completion.

## Resources and retained files

| New task | CPUs | Requested memory | Time limit |
| --- | ---: | ---: | ---: |
| Original export and native topology decomposition | 2 | 256 GB | 12 h |
| Path/node attribution and matrix | 1 | 24 GB | 8 h |
| R report/figures | 1 | 4 GB | 1 h |

The full-size pilot took 53m55s/183.7 GB for native extraction, 9m01s/7.2 GB
for attribution, and 4.6s/156.2 MB for plotting. Native memory was increased from
192 to 256 GB to provide headroom. These observations describe this accepted graph,
not a guaranteed runtime or maximum for other cohorts.
The native task checks for temporary free space of at least three original OG
file sizes. Original OG/large native GFA loading remains the main expected cost;
this is three tasks for the whole cohort, not jobs per assembly/chromosome.
Sorted sparse lookup is supported; bounded dense lookup is used only when it fits
the documented implementation memory cap. All labels remain in the evidence.

Dependencies are pinned: ODGI 0.9.4, Python 3.11, PyYAML 6.0.2, numpy 1.26.4;
R 4.3.3, ggplot2 3.5.2, readr 2.1.5, jsonlite 2.0.0 and patchwork 1.3.0.
No packages are installed dynamically by a processing task. Evidence and the R
renderer are separate inputs; plot-only revisions do not change native extraction.

Original-path exports, temporary graphs and component GFAs stay in Nextflow work.
Published evidence includes summaries, full matrix, path membership/segments,
compressed original-node membership ranges, scope, accepted identity and versions.
The review archive includes those published products, input fingerprints and log.

## Run on CREST

Sync the pipeline changes, then submit from the project root:

```bash
mkdir -p comparisons/component-chromosome-01

sbatch --parsable --partition=normal --job-name=graph_components \
    --time=2-00:00:00 --nodes=1 --cpus-per-task=1 \
    --output=comparisons/component-chromosome-01/slurm-%j.out \
    gcl_genome_assembly/scripts/comparisons/run_component_chromosome_qc.sh \
    "$PWD/genome_assembly" \
    "$PWD/comparisons/graph-qc-reporting-01/results" \
    373251 "$PWD/comparisons/component-chromosome-01"
```

The supplied accepted-QC directory must contain the YAML/provenance for this exact
OG. A SHA mismatch fails before decomposition. Repeating the submission uses the
isolated pilot's normal `-resume`; do not overlap controllers in its launch directory.

Read `comparisons/component-chromosome-01/results/pangenome/373251/qc/components/component_report.md`.
Return `comparisons/component-chromosome-01.review.tar.gz` and `slurm-<jobid>.out`.
All three tasks are new on the first pilot run. No assembly, graph construction,
Gretl/Panacus or read mapping is rerun. First production use also schedules the
three consumer tasks; the standalone pilot cache is not automatically imported
across workflow namespaces/launch directories. Production report/publication
acceptance can be combined with the next accepted mapper work rather than
launching another full-cohort run just for presentation.

Native method: [ODGI explode](https://odgi.readthedocs.io/en/stable/rst/commands/odgi_explode.html),
[pinned source](https://github.com/pangenome/odgi/blob/5e58a324/src/subcommand/explode_main.cpp).
