# FCS contamination screening and optional BlobTools evidence

## Standard production route

`--run_decon_contigs true` (default) enables both FCS-adaptor and FCS-GX. They
share the FCS stage control; there is no separate adaptor enable switch.
`--run_decon_contigs false` disables this standard route, including the final
screen. The older optional intermediate scaffold screen remains available through
`--run_decon_scaffolds true` and also includes both tools.

The contig-stage order is:

1. FCS-adaptor screens the stage input with explicit `--euk` or `--prok` mode.
2. The FCS GX `clean-genome` executable applies the adaptor report. This handles
   terminal trimming, internal splitting and sequence exclusion, including internal
   adaptors not removed by FCS-adaptor's own convenience FASTA.
3. FCS-GX screens the adaptor-cleaned FASTA against the configured GX database.
4. GX cleaning applies its contamination action report as before.
5. GC/read-depth plots use every contig in the exact GX input, including sequences
   subsequently removed by GX. This keeps classification and coordinates consistent.

The adaptor image lacks a shell. Nextflow runs a **host Python task**, which invokes
Singularity/Apptainer (or Docker) with `/app/fcs/bin/av_screen_x` directly. Nextflow's
own container wrapping is disabled for this task, so it never asks the image to
run `/bin/bash`. The host runtime must be available on PATH; its native image cache
is used. A local SIF path can also be supplied through `fcs_adaptor_container`.
The launcher does not guess a cleaned output filename or use shared temporary
filenames. `decon_container_engine` selects the host runtime (`singularity` by
default; `apptainer` and `docker` are supported). `decon_fcsadaptor_mode` is
`euk` by default; use `prok` for prokaryotes. The adaptor image defaults to
`docker://ncbi/fcs-adaptor:0.5.5`; `fcs_gx_container` controls the GX image. Set an
audited local SIF or immutable image reference as needed for the deployment.

## Final screen placement

The second FCS pass is on the **exact finalized FASTA**, after gap filling,
telomere extension and final naming/reorientation. It finishes before finalized
assemblies are released to final QC and downstream consumers. It runs both
adaptor and GX screens. `--run_decon_final false` disables this additional audit
while retaining the contig FCS route.

The final pass is an audit: it does not automatically trim, split, mask or rename
finalized sequences. That would invalidate coordinate maps, alignments, indexes
and naming evidence. Final adaptor or GX cleaning recommendations are displayed
as **REVIEW / CLEANUP REQUIRED**. A successful task exit is not a clean bill of
health. Resolve findings in a tracked matching coordinate frame, regenerate the
necessary downstream products, and screen the resulting final assembly again.

The final plot reuses final QC coverage when QC is enabled. If QC is disabled,
the FCS diagnostics branch computes the coverage needed for its plot itself.
Contig FCS diagnostics map reads to the pre-GX-cleanup frame; post-FCS BlobTools
read evidence, when enabled, uses a separate matching post-cleanup frame.

## Reports and publication

FCS outputs stay together, with assembly identifiers in their filenames:

- `assembly/contig/decontam/fcs/`: adaptor reports, cleaning logs, GX reports and FCS plot evidence.
- `assembly/contig/decontam/contamination_report.md`: all contig assemblies in one report.
- `assembly/final/decontam/fcs/` and `assembly/final/decontam/contamination_report.md`: final audit results.
- `assembly/scaffold/decontam/`: corresponding outputs for the optional intermediate screen.
- `assembly/contig/decontam/blobtools/<assembly>/`: separately enabled full-search results.

The combined overview is `overview/decontam/contamination_report.md` when
generated. The main report draws final audit status from the current stage's
`report/cohort_summary.tsv`. A missing expected final screen needs action.
Final recommendations require review. Earlier recommendations are separate
from verified removals. The main assembly report links to the contamination reports. Each combines FCS
and optional BlobTools evidence only when those analyses ran. Disabled analyses
are explicitly identified. Adaptor-input, GX-input and post-FCS coordinates remain
separate. FCS action counts are recommendations, not measurements of bases removed.

The combined GC/coverage figure has one panel per assembly, shared axes and
colours, and one proportional pie per complete record. Pie area represents
record length and wedges represent category base-pair proportions. Small centre
marks keep tiny records visible. It uses **FCS-GX taxonomy results**, not
protein/nucleotide search hits. The seven display categories are primary division,
repeat with expected division reported, low GX coverage with expected division
reported, repeat/low GX coverage with another division reported, other inconclusive
results, taxonomy contaminant/chimeric results, and unreported span. Expected
division is the `asserted-div` in GX metadata; when unavailable, no expected-division
assignment is invented. Repeat/low-coverage results remain inconclusive. Missing
measurements and zero-depth contigs are counted explicitly. No GC, coverage,
contig-length or coding-content threshold selects which contigs receive a screen.

The `report/` directory retains the PNG, PDF, plotting scope, FCS plot evidence,
assembly summaries and separate GX/adaptor action tables. Per-assembly
`*.fcs_metrics.json` files bind plot metrics to FASTA, taxonomy and coverage
checksums. Plotting uses pinned R/ggplot2/scales dependencies; it does not change
screening or cleaning calculations.

The same palette is shared by the GC/coverage pies, mixed-record composition
bars and assembly-specific detail pages. The overview at
`overview/decontam/contamination_report.md` combines current-run stage tables:
one assembly per row, contigs on the left and finalized assemblies on the right.
Bars partition the full span of records previously labeled mixed, including
explicit unreported intervals. They do not use aligned bp as their denominator.
Every stage report links to assembly detail pages with GC/coverage pies, the 30
longest mixed records (ties by identifier), complete tables, and independent GX
alignment/masking summaries. Masking tracks may overlap and must not be summed.
Coordinates, raw results and all records remain in the tables regardless of the
display cap. Non-overlapping segments and complete base-pair partitions are
checked before plotting. No new biological threshold or removal rule is added.

## Optional full BlobTools workflow

Use `--run_contamination_evidence true` to opt in. The older `--run_blobtools_evidence true` is rejected. The default is off. Enabling it selects
**full** mode. The heuristic staged mode and its sampling parameters have been
removed. The workflow rejects staged mode. The historical staged launchers
are available in Git history at `bb10b60`.

The full branch retains protein BLASTX, optional assembly-wide MEGABLAST, optional
sensitive BLASTN follow-up, local read-support plots, a BlobToolKit dataset, and
explicit reviewed cleanup. Original 100 kb windows, 5 Mb chunks, search settings,
node-worker queue and durable nucleotide chunk checksums are retained. No new
large search is needed for standard FCS diagnostics.

The full branch is implemented, with substantial component and earlier pilot
validation. A complete single-assembly acceptance run against the full production
protein and nucleotide databases remains deferred. Do not describe that deployment
as fully accepted based on the retired sampled cohort trial. Its substantial
runtime and resources must be considered before enabling it.

Add these options to a normal assembly run only when requesting full searches:

```bash
--run_decon_contigs true \
--run_contamination_evidence true \
--contamination_search_mode full \
--contamination_protein_db_dir "$protein_bundle" \
--contamination_nucleotide_db "$nt_prefix" \
--contamination_megablast_execution nodes
```

Use `--stop_after_contig_review true` to stop before scaffolding. Sensitive BLASTN
remains separately optional through `--contamination_targeted_blastn true`.
Reviewed BlobTools decisions can be applied on a resumed run through
`--contamination_review "$reviewed_tsv"`; preserve its source checksums, coordinate
stage and review IDs. This applies decisions in the post-FCS frame and does not
reinterpret final-audit coordinates as post-FCS coordinates.

Managed protein and nucleotide database downloads remain available.

## Method references

- [NCBI FCS-adaptor quickstart](https://github.com/ncbi/fcs/wiki/FCS-adaptor-quickstart)
- [NCBI FCS-GX quickstart](https://github.com/ncbi/fcs/wiki/FCS-GX-quickstart)
- [NCBI FCS output definitions](https://github.com/ncbi/fcs/wiki/FCS-GX-output)
- [NCBI's published adaptor fixture calls](https://github.com/ncbi/fcs/blob/main/examples/FCS_combo_test.fcs_adaptor_report.txt)
