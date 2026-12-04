# Canonical pipeline rework checklist

Updated 2026-12-04 (optional consumer integration and combined CREST handoff). This is the current 13-category checklist; older checkpoint
narratives are acceptance evidence, not current instructions to repeat investigations.
The supported core is defined by [interface 1.0](../docs/core-interface.md).

| Category | Status | Evidence / next step |
| --- | --- | --- |
| 1. Assembly/QC acceptance | Accepted | Ten finalized assemblies; final QC, Hi-C retention/cis-trans and contact maps reconciled in the accepted integration |
| 2. General-purpose inputs | Accepted | HiFi, phased/collapsed shotgun, identity/ploidy/species isolation and reasoned skips; [identity acceptance](core-identity-reference-01-assessment.md) |
| 3. Failure and organelle handling | Accepted | Controlled recovery/failure and native HiFi/shotgun routes; [shotgun acceptance](core-shortread-native-01-completion-assessment.md) |
| 4. Shared references/provenance | Accepted | Reference selection independent of graph admission; final identity fingerprints; observed tool/environment provenance |
| 5. Core pangenome | Accepted | [Production graph acceptance](core-graph-production-02-assessment.md) and [tool-change rationale](../docs/pangenome-tool-changes.md); five known representation flags retained |
| 6. Unified Markdown reporting and freeze | Accepted | [Core-freeze-01](core-freeze-01-assessment.md): native PASS, 875 cached/64 completed tasks, 543 report links, zero version-record issues and unchanged selected evidence |
| 7. Operational cleanup | Accepted | [Combined integration](core-integration-02-assessment.md); ordinary Nextflow cache handling and exact YaHS replay |
| 8. PSMC | Accepted | Five individuals, 55 verified fits, core integration and read-support audits passed. Auto routes paired haplotypes to Dipcall and a sole assembly from a diploid individual to HiFi. Method-history disagreement is a deferred open question, not an implementation blocker; [assessment and decision](psmc-methods-and-cohort-acceptance-2026-11-09.md) |
| 9. Contamination screening / evidence | Accepted in production | Production v5 phase 2: ten final assemblies have no actionable FCS findings; four approved chimera cuts verified and two joins retained; all 214 report-completeness checks satisfied. Published report validation passed on CREST with 1,018 links after allowing legitimate empty GX removed-sequence FASTAs. Outputs restored under assembly/<stage>/decontam. Heuristic sampling retired; full BlobTools branch retained optional, full-database acceptance deferred. See [current scope and acceptance](../docs/contamination.md) |
| 10. Graph QC | ODGI/Panacus, full-CLIP Gretl, components and sampled read-QC consumers accepted; combined production report/resume gate pending | [Gretl acceptance](gretl-full-qc-01-assessment.md), [ODGI/Panacus acceptance](graph-qc-extensions-02-assessment.md), [components](component-chromosome-01-assessment.md), [full-size Giraffe read QC](read-qc-integration-01-assessment.md). Mapper selection is complete; combined production validation remains open |
| 11. Private/accessory evidence | Bounded full-size pilot accepted; production/cohort wiring pending | [Completion acceptance](private-evidence-pilot-01-completion-assessment.md): 597 CTlk windows, 5,970 checked assembly comparisons, 2,985 independently reconciled full-read comparisons, all five read databases and all 18 cached tasks. Read queries 24.7–29.8s/2.3GB; no novelty verdicts. Next Swave/SV |
| 12. Graph SV interpretation / supplementary SyRI | Bounded CREST Swave pilot accepted; optional production/scaling integration pending | [CREST acceptance](swave-pilot-01-assessment.md): seven known-answer outcomes; 24 raw sites, 38 native allele-call records from twenty sites, all six cached tasks. Unique record/genotype keys corrected locally. Exact breakpoints/cohort frequencies unclaimed; SyRI supplementary |
| 13. Additional graph products / presentation | Native fits and conditional subset variability accepted; production integration pending | Both groupings' fits reproduce. All 1,023/31 nonempty subsets independently recalculated; exact Panacus reconciliation; native ODGI heaps known-example check passed. No population or fitted-parameter confidence interval claimed; [agreed scope](pangenome-qc-growth-followup.md) |

## Efficient completion plan — 2026-11-30

Current integration update, 2026-12-04: all accepted consumers are wired into
normal `main.nf`, including optional bounded private evidence across configured
focal individuals, bounded Swave and whole-CLIP Pangrowth. The combined main report
has explicit sections, figures, scopes and published detail links. Native local
tests exercise two private focal individuals (including unavailable read data),
Swave, both 21-mer groupings, the actual production collector, and unchanged
consumer cache reuse. See [the combined run command](../docs/pangenome-integration.md).
Combined full-size CREST/publication acceptance and final report review are next;
the historical steps below do not request repeating the accepted focal pilots.

Report design update, 2026-12-02: use the [integrated pangenome report plan](../docs/pangenome-report-plan.md)
for existing and expected outputs. It includes the newly agreed component/chromosome
assessment and read-consistency QC; tree/PCoA, sharing/growth, optional Pangrowth,
validated SV/rearrangement summaries and private/accessory support belong in
non-QC results. Keep prototype-only products conditional and avoid generated
project-specific interpretation. This changes presentation contracts, not the
accepted evidence. The 2026-12-03 user update changes the remaining order to
private/accessory → Swave/SV → final report review.
The shorter layout is implemented and locally checked with real evidence and a
six-task production-collector fixture/resume. Next build the component/chromosome
assessment, then the bounded mapper pilot; combine production-sized report
publication acceptance with compatible subsequent work.
User accepted the report structure on 2026-12-02. Defer further presentation
review until the other pangenome components are finished; continue with the
component/chromosome assessment now. This acceptance does not close the remaining
analysis or production-publication gates.
The [component/chromosome consumer](../docs/component-chromosome-qc.md) passed
[full-size acceptance](component-chromosome-01-assessment.md) on 2026-12-03:
controller 1581099, three successful tasks, exact node/path/group/139-label
reconciliation. It is integrated into ordinary pangenome QC; combined production
publication/resume remains pending. Native memory is now 256 GB after a measured
183.7 GB peak. Continue with the bounded mapper comparison; defer report-design
iterations as requested.

Use production v5 phase 2 as the accepted assembly/FCS baseline. Keep its work
directory, launch cache, input manifests and graph identities. Do not repeat
assembly, FCS, chimera discovery or PSMC acceptance merely to develop graph analyses.
Audit current outputs before generating new ones: retained prototype modules are
not proof that an optional analysis is integrated or validated.

1. **ODGI/MultiQC and Panacus QC/reporting (10 + 13).** Reuse the accepted
   graph, VCF statistics, grouping ledgers and growth tables. Implement missing
   native QC and separate descriptive fits/rendering. Validate fixtures, real
   retained tables and report links, then one bounded native graph run. Keep
   subset-variability exploration explicitly open until validated.
2. **Gretl pilot.** Compare its metrics, semantics and resource use against ODGI.
   Run [the bounded pilot](../docs/gretl-pilot.md) before the combined production
   integration gate. Clearer presentation of existing QC is also a valid benefit.
   Integrate additions that justify their maintenance and computation.
   Regional pilot technically accepted; [review and integration recommendation](gretl-pilot-01-assessment.md).
   The user chose default-on supplementary Gretl and a curated heatmap. Whole-CLIP
   integration is implemented and fixture/cache tested; [full-size native acceptance](gretl-full-qc-01-assessment.md)
   now passes. Combined production reporting/resume remains pending. The shipped native plotting scripts were evaluated.
3. **K-mer Pangrowth pilot.** Compare haplotype and individual accumulation with
   Panacus on matched sequence scopes, retaining the distinction between k-mer
   diversity and distinct graph bp. Record k, canonicalization, ambiguous-base
   handling, grouping and resource cost; do not reinterpret one as the other.
   The [standalone full-CLIP pilot](../docs/pangrowth-pilot.md) is built, with native
   known-answer and seven-task/cache checks; [full-cohort CREST acceptance](pangrowth-pilot-01-assessment.md)
   passes (controller 1580501, seven tasks, zero failures/retries). The 21-mer
   counts took about 1.5 minutes each; 31-mers took 3–3.5 hours. Retaining optional
   supplementary sequence-sharing evidence is approved by the user, disabled by
   default, with 21-mers recommended and 31-mers an explicit sensitivity option.
   Optional production integration remains planned. Next revisit the combined QC report: restore useful
   earlier QC figures, compare the regional clustered Gretl presentation with the
   current heatmap, and explain differences and follow-up evidence. Avoid invented
   universal pass/fail thresholds or equating traversal differences with graph errors.
   The [report-design revision](graph-qc-report-design-01.md) now provides a local
   real-evidence preview, actual-unit group comparisons, labelled relative heatmap,
   embedded earlier figures and a QC reading guide. User design review and combined
   production report/resume acceptance remain pending; no evidence-generating
   graph calculations changed.
4. **Giraffe versus GraphAligner pilot.** Use matched deterministic read subsets
   for graph-consistency QC; measure index construction separately from mapping.
   Select a supported production method from evidence, not mapper popularity.
   The [standalone HiFi pilot](../docs/read-mapper-pilot.md) is built. Local native
   VG 1.76.1 / GraphAligner 1.0.20 acceptance covers a branched graph, matched
   reads, unmapped controls, GAF denominators, pinned R figures and eight-task
   Nextflow resume. The [full-graph CREST review](read-mapper-pilot-01-assessment.md)
   now accepts all 17 native tasks and independent raw-GAF reconciliation: 10,000 reads
   per contributor, one shared indexing/export task and two concurrent mapper tasks.
   It consumes the existing biological CLIP GBZ and does not rerun graph construction.
   [Native known-answer and paired-read tests](read-mapper-selection-01.md) now
   select Giraffe for routine sampled QC, GraphAligner as an explicit optional
   more expensive method. Operation-aware
   paired/matching query-bp measurements must replace the initial report's
   cross-mapper query-span/identity interpretation before integration. This can be
   done from retained GAFs, without rerunning mapping. The
   [production read-QC branch](../docs/pangenome-read-qc.md) is implemented with
   corrected metrics, exact-GBZ reference-path chromosome footprints and explicit
   pilot import. Both native routes, unsupported/species isolation, source-mismatch
   refusal, R figures, actual main collector and unchanged resume are locally checked.
   [Full-size reference annotation/import acceptance](read-qc-integration-01-assessment.md)
   now passes: controller 1581570, 19 tasks, zero failures/retries, all 19 cached on
   resume, unchanged pilot GAFs, independently reconciled read accounting/counts
   and 33 valid report links. Annotation took 2 min 12 s / 2.4 GB peak RSS.
   Close this consumer gate; no further read-QC run is needed now. Per the user's
   updated order, continue with private/accessory evidence, then Swave/SV. The final combined production report gate remains pending;
   physical reference-coordinate projection/read depth and private-region absence
   support are not claimed.
5. **Private/accessory evidence.** Reuse accepted memberships and compatible
   read evidence, distinguishing haplotype-private from individual-private,
   clipping, repeat ambiguity and limited detection power.
   [Bounded CTlk pilot accepted](private-evidence-pilot-01-completion-assessment.md)
   on 2026-12-04: all five full-read databases queried, all 2,985 read measurements
   independently reconciled, all 18 tasks cached on unchanged resume. No further
   focal-pilot run needed; production/cohort wiring remains explicit work.
6. **Swave testing.** Begin with known-answer rearrangements and then bounded
   real regions from existing graph exports, supplemented by the retained SyRI
   pilot. Establish supported event classes and missingness before cohort runs.
   User update: complete private/accessory first, Swave/SV second, then revisit
   the combined report and make final presentation changes.
   The [Swave 1.6 pilot](../docs/swave-pilot.md) now passes local native calling,
   genotype boundaries, source/input immutability and all-six-task cache checks.
   [CREST bounded acceptance](swave-pilot-01-assessment.md) now passes as well:
   38 native allele-call records from twenty of 24 source sites, independently
   checked input/GT mapping and all six tasks cached. No further focal-pilot run
   needed; proceed to optional consumer integration and combined report review,
   keeping larger-workload and genotype/coordinate limits explicit.
7. **Combined native acceptance.** Integrate each accepted pilot into normal
   main.nf and the existing reports as it is built. Bundle compatible extensions
   into one cohort run, followed by a short resume/cache check. Check biological
   group identities, output accounting, rendered figures, statuses and report
   links. Do not overlap controllers using the same launch session.
8. **Final production-tree cleanup and release.** Apply the cleanup gate below
   after selecting the retained implementations. Inventory dependencies before
   removing development-only files; preserve project inputs/results, optional
   full BlobTools runtime and explicitly requested sketches. Reconcile docs and
   defaults, test supported routes and verify a direct production launch/resume.
   The final run should reuse expensive accepted tasks wherever inputs are unchanged.

For every expensive addition, the pilot handoff must state expected new versus
cached tasks, a bounded resource request and a compact collection command. Set
cohort resources from measurements, not an assumed runtime. Avoid repeated
full-cohort test runs for report-only changes. Automatic chimera cutting, renewed
contamination heuristics and full-database BlobTools benchmarking remain deferred.
ONT inclusion, if pursued in the separate chat, is coordinated through an explicit
merge point and focused shared-input regression rather than a second redesign here.

## Core freeze and cleanup

### Final production cleanup — required, pending

At the user's request on 2026-11-09, finishing the revamp includes a complete
production-tree cleanup after the remaining features and acceptance runs are
finished. Earlier operational-cleanup acceptance does not close this final gate.

- Inventory runtime dependencies from `main.nf`, supported entry points, modules,
  workflows, scripts, environment files and assets. Keep only the implementations
  actually used by the supported production pipeline, plus essential user docs
  and configuration.
- Remove test-only SBATCH launchers/wrappers, standalone diagnostic Nextflow
  entries, comparison helpers, fixtures, acceptance harnesses, temporary patches,
  mockups and superseded implementation/assessment plans from the final production
  tree. Do not retain them merely because they were useful during development;
  Git history can preserve their provenance. Development-only material that is
  still needed must be moved outside the streamlined production tree.
- Review `scripts/comparisons/`, test entry points such as `psmc_from_final.nf`,
  `run_assembly_checkpoint.sbatch` and other convenience launchers explicitly.
  Production usage must remain ordinary `nextflow run main.nf`; project SBATCH
  scripts belong in the project directory, not as a required extra launch layer.
- Revisit the intentionally retained variant/private/progressive-graph/2D
  prototypes after their planned categories: integrate the selected code or
  remove the unused implementations. No permanent collection of uncalled
  prototypes, abandoned variants or unused vendor patches.
- Preserve scientific results and project-owned inputs. Preserve the pipeline
  sketches explicitly requested by the user; their update is separate work.
- After pruning, verify a direct Nextflow launch, normal `-resume`, parameter
  documentation, supported optional analyses and report links. Remove obsolete
  references/imports along with the removed files. Final acceptance requires a
  streamlined runtime dependency inventory with no accidental test dependencies.

The main/detailed reports, both chimera evidence figures, per-library junction maps,
sharing/representation figures and input-aware missingness are integrated. Four cuts
and two retained joins remain verified and unchanged. No further join investigation
or biological purging optimization is required by the core reporting gate.

The interface/documentation freeze removes obsolete implementations and their tests,
report mockups and investigation plans, without deleting scientific outputs. General
launchers no longer embed specimen-specific settings. Integration tests explicitly
recover supported settings from a supplied accepted run's recorded provenance.

Cooler/tidk version producers now emit labelled single-line records; the real
Nextflow producer-statement/collector test passes with zero issues. Existing cached
files are immutable. The [native core-freeze check](core-freeze-01-assessment.md) confirmed the new
producer records with zero issues, without rebuilding assemblies or graphs. All
84 selected baseline evidence files were byte-identical.

## Extension requirements retained

The [optional analysis scope](post-core-optional-analyses-plan.md) and
[PSMC design](completed-run-review-and-psmc-plan.md) remain authoritative for future
work, subject to the completed core contracts above. They are designs, not claims
that a flag already enables a working implementation.

PSMC is first: support paired same-individual haplotypes and one assembly plus
complete HiFi reads. Validate callability/masks, fitting, independent scheduled
bootstraps and mutation-rate/generation-time scaling. Preserve species and individual
identities. It must work independently of graph construction.

Each extension is independently enabled, has an explicit unsupported/skip/failure
policy, contributes evidence and report outputs, and requires relevant known-answer
and native acceptance. Automatic chimera cutting remains deferred until explicitly
resumed. Retired code remains in Git history. At the user's request, the variant/
rearrangement, private/accessory, progressive-graph and 2D-layout prototypes are
retained in their original source locations for review and reuse at categories
11-13. They remain uncalled and require validation before production integration;
this does not create a second supported interface.

The next pangenome work includes the [agreed graph-QC, MultiQC and growth-fit
additions](pangenome-qc-growth-followup.md). Growth fitting/open-closed summaries
are requested deliverables, not undecided functionality. Confidence-band exploration is also explicitly included in that visit, covering
observed-cohort variability and fitted-model uncertainty. Any published band must
use a defined, validated interpretation; the old independent-base band is not retained.
