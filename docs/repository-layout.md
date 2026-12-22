# Repository layout

The assembly entry point is `main.nf`. Use [the interface guide](core-interface.md)
for invocation, supported inputs and review decisions.

| Location | Contents |
|---|---|
| `nextflow.config` | Parameters, resources, execution profiles and environment settings |
| `ont_read_qc.nf` | [Standalone ONT read characterization](ont-read-qc.md#standalone-read-characterization) with optional matched shotgun reads, without assembly |
| `ont_qc.config` | Loads `nextflow.config` and sets the standalone workflow's output directory and task environments. Pass it with `nextflow -C`. |
| `workflows/`, `modules/`, `functions/` | Workflow orchestration, tasks and shared Nextflow helpers |
| `py_scripts/` | Evidence processing, input preparation, reporting and runtime checks |
| `r_scripts/` | Statistical and plotting code |
| `assets/`, `vendor/`, `environments/` | Supporting data, vendored dependencies and task environments |
| `docs/` | Methods, [parameter inventory](parameter-defaults.tsv), [verification](verification.md) and [future work](future-work.md) |

Keep site-specific submission scripts, comparison launchers, fixtures and
generated results outside the runtime tree. Optional workflows must stage
their own helpers. A script needed only for an optional analysis is still a
runtime dependency. Preserve publication checks and evidence checks that run
inside the workflow.

Before retiring a file, check Nextflow includes, staged paths, dynamic command
construction, imports, environments, documentation and optional branches.
Record experimental sources worth revisiting in the future work document
with an immutable Git revision and a recovery path.
