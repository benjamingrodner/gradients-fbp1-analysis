# Decision history

Maintain this file chronologically and append-only. Corrections or reversals must be new entries referencing the affected decision. Separate user approval from agent proposals and implementation from validation.

## DEC-2026-12-28-001 — Initialize persistent research documentation

- **Date:** 2026-12-28.
- **Question:** How should the missing persistent research documents be initialized without inventing scientific context?
- **Alternatives considered:** Leave the files absent pending approval; create minimal documents with observed repository context and explicit unknowns; attempt a full methodological reconstruction from code.
- **Selected approach:** Create `METHODS.md`, `PLANS.md`, and `DECISIONS.md` with preliminary workflow observations and clearly marked pending scientific details.
- **Rationale and evidence:** `AGENTS.md` requires these files and permission to initialize missing documentation. The user explicitly approved initialization: “Yes initialize these files”. The workflow entry point, launcher, configuration, and file inventory provide limited factual context; they do not establish methodological approval or validation.
- **Assumptions and limitations:** Research objectives, hypotheses, prior methodological approvals, and exploratory/confirmatory classifications remain unconfirmed. Analysis scripts and individual rules were not audited. Git status failed because `.git` does not point to a valid repository.
- **Expected consequences:** Future authorized work has a place to record methods, progress, decisions, and unresolved questions. No analysis behavior, data, results, dependencies, or configuration changes are intended.
- **Approval status:** User-approved documentation initialization only; no new statistical methods or research objectives approved.
- **Implementation status:** The three documentation files were created as part of this decision.
- **Validation status:** Documentation verification is pending at initial creation. No scientific validation was performed or claimed.
- **References:** `AGENTS.md`, `METHODS.md`, `PLANS.md`, `workflow/Snakefile`, `config/config.yaml`, `sc_run_workflow.sh`, and the user's approval in this session.

### Verification follow-up — 2026-12-28

Read back all three documents and checked that they were nonempty, dated, and newline-terminated. Reviewed their scope, approval labels, workflow observations, and limitations for consistency with the inspected sources. Documentation checks passed; the initialization milestone is complete. This updates the pending verification status of DEC-2026-12-28-001 without rewriting that entry. No scientific tests were run; Git diff remains unavailable because of the invalid repository pointer.

### Git access restored — 2026-12-28

The user reported running `git worktree repair --relative-paths ...` outside the container and updating `workspaceMount` and `workspaceFolder` in `.devcontainer/devcontainer.json`. The mount target and workspace folder now match the worktree path inside the container.

In-container verification resolved the Git access limitation recorded in DEC-2026-12-28-001. Both `git --no-optional-locks status` and `git diff --stat` succeeded. HEAD was detached, and the diff showed no unstaged changes to tracked files. Untracked files, including this decision log, remain outside the default diff.

## DEC-2026-12-28-002 — Gene share by size fraction

On 2026-12-28 the user approved separate exploratory scatter plots and sample-level percentages with distinct replicates. Pooling fractions or averaging replicates would hide the requested resolution. Use all supplied transcript abundance as the denominator, including measured rows without KO labels, so results depend on table coverage. See METHODS.md and workflow/scripts/plot_transcript_abundance.py. The implementation stops on incomplete groups pending user guidance on exclusions. Numerical checks passed, figure export remains unverified.

## DEC-2026-12-28-003 — Centered transcript profiles and non-detection

2026-12-28. The user approved exploratory batch overlays, configurable single-copy references and batch centers, and directed that missing abundance represent non-detection. This replaces the stop-on-missing rule in DEC-2026-12-28-002. Retain zeros in percentage summaries and reference medians. Log undefined ratios separately without a pseudocount to avoid assigning an arbitrary finite fold change. Use arithmetic means on the log scale because negative log ratios cannot be geometrically averaged. Non-detection may reflect missing measurement, and summaries of defined ratios condition on detection. Reference validity and centers remain user inputs. See METHODS.md, config/config.yaml, config/latitude_centers.yaml and workflow/scripts/plot_transcript_abundance.py.

## DEC-2026-12-28-004 — Combined size fractions

2026-12-28. User approved adding paired profiles alongside the separate profiles from DEC-2026-12-28-002. Sum concentrations before normalization because adding percentages or log ratios would combine different denominators. Require both fractions to avoid treating an absent filter as a measured zero. This assumes additive concentrations and can reduce coverage if missing filters are systematic. See METHODS.md and combine_fractions in workflow/scripts/plot_transcript_abundance.py.

## DEC-2026-12-28-005 — Local time profiles

2026-12-28. User approved a separate temporal mode starting with g3_diel only. Use exact local timestamps to preserve irregular sampling intervals and avoid introducing arbitrary time bins. This assumes consistent local clock conventions within batch. Missing fractions still preclude combined estimates. See METHODS.md, config/config.yaml under transcript_plots.time_series and workflow/scripts/plot_transcript_abundance.py.

## DEC-2026-12-28-006 — Share centers and styles by batch prefix

2026-12-28. The user approved replacing repeated full batch keys with one entry per prefix in config/config.yaml and config/latitude_centers.yaml. Existing entries agreed within each prefix. This extends the same reference to previously unconfigured batches and assumes a common center within each prefix. See METHODS.md and workflow/scripts/plot_transcript_abundance.py.

## DEC-2026-12-29-007 — Barnacle annotation input and merge checks

The user's working-tree edit selects fmt_custom_ann in place of fmt_bigtable to include custom HMM assignments. This records an existing user change. Its effect on abundance estimates is unverified. The user requested column compatibility checks in merge_barnacle_tidy. Reject mismatched ordered headers before concatenation because positional merging cannot safely reconcile differing schemas. No column reordering or imputation is performed. See workflow/rules/build_barnacle_tidy.smk and METHODS.md.

## DEC-2026-12-30-008 — Serial-filter incubation analysis

User approved separate NS/PA and combined PyDESeq2 tests, Barnacle count export
and exploratory recovery from TPL / NORM_FACTOR when exports are absent.
Sum serial-filter estimates before rounding once per KO to preserve fractional
contributions. Use summed normalized TPL for combined shares. Direct use of TPL
as integer library counts would lose the distinction between sampled abundance
and sequencing yield. Unequal filter scaling can produce different effects on
these two scales. Prefer original exports for future runs. The supplied nominal
P annotation is exploratory. See METHODS.md and the experiment scripts.

## DEC-2026-12-31-001 — Explicit incubation workflow

User approved Snakemake integration. Use an isolated split-filter export branch
and share the existing header-checked merge rule. Adding incubation batches to
the existing Barnacle batch list would also change spatial and diel inputs.
Keep separate effective YAML settings for preparation, model and plot stages.
Track the two metadata column settings consumed by get_edited_metadata.py so
plot styling cannot trigger new fits through the shared metadata dependency.
The metadata rule uses the existing python-plots environment declaring PyYAML.
No statistical specification changed. See workflow/rules/experiment_plots.smk.

## DEC-2026-12-31-002 — Incubation filenames

The new incubation scripts, rule file and environment files now use inc in their
filenames. Earlier references to experiment_plots.smk refer to inc_plots.smk.
The Snakemake target, configuration keys and output paths remain unchanged.

## DEC-2026-12-31-003 — Shared station and incubation Parquets

Supersedes the separate export branch in DEC-2026-12-31-001. The user confirmed
that g2-st-am-ns and g2-st-am-pa contain the incubation libraries. Enable both
in the shared batch list and reuse the same TPL and count products. Preserve
g2-inc-* identifiers for metadata selection only. Unsplit tensors retain TPL only.

## DEC-2026-12-31-004 — Combined panels are descriptive

The user withdrew pooled testing from DEC-2026-12-30-008. Preserve paired TPL
shares and omit combined P values from individual plots and overview pages.
Historical pooled library tests carry different filter weights and are ignored.

## DEC-2026-12-31-005 — Complete incubation groups and default plots

User requested validation before fitting, explicit reporting of absent genes
under the established non-detection convention, and inclusion in rule all.
This supersedes the opt-in default to avoid silently missing entire groups.
See run_inc_deseq.py, inc_data.py, plot_inc_abundance.py and workflow/Snakefile.
