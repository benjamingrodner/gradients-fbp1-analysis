# Methods

Initialized: 2026-12-28.

## Status and scope

This document was initialized with user approval. It records preliminary repository context, not a completed methodological audit. No statistical methods were changed or newly approved by this initialization. Existing code does not by itself establish scientific approval or validation.

Use the statuses **proposed**, **approved**, **implemented**, and **validated** separately when documenting methods. No assumptions or analysis results have been validated in this task.

## Observed workflow context

- `workflow/Snakefile` requires Snakemake >= 9.1.0 and includes rules for sequence searches, clustering, alignment, phylogenetic analysis, experimental quantification, differential expression, prevalence figures, and tidy-table preparation.
- The active `rule all` targets genome, TSA, and combined prevalence figures. Other listed final targets are commented out; this does not establish whether they were run previously.
- `sc_run_workflow.sh` invokes the workflow with `config/config.yaml` and Conda environments.
- `config/config.yaml` specifies data and reference paths, gene and taxon lists, filtering parameters, and analysis settings. Some paths are outside this workspace; their availability was not checked.
- Environment definitions are present under `workflow/envs/`. Installed versions and completeness of dependency pinning have not been audited. Snakemake's minimum version is not an exact environment pin.
- `config/config.yaml` contains tree-building seeds of 42 and 69. Their use in the implementation and other stochastic operations remain to be audited.

These observations come from inspection of the workflow entry point, launcher, configuration, and file inventory. Individual analysis scripts and rules have not undergone a methodological review.

## Method details pending review

Before substantive analysis changes, document and reconcile the following with the relevant code and user-approved research objectives:

- Data provenance, units of observation, inclusion/exclusion criteria, preprocessing, filtering, and normalization.
- Model formulas, parameters, contrasts, estimands, and distributional assumptions.
- Significance thresholds and multiple-testing procedures.
- Replication, dependence/autocorrelation, and missing-data handling.
- Exploratory versus confirmatory status; no confirmatory status is established here.
- Diagnostics, numerical stability, warnings, failed fits, and validation against established implementations and simulated ground truth where applicable.
- Random seeds, exact software/package versions, and reproducible execution instructions.

## Validation and limitations

No workflow, statistical tests, or simulations were run for this documentation-only initialization. Raw data and existing results were not modified. Git status could not be inspected because `.git` does not point to a valid repository; no Git diff or historical provenance check was possible.

See `PLANS.md` for pending work and `DECISIONS.md` for the initialization decision.
