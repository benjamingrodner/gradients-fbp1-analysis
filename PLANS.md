# Research plans and progress

Initialized: 2026-12-28.

## Research objectives and hypotheses

User-confirmed research questions, hypotheses, estimands, and success criteria are pending documentation. The repository contains transcript-abundance and related analysis workflows; its active default targets are prevalence figures. This observation does not define or expand the approved research objectives.

Exploratory versus confirmatory classification remains pending review with the user.

## Authorized milestone: initialize persistent documentation

Scope: create only `METHODS.md`, `PLANS.md`, and `DECISIONS.md`; preserve existing code, configuration, data, and results.

Acceptance criteria:

- [x] Create the three root-level documents with explicit status and uncertainty labels.
- [x] Record the user's approval and the limited scope of repository inspection.
- [x] Verify the created documents and cross-document consistency (readback and basic file checks passed; scope, status, and limitations reviewed against inspected sources).

No methodological implementation or scientific validation is included in this milestone.

## Pending work requiring future scoping and approval

- Confirm research objectives, hypotheses, and analysis classifications with the user.
- Audit relevant scripts and rules, then document implemented methods and any discrepancies with approved methods.
- Establish analysis-specific validation criteria, including assumptions, simulations, numerical edge cases, and diagnostics where applicable.
- Audit dependencies and random seeds; propose a requirements file with pinned versions without installing or updating dependencies.
- Establish data provenance and reproducible execution requirements without modifying raw data.
- Diagnose the invalid Git repository pointer before relying on Git status, diffs, or history. No repair is authorized by documentation initialization.

These items are outstanding questions and possible future tasks, not authorization to change methods, objectives, dependencies, or configuration.

## Blockers and limitations

- Git status failed because `.git` does not point to a valid repository. Existing changes and historical decisions cannot be verified through Git.
- Existing external data/reference paths and execution environments have not been checked.
- No scientific analyses or validation tests were run during initialization.
