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
