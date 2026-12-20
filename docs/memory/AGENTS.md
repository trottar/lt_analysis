# KaonLT memory operating rules

This tracked file is supplemental memory-specific operating guidance, not part
of the universal five-file startup core. [Repository-root AGENTS.md](../../AGENTS.md)
is the single repository-wide startup/behavior authority. Consult this file
only for task-directed repository-memory maintenance after that core is read.

## Authority and startup

- For implementation, resolve current exact source and relevant diff before
  older records. For runtime acceptance, direct farm evidence is required and
  cannot be inferred from source review.
- When evidence competes, use current source/diff, then newer farm/runtime
  evidence, then newer validation or handoff artifacts, then tracked durable
  memory, then older chat summaries. State any source-versus-runtime distinction.
- For substantial work, establish live branch, HEAD, and worktree first, then
  follow the five-file startup contract below before task-directed expansion.
- Use only these work-state labels: `CLOSED / RUNTIME VALIDATED`, `SOURCE
  REVIEWED`, `DEVELOPMENT COMPLETE, FARM VALIDATION PENDING`, `ACTIVE`,
  `DEFERRED`, `BLOCKED`, and `NEXT`.

## Task-directed memory guidance

Follow the universal root-first startup core defined by
[repository-root AGENTS.md](../../AGENTS.md), then expand selectively from
CURRENT direct references, the exact active task and required canonical
evidence/decision/phase records. Do not eagerly load the whole memory hierarchy.
Identify the active objective, evidence boundary, blockers and NEXT from the
core; inspect current source/diff for implementation and distinguish source
proof from farm/runtime proof. This supplemental file does not define a
competing startup sequence.

Schema 3 is active: CURRENT is the sole ordinary active-state authority, the
handoff is exceptional transfer state only, and the roadmap preserves
dependency/status structure without owning the exact next action.

## Scientific and validation boundaries

- Preserve separate ownership of random subtraction, slow-proton treatment,
  pion subtraction, HGCer Method A, HGCer Method B, SIMC, yields, cross
  sections, diagnostics, and presentation.
- Method B remains a diagnostic/cross-check only. It never becomes a production
  pion-weight adjustment through memory, diagnostics, or presentation work.
- Method A remains detached until an explicit, validated production-promotion
  decision. Local source review is not Jefferson Lab farm validation.
- Do not reopen a closed phase without concrete regression evidence. Do not
  turn a commit message, local test, bundle creation, or documentation update
  into a farm/runtime claim.

## Execution authority

Work owns scientific planning, interpretation and independent review under
[root AGENTS](../../AGENTS.md). All ChatGPT review steps below belong to Work.
Work may directly implement authorized repository-memory and incident updates.
Memory-only work requires preservation, actual-diff review, manifest and health
checks; it requires no separate Codex task/contract/launch or farm run. Source
implementation retains the established Codex workflow below. See USER and
CODEX for the November 4 user clarification.

Codex may make allowlisted local changes and run deterministic local checks.
Codex must not commit, push, update remote refs, initiate Jefferson Lab farm
execution, or claim farm/runtime validation. ChatGPT independently audits the
actual diff. The user alone commits/pushes accepted changes and runs farm
validation. Workflow: Codex local changes -> ChatGPT audit -> user commit/push
-> ChatGPT pushed-state synchronization review -> user farm run
when required -> ChatGPT evidence review. Commit/push and pushed-state review
are required synchronization stages, not independent scientific phases. A
matching pushed candidate with materially accurate CURRENT proceeds directly
to the substantive gate; a push alone creates no reconciliation phase.

Before any farm command, audit the complete tracked execution chain from input
authority through producer, checker, collector, invocation owner, and returned
artifact. A multi-step operation without a reviewed, pushed driver is
`BLOCKED`; see [CODEX.md](CODEX.md) and [COMMUNICATION.md](COMMUNICATION.md).
After each substantial gate, both Codex and ChatGPT report memory health;
hard integrity failures block. Warnings block only when they create material
ambiguity about current source identity, accepted evidence/status, frozen
scientific interfaces, active scientific ownership/blocker, or exact NEXT.
Record nonblocking warnings and batch correction at the next checkpoint or
milestone audit.

## Operational ownership

- [USER.md](USER.md) owns stable collaboration and delivery preferences.
- [TOOLS.md](TOOLS.md) owns concise Linux/POSIX/JLab commands and path facts.
- [COMMUNICATION.md](COMMUNICATION.md) owns farm request/return interaction.
- [CODEX.md](CODEX.md) owns source-changing workflow and contract policy.
- [MAINTENANCE.md](MAINTENANCE.md) owns repository-memory maintenance.

Use those specialized owners rather than duplicating their procedures here.
