# KaonLT Codex workflow

Work is the scientific analysis and planning lead and performs every
independent ChatGPT review below. Codex owns detailed implementation and
local verification. The user decides scope and adoption. Work can perform
one-off calculations directly on sufficient retained evidence. Substantial
code work goes to Codex even when the deliverable is an offline tool.

This record owns source-changing Codex workflow. Codex may inspect live source
and targeted repository memory, work one allowlisted phase or fix contract at a
time, run deterministic local checks, trace relevant source/runtime paths,
audit the actual diff, and update source-review memory when the contract allows.

Codex must not commit, push, update remote refs, initiate Jefferson Lab farm
execution, or claim farm execution, ROOT/PyROOT integration, full `main.py`
validation, rendered procedure-PDF farm behavior, or phase closure without
direct applicable farm evidence. Passing local tests is not farm integration.
ChatGPT audits the actual diff. The user alone commits/pushes accepted changes and runs farm validation.
Workflow: Codex local changes -> ChatGPT audit -> user commit/push -> ChatGPT pushed-state synchronization review -> user farm run -> ChatGPT evidence review.
Default cycle: contract -> Codex implementation + local tests -> ChatGPT
actual-diff review -> user commit/push -> ChatGPT pushed-state synchronization
review -> user narrow farm gate if required -> fresh evidence review.
Opening and closing memory checkpoints bracket this substantive cycle; see
the [workflow decision](decisions/memory-bracketed-scientific-throughput.md).
Commit/push and pushed-state review are required synchronization stages,
not independent scientific phases.

## Task-contract delivery and hard stops

Use `tools/kaonlt_workflow.py` for the portable source/diff handoff and the
[deterministic procedure](decisions/deterministic-workflow.md) for recorded
reviews and publication checks. Workflow implementation and physics integration
are separate scopes. An explicit workflow-only request must be implemented
within its operational allowlist without activating or changing physics.
Do not substitute a proposed document/ZIP for an authorized implementation.
The tool never performs a production run, Git publication or scientific admission.

Work writes and reads back one standalone Markdown contract in the target
repository using the [existing template](templates/CODEX_CONTRACT.md).
Give one short inline prompt directing Codex to the startup core and contract,
with its stop point and a task-specific model and reasoning recommendation.
No second prompt file or ordinary Chat relay is needed. Use a transfer only
when direct access is unavailable. Keep concrete personal paths external.

1. Work verifies the target checkout, live test, local HEAD, tracking ref,
   index and pending inventory. Identify any shared-file edits by their
   original bytes. If they cannot be separated, stop that edit and preserve
   both versions. Identify the exact inputs, governing decision, exclusions,
   required checks, failure evidence and destination for review.
2. Codex checks the same baseline and contract before editing. Reproduce the
   defect when possible, then test the correction and adjacent failure paths.
   Return a scientific decision, material change of scope or unresolved
   conflict to Work. Do not expand the allowlist or start a farm operation.
3. Work distinguishes a prepared task from a confirmed launch and from a
   completed return. Use the same contract for an in-scope correction. On
   interruption, recheck identities and resume at the first unresolved gate.

A contract commissions implementation. A production packet binds the actual
candidate after implementation. Rebuild affected bindings for changed bytes.
Do not reuse stale receipts or invent approval. Reuse valid evidence within
its scope. A source-only task never requires a fictitious production request.

Before this handoff, perform the full in-chat health check in
[MAINTENANCE.md](MAINTENANCE.md). Actual-diff review remains mandatory, including
complete additions for intended new/untracked files. Preserve unrelated state
and unrelated review bundles. At a failed contract hard stop, return `BLOCKED`;
do not invent a workaround, reset, stash, clean or overwrite local work.

## Incident and memory implementation controls

Work can and should implement authorized memory/incident updates directly.
Memory-only correction does not require a separate Codex task, contract,
placement command, launch prompt or farm run. The user's November 4 clarification
supersedes the former rule requiring the source-changing Codex workflow for
every memory update. Do not defer an authorized update solely because the
memory is tracked Markdown.

Before editing, inventory the dirty tree, index, pending patches and review
bundles; preserve unrelated bytes and prior accepted evidence. Inspect the
actual memory diff, regenerate/check the manifest and run memory health.
Return a reviewable ZIP with the request, before/after files, full diff and
receipt. Source-changing implementation still follows the contract/Codex/
independent-review workflow above. User-only publication and farm authorization
remain unchanged; a memory correction authorizes neither.

Anchor supporting work to the requested artifact. Apply the MAINTENANCE
science-gate displacement alarm after two consecutive non-evidence support gates
or explicit user correction; do not generate another phase to perform the re-anchor.
When a test import lacks NumPy, classify only that test as unexecuted, state
whether it is a relevant contract hard gate and detect an existing suitable
interpreter only if needed. Do not fake dependencies, install tools, bypass source
checks or turn unrelated tests into recursive blockers. Standard-library memory
checks do not require NumPy-dependent owner regressions. A separately required
owner/farm gate remains unverified until its own applicable checks pass.
User-owned Git publication and farm execution rules remain unchanged.

### Existing scientific integration contract only

The following requirements apply only to the existing integration contract.
They do not assign scientific work to a workflow-only task.

That integration must both finish the approved
experimental and finite-SIMC U3/U5 treatments and run the explicitly
selected Joint D mode through `run_Prod_Analysis.sh` (user-facing
`run_Analysis.sh`). U5 is the primary conditional statistical uncertainty.
Reuse authenticated native-grid benchmarks, shared-event multiplicities,
full refits, supported covariance and the three coherent signed model
responses. Preserve unavailable draws, signed weights, genuine positive
small denominators and the reviewed support rules.

Trace the real path through the launcher, `main.py`, existing random/dummy/
proton subtraction, canonical parent-t pion subtraction, Lambda MM and yields,
uncertainty outputs and their existing consumers. Prove at source level that
an explicit Joint D request executes the path, with correct uncertainty
outputs and unchanged unselected defaults. Reject unsupported selections
without falling back to the legacy estimator. Use only the interface changes
required for correct execution through existing SIMC iteration, combined
ratios and cross-section extraction. A detached API, replay, script or
separate yield table cannot satisfy the launcher acceptance criterion.

Require deterministic regression against reviewed benchmarks and applicable
runtime safety checks. If a prerequisite fails, identify the first exact
blocker and the minimum resolution within the existing workflow. Preserve
formal admissions, prohibit synthetic replacement of required scientific inputs,
and distinguish local parity from ROOT/farm execution. Use one task
contract, Codex implementation, independent actual-diff review, user
publication, pushed-state synchronization and applicable user-run validation.

For Work-owned memory corrections, the actual edited checkout is the
authority for the review diff and ZIP. Do not redirect the update into
a downloadable patch and user-run application. Verify the actual artifact
bytes before reporting their creation or validation.

## Task classes

1. **Implementation task:** make the approved source change, run local checks,
   trace the preserved path, audit the diff, and update source-review memory
   only when allowlisted.
2. **Closure task:** reconcile documentation, evidence, and status only after
   accepted farm evidence; it must not change scientific source.

After ChatGPT independently accepts user-supplied farm artifacts, the tracked
closure contract may carry exact accepted identities, measurements, evidence
labels and decisions to Codex for repository reconciliation. Codex must not add
a local raw-artifact prerequisite unless the contract explicitly assigns a
separate local artifact-validation task. Do not invent a second external
acceptance-review file between that completed review and the closure contract.
The contract is scoped recording authority, not runtime evidence. Attribute the
runtime acceptance to the supplied artifacts and prior ChatGPT review; Codex
records that acceptance without claiming to have rerun or independently validated
the farm artifacts.

## Actual-diff review before user handoff

Path-sensitive readiness review must map supplied failures to representative
positive and strict negative tests: interpreter/version, lexical/canonical
locations, symlink topology, interpreter dependency roots and exact caller/cwd.
After repeated pre-child failures, reproduce all relevant supplied traceback
classes and audit adjacent equivalent checks before a further farm command.
State which tests execute the observed version and which replay only its path
shape. A known unaddressed failure blocks readiness; missing installed dependency
closure remains NOT VERIFIED. Local passes cannot establish RUNTIME VERIFIED or
unqualified farm compatibility. This is part of the existing actual-diff and
readiness review, not a separate process or phase. The
[October 22 incident](investigations/kaonlt-matched-cohort-farm-readiness-failure-2026-10-22.md)
attributes the repeated inadequate readiness approvals to assistant judgment.

1. Codex stops before publication and returns the opening and closing
   identities, changed paths, exact checks and environment, outcomes, skips
   and limitations. On failure include the earliest supported invariant,
   stage, available evidence and any separate cleanup errors.
2. Work inspects the actual worktree or one verified review bundle if transfer
   is needed. Include the complete tracked diff, full intended additions,
   before/after identities and the change relative to any prior pending work.
   Account for unrelated paths without transferring their private contents.
   No staging, terminal transcription or manual upload when directly readable.
3. Work checks the contract against the changed bytes, caller and consumer
   paths, evidence and omissions. Return PASS, one bounded repair or the
   first blocker. Only the user commits and pushes.
4. Work compares the actual publication with the reviewed candidate before
   any farm instruction. Review the original return independently.

CURRENT must already have a materially correct, push-stable NEXT: the sole
ordinary NEXT cannot be the commit/push itself. State the substantive next
gate conditional on user-controlled commit/push and pushed-state review, so it
remains accurate across that transition. During pushed-state review, explicitly
check source identity, exact gate-relevant changed paths/blobs, and CURRENT/NEXT
continuity. When the pushed state matches the source-reviewed candidate and
memory remains materially accurate, proceed directly to the substantive gate.
No new source-change contract or broad memory reconciliation is required merely
because a push occurred. A separate reconciliation is warranted only for
concrete ambiguity about source identity, accepted evidence/status, active
ownership/blocker, frozen scientific interface, or exact NEXT. Record cosmetic
or historical wording drift and batch it at the next checkpoint or milestone
audit unless it changes active meaning.

Do not require staging merely to review a diff. For each task, enumerate its
actual scoped paths. A safe generic POSIX/Git-Bash pattern is:

```bash
git diff -- <tracked paths> > kaonlt_review.diff
git diff --no-index -- /dev/null <new-file> >> kaonlt_review.diff || true
```

Here `|| true` is permitted only because `git diff --no-index` returns status 1
when it displays a difference; it must never suppress an analysis or test
failure. Repeat the second command for every intended new/untracked file. The
root-level review bundle is temporary and must be removed before commit/push
unless it is explicitly intended to be tracked.

## Contract policy

Before a farm handoff, audit input authority -> producer/materializer/analyzer/
renderer (if any) -> verification/checker (if any) -> collector/packager ->
invocation owner -> expected returned artifact. Every required executable step
must have tracked source, be locally deterministic where possible, independently
source reviewed, pushed, and pushed-state reviewed. If multi-step orchestration
lacks a tracked, reviewed driver, mark the farm gate `BLOCKED` and return to a
source-changing contract. A single reviewed CLI may directly own a complete
single-command operation. A reviewed profile alone does not establish readiness.

Each task contract must state:

- exact starting HEAD;
- objective;
- allowed files;
- frozen files;
- scientific ownership;
- exact before/after behavior;
- preserved source/runtime path;
- positive checks;
- negative checks;
- regression checks;
- forbidden shortcuts or fallbacks;
- local validation;
- farm-validation boundary;
- diff audit;
- acceptance criteria; and
- hard stop.

For a farm-bound task, the contract also names the complete execution chain,
the source owner of each executable step, whether a driver is needed, and the
missing-orchestration blocking rule. Its memory-health section requires byte
counts for CURRENT/MEMORY/CURRENT_HANDOFF, manifest write/check after memory
changes, and the ordinary task-final check:
`<PYTHON> -B tools/check_memory_health.py --root .`.
This command returns nonzero for hard health failures. Require
`--fail-on-warning` only for an explicit milestone/zero-warning audit, a
memory-hardening task that owns warning elimination, or an active warning
already classified as materially blocking. A normal source/science cycle may
complete with all hard checks passing and a recorded nonblocking warning
explicitly scheduled for the next checkpoint or milestone audit.
After substantial implementation, source review reconciliation, closure, or
pushed-state handoff, Codex reports local health and ChatGPT independently
verifies available evidence using the [maintenance format](MAINTENANCE.md).
Hard failures remain blocking. Classify each warning as blocking or nonblocking.
Warnings block only for material ambiguity about current source identity,
accepted evidence/status, frozen scientific interfaces, active scientific
ownership/blocker, or exact NEXT, or a hard integrity violation; record
nonblocking warnings and batch correction at a checkpoint or milestone audit.
Each substantive loop
must deliver a plot, yield table, validated numerical comparison, accepted
runtime artifact, or one directly evidenced runtime/scientific blocker with
one coherent repair. Documentation alone is not scientific completion.

Codex's summary is not proof: actual source and diff must be reviewed. If the
branch and HEAD have not moved, work remains local/proposed rather than
implemented on the branch. The frozen [CODEX contract template](templates/CODEX_CONTRACT.md)
instantiates this policy.

This record does not own farm paths, user preferences, memory maintenance, or
detailed farm packaging commands.
