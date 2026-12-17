# KaonLT user collaboration context

## Project working context

December 17 explicit correction: Joint D must integrate into the working
analysis. Preserve mature infrastructure unless a demonstrated scientific or
operational necessity explicitly justifies a narrow change. Never redesign or
extend the original `src/setup/mergeRootFiles.py` for Joint D, modify replay for
this profile, or require custom ROOT metadata in ordinary merged inputs. Use
the existing run-selection, charge, efficiency, normalization and cut owners.
The assistant owns the integration-design and review failure; speculative ROOT
autosave explanations are not established diagnosis.

KaonLT is a mature Jefferson Lab Hall C analysis. Do not restart its
architecture or reopen closed phases without concrete new evidence. Its
operational/runtime target is the Jefferson Lab Linux farm; ROOT/PyROOT, full
`main.py` behavior, and production procedure PDFs require farm evidence rather
than local-source assumptions. Discover the actual local interpreter and OS
for each task rather than treating workstation configuration as project truth.

## Collaboration preferences

When the user explicitly requests deterministic workflow implementation,
implement the operational controls and regression checks. A proposal or
downloadable procedure alone does not satisfy that request. Keep physics
unchanged when the scope is workflow-only; do not reinterpret permission to
implement handoffs, source synchronization or file retrieval as permission to
integrate an estimator or alter uncertainty treatment. The user reaffirmed
this boundary during the December 7 workflow audit continuation.

Use Work as the preferred environment for substantial offline KaonLT scientific development, numerical experiments, statistical validation, prototyping, and genuine-data diagnostic plots. Establish scientific feasibility and test failure modes before requesting farm-oriented integration. Use Codex for narrowly scoped tracked implementation changes when Jefferson Lab farm integration becomes necessary. Preserve independent source review, user-only Git publication, user-only farm execution, and applicable runtime validation. This separation is intended to minimize repeated costly farm attempts and speculative infrastructure development; offline tests never substitute for actual farm evidence.

For forthcoming E.8 quick-debug science, use **Left/lowe + Center/lowe**
together by default: adjacent low-epsilon runs are quick to analyze. Left/lowe
has restricted phi support; Center/lowe covers a wider phi range. Report actual
populated phi coverage and within-setting results separately; compare overlap
with acceptance and normalization limits explicit. Preserve earlier Left-only
conclusions as setting-local. This preference implies neither complete physical
acceptance, equal cross-setting normalization, pooled event populations nor
other-setting/high-epsilon analysis; preserve existing cuts and sources.

Use one narrow phase or fix at a time. Inspect actual source and diffs rather
than trusting summaries. Preserve frozen scientific interfaces unless the task
contract explicitly owns a change. Do not request information already present
in repository memory, supplied artifacts, or current source. Prefer the
smallest complete validation-artifact package needed for the question, and keep
source review explicitly distinct from farm validation.

Do not provide or authorize farm-run commands until the exact validation
bundle/profile required for that gate is ready, independently source-reviewed,
pushed, and pushed-state reviewed. Advance one workflow gate at a time; do not
provide commands for later gates before the current gate has passed.
Before a farm command, verify the complete tracked, reviewed, pushed, and
pushed-state-reviewed path from input authority through production/checking,
packaging, invocation, and returned artifact. Multi-step operations require a
tracked orchestration owner; otherwise farm readiness is `BLOCKED` and no
interactive shell sequence is provided. A single reviewed CLI may own a
complete direct operation. Codex and ChatGPT each report memory health after
substantial gates. Hard failures and material active-state/provenance ambiguity
block progress; record nonblocking warnings and batch correction at the next
checkpoint or milestone audit.

Repository memory exists to improve scientific throughput and prevent
regression; maintenance must not displace substantive physics work. The normal
loop brackets science and validation with memory checkpoints. ChatGPT
actual-diff review -> user commit/push -> ChatGPT pushed-state synchronization
review remains required so Codex, ChatGPT, and the farm use the same source.
Pushed-state review verifies identity, gate-relevant changed paths/blobs, and
CURRENT/NEXT continuity. Once synchronization passes and active memory is
materially accurate, proceed directly to the substantive gate; a push alone
requires no new source-change contract or broad memory reconciliation. Favor
early narrow runtime tests over prolonged speculative hardening. Record
nonblocking drift while continuing the active milestone, then batch cleanup
at meaningful milestones; standalone repairs require concrete active-state
ambiguity. See the [workflow decision](decisions/memory-bracketed-scientific-throughput.md).

After Codex completes a local source-changing task, ChatGPT must inspect the
actual diff before the user commits or pushes. If the diff is too large to
review comfortably in terminal output, Codex must provide an exact command that
writes one complete review bundle directly in the `lt_analysis` repository
root, using a clearly temporary filename such as `kaonlt_review.diff`, for the
user to upload. The review file must be removed before commit/push unless it is
explicitly intended to be tracked. Do not require manual terminal copy/paste or
staging merely to make a diff reviewable. A review bundle must include both the
tracked diff and complete `git diff --no-index /dev/null ...` representations
for every intended new/untracked file.

Tracked KaonLT analysis/procedure plots are implemented through the normal
source-changing Codex workflow and farm-rendered from repository source.
ChatGPT-generated/extracted plots are inspection aids only when explicitly
requested, never substitutes for tracked E.8 deliverables.

## Scientific output and correction requirements

The user's explicit October 22 correction identifies repeated assistant
farm-readiness approvals without representative environmental tests as an
assistant judgment failure, not a user farm-operation failure. Prioritize fresh
scientific throughput and concrete accountability. Do not repeat synthetic-only
farm-ready claims, reflexively rerun a failed owner or create recursive support
contracts. Record the first exact blocker, cover the supplied failure classes
and adjacent guards in the existing bounded repair, and state the unknown
installed environment honestly. See the
[incident](investigations/kaonlt-matched-cohort-farm-readiness-failure-2026-10-22.md).

Scientific tasks must produce the requested evidence. The user does not accept
multi-day support-contract spirals, historical PDFs or illustrations in place of
requested fresh farm results. After two consecutive non-evidence support gates,
stop new support work and apply the MAINTENANCE science-gate displacement alarm.
Preserve pending local work; inspect available source and contracts before asking
for genuinely missing information. A user correction requires an immediate
professional re-anchor and the shortest justified action, not rationalization.
A comprehensive durable memory correction must update the appropriate governing
records as well as the investigation; a standalone incident write-up is incomplete.
For source-changing tasks, supply the exact direct task-contract move command
using active external configuration and one short inline Codex launch prompt;
keep personal paths out of tracked memory. Authorized Work memory-only updates
need neither a Codex launch nor a farm operation.

### Work owns authorized memory updates too

Work can and should apply authorized repository-memory updates directly,
including the governing scientific objective, CURRENT, durable knowledge,
workflow preferences and accountability history. Do not hand memory-only work
back to the user as a Codex task or leave it proposed solely because it edits
tracked Markdown. No separate Codex contract/launch or farm run is required.
Read the required context, preserve pending work, make the bounded update,
review its actual diff, regenerate/check the manifest, run memory health and
deliver the requested ZIP/receipt. Source-changing implementation retains its
established Codex workflow. The user alone publishes or runs the farm.
The user explicitly clarified this on November 4 after the assistant wrongly
deferred the scientific-objective correction and supplied Codex instructions.

The December 7 correction reaffirms that Work directly edits authorized
repository memory, validates the on-disk diff and supplies the review ZIP
and receipt. A downloadable replacement patch and manual `git apply`
handoff do not fulfill that request. Claim creation, application and
verification only when each operation was observed on the actual bytes.

The user wants the existing `run_Analysis.sh` workflow, tracked as
`run_Prod_Analysis.sh`, operational tonight, December 7, 2026. Complete
approved Joint D uncertainties (U3 and primary conditional U5) and its
explicitly selected launcher integration in one bounded task. Preserve
review, publication and runtime gates. The ability to execute through
cross-section extraction is an operational requirement. The first scientific
task after the user's valid run with the colleague's cuts and kinematics is
to compare extracted central yields and absolute and fractional uncertainties
on matched settings, t and phi bins. State residual selection or normalization
differences. A cross-section comparison does not replace this yield comparison.
Then resume the established roadmap. Apply the existing science-gate alarm
immediately on repeated displacement or explicit correction.

### Scientific objective controls recommendations

The user's established objective is clean background-subtracted K+Lambda
data yields. Neither unity nor phi-flatness of data/SIMC is an iteration-zero
acceptance requirement; subsequent SIMC-model iterations address shape/magnitude
with the initial pion subtraction fixed (November 12 decision). Setting-local E.8 debugging and
historical parent sums are not the final combined experimental observable.
Before substantial Work, identify exactly how its new result advances this
objective under the approved six steps, whether the needed producer/cohort
inputs actually exist and whether the calculation can answer that physics
question. If the first input is known missing, identify it and stop that
comparison; do not authorize another report/study to restate the boundary.
Method A must use matched selected Local-t branches and the same SIMC
denominator; assess ratio shape, normalization, background validity and
uncertainties separately. Ratios cannot justify forcing background or SIMC
normalization. Existing safeguards must be applied before spending resources;
new documentation is not scientific throughput. See the existing November 4
accountability continuation. No numerical Work follows from this correction.

### Complete scientific requirements and distinct investigations

Keep these requirements together in scientific recommendations: physically
supported pion subtraction; close cleaned-data/K+Lambda-SIMC missing-mass
shape agreement in the actual Lambda window (peak and relevant tail); then
corresponding combined ratios used diagnostically at iteration zero; later
existing SIMC-model iteration addresses ratio shape/magnitude with initial
subtraction fixed, followed by existing L/T. Neither initial unity nor initial
phi-flatness is an acceptance requirement.
The experimental yield itself need not be flat. Integrated-yield agreement is
insufficient. Match selections, bins, resolution/acceptance and documented
normalization; keep supported shape-normalized diagnostics separate from
absolute yields. Shape/ratio agreement cannot alone prove purity or justify
tuning background or scaling SIMC. Full-MM plots do not replace signal-window QA.
Embed the relevant figures directly in scientific reviews,not only ZIPs,tables
or statistical summaries;apply the [complete presentation contract](decisions/lambda-mask-and-pion-decomposition-priority-2026-11-12.md#all-15-parent-mm-presentation-requirement).


Global / Local-t / Local-(t,phi) are the three model scopes; Local-t is selected,
not automatically production-adopted. Source-aware statistical fitting is a
separate promising investigation in the user's assessment, not Local-t's
definition/automatic extension or a fourth scope. Consult the detailed November
2-3 record before interpreting it: complete staged component refits changed
applied estimates and studied conditional coverage, variance, bias/MSE and
covariance; this did not establish universal superiority, truth or adoption.
Do not repeat source-aware fits or reopen model selection through memory work.

The primary pair is selected Local-t versus the SAME Local-t + Method A,
matched in source/cohort/fit/cuts/window/normalization and using the same initial
SIMC denominator. Assess both Lambda-window MM shape and ratio-versus-phi,
plus uncertainty/background validity. Historical Left/lowe yield shifts, parent
stability or attractive errors cannot substitute. Retain six presentations:
the primary Local-t pair and four historical Global/Local-(t,phi) before/after-A
comparisons. Method A remains detached/non-production; B diagnostic/excluded.

### November 3 explicit user correction: judgment before commissioning Work

Use mature existing methods and source. Verify prior scope, closed evidence,
the new observable and roadmap dependency before approving Work. Apply the
displacement alarm early. A report is not scientific progress, and a missing
file is not missing functionality. Avoid duplicate diagnostics, normalization
archaeology, model reselection and unsupported farm or source work.
The [accountability record](investigations/kaonlt-assistant-roadmap-displacement-2026-11-03.md)
preserves attribution and specific past failures.

### November 4 correction: inspect both epsilons before declaring missing data

For five-setting work, inspect both epsilons and each setting's retained
arrays, producer files and receipt. Distinguish missing local files from
global availability and exact cohort lineage. Continue admissible
comparisons. Preserve unavailable and sparse states, actual uncertainties
and branch ownership. A table with 135 slots is not 135 accepted results.

### Reusable testing tools instead of per-run rewrites

The user requests a modular testing environment in the existing test area:
accept new artifact paths, cohorts, settings and supported analysis options
as validated runtime inputs instead of rewriting scripts for each run. Begin
with the usual memory checkpoint and actual audit of generated Work-ZIP code;
use that audit and existing repository tools to scope infrastructure afterward.
Keep adapters, pure numerical checks and reporting separate; retain provenance,
signed/invalid/unavailable states, and diagnostic versus producer authority.
Do not bake workstation paths or change production physics to accommodate tests.

### November 5 meeting decisions and immediate priorities

The [November 5 records](investigations/kaonlt-assistant-roadmap-displacement-2026-11-03.md#november-5-meeting-continuation-acceptance-edge-interpretation-first)
own that meeting's observations, temporary priorities, and historical
comparison permissions. Reuse exact applicable producer evidence. The
October cohort rule applies only to that detached November 5 yield task.
Preserve separate shape/yield views, native edges, signed observations and
explicit empty or invalid support. Gray shading indicates genuinely absent
support. A visual reference supplies style, not numerical content.
Do not apply the normalization again, restore yield from unit templates,
invent fractional fills, impose calibration of unrelated runs or change
an accepted science priority merely to solve an offline artifact omission.

### November 12 presentation and scientific-priority decision

All 15 parent MM comparisons must use identical experimental/SIMC bin edges,
never coarse/fine overlays or fabricated fractional-bin information. Separate
unit-normalized shapes from original yield-normalized comparisons. User adoption
of the 67/135 exclusion mask does not establish production integration or runtime
acceptance. Prioritize the existing pion-control neutron/Delta/SIDIS decomposition
using accepted phase space, channel shapes/degeneracies and available constraints/
uncertainties; no unsupported positive kaon-side SIDIS lower bound. Preserve prior
source-aware work and formal Outcome B without restarting completed investigations
or replacing this priority with unrelated gates. Details are in the
[governing decision](decisions/lambda-mask-and-pion-decomposition-priority-2026-11-12.md).

### November 17 controlled-comparison review requirement

Require the same genuine existing fitter and frozen experimental/SIMC events,
scientific settings and downstream algorithms for independently new OLD and
CORRECTED fits; only population construction changes. Primary D1.a stays off.
Apply the complete [D2.a requirements](phases/event-population-authority-2026-11-16.md#november-17-binding-controlled-comparison-requirement).
Do not substitute historical fitted amplitudes, confuse total/pion-only/applied
backgrounds or defend disputed interpretation without checking source/forensics.
These failures belong to ChatGPT's task design and scientific-review judgment.
Missing Work ROOT/PyROOT establishes only local execution limits, not a need
for Codex or farm code updates. Prove the exact existing-code capability gap
before commissioning implementation. The prepared matched-arm contract is
DEFERRED; the user has not published it. Do not reuse earlier launch/push advice.
Retained NumPy data are scientific inputs, not unusable merely because the public
entry point imports ROOT. Inspect/reuse the existing numerical fitting routines
with a verified array interface in Work; preserve mathematics, stages, objectives,
constraints, uncertainties and policies. Do not require a ROOT session or farm
update before assessing this route, and do not claim equivalence or new results
until demonstrated. The user requests the next chat handoff only AFTER user
publication and independent pushed-state verification of this memory correction.

## Delivery preferences

All future ChatGPT-generated Work and Codex handoffs must include a task-specific
model and reasoning-effort recommendation. Balance scientific reliability,
implementation complexity and Plus usage limits. Escalate model capability or
reasoning effort only when the task warrants it.

For a source-changing task, ChatGPT provides exactly one standalone Markdown
**task contract**, placed in the repository, followed by one short **inline
Codex launch prompt** telling Codex to read repository memory and that contract.
The contract is the durable scoped implementation authority; the inline prompt
is only the launch instruction. Do not create a second standalone Codex-prompt
Markdown file unless the user explicitly asks. The contract file, not a shell
heredoc, is the normal transfer artifact. After Codex completes, ChatGPT reviews
the actual diff rather than accepting the Codex summary.

When ChatGPT generates the single task contract as a downloadable file, provide
the exact direct move command from the configured Downloads location into the
exact repository contract path, using active external environment values. Do
not ask the user to place it manually or insert unnecessary file-existence
checks when a direct scoped move suffices. Concrete personal paths remain
external and must not be stored in public repository memory.

For farm work, provide concise, exact instructions appropriate to the established
JLab environment, with reproducible commands and supplied paths. Preserve
cumulative context in durable repository records rather than giant
chat-continuation prompts.

Personal workstation, Downloads and machine-specific path values are external
environment/session configuration, not durable public repository memory. Use
the supplied active environment/ChatGPT Project configuration; never substitute
a guessed generic path. Ask only when a needed value is genuinely unavailable.

When the user identifies workflow, source-state, pathing, procedure, evidence or
task misalignment, stop extending that approach and follow root AGENTS'
professional re-anchor: re-establish identity, reread the startup core and
relevant CURRENT records, identify the exact error and resume from the earliest
valid gate. Preserve accepted work and closed phases; do not rationalize the
previous approach or invent a replacement without a concrete blocker.

Treat farm requests as safety-critical for an ordinary JLab user account, not
an administrator account. Every farm command must be valid `tcsh`, scoped to
the user's designated paths and the requested gate, and minimize changed
state. Do not prescribe privileged, scheduler, service, shared-filesystem, or
ordinary-checkout cleanup actions; any temporary-worktree cleanup must be
explicitly path-bounded and limited to the worktree created by the request.

For every completed local change set, include an exact, non-executed,
user-controlled Git handoff block with the scoped `git add`, `git commit`, and
`git push origin test` commands. State the exact changed paths and make clear
that the user reviews and runs those commands; Codex never commits or pushes.

## Boundaries

This record is stable collaboration context only; it is not a command
reference, execution-authority policy, farm procedure, active state,
scientific evidence, phase chronology, or source-identity ledger. See
[root AGENTS.md](../../AGENTS.md) for behavior and scientific boundaries,
[CURRENT.md](CURRENT.md) for active state, [TOOLS.md](TOOLS.md) for canonical
operations, [COMMUNICATION.md](COMMUNICATION.md) for farm delivery, and
[CODEX.md](CODEX.md) for source-changing workflow.

### Scientific explanation and presentation

Use introductory graduate-level explanations and physical terminology:
simultaneous fitting, sequential fitting, upper and lower fitting-window
variations, Lambda-constraint variation, experimental and finite-SIMC
statistical uncertainty, and background-model sensitivity. Keep IDs for
reproduction and curve identification. Preserve Steps 1–9 notation,
physical angular coordinates and original KaonLT plot conventions. Embed
relevant scientific plots from actual Work or project evidence.
