# Deterministic KaonLT workflow

## Provenance limitation established by the December 7 correction audit

The published containment at `6762000ff8493b33d896e291495580b600d07bdb`
is independently source-reviewed within its bounded scope, as supplied by the
user. The continuation replaces universal production rejection with a native
adapter for `testing/run_e8_4_fix5_canonical_five_plot_gate.py` and its existing
`e8_4_fix5_canonical_five_owner_gate_status/v1` receipt, run summary and generic
collector manifest. The adapter was published in
`0e0efb3bbe0325d3dd02164a893d90b8f699038e`. Publication and local fixtures
do not establish farm readiness or scientific acceptance.

### Coverage of the published interface

Production preparation rejects unsupported owners, modes, argument layouts,
checker and collector declarations, and incompatible return routes before
writing a review packet. Only the native full route above supports production
commands and success admission. Ordinary debug remains available separately
through an applicable reviewed owner. A missing packet adapter describes
tool coverage, not a failed run.

Use `diagnose --environment ...` with either a production packet (`--packet`)
or an explicit `--owner` and available independent expectations
(`--source-commit`, `--attempt-sha256`, `--request-id`). Supply only named
originals. Each of `--status`, `--terminal`, `--log`, `--bundle` and
`--run-summary` takes a private role and relative path. Native failures can
leave the original artifact-root status without delivered companions.
The separate direct owner keeps its final status outside the ZIP in the
sibling attempt directory. Its receipt supports diagnosis only.

For an unsuccessful synchronized canonical-five production attempt, use
`diagnose --packet ... --environment ... --output ...` with the named
originals above. Choose a fresh ZIP under `BUNDLE_ROOT`. Keep it private
because originals can contain local paths. Never supply the environment
file as evidence. Status, terminal and run summary each have a 32 MiB
limit. Logs and partial bundles stream separately. Return a complete
success through `result`.

Run `replay-diagnosis --archive ... --packet ...` offline with the exact
synchronized packet held independently. Replay checks archive integrity
and recomputes the diagnosis. It cannot authenticate the producer or grant
success or review credit. Terminal-only evidence remains unbound.

For a failure before the child starts, supply the captured terminal output
with `--terminal`. Include the original status if this attempt saved one.
A rejected packet may have no status. An initial collision leaves an older
attempt's status in place. Never attach that file to the rejected attempt.

Read `terminal_error` and any cleanup or storage error separately. The
terminal stage describes the attempted operation. The last recorded stage
comes from the saved status, which can still say running if the failure
update did not reach storage. Terminal evidence alone cannot establish
attempt identity or supersede the saved record.

The canonical-five owner checkpoints the child outcome before checking
the ordinary checkout and installed resolver. An exit of zero still requires
both checks and completion markers. An exception or interruption supplies
no exit code. Read the first failed check separately from the last recorded
stage and any later preservation errors. If a status write fails, retain the
terminal output alongside the last saved status.

When a native success receipt includes `child_boundary`, production ingestion,
native retrieval and replay require an exit of zero, both ordered checks
without errors and matching successful preservation records in the status
and run summary. Historical v1 receipts without this field retain their
existing checks.

Read the JSON classification, attribution, missing roles and uncertainty
together. A zero diagnostic exit means a report was produced. A missing
original identity differs from an omitted delivery. Contradictory timelines
cannot establish the first failure. Diagnosis grants no review or admission.
A direct owner's original status may follow another schema. Determine
compatibility before commissioning a run under [COMMUNICATION](../COMMUNICATION.md).
Keep independent direct evidence in its original schema. The canonical-five
owner scans the completed analysis log in bounded reads and binds its
original bytes to the run summary and delivery receipt. Keep the whole log
unchanged, including line endings. Ingestion, native retrieval, replay and
evidence review stream the exact `native/result/analysis.log` member and
verify its byte count and SHA-256. The 32 MiB metadata limit still applies
to the status, run summary and other metadata. Verify available disk space
and transfer scope before packaging large logs.

Unsupported owners and incomplete evidence still stop admission. In particular,
the E.8.2 baseline-five owner never records the final ZIP's original SHA-256 and
byte size: `execute_gate` sets only `zip_verification_completed=True`. Admission
requiring that original outer identity stops with
`native_identity_missing:e8_2_owner_status.zip_identity.sha256_and_bytes`.
The smallest necessary provenance-only extension would record the already
verified final ZIP's path, SHA-256 and bytes in the original owner success status,
as E.8.4 already does. The scientific owners and profiles are frozen here; that
extension is reported, not implemented. This utility limitation does not fail an
independently valid existing scientific gate or authorize a rerun. The existing
[correction contract](../phases/deterministic-workflow-provenance-correction-2026-12-07-task-contract.md)
governs that December 7 correction only.

For retrieval, producer/cohort supplied in a request are declarations until
supported by original evidence. A newly observed hash proves the retrieved
bytes' current identity, not their historical producer. Use existing retained
artifact evidence and supported collectors first; ordinary supported retrieval
needs no new source-change contract. Collection records now retain
`historical_sha256` separately from `observed_sha256`; the compatibility `sha256`
field is observed identity. Without original native evidence, `provenance_status` is
`DECLARED / NOT VERIFIED`, even when a historical checksum matches: matching bytes do not authenticate a
producer. Retrieval output must be a new path under configured `BUNDLE_ROOT`.
The descriptions below document the bounded published interface, with native
production admission restricted to the supported original evidence schema.

`tools/kaonlt_workflow.py` implements portable handoffs and exact-file retrieval.
It uses only the Python standard library. It does not import physics modules,
execute production, commit, push or update Git refs. CURRENT retains the sole
scientific objective, blockers and NEXT. This procedure changes no science gate.

## Operations and responsibility

| Operation | Route | Required recorded reviews before a farm handoff |
| --- | --- | --- |
| analysis | Work analysis with exact source, context and supplied inputs | Work result review; no farm command |
| production | Approved Work procedure to Codex integration in the existing launcher infrastructure, independent diff review, user publication, synchronization, user-run existing owner | Work review, user procedure approval, diff review |
| retrieval | Exact existing retained files to Work; no analyzer, refit, rerender or cache staging | User request approval and applicable collector/source review |

Assistants create the task-specific request and use the tool; do not assign
repetitive packet bookkeeping to the user. Reuse applicable reviewed source
and evidence. The user alone publishes and runs the farm. A missing local
file calls for custody inspection/retrieval before new implementation or
regeneration. A workflow-only instruction never authorizes physics changes.

## One request and one portable packet

The request is a private JSON file, not a second active-state record. Required
fields are `schema: kaonlt_workflow/v1`, `id`, `operation`, `objective`,
`science_gate`, `model: {name, reasoning}` and `source_paths`. `science_gate`
identifies the applicable CURRENT gate; it cannot override it.

`source_paths` names the audited dependency scope as relative files/directories.
The tool also binds the five startup records and its memory/manifest controls.
List every intended untracked source addition in `new_files`. Optional
`contract` identifies the one repository task contract. `expected_outputs`
lists exact production outputs as `{role, path}` records, allowing both
ARTIFACT_ROOT logs/status and BUNDLE_ROOT returned ZIPs. A plain relative string
is shorthand for ARTIFACT_ROOT. Production requires a nonempty output list.
All actual path values belong in private external environment configuration.

Each `inputs` item has exactly `role`, `path`, `sha256`, `producer` and `cohort`.
Paths are exact relative names, never globs or recursive directories. Use a
known SHA-256 when available; null records that prior identity is unavailable.
The tool records the observed checksum separately and does not invent prior
custody. Producer and cohort declarations remain reviewable scientific inputs,
not facts inferred from filenames or a collector's source commit.

Local command forms, using task-selected paths and a discovered interpreter:

```text
<PYTHON> -B tools/kaonlt_workflow.py prepare --request <request.json> --output <packet.zip>
<PYTHON> -B tools/kaonlt_workflow.py verify --packet <packet.zip>
<PYTHON> -B tools/kaonlt_workflow.py check --packet <packet.zip>
```

Analysis requests with supplied inputs require `prepare --environment` so
the exact files are included. The environment JSON maps declared role names
to existing absolute directories. Packets carry role-relative locations,
checksums and producer identities, not external directory values.

Preparation runs existing memory health, captures source postimages and the
complete scoped tracked diff plus full untracked additions, and includes the
startup core in order. The ZIP is byte-repeatable for unchanged inputs. It
refuses overwrite. `verify` checks every member and rejects missing, extra,
duplicate, corrupt, traversal or symlink members. Large payloads stream in
bounded chunks. Archive integrity never establishes scientific acceptance.

## Reviews and publication

An external reviewer supplies a JSON receipt with the exact `request_digest`,
`source_digest`, `handoff_digest`, an `actor`, `status: PASS`, the required
named `checks` all set to PASS, and nonempty `evidence` entries containing
relative `reference` and `sha256`. These are attestations, not cryptographic
authentication of human identity or proof of the reviewer's judgment.
The tool verifies and embeds the actual evidence bytes; declarations without
matching supplied bytes cannot advance the packet.

| Gate | Required checks |
| --- | --- |
| work_review | inputs, procedure, result_limits |
| user_approval | requested_operation, scope |
| diff_review | actual_diff, complete_additions, source_chain, local_checks |
| evidence_review | owner_success, provenance, payload, presentation |

```text
<PYTHON> -B tools/kaonlt_workflow.py record --packet <packet.zip> --gate <gate> --receipt <receipt.json> --output <new-packet.zip>
<PYTHON> -B tools/kaonlt_workflow.py sync --packet <reviewed-packet.zip> --output <synchronized-packet.zip>
```

Record creates a new immutable packet and enforces applicable review order.
Evidence defaults to the receipt directory; `--evidence-root` supplies another
private root. Evidence review additionally binds `result_digest`, so it
cannot be replayed onto different returned files. No tool action automatically
creates a passing review.

After user publication, sync observes live origin/test with read-only
`git ls-remote` and compares exact relevant Git blobs/modes against the
reviewed postimages. The object must already be available locally; the tool
does not fetch or update refs. A new user commit can match a reviewed dirty
candidate without requiring the old precommit HEAD. Later ref movement requires
a fresh narrow synchronization, not a new physics study. Nonblocking memory
warnings retain the existing batching policy.

## Existing production owners and mode checks

A production request adds `production: {owner, argv, mode, chain}` and, for
native admission, `native: {attempt_sha256, configuration_sha256: {lowe, highe}}` inside
`production`. Each digest is SHA-256 of the tool's canonical JSON encoding of
`kaonlt_native_scientific_configuration/v1`, a closed scientific projection.
The former full-inpDict digest was rejected by the December 8 independent review:
execution timestamps and disposable worktree paths do not exist at approval time.
That P1 correction preserves the pending adapter's other safeguards and scope.

The projection is source-supported by `src/utility/background_config.py`:

| Projected science | Authority / original evidence |
| --- | --- |
| Q2, W, particle, epsilon | Existing fixed owner and `main.py` inputs |
| Requested cuts, binning counts and policies | Complete closed `resolve_analysis_runtime_config()` result and its validated hash, plus unchanged effective cut/policy mirrors persisted by `main.py` |
| Active profile and applicable optimizer settings | Complete `get_resolved_bg_profile_settings()` mapping; full-analysis and ledger copies must agree; common-epsilon policy mirrors remain bound |
| Subtraction mode, fallback, weight floor/clips and SIMC tree | Explicit input values or the named scalar defaults/aliases in the reviewed configuration authority |
| Alignment override | Entire recognized `pion_component_dynamic_alignment` input mapping; source-defined defaults remain bound by the authority hash |
| Scientific input identities | Explicit closed set of pre-existing run, epsilon, polarity, charge, efficiency and kinematic input fields from `main.py`; supplied independently from the approved cohort plan |
| Other source-owned configuration | Canonical SHA-256 of the complete reviewed configuration authority, also included in native source/blob checks |

Unknown runtime-policy or optimizer schemas fail closed; this is not a blanket
rule ignoring paths, timestamps or fields by name pattern. Actual fitted scales,
selected counts/edges and processing summaries are observations, not requested
configuration: `find_bins.apply_bin_proposal()` changes the actual NumtBins and
NumPhiBins after data are read. Full original JSON, summary, member and ZIP hashes
still bind those observations, runtime metadata and all scientific input records.
No original field is removed, rewritten or normalized to fabricate a match.

Assistants construct the expected configuration BEFORE invocation through
`native_expected_configuration(reviewed_root, epsilon, planned_inputs)`. It calls
the trusted local authority's existing runtime/profile resolvers and returns
`inpDict`, `resolved_optimizer_settings`, the closed `projection`, and `sha256`.
Approved cohort/normalization inputs come from the plan, never returned results;
unknown planned inputs must not be invented. Runtime observations are not inputs
to this constructor. External `LT_BG_PROFILE_SNAPSHOT_JSON` overrides are outside
this source-default constructor's supported scope and are explicitly refused.

The constructor reads no returned artifact and executes no owner/analyzer. Packet
consumption/replay does NOT import or execute authority code from the packet:
it validates source/blob identity, reads only the named scalar defaults via AST,
and applies the same data-only scientific projection to the original evidence.
This is a configuration/provenance comparison, not a new model/input scientific
freeze or acceptance gate.

`attempt_sha256` is SHA-256 of the independently expected original output path's
UTF-8 bytes. Assistants obtain that expectation from the approved invocation and
private environment roles; they never manufacture it from the returned receipt.
It distinguishes otherwise identical filenames/configurations at different
attempt locations without adding private expected path values to the request.
Moving retained evidence to another machine/root preserves the original identity;
the adapter does not equate historical farm custody with the transfer location.

The adapter carries the reviewed owner/profile/configuration-authority bytes in the immutable handoff
and checks their Git blob identities on consumption. It never imports or
executes the owner or modifies the historical source pins.

`chain` names the existing launcher, producer, checker, collector and invocation
source. All are included in the audited source scope. Owner must be a tracked
Python orchestration entry in testing with a literal COMMAND referencing
`./run_Prod_Analysis.sh`. The declared mode must agree with that command;
options must be declared by the owner's argument parser. Unsupported owners
or interfaces fail with a named blocker; no direct-launcher or generic-command
fallback is supplied.

The production argv names the existing owner's arguments and includes
`{SOURCE_COMMIT}`. Both operations recheck source, publication, reviews and
memory health before rendering a tcsh command. Rendering never executes it.

Production requires the private environment at preparation and rendering,
even with no declared inputs. The packet binds the interpreter, resolver,
repository, inputs and destinations. Rendering checks the resolved attempt
digest, declared relative suffix and fresh original and delivery names.
The owner rechecks the binding before storage admission and before the child.
Keep the rendered invocation private. Existing source pins, isolation checks,
validators and scientific admissions remain in force.

### Single invocation and private return

For a synchronized, execution-bound canonical-five request with its native
ZIP under `BUNDLE_ROOT`, use `command --packet ... --environment ... --with-return`
to render the private invocation. Without that flag the direct owner route
remains available. Only the researcher runs the rendered command. It reserves
the attempt, captures terminal output and invokes the existing owner once.
Keep the private reservation and originals for diagnosis. Never reuse the
attempt or delete a reservation to retry.

Read the JSON receipt alongside the exit code. When `return_status` is
`READY`, transfer only `transfer.path` (the outer `<stem>-return.zip`) and
check its byte count and SHA-256 against the private receipt. Keep the
synchronized packet independently for replay.

- `production` with exit zero carries the ordinary result for evidence review.
  A failed success check blocks transfer without diagnostic fallback.
- `diagnostic_only` keeps a nonzero owner exit. Use `replay-diagnosis` with
  the independent packet. Check `omitted_evidence` in the receipt. Originals
  without established ownership can be absent. Packaging grants no success
  or review credit.

If blocked, preserve the receipt, original files and first failure. A ZIP
on disk alone does not authorize transfer. Native generic ZIP publication
and integrated return publication require atomic no-replace support on the
target filesystem. Confirm this on the farm before claiming runtime support.

### Owner workspace

After admission and initial status publication, the canonical-five packet
owner uses a private workspace under the verified installed VOLATILEPATH.
It creates a full local clone for Git administration and detached analysis
and collector worktrees. The ordinary checkout remains the source for
publication and preservation checks. Allow space for the clone and concurrent
worktrees. The collector creates its effective profile exclusively in a
separate directory outside child scratch and checks its identity before
collection and cleanup. A refused cleanup blocks success. Preserve the
status and inspect the retained workspace before any manual cleanup.

For synchronized canonical-five production, the owner checks the launcher's
planned write destinations before lineage and again before child execution.
It checks the setup links, resolved output and log roles, skim directory
creation, SIMC links and named writable files, including the five model ROOT
files and their five histogram companions. The packet permits existing
read-only skim inputs outside volatile storage. It rejects isolated merge
because the merger can delete corrupt skims and the packet grants no such
authority. The preflight never repairs external links.

On a launcher_write_preflight or launcher_write_recheck failure, retain the
original status and terminal evidence. Review the failed role against the
installed resolver and actual link targets. A passing observation cannot
guarantee that paths stay fixed after the check or cover all dynamic writes.
Farm placement and execution still require independent runtime evidence.

For synchronized retrieval, the workstation can render `command --packet ...`
without a private environment or access to retained files. The quoted tcsh
roles refer to the execution host. Rendering checks the reviewed request and
applicable producer source. The generated `retrieve-bound` command includes
the SHA-256 of the exact synchronized packet. Run it unchanged. A byte-identical
copy may move. A missing, malformed or mismatched digest stops collection
before private role or output access. The check protects against selecting
another packet, even with the same request ID. It cannot authenticate a
rewritten command. Direct `retrieve` makes no claim of matching a prior render.
File availability remains unverified until collection on the host with custody.

Ordinary launch mutates state. `-c` combines and continues into analysis.
Ordinary `-d` avoids launcher git clean but still needs both epsilon capture
inputs. It finishes available low-epsilon processing and stops before full
high processing. The separately authorized comparison in [TOOLS](../TOOLS.md)
has a different completion check. Debug alone cannot validate full extraction.
The separate Python display flag is not this scientific execution mode.

## Exact retrieval and returned production evidence

Both commands recheck publication and require a synchronized retrieval packet,
the private environment file and a fresh output ZIP. Each reads only named files,
checks containment under the configured role, preserves producer/cohort
identities, verifies available prior hashes and detects changes while copying.
Neither runs analysis, scans unrelated trees, retrieves tape or regenerates
missing data. Missing files/hash mismatches stop before a result is published.

Optional `retrieval_evidence: {configuration_sha256: {lowe, highe}}` selects
native evidence checking for one exact retained ZIP with its three existing
companions. Its input producer must be the original full source SHA and its
cohort the canonical SHA-256 of the original `zip_identity` record. Matching
historical bytes and the supported original evidence are checked separately.
The result preserves the older producer/original collector and the newer
retrieval collector as separate identities. Preparation reads only the historical
owner/profile/configuration-authority Git blobs at the requested producer commit and requires them to
match the reviewed adapter source. Missing local objects or incompatible source
stop native retrieval; the utility never fetches or invents compatibility.
Without original evidence, ordinary
exact-file retrieval retains `DECLARED / NOT VERIFIED`, a null unknown historical
hash and the separate observed checksum; it does not promote a declaration.
Missing exact role-relative files stop collection, establishing only this
observation's availability gap, not farm deletion or global retention failure.

Existing profile-specific bundle owners remain authoritative for their scopes.
This exact-file collector fills named retained-file omissions; it does not
replace their science validators or weaken their profiles.

`result --packet ... --owner-status ... --environment ... --output ...`
packages supplied production outputs only. The supported native scope is one
exact ZIP in `expected_outputs` and its existing sibling `.log`,
`-run-summary.json` and `-gate-status.json` companions. Their names are derived
from the requested ZIP, without recursive discovery or user-authored duplicate
receipts. Native consumption validates original owner completion, source,
execution worktree, fixed analysis command, output-attempt identity, companion
hashes, per-setting checker coverage, original artifact inventory, frozen
candidate pins, effective recorded configuration, and the native collector
manifest. It checks CRC, closed member inventory, safe member types/paths and
exact sizes/hashes, including matches to the original owner's artifact records.
Independent collector check runs may have different timings and worktree paths;
each must retain its complete successful named-check inventory. No renderer,
physics checker or numerical calculation runs during this validation.

Original companion bytes are retained with the native evidence and included in
evidence-review binding. Runtime evidence can contain private original paths:
keep that original custody private; a public review bundle must contain only
safe fixture/source/role-relative receipts, never private runtime values.
Hash integrity does not authenticate an owner or reviewer.

The same validator runs at ingestion, packet consumption/verify and before
recording an evidence review. Copying rechecks source signatures and digests;
exclusive atomic publication leaves no accepted output on failure/interruption.
This route requires successful owner status,
matching producer source, zero child return code and completed artifact,
collection and ZIP checks. A successful child under a failed owner is rejected.
Private raw runtime logs/status remain original evidence; the packet records
the original status and linked companion evidence. Do not distribute private
runtime evidence as a public source-review artifact.
Result packaging and evidence review are separate operations.

On any failure return BLOCKED with the first failed invariant. Preserve failed
original evidence for diagnosis; no reflexive rerun or accepted result follows.
After two support gates without applicable evidence/action, apply the existing
science-gate displacement alarm. The packet is a handoff, not a new phase.

## Design principles and container feasibility

December 28, 2026. Reliable reproducibility and modularity are the governing
principles. The following release design is a target. It does not change
scientific decisions, authorize execution or establish runtime acceptance.

- **Reliable reproducibility.** An independent researcher should be able to
  rerun the frozen analysis without the original user's account layout.
  Preserve exact inputs, source, effective configuration, software identities,
  checks and failure evidence. Validate reproduction against the original
  outputs using approved scientific criteria. Record changed configurations
  or independent analyses as separate runs with the original input identity.
- **Modularity.** Keep environment resolution, kinematic selection, input
  verification, execution and result collection separately testable. Use
  private roles and installed ltsep for site paths, existing scientific
  configuration for analysis choices and a reviewed execution configuration
  for mode and isolation. Avoid duplicate authorities. Keep
  `run_Prod_Analysis.sh` definitive. A configurable interface does not extend
  the current owner's approved kinematics or debug coverage.

### Input preservation target

Integrate initial preflight into the launcher before cleanup, link setup or
analysis writes. Derive required inputs from the selected configuration and
actual producer and consumer code. Check data and dummy runs, ROOT files and
required content, simulation and matching normalization, calibration, cuts,
models and other dependencies as applicable. Report missing or conflicting
inputs together and stop without implicit staging or regeneration.

Automatically assemble or verify and reuse an immutable, self-contained input
bundle before analysis. Bind the run to the verified bytes. Document roles,
portable relative names, sizes, hashes, provenance, source and effective
configuration. Exclude credentials and private site settings. A manifest
alone cannot reproduce unavailable inputs. Keep the runtime image, input
bundle and results bundle separate. Link their identities in the run record
and retain the single operational return. Support independent reuse subject
to data permissions. Complete dependency coverage, size and offline replay
remain unverified.

### 5B assessment

**SOURCE VERIFIED.** The native owner isolates a volatile workspace, checks
planned writes and binds the interpreter and resolver. It still inherits
host dependencies. A container could constrain additional writes and preserve
software versions. The current execution checks bind Python, search paths,
ltsep and resolved destinations. A wrapper that changes them cannot assume
the existing approval transfers.

**INFERENCE.** Retain native execution as the reference. Defer deployment
until configuration, input inventory and native validation establish a
baseline. Consider an optional immutable Apptainer image with read-only
inputs and only approved private writable locations. Evaluate rootless
Podman for image preparation. Keep publication checks and return custody
with the host owner. Account for implicit mounts, caches and scratch.
Bind external CVMFS dependencies separately if used.

JLab's [scientific image reference](https://pages.jlab.org/scicomp/software/jlab-container-docs/background/scientific-code/)
describes an approximately 3 GB base with Python 3.11. The supplied farm
observations identified Python 3.9.25 and CVMFS ROOT 6.24.08 paths.
Discovery does not prove import compatibility. See also
[JLab storage](https://pages.jlab.org/scicomp/software/jlab-container-docs/background/container-engine-storage/)
and [Apptainer mounts](https://apptainer.org/docs/user/main/bind_paths_and_mounts.html).

**NOT VERIFIED.** Account-specific runtime availability, image size and
storage overhead, mount and alias behavior, atomic publication on farm
storage, native execution and numerical equivalence. Require independent
evidence before adoption. Never silently switch execution environments.

## Implementation and validation boundary

The user authorized this workflow implementation during the December 7 audit
continuation, explicitly freezing physics. Local deterministic regression
checks cover the recorded failure classes. Independent actual-diff review,
user publication and applicable user-run farm validation remain separate.
No packet or local test establishes ROOT/farm compatibility or physics closure.

The design uses complete payload inventories and checksum verification from
[BagIt RFC 8493](https://www.rfc-editor.org/info/rfc8493/) and the separation of
inputs, software and execution results described by
[Workflow Run RO-Crate](https://www.researchobject.org/workflow-run-crate/).
This small implementation does not claim full conformance to either format.
