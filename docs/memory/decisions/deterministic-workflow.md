# Deterministic KaonLT workflow

## Provenance limitation established by the December 7 correction audit

The audit baseline accepted unrelated bytes, including a non-ZIP file, under
successful owner flags and assigned the requested producer/cohort. Its reader
also accepted those packets. The local containment correction removes that
assignment and makes both ingestion and packet consumption stop with
`production_provenance_unsupported:original_owner_attempt_config_inventory_binding_missing`.
There is no supported original-evidence adapter yet: production ingestion is
unavailable, including apparently valid bundles. This is containment, not full
completion of the positive production-ingestion requirement in the bounded
[correction contract](../phases/deterministic-workflow-provenance-correction-2026-12-07-task-contract.md)
or farm readiness. Independent review remains required. This limitation stops the
affected ingestion/admission operation; it does not block an independently
valid established scientific owner, move CURRENT's NEXT, or authorize reruns.

For retrieval, producer/cohort supplied in a request are declarations until
supported by original evidence. A newly observed hash proves the retrieved
bytes' current identity, not their historical producer. Use existing retained
artifact evidence and supported collectors first; ordinary supported retrieval
needs no new source-change contract. Collection records now retain
`historical_sha256` separately from `observed_sha256`; the compatibility `sha256`
field is observed identity. `provenance_status` is `DECLARED / NOT VERIFIED`,
even when a historical checksum matches: matching bytes do not authenticate a
producer. Retrieval output must be a new path under configured `BUNDLE_ROOT`.
The operation descriptions below document the candidate interface; production
result packaging described later remains unsupported, not an accepted route.

`tools/kaonlt_workflow.py` implements portable handoffs and exact-file retrieval.
It uses only the Python standard library. It does not import physics modules,
execute production, commit, push or update Git refs. CURRENT retains the sole
scientific objective, blockers and NEXT. This procedure changes no science gate.

## Operations and responsibility

| Operation | Route | Required recorded reviews before a farm handoff |
| --- | --- | --- |
| analysis | Chat to Work, with exact source/context and supplied inputs | Work result review; no farm command |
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

A production request adds `production: {owner, argv, mode, chain}`. Chain
names the existing launcher, producer, checker, collector and invocation
source. All are included in the audited source scope. Owner must be a tracked
Python orchestration entry in testing with a literal COMMAND referencing
`./run_Prod_Analysis.sh`. The declared mode must agree with that command;
options must be declared by the owner's argument parser. Unsupported owners
or interfaces fail with a named blocker; no direct-launcher or generic-command
fallback is supplied.

The argv list names the existing owner's arguments and explicitly includes
`{SOURCE_COMMIT}`. Supported external placeholders are `{REPO_ROOT}`,
`{ARTIFACT_ROOT}`, `{BUNDLE_ROOT}`, `{PACKET}` and `{ENVIRONMENT}`. Values are
rendered as quoted tcsh environment roles; shell snippets, substitutions,
history syntax and unknown placeholders are rejected.

`command --packet ... --environment ...` rechecks source, publication, reviews,
memory health and exact declared input files before emitting a user tcsh
command. It never executes that command. Existing owner preflights, source
pins, isolation, validators and scientific admissions remain in force.
Static declaration checks are not a substitute for independent owner review.

Ordinary launch mutates state. `-c` combines and continues into analysis.
`-d` avoids launcher git clean but still needs both epsilon capture inputs;
it finishes available low-epsilon processing and stops before full high
processing. It is neither read-only nor full-extraction validation. The
separate Python display flag is not this scientific execution mode.

## Exact retrieval and returned production evidence

The user-run `retrieve` command accepts only a synchronized retrieval packet,
the private environment file and a new output ZIP. It reads only named files,
checks containment under the configured role, preserves producer/cohort
identities, verifies available prior hashes and detects changes while copying.
It never runs analysis, scans unrelated trees, retrieves tape or regenerates
missing data. Missing files/hash mismatches stop before a result is published.

Existing profile-specific bundle owners remain authoritative for their scopes.
This exact-file collector fills named retained-file omissions; it does not
replace their science validators or weaken their profiles.

`result --packet ... --owner-status ... --environment ... --output ...`
packages supplied production outputs only. It requires successful owner status,
matching producer source, zero child return code and completed artifact,
collection and ZIP checks. A successful child under a failed owner is rejected.
Private raw runtime logs/status remain original evidence; the packet records
the status identity and required gate facts without publishing external paths.
Result packaging and evidence review are separate operations.

On any failure return BLOCKED with the first failed invariant. Preserve failed
original evidence for diagnosis; no reflexive rerun or accepted result follows.
After two support gates without applicable evidence/action, apply the existing
science-gate displacement alarm. The packet is a handoff, not a new phase.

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
