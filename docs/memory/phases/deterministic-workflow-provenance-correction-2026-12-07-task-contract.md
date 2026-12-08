# Bounded deterministic workflow provenance correction

## Objective and identity

Correct the existing workflow utility's false production provenance and adjacent
admission/retrieval validation, without changing physics or replacing established
production infrastructure. This is the one implementation contract for this
correction. It does not commission Joint D/U3/U5 implementation or a farm run.

Authoritative repository: `https://github.com/trottar/lt_analysis/tree/test`.
Observed local and live test HEAD: `c52032191497192fc01d14c95945ad88d6ad372f`.
Re-establish identity and preserve the actual dirty checkout before editing.
Read AGENTS, CURRENT, MEMORY, CURRENT_HANDOFF, USER in order, then applicable
maintenance and workflow references. CURRENT alone owns scientific NEXT.

Starting pending utility SHA-256:
`157011b21e259809bce49b8e56e106208eca7c27693e386cc0c05380c074ed2f`.
Starting test SHA-256:
`59a8566a48ba8fb0f62d356b684b741ea4e9736b58a39a134795413e699ec03b`.
These are uncommitted postimages, not published HEAD blobs. The accompanying
correction audit ZIP records the complete opening state, prior implementation
diff, independent counterexamples, execution map and memory-only correction.
Do not reset or discard pending work to obtain a clean tree.

## Allowed files and frozen scope

Source changes: `tools/kaonlt_workflow.py`, `testing/test_kaonlt_workflow.py`.
Memory reconciliation only as required for accurate interface/limits:
`docs/memory/decisions/deterministic-workflow.md`, `docs/memory/TOOLS.md`,
`docs/memory/COMMUNICATION.md`, `docs/memory/CODEX.md`, and regenerated
`docs/memory/manifest.json`. Keep this contract as the task specification.
Do not create another workflow framework, competing state record, task contract,
new general-purpose provenance utility or new mandatory approval tier.

Freeze all scientific source, launcher, existing owners, checkers, profiles,
collectors and scientific memory state, including CURRENT, MEMORY and handoff.
If existing original evidence cannot establish a required field, stop that
unsupported admission with the exact missing invariant. Report the smallest
provenance-only owner extension separately; do not silently expand this scope.
Do not weaken historical source pins or claim old owners are ready for new
scientific procedures merely because their orchestration can be reused.

## Before and after

Before: `ingest_result` checks status flags and source, builds output declarations
with `sha256=None`, assigns `producer=published.commit` and `cohort=request.id`,
then hashes whatever named files exist. It ignores original artifact inventories,
attempt/config identity and native ZIP contents. `packet_read` validates those
self-created file identities, so it accepts the misattribution. Existing positive
tests even accept non-ZIP bytes as returned.zip. Scientific NOT VERIFIED does
not undo false producer labels.

After: provenance claims derive from and are checked against preserved original
owner/producer/checker/collector evidence and returned bytes. Requests express
expectations, never manufacture facts. Unsupported, missing, stale or conflicting
evidence stops the affected operation at the first failed invariant. No output
result, passing evidence review or scientific state advancement may survive it.

## Required bounded implementation

1. Define one explicit validation path in the existing utility, reused by
   ingestion, packet consumption/verify and evidence-review recording. Original
   evidence must be present in the packet, hashed and validated, not represented
   only by a status digest or newly generated boolean.
2. Bind reviewed/published software to actual execution owner and invocation,
   original producer source, attempt/run, kinematic/settings and effective
   scientific configuration. Check relevant existing receipt schemas/profile
   fields, not just a request id. Preserve distinct producer, execution-owner and
   collector identities: retrieval may use newer collector source than producer.
   Source equality alone cannot prove execution or cohort. Missing source/config
   binding is unsupported, never inferred from filenames or requested values.
3. Reuse existing owner status, companion-evidence identities, run summary,
   checker records, collector manifest and frozen-input/config evidence. Validate
   exact cross-record links, owner completion and zero child return code; child
   success with owner failure/incompleteness fails. Checkers must cover requested
   required artifacts/settings. A declaration that checks completed is insufficient.
4. Bind each returned role-relative file to the original verified inventory's
   path, byte size and SHA-256 before accepting it. For native scientific ZIPs,
   open and CRC-check the actual archive; validate native manifest completeness,
   required members, exact sizes/hashes and identity against owner/checker evidence.
   Reject duplicate, unsafe, missing or unexpected members according to the
   selected existing profile's inventory rules. Outer packet checks alone fail
   this requirement. Preserve evidence semantics; do not require irrelevant
   optional artifacts or invent a universal schema across unsupported owners.
5. Preserve historical expected hashes separately from observed hashes. Detect
   replacement after original owner checks, between validation and packaging,
   and during copying. Keep existing bounded streaming and exclusive/atomic
   destination behavior. Failure/interruption must not publish an accepted result.
6. Retrieval reads only exact requested retained files and necessary provenance
   evidence. Report supported original source/producer/cohort and distinguish
   verified from declared/unknown. Unknown historical checksum remains null;
   record current observed SHA separately. Unknown provenance may be delivered
   as explicitly unverified evidence for review, never promoted to scientific
   acceptance. Keep retrieval's collector distinct from the scientific producer.
7. Retrieval reports exact role-relative retention/availability gap and limits of
   observation. Bundle omission is not farm-file absence. Do not infer deletion
   or retention from local absence. No analyzer, cache/tape staging, recursive
   search, regeneration or new contract for already supported retrieval.
8. Validate output destination under an explicitly configured output role/root,
   including canonical path and unintended external link/alias cases, and reject
   existing/input/evidence collisions. Retain valid intentional configured root
   aliases. Do not introduce a farm-wide filesystem inventory or arbitrary
   command runner. Actual private values stay outside public source and packets.
9. Inspect archive_read/packet_read, record/evidence_review, result, retrieve and
   analysis input collection for the same declaration-as-proof error. Recomputed
   outer hashes or review digests must not make a forged/self-consistent packet
   valid. Review attestations remain attestations, not authenticated human identity
   or scientific truth. Do not claim cryptographic authentication from SHA-256.
10. Preserve interface where safe; adapt existing evidence automatically within
    the supported owner schema instead of requiring user-authored duplicate JSON.
    Keep one contract and one evidence transfer per necessary task. Avoid binding
    unrelated historical memory to otherwise unchanged scientific source; do not
    broaden this task into a source-snapshot redesign.

## Existing infrastructure and operational paths

Scientific production stays `run_Prod_Analysis.sh` -> `src/main.py` (or existing
iteration modes) -> existing cuts/normalization/binning -> existing extraction
and retained outputs. The audit execution map is evidence for this chain.
`-d` processes available low-epsilon settings after both epsilon captures and
stops before full high-epsilon extraction; it is not full production acceptance.
`-c` combines and continues. Ordinary launch can clean untracked work and mutate
links/model aliases. Do not run it during this task, including for help.

Existing `testing/run_e8_2_canonical_five_baseline_yield_gate.py` has attempt
identity, status, summary artifact identities and `verify_zip`; isolation and
companion-evidence delivery are in
`testing/run_e8_4_fix5_canonical_five_plot_gate.py`. Existing
`testing/collect_pion_hgcer_validation_bundle.py` supplies native manifests and
profile validation. Reuse evidence parsing semantics without importing a module
that can execute analysis or changing pinned profile scope. The bundle-only
`testing/package_pion_hgcer_validation_bundle.tcsh` remains an existing route
when applicable. Installed ltsep, interpreter, caller/config/path roles and actual
farm retention are runtime authorities; local source cannot establish them.

## Regression acceptance

Use disposable local fixtures and the exact source under test. No scientific
production is necessary. Reproduce the reported failure before correcting it;
the audit already demonstrates eight accepted invalid cases and a failed-owner
negative control. Add assertions that failed ingestion creates no result/output
and cannot record passing evidence review or advance scientific state.

Required negative cases:

- Successful owner with unrelated output; non-ZIP with all verification flags.
- Correct source/wrong attempt; correct attempt/wrong effective configuration;
  wrong source/kinematic/settings/owner/invocation; contradictory receipts.
- Substitution after owner checks and during collection/packaging.
- Missing inventory/manifest evidence or entries; wrong member size/hash;
  incomplete/duplicate/extra/unsafe archive members and corrupt ZIP data.
- Running, failed or interrupted owner; child zero while owner failed; missing
  checker/collector/ZIP completion evidence; bool masquerading as return code.
- Stale source/publication/review/result receipts; forged production records
  with recomputed outer manifest; unsupported original schema/identity gap.
- Missing retained file; incorrect historical hash; no historical checksum or
  producer evidence remains explicitly unknown rather than asserted proven.
- Output outside role root, external links/aliases, collisions with existing
  evidence/input, interruption before final publish; no partial accepted result.

Required positive cases:

- A realistic supported native bundle with complete original owner, attempt,
  invocation/config, checker/inventory and exact artifact evidence passes every
  consumption path; bytes and original identities survive independent replay.
- Targeted retrieval with verified historical evidence; retrieval with unknown
  historical checksum records the limitation and distinct observed checksum.
- Older scientific producer/newer reviewed collector remains distinct; valid
  configured root alias; supported established retrieval needs no new contract.
- A failed new utility blocks its own ingestion only; no CURRENT/NEXT rewrite
  and no demand to rerun an independently valid established scientific gate.

Run meaningful workflow regressions on Windows and Linux with exact interpreter
versions, skips and warnings reported. Check actual required farm Python from
the task's owner/environment reference. Python 3.9 grammar parsing is not Python
3.9 execution; if unavailable report NOT VERIFIED rather than claiming support.
Do not run or claim ROOT/PyROOT, farm, PDF or numerical-science validation from
synthetic checks. Existing memory-health checks must pass after allowed docs.

## Science and publication boundaries

Keep Joint D/W03/F120, approved U3/U5 requirements, no_empirical_residual,
signed data, subtraction ownership/order and iteration-zero freezing unchanged.
Preserve cuts, normalization, efficiencies, acceptance and bins; Method A
detached, Method B diagnostic; existing admission blockers remain in force.
CURRENT: U3/U5 and ordinary launcher integration remain the substantive NEXT,
followed by the approved matched colleague-yield/uncertainty comparison after
appropriate implementation/publication/runtime gates. No workflow-support phase
replaces it. Defer nonblocking improvements under the displacement alarm.

Codex changes locally and tests; ChatGPT independently reviews the actual diff;
the user alone commits/pushes; ChatGPT checks pushed relevant blobs and NEXT;
the user runs a narrow farm gate only when scientifically/runtime necessary;
ChatGPT reviews returned evidence. No commit, push, ref update, farm command or
run is authorized here. No detached substitute producer or automated rerun.

## Return evidence and stop

Return one ZIP with request/contract, opening/closing identity, complete actual
diff (tracked plus full untracked additions), before/after files, source hashes,
regression results and limitations, memory health receipt, role/size/hash
manifest and verified archive integrity. Separate correction delta from prior
pending implementation. Preserve original private evidence privately and include
only safe role-relative identities. Assistants do packet bookkeeping.

Health receipt includes exact CURRENT/MEMORY/HANDOFF byte counts, manifest
check and ordinary `tools/check_memory_health.py --root .`, classifying any
warnings. Stop at the first applicable failed invariant with exact file/line,
missing evidence and operation affected. Do not invent a workaround or broaden
the task. Recommended model: GPT-6.2 Extra High for this cross-record correction
and independent diff review; High suffices for a narrow subsequent known-schema
replay. Local success is not farm readiness or scientific admission.
