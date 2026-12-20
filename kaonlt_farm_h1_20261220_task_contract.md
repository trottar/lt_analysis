# H1 | Check the farm handoff before review and distinguish failed returns

## Decision and start

Work prepared this contract for the researcher's explicit Codex launch.
Placement alone starts no work. Once launched, implement the bounded workflow
change locally and return the actual diff to Work. Recommended Codex model
is GPT-6.2 with High reasoning. Work owns interpretation and independent review.

Use the main `trottar/lt_analysis` checkout on `test`. Starting HEAD, origin/test
and published test must equal `df29d2a29f35aab45befefa76f64bfb7afa8716b`.
The parent is `4b838525eea2492862bdd2e206d2eb923d1344d2`. Its only changes
to reach this revision are 12 reviewed instruction and memory files.
Work saw zero staged and zero tracked changes, 65 pre-existing untracked
entries plus this new root contract. The separate detached checkout is on
the parent with five pending edits and 223 untracked entries. It has an
unpublished CLI, tests and memory edits. Do not switch to it, import its
changes or assume its interface is available.

Verify the branch, live and local revisions, index, pending paths and opening
bytes. Read the five startup records in root AGENTS order. Follow CURRENT's
applicable references, MAINTENANCE, CODEX, COMMUNICATION, TOOLS and
`docs/memory/decisions/deterministic-workflow.md`. Preserve all prior work.
Report discrepancies. Stop on a different base or an unresolved overlap.

## Scope and observed defect

Edit only the following two files. Opening Git blobs are given for comparison.

| Path | Blob |
|---|---|
| `tools/kaonlt_workflow.py` | `d14e38aa115f4f6130424387407b50175522ecd9` |
| `testing/test_kaonlt_workflow.py` | `738453d485594b39d6f01b0b1da904599f4ef579` |

This contract is a complete intended addition supplied by Work. Leave it
unchanged. Work reconciles the interface description and manifest after
actual-diff review, before publication. Freeze everything else, including
both farm owners, launcher, profiles, collectors, private settings, installed
ltsep, links, analysis code and outputs. Preserve all physics, cuts, weights,
configuration authority, uncertainties, normalization, acceptance and CURRENT's
sole scientific NEXT. Method A stays detached and Method B diagnostic only.

Today `prepare` checks declarations, launcher flags and option names.
`test_unsupported_owner_cannot_generate_production_command` reaches review
and synchronization before `command` rejects the owner. `ingest_result` reads
success fields before establishing the owner schema. A direct receipt can
therefore be mislabeled as a failed native run. No diagnostic reader exists.
Fix that first broken connection in the existing tool. Do not make an
unsupported request appear supported by renaming fields or changing modes.

## Required behavior

1. At production preparation, before writing a reviewable packet, establish
   one consistent answer for the actual owner, declared launcher and mode,
   argument layout, source dependencies, input and destination roles, checker,
   collector, success reader and diagnostic route. Reuse the existing source
   and invocation checks. Evaluate reviewed source as data only. Identify the
   first unsupported capability and affected owner or field, with expected
   and observed values where safe. Leave no output on rejection. Preserve
   precise existing reasons such as the E.8.2 missing original ZIP identity.
2. Apply the same decision wherever an old or altered packet could advance
   to review, publication synchronization, command generation, ingestion or
   replay. Recheck actual source, publication, inputs and receipts at their
   existing gates. Bind any added declarations to reviewed bytes or derive
   them consistently. Preserve valid supported v1 evidence. An old packet
   can be inspected without granting it new capabilities.
3. Select the reader by approved operation, owner and original schema before
   reading outcome fields. Keep success admission strict. Add a deterministic
   diagnostic-only way in the same tool to inspect explicitly supplied original
   failure evidence. Return one machine-readable report identifying the known
   request, source, attempt, schema, failed check and stage, child state and
   exit if observed, separate preservation errors, evidence sizes and SHA-256,
   missing roles and uncertainty. Distinguish failed, incomplete or conflicting,
   unsupported and transfer-incomplete evidence. Distinguish a recorded last
   stage from the first proven failure. Never infer a cause from exit code
   alone. Preserve a terminal error without inventing an attempt, status or
   log if the owner never reached safe storage.
4. Keep diagnosis separate from admission. Bind supplied records to the
   available approved source and attempt. Missing or contradictory bindings
   must be explicit and cannot establish attribution. Never follow a path
   embedded in a receipt to discover files. Use named files in supplied
   private roots, preserve original bytes, avoid disclosing private contents
   and stream large log identities. Diagnostic output must never create a
   success result, grant evidence review, authorize an invocation or permit
   partial artifacts to pass. No recursive search, retry or execution.

## Source map and boundaries

- Definitive launcher is `run_Prod_Analysis.sh`. Ordinary kaon `-d` needs
  both epsilon inputs for shared preflight, processes available low settings
  and skips high. A guarded comparison has different markers. Distinguish
  these from full, automated and iteration modes. Keep debug available for
  targeted use through a proven owner. Reject uncovered packet modes early.
  Never silently substitute a full run or treat a low marker as full evidence.
- The supported native packet route uses
  `testing/run_e8_4_fix5_canonical_five_plot_gate.py` as invocation owner
  and checker. Preserve `native_sources`, the exact five option/value pairs
  in `native_invocation`, commit and attempt binding, both configuration
  identities, reviewed materialization, profile and input lineage.
  The existing owner invokes the launcher and `src/main.py`, checks completion
  and products, then uses `testing/collect_pion_hgcer_validation_bundle.py`.
  Preserve `validate_native` and independent replay of the original ZIP,
  same-stem log, run summary and delivered gate status under
  `e8_4_fix5_canonical_five_owner_gate_status/v1`. A failure may leave
  only the original artifact-root status from `gate_status_path` in
  `testing/run_e8_4_fix5_left_lowe_plot_gate.py` and an optional log.
  Never require successful companion delivery for diagnosis.
- Compare the separately published direct owner at Git blob
  `41eca6cdff4b5f47e90b3b2b818dd4393c927381` in
  `testing/run_joint_d_production_gate.py`. Its reviewed repo, source commit,
  private environment and optional output lead through installed VOLATILEPATH,
  input hashes, isolated Git, overlay, caller probes and link checks to the
  same full launcher. It verifies products and the collected ZIP. Original
  `joint_d_production_owner/v1` uses `complete`, `stage` and
  `child_returncode`. Its sibling `.attempt/status.json` is external to
  the ZIP. A log and owner checks may be inside the ZIP on success.
  Inspect failures using their own fields. A direct success belongs to
  independent direct review. Report the missing packet adapter explicitly,
  even for a plausible success. Never treat that gap as a runtime failure.
  No new direct command, native success conversion or direct admission.
- The two existing owners already orchestrate execution. No new driver or
  approval tier. This is local compatibility and diagnostic work only.
  Do not claim farm readiness, guaranteed first-failure persistence, complete
  volatile isolation or large-log success replay. Review of private bindings,
  installed path resolution, every writer, release ordering and both existing
  32 MiB log limits remains necessary before relying on those features.
  Report unresolved producer gaps to Work. Do not modify owners to fill them.

## Acceptance and local checks

Reproduce the late rejection before editing. Use temporary fixture repositories
and synthetic or already supplied, nonprivate records. No real publication,
farm access, ROOT, launcher execution, analysis, external transfers or reruns.

| Case | Required observation |
|---|---|
| Valid native full request | Prepare, verify, ordered review, fixture sync, exact command rendering, native success and independent replay still work. |
| Unsupported owner, mode, command, missing checker, collector or either reader | Specific rejection before review, no usable packet or command. Exercise each defect independently. |
| Stale or forged packet, recomputed outer hashes, changed source or input | No bypass by skipping prepare. Maintain all downstream checks. |
| Direct success, wrong schema or missing external status | Distinguish unsupported adapter, conflicting identity and incomplete delivery from actual owner failure. |
| Pre-child failure, no log, nonzero child, zero child then failed verification, later cleanup error | Diagnostic report preserves the earliest supported finding, separate secondary errors and explicit unknowns. No success or review credit. |
| Interrupted or truncated status, mismatched source or attempt, preflight-only receipt, partial ZIP | Refuse success. Preserve diagnostic evidence without guessing a cause. |
| Large diagnostic log, unsafe path, alias escape, collision or input mutation | Stream valid evidence, reject unsafe or unstable copies, never overwrite. Preserve existing native size checks. |
| Analysis and named retrieval | Same operation, exact files and provenance. No production requirement, automatic rerun or fabricated historical hash. |

Run the full existing workflow suite with the discovered Python interpreter
using `python -B -m unittest discover -s testing -p test_kaonlt_workflow.py -v`.
Retain negative coverage when moving a failure earlier. Adapt setup for tests
that previously depended on an unsupported owner reaching later gates.
Use supported fixtures for unrelated downstream tests. Preserve independent
tests for old packets. Report platform-specific skips and failures exactly.

Run `python -B tools/update_memory_manifest.py --root . --check`,
`python -B tools/check_memory_health.py --root .` and `git diff --check`.
Report exact CURRENT, MEMORY and CURRENT_HANDOFF sizes and classify warnings.
No memory edits in this scope. Work regenerates and checks the manifest for
any later authorized memory change. Hard failures or material ambiguity block
the affected gate. Batch harmless warnings at the next checkpoint.

## Return and hard stop

Return opening and closing identities, index and pending inventory comparison,
the actual diff of both files, the complete new contract separately identified
as Work-supplied, before and after hashes, exact reproducer and checks,
environment, results, skips, remaining gaps and review location. Keep them
directly readable by Work. For portable transfer use the existing workflow
tool with the contract declared as a new file. Do not fabricate a production
request. Do not stage for review or include unrelated pending contents.

Stop before publication. If the required fix depends on a frozen owner, an
unresolvable baseline difference, a scientific choice or missing evidence,
return BLOCKED for that dependency with its first invariant and supporting
bytes. No workaround or scope expansion. Work independently reviews the actual
diff and reconciles the interface documentation. Only the researcher commits
and pushes. Work verifies the pushed candidate before any separately authorized
user farm operation and independently reviews the original return. Local
passing checks confer no runtime or scientific acceptance.
