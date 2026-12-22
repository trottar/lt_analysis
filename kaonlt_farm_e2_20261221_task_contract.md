# E2 | Keep the original pre-child failure when status storage fails

Work decision, 21 December 2026. Codex starts when launched by the researcher. GPT-6.2 High recommended. Work owns independent review and documentation reconciliation. Only the researcher commits, pushes and runs the farm.

## Opening gate

Verify local test, origin/test and published test at 706d6df56088fc9fce755c394945821e3427eb63. E1 is SOURCE REVIEWED. Work matched seven files and modes, manifest and memory health. Before this new contract the checkout had 66 untracked entries and no tracked or staged edits. Disable optional Git writes before the first observation. Preserve pending files, this contract, refs, raw index and other checkouts. Follow AGENTS startup in order, CURRENT references, MAINTENANCE, CODEX, COMMUNICATION, TOOLS and decisions/deterministic-workflow. Stop on material conflict.

Only edit these tracked files.

- testing/run_e8_4_fix5_canonical_five_plot_gate.py 70af38113718e331dc49aae2790cd117579ac931
- testing/test_run_e8_4_fix5_canonical_five_plot_gate.py aa410abdc13d4baedcce1b8d7b74fb33bd4491dd
- tools/kaonlt_workflow.py 4dec9002bf28abdf42dcd4558982022ab1487a29
- testing/test_kaonlt_workflow.py af03da6cc687b49546372efcdc05bde4d98d6405

## Reproduce before editing

Use disposable OwnerTests.exercise with cli=True, packet_edge pass and defects materialization and source_preflight separately. Capture the normal failure. Inject an OSError only when publishing the failed status. Work observed that execute_gate's outer status.update masked the primary exception. The last saved record remained running at candidate_materialization_verification or collector_source_preflight. Both terminal outputs reduced to the identical injected storage error followed by an owner status pointer. Work simulated the base persistence method in a temporary directory on Windows. Confirm with real atomic writes for preceding checkpoints on a compatible local filesystem.

Separately exercise packet entry rejection and dirty or stale checkout preflight. Work saw zero attempt files as intended. The diagnostic parser returned a null check for production_execution_binding_mismatch, production_invocation_packet_mismatch, production_invocation_transport_incomplete, dirty_gate_source, wrong_branch, wrong_head and source_not_observed_pushed. The dirty rejection also printed a raw path. Preserve useful cause identifiers without exposing private values.

## Required behavior

1. Preserve the existing admission boundary. Invalid transport, verifier, source, publication, arguments, inputs, destination or checkout must still fail before writing attempt files. No earlier GateStatus, fallback storage, automatic retry, alternate root or new command. Distinguish rejected admission from failure of the initial exclusive status write. Never claim an existing status belongs to a rejected attempt. Keep the original owner prefix usable by diagnose.
2. After admission and before the child, preserve the original check, known stage and failure when later failure reporting also fails. Preserve the earliest cause across intervening cleanup errors where they could mask it. Do not skip required cleanup. Keep the original atomic failed status when storage works. On storage failure, return nonzero and make the primary failure and subsequent storage error separately identifiable in captured stderr, with durable update unconfirmed. Do not trust in-memory mutations as saved evidence. No false child, completion, collection or success claims. Preserve freshness, path revalidation, exclusive publication and ownership. No change to the base Left/lowe owner.
3. Use bounded private-safe check identifiers and exception fingerprints for otherwise unknown causes. No private paths, raw arbitrary exception text, arguments or file contents in new terminal reports. Keep existing operation and terminal evidence interface. Make diagnose recover the separate check identities from explicitly named terminal evidence, alone and alongside the stale running status. Keep terminal-only evidence unbound. A running checkpoint is the last saved stage. Do not promote terminal text to a verified owner outcome or overwrite conflicting durable evidence. Preserve historical terminal parsing and diagnostic-only limits. No need to introduce a new file or schema for a pre-storage rejection.
4. Freeze E1 child and preservation behavior, successful v1 ingestion and replay, H1-H5 controls, direct and preflight-only compatibility, launchers including run_Prod_Analysis.sh and debug, resolver, science, CURRENT's NEXT and repository memory. No container, placement redesign, real analysis, package changes, publication or farm execution.

## Acceptance and return

- Use disposable synthetic fixtures and actual CLI entry points. Cover entry and source rejection, fresh initial write failure, existing status collision, ordinary admitted failure, both reproduced double failures, a pre-child binding rejection, cleanup masking and a failed progress write. Check actual saved bytes and terminal order, child and collection tripwires, private canaries, no unauthorized write or overwrite, nonzero exit and independent diagnosis. Include stale, missing, malformed and unrelated terminal/status combinations. Exercise successful controls and E1 regressions. Report simulated and real filesystem evidence separately.
- Run full canonical owner and workflow modules and affected shared checks with Python -B. Compare failures with untouched HEAD on the same platform. Report skips, platform gaps, git diff --check, tools/update_memory_manifest.py --check and tools/check_memory_health.py --root ., core byte counts and warnings, refs, index and pending inventory comparison.
- Return one verified actual-diff packet outside the checkout with this unchanged contract under new_files, complete tracked diff, preimages and postimages, reproductions, exact receipts, privacy check, source binding and remaining limitations. Stop at Work actual-diff review. Report BLOCKED with the first failed invariant if a frozen dependency prevents completion.
