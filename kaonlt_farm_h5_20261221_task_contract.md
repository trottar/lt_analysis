# H5 | Bind a rendered retrieval to the exact synchronized packet

Work decision, 21 December 2026. Codex starts only when launched by the researcher. Recommended model GPT-6.2 High. Work owns independent review and documentation reconciliation. Only the researcher commits, pushes and runs the farm.

## Opening gate

Verify local test, origin/test and published test at 374f64bd17bc45823b4eef758e3e76969c722a49. H4 is SOURCE REVIEWED. Work matched its five published files and modes, checked the review packet against source and verified manifest and health. At opening Work observed 66 untracked entries before adding this contract and no staged or tracked changes. Preserve all pending work, this contract, the raw index, refs and other checkouts. Disable optional Git writes. Follow AGENTS startup in order and consult CURRENT references, MAINTENANCE, CODEX, COMMUNICATION, TOOLS and decisions/deterministic-workflow. Stop on a material conflict.

Only edit these tracked files.

- tools/kaonlt_workflow.py at 9ae18fe7e3dc263216e5bb5a7099d2c369a6f020
- testing/test_kaonlt_workflow.py at 18ef9fc88d886ff7d773d959c0ad5f78e67f56d6

## Reproduce before editing

In disposable WorkflowTests with mocked publication, make two independently reviewed and synchronized ordinary retrievals A and B from the same fixture with identical ID and source. Change only the input from run/native.json to run/other.json before preparing B. Supply different synthetic bytes for both. Work observed identical command text. With B supplied through the packet role and A's rendered output name, retrieve wrote payload/RETAINED/run/other.json. packet_read and check_source succeeded for B. The return accurately identifies B. The failed invariant is that executing A's rendered instructions can silently select B. Record this case and the matching A control. No real private data or remote execution.

## Required behavior

1. Bind each generated retrieval invocation to the exact synchronized packet admitted at render time using an independent literal SHA-256 digest in its quoted tcsh arguments. Reuse established packet identity helpers where appropriate. The digest must cover the reviewed packet including approvals and synchronization. Never derive the expected identity at execution from the selected file, its name, an ambient variable or the request ID.
2. Enforce that identity in the actual CLI and shared Python admission path before custody lookup, destination handling, collection or writing. Ensure validated members and collected request come from the checked bytes. Cover replacement between hashing and validation at both ends. A mismatch or malformed or missing required anchor must fail with an attributable diagnostic, CLI exit 2 and no output. Keep generated execution distinguishable from any supported unbound direct interface so dropping a required argument cannot silently select legacy behavior. Preserve legitimate direct use and historical replay without giving them new attestation credit. State the trust boundary explicitly. This protects an unchanged rendered invocation against packet substitution. It cannot authenticate an operator who rewrites the entire command.
3. Keep H4 workstation rendering independent of custody, with or without a supplied environment. Retain private role indirection, quoting, output naming and the existing retrieve admission point. No extra user step, persistent state, new wrapper or private values in portable packets. Preserve live publication, source, approval, operation and freshness checks, exact file confinement, producer and cohort checks, native companions and bindings, provenance limits and replay. No result schema change or new success claim.
4. Freeze production, run_Prod_Analysis.sh and debug, owners, resolver, ingestion including PermissionError, diagnostics, analysis, scientific interfaces and CURRENT's NEXT. No changes to installed packages or repository memory. No data discovery, regeneration, staging, publication or farm execution.

## Acceptance and return

- Test the public CLI and Python paths, using arguments actually emitted by command. Demonstrate A succeeds with an exact relocated copy, B fails under A's invocation even with the same ID, and B succeeds under its own invocation. Cover ordinary and native requests, missing and malformed anchors, packet replacement during checks and publication drift. Use tripwires for early custody access, verify no output on rejection and independently replay successful returns with exact bytes. Retain direct and historical controls and H1 through H4 regressions. Use a harmless tcsh argument recorder when available.
- Run the full workflow module and applicable shared regressions with Python -B. Compare failures against untouched HEAD. Record skips, limitations, git diff --check, tools/update_memory_manifest.py --check, tools/check_memory_health.py --root ., core memory byte counts, warnings, refs, raw index and pending inventory before and after.
- Return one verified actual-diff review packet outside the checkout with the unchanged contract in new_files, complete tracked changes, original and final identities, reproduction and control evidence, test receipts, source binding, privacy check and remaining limitations. Stop for Work review. If a frozen interface prevents the fix, report BLOCKED with the first failed invariant.
