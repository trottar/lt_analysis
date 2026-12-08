# Deterministic workflow implementation contract

Starting source: `test` at `c52032191497192fc01d14c95945ad88d6ad372f`.
The user explicitly authorizes implementation of the deterministic workflow
and explicitly excludes physics changes. GPT-6.2 High is appropriate;
use Extra High for independent path-sensitive review.

## Objective and before and after

Replace prose-only handoffs with executable validation of one portable request,
source-bound review receipts, publication synchronization, exact retained-file
collection and complete archive verification. Preserve the existing production
launcher and its tracked owners. Generate a user command only after the
required recorded reviews and live publication/source checks. The new tool
never runs production, commits, pushes or supplies scientific admission.

## Allowed and frozen paths

Allowed: `tools/kaonlt_workflow.py`,
`testing/test_kaonlt_workflow.py`, `AGENTS.md`,
`docs/memory/TOOLS.md`, `docs/memory/COMMUNICATION.md`,
`docs/memory/CODEX.md`, `docs/memory/USER.md`,
`docs/memory/decisions/deterministic-workflow.md`, this contract and
`docs/memory/manifest.json`.

All scientific source, launchers, production owners, profiles, physics inputs,
configuration, cuts, weights, fits, uncertainties, yields, ratios, plots,
normalization, scientific CURRENT/NEXT and all scientific gates are frozen.
Preserve pending files and index. No staging, commit, push or farm execution.

## Required behavior and checks

Keep analysis, production and retrieval distinct. Bind receipts to request
and source content; reject stale or failing receipts and changed relevant
files. Record approvals as externally supplied attestations, not authenticated
human identity or automatic scientific acceptance. Check publication using
read-only remote observation and exact relevant Git blob/mode comparison.
Collect only explicitly named files under configured external roles; no
recursive scan, analyzer, cache staging or rerender. Verify every archive
member, reject extras/duplicates/traversal and refuse overwrite. Preserve
input producer provenance separately from collector provenance. Bind owner
success separately from child success. Keep private paths out of portable
packets and public documentation.

Exercise historical failure classes with temporary Git/filesystem fixtures:
source/memory drift, missing inputs, wrong hash, wrong cohort binding,
retrieval-to-production escalation, absent production ownership, bad review
ordering, failed owner with successful child, publication mismatch, aliases,
path escapes, duplicate members, corruption, unlisted members and preservation
of unrelated work. Run on available Windows and local Linux Python; no test
may claim ROOT or farm validation. Run manifest and ordinary memory health,
inspect the actual diff and prove scientific tracked paths unchanged.

## Delivery and hard stop

Deliver implemented source, complete actual diff/additions, before/after
files, test and integrity receipt, and a ZIP. Stop at independent actual-diff
review; publication and farm runs belong to the user. Missing required source,
approval, input or ownership produces the first named blocker, not a fallback.
This workflow task must not displace or mark complete CURRENT's scientific
objective. No further permission step is needed for this authorized local work.
