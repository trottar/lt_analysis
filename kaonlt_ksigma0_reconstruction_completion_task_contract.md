# KaonLT KΣ⁰ reconstruction completion and lossless validation

Start at live `test` `8a952aab22c6f53162c079c504c5c05eb38de3f9` or an
independently verified memory-and-contract-only successor. Follow AGENTS and
the mandatory startup order. Recommended GPT-6.2 Sol Medium, Standard,
fallback GPT-6.1 Sol Medium.

The amendment owns this implementation. The original contract below records
the published reconstruction and integrity baseline and governs preservation.
Its earlier edit permissions and implementation instructions were consumed
by publication.

## Amendment at 8a952aab22c6f53162c079c504c5c05eb38de3f9

Implement the independently approved bounded historical evidence basis within
the existing `validate <JOB> --output <flat-Sigma-directory>` interface. The
three historical jobs entered the flat route before product-checksum capture
and stopped before validation. The user reports original JOB-local binaries
of approximately 174 MB each, original reconstruction macro/header pairs,
and runtime.json records binding each stem and ROOT 6.24.08. The original flat
ROOT, reconstructed ROOT and normalization sidecars were previously
inventoried. Actual artifact bytes, event parity and user custody confirmation
remain pending.

| Authorized historical JOB basename | Required stem |
| --- | --- |
| sigma0-job.dHFdP0 | Prod_Coin_Q4p4W2p74right_highe |
| sigma0-job.NF1Jr3 | Prod_Coin_Q4p4W2p74left_highe |
| sigma0-job.Bmtp3R | Prod_Coin_Q4p4W2p74center_highe |

Check the resolved historical JOB, exact stem, existing runtime identity and
original log/input/macro association. Use its original `JOB/worksim/<stem>.bin`
directly. Never follow the installation's mutable shared worksim link. Keep
the existing physically admitted flat destination, no-clobber checks and
hash-based change detection through publication. Keep strict producer-checksum
admission unchanged and default. Use an explicit, limited historical choice
within the existing validate command, with ordinary validation unchanged.
Failed, mismatched or malformed strict evidence is never eligible to fall
back to historical admission. A user custody confirmation or documented
equivalent must identify the original per-job set, including the specific
normalization sidecars, rather than being a blanket bypass. Do not invent a
new custody document format, receipt, producer stamp or recovery tool.

### Complete binary-to-raw check

Use the existing pinned SIMC Git source
`641b8c07182fd045fd8a5c007cdc1b71a418f3ce`: `NtupleInit.f`,
`results_write.f`, `util/root_tree/make_root_tree.f` and `froot.c`.
Confirm the effective Fortran ABI from the pinned build and retained framing.
The converter reads one integer*4 field count, one CHARACTER*16 tag per
variable, then one real*8 sequential-unformatted record for each field of
each event. The converter casts to real*4 and the C bridge defines the h10
branch names and types. Use the actual bridge's name handling. Require
unambiguous supported record-marker width and byte order, equal leading and
trailing lengths, exact payload widths, valid unique tag inventory and clean
EOF on an event boundary. Reject truncated, ambiguous, unsupported or
trailing data, partial events, invalid tags, schema and count mismatches, and
nonfinite values. Respect the converter's field and event limits and refuse
uncompared tails. Never infer ABI merely from the approximate 174 MB size.

Stream binary and raw h10 with bounded memory. Compare exact ordered branch
inventory, scalar types, every event's converted float32 value and entry
order, including native Weight. Apply the existing conversion and exact
comparison semantics, including signed zero where observable. Account for
all records and entries, corroborate the count against the unchanged
Ncontribute and report first mismatch coordinates. Check the original input
and native/reconstruction artifacts remain unchanged through validation.
Record present-day input hashes and conclusions as current evidence only.
Full event equality proves current event content and leaves original ROOT
container bytes and uncaptured historical checksums unknown.

### Reconstructed content, normalization and disposition

Reuse the pinned macro provenance, pre-generation runtime admission and
original generator, converter, reconstruction and ROOT probe logs. Check
that the original macro/configuration and runtime are coherent with the
derived branches. Preserve raw-to-recon membership/order, immutable values,
detector coordinates, signed t/MM/phi, weights, signed support/Sumw2,
downstream diagnostics and full clone identity. Where there is no independent
original reconstruction binding, verify the derived content against the
frozen reconstruction inputs and formulas under the admitted conventions.
Prefer existing retained evidence or a read-only comparison. Do not rerun
the generator, converter or reconstruction by default, overwrite a product
or claim derived parity from immutable-field equality alone. If additional
evidence is essential, report the specific missing branch or association
before any additional runtime work.

Require credible original custody or equivalent contemporaneous evidence
for the same-run normalization sidecar association. Cross-check reaction,
recoil, setting/input, generated/contributing counts and overlapping
`.hist/.gen/.geni` observables. Preserve original normfac and Ncontribute
exactly. Accepted binary rows do not recover historical trial luminosity or
generation-volume information. If event-content checks pass but sidecar
lineage is unresolved, report detached event-integrity diagnostics and
keep normalized admission BLOCKED. No accepted clone/receipt or consumer
binding follows from an incomplete or failed admission. Use the existing
owner rollback and receipt path for an admitted result. Its evidence fields
must distinguish present equality, supported associations and unknown
historical file lineage.

### Implementation scope, verification and handoff

Modify only `src/setup/validate_ksigma0_output.py`, focused regressions in
`testing/test_ksigma0_generation.py`, and warranted CURRENT, existing phase
and manifest updates. The published runner, ROOT entry macro, producer stage,
source pin, scientific inputs, cuts, normalization, signed diagnostic logic,
rollback and other workflow contracts are frozen. Extend the existing tests
with converter-format fixtures covering success, record and endian mismatch,
tag/type/value/order/count failure, clean versus partial EOF, changed original
bytes, wrong job/stem, missing sidecar custody and strict-path isolation.
Retain the existing native, downstream, ROOT surrogate and SIGTERM rollback
regressions. Report local tests, exact cumulative diff, memory health and
limitations for independent review.

After review, publication and pushed-state synchronization, validate existing
Right/high, Left/high and Center/high without regeneration. Require actual
weighted downstream results and review any flow or fit-input anomaly before
scientific binding. Only after all three high settings pass, run the ordinary
low-epsilon generation and validation route for Left and Center. Scientific
review then covers five settings and 15 parents. Stop this implementation
task before publication, farm execution, regeneration or scientific activation.

## Original published requirements for preservation

## Scope

Allow `src/setup/run_simc_tree` (Sigma branch only), one adjacent Sigma-only ROOT entry macro if needed, `src/setup/validate_ksigma0_output.py`, focused additions to `testing/test_ksigma0_generation.py`, and warranted CURRENT, existing phase and manifest updates. Use the existing downstream selection for bounded verification. Keep its production files frozen. If an allowed file cannot establish parity with the actual production predicates, return the exact blocker for review. Keep the flat native OUTPUTS routing, three-argument launcher, original model, ownership-only destructor change, CTP, converter, reconstruction mass and semantics, all production acceptance, cuts, weights, normalization, fit and subtraction logic unchanged.

## Reconstruction completion

The current ROOT CLI evaluates a macro/class expression returning an object. ROOT 6.24 TRint uses the evaluated value for batch status when no interpreter error or signal takes precedence. Farm logs end at the object for all three high-ε settings. The historical exit values were not captured.

Use an explicit Sigma-only success/failure result, for example an integer-returning ROOT entry point around the exact existing constructor. Ensure errors during macro loading, compilation or interpretation, reconstruction exceptions and signals remain failures. If using ProcessLine, check its interpreter error independently of the returned value. Success requires reconstruction to return and the same attempt's fresh, regular, nonempty, readable, non-zombie, non-recovered output to contain a nonempty h10 TTree. No unconditional exit zero, tolerated nonzero or log-string success. Preserve ROOT runtime identity admission, stage logs, real process exit evidence on failure, ownership and collision protections. Validate after reconstruction and require normal artifact and validator success for the complete owner path. Leave the ordinary legacy ROOT call unchanged.

## Native integrity and downstream support

The existing combined predicate wrongly demands all native t < 0 and MM > 0. The reconstruction uses signed invariant t and signed ROOT M(), and extreme ssdelta can produce nonphysical reconstructed momentum. Keep finite signed values exactly, including zero boundaries, in the native and complete consumer trees. Preserve every existing reaction/recoil, generator/converter/normalization count, finite scalar/branch inventory and type, Q²/W and phi definition checks, detector geometry/membership/order, Weight and exact iter_weight identity, Sumw2, source identity, collision and runtime checks. Do not silently reinterpret missing or nonfinite data, overwrite retained inputs, filter diagnostic rows out of the clone or use unit-weight fallback. A failed validator must not leave an accepted artifact or successful receipt. Keep scientific acceptance and binding false.

Under the existing validator result, report native support extrema for t, MM and ssdelta, and counts, positive/negative weight sums, signed and absolute Weight, and Sumw2 for the total, t >= 0, MM <= 0, their intersection/union, ssdelta <= −100%, and t < −100 or MM < −5 (diagnostic thresholds only). Include delta outside the existing SHMS window separately and cross-tabulate with t/MM flags and the extreme group so in-window extremes are visible. Check closure with disjoint groups and no absolute-weight or sign-cancellation shortcut. Keep native diagnostic thresholds distinct from acceptance.

## Parity and retained products

For the same-arm and same-ε configuration, exercise the actual `apply_simc_cuts` and `apply_simc_sub_cuts` route used by `load_kaon_simc_sigma0_shape`, including its existing HGCer-hole predicate and native −t/phi/MM binning. For the total and flagged groups, report rejection and retained counts/weight/Sumw2 for the broad and MM-window paths and, in the broad path, in-range MM, underflow and overflow. Verify representative cases locally with production predicates, including finite MM-only anomalies that the broad selection may retain and in-range ssdelta on an extreme row. Require retained-event evidence from all three high-ε samples before scientific use. If anomalous rows survive, trace their effect on in-range setting/parent/cell spectra, MM flows, normalization and fit inputs using existing behavior. Stop for scientific review if exclusion or safe handling is unverified. Do not introduce a new cut or hide flow content.

After independent actual-diff review, user publication and pushed-state synchronization, the user will use the existing interface `validate <retained per-stem JOB> --output <verified flat Sigma directory>` for Right/high, Left/high and Center/high. Bind each JOB's runtime.json, macro pair and logs to the matching existing raw, reconstructed and sidecar products, and use the same admitted ROOT/PyROOT. Verify originals before and after by hashes and preserve any old derivative. Right/high should reproduce 172,189 reconstructed entries and the supplied t/MM partition and extreme count. Missing provenance, collision, failed integrity or unexplained discrepancy stops the gate. This validator-only check does not execute or validate the new reconstruction entry point. After all three high settings pass the retained-input gate, the two low settings are the intended first real exercise of the corrected reconstruction stage. Review those outputs before five-setting/15-parent scientific assessment. Do not regenerate high settings.

## Focused verification and stop

Extend deterministic fixtures to cover the object-return failure scenario, explicit success reaching validation, interpreter error with a zero expression value, failed reconstruction, missing/stale/corrupt ROOT or invalid tree, and unchanged legacy invocation. Exercise finite signed t/MM anomalies, nonfinite rejection, joint/weight arithmetic, in-window delta anomaly, unchanged detector checks and complete clone parity. Distinguish shell/PyROOT stand-ins and actual ROOT evidence. Run focused deterministic tests, syntax and diff checks and repository memory health as applicable. Return actual diff with complete additions and test evidence for independent review. Stop. No staging, commit, push, facility access, regeneration, new runner framework, new model, or scientific activation.
