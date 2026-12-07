# Proposed contract · Native-grid Joint D fit equivalence

**State** · For independent actual-diff and contract review. Implementation
starts only after user authorization, memory publication and synchronized
readback. The verified scientific source base is
`1d0733a535d2d521fd0ce2c0a9b966dc6ca384a1`. Record the exact starting HEAD
when activating this contract. Accept a successor only when the reviewed
memory checkpoint is published and `git diff` against the source base shows
no drift in the audited runtime, scientific owners, config, or fixtures.

**Recommended model and effort** · GPT-6.2 Sol, medium reasoning, standard
speed. Fallback GPT-6.1 Sol, medium. Scope is a pure numerical adapter and
deterministic parity tests.

## Scope and allowed paths

- Add `src/cuts/joint_d_fit.py` for the opt-in-ready pure numerical kernel,
  called explicitly by tests. Import existing numerical owners where
  possible.
- Modify `src/cuts/pion_component_fits.py` only if the candidate needs an
  internal explicit input policy to reuse the single-template weighted
  preparation. The historical call/default behavior is unchanged.
- Add `testing/test_joint_d_candidate_fit.py`. Use authenticated external
  review artifacts for data-driven parity, via a caller-supplied path in
  testing only. No mandatory external data dependency for routine small
  unit tests. Use `testing/fixtures/d2a_center_highe_t3_integration_seed.json`
  only as a separate existing source fixture where applicable. It does not
  establish Joint D parity.
- For warranted contract-result memory only, limit tracked paths to
  `docs/memory/CURRENT.md`,
  `docs/memory/phases/event-population-authority-2026-11-16.md`, and
  `docs/memory/manifest.json`. The review starter is this supplied
  standalone Markdown contract.

All other tracked paths are frozen, including `rand_sub.py`, fit ownership
outside the adapter, admission, transfer application, U1/U3/U5 production
integration, analysis drivers, launchers, configuration, iterations, cross
sections and acceptance. No default activation or runtime selector is in scope.
No new population, normalization, cuts, shape alignment, model family or
archive loader in production. No unit, mask, grid or binning changes.

## Before and after

Current ordinary calls retain their exact staged behavior and scalar outputs.
The new explicit candidate API takes aligned weighted spectrum operands,
template moments, authenticated support/geometry and the existing gauge and
constraint parameters. It returns fitted amplitudes, rank/feasibility
diagnostics, active control mask, fit-bin keys and the fitted pion control
and kaon-side pion spectra with support states. Provide no consumer fallback
to sequential results, Lambda-only when Sigma is absent, or fabricated
finite-weight treatment. Fit-quality, F120 and F280 diagnostics retain their
own provenance and roles. No accept/reject switch based solely on fit quality.

Maintain finite positive recorded Sumw2 in the corrected single-template
builder regardless of signed content. Unsupported zero/invalid variance
omission, bounded optimization, matrix/rank rules, anchors and Gaussian or
fixed gauge must match the release. Certify the three-component pion-control
nonnegative active face. Use the archived represented-objective exact
arithmetic on ambiguous cases, with exact inactive zero and verifiable
stationarity/dual feasibility. Preserve the original signal objective
including its conditioning on the preliminary neutron/SIDIS contributions
for the variance and retention construction. Freeze neutron and solve Delta,
SIDIS, Lambda and genuine Sigma simultaneously. Retain the reviewed box
bounds and joint retention-plane solve. With fixed-Lambda L27 remove the
fixed coordinate from the free solve. Report invalid, infeasible,
rank-deficient and unsupported states explicitly. Include no empirical
bias correction, SD inflation, denominator floor or post-fit clipping.

## Deterministic acceptance

1. Authenticate `KaonLT_Corrected_Statistical_Model_Uncertainty_20261204.zip`
   (SHA-256 `3c09e4d16be73730f1af4af1413fae52b358fe765ebedb2c0454e32840d09623`),
   its complete manifest and the operand archives in the audit. Reuse the
   existing archive member and source bindings. Complete parity on all 15
   parents times four selected models. Compare exact fit-bin keys, rank,
   zero-component mask, availability and physical decision states, the
   ordered control N/Δ/SIDIS and kaon N/Δ/SIDIS/Λ/Σ coefficients, fitted
   all-MM C/D, retained model placement and objectives. Benchmark arrays
   remain sealed. Compare finite values at absolute and relative tolerance
   no looser than `2e-10 + 2e-10*abs(reference)` in the reviewed units.
   Fail on changed support or unexpected nonfinite values.
2. Verify the two source-supported unit-invariance witnesses at scales
   `0.001, 1, 1000` and complete required nominal comparisons in equivalent
   units. Draws 62/MM 34 and 103/MM 36 certify exact denominator zero.
   Their affected child slots and integration support are the archived
   reference. Include a distinct Center/low t2 positive-small witness which
   stays positive. Check structural emptiness and actual signed
   zero-content positive-Sumw2 cases independently.
3. Cover coupled-retention active/inactive cases, Gaussian and fixed
   Lambda, finite inactive SIDIS at exactly zero, nonpositive or
   missing variance, missing Sigma, incompatible shape/key, rank-deficient
   control/signal designs, infeasible bounds and unsupported MM. Record
   all support flags alongside numbers so a parity check cannot select only
   successful fits.
4. Run `testing/test_joint_d_candidate_fit.py` and existing
   `testing/test_signal_protected_pi_delta_fit.py`,
   `testing/test_kaon_sidis_original_support.py`,
   `testing/test_t_bin_pion_parent_integrity.py` and
   `testing/test_kaon_data_coordinates.py`. Record ROOT skips distinctly.
   Evaluate unchanged default (without the candidate policy argument)
   for exact reproducible state/numerical output parity against the anchor
   base before claiming preservation.
5. Record fixture identities, per-parent errors and exact state-by-state
   comparison, all failures/skips, working tree and index before/after,
   actual diff with intended additions, and manifest/health if touched.
   Stop at independent review. No staged files, commit, push, actual
   ROOT/farm, synthetic replacement for missing evidence, or later contract.

The wider candidate sequence requires separate reviewed contracts and formal
gates. Completion here establishes native-grid numerical equivalence only.

