"""Explicit, detached native-grid Joint D numerical candidate.

No launcher or production selector calls this module. ``owners`` is the
existing pion_component_fits numerical namespace, supplied explicitly so a
ROOT-free array caller can use the same routines. Histograms are aligned
weighted operands (including flow and Sumw2), never normalized here.
The control objective and coupled signal solve follow the authenticated
December 4 corrected release, active.py and sigma_joint/joint_model.py.
"""
from copy import deepcopy
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.optimize import lsq_linear

PIONS = ("pi_n", "pi_delta", "pi_sidis")
DELTA, SIDIS, LAMBDA, SIGMA = (
    "pi_delta", "pi_sidis", "k_lambda_signal", "k_sigma0_signal"
)


class UnsupportedFit(ValueError):
    """A numerical support, rank or feasibility invariant failed."""


def _exact_control(a, y):
    columns = [[Fraction(float(v)) for v in a[:, j]] for j in range(3)]
    target = [Fraction(float(v)) for v in y]
    gram = [[sum(v*w for v, w in zip(c, d)) for d in columns] for c in columns]
    linear = [sum(v*w for v, w in zip(c, target)) for c in columns]
    for flags in product((False, True), repeat=3):
        ids = [j for j, flag in enumerate(flags) if flag]
        rows = [[gram[i][j] for j in ids] + [linear[i]] for i in ids]
        for i in range(len(ids)):
            pivot = next((j for j in range(i, len(ids)) if rows[j][i]), None)
            if pivot is None:
                raise UnsupportedFit("singular represented control face")
            rows[i], rows[pivot] = rows[pivot], rows[i]
            divisor = rows[i][i]
            rows[i] = [v/divisor for v in rows[i]]
            for j in range(len(ids)):
                if i != j:
                    factor = rows[j][i]
                    rows[j] = [v-factor*w for v, w in zip(rows[j], rows[i])]
        x = [Fraction(0)]*3
        for i, row in zip(ids, rows):
            x[i] = row[-1]
        g = [sum(v*w for v, w in zip(row, x))-b for row, b in zip(gram, linear)]
        if all(x[j] > 0 for j in ids) and all(g[j] >= 0 for j in range(3) if j not in ids):
            return np.asarray(x, float), np.asarray(g, float), len(ids)
    raise UnsupportedFit("no certified feasible represented control face")


def certified_control(a, y):
    """Certify all three nonnegative coordinates, including exact inactive zero.

    Ambiguous stationarity/dual feasibility uses rational arithmetic on the
    represented weighted objective, not a tolerance-based coefficient clamp.
    """
    a, y = np.asarray(a, float), np.asarray(y, float)
    if a.ndim != 2 or a.shape[1] != 3 or y.shape != (a.shape[0],):
        raise UnsupportedFit("incompatible control design")
    if not np.isfinite(a).all() or not np.isfinite(y).all():
        raise UnsupportedFit("nonfinite control design")
    scale = np.linalg.norm(a, axis=0)
    if (scale <= 0).any() or not np.isfinite(scale).all():
        raise UnsupportedFit("missing/nonfinite control design column")
    design = a/scale
    if np.linalg.matrix_rank(design) < 3:
        raise UnsupportedFit("rank-deficient control design")
    candidates = []
    for flags in product((False, True), repeat=3):
        free = np.asarray(flags)
        x = np.zeros(3)
        if free.any():
            x[free] = np.linalg.lstsq(design[:, free], y, rcond=None)[0]
        g = design.T @ (design @ x-y)
        error = 128*np.finfo(float).eps*max(
            np.linalg.norm(y), np.linalg.norm(design @ x), np.finfo(float).tiny
        )
        if ((x[free] > error).all() and (abs(g[free]) <= error).all()
                and (g[~free] >= -error).all()):
            candidates.append((x, g, int(free.sum()), bool((g[~free] > error).all())))
    if len(candidates) != 1 or not candidates[0][-1]:
        return _exact_control(a, y)
    x, g, rank, _ = candidates[0]
    return x/scale, g, rank


def _box(a, y, lower, upper):
    if np.any(upper < lower):
        raise UnsupportedFit("infeasible bounds")
    free = upper > lower
    result = lower.copy()
    if free.any():
        target = y-a[:, ~free] @ result[~free]
        fit = lsq_linear(a[:, free], target, bounds=(lower[free], upper[free]), method="trf")
        if not fit.success or not np.isfinite(fit.x).all():
            raise UnsupportedFit("bounded solver failure: " + str(fit.message))
        result[free] = fit.x
    return result


def solve_retention(a, y, lower, upper, names, budget, delta_integral, sidis_integral):
    """Solve the box, then eliminate Delta on an active retention plane."""
    a, y = np.asarray(a, float), np.asarray(y, float)
    lower, upper = np.asarray(lower, float).copy(), np.asarray(upper, float).copy()
    if (a.ndim != 2 or a.shape[1] != len(names) or y.shape != (a.shape[0],)
            or lower.shape != (len(names),) or upper.shape != lower.shape
            or not np.isfinite(a).all() or not np.isfinite(y).all()
            or not np.isfinite(lower).all() or np.isnan(upper).any()
            or min(budget, delta_integral, sidis_integral) < 0
            or not np.isfinite([budget, delta_integral, sidis_integral]).all()):
        raise UnsupportedFit("invalid retention operands")
    j, k = names.index(DELTA), names.index(SIDIS)
    if lower[j]*delta_integral+lower[k]*sidis_integral > budget+1e-12:
        raise UnsupportedFit("infeasible retention bounds")
    if delta_integral <= 0 or sidis_integral <= 0:
        if delta_integral > 0:
            upper[j] = min(upper[j], budget/delta_integral)
        elif sidis_integral > 0:
            upper[k] = min(upper[k], budget/sidis_integral)
        return _box(a, y, lower, upper)
    result = _box(a, y, lower, upper)
    if result[j]*delta_integral+result[k]*sidis_integral <= budget+1e-12:
        return result
    fixed, ratio = budget/delta_integral, sidis_integral/delta_integral
    use = np.arange(len(names)) != j
    design = a.copy()
    design[:, k] -= ratio*a[:, j]
    lower[k] = max(lower[k], (fixed-upper[j])/ratio)
    upper[k] = min(upper[k], (fixed-lower[j])/ratio)
    result[use] = _box(design[:, use], y-fixed*a[:, j], lower[use], upper[use])
    # Algebraic reconstruction on the plane, as in the released solver.
    result[j] = max(0., fixed-ratio*result[k])
    if abs(result[j]*delta_integral+result[k]*sidis_integral-budget) >= 1e-10:
        raise UnsupportedFit("retention plane reconstruction failed")
    return result


def _geometry(hist):
    return np.asarray([hist.GetXaxis().GetBinLowEdge(i)
                       for i in range(1, hist.GetNbinsX()+2)], float)


def _values(hist):
    return np.asarray([hist.GetBinContent(i) for i in range(hist.GetNbinsX()+2)], float)


def _stage(owners, target, shapes, config, kind):
    return owners["_fit_staged_anchor_templates"](
        target, shapes, "B" if kind == "pion" else "A",
        config["fit_min"], config["fit_max"], config["anchor_windows"], config["fit_order"],
        stage_amplitude_windows=config["stage_amplitude_windows"],
        stage_amplitude_modes=config["stage_amplitude_modes"],
        exclude_windows=config["exclude_windows"], n_passes=config["n_passes"],
        prior_scale_map=config["prior_scales"], joint_refinement_enabled=kind == "pion",
        validation_options={"oversub_sigma_tolerance": 2.}, context="joint_d_detached",
        kaon_sidis_experimental_support=None, input_policy="recorded_sumw2",
    )


def fit_joint_d(control, kaon, shapes, lambda_template, sigma_template, *, owners,
                pion_config, kaon_config, control_config, protected_config,
                gauge_window, amplitude_scale=1.):
    """Fit explicit aligned operands with existing owners and frozen parameters.

    ``owners`` binds existing numerical functions, without changing their
    globals/defaults. The caller owns selection, alignment, normalization,
    geometry/source authentication and the supplied gauge configuration.
    ``amplitude_scale`` converts the dimensioned control-prior floor for a
    change of observation units. No input or owner state is mutated.
    """
    out = dict(status="invalid", failure_reason=None, available=False,
               control_fit_bin_keys=[], signal_fit_bin_keys=[],
               control_rank=None, signal_rank=None, control_zero=None,
               control_coefficients=None, kaon_coefficients=None,
               C=None, D=None, control_support=None, transfer_supported=None)
    try:
        if sigma_template is None:
            raise UnsupportedFit("missing genuine Sigma template")
        histograms = [control, kaon, lambda_template, sigma_template]+[shapes[n] for n in PIONS]
        if any(h is None for h in histograms):
            raise UnsupportedFit("missing spectrum operand")
        edges = _geometry(control)
        if not np.isfinite(edges).all() or (np.diff(edges) <= 0).any():
            raise UnsupportedFit("invalid MM geometry")
        if any(not np.array_equal(_geometry(h), edges) for h in histograms):
            raise UnsupportedFit("incompatible MM geometry/key")
        if any(not np.isfinite(_values(h)).all() for h in histograms):
            raise UnsupportedFit("nonfinite spectrum content")
        if not np.isfinite(amplitude_scale) or amplitude_scale <= 0:
            raise UnsupportedFit("invalid amplitude unit scale")
        preliminary = _stage(owners, control, shapes, pion_config, "pion")
        initial = preliminary["diagnostics"]["staged_component_amplitudes"]
        names = pion_config["fit_order"]
        if set(names) != set(PIONS) or len(names) != 3:
            raise UnsupportedFit("incompatible control component keys")
        prepared = owners["_build_multi_template_fit_inputs"](
            control, shapes, names, pion_config["fit_min"], pion_config["fit_max"],
            exclude_windows=pion_config["exclude_windows"])
        out["control_fit_bin_keys"] = prepared["fit_bin_indices"]
        out["control_excluded_variance_keys"] = prepared["excluded_invalid_variance_bins"]
        if not out["control_fit_bin_keys"]:
            raise UnsupportedFit("no supported control variance bins")
        a = np.column_stack([prepared["template_columns"][n] for n in names])/prepared["sigma"][:, None]
        y = prepared["y"]/prepared["sigma"]
        if owners["_resolve_component_fit_mode_label"](pion_config["fit_mode"]) == "staged_plus_regularized_joint":
            widths = owners["_build_regularization_width_map"](
                names, initial, prior_scale_map=pion_config["prior_scales"],
                amplitude_floor=control_config["joint_refinement_amplitude_floor"]*amplitude_scale)
            for j, n in enumerate(names):
                width = widths.get(n, 0.)
                if np.isfinite(width) and width > 0:
                    row = np.zeros(3); row[j] = 1/width
                    a = np.vstack([a, row]); y = np.append(y, max(initial[n], 0.)/width)
        coefficients, gradient, active_rank = certified_control(a, y)
        d = dict(zip(names, coefficients))
        out.update(control_rank=int(np.linalg.matrix_rank(a)), control_active_rank=active_rank,
                   control_coefficients=np.asarray([d[n] for n in PIONS]),
                   control_zero=np.asarray([d[n] == 0. for n in PIONS]),
                   control_gradient=gradient, control_objective=float(np.sum((a@coefficients-y)**2)))
        den = sum(_values(shapes[n])*d[n] for n in PIONS)
        out["D"] = den
        stage = _stage(owners, kaon, shapes, kaon_config, "kaon")
        legacy = deepcopy(stage)
        legacy.update(H_k_lambda_simc_reference=lambda_template, H_k_sigma0_simc_reference=sigma_template,
                      k_lambda_simc_input_loaded=True, k_lambda_simc_reference_available=True)
        reference = owners["_apply_signal_protected_pi_delta_fit"](
            legacy, kaon, shapes[PIONS[0]], shapes[DELTA], shapes[SIDIS], lambda_template, sigma_template,
            {"pi_delta_signal_protected_fit": deepcopy(protected_config), "windows": {}},
            kaon_config["fit_min"], kaon_config["fit_max"], kaon_config["exclude_windows"],
            {"proton_cleaning_config": {"validation_windows": {"lambda_peak": gauge_window}}},
            "candidate", 0., context="joint_d_detached",
            kaon_sigma0_source_diagnostics={"normalized": True, "source_identity": {"role": "explicit_operand"}},
        )["diagnostics"]["pi_delta_signal_protected_fit"]
        early, con = reference["early_amplitudes_frozen"], reference["lambda_constraint"]
        out.update(lambda_constraint=con, preliminary_amplitudes=early,
                   staged_constraint_status=reference["status"])
        if con.get("amplitude") is None:
            raise UnsupportedFit("joint input unavailable: missing Lambda constraint")
        templates = {DELTA: shapes[DELTA], SIDIS: shapes[SIDIS], LAMBDA: lambda_template, SIGMA: sigma_template}
        free_names = list(templates)
        if con["applied_mode"] == "fixed":
            free_names.remove(LAMBDA)
        residual = kaon.Clone("joint_d_weighted_residual")
        residual.Add(shapes[PIONS[0]], -early[PIONS[0]])
        residual.Add(shapes[SIDIS], -early[SIDIS])
        retention = owners["_lambda_preservation_constraint"](
            residual, lambda_template, shapes[DELTA], con,
            reference["resolved_configuration"]["lambda_gauge_min_retention_fraction"])
        if retention["status"] in ("unavailable", "lambda_pre_delta_deficit"):
            raise UnsupportedFit("joint input unavailable: " + retention["status"])
        prepared = owners["_build_multi_template_fit_inputs"](
            residual, templates, list(templates), kaon_config["fit_min"], kaon_config["fit_max"],
            include_windows=[protected_config["fit_window"]], exclude_windows=kaon_config["exclude_windows"])
        keys = prepared["fit_bin_indices"]
        out["signal_fit_bin_keys"] = keys
        out["signal_excluded_variance_keys"] = prepared["excluded_invalid_variance_bins"]
        if reference["fit_bin_indices"] and keys != reference["fit_bin_indices"]:
            raise UnsupportedFit("incompatible signal fit-bin keys")
        if len(keys) <= len(free_names):
            raise UnsupportedFit("joint input unavailable: insufficient signal support")
        columns, error = prepared["template_columns"], prepared["sigma"]
        target = prepared["y"]+early[SIDIS]*columns[SIDIS]
        xx = np.column_stack([columns[n]/error for n in free_names])
        if LAMBDA not in free_names:
            target -= con["amplitude"]*columns[LAMBDA]
        zz = target/error
        matrix = owners["_compute_template_matrix_diagnostics"](xx, free_names)
        out["signal_rank"] = matrix["weighted_design_effective_rank"]
        if out["signal_rank"] < len(free_names):
            raise UnsupportedFit("rank-deficient signal design")
        lower, upper = np.zeros(len(free_names)), np.full(len(free_names), np.inf)
        if retention.get("a_delta_max") is not None:
            upper[free_names.index(DELTA)] = retention["a_delta_max"]
        if LAMBDA in free_names:
            k = free_names.index(LAMBDA)
            for label, bound in (("min", lower), ("max", upper)):
                fraction = reference["resolved_configuration"]["lambda_gauge_"+label+"_fraction"]
                if isinstance(fraction, (int, float)):
                    bound[k] = fraction*con["amplitude"]
            prior = np.zeros(len(free_names)); prior[k] = 1/con["effective_sigma"]
            x, y = np.vstack([xx, prior]), np.append(zz, con["amplitude"]/con["effective_sigma"])
        else:
            x, y = xx, zz
        integral = owners["_integrate_hist_range"]
        si = integral(shapes[SIDIS], *con["window"])
        di = retention["pi_delta_template_yield"]
        budget = retention["lambda_pre_delta_yield"]-retention["minimum_required_retention"]+early[SIDIS]*si
        if min(di, si) < -1e-12 or budget < -1e-9:
            raise UnsupportedFit("invalid retention geometry")
        beta = solve_retention(x, y, lower, upper, free_names, max(0., budget), max(0., di), max(0., si))
        p = dict(zip(free_names, beta))
        if LAMBDA not in p:
            p[LAMBDA] = con["amplitude"]
        c = np.asarray([early[PIONS[0]]]+[p[n] for n in (DELTA, SIDIS, LAMBDA, SIGMA)])
        numerator = sum(_values(shapes[n])*c[j] for j, n in enumerate(PIONS))
        supported = np.isfinite(den) & (den > 0) & np.isfinite(numerator)
        supported[[0, -1]] = False
        occupied = np.asarray([control.GetBinError(i) > 0 for i in range(len(den))])
        unsupported = occupied & ~supported
        unsupported[[0, -1]] = False
        out.update(status="success", available=True, failure_reason=None, kaon_coefficients=c,
                   C=numerator, control_support=den > 0, transfer_supported=supported,
                   occupied_control=occupied, unsupported_control_MM=unsupported,
                   signal_free_names=free_names, joint_objective=float(np.sum((x@beta-y)**2)),
                   physical_objective=float(np.sum((xx@beta-zz)**2)),
                   joint_retention_active=bool(abs(di*p[DELTA]+si*p[SIDIS]-budget) < 1e-9),
                   retention_budget=budget, matrix_diagnostics=matrix)
    except (UnsupportedFit, KeyError, TypeError, ValueError, FloatingPointError) as error:
        reason = str(error)
        status = "rank_deficient" if "rank-deficient" in reason else (
            "infeasible" if "infeasible" in reason else "unsupported")
        out.update(status=status, failure_reason=reason, available=False)
    return out
