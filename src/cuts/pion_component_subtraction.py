#! /usr/bin/python

from __future__ import annotations

import json
import hashlib
import math
from copy import deepcopy

import numpy as np

from background_config import (
    PARTICLE_SUBTRACTION_MODE_COMPONENTS,
    get_proton_contamination_cleaning_config,
    get_pion_component_dynamic_alignment_config,
    resolve_particle_subtraction_fallback_mode,
    resolve_particle_subtraction_component_cleanup_validation_mm_max,
    resolve_particle_subtraction_component_fit_excluded_windows,
    resolve_particle_subtraction_component_fit_mode,
    resolve_particle_subtraction_component_fit_windows,
    resolve_particle_subtraction_component_postfit_scales,
    resolve_particle_subtraction_component_postrefine_scales,
    resolve_particle_subtraction_component_prior_scales,
    resolve_particle_subtraction_component_residual_shift_settings,
    resolve_particle_subtraction_component_stage_amplitude_modes,
    resolve_particle_subtraction_component_stage_amplitude_windows,
    resolve_particle_subtraction_mode,
    resolve_particle_subtraction_weight_clip_bounds,
    resolve_particle_subtraction_weight_denominator_floor,
)
from mm_background_subtraction import mm_background_weight_from_value
from root_histogram_ownership import clone_root_histogram, fingerprint_histogram_content_error


COMPONENT_NAMES = ("pi_n", "pi_delta", "pi_sidis")
KAON_SIGNAL_TEMPLATE_NAME = "k_lambda_signal"
KAON_SIGMA0_TEMPLATE_NAME = "k_sigma0_signal"


def joint_d_candidate_freeze(value):
    """Detach candidate records; arrays and mappings cannot be mutated by reuse."""
    from collections.abc import Mapping
    from types import MappingProxyType
    if isinstance(value, Mapping):
        return MappingProxyType({key: joint_d_candidate_freeze(item) for key, item in value.items()})
    if isinstance(value, np.ndarray):
        # An immutable bytes buffer prevents callers from re-enabling WRITEABLE.
        return np.frombuffer(value.tobytes(), dtype=value.dtype).reshape(value.shape)
    if isinstance(value, (list, tuple)):
        return tuple(joint_d_candidate_freeze(item) for item in value)
    return value


def joint_d_candidate_digest(value):
    """Bind provenance, geometry, moments and model configuration without rounding."""
    from collections.abc import Mapping
    def ready(item):
        if isinstance(item, Mapping):
            return {str(key): ready(val) for key, val in item.items()}
        if isinstance(item, np.ndarray):
            return {"dtype": item.dtype.str, "shape": item.shape,
                    "sha256": hashlib.sha256(item.tobytes()).hexdigest()}
        if isinstance(item, (tuple, list)):
            return [ready(val) for val in item]
        if isinstance(item, np.generic):
            return item.item()
        return item
    return _canonical_json_hash(ready(value))


def joint_d_candidate_population(population, *, require_tree=True, phi_count=9):
    """Exact native event aggregation, retaining original source/tree/entry keys.

    Multiplicity is a shared Poisson draw, so Sumw2 uses m*w*w, not (m*w)**2.
    The tenth phi slot is the unallocated outside-phi catchall; flows stay separate.
    """
    fields = ("bins", "phi", "w", "source", "entry") + (("tree",) if require_tree else ())
    if any(key not in population for key in fields):
        raise ValueError("candidate missing original event field: " + str(set(fields)-set(population)))
    arrays = {key: np.asarray(population[key]) for key in fields}
    n = len(arrays["w"])
    if any(val.shape != (n,) for val in arrays.values()):
        raise ValueError("candidate malformed event population")
    bins, phi, w = arrays["bins"], arrays["phi"], arrays["w"].astype(float)
    if (not np.isfinite(w).all() or not np.isfinite(bins).all()
            or not np.isfinite(phi).all() or (bins != bins.astype(int)).any()
            or (phi != phi.astype(int)).any() or ((bins < 0) | (bins > 101)).any()):
        raise ValueError("candidate invalid native event coordinate/weight")
    if phi_count not in (8, 9):
        raise ValueError("unsupported Joint D phi geometry")
    phi = np.where((phi >= 0) & (phi < phi_count), phi, phi_count).astype(int)
    mult = np.asarray(population.get("multiplicity", np.ones(n)), float)
    if mult.shape != (n,) or not np.isfinite(mult).all() or (mult < 0).any():
        raise ValueError("candidate invalid event multiplicity")
    trees = arrays.get("tree", np.full(n, None))
    keys = list(zip(arrays["source"].tolist(), trees.tolist(), arrays["entry"].tolist()))
    if len(set(keys)) != n:
        raise ValueError("candidate duplicate physical application within role")
    index = phi*102+bins.astype(int)
    def moment(weights):
        return np.bincount(index, weights=weights, minlength=(phi_count+1)*102).reshape(phi_count+1, 102)
    return dict(events=arrays, multiplicity=mult, index=index, keys=keys,
                signed=moment(w*mult), sumw2=moment(w*w*mult),
                positive=moment(np.maximum(w, 0)*mult), negative=moment(np.minimum(w, 0)*mult),
                absolute=moment(abs(w)*mult), count=moment(mult))


def apply_joint_d_candidate_parent(parent, populations):
    """Candidate-only signed C/D application; never enters the legacy policy.

    Undefined occupied normal bins remain NaN plus explicit support masks.
    Structurally empty contributions are exactly zero, including unsupported
    normal bins; this is an occupancy statement, not a contamination estimate.
    """
    if parent.get("estimator") != "Joint D/W03/F120" or parent.get("production_admitted") is not False:
        raise ValueError("candidate parent ownership/admission mismatch")
    if joint_d_candidate_digest(populations) != parent["population_fingerprint"]:
        raise ValueError("candidate stale population fingerprint")
    phi_count = np.asarray(parent["sigma_raw"]["values"]).shape[0]-1
    moments = {role: joint_d_candidate_population(populations[role], require_tree=role != "klambda_simc", phi_count=phi_count)
               for role in ("kaon_pre_pion", "physical_pion", "klambda_simc")}
    k, p, lr = (moments[role]["signed"] for role in moments)
    raw = parent["sigma_raw"]
    normalizer = float(np.sum(raw["values"][:, 1:-1]))
    lambda_normalizer = float(np.sum(lr[:, 1:-1]))
    if min(normalizer, lambda_normalizer) <= 0:
        raise ValueError("candidate invalid raw template normalization")
    result = {}
    for model in ("nominal_1.0", "W01", "W11", "L27"):
        fit = parent["models"].get(model)
        if fit is None or not fit["available"]:
            result[model] = {"available": False, "reason": "missing_or_unavailable_model",
                             "fit": fit, "Liso": None, "Vcount": None}
            continue
        supported = np.asarray(fit["transfer_supported"], bool)
        w = np.divide(fit["C"], fit["D"], out=np.full(102, np.nan), where=supported)
        occupied = moments["physical_pion"]["count"] > 0
        unsupported = occupied & ~supported[None, :]
        # The published native normal-bin application deliberately excludes flows.
        unsupported[:, [0, -1]] = False
        usable_w = np.where(supported, w, 0.)
        b = p*usable_w
        b[unsupported] = np.nan
        c = fit["kaon_coefficients"]
        sf = raw["values"]/normalizer*c[4]
        lf = lr/lambda_normalizer*c[3]
        # Accumulate the net signed coefficient per original event BEFORE
        # squaring. Expanding K^2 + B^2 - 2*K*B loses small positive variances
        # near cancellation. Distinct sources/trees never join by entry alone.
        grouped = {}
        overlap = 0
        for role in ("kaon_pre_pion", "physical_pion"):
            population = moments[role]
            for i, key in enumerate(population["keys"]):
                slot = int(population["index"][i])
                multiplicity = float(population["multiplicity"][i])
                coefficient = float(population["events"]["w"][i])
                if role == "physical_pion":
                    coefficient *= -usable_w[slot % 102]
                if key in grouped:
                    previous_slot, previous_multiplicity, coefficients = grouped[key]
                    if slot != previous_slot or multiplicity != previous_multiplicity:
                        raise ValueError("candidate shared-event coordinate/draw mismatch")
                    coefficients.append(coefficient)
                    overlap += 1
                else:
                    grouped[key] = (slot, multiplicity, [coefficient])
        variance = np.zeros((phi_count+1, 102))
        for slot, multiplicity, coefficients in grouped.values():
            variance.flat[slot] += multiplicity*math.fsum(coefficients)**2
        variance[unsupported] = np.nan
        result[model] = dict(available=True, C=fit["C"], D=fit["D"], W=w,
                             transfer_supported=supported, occupied=occupied,
                             unsupported=unsupported, K=k, P=p, B=b, Y=k-b,
                             Lfit=lf, Sfit=sf, Liso=k-b-sf, Siso=k-b-lf,
                             Lref=lr, Vcount=variance, shared_original_events=overlap,
                             flow_application="excluded; original K/P/template flows retained",
                             moments=moments, fit=fit)
    return joint_d_candidate_freeze(result)

# Application payloads are deliberately forbidden from carrying these
# fit-owned objects.  Renderers receive the component fit result explicitly.
FIT_OWNED_APPLICATION_PAYLOAD_KEYS = frozenset(
    (
        "H_pion_control_input",
        "H_pion_control_unscaled",
        "H_kaon_nosub_input",
        "H_pion_fit_step_overlays",
        "H_kaon_fit_step_overlays",
        "H_pi_delta_lambda_gauge",
        "H_k_lambda_simc_reference",
        "H_simc_shape_k_lambda",
        "H_simc_shape_k_sigma0",
    )
)
FIT_OWNED_APPLICATION_PAYLOAD_PREFIXES = (
    "H_pi_delta_protected_",
    "H_kaon_fit_",
    "H_pion_fit_",
)


def _canonical_json_hash(payload):
    """Return a deterministic SHA-256 identity for scalar provenance payloads."""
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _parent_fit_relevant_configuration(inp_dict, phi_setting=None):
    """Resolve only configuration that can alter a canonical-t parent fit.

    This intentionally excludes pair/run provenance and the downstream phi
    partition.  The object is retained verbatim in parent audit metadata and
    hashed into the physics identity below.
    """
    inp_dict = inp_dict or {}
    phi_setting = str(
        phi_setting if phi_setting is not None else inp_dict.get("phi_setting", "")
    )
    def _for_targets(resolver, *args, **kwargs):
        return {
            target: resolver(
                target,
                *args,
                inp_dict=inp_dict,
                phi_setting=phi_setting,
                **kwargs
            )
            for target in ("pion_control", "kaon_nosub")
        }

    return {
        "particle_subtraction_mode": resolve_particle_subtraction_mode(inp_dict),
        "pion_subtraction_scope": str(inp_dict.get("pion_subtraction_scope", "")).strip().lower(),
        "weight_clip_bounds": list(resolve_particle_subtraction_weight_clip_bounds(inp_dict)),
        "weight_denominator_floor": resolve_particle_subtraction_weight_denominator_floor(inp_dict),
        "component_fit_windows": _for_targets(resolve_particle_subtraction_component_fit_windows),
        "component_fit_excluded_windows": _for_targets(resolve_particle_subtraction_component_fit_excluded_windows),
        "component_stage_amplitude_windows": _for_targets(resolve_particle_subtraction_component_stage_amplitude_windows),
        "component_stage_amplitude_modes": _for_targets(resolve_particle_subtraction_component_stage_amplitude_modes),
        "component_prior_scales": _for_targets(resolve_particle_subtraction_component_prior_scales),
        "component_fit_mode": _for_targets(resolve_particle_subtraction_component_fit_mode),
        "component_postfit_scales": _for_targets(resolve_particle_subtraction_component_postfit_scales),
        "component_postrefine_scales": _for_targets(resolve_particle_subtraction_component_postrefine_scales),
        "component_residual_shift_settings": _for_targets(resolve_particle_subtraction_component_residual_shift_settings),
        "component_cleanup_validation_mm_max": _for_targets(resolve_particle_subtraction_component_cleanup_validation_mm_max),
        "pion_component_dynamic_alignment": get_pion_component_dynamic_alignment_config(inp_dict, phi_setting=phi_setting),
        "pi_delta_signal_protected_fit": inp_dict.get("pi_delta_signal_protected_fit") or {},
        "mm_min": inp_dict.get("mm_min"),
        "mm_max": inp_dict.get("mm_max"),
        "shift_mode": inp_dict.get("shift_mode"),
    }


def build_t_bin_pion_parent_identity(inp_dict, phi_setting, t_bin_index, t_edges):
    """Build the immutable ownership identity for one authoritative t parent."""
    inp_dict = inp_dict or {}
    canonical = inp_dict.get("canonical_t_binning") or {}
    pair_id = canonical.get("canonical_interval_pair_id")
    pair_hash = canonical.get("canonical_interval_pair_hash")
    require_pair = bool(inp_dict.get("require_shared_canonical_preflight", False))
    if require_pair and (not pair_id or not pair_hash):
        raise RuntimeError(
            "authoritative_t_bin_pion_parent_missing_canonical_pair_identity"
        )

    try:
        edges = [float(t_edges[0]), float(t_edges[1])]
    except (IndexError, TypeError, ValueError):
        raise RuntimeError("invalid_authoritative_t_bin_pion_parent:t_edges")
    if not all(math.isfinite(value) for value in edges) or edges[1] <= edges[0]:
        raise RuntimeError("invalid_authoritative_t_bin_pion_parent:t_edges")

    parent_physics = {
        "Q2": str(inp_dict.get("Q2", "")),
        "W": str(inp_dict.get("W", "")),
        "epsilon": str(inp_dict.get("EPSSET", "")).strip().lower(),
        "phi_setting": str(phi_setting),
        "t_bin_index": int(t_bin_index),
        "t_edges": edges,
        "pion_subtraction_scope": str(inp_dict.get("pion_subtraction_scope", "")).strip().lower(),
        "parent_fit_configuration_hash": _canonical_json_hash(
            _parent_fit_relevant_configuration(inp_dict, phi_setting)
        ),
    }
    provenance = {
        "canonical_interval_pair_id": pair_id,
        "canonical_interval_pair_hash": pair_hash,
        "analysis_runtime_config_hash": str(
            inp_dict.get("analysis_runtime_config_hash")
            or (inp_dict.get("analysis_runtime_config") or {}).get("config_hash")
            or ""
        ),
        "canonical_t_edges": [float(value) for value in (canonical.get("t_edges") or ())],
        "canonical_phi_edges": [float(value) for value in (canonical.get("phi_edges") or ())],
        "source_epsilon": str(inp_dict.get("EPSSET", "")).strip().lower(),
        "consumer_epsilon": str(inp_dict.get("EPSSET", "")).strip().lower(),
        "requested_num_t_bins": canonical.get("requested_num_t_bins"),
        "actual_num_t_bins": canonical.get("actual_num_t_bins"),
        "requested_num_phi_bins": canonical.get("requested_num_phi_bins"),
        "actual_num_phi_bins": canonical.get("actual_num_phi_bins"),
    }
    return {
        **parent_physics,
        **provenance,
        "parent_physics_identity": parent_physics,
        "parent_fit_configuration": _parent_fit_relevant_configuration(inp_dict, phi_setting),
        "pion_parent_id": "pion_parent_{}".format(_canonical_json_hash(parent_physics)),
    }


def validate_authoritative_t_bin_pion_parent(
    parent,
    inp_dict,
    phi_setting,
    t_bin_index,
    t_edges,
):
    """Validate and return the fit result for a production t-bin parent.

    A missing or malformed parent is a production-integrity error.  A valid
    parent whose pion application is later rejected is deliberately handled by
    the established component-subtraction fallback policy instead.
    """
    if not isinstance(parent, dict):
        raise RuntimeError("missing_authoritative_t_bin_pion_parent")

    expected = build_t_bin_pion_parent_identity(
        inp_dict, phi_setting, t_bin_index, t_edges
    )
    reasons = []
    try:
        parent_t_bin_index = int(parent.get("t_bin_index"))
    except (TypeError, ValueError):
        parent_t_bin_index = None
    if parent_t_bin_index != int(t_bin_index):
        reasons.append("t_bin_index")
    expected_scope = "t_bin{}".format(int(t_bin_index) + 1)
    if str(parent.get("analysis_scope", "")) != expected_scope:
        reasons.append("analysis_scope")
    if str(parent.get("phi_setting", "")) != str(phi_setting):
        reasons.append("phi_setting")
    if str(parent.get("epsilon", "")).strip().lower() != expected["epsilon"]:
        reasons.append("epsilon")
    provenance_mismatches = []
    if parent.get("canonical_interval_pair_id") != expected["canonical_interval_pair_id"]:
        provenance_mismatches.append("canonical_interval_pair_id")
    if parent.get("canonical_interval_pair_hash") != expected["canonical_interval_pair_hash"]:
        provenance_mismatches.append("canonical_interval_pair_hash")
    for field in (
        "canonical_t_edges",
        "source_epsilon",
        "consumer_epsilon",
        "requested_num_t_bins",
        "actual_num_t_bins",
    ):
        if parent.get(field) != expected[field]:
            reasons.append(field)
    for field in (
        "analysis_runtime_config_hash",
        "canonical_phi_edges",
        "requested_num_phi_bins",
        "actual_num_phi_bins",
    ):
        if parent.get(field) != expected[field]:
            provenance_mismatches.append(field)
    if str(parent.get("pion_subtraction_scope", "")).strip().lower() != expected["pion_subtraction_scope"]:
        reasons.append("pion_subtraction_scope")

    try:
        actual_edges = np.asarray(parent.get("t_edges"), dtype=float)
    except (TypeError, ValueError):
        actual_edges = np.asarray([], dtype=float)
    expected_edges = np.asarray(expected["t_edges"], dtype=float)
    config = get_proton_contamination_cleaning_config(inp_dict=inp_dict)
    tolerance = float((config.get("t_binning") or {}).get("edge_tolerance", 1.0e-9))
    if not (
        actual_edges.shape == expected_edges.shape
        and np.all(np.isfinite(actual_edges))
        and np.allclose(actual_edges, expected_edges, rtol=0.0, atol=tolerance)
    ):
        raise RuntimeError(
            "pion parent canonical t-edge mismatch: expected {} got {}".format(
                expected["t_edges"], parent.get("t_edges")
            )
        )
    if parent.get("pion_parent_id") != expected["pion_parent_id"]:
        reasons.append("pion_parent_id")

    if parent.get("parent_fit_configuration_hash") != expected["parent_fit_configuration_hash"]:
        reasons.append("parent_fit_configuration_hash")

    # Coordinate provenance is independent of the parent-physics ID, but a
    # child may only consume a parent produced in the active kaon analysis
    # frame.  Older callers without a resolved coordinate contract retain the
    # established validation behavior.
    active_coordinate = (
        (inp_dict.get("kaon_data_coordinate_summary") or {}).get(phi_setting)
    )
    if active_coordinate is not None:
        expected_coordinate_fingerprint = str(
            active_coordinate.get("coordinate_fingerprint") or ""
        )
        if not expected_coordinate_fingerprint:
            reasons.append("kaon_data_coordinate")
        elif str(parent.get("coordinate_fingerprint") or "") != expected_coordinate_fingerprint:
            reasons.append("coordinate_fingerprint")
        elif not isinstance(parent.get("kaon_data_coordinate"), dict):
            reasons.append("kaon_data_coordinate")
        elif str(
            parent["kaon_data_coordinate"].get("coordinate_fingerprint") or ""
        ) != expected_coordinate_fingerprint:
            reasons.append("kaon_data_coordinate")

    fit_result = parent.get("fit_result")
    if not isinstance(fit_result, dict):
        reasons.append("fit_result")
    elif str(fit_result.get("analysis_scope", "")) != expected_scope:
        reasons.append("fit_result.analysis_scope")
    if reasons:
        raise RuntimeError(
            "invalid_authoritative_t_bin_pion_parent:{}".format(
                ",".join(reasons)
            )
        )
    # Phi-only changes are valid downstream provenance changes.  The caller
    # records them in its run audit; validation itself must not mutate a frozen
    # parent after the particle stage returns.
    return fit_result


def validate_frozen_t_bin_pion_parent_collection(hist, inp_dict, t_bins):
    """Validate the immutable production parent collection for one setting.

    Parent construction belongs to the particle-subtraction stage.  Every
    downstream consumer calls this helper instead of rebuilding the fits.
    """
    if not isinstance(hist, dict):
        raise RuntimeError("missing_authoritative_t_bin_pion_parent_collection")
    if (inp_dict.get("joint_d_selection",{}).get("estimator")=="joint_d"
            or hist.get("_joint_d_runtime_source_records") is not None):
        from background_config import resolve_joint_d_selection
        if resolve_joint_d_selection(inp_dict)["estimator"] != "joint_d" or inp_dict.get("bg_opt_prepass_mode"):
            raise RuntimeError("Joint D direct parents require matching explicit selected configuration")
        parents = hist.get("_joint_d_runtime_source_records")
        operands = hist.get("_joint_d_runtime_operands")
        if not parents or not operands or len(parents) != len(t_bins)-1 or len(operands) != len(parents):
            raise RuntimeError("Joint D selected direct parent collection unavailable")
        for record,operand in zip(parents,operands):
            if record["source_fingerprint"] != joint_d_candidate_digest(operand):
                raise RuntimeError("Joint D selected parent source/configuration drift")
        return parents
    phi_setting = hist.get("phi_setting")
    parents = hist.get("_pion_t_bin_parent_results")
    if not isinstance(parents, (list, tuple)):
        raise RuntimeError("missing_authoritative_t_bin_pion_parent_collection")
    expected_count = max(0, len(t_bins) - 1)
    if len(parents) != expected_count:
        raise RuntimeError(
            "invalid_authoritative_t_bin_pion_parent_collection:count:{}:{}".format(
                len(parents), expected_count
            )
        )
    for t_index, parent in enumerate(parents):
        validate_authoritative_t_bin_pion_parent(
            parent,
            inp_dict,
            phi_setting,
            t_index,
            [float(t_bins[t_index]), float(t_bins[t_index + 1])],
        )
    return parents


def assert_component_subtraction_payload_ownership(payload):
    """Reject accidental fit-state aliases in an application payload."""
    if not isinstance(payload, dict):
        return True
    forbidden = sorted(
        key
        for key in payload
        if key in FIT_OWNED_APPLICATION_PAYLOAD_KEYS
        or any(str(key).startswith(prefix) for prefix in FIT_OWNED_APPLICATION_PAYLOAD_PREFIXES)
    )
    if forbidden:
        raise AssertionError(
            "Application payload contains fit-owned ROOT state: {}".format(
                ", ".join(forbidden)
            )
        )
    return True


def _is_root_object(obj):
    try:
        return bool(obj is not None and obj.InheritsFrom("TObject"))
    except Exception:
        return False


def _is_root_hist(obj):
    try:
        return bool(obj is not None and obj.InheritsFrom("TH1"))
    except Exception:
        return False


_JSON_SKIP = object()


def _json_ready_particle_subtraction_value(value):
    if _is_root_object(value):
        return _JSON_SKIP
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        cleaned = {}
        for key, child_value in value.items():
            child = _json_ready_particle_subtraction_value(child_value)
            if child is _JSON_SKIP:
                continue
            cleaned[key] = child
        return cleaned
    if isinstance(value, (list, tuple)):
        cleaned = []
        for child_value in value:
            child = _json_ready_particle_subtraction_value(child_value)
            if child is _JSON_SKIP:
                continue
            cleaned.append(child)
        return cleaned
    if isinstance(value, set):
        cleaned = []
        for child_value in value:
            child = _json_ready_particle_subtraction_value(child_value)
            if child is _JSON_SKIP:
                continue
            cleaned.append(child)
        return cleaned
    return deepcopy(value)


def _clone_hist(template_hist, name, reset=False):
    return clone_root_histogram(
        template_hist,
        scope="component_subtraction",
        role="application_template",
        name=name,
        optional=True,
        reset=reset,
        sumw2=True,
    )


def _hist_bin_signature(hist):
    if hist is None:
        return None
    axis = hist.GetXaxis()
    return (
        int(hist.GetNbinsX()),
        float(axis.GetXmin()),
        float(axis.GetXmax()),
    )


def _hist_integral(hist):
    if hist is None:
        return 0.0
    try:
        return float(hist.Integral())
    except Exception:
        return 0.0


def _bin_index_mm_range(hist, bin_indices):
    if hist is None or not bin_indices:
        return None
    axis = hist.GetXaxis()
    sorted_bins = sorted(int(bin_index) for bin_index in bin_indices)
    return [
        float(axis.GetBinLowEdge(sorted_bins[0])),
        float(axis.GetBinUpEdge(sorted_bins[-1])),
    ]


def compute_hist_closure_metrics(reference_hist, comparison_hist):
    metrics = {
        "signature_match": False,
        "reference_integral": _hist_integral(reference_hist),
        "comparison_integral": _hist_integral(comparison_hist),
        "integral_difference": None,
        "integral_ratio": None,
        "abs_diff_integral": None,
        "max_abs_bin_diff": None,
        "max_abs_bin_center": None,
    }
    if reference_hist is None or comparison_hist is None:
        return metrics
    if _hist_bin_signature(reference_hist) != _hist_bin_signature(comparison_hist):
        return metrics

    metrics["signature_match"] = True
    ref_integral = metrics["reference_integral"]
    cmp_integral = metrics["comparison_integral"]
    metrics["integral_difference"] = float(cmp_integral - ref_integral)
    if ref_integral > 0.0:
        metrics["integral_ratio"] = float(cmp_integral / ref_integral)

    abs_diff_integral = 0.0
    max_abs_bin_diff = 0.0
    max_abs_bin_center = None
    for bin_index in range(1, reference_hist.GetNbinsX() + 1):
        ref_value = float(reference_hist.GetBinContent(bin_index))
        cmp_value = float(comparison_hist.GetBinContent(bin_index))
        abs_diff = abs(cmp_value - ref_value)
        abs_diff_integral += abs_diff
        if abs_diff > max_abs_bin_diff:
            max_abs_bin_diff = abs_diff
            max_abs_bin_center = float(reference_hist.GetBinCenter(bin_index))

    metrics["abs_diff_integral"] = float(abs_diff_integral)
    metrics["max_abs_bin_diff"] = float(max_abs_bin_diff)
    metrics["max_abs_bin_center"] = max_abs_bin_center
    return metrics


def print_particle_subtraction_weight_support_warning(weight_payload, context="", **details):
    diagnostics = (weight_payload or {}).get("diagnostics") or {}
    unsupported_count = int(diagnostics.get("pion_weight_unsupported_bin_count", 0) or 0)
    overlap_count = int(diagnostics.get("pion_weight_unsupported_overlap_bin_count", 0) or 0)
    if unsupported_count <= 0 and overlap_count <= 0:
        return

    print("WARNING: unsupported pion-weight bins encountered")
    if context:
        print("  context = {}".format(context))
    for key, value in details.items():
        print("  {} = {}".format(key, value))
    print("  unsupported_bin_count = {}".format(unsupported_count))
    unsupported_mm_range = diagnostics.get("pion_weight_unsupported_mm_range")
    if unsupported_mm_range is not None:
        print(
            "  unsupported_mm_range = [{:.4f}, {:.4f}]".format(
                float(unsupported_mm_range[0]),
                float(unsupported_mm_range[1]),
            )
        )
    if overlap_count > 0:
        print("  overlap_pion_control_bin_count = {}".format(overlap_count))
        overlap_mm_range = diagnostics.get("pion_weight_unsupported_overlap_mm_range")
        if overlap_mm_range is not None:
            print(
                "  overlap_pion_control_mm_range = [{:.4f}, {:.4f}]".format(
                    float(overlap_mm_range[0]),
                    float(overlap_mm_range[1]),
                )
            )


def _resolve_component_template_map(component_fit_result):
    return {
        "pi_n": component_fit_result.get("H_simc_shape_pi_n"),
        "pi_delta": component_fit_result.get("H_simc_shape_pi_delta"),
        "pi_sidis": component_fit_result.get("H_simc_shape_pi_sidis"),
    }


def _resolve_active_component_names(component_fit_result):
    resolved = []
    diagnostics = {}
    if isinstance(component_fit_result, dict):
        diagnostics = component_fit_result.get("diagnostics") or {}
    for scope_name in ("pion", "kaon"):
        fit_order = ((diagnostics.get(scope_name) or {}).get("fit_order")) or []
        for component_name in fit_order:
            component_name = str(component_name)
            if component_name in COMPONENT_NAMES and component_name not in resolved:
                resolved.append(component_name)

    if not resolved and isinstance(component_fit_result, dict):
        resolved_config = component_fit_result.get("resolved_subtraction_config") or {}
        for fit_target in ("pion_control", "kaon_nosub"):
            anchor_windows = ((resolved_config.get(fit_target) or {}).get("anchor_windows")) or {}
            for component_name in anchor_windows.keys():
                component_name = str(component_name)
                if component_name in COMPONENT_NAMES and component_name not in resolved:
                    resolved.append(component_name)

    if not resolved and isinstance(component_fit_result, dict):
        template_map = _resolve_component_template_map(component_fit_result)
        for component_name in COMPONENT_NAMES:
            if _is_root_hist(template_map.get(component_name)):
                resolved.append(component_name)

    return resolved or list(COMPONENT_NAMES)


def handle_particle_subtraction_fallback(payload, reason, context="particle subtraction"):
    fallback_mode = None
    if isinstance(payload, dict):
        fallback_mode = payload.get("fallback_mode")
        payload["fallback_reason"] = reason
    fallback_mode = str(fallback_mode or "").strip().lower()
    if fallback_mode == "error":
        raise RuntimeError(
            "{} failed in simc_shape_components mode: {}".format(
                context,
                reason,
            )
        )
    assert_component_subtraction_payload_ownership(payload)
    return payload


def evaluate_particle_subtraction_component_fit_result(component_fit_result, inpDict=None):
    fallback_mode = resolve_particle_subtraction_fallback_mode(inpDict)
    failures = []
    diagnostics = {}

    if not isinstance(component_fit_result, dict):
        failures.append("component_fit_result is missing")
        return {
            "accepted": False,
            "fallback_mode": fallback_mode,
            "reason": "; ".join(failures),
            "diagnostics": diagnostics,
        }

    if component_fit_result.get("particle_subtraction_mode") != PARTICLE_SUBTRACTION_MODE_COMPONENTS:
        failures.append("particle_subtraction_mode is not simc_shape_components")

    fit_status_pion = str(component_fit_result.get("fit_status_pion", "")).strip().lower()
    fit_status_kaon = str(component_fit_result.get("fit_status_kaon", "")).strip().lower()
    if fit_status_pion != "success":
        failures.append("fit_status_pion={}".format(component_fit_result.get("fit_status_pion")))
    if fit_status_kaon != "success":
        failures.append("fit_status_kaon={}".format(component_fit_result.get("fit_status_kaon")))

    if bool(component_fit_result.get("fallback_used")):
        failures.append(
            "component fit fallback_used ({})".format(
                component_fit_result.get("fallback_reason") or "unknown reason"
            )
        )

    nested_diagnostics = component_fit_result.get("diagnostics") or {}
    pion_validation = (nested_diagnostics.get("pion") or {}).get("validation") or {}
    kaon_validation = (nested_diagnostics.get("kaon") or {}).get("validation") or {}
    diagnostics["fit_validation_pion"] = bool(pion_validation.get("accepted"))
    diagnostics["fit_validation_kaon"] = bool(kaon_validation.get("accepted"))
    if not diagnostics["fit_validation_pion"]:
        failures.append("pion validation rejected")
    if not diagnostics["fit_validation_kaon"]:
        failures.append("kaon validation rejected")

    amplitudes = {}
    for amplitude_name in ("A_n", "A_delta", "A_sidis", "B_n", "B_delta", "B_sidis"):
        try:
            amplitude_value = float(component_fit_result.get(amplitude_name))
        except Exception:
            amplitude_value = float("nan")
        amplitudes[amplitude_name] = amplitude_value
        if not math.isfinite(amplitude_value):
            failures.append("{} is non-finite".format(amplitude_name))
        elif amplitude_value < 0.0:
            failures.append("{} is negative".format(amplitude_name))
    diagnostics["amplitudes"] = amplitudes
    active_component_names = _resolve_active_component_names(component_fit_result)
    diagnostics["active_component_names"] = list(active_component_names)

    component_templates = _resolve_component_template_map(component_fit_result)
    template_signature = None
    for component_name in active_component_names:
        template_hist = component_templates.get(component_name)
        if not _is_root_hist(template_hist):
            failures.append("missing template {}".format(component_name))
            continue
        signature = _hist_bin_signature(template_hist)
        if template_signature is None:
            template_signature = signature
        elif signature != template_signature:
            failures.append("template binning mismatch for {}".format(component_name))
        if _hist_integral(template_hist) <= 0.0:
            failures.append("non-positive template integral for {}".format(component_name))

    diagnostics["template_signature"] = template_signature
    return {
        "accepted": not failures,
        "fallback_mode": fallback_mode,
        "reason": "; ".join(failures),
        "diagnostics": diagnostics,
    }


def resolve_frozen_parent_application_policy(parent, inp_dict=None):
    """Resolve one frozen parent's only allowed child application action.

    Consumers may construct child-local templates, but must not reinterpret a
    rejected fit or replace a parent.  ``skip_bin`` is intentionally distinct
    from an applied zero: it retains diagnostics while invalidating the child
    for yield/table/cross-section use.
    """
    if not isinstance(parent, dict):
        return {
            "parent_id": None,
            "fit_accepted": False,
            "fallback_mode": "error",
            "action": "error",
            "reason": "missing_authoritative_t_bin_pion_parent",
            "child_valid": False,
        }
    evaluation = evaluate_particle_subtraction_component_fit_result(
        parent.get("fit_result"), inp_dict
    )
    fallback_mode = str(evaluation.get("fallback_mode") or "error").strip().lower()
    if bool(evaluation.get("accepted")):
        action = "component_weight"
        child_valid = True
    elif fallback_mode == "single_scale":
        action = "single_scale"
        child_valid = True
    elif fallback_mode == "zero":
        action = "zero"
        child_valid = True
    elif fallback_mode == "skip_bin":
        action = "skip_bin"
        child_valid = False
    else:
        action = "error"
        child_valid = False
    return {
        "parent_id": parent.get("pion_parent_id"),
        "fit_accepted": bool(evaluation.get("accepted")),
        "fallback_mode": fallback_mode,
        "action": action,
        "reason": evaluation.get("reason") or None,
        "child_valid": child_valid,
        "evaluation": evaluation,
    }


def evaluate_component_pion_application_proposal(component_fit_result):
    """Validate only the prerequisites for a diagnostic pion proposal.

    This is intentionally narrower than the production gate above: a poor
    fit-quality/validation result can still have a finite, compatible pion
    model that is valuable to display.  Missing or incompatible templates and
    non-finite/negative amplitudes remain proposal failures.
    """
    failures = []
    diagnostics = {}
    if not isinstance(component_fit_result, dict):
        return {
            "available": False,
            "reason": "component_fit_result is missing",
            "diagnostics": diagnostics,
        }
    if component_fit_result.get("particle_subtraction_mode") != PARTICLE_SUBTRACTION_MODE_COMPONENTS:
        failures.append("particle_subtraction_mode is not simc_shape_components")

    amplitudes = {}
    for amplitude_name in ("A_n", "A_delta", "A_sidis", "B_n", "B_delta", "B_sidis"):
        try:
            amplitude_value = float(component_fit_result.get(amplitude_name))
        except Exception:
            amplitude_value = float("nan")
        amplitudes[amplitude_name] = amplitude_value
        if not math.isfinite(amplitude_value):
            failures.append("{} is non-finite".format(amplitude_name))
        elif amplitude_value < 0.0:
            failures.append("{} is negative".format(amplitude_name))
    diagnostics["amplitudes"] = amplitudes

    active_component_names = _resolve_active_component_names(component_fit_result)
    diagnostics["active_component_names"] = list(active_component_names)
    component_templates = _resolve_component_template_map(component_fit_result)
    template_signature = None
    for component_name in active_component_names:
        template_hist = component_templates.get(component_name)
        if not _is_root_hist(template_hist):
            failures.append("missing template {}".format(component_name))
            continue
        signature = _hist_bin_signature(template_hist)
        if template_signature is None:
            template_signature = signature
        elif signature != template_signature:
            failures.append("template binning mismatch for {}".format(component_name))
        if _hist_integral(template_hist) <= 0.0:
            failures.append("non-positive template integral for {}".format(component_name))
    diagnostics["template_signature"] = template_signature
    return {
        "available": not failures,
        "reason": "; ".join(failures),
        "diagnostics": diagnostics,
    }


def build_simc_shape_pion_control_weights(
    component_fit_result,
    clip_min=0.0,
    clip_max=None,
    denom_floor=1e-12,
    model_variant="final",
    proposal_mode=False,
):
    if proposal_mode:
        proposal_result = evaluate_component_pion_application_proposal(component_fit_result)
        if not proposal_result["available"]:
            raise ValueError(proposal_result["reason"] or "component proposal is unavailable")
    else:
        gate_result = evaluate_particle_subtraction_component_fit_result(component_fit_result)
        if not gate_result["accepted"]:
            raise ValueError(gate_result["reason"] or "component-fit result rejected")

    template_map = _resolve_component_template_map(component_fit_result)
    active_component_names = _resolve_active_component_names(component_fit_result)
    reference_hist = None
    for component_name in active_component_names:
        reference_hist = template_map.get(component_name)
        if _is_root_hist(reference_hist):
            break
    if reference_hist is None:
        raise ValueError("No valid reference histogram is available for pion weights")

    for component_name in active_component_names:
        template_hist = template_map[component_name]
        if _hist_bin_signature(template_hist) != _hist_bin_signature(reference_hist):
            raise ValueError("Template binning mismatch for {}".format(component_name))

    h_pion_control_model = _clone_hist(
        reference_hist,
        "H_pion_control_model_{}_{}".format(
            str(model_variant or "final"),
            component_fit_result.get("analysis_scope", "scope"),
        ),
        reset=True,
    )
    h_kaon_pion_model = _clone_hist(
        reference_hist,
        "H_kaon_pion_model_{}_{}".format(
            str(model_variant or "final"),
            component_fit_result.get("analysis_scope", "scope"),
        ),
        reset=True,
    )
    h_pion_weight = _clone_hist(
        reference_hist,
        "H_pion_weight_vs_MM_{}_{}".format(
            str(model_variant or "final"),
            component_fit_result.get("analysis_scope", "scope"),
        ),
        reset=True,
    )
    h_weighted_pion_control_model = _clone_hist(
        reference_hist,
        "H_weighted_pion_control_model_{}_{}".format(
            str(model_variant or "final"),
            component_fit_result.get("analysis_scope", "scope"),
        ),
        reset=True,
    )

    mode_key = str(model_variant or "final").strip().lower()
    diagnostics = component_fit_result.get("diagnostics") or {}
    pion_diagnostics = diagnostics.get("pion") or {}
    kaon_diagnostics = diagnostics.get("kaon") or {}
    protected_kaon_fit = kaon_diagnostics.get("pi_delta_signal_protected_fit") or {}
    if mode_key == "staged":
        pion_amplitude_source = pion_diagnostics.get("staged_amplitudes_scaled") or {}
        kaon_amplitude_source = kaon_diagnostics.get("staged_amplitudes_scaled") or {}
    else:
        pion_amplitude_source = (
            pion_diagnostics.get("refined_amplitudes")
            or pion_diagnostics.get("staged_amplitudes_scaled")
            or {}
        )
        kaon_amplitude_source = (
            kaon_diagnostics.get("refined_amplitudes")
            or kaon_diagnostics.get("staged_amplitudes_scaled")
            or {}
        )
    # The old staged pi-delta value remains diagnostic-only when the protected
    # stage is active.  This applies to the historical ``staged`` diagnostic
    # model as well, so no event/model path can silently recover it.
    if bool(protected_kaon_fit.get("enabled")):
        kaon_amplitude_source = (
            protected_kaon_fit.get("protected_applied_amplitudes")
            or kaon_amplitude_source
        )
    pion_amplitudes = {
        "pi_n": float(pion_amplitude_source.get("pi_n", component_fit_result.get("B_n", 0.0)) or 0.0),
        "pi_delta": float(pion_amplitude_source.get("pi_delta", component_fit_result.get("B_delta", 0.0)) or 0.0),
        "pi_sidis": float(pion_amplitude_source.get("pi_sidis", component_fit_result.get("B_sidis", 0.0)) or 0.0),
    }
    kaon_amplitudes = {
        "pi_n": float(kaon_amplitude_source.get("pi_n", component_fit_result.get("A_n", 0.0)) or 0.0),
        "pi_delta": float(kaon_amplitude_source.get("pi_delta", component_fit_result.get("A_delta", 0.0)) or 0.0),
        "pi_sidis": float(kaon_amplitude_source.get("pi_sidis", component_fit_result.get("A_sidis", 0.0)) or 0.0),
    }

    for component_name in active_component_names:
        h_pion_control_model.Add(template_map[component_name], pion_amplitudes[component_name])
        h_kaon_pion_model.Add(template_map[component_name], kaon_amplitudes[component_name])

    weights = np.zeros(reference_hist.GetNbinsX() + 2, dtype=np.float64)
    unclipped_values = []
    clipped_values = []
    clipped_bin_count = 0
    unsupported_bins = []
    ratio_max_abs_error = 0.0

    for bin_index in range(1, reference_hist.GetNbinsX() + 1):
        denominator = float(h_pion_control_model.GetBinContent(bin_index))
        numerator = float(h_kaon_pion_model.GetBinContent(bin_index))

        unsupported = denominator <= float(denom_floor) and numerator > float(denom_floor)
        if unsupported:
            unsupported_bins.append(bin_index)

        if denominator <= float(denom_floor):
            weight = 0.0
        else:
            weight = numerator / denominator

        if not math.isfinite(weight):
            weight = 0.0

        unclipped_weight = float(weight)
        if clip_min is not None:
            weight = max(float(clip_min), weight)
        if clip_max is not None:
            weight = min(float(clip_max), weight)
        if abs(weight - unclipped_weight) > 1e-15:
            clipped_bin_count += 1

        weights[bin_index] = float(weight)
        h_pion_weight.SetBinContent(bin_index, float(weight))
        h_pion_weight.SetBinError(bin_index, 0.0)
        weighted_model_value = float(weight) * denominator
        h_weighted_pion_control_model.SetBinContent(bin_index, weighted_model_value)
        h_weighted_pion_control_model.SetBinError(bin_index, 0.0)
        unclipped_values.append(unclipped_weight)
        clipped_values.append(float(weight))
        ratio_max_abs_error = max(
            ratio_max_abs_error,
            abs((float(weight) * denominator) - numerator),
        )

    axis = reference_hist.GetXaxis()
    unsupported_mm_range = None
    if unsupported_bins:
        unsupported_mm_range = [
            float(axis.GetBinLowEdge(min(unsupported_bins))),
            float(axis.GetBinUpEdge(max(unsupported_bins))),
        ]

    pion_reference = component_fit_result.get("H_pion_control_input")
    unsupported_overlap_bins = []
    if pion_reference is not None and unsupported_bins:
        for bin_index in unsupported_bins:
            if float(pion_reference.GetBinContent(int(bin_index))) > 0.0:
                unsupported_overlap_bins.append(int(bin_index))

    diagnostics = {
        "model_variant": mode_key,
        "active_component_names": list(active_component_names),
        "signal_templates_excluded_from_subtraction_weight": bool(
            KAON_SIGNAL_TEMPLATE_NAME not in active_component_names
            and KAON_SIGMA0_TEMPLATE_NAME not in active_component_names
        ),
        "pion_control_integral": _hist_integral(component_fit_result.get("H_pion_control_input")),
        "pion_control_model_integral": _hist_integral(h_pion_control_model),
        "kaon_pion_model_integral": _hist_integral(h_kaon_pion_model),
        "weighted_pion_control_model_integral": _hist_integral(h_weighted_pion_control_model),
        "pion_weight_min_unclipped": min(unclipped_values) if unclipped_values else 0.0,
        "pion_weight_max_unclipped": max(unclipped_values) if unclipped_values else 0.0,
        "pion_weight_min": min(clipped_values) if clipped_values else 0.0,
        "pion_weight_max": max(clipped_values) if clipped_values else 0.0,
        "pion_weight_mean": float(np.mean(clipped_values)) if clipped_values else 0.0,
        "pion_weight_rms": float(np.std(clipped_values)) if clipped_values else 0.0,
        "pion_weight_clipped_bin_count": int(clipped_bin_count),
        "pion_weight_unsupported_bin_count": int(len(unsupported_bins)),
        "pion_weight_unsupported_mm_range": unsupported_mm_range,
        "unsupported_bins": list(unsupported_bins),
        "pion_weight_unsupported_overlap_bin_count": int(len(unsupported_overlap_bins)),
        "pion_weight_unsupported_overlap_mm_range": _bin_index_mm_range(
            pion_reference,
            unsupported_overlap_bins,
        ),
        "unsupported_overlap_bins": list(unsupported_overlap_bins),
        "denom_floor": float(denom_floor),
        "ratio_max_abs_error": float(ratio_max_abs_error),
        "ratio_consistency_ok": bool(ratio_max_abs_error <= 1e-9),
        "clip_min": None if clip_min is None else float(clip_min),
        "clip_max": None if clip_max is None else float(clip_max),
    }
    diagnostics["model_closure"] = compute_hist_closure_metrics(
        h_kaon_pion_model,
        h_weighted_pion_control_model,
    )

    return {
        "weights": weights,
        "H_pion_control_model": h_pion_control_model,
        "H_kaon_pion_model": h_kaon_pion_model,
        "H_weighted_pion_control_model": h_weighted_pion_control_model,
        "H_pion_weight_vs_MM": h_pion_weight,
        "diagnostics": diagnostics,
    }


def simc_shape_pion_weight_from_value(mm_value, h_reference, pion_mm_weights):
    if h_reference is None or pion_mm_weights is None:
        return 0.0
    if not math.isfinite(float(mm_value)):
        return 0.0
    try:
        bin_index = int(h_reference.GetXaxis().FindBin(float(mm_value)))
    except Exception:
        return 0.0
    if bin_index <= 0 or bin_index >= len(pion_mm_weights):
        return 0.0
    try:
        weight = float(pion_mm_weights[bin_index])
    except Exception:
        return 0.0
    return weight if math.isfinite(weight) else 0.0


def iter_component_control_source_specs(sub_event_cache, normfac_data, normfac_dummy, nWindows, positive_template=True):
    if sub_event_cache is None:
        return []
    sign = 1.0 if positive_template else -1.0
    prompt_coefficient = float(normfac_data)
    rand_coefficient = -float(normfac_data) / float(nWindows)
    dummy_coefficient = -float(normfac_dummy)
    dummy_rand_coefficient = float(normfac_dummy) / float(nWindows)
    return [
        {
            "label": "prompt",
            "cache_section": sub_event_cache.get("prompt"),
            "coefficient": sign * prompt_coefficient,
            "base_coefficient": prompt_coefficient,
        },
        {
            "label": "rand",
            "cache_section": sub_event_cache.get("rand"),
            "coefficient": sign * rand_coefficient,
            "base_coefficient": rand_coefficient,
        },
        {
            "label": "dummy",
            "cache_section": sub_event_cache.get("dummy"),
            "coefficient": sign * dummy_coefficient,
            "base_coefficient": dummy_coefficient,
        },
        {
            "label": "dummy_rand",
            "cache_section": sub_event_cache.get("dummy_rand"),
            "coefficient": sign * dummy_rand_coefficient,
            "base_coefficient": dummy_rand_coefficient,
        },
    ]


def _resolve_selected_indices(cache_section, scope_selection, mask_key):
    if cache_section is None:
        return np.asarray([], dtype=np.int32)

    t_index = scope_selection.get("t_index")
    phi_index = scope_selection.get("phi_index")
    if phi_index is not None and t_index is not None:
        index_map_key = "{}_bin_index".format(mask_key)
        if index_map_key in cache_section:
            return cache_section[index_map_key].get((int(t_index), int(phi_index)), np.asarray([], dtype=np.int32))

    mask = np.asarray(cache_section.get(mask_key, []), dtype=bool)
    if mask.size == 0:
        return np.asarray([], dtype=np.int32)
    if t_index is not None:
        mask = np.logical_and(mask, np.asarray(cache_section.get("t_index", []), dtype=np.int32) == int(t_index))
    if phi_index is not None:
        mask = np.logical_and(mask, np.asarray(cache_section.get("phi_index", []), dtype=np.int32) == int(phi_index))
    return np.flatnonzero(mask).astype(np.int32)


def _fill_template_hist_keys(template_hists, cache_section, idx, event_weight, particle_type, pol):
    if event_weight == 0.0:
        return
    adj_t = float(cache_section["adj_t"][idx])
    adj_mm = float(cache_section["adj_MM"][idx])
    q2 = float(cache_section["Q2"][idx])
    w = float(cache_section["W"][idx])
    epsilon = float(cache_section["epsilon"][idx])
    theta_cm_deg = float(cache_section.get("theta_cm_deg", [float("nan")])[idx])
    ssxptar = float(cache_section["ssxptar"][idx])
    ssyptar = float(cache_section["ssyptar"][idx])
    hsxptar = float(cache_section["hsxptar"][idx])
    hsyptar = float(cache_section["hsyptar"][idx])

    if "t" in template_hists:
        template_hists["t"].Fill(adj_t, event_weight)
    if "Q2" in template_hists:
        template_hists["Q2"].Fill(q2, event_weight)
    if "W" in template_hists:
        template_hists["W"].Fill(w, event_weight)
    if "epsilon" in template_hists:
        template_hists["epsilon"].Fill(epsilon, event_weight)
    if "q2_w" in template_hists:
        template_hists["q2_w"].Fill(q2, w, event_weight)
    if "theta_cm" in template_hists and math.isfinite(theta_cm_deg):
        template_hists["theta_cm"].Fill(theta_cm_deg, event_weight)
    if "ssxptar" in template_hists:
        template_hists["ssxptar"].Fill(ssxptar, event_weight)
    if "ssyptar" in template_hists:
        template_hists["ssyptar"].Fill(ssyptar, event_weight)
    if "hsxptar" in template_hists:
        template_hists["hsxptar"].Fill(hsxptar, event_weight)
    if "hsyptar" in template_hists:
        template_hists["hsyptar"].Fill(hsyptar, event_weight)
    if "mm" in template_hists:
        template_hists["mm"].Fill(adj_mm, event_weight)
    if "t_vs_tmin" in template_hists:
        from theta_cm import calculate_tmin

        minus_tmin = calculate_tmin(particle_type, pol, w, q2)
        if math.isfinite(minus_tmin) and math.isfinite(adj_t):
            template_hists["t_vs_tmin"].Fill(minus_tmin, adj_t, event_weight)


def _component_cache_event_coefficient(source_spec, idx):
    """Return a cached signed coefficient while preserving caller template sign."""
    cache_section = source_spec.get("cache_section") or {}
    coefficient = float(source_spec.get("coefficient", 0.0) or 0.0)
    cached_coefficients = cache_section.get("coefficient")
    if cached_coefficients is None:
        return coefficient
    try:
        cached_coefficient = float(cached_coefficients[idx])
    except (IndexError, TypeError, ValueError):
        return coefficient
    if not math.isfinite(cached_coefficient):
        return coefficient
    base_coefficient = float(source_spec.get("base_coefficient", 0.0) or 0.0)
    if base_coefficient == 0.0:
        return coefficient
    return cached_coefficient * (coefficient / base_coefficient)


def _method_a_event_multiplier(event_multipliers, source_spec, cache_section, idx):
    """Resolve one validated transient F.6.3 multiplier without fallback."""
    if event_multipliers is None:
        return 1.0
    try:
        identity = (str(source_spec["label"]), int(cache_section["entry_index"][idx]))
    except (KeyError, IndexError, TypeError, ValueError) as exc:
        raise ValueError("method_a_event_identity_unavailable") from exc
    try:
        multiplier = float(event_multipliers[identity])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("method_a_event_multiplier_missing") from exc
    if not math.isfinite(multiplier) or multiplier <= 0.0:
        raise ValueError("method_a_event_multiplier_invalid")
    return multiplier


def fill_simc_shape_pion_subtraction_templates(
    template_hists,
    source_specs,
    h_pion_reference,
    pion_mm_weights,
    scope_selection,
    particle_type,
    pol,
    mm_background_reference_hist=None,
    mm_background_weights=None,
    residual_weights=None,
    method_a_event_multipliers=None,
):
    stats = {
        "n_events_allcuts": 0,
        "n_events_nommcuts": 0,
        "sum_event_weight": 0.0,
        "sum_event_weight_sq": 0.0,
    }

    for source_spec in source_specs or []:
        cache_section = source_spec.get("cache_section")
        coefficient = float(source_spec.get("coefficient", 0.0) or 0.0)
        if cache_section is None or coefficient == 0.0:
            continue

        allcut_indices = _resolve_selected_indices(cache_section, scope_selection, "allcuts")
        nommcut_indices = _resolve_selected_indices(cache_section, scope_selection, "nommcuts")

        for idx in nommcut_indices:
            adj_mm = float(cache_section["adj_MM"][idx])
            pion_weight = simc_shape_pion_weight_from_value(adj_mm, h_pion_reference, pion_mm_weights)
            event_weight = (
                _component_cache_event_coefficient(source_spec, idx)
                * pion_weight
                * _method_a_event_multiplier(
                    method_a_event_multipliers, source_spec, cache_section, idx
                )
            )
            if event_weight == 0.0:
                continue
            if "mm_nosub" in template_hists:
                template_hists["mm_nosub"].Fill(adj_mm, event_weight)
            if "fit1sub" in template_hists:
                template_hists["fit1sub"].Fill(adj_mm, event_weight)
            if "pisub" in template_hists:
                template_hists["pisub"].Fill(adj_mm, event_weight)
            stats["n_events_nommcuts"] += 1

        for idx in allcut_indices:
            adj_mm = float(cache_section["adj_MM"][idx])
            pion_weight = simc_shape_pion_weight_from_value(adj_mm, h_pion_reference, pion_mm_weights)
            event_weight = (
                _component_cache_event_coefficient(source_spec, idx)
                * pion_weight
                * _method_a_event_multiplier(
                    method_a_event_multipliers, source_spec, cache_section, idx
                )
            )
            if mm_background_reference_hist is not None and mm_background_weights is not None:
                event_weight *= mm_background_weight_from_value(
                    adj_mm,
                    mm_background_reference_hist,
                    mm_background_weights,
                    residual_weights=residual_weights,
                )
            if event_weight == 0.0 or not math.isfinite(event_weight):
                continue
            _fill_template_hist_keys(template_hists, cache_section, idx, event_weight, particle_type, pol)
            stats["n_events_allcuts"] += 1
            stats["sum_event_weight"] += float(event_weight)
            stats["sum_event_weight_sq"] += float(event_weight * event_weight)

    return stats


def summarize_particle_subtraction_component_payload(payload):
    if not isinstance(payload, dict):
        return {}
    summary = {}
    for key, value in payload.items():
        if key.startswith("H_") and _is_root_hist(value):
            continue
        cleaned_value = _json_ready_particle_subtraction_value(value)
        if cleaned_value is _JSON_SKIP:
            continue
        summary[key] = cleaned_value
    return summary
