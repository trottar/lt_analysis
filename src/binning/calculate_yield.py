#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2025-01-12 15:20:09 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#

##################################################################################################################################################

# Import relevant packages
import uproot as up
import numpy as np
import root_numpy as rnp
import ROOT
import scipy
import scipy.integrate as integrate
from scipy.integrate import quad
import matplotlib.pyplot as plt
from collections import defaultdict
from copy import deepcopy
import sys, math, os, subprocess
import hashlib
import json
from array import array
from ROOT import TCanvas, TH1D, TH2D, gStyle, gPad, TPaveText, TArc, TGraphPolar, TFile, TLegend, TMultiGraph, TLine, TCutG
from ROOT import kBlack, kCyan, kRed, kGreen, kMagenta
from functools import reduce

from binning_helpers import find_bin_index, find_2d_bin_indices
from theta_cm import calculate_theta_cm_deg, calculate_tmin

################################################################################################################################################
'''
ltsep package import and pathing definitions
'''

# Import package for cuts
from ltsep import Root
# Import package for progress bar
from ltsep import Misc

lt=Root(os.path.realpath(__file__),"Plot_LTSep")

# Add this to all files for more dynamic pathing
USER=lt.USER # Grab user info for file finding
HOST=lt.HOST
REPLAYPATH=lt.REPLAYPATH
UTILPATH=lt.UTILPATH
LTANAPATH=lt.LTANAPATH
ANATYPE=lt.ANATYPE
OUTPATH=lt.OUTPATH

##################################################################################################################################################
# Importing utility functions

sys.path.append("utility")
sys.path.append("cuts")
from utility import (
    is_hist,
    remove_bad_bins,
    integrate_hist_range,
    prune_hist,
    compute_staged_particle_subtraction_scales,
)
from prompt_trees import get_prompt_tree_name, get_rand_tree_name
from background_config import (
    BG_OPT_MM_PLOT_MAX,
    BG_OPT_MM_PLOT_MIN,
    BG_OPT_PREPASS_CONTEXT,
    BG_OVERSUB_WARN_FRACTION,
    BG_OVERSUB_WARN_MAX_RATIO,
    get_bg_scale_setting_key,
    build_bg_optimization_prepass_config,
    resolve_particle_subtraction_fallback_mode,
    resolve_particle_subtraction_mode,
    resolve_particle_subtraction_weight_clip_bounds,
    resolve_particle_subtraction_weight_denominator_floor,
    resolve_particle_subtraction_weight_warn_max,
    resolve_particle_subtraction_windows,
    resolve_bg_stat_scale1,
    resolve_bg_stat_scale2,
    get_particle_subtraction_setting_key,
    get_proton_contamination_cleaning_config,
    resolve_pion_subtraction_scope,
    validate_bg_optimization_prepass_config,
    get_active_bg_profile_name,
)
from pion_component_shapes import (
    load_kaon_simc_signal_shape,
    load_kaon_simc_sigma0_shape,
    load_setting_pion_component_shapes,
)
from pion_component_fits import (
    build_particle_subtraction_component_result,
    print_particle_subtraction_component_application_pages,
    print_particle_subtraction_component_fit_pages,
    print_particle_subtraction_component_template_pages,
    resolve_scope_component_shapes,
    resolve_scope_single_shape,
    serialize_particle_subtraction_component_result,
    load_or_resolve_pion_component_alignment,
)
from pion_component_subtraction import (
    _component_cache_event_coefficient,
    build_simc_shape_pion_control_weights,
    assert_component_subtraction_payload_ownership,
    build_t_bin_pion_parent_identity,
    compute_hist_closure_metrics,
    evaluate_particle_subtraction_component_fit_result,
    resolve_frozen_parent_application_policy,
    fill_simc_shape_pion_subtraction_templates,
    handle_particle_subtraction_fallback,
    iter_component_control_source_specs,
    print_particle_subtraction_weight_support_warning,
    simc_shape_pion_weight_from_value,
    summarize_particle_subtraction_component_payload,
    validate_authoritative_t_bin_pion_parent,
    validate_frozen_t_bin_pion_parent_collection,
)
from pion_hgcer_method_a_parallel_full_procedure import (
    MethodAParallelFullProcedureError,
    accepted_f6_3_artifact_paths,
    load_accepted_f6_3_authority,
    reconstruct_transient_factor_map,
    unavailable_parallel_source,
    validate_live_cache_parity,
)
from root_histogram_ownership import clone_root_histogram, fingerprint_histogram_content_error
from proton_contamination_weights import (
    get_kaon_proton_cleaning_event_payload,
    print_kaon_proton_cleaning_pages,
)


def _assert_canonical_t_edges(inpDict, t_bins, stage, phi_bins=None):
    """Record and enforce immutable paired canonical edges downstream."""
    canonical = inpDict.get("canonical_t_binning") if isinstance(inpDict, dict) else None
    if not isinstance(canonical, dict) or canonical.get("t_edges") is None:
        return True
    expected = np.asarray(canonical.get("t_edges"), dtype=float)
    actual = np.asarray(t_bins, dtype=float)
    maximum_difference = float("inf")
    if expected.shape == actual.shape and expected.size:
        maximum_difference = float(np.max(np.abs(expected - actual)))
    edge_tolerance = float(
        (get_proton_contamination_cleaning_config(inp_dict=inpDict).get("t_binning") or {}).get(
            "edge_tolerance", 1.0e-9
        )
    )
    matched = bool(
        expected.shape == actual.shape
        and expected.size >= 2
        and np.all(np.isfinite(actual))
        and maximum_difference <= edge_tolerance
    )
    canonical["canonical_edge_match"] = matched
    canonical["maximum_edge_difference"] = maximum_difference
    expected_phi = np.asarray(canonical.get("phi_edges", []), dtype=float)
    actual_phi = np.asarray(phi_bins if phi_bins is not None else expected_phi, dtype=float)
    maximum_phi_difference = float("inf")
    if expected_phi.shape == actual_phi.shape and expected_phi.size:
        maximum_phi_difference = float(np.max(np.abs(expected_phi - actual_phi)))
    phi_matched = bool(
        (expected_phi.size == 0 and phi_bins is None)
        or (
            expected_phi.shape == actual_phi.shape
            and expected_phi.size >= 2
            and np.all(np.isfinite(actual_phi))
            and maximum_phi_difference <= edge_tolerance
        )
    )
    canonical["canonical_phi_edge_match"] = phi_matched
    canonical["maximum_phi_edge_difference"] = maximum_phi_difference
    canonical.setdefault("edge_validation_by_stage", {})[str(stage)] = {
        "canonical_edge_match": matched,
        "maximum_edge_difference": maximum_difference,
        "edge_tolerance": edge_tolerance,
        "canonical_phi_edge_match": phi_matched,
        "maximum_phi_edge_difference": maximum_phi_difference,
    }
    if not (matched and phi_matched) and bool(get_proton_contamination_cleaning_config(inp_dict=inpDict).get("strict_mode", False)):
        raise RuntimeError("{} received non-canonical t/phi edges".format(stage))
    return bool(matched and phi_matched)
from mm_background_subtraction import (
    build_mm_background_weights,
    build_mm_background_weights_with_diagnostics,
    build_mm_residual_weights,
    clone_reset_hist,
    mm_background_weight_from_value,
)

##################################################################################################################################################

def integral_with_stat_error(hist):
    total = 0.0
    variance = 0.0
    for bin_index in range(1, hist.GetNbinsX() + 1):
        total += hist.GetBinContent(bin_index)
        bin_error = hist.GetBinError(bin_index)
        variance += bin_error * bin_error
    return total, math.sqrt(max(variance, 0.0))


def _measure_yield_with_current_uncertainty(
    final_hist, dummy_hist, data_charge_err, dummy_charge_err, bg_fit1_err, bg_fit2_err,
):
    """Apply the unchanged producer-owned yield/error arithmetic to one MM."""
    yld_stat_err = float("nan")
    try:
        yld, yld_stat_err = integral_with_stat_error(final_hist)
        dummy_yld, _ = integral_with_stat_error(dummy_hist)
        yld_data_norm_err = abs(yld) * data_charge_err
        yld_dummy_norm_err = abs(dummy_yld) * dummy_charge_err
        yld_err = np.sqrt(
            yld_stat_err**2 + yld_data_norm_err**2 + yld_dummy_norm_err**2
            + (abs(yld) * bg_fit1_err)**2 + (abs(yld) * bg_fit2_err)**2
        )
    except ZeroDivisionError:
        yld, yld_err = 0.0, -1000.0
    if not math.isfinite(yld):
        yld, yld_err = 0.0, -1000.0
    if not math.isfinite(yld_err):
        yld_err = -1000.0
    return float(yld), float(yld_stat_err), float(yld_err)


def _hist_integral(hist):
    if hist is None:
        return 0.0
    try:
        return float(hist.Integral())
    except Exception:
        return 0.0


def _clone_hist_for_plot(hist, scope="yield", role="display"):
    return clone_root_histogram(
        hist,
        scope=scope,
        role=role,
        optional=True,
        sumw2=False,
    )


def _clone_optional_hist_for_plot(hist):
    """Detach a diagnostic histogram when present, preserving intentional absence."""
    return _clone_hist_for_plot(hist) if hist is not None else None


def _open_root_pdf_page_stream(canvas, pdf_name, opened):
    if not opened:
        canvas.Print(pdf_name + "[")
        return True
    return opened


def _close_root_pdf_page_stream(pdf_name, opened, canvas_name):
    if not opened:
        return
    close_canvas = ROOT.TCanvas(canvas_name, "Canvas", 10, 10)
    close_canvas.Print(pdf_name + "]")
    close_canvas.Close()


def _clone_processed_entry(entry):
    cloned = {}
    for key, val in entry.items():
        if is_hist(val):
            cloned[key] = _clone_hist_for_plot(val)
        elif key == "_e8_2_baseline_stage_capture":
            cloned[key] = _clone_e8_2_detached_value(val)
        else:
            cloned[key] = val
    return cloned


def _clone_e8_2_detached_value(value):
    """Clone E.8.2 sidecar values without letting a cache retain ROOT aliases.

    Ordinary processed-entry values retain their historical clone semantics, while
    the new nested E.8.2 presentation capture must also detach its histogram
    children before the optional background-optimization cache reuses it.
    """
    if is_hist(value):
        return _clone_hist_for_plot(value)
    if isinstance(value, dict):
        return {
            key: _clone_e8_2_detached_value(item)
            for key, item in value.items()
        }
    if isinstance(value, list):
        return [_clone_e8_2_detached_value(item) for item in value]
    if isinstance(value, tuple):
        return tuple(_clone_e8_2_detached_value(item) for item in value)
    return value


def _resolve_hist_background_sample_root(hist, inpDict, background_name):
    phi_setting = hist.get("phi_setting")
    background_samples = hist.get("background_samples") or {}
    sample_entry = background_samples.get(background_name) or {}
    if not sample_entry:
        background_samples = (((inpDict.get("background_samples") or {}).get("by_phi") or {}).get(phi_setting, {}) or {})
        sample_entry = background_samples.get(background_name) or {}
    return sample_entry.get("root")


def _get_cached_kaon_signal_shape_payload(hist, inpDict, t_bins, phi_bins, context):
    if resolve_particle_subtraction_mode(inpDict) != "simc_shape_components":
        return None
    if str(inpDict.get("ParticleType", "")).strip().lower() != "kaon":
        return None

    cache_key = "_simc_kaon_signal_shape_payload"
    cached_payload = hist.get(cache_key)
    if cached_payload is not None:
        return cached_payload

    root_filename = hist.get("rootFileSimc")
    if not root_filename:
        simc_name = hist.get("InSIMCFilename")
        if simc_name:
            root_filename = os.path.join(OUTPATH, simc_name)

    cached_payload = load_kaon_simc_signal_shape(
        root_filename,
        inpDict,
        hist["phi_setting"],
        t_bins=t_bins,
        phi_bins=phi_bins,
        context=context,
    )
    hist[cache_key] = cached_payload
    return cached_payload


def _get_cached_kaon_sigma0_shape_payload(hist, inpDict, t_bins, phi_bins, context):
    if resolve_particle_subtraction_mode(inpDict) != "simc_shape_components":
        return None
    if str(inpDict.get("ParticleType", "")).strip().lower() != "kaon":
        return None

    cache_key = "_simc_kaon_sigma0_shape_payload"
    cached_payload = hist.get(cache_key)
    if cached_payload is not None:
        return cached_payload

    root_filename = _resolve_hist_background_sample_root(hist, inpDict, "sigma0")
    cached_payload = load_kaon_simc_sigma0_shape(
        root_filename,
        inpDict,
        hist["phi_setting"],
        t_bins=t_bins,
        phi_bins=phi_bins,
        context=context,
    )
    hist[cache_key] = cached_payload
    return cached_payload


def _clone_processed_dict(processed_dict):
    return {
        key: _clone_processed_entry(entry)
        for key, entry in processed_dict.items()
    }


def _make_bg_opt_bin_cache_key(t_bins, phi_bins, shift_mode):
    return (
        tuple(round(float(val), 8) for val in np.asarray(t_bins, dtype=float)),
        tuple(round(float(val), 8) for val in np.asarray(phi_bins, dtype=float)),
        str(shift_mode),
    )


def _normalized_bg_opt_cache_edges(edges):
    return [round(float(value), 8) for value in np.asarray(edges, dtype=float)]


def _build_bg_opt_data_cache_contract(inpDict, phi_setting, t_bins, phi_bins):
    """Describe the non-authoritative prepass cache and its source identity."""
    validate_bg_optimization_prepass_config(inpDict)
    return {
        "context": BG_OPT_PREPASS_CONTEXT,
        "particle_subtraction_mode": resolve_particle_subtraction_mode(inpDict),
        "particle_subtraction_fallback_mode": resolve_particle_subtraction_fallback_mode(inpDict),
        "authoritative_pion_parent_used": False,
        "free_component_fit_used": False,
        "Q2": str(inpDict.get("Q2", "")),
        "W": str(inpDict.get("W", "")),
        "epsilon": str(inpDict.get("EPSSET", "")),
        "phi_setting": str(phi_setting),
        "shift_mode": str(inpDict.get("shift_mode", "raw")),
        "t_edges": _normalized_bg_opt_cache_edges(t_bins),
        "phi_edges": _normalized_bg_opt_cache_edges(phi_bins),
    }


def _validate_bg_opt_data_cache_contract(data_base_cache, inpDict, phi_setting, t_bins, phi_bins):
    if not isinstance(data_base_cache, dict):
        raise RuntimeError("bg_optimizer_candidate_missing_prepass_cache")
    expected = _build_bg_opt_data_cache_contract(inpDict, phi_setting, t_bins, phi_bins)
    actual = data_base_cache.get("_cache_contract")
    if not isinstance(actual, dict):
        raise RuntimeError("bg_optimizer_candidate_cache_contract_mismatch: missing_contract")
    for key, expected_value in expected.items():
        if actual.get(key) != expected_value:
            raise RuntimeError(
                "bg_optimizer_candidate_cache_contract_mismatch: {}".format(key)
            )
    return True


def _resolve_bg_opt_prepass_data_cache(hist, inpDict, t_bins, phi_bins, phi_setting):
    """Return a validated prepass cache; never treat it as a production cache."""
    if not bool(inpDict.get("bg_opt_use_data_cache")):
        return None
    validate_bg_optimization_prepass_config(inpDict)
    data_base_cache = hist.get("_bg_opt_data_base_cache")
    _validate_bg_opt_data_cache_contract(
        data_base_cache,
        inpDict,
        phi_setting,
        t_bins,
        phi_bins,
    )
    return data_base_cache


def _warn_if_oversub_diagnostics(inpDict, diagnostics, phi_setting, t_bin_index, phi_bin_index, fit_stage):
    if not diagnostics or bool(inpDict.get("suppress_bg_opt_warnings", False)):
        return
    fraction = float(diagnostics.get("affected_lambda_fraction", 0.0) or 0.0)
    max_ratio = float(diagnostics.get("max_unclamped_ratio", 0.0) or 0.0)
    if fraction > float(BG_OVERSUB_WARN_FRACTION) or max_ratio > float(BG_OVERSUB_WARN_MAX_RATIO):
        affected_mm_range = diagnostics.get("affected_mm_range")
        print(
            "WARNING: empirical MM background over-subtraction diagnostic exceeded threshold\n"
            "  epsset = {}\n"
            "  phi_setting = {}\n"
            "  t_bin = {}\n"
            "  phi_bin = {}\n"
            "  fit_stage = {}\n"
            "  affected_lambda_fraction = {:.4f}\n"
            "  max_unclamped_ratio = {:.4f}\n"
            "  oversub_bin_count = {}\n"
            "  affected_mm_range = {}".format(
                inpDict.get("EPSSET", ""),
                phi_setting,
                int(t_bin_index) + 1,
                int(phi_bin_index) + 1,
                fit_stage,
                fraction,
                max_ratio,
                int(diagnostics.get("oversub_bin_count", 0) or 0),
                affected_mm_range,
            )
        )


def _extract_stage_window_yields(entry, mm_min, mm_max):
    stage_map = {
        "raw_prompt": "H_MM_RAW_PROMPT_DATA",
        "after_random_subtraction": "H_MM_AFTER_RANDOM_DATA",
        "after_dummy_subtraction": "H_MM_nosub_DATA",
        "after_pion_subtraction": "H_MM_pisub_DATA",
        "after_empirical_fit1": "H_MM_fit1sub_DATA",
        "after_empirical_fit2": "H_MM_DATA",
        "final_lambda_window": "H_MM_DATA",
    }
    yields = {}
    for stage_name, hist_key in stage_map.items():
        hist = entry.get(hist_key)
        if hist is None:
            yields[stage_name] = None
            continue
        try:
            yields[stage_name] = float(integrate_hist_range(hist, mm_min, mm_max))
        except Exception:
            yields[stage_name] = None
    return yields


def _fill_t_vs_tmin_hist(hist, particle_type, pol, w, q2, minus_t, weight=None):
    minus_tmin = calculate_tmin(particle_type, pol, w, q2)
    if not (math.isfinite(minus_tmin) and math.isfinite(minus_t)):
        return

    if weight is None:
        hist.Fill(minus_tmin, minus_t)
    else:
        hist.Fill(minus_tmin, minus_t, weight)


def _get_simc_true_theta_cm_deg(evt, particle_type, pol):
    """Prefer the native SIMC truth theta_cm branch; fall back to kinematic reconstruction."""
    try:
        theta_cm_true = float(evt.thetacm)
    except AttributeError:
        theta_cm_true = float("nan")

    if math.isfinite(theta_cm_true):
        return math.degrees(abs(theta_cm_true))

    try:
        minus_t_true = -evt.ti
        return calculate_theta_cm_deg(particle_type, pol, evt.Wi, evt.Q2i, minus_t_true)
    except AttributeError:
        return float("nan")


def _init_ave_event_cache():
    cache_template = {
        "adj_t": [],
        "adj_MM": [],
        "theta_cm_deg": [],
        "Q2": [],
        "W": [],
        "epsilon": [],
        "ssxptar": [],
        "ssyptar": [],
        "hsxptar": [],
        "hsyptar": [],
        "allcuts": [],
        "nommcuts": [],
        "mm_offset": [],
        "t_index": [],
        "phi_index": [],
        "phi_shift_deg": [],
        "source_label": [],
        "source_entry_index": [],
        "proton_cleaning_factor": [],
        "proton_rf_accept": [],
    }
    return {
        key: {name: values.copy() for name, values in cache_template.items()}
        for key in ("prompt", "dummy", "rand", "dummy_rand")
    }


def _append_ave_event(
    cache_section,
    adj_t,
    adj_MM,
    theta_cm_deg,
    q2,
    w,
    epsilon,
    ssxptar,
    ssyptar,
    hsxptar,
    hsyptar,
    allcuts,
    nommcuts,
    mm_offset=0.0,
    t_index=-1,
    phi_index=-1,
    phi_shift_deg=float("nan"),
    source_label="",
    source_entry_index=-1,
    proton_cleaning_factor=1.0,
    proton_rf_accept=True,
):
    if not (allcuts or nommcuts):
        return

    cache_section["adj_t"].append(adj_t)
    cache_section["adj_MM"].append(adj_MM)
    cache_section["theta_cm_deg"].append(theta_cm_deg)
    cache_section["Q2"].append(q2)
    cache_section["W"].append(w)
    cache_section["epsilon"].append(epsilon)
    cache_section["ssxptar"].append(ssxptar)
    cache_section["ssyptar"].append(ssyptar)
    cache_section["hsxptar"].append(hsxptar)
    cache_section["hsyptar"].append(hsyptar)
    cache_section["allcuts"].append(bool(allcuts))
    cache_section["nommcuts"].append(bool(nommcuts))
    cache_section["mm_offset"].append(mm_offset)
    cache_section["t_index"].append(int(t_index))
    cache_section["phi_index"].append(int(phi_index))
    cache_section["phi_shift_deg"].append(phi_shift_deg)
    cache_section["source_label"].append(str(source_label))
    cache_section["source_entry_index"].append(int(source_entry_index))
    cache_section["proton_cleaning_factor"].append(float(proton_cleaning_factor))
    cache_section["proton_rf_accept"].append(bool(proton_rf_accept))


def _freeze_ave_event_cache(event_cache):
    frozen_cache = {}
    for cache_key, cache_section in event_cache.items():
        frozen_section = {
            "adj_t": np.asarray(cache_section["adj_t"], dtype=np.float64),
            "adj_MM": np.asarray(cache_section["adj_MM"], dtype=np.float64),
            "theta_cm_deg": np.asarray(cache_section["theta_cm_deg"], dtype=np.float64),
            "Q2": np.asarray(cache_section["Q2"], dtype=np.float64),
            "W": np.asarray(cache_section["W"], dtype=np.float64),
            "epsilon": np.asarray(cache_section["epsilon"], dtype=np.float64),
            "ssxptar": np.asarray(cache_section["ssxptar"], dtype=np.float64),
            "ssyptar": np.asarray(cache_section["ssyptar"], dtype=np.float64),
            "hsxptar": np.asarray(cache_section["hsxptar"], dtype=np.float64),
            "hsyptar": np.asarray(cache_section["hsyptar"], dtype=np.float64),
            "allcuts": np.asarray(cache_section["allcuts"], dtype=bool),
            "nommcuts": np.asarray(cache_section["nommcuts"], dtype=bool),
            "mm_offset": np.asarray(cache_section["mm_offset"], dtype=np.float64),
            "t_index": np.asarray(cache_section["t_index"], dtype=np.int32),
            "phi_index": np.asarray(cache_section["phi_index"], dtype=np.int32),
            "phi_shift_deg": np.asarray(cache_section["phi_shift_deg"], dtype=np.float64),
            "source_label": np.asarray(cache_section["source_label"], dtype=object),
            "source_entry_index": np.asarray(cache_section["source_entry_index"], dtype=np.int32),
            "proton_cleaning_factor": np.asarray(cache_section["proton_cleaning_factor"], dtype=np.float64),
            "proton_rf_accept": np.asarray(cache_section["proton_rf_accept"], dtype=bool),
        }
        frozen_section["allcut_bin_index"] = _build_allcut_bin_index(frozen_section)
        frozen_section["nommcut_bin_index"] = _build_nommcut_bin_index(frozen_section)
        frozen_cache[cache_key] = frozen_section
    return frozen_cache


def _build_allcut_bin_index(cache_section):
    bin_index = {}
    for idx in np.flatnonzero(cache_section["allcuts"]):
        t_bin = int(cache_section["t_index"][idx])
        phi_bin = int(cache_section["phi_index"][idx])
        if t_bin < 0 or phi_bin < 0:
            continue
        bin_index.setdefault((t_bin, phi_bin), []).append(int(idx))
    return {
        key: np.asarray(indices, dtype=np.int32)
        for key, indices in bin_index.items()
    }


def _build_nommcut_bin_index(cache_section):
    bin_index = {}
    for idx in np.flatnonzero(cache_section["nommcuts"]):
        t_bin = int(cache_section["t_index"][idx])
        phi_bin = int(cache_section["phi_index"][idx])
        if t_bin < 0 or phi_bin < 0:
            continue
        bin_index.setdefault((t_bin, phi_bin), []).append(int(idx))
    return {
        key: np.asarray(indices, dtype=np.int32)
        for key, indices in bin_index.items()
    }


def _noop_progress_bar(*args, **kwargs):
    return None


def _init_ave_simc_event_cache():
    return {
        "minus_t": [],
        "Q2": [],
        "W": [],
        "epsilon": [],
        "ssxptar": [],
        "ssyptar": [],
        "hsxptar": [],
        "hsyptar": [],
        "iter_weight": [],
    }


def _append_ave_simc_event(cache_section, minus_t, q2, w, epsilon, ssxptar, ssyptar, hsxptar, hsyptar, iter_weight):
    cache_section["minus_t"].append(minus_t)
    cache_section["Q2"].append(q2)
    cache_section["W"].append(w)
    cache_section["epsilon"].append(epsilon)
    cache_section["ssxptar"].append(ssxptar)
    cache_section["ssyptar"].append(ssyptar)
    cache_section["hsxptar"].append(hsxptar)
    cache_section["hsyptar"].append(hsyptar)
    cache_section["iter_weight"].append(iter_weight)


def _freeze_ave_simc_event_cache(event_cache):
    return {
        "minus_t": np.asarray(event_cache["minus_t"], dtype=np.float64),
        "Q2": np.asarray(event_cache["Q2"], dtype=np.float64),
        "W": np.asarray(event_cache["W"], dtype=np.float64),
        "epsilon": np.asarray(event_cache["epsilon"], dtype=np.float64),
        "ssxptar": np.asarray(event_cache["ssxptar"], dtype=np.float64),
        "ssyptar": np.asarray(event_cache["ssyptar"], dtype=np.float64),
        "hsxptar": np.asarray(event_cache["hsxptar"], dtype=np.float64),
        "hsyptar": np.asarray(event_cache["hsyptar"], dtype=np.float64),
        "iter_weight": np.asarray(event_cache["iter_weight"], dtype=np.float64),
    }


def _iter_yield_source_specs(
    data_event_cache,
    sub_event_cache,
    normfac_data,
    normfac_dummy,
    nWindows,
    scale_factor,
    pion_component_payload=None,
):
    yield {
        "cache_section": data_event_cache["prompt"],
        "coefficient": float(normfac_data),
        "apply_pion_weight": False,
    }
    yield {
        "cache_section": data_event_cache["rand"],
        "coefficient": -float(normfac_data) / float(nWindows),
        "apply_pion_weight": False,
    }
    yield {
        "cache_section": data_event_cache["dummy"],
        "coefficient": -float(normfac_dummy),
        "apply_pion_weight": False,
    }
    yield {
        "cache_section": data_event_cache["dummy_rand"],
        "coefficient": float(normfac_dummy) / float(nWindows),
        "apply_pion_weight": False,
    }

    if sub_event_cache is None:
        return

    if pion_component_payload is not None:
        for source_spec in iter_component_control_source_specs(
            sub_event_cache,
            normfac_data,
            normfac_dummy,
            nWindows,
            positive_template=False,
        ):
            source_spec = dict(source_spec)
            source_spec["apply_pion_weight"] = True
            yield source_spec
        return

    if scale_factor == 0.0:
        return

    yield {
        "cache_section": sub_event_cache["prompt"],
        "coefficient": -float(scale_factor) * float(normfac_data),
        "apply_pion_weight": False,
    }
    yield {
        "cache_section": sub_event_cache["rand"],
        "coefficient": float(scale_factor) * float(normfac_data) / float(nWindows),
        "apply_pion_weight": False,
    }
    yield {
        "cache_section": sub_event_cache["dummy"],
        "coefficient": float(scale_factor) * float(normfac_dummy),
        "apply_pion_weight": False,
    }
    yield {
        "cache_section": sub_event_cache["dummy_rand"],
        "coefficient": -float(scale_factor) * float(normfac_dummy) / float(nWindows),
        "apply_pion_weight": False,
    }


def _fill_yield_background_templates_for_bin(
    template_hists,
    source_specs,
    mm_reference_hist,
    mm_background_weights,
    t_index,
    phi_index,
    particle_type,
    pol,
    pion_component_payload=None,
    residual_weights=None,
):
    for source_spec in source_specs:
        cache_section = source_spec.get("cache_section")
        coeff = float(source_spec.get("coefficient", 0.0) or 0.0)
        apply_pion_weight = bool(source_spec.get("apply_pion_weight"))
        if cache_section is None or coeff == 0.0:
            continue

        bin_indices = cache_section.get("allcut_bin_index", {}).get((t_index, phi_index))
        if bin_indices is None:
            bin_indices = range(len(cache_section["adj_MM"]))

        for idx in bin_indices:
            if not cache_section["allcuts"][idx]:
                continue
            if int(cache_section["t_index"][idx]) != t_index or int(cache_section["phi_index"][idx]) != phi_index:
                continue

            adj_mm = cache_section["adj_MM"][idx]
            event_weight = coeff
            proton_factor = 1.0
            if "proton_cleaning_factor" in cache_section:
                proton_factor = float(cache_section["proton_cleaning_factor"][idx])
            event_weight *= proton_factor
            if apply_pion_weight:
                event_weight *= simc_shape_pion_weight_from_value(
                    adj_mm,
                    pion_component_payload["H_pion_control_model"],
                    pion_component_payload["weights"],
                )
            event_weight *= mm_background_weight_from_value(
                adj_mm,
                mm_reference_hist,
                mm_background_weights,
                residual_weights=residual_weights,
            )
            if event_weight == 0.0:
                continue

            adj_t = cache_section["adj_t"][idx]
            q2 = cache_section["Q2"][idx]
            w = cache_section["W"][idx]
            ssxptar = cache_section["ssxptar"][idx]
            ssyptar = cache_section["ssyptar"][idx]
            hsxptar = cache_section["hsxptar"][idx]
            hsyptar = cache_section["hsyptar"][idx]
            theta_cm_vals = cache_section.get("theta_cm_deg")
            if theta_cm_vals is None:
                theta_cm_deg = calculate_theta_cm_deg(particle_type, pol, w, q2, adj_t)
            else:
                theta_cm_deg = theta_cm_vals[idx]

            template_hists["t"].Fill(adj_t, event_weight)
            template_hists["Q2"].Fill(q2, event_weight)
            template_hists["W"].Fill(w, event_weight)
            template_hists["q2_w"].Fill(q2, w, event_weight)
            _fill_t_vs_tmin_hist(
                template_hists["t_vs_tmin"],
                particle_type,
                pol,
                w,
                q2,
                adj_t,
                weight=event_weight,
            )

            if math.isfinite(theta_cm_deg):
                template_hists["theta_cm"].Fill(theta_cm_deg, event_weight)
            template_hists["ssxptar"].Fill(ssxptar, event_weight)
            template_hists["ssyptar"].Fill(ssyptar, event_weight)
            template_hists["hsxptar"].Fill(hsxptar, event_weight)
            template_hists["hsyptar"].Fill(hsyptar, event_weight)


def _subtract_yield_mm_background_for_bin(
    hist_bin_dict,
    j,
    k,
    mm_reference_hist,
    background_hist,
    data_event_cache,
    sub_event_cache,
    normfac_data,
    normfac_dummy,
    nWindows,
    scale_factor,
    particle_type,
    pol,
    pion_component_payload=None,
    residual_weights=None,
):
    mm_background_weights, diagnostics = build_mm_background_weights_with_diagnostics(
        mm_reference_hist,
        background_hist,
    )
    template_hists = {
        "t": clone_reset_hist(hist_bin_dict["H_t_DATA_{}_{}".format(j, k)], "_bg_template"),
        "Q2": clone_reset_hist(hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)], "_bg_template"),
        "W": clone_reset_hist(hist_bin_dict["H_W_DATA_{}_{}".format(j, k)], "_bg_template"),
        "q2_w": clone_reset_hist(hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)], "_bg_template"),
        "theta_cm": clone_reset_hist(hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)], "_bg_template"),
        "ssxptar": clone_reset_hist(hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)], "_bg_template"),
        "ssyptar": clone_reset_hist(hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)], "_bg_template"),
        "hsxptar": clone_reset_hist(hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)], "_bg_template"),
        "hsyptar": clone_reset_hist(hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)], "_bg_template"),
        "t_vs_tmin": clone_reset_hist(hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)], "_bg_template"),
    }

    _fill_yield_background_templates_for_bin(
        template_hists,
        _iter_yield_source_specs(
            data_event_cache,
            sub_event_cache,
            normfac_data,
            normfac_dummy,
            nWindows,
            scale_factor,
            pion_component_payload=pion_component_payload,
        ),
        mm_reference_hist,
        mm_background_weights,
        j,
        k,
        particle_type,
        pol,
        pion_component_payload=pion_component_payload,
        residual_weights=residual_weights,
    )

    hist_bin_dict["H_t_DATA_{}_{}".format(j, k)].Add(template_hists["t"], -1)
    hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)].Add(template_hists["Q2"], -1)
    hist_bin_dict["H_W_DATA_{}_{}".format(j, k)].Add(template_hists["W"], -1)
    hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)].Add(template_hists["q2_w"], -1)
    hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)].Add(template_hists["theta_cm"], -1)
    hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)].Add(template_hists["ssxptar"], -1)
    hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)].Add(template_hists["ssyptar"], -1)
    hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)].Add(template_hists["hsxptar"], -1)
    hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)].Add(template_hists["hsyptar"], -1)
    hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)].Add(template_hists["t_vs_tmin"], -1)

    return mm_background_weights, diagnostics


def _build_yield_component_template_hists(hist_bin_dict, j, k):
    return {
        "Q2": clone_reset_hist(hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "W": clone_reset_hist(hist_bin_dict["H_W_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "q2_w": clone_reset_hist(hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "theta_cm": clone_reset_hist(hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "t": clone_reset_hist(hist_bin_dict["H_t_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "hsxptar": clone_reset_hist(hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "hsyptar": clone_reset_hist(hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "ssxptar": clone_reset_hist(hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "ssyptar": clone_reset_hist(hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "t_vs_tmin": clone_reset_hist(hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "mm": clone_reset_hist(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)], "_pi_component_template"),
        "mm_nosub": clone_reset_hist(hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)], "_pi_component_template"),
    }


def _accepted_component_payload(payload):
    """Return one accepted component application payload or ``None``.

    Both empirical MM-background stages for a cell must receive this same
    object.  Resolving it once prevents a stale payload from another control
    flow from entering either stage.
    """
    return payload if isinstance(payload, dict) and payload.get("accepted") else None


def _resolve_required_t_bin_parent(parent_results, inpDict, phi_setting, t_index, t_bins):
    """Return the validated authoritative parent for one yield t bin."""
    parent = parent_results[t_index] if t_index < len(parent_results) else None
    t_edges = [float(t_bins[t_index]), float(t_bins[t_index + 1])]
    fit_result = validate_authoritative_t_bin_pion_parent(
        parent,
        inpDict,
        phi_setting,
        t_index,
        t_edges,
    )
    expected_identity = build_t_bin_pion_parent_identity(
        inpDict,
        phi_setting,
        t_index,
        t_edges,
    )
    if parent.get("pion_parent_id") != expected_identity["pion_parent_id"]:
        raise RuntimeError("invalid_authoritative_t_bin_pion_parent:pion_parent_id")
    return parent, fit_result


def _apply_zero_parent_pion_subtraction_for_bin(hist_bin_dict, j, k, policy):
    """Record an explicit applied-zero child result without mutating data."""
    empty_mm = clone_reset_hist(
        hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)], "_pion_parent_applied_zero"
    )
    empty_full = clone_reset_hist(
        hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)], "_pion_parent_applied_zero"
    )
    return {
        "accepted": True,
        "applied_zero": True,
        "fallback_used": True,
        "fallback_mode": "zero",
        "application_action": "zero",
        "child_valid": True,
        "pion_parent_id": policy.get("parent_id"),
        "parent_fit_accepted": policy.get("fit_accepted"),
        "fallback_reason": policy.get("reason"),
        "H_pion_subtraction_template_MM": empty_mm,
        "H_pion_subtraction_template_MM_nosub": empty_full,
        "particle_subtraction_effective_scale": 0.0,
        "weighted_pion_integral": 0.0,
        "weighted_pion_integral_cut": 0.0,
        "weighted_pion_integral_full": 0.0,
        "application_policy": dict(policy),
    }


def _apply_single_scale_parent_pion_subtraction_for_bin(
    hist_bin_dict, j, k, component_fit_result, sub_event_cache,
    normfac_data, normfac_dummy, nWindows, particle_type, pol, inpDict, policy,
):
    """Use the frozen signed child cache for a scalar fallback, never trees."""
    if sub_event_cache is None:
        raise RuntimeError("single_scale_parent_fallback_missing_authoritative_child_cache")
    reference = (component_fit_result or {}).get("H_pion_control_input")
    if reference is None:
        raise RuntimeError("single_scale_parent_fallback_missing_parent_control_input")
    templates = _build_yield_component_template_hists(hist_bin_dict, j, k)
    unit_weights = np.ones(int(reference.GetNbinsX()) + 2, dtype=np.float64)
    fill_stats = fill_simc_shape_pion_subtraction_templates(
        templates,
        iter_component_control_source_specs(
            sub_event_cache, normfac_data, normfac_dummy, nWindows, positive_template=True
        ),
        reference,
        unit_weights,
        {"t_index": j, "phi_index": k},
        particle_type,
        pol,
    )
    windows = resolve_particle_subtraction_windows(
        particle_type, "pion", 0.0, inp_dict=inpDict, phi_setting=inpDict.get("phi_setting")
    )
    try:
        scale_components = compute_staged_particle_subtraction_scales(
            hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
            templates["mm_nosub"], windows,
            context="frozen-parent single-scale ({}, t{}, phi{})".format(
                inpDict.get("phi_setting", ""), j + 1, k + 1
            ),
        )
        scale_factor = float(scale_components["total_scale_factor"])
    except ZeroDivisionError:
        scale_components, scale_factor = None, 0.0
    for template in templates.values():
        template.Scale(scale_factor)
    before = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
    before_full = _clone_hist_for_plot(hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)])
    for key, template_key in (
        ("H_Q2_DATA_{}_{}", "Q2"), ("H_W_DATA_{}_{}", "W"),
        ("H_Q2_vs_W_DATA_{}_{}", "q2_w"), ("H_theta_cm_DATA_{}_{}", "theta_cm"),
        ("H_t_DATA_{}_{}", "t"), ("H_hsxptar_DATA_{}_{}", "hsxptar"),
        ("H_hsyptar_DATA_{}_{}", "hsyptar"), ("H_ssxptar_DATA_{}_{}", "ssxptar"),
        ("H_ssyptar_DATA_{}_{}", "ssyptar"), ("H_t_vs_tmin_DATA_{}_{}", "t_vs_tmin"),
        ("H_MM_fit1sub_DATA_{}_{}", "mm_nosub"), ("H_MM_pisub_DATA_{}_{}", "mm_nosub"),
        ("H_MM_DATA_{}_{}", "mm"),
    ):
        hist_bin_dict[key.format(j, k)].Add(templates[template_key], -1.0)
    after = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
    after_full = _clone_hist_for_plot(before_full)
    after_full.Add(templates["mm_nosub"], -1.0)
    return {
        "accepted": True,
        "fallback_used": True,
        "fallback_mode": "single_scale",
        "application_action": "single_scale",
        "child_valid": True,
        "pion_parent_id": policy.get("parent_id"),
        "parent_fit_accepted": policy.get("fit_accepted"),
        "fallback_reason": policy.get("reason"),
        "H_pion_subtraction_template_MM": templates["mm"],
        "H_pion_subtraction_template_MM_nosub": templates["mm_nosub"],
        "H_MM_before_pion_subtraction": before,
        "H_MM_after_pion_subtraction": after,
        "H_MM_nosub_before_pion_subtraction": before_full,
        "H_MM_nosub_after_pion_subtraction": after_full,
        "particle_subtraction_effective_scale": scale_factor,
        "weighted_pion_integral": _hist_integral(templates["mm_nosub"]),
        "weighted_pion_integral_cut": _hist_integral(templates["mm"]),
        "weighted_pion_integral_full": _hist_integral(templates["mm_nosub"]),
        "application_policy": dict(policy),
        "diagnostics": {
            "source_definition": "authoritative_pion_control_cache",
            "scale_components": scale_components,
            **dict(fill_stats or {}),
        },
    }


def _apply_component_pion_subtraction_for_bin(
    hist_bin_dict,
    j,
    k,
    component_fit_result,
    sub_event_cache,
    normfac_data,
    normfac_dummy,
    nWindows,
    particle_type,
    pol,
    inpDict,
    parent_metadata=None,
):
    gate_result = evaluate_particle_subtraction_component_fit_result(component_fit_result, inpDict)
    payload = {
        "accepted": False,
        "fallback_used": True,
        "fallback_mode": gate_result.get("fallback_mode"),
        "fallback_reason": gate_result.get("reason") or "component-fit result rejected",
        "analysis_scope": component_fit_result.get("analysis_scope") if isinstance(component_fit_result, dict) else None,
        "particle_subtraction_mode": component_fit_result.get("particle_subtraction_mode") if isinstance(component_fit_result, dict) else None,
        "particle_subtraction_setting_key": component_fit_result.get("particle_subtraction_setting_key") if isinstance(component_fit_result, dict) else None,
        "particle_subtraction_phi_setting": component_fit_result.get("particle_subtraction_phi_setting") if isinstance(component_fit_result, dict) else None,
        "resolved_subtraction_config": deepcopy(
            component_fit_result.get("resolved_subtraction_config") or {}
        ) if isinstance(component_fit_result, dict) else {},
        "fit_mode": component_fit_result.get("fit_mode") if isinstance(component_fit_result, dict) else None,
        "fit_mode_pion": component_fit_result.get("fit_mode_pion") if isinstance(component_fit_result, dict) else None,
        "fit_mode_kaon": component_fit_result.get("fit_mode_kaon") if isinstance(component_fit_result, dict) else None,
        "fit_status_pion": component_fit_result.get("fit_status_pion") if isinstance(component_fit_result, dict) else None,
        "fit_status_kaon": component_fit_result.get("fit_status_kaon") if isinstance(component_fit_result, dict) else None,
        "fit_validation_pion": bool((gate_result.get("diagnostics") or {}).get("fit_validation_pion")),
        "fit_validation_kaon": bool((gate_result.get("diagnostics") or {}).get("fit_validation_kaon")),
    }
    if isinstance(parent_metadata, dict):
        parent_policy = resolve_frozen_parent_application_policy(parent_metadata, inpDict)
        payload.update(
            {
                "pion_parent_id": parent_metadata.get("pion_parent_id"),
                "parent_t_bin_index": parent_metadata.get("t_bin_index"),
                "parent_fit_status": (parent_metadata.get("fit_result") or {}).get("fit_status_kaon"),
                "parent_fit_accepted": parent_policy.get("fit_accepted"),
                "application_action": parent_policy.get("action"),
                "application_policy": parent_policy,
                "child_application_mode": "parent_weight_times_child_control",
                "child_application_status": "pending",
                "child_application_accepted": False,
                "child_control_support": {},
            }
        )
    if not gate_result["accepted"]:
        payload["child_application_status"] = "parent_fit_rejected_by_policy"
        return handle_particle_subtraction_fallback(
            payload,
            payload["fallback_reason"],
            context="calculate_yield component pion subtraction ({}, t{}, phi{})".format(
                inpDict.get("phi_setting", ""),
                int(j) + 1,
                int(k) + 1,
            ),
        )
    if sub_event_cache is None:
        payload["child_application_status"] = "missing_child_control_cache"
        return handle_particle_subtraction_fallback(
            payload,
            "missing sub_event_cache for component-weight subtraction",
            context="calculate_yield component pion subtraction ({}, t{}, phi{})".format(
                inpDict.get("phi_setting", ""),
                int(j) + 1,
                int(k) + 1,
            ),
        )

    clip_min, clip_max = resolve_particle_subtraction_weight_clip_bounds(inpDict)
    weight_payload = build_simc_shape_pion_control_weights(
        component_fit_result,
        clip_min=clip_min,
        clip_max=clip_max,
        denom_floor=resolve_particle_subtraction_weight_denominator_floor(inpDict),
    )
    stage_weight_payload = build_simc_shape_pion_control_weights(
        component_fit_result,
        clip_min=clip_min,
        clip_max=clip_max,
        denom_floor=resolve_particle_subtraction_weight_denominator_floor(inpDict),
        model_variant="staged",
    )
    print_particle_subtraction_weight_support_warning(
        weight_payload,
        context="calculate_yield component pion subtraction",
        phi_setting=inpDict.get("phi_setting", ""),
        t_bin=int(j) + 1,
        phi_bin=int(k) + 1,
    )

    if weight_payload["diagnostics"]["pion_weight_max"] > resolve_particle_subtraction_weight_warn_max(inpDict):
        print(
            "WARNING: pion component weight exceeded threshold\n"
            "  phi_setting = {}\n"
            "  t_bin = {}\n"
            "  phi_bin = {}\n"
            "  max_weight = {:.4f}".format(
                inpDict.get("phi_setting", ""),
                int(j) + 1,
                int(k) + 1,
                float(weight_payload["diagnostics"]["pion_weight_max"]),
            )
        )

    template_hists = _build_yield_component_template_hists(hist_bin_dict, j, k)
    fill_stats = fill_simc_shape_pion_subtraction_templates(
        template_hists,
        iter_component_control_source_specs(
            sub_event_cache,
            normfac_data,
            normfac_dummy,
            nWindows,
            positive_template=True,
        ),
        weight_payload["H_pion_control_model"],
        weight_payload["weights"],
        {"t_index": j, "phi_index": k},
        particle_type,
        pol,
    )

    h_mm_before = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
    h_mm_nosub_before = _clone_hist_for_plot(hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)])
    h_mm_after = None
    h_mm_nosub_after_stage_model = _clone_hist_for_plot(h_mm_nosub_before)
    if h_mm_nosub_after_stage_model is not None and stage_weight_payload.get("H_kaon_pion_model") is not None:
        h_mm_nosub_after_stage_model.Add(stage_weight_payload["H_kaon_pion_model"], -1.0)
    h_mm_nosub_after_final_model = _clone_hist_for_plot(h_mm_nosub_before)
    if h_mm_nosub_after_final_model is not None and weight_payload.get("H_kaon_pion_model") is not None:
        h_mm_nosub_after_final_model.Add(weight_payload["H_kaon_pion_model"], -1.0)

    hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)].Add(template_hists["Q2"], -1.0)
    hist_bin_dict["H_W_DATA_{}_{}".format(j, k)].Add(template_hists["W"], -1.0)
    hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)].Add(template_hists["q2_w"], -1.0)
    hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)].Add(template_hists["theta_cm"], -1.0)
    hist_bin_dict["H_t_DATA_{}_{}".format(j, k)].Add(template_hists["t"], -1.0)
    hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)].Add(template_hists["hsxptar"], -1.0)
    hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)].Add(template_hists["hsyptar"], -1.0)
    hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)].Add(template_hists["ssxptar"], -1.0)
    hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)].Add(template_hists["ssyptar"], -1.0)
    hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)].Add(template_hists["t_vs_tmin"], -1.0)
    hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)].Add(template_hists["mm_nosub"], -1.0)
    hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)].Add(template_hists["mm_nosub"], -1.0)
    hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Add(template_hists["mm"], -1.0)
    h_mm_after = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
    h_mm_nosub_after = _clone_hist_for_plot(h_mm_nosub_before)
    h_mm_nosub_after.Add(template_hists["mm_nosub"], -1.0)

    pion_control_integral = _hist_integral(component_fit_result.get("H_pion_control_input"))
    weighted_pion_integral_cut = _hist_integral(template_hists["mm"])
    weighted_pion_integral_full = _hist_integral(template_hists["mm_nosub"])
    effective_scale = weighted_pion_integral_full / pion_control_integral if pion_control_integral > 0.0 else 0.0
    event_template_closure = compute_hist_closure_metrics(
        weight_payload.get("H_kaon_pion_model"),
        template_hists["mm_nosub"],
    )

    payload.update(
        {
            "accepted": True,
            "fallback_used": False,
            "fallback_reason": "",
            "particle_subtraction_effective_scale": float(effective_scale),
            "weighted_pion_integral": float(weighted_pion_integral_full),
            "weighted_pion_integral_cut": float(weighted_pion_integral_cut),
            "weighted_pion_integral_full": float(weighted_pion_integral_full),
            "kaon_integral_before_pion_sub": _hist_integral(h_mm_before),
            "kaon_integral_after_pion_sub": _hist_integral(h_mm_after),
            "kaon_integral_before_pion_sub_full": _hist_integral(h_mm_nosub_before),
            "kaon_integral_after_pion_sub_full": _hist_integral(h_mm_nosub_after),
            "H_pion_control_model": weight_payload["H_pion_control_model"],
            "H_kaon_pion_model": weight_payload["H_kaon_pion_model"],
            "H_weighted_pion_control_model": weight_payload.get("H_weighted_pion_control_model"),
            "H_pion_weight_vs_MM": weight_payload["H_pion_weight_vs_MM"],
            "H_pion_control_model_stage": stage_weight_payload["H_pion_control_model"],
            "H_kaon_pion_model_stage": stage_weight_payload["H_kaon_pion_model"],
            "H_weighted_pion_control_model_stage": stage_weight_payload.get("H_weighted_pion_control_model"),
            "H_pion_weight_vs_MM_stage": stage_weight_payload["H_pion_weight_vs_MM"],
            "weights": weight_payload["weights"],
            "H_pion_subtraction_template_MM": template_hists["mm"],
            "H_pion_subtraction_template_MM_nosub": template_hists["mm_nosub"],
            "H_pion_subtraction_template_t": template_hists["t"],
            "H_MM_before_pion_subtraction": h_mm_before,
            "H_MM_after_pion_subtraction": h_mm_after,
            "H_MM_nosub_before_pion_subtraction": h_mm_nosub_before,
            "H_MM_nosub_after_pion_subtraction": h_mm_nosub_after,
            "H_MM_nosub_after_pion_subtraction_model_stage": h_mm_nosub_after_stage_model,
            "H_MM_nosub_after_pion_subtraction_model_final": h_mm_nosub_after_final_model,
            "diagnostics": {
                **deepcopy(weight_payload["diagnostics"]),
                "weight_diagnostics_stage": deepcopy(stage_weight_payload.get("diagnostics") or {}),
                "model_closure_stage": deepcopy((stage_weight_payload.get("diagnostics") or {}).get("model_closure") or {}),
                **deepcopy(fill_stats),
                "event_template_closure": event_template_closure,
            },
        }
    )
    if isinstance(parent_metadata, dict):
        payload.update(
            {
                "child_application_status": "accepted",
                "child_application_accepted": True,
                "child_control_support": {
                    "n_events_allcuts": int(fill_stats.get("n_events_allcuts", 0)),
                    "n_events_nommcuts": int(fill_stats.get("n_events_nommcuts", 0)),
                    "sum_event_weight": float(fill_stats.get("sum_event_weight", 0.0)),
                },
            }
        )
    assert_component_subtraction_payload_ownership(payload)
    return payload


def _init_hist_group_matrices(names, n_t, n_phi):
    return {
        name: [[None for _ in range(n_phi)] for _ in range(n_t)]
        for name in names
    }


def _init_e8_2_capture_hists(template_hist, n_t, n_phi):
    """Allocate detached wide-MM audit captures for the four existing sources.

    These spectra are observational only.  They deliberately use the same wide
    axis as the existing pion-stage audit and are never inserted into, or used by,
    the production subtraction/yield histograms.
    """
    captures = {}
    for source_role in ("prompt", "random", "dummy_prompt", "dummy_random"):
        captures[source_role] = _init_hist_group_matrices(
            ("pre_proton", "post_proton", "proton_removed"), n_t, n_phi
        )
    for j in range(n_t):
        for k in range(n_phi):
            for source_role, channels in captures.items():
                for channel in channels:
                    channels[channel][j][k] = clone_root_histogram(
                        template_hist[j][k],
                        scope="e8_2_t{}_phi{}".format(j + 1, k + 1),
                        role="{}_{}".format(source_role, channel),
                        name="H_E8_2_{}_{}_{}_{}".format(
                            source_role, channel, j, k
                        ),
                        reset=True,
                        sumw2=True,
                    )
    return captures


def _e8_2_clone_scale(histogram, factor, role):
    if histogram is None:
        return None
    clone = clone_root_histogram(
        histogram,
        scope="e8_2",
        role=role,
        name="{}_e8_2".format(role),
        optional=True,
        sumw2=True,
    )
    if clone is None:
        return None
    try:
        clone.Scale(float(factor))
    except Exception:
        return None
    return clone


def _e8_2_clone_difference(left, right, role):
    if left is None or right is None:
        return None
    clone = clone_root_histogram(
        left,
        scope="e8_2",
        role=role,
        name="{}_e8_2".format(role),
        optional=True,
        sumw2=True,
    )
    if clone is None:
        return None
    try:
        clone.Add(right, -1.0)
    except Exception:
        return None
    return clone


def _build_e8_2_early_stage_capture(captures, j, k, n_windows, normfac_data,
                                    normfac_dummy,
                                    production_after_proton_pre_prune,
                                    production_after_proton_post_prune):
    """Build detached current-chain source-role spectra for one canonical child.

    This mirrors the existing random and dummy algebra on auxiliary spectra only.
    The two post-proton objects are cloned from the production histogram on the
    two sides of its existing pruning treatment.  E.8.2 therefore cannot relabel
    a diagnostic reconstruction as either authoritative production state.
    """
    try:
        n_windows = float(n_windows)
        if not math.isfinite(n_windows) or n_windows <= 0.0:
            return None, "e8_2_random_window_count_invalid"
        channels = {}
        for channel in ("pre_proton", "post_proton", "proton_removed"):
            prompt = _e8_2_clone_scale(
                captures["prompt"][channel][j][k], normfac_data,
                "prompt_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            random_component = _e8_2_clone_scale(
                captures["random"][channel][j][k], normfac_data / n_windows,
                "random_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            after_random = _e8_2_clone_difference(
                prompt, random_component,
                "after_random_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            dummy_prompt = _e8_2_clone_scale(
                captures["dummy_prompt"][channel][j][k], 1.0,
                "dummy_prompt_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            dummy_random = _e8_2_clone_scale(
                captures["dummy_random"][channel][j][k], 1.0 / n_windows,
                "dummy_random_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            dummy_component = _e8_2_clone_difference(
                dummy_prompt, dummy_random,
                "dummy_component_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            if dummy_component is not None:
                dummy_component.Scale(float(normfac_dummy))
            after_dummy = _e8_2_clone_difference(
                after_random, dummy_component,
                "after_dummy_{}_t{}_phi{}".format(channel, j + 1, k + 1),
            )
            if any(value is None for value in (
                prompt, random_component, after_random, dummy_component, after_dummy,
            )):
                return None, "e8_2_auxiliary_source_histogram_missing"
            channels[channel] = {
                "prompt": prompt,
                "random_component": random_component,
                "after_random": after_random,
                "dummy_component": dummy_component,
                "after_dummy": after_dummy,
            }
        after_proton_pre_prune = _clone_hist_for_plot(
            production_after_proton_pre_prune,
            scope="e8_2",
            role="production_after_proton_pre_prune",
        )
        if after_proton_pre_prune is None:
            return None, "e8_2_production_after_proton_pre_prune_missing"
        after_proton_post_prune = _clone_hist_for_plot(
            production_after_proton_post_prune,
            scope="e8_2",
            role="production_after_proton_post_prune",
        )
        if after_proton_post_prune is None:
            return None, "e8_2_production_after_proton_post_prune_missing"
        return {
            "prompt_pre_proton": channels["pre_proton"]["prompt"],
            "random_component_pre_proton": channels["pre_proton"]["random_component"],
            "after_random_pre_proton": channels["pre_proton"]["after_random"],
            "dummy_component_pre_proton": channels["pre_proton"]["dummy_component"],
            "after_dummy_pre_proton": channels["pre_proton"]["after_dummy"],
            "proton_component_removed": channels["proton_removed"]["after_dummy"],
            "after_proton_pre_prune": after_proton_pre_prune,
            "after_proton_post_prune": after_proton_post_prune,
            # Retained for producer-level consistency checks without being an
            # E.8.2 presentation stage.
            "_auxiliary_after_proton": channels["post_proton"]["after_dummy"],
        }, None
    except Exception as exc:
        return None, "e8_2_early_capture_exception:{}".format(type(exc).__name__)


def _build_e8_2_pion_stage_capture(component_payload):
    """Select the exact accepted pion application objects, never reconstructing one."""
    payload = component_payload if isinstance(component_payload, dict) else {}
    accepted = bool(payload.get("accepted"))
    child_valid = bool(payload.get("child_valid", accepted))
    fallback_mode = payload.get("fallback_mode")
    reason = payload.get("fallback_reason") or payload.get("reason")
    if not accepted or not child_valid:
        return {
            "available": False,
            "reason": str(reason or fallback_mode or "pion_application_unavailable"),
            "pion_application_status": str(fallback_mode or "not_accepted"),
            "pion_application_reason": str(reason or fallback_mode or "pion_application_unavailable"),
            "stages": {},
        }
    required = {
        "pion_input": payload.get("H_MM_nosub_before_pion_subtraction"),
        "pion_component_removed": payload.get("H_pion_subtraction_template_MM_nosub"),
        "after_pion_final": payload.get("H_MM_nosub_after_pion_subtraction"),
    }
    if any(histogram is None for histogram in required.values()):
        return {
            "available": False,
            "reason": "accepted_pion_application_missing_exact_wide_object",
            "pion_application_status": "accepted",
            "pion_application_reason": "accepted_pion_application_missing_exact_wide_object",
            "stages": {},
        }
    detached = {
        stage: _clone_hist_for_plot(histogram, scope="e8_2", role=stage)
        for stage, histogram in required.items()
    }
    if any(histogram is None for histogram in detached.values()):
        return {
            "available": False,
            "reason": "accepted_pion_application_clone_failed",
            "pion_application_status": "accepted",
            "pion_application_reason": "accepted_pion_application_clone_failed",
            "stages": {},
        }
    return {
        "available": True,
        "reason": None,
        "pion_application_status": "accepted",
        "pion_application_reason": None,
        "stages": detached,
    }


def _e8_2_histogram_edges(histogram):
    if histogram is None:
        return None
    try:
        axis = histogram.GetXaxis()
        return [
            float(axis.GetBinLowEdge(index))
            for index in range(1, int(histogram.GetNbinsX()) + 2)
        ]
    except Exception:
        return None


def _e8_2_histogram_content_match(left, right, tolerance=1.0e-9):
    """Return whether two detached E.8.2 spectra agree bin-for-bin."""
    edges = _e8_2_histogram_edges(left)
    if edges is None or _e8_2_histogram_edges(right) != edges:
        return False
    try:
        for index in range(1, int(left.GetNbinsX()) + 1):
            left_value = float(left.GetBinContent(index))
            right_value = float(right.GetBinContent(index))
            if not math.isfinite(left_value) or not math.isfinite(right_value):
                return False
            scale = max(1.0, abs(left_value), abs(right_value))
            if abs(left_value - right_value) / scale > float(tolerance):
                return False
    except Exception:
        return False
    return True


def _e8_2_histogram_closure(before, component, after, tolerance=1.0e-9):
    """Validate a signed diagnostic subtraction without modifying a spectrum."""
    edges = _e8_2_histogram_edges(before)
    if (
        edges is None
        or _e8_2_histogram_edges(component) != edges
        or _e8_2_histogram_edges(after) != edges
    ):
        return False
    try:
        for index in range(1, int(before.GetNbinsX()) + 1):
            before_value = float(before.GetBinContent(index))
            component_value = float(component.GetBinContent(index))
            after_value = float(after.GetBinContent(index))
            if not all(math.isfinite(value) for value in (
                before_value, component_value, after_value,
            )):
                return False
            scale = max(1.0, abs(before_value), abs(component_value), abs(after_value))
            if abs(before_value - component_value - after_value) / scale > float(tolerance):
                return False
    except Exception:
        return False
    return True


def _e8_2_stage_integrals(stages, mm_min, mm_max):
    ordered = (
        "prompt_pre_proton",
        "after_random_pre_proton",
        "after_dummy_pre_proton",
        "after_proton_pre_prune",
        "after_proton_post_prune",
        "after_pion_final",
    )
    return [
        {
            "stage": stage,
            "value": float(integrate_hist_range(stages[stage], mm_min, mm_max)),
        }
        for stage in ordered
    ]


def _process_yield_data_tree(
    tree,
    cache_section,
    hist_group,
    shifted_mm_getter,
    shifted_t_getter,
    t_bins,
    phi_bins,
    particle_type,
    pol,
    hole_contains,
    evaluate_event,
    mm_min,
    mm_max,
    progress_bar,
    update_mm_offset=False,
    source_label=None,
    proton_cleaning_result=None,
    e8_2_capture=None,
):
    mm_offset_data = None
    total_entries = tree.GetEntries()
    phi_scale = 180.0 / math.pi

    for i, evt in enumerate(tree):
        progress_bar(i, total_entries, bar_length=25)

        base_allcuts, base_nommcuts, _ = evaluate_event(evt, mm_min, mm_max)
        hole_rejected = (
            hole_contains(evt.P_hgcer_xAtCer, evt.P_hgcer_yAtCer)
            if hole_contains is not None
            else False
        )
        allcuts = base_allcuts and not hole_rejected
        nommcuts = base_nommcuts and not hole_rejected

        if not (allcuts or nommcuts):
            continue

        adj_MM = shifted_mm_getter(evt)
        adj_t = shifted_t_getter(evt)
        proton_factor = 1.0
        proton_rf_accept = True
        if (
            particle_type == "kaon"
            and isinstance(proton_cleaning_result, dict)
            and bool(proton_cleaning_result.get("accepted"))
        ):
            proton_payload = get_kaon_proton_cleaning_event_payload(
                proton_cleaning_result,
                source_label,
                i,
                strict=True,
            )
            proton_factor = float(
                proton_payload.get("final_cleaned_factor", 1.0) or 0.0
            )
            proton_rf_accept = bool(proton_payload.get("rf_accept", True))
        phi_shift = evt.ph_q * phi_scale
        theta_cm_deg = calculate_theta_cm_deg(particle_type, pol, evt.W, evt.Q2, adj_t)
        t_index, phi_index = find_2d_bin_indices(adj_t, phi_shift, t_bins, phi_bins)

        if t_index is not None:
            mm_offset = 0.0
            if allcuts:
                mm_offset = adj_MM - evt.MM
            _append_ave_event(
                cache_section,
                adj_t,
                adj_MM,
                theta_cm_deg,
                evt.Q2,
                evt.W,
                evt.epsilon,
                evt.ssxptar,
                evt.ssyptar,
                evt.hsxptar,
                evt.hsyptar,
                allcuts,
                nommcuts,
                mm_offset,
                t_index=t_index if t_index is not None else -1,
                phi_index=phi_index if phi_index is not None else -1,
                phi_shift_deg=phi_shift,
                source_label=source_label or "",
                source_entry_index=i,
                proton_cleaning_factor=proton_factor,
                proton_rf_accept=proton_rf_accept,
            )

        if t_index is None or phi_index is None:
            continue

        if nommcuts:
            if e8_2_capture is not None:
                e8_2_capture["pre_proton"][t_index][phi_index].Fill(adj_MM, 1.0)
                e8_2_capture["post_proton"][t_index][phi_index].Fill(
                    adj_MM, proton_factor
                )
                e8_2_capture["proton_removed"][t_index][phi_index].Fill(
                    adj_MM, 1.0 - proton_factor
                )
            hist_group["fit1sub"][t_index][phi_index].Fill(adj_MM, proton_factor)
            hist_group["pisub"][t_index][phi_index].Fill(adj_MM, proton_factor)
            hist_group["nosub"][t_index][phi_index].Fill(adj_MM, proton_factor)

        if allcuts:
            hist_group["t"][t_index][phi_index].Fill(adj_t, proton_factor)
            hist_group["Q2"][t_index][phi_index].Fill(evt.Q2, proton_factor)
            hist_group["W"][t_index][phi_index].Fill(evt.W, proton_factor)
            hist_group["q2_w"][t_index][phi_index].Fill(evt.Q2, evt.W, proton_factor)
            if math.isfinite(theta_cm_deg):
                hist_group["theta_cm"][t_index][phi_index].Fill(theta_cm_deg, proton_factor)
            hist_group["ssxptar"][t_index][phi_index].Fill(evt.ssxptar, proton_factor)
            hist_group["ssyptar"][t_index][phi_index].Fill(evt.ssyptar, proton_factor)
            hist_group["hsxptar"][t_index][phi_index].Fill(evt.hsxptar, proton_factor)
            hist_group["hsyptar"][t_index][phi_index].Fill(evt.hsyptar, proton_factor)
            _fill_t_vs_tmin_hist(
                hist_group["t_vs_tmin"][t_index][phi_index],
                particle_type,
                pol,
                evt.W,
                evt.Q2,
                adj_t,
                weight=proton_factor,
            )
            hist_group["mm"][t_index][phi_index].Fill(adj_MM, proton_factor)
            if update_mm_offset:
                mm_offset_data = adj_MM - evt.MM

    return mm_offset_data


def _process_yield_simc_tree(
    tree,
    hist_group,
    ave_simc_event_cache,
    particle_type,
    pol,
    hole_contains,
    apply_simc_cuts,
    mm_min,
    mm_max,
    t_bins,
    phi_bins,
    progress_bar,
    check1_sink=None,
    apply_simc_sub_cuts=None,
):
    total_entries = tree.GetEntries()
    phi_scale = 180.0 / math.pi
    if check1_sink is not None and apply_simc_sub_cuts is None:
        raise ValueError("check1:simc_no_MM_predicate_required")

    for i, evt in enumerate(tree):
        progress_bar(i, total_entries, bar_length=25)

        if check1_sink is not None:
            base_allcuts = apply_simc_cuts(evt, mm_min, mm_max)
            base_nommcuts = apply_simc_sub_cuts(evt, mm_min, mm_max)
            hole_rejected = (particle_type == "kaon" and (base_allcuts or base_nommcuts)
                             and hole_contains(evt.phgcer_x_det, evt.phgcer_y_det))
            allcuts = bool(base_allcuts and not hole_rejected)
            nommcuts = bool(base_nommcuts and not hole_rejected)
            diagnostic_t, diagnostic_phi = -evt.t, evt.phipq * phi_scale
            diagnostic_t_index, diagnostic_phi_index = find_2d_bin_indices(
                diagnostic_t, diagnostic_phi, t_bins, phi_bins)
            check1_sink.observe(i, evt.missmass, diagnostic_t, diagnostic_phi,
                                evt.iter_weight, allcuts, nommcuts,
                                diagnostic_t_index, diagnostic_phi_index)
        elif particle_type == "kaon":
            allcuts = apply_simc_cuts(evt, mm_min, mm_max) and not hole_contains(evt.phgcer_x_det, evt.phgcer_y_det)
        else:
            allcuts = apply_simc_cuts(evt, mm_min, mm_max)

        if not allcuts:
            continue

        minus_t = -evt.t
        phi_shift = evt.phipq * phi_scale
        theta_cm_deg = calculate_theta_cm_deg(particle_type, pol, evt.W, evt.Q2, minus_t)
        theta_cm_true_deg = _get_simc_true_theta_cm_deg(evt, particle_type, pol)
        t_index, phi_index = find_2d_bin_indices(minus_t, phi_shift, t_bins, phi_bins)

        if t_index is not None:
            _append_ave_simc_event(
                ave_simc_event_cache,
                minus_t,
                evt.Q2,
                evt.W,
                evt.epsilon,
                evt.ssxptar,
                evt.ssyptar,
                evt.hsxptar,
                evt.hsyptar,
                evt.iter_weight,
            )

        if t_index is None or phi_index is None:
            continue

        hist_group["t"][t_index][phi_index].Fill(minus_t, evt.iter_weight)
        hist_group["Q2"][t_index][phi_index].Fill(evt.Q2, evt.iter_weight)
        hist_group["W"][t_index][phi_index].Fill(evt.W, evt.iter_weight)
        hist_group["q2_w"][t_index][phi_index].Fill(evt.Q2, evt.W, evt.iter_weight)
        if math.isfinite(theta_cm_deg):
            hist_group["theta_cm"][t_index][phi_index].Fill(theta_cm_deg, evt.iter_weight)
        if math.isfinite(theta_cm_true_deg):
            hist_group["theta_cm_true"][t_index][phi_index].Fill(theta_cm_true_deg, evt.iter_weight)
        hist_group["ssxptar"][t_index][phi_index].Fill(evt.ssxptar, evt.iter_weight)
        hist_group["ssyptar"][t_index][phi_index].Fill(evt.ssyptar, evt.iter_weight)
        hist_group["hsxptar"][t_index][phi_index].Fill(evt.hsxptar, evt.iter_weight)
        hist_group["hsyptar"][t_index][phi_index].Fill(evt.hsyptar, evt.iter_weight)
        _fill_t_vs_tmin_hist(
            hist_group["t_vs_tmin"][t_index][phi_index],
            particle_type,
            pol,
            evt.W,
            evt.Q2,
            minus_t,
            weight=evt.iter_weight,
        )
        hist_group["mm"][t_index][phi_index].Fill(evt.missmass, evt.iter_weight)
        hist_group["mm_unweighted"][t_index][phi_index].Fill(evt.missmass)


def process_hist_data(
    tree_data,
    tree_dummy,
    normfac_data,
    normfac_dummy,
    t_bins,
    phi_bins,
    nWindows,
    phi_setting,
    inpDict,
    particle_subtraction_scale_factor=None,
    kaon_signal_shape_payload=None,
    kaon_sigma0_shape_payload=None,
    proton_cleaning_result=None,
    parent_pion_alignment=None,
    pion_t_bin_parent_results=None,
    require_t_bin_parent=False,
):
    emit_plots = inpDict.get("yield_emit_plots", True)
    suppress_scale_warnings = bool(inpDict.get("suppress_bg_opt_warnings", False))
    progress_bar = Misc.progressBar if bool(inpDict.get("yield_show_progress", True)) else _noop_progress_bar

    processed_dict = {}
    support_hist_dict = _init_hist_group_matrices(
        ("Q2", "W", "q2_w", "theta_cm", "theta_cm_true", "mm", "t", "t_vs_tmin", "xptar", "yptar", "ssxptar", "ssyptar", "hsxptar", "hsyptar"),
        len(t_bins) - 1,
        len(phi_bins) - 1,
    )
    ave_event_cache = _init_ave_event_cache()
    sub_event_cache = None
    
    OutFilename = inpDict["OutFilename"] 

    ParticleType = inpDict["ParticleType"]

    tmin = inpDict["tmin"] 
    tmax = inpDict["tmax"]
    mm_min = inpDict["mm_min"] 
    mm_max = inpDict["mm_max"]
    
    Q2 = inpDict["Q2"]
    W = inpDict["W"]
    EPSSET = inpDict["EPSSET"]    
    POL = inpDict["POL"]
    theta_cm_min = 0.0
    theta_cm_max = 180.0
    tmin_plot_min = 0.0
    tmin_plot_max = max(inpDict["tmax"], 0.0)
    
    ################################################################################################################################################

    foutname = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".root"
    fouttxt  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".txt"
    outputpdf  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".pdf"
    
    ################################################################################################################################################
    # Import function to define cut bools
    from apply_cuts import evaluate_data_event, get_shifted_mm, get_shifted_t, set_shift_context, set_val
    set_val(inpDict) # Set global variables for optimization
    set_shift_context(phi_setting=phi_setting, shift_mode=inpDict.get("shift_mode", "raw"))
    
    ################################################################################################################################################
    # Define HGCer hole cut for KaonLT 2018-19
    hgcer_cutg = None
    if ParticleType in ("kaon", "pion"):
        sys.path.append("cuts")
        from hgcer_hole import apply_HGCer_hole_cut
        hgcer_cutg = apply_HGCer_hole_cut(Q2, W, EPSSET, phi_setting)
    
    ################################################################################################################################################
    
    proton_cleaning_active = (
        ParticleType == "kaon"
        and isinstance(proton_cleaning_result, dict)
        and bool(proton_cleaning_result.get("accepted"))
    )
    if proton_cleaning_active:
        prompt_tree_name = get_prompt_tree_name(ParticleType, EPSSET, rf_state="noRF")
        rand_tree_name = get_rand_tree_name(ParticleType, EPSSET, rf_state="noRF")
    else:
        prompt_tree_name = get_prompt_tree_name(ParticleType, EPSSET)
        rand_tree_name = get_rand_tree_name(ParticleType, EPSSET)

    TBRANCH_DATA  = tree_data.Get(prompt_tree_name)
    TBRANCH_RAND  = tree_data.Get(rand_tree_name)

    TBRANCH_DUMMY  = tree_dummy.Get(prompt_tree_name)
    TBRANCH_DUMMY_RAND  = tree_dummy.Get(rand_tree_name)

    hist_bin_dict = {}
    n_t = len(t_bins) - 1
    n_phi = len(phi_bins) - 1
    particle_subtraction_mode = resolve_particle_subtraction_mode(inpDict)
    pion_subtraction_scope = resolve_pion_subtraction_scope(inpDict)
    use_t_bin_parent = bool(
        ParticleType == "kaon"
        and particle_subtraction_mode == "simc_shape_components"
        and pion_subtraction_scope == "t_bin"
    )
    parent_results = list(pion_t_bin_parent_results or ())
    component_shape_payload = None
    component_fit_results = [[None for _ in range(n_phi)] for _ in range(n_t)]
    component_subtraction_payloads = [[None for _ in range(n_phi)] for _ in range(n_t)]
    dummy_norm_hist_dict = {}
    yield_hist_names = ("Q2", "W", "q2_w", "theta_cm", "mm", "fit1sub", "pisub", "nosub", "t", "t_vs_tmin", "ssxptar", "ssyptar", "hsxptar", "hsyptar")
    data_hists = _init_hist_group_matrices(yield_hist_names, n_t, n_phi)
    dummy_hists = _init_hist_group_matrices(yield_hist_names, n_t, n_phi)
    rand_hists = _init_hist_group_matrices(yield_hist_names, n_t, n_phi)
    dummy_rand_hists = _init_hist_group_matrices(yield_hist_names, n_t, n_phi)
    e8_2_capture_hists = None

    # Pion subtraction by scaling pion background to peak size
    if ParticleType == "kaon":
        from particle_subtraction import particle_subtraction_yield
        SubtractedParticle = "pion"
        subDict = {}
        fitDict = {}
        if particle_subtraction_mode == "simc_shape_components" and not use_t_bin_parent:
            component_shape_payload = load_setting_pion_component_shapes(
                inpDict,
                phi_setting,
                particle_type=ParticleType,
                t_bins=t_bins,
                phi_bins=phi_bins,
                hgcer_cutg=hgcer_cutg,
                context="calculate_yield_scope_fits",
            )

    # Fit background and subtract
    from background_fit import bg_fit
        
    # Loop through bins in t_data and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):

            hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)] = TH1D("H_Q2_DATA_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
            hist_bin_dict["H_W_DATA_{}_{}".format(j, k)] = TH1D("H_W_DATA_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_DATA_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)] = TH1D("H_theta_cm_DATA_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
            hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)]       = TH1D("H_MM_DATA_{}_{}".format(j, k),"MM", 100, inpDict["mm_min"], inpDict["mm_max"])
            hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)]       = TH1D("H_MM_fit1sub_DATA_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)]       = TH1D("H_MM_pisub_DATA_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)]       = TH1D("H_MM_nosub_DATA_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_t_DATA_{}_{}".format(j, k)]       = TH1D("H_t_DATA_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
            hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)] = TH1D("H_hsxptar_DATA_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)] = TH1D("H_hsyptar_DATA_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)] = TH1D("H_ssxptar_DATA_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)] = TH1D("H_ssyptar_DATA_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
            hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_DATA_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])

            hist_bin_dict["H_Q2_RAND_{}_{}".format(j, k)] = TH1D("H_Q2_RAND_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
            hist_bin_dict["H_W_RAND_{}_{}".format(j, k)] = TH1D("H_W_RAND_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_Q2_vs_W_RAND_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_RAND_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_theta_cm_RAND_{}_{}".format(j, k)] = TH1D("H_theta_cm_RAND_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
            hist_bin_dict["H_MM_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_RAND_{}_{}".format(j, k),"MM", 100, inpDict["mm_min"], inpDict["mm_max"])
            hist_bin_dict["H_MM_fit1sub_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_fit1sub_RAND_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_pisub_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_pisub_RAND_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_nosub_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_nosub_RAND_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_t_RAND_{}_{}".format(j, k)]       = TH1D("H_t_RAND_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
            hist_bin_dict["H_hsxptar_RAND_{}_{}".format(j, k)] = TH1D("H_hsxptar_RAND_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_hsyptar_RAND_{}_{}".format(j, k)] = TH1D("H_hsyptar_RAND_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssxptar_RAND_{}_{}".format(j, k)] = TH1D("H_ssxptar_RAND_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssyptar_RAND_{}_{}".format(j, k)] = TH1D("H_ssyptar_RAND_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
            hist_bin_dict["H_t_vs_tmin_RAND_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_RAND_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])

            hist_bin_dict["H_Q2_DUMMY_{}_{}".format(j, k)] = TH1D("H_Q2_DUMMY_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
            hist_bin_dict["H_W_DUMMY_{}_{}".format(j, k)] = TH1D("H_W_DUMMY_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_Q2_vs_W_DUMMY_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_DUMMY_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_theta_cm_DUMMY_{}_{}".format(j, k)] = TH1D("H_theta_cm_DUMMY_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
            hist_bin_dict["H_MM_DUMMY_{}_{}".format(j, k)]       = TH1D("H_MM_DUMMY_{}_{}".format(j, k),"MM", 100, inpDict["mm_min"], inpDict["mm_max"])
            hist_bin_dict["H_MM_fit1sub_DUMMY_{}_{}".format(j, k)]       = TH1D("H_MM_fit1sub_DUMMY_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_pisub_DUMMY_{}_{}".format(j, k)]       = TH1D("H_MM_pisub_DUMMY_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_nosub_DUMMY_{}_{}".format(j, k)]       = TH1D("H_MM_nosub_DUMMY_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_t_DUMMY_{}_{}".format(j, k)]       = TH1D("H_t_DUMMY_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
            hist_bin_dict["H_hsxptar_DUMMY_{}_{}".format(j, k)] = TH1D("H_hsxptar_DUMMY_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_hsyptar_DUMMY_{}_{}".format(j, k)] = TH1D("H_hsyptar_DUMMY_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssxptar_DUMMY_{}_{}".format(j, k)] = TH1D("H_ssxptar_DUMMY_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssyptar_DUMMY_{}_{}".format(j, k)] = TH1D("H_ssyptar_DUMMY_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
            hist_bin_dict["H_t_vs_tmin_DUMMY_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_DUMMY_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])

            hist_bin_dict["H_Q2_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_Q2_DUMMY_RAND_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
            hist_bin_dict["H_W_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_W_DUMMY_RAND_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_Q2_vs_W_DUMMY_RAND_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_DUMMY_RAND_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_theta_cm_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_theta_cm_DUMMY_RAND_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
            hist_bin_dict["H_MM_DUMMY_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_DUMMY_RAND_{}_{}".format(j, k),"MM", 100, inpDict["mm_min"], inpDict["mm_max"])
            hist_bin_dict["H_MM_fit1sub_DUMMY_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_fit1sub_DUMMY_RAND_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_pisub_DUMMY_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_pisub_DUMMY_RAND_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_MM_nosub_DUMMY_RAND_{}_{}".format(j, k)]       = TH1D("H_MM_nosub_DUMMY_RAND_{}_{}".format(j, k),"MM", 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
            hist_bin_dict["H_t_DUMMY_RAND_{}_{}".format(j, k)]       = TH1D("H_t_DUMMY_RAND_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
            hist_bin_dict["H_hsxptar_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_hsxptar_DUMMY_RAND_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_hsyptar_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_hsyptar_DUMMY_RAND_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssxptar_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_ssxptar_DUMMY_RAND_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssyptar_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_ssyptar_DUMMY_RAND_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
            hist_bin_dict["H_t_vs_tmin_DUMMY_RAND_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_DUMMY_RAND_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])

            data_hists["Q2"][j][k] = hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)]
            data_hists["W"][j][k] = hist_bin_dict["H_W_DATA_{}_{}".format(j, k)]
            data_hists["q2_w"][j][k] = hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)]
            data_hists["theta_cm"][j][k] = hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)]
            data_hists["mm"][j][k] = hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)]
            data_hists["fit1sub"][j][k] = hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)]
            data_hists["pisub"][j][k] = hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)]
            data_hists["nosub"][j][k] = hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)]
            data_hists["t"][j][k] = hist_bin_dict["H_t_DATA_{}_{}".format(j, k)]
            data_hists["hsxptar"][j][k] = hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)]
            data_hists["hsyptar"][j][k] = hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)]
            data_hists["ssxptar"][j][k] = hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)]
            data_hists["ssyptar"][j][k] = hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)]
            data_hists["t_vs_tmin"][j][k] = hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)]

            rand_hists["Q2"][j][k] = hist_bin_dict["H_Q2_RAND_{}_{}".format(j, k)]
            rand_hists["W"][j][k] = hist_bin_dict["H_W_RAND_{}_{}".format(j, k)]
            rand_hists["q2_w"][j][k] = hist_bin_dict["H_Q2_vs_W_RAND_{}_{}".format(j, k)]
            rand_hists["theta_cm"][j][k] = hist_bin_dict["H_theta_cm_RAND_{}_{}".format(j, k)]
            rand_hists["mm"][j][k] = hist_bin_dict["H_MM_RAND_{}_{}".format(j, k)]
            rand_hists["fit1sub"][j][k] = hist_bin_dict["H_MM_fit1sub_RAND_{}_{}".format(j, k)]
            rand_hists["pisub"][j][k] = hist_bin_dict["H_MM_pisub_RAND_{}_{}".format(j, k)]
            rand_hists["nosub"][j][k] = hist_bin_dict["H_MM_nosub_RAND_{}_{}".format(j, k)]
            rand_hists["t"][j][k] = hist_bin_dict["H_t_RAND_{}_{}".format(j, k)]
            rand_hists["hsxptar"][j][k] = hist_bin_dict["H_hsxptar_RAND_{}_{}".format(j, k)]
            rand_hists["hsyptar"][j][k] = hist_bin_dict["H_hsyptar_RAND_{}_{}".format(j, k)]
            rand_hists["ssxptar"][j][k] = hist_bin_dict["H_ssxptar_RAND_{}_{}".format(j, k)]
            rand_hists["ssyptar"][j][k] = hist_bin_dict["H_ssyptar_RAND_{}_{}".format(j, k)]
            rand_hists["t_vs_tmin"][j][k] = hist_bin_dict["H_t_vs_tmin_RAND_{}_{}".format(j, k)]

            dummy_hists["Q2"][j][k] = hist_bin_dict["H_Q2_DUMMY_{}_{}".format(j, k)]
            dummy_hists["W"][j][k] = hist_bin_dict["H_W_DUMMY_{}_{}".format(j, k)]
            dummy_hists["q2_w"][j][k] = hist_bin_dict["H_Q2_vs_W_DUMMY_{}_{}".format(j, k)]
            dummy_hists["theta_cm"][j][k] = hist_bin_dict["H_theta_cm_DUMMY_{}_{}".format(j, k)]
            dummy_hists["mm"][j][k] = hist_bin_dict["H_MM_DUMMY_{}_{}".format(j, k)]
            dummy_hists["fit1sub"][j][k] = hist_bin_dict["H_MM_fit1sub_DUMMY_{}_{}".format(j, k)]
            dummy_hists["pisub"][j][k] = hist_bin_dict["H_MM_pisub_DUMMY_{}_{}".format(j, k)]
            dummy_hists["nosub"][j][k] = hist_bin_dict["H_MM_nosub_DUMMY_{}_{}".format(j, k)]
            dummy_hists["t"][j][k] = hist_bin_dict["H_t_DUMMY_{}_{}".format(j, k)]
            dummy_hists["hsxptar"][j][k] = hist_bin_dict["H_hsxptar_DUMMY_{}_{}".format(j, k)]
            dummy_hists["hsyptar"][j][k] = hist_bin_dict["H_hsyptar_DUMMY_{}_{}".format(j, k)]
            dummy_hists["ssxptar"][j][k] = hist_bin_dict["H_ssxptar_DUMMY_{}_{}".format(j, k)]
            dummy_hists["ssyptar"][j][k] = hist_bin_dict["H_ssyptar_DUMMY_{}_{}".format(j, k)]
            dummy_hists["t_vs_tmin"][j][k] = hist_bin_dict["H_t_vs_tmin_DUMMY_{}_{}".format(j, k)]

            dummy_rand_hists["Q2"][j][k] = hist_bin_dict["H_Q2_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["W"][j][k] = hist_bin_dict["H_W_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["q2_w"][j][k] = hist_bin_dict["H_Q2_vs_W_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["theta_cm"][j][k] = hist_bin_dict["H_theta_cm_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["mm"][j][k] = hist_bin_dict["H_MM_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["fit1sub"][j][k] = hist_bin_dict["H_MM_fit1sub_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["pisub"][j][k] = hist_bin_dict["H_MM_pisub_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["nosub"][j][k] = hist_bin_dict["H_MM_nosub_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["t"][j][k] = hist_bin_dict["H_t_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["hsxptar"][j][k] = hist_bin_dict["H_hsxptar_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["hsyptar"][j][k] = hist_bin_dict["H_hsyptar_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["ssxptar"][j][k] = hist_bin_dict["H_ssxptar_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["ssyptar"][j][k] = hist_bin_dict["H_ssyptar_DUMMY_RAND_{}_{}".format(j, k)]
            dummy_rand_hists["t_vs_tmin"][j][k] = hist_bin_dict["H_t_vs_tmin_DUMMY_RAND_{}_{}".format(j, k)]

            # Pion subtraction by scaling simc to peak size
            if ParticleType == "kaon":

                subDict["H_Q2_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_Q2_SUB_DATA_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
                subDict["H_W_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_W_SUB_DATA_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_Q2_vs_W_SUB_DATA_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_SUB_DATA_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_theta_cm_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_theta_cm_SUB_DATA_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
                subDict["H_t_SUB_DATA_{}_{}".format(j, k)]       = TH1D("H_t_SUB_DATA_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_hsxptar_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_hsxptar_SUB_DATA_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
                subDict["H_hsyptar_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_hsyptar_SUB_DATA_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
                subDict["H_ssxptar_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_ssxptar_SUB_DATA_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
                subDict["H_ssyptar_SUB_DATA_{}_{}".format(j, k)] = TH1D("H_ssyptar_SUB_DATA_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
                subDict["H_t_vs_tmin_SUB_DATA_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_SUB_DATA_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_MM_SUB_DATA_{}_{}".format(j, k)]  = TH1D("H_MM_SUB_DATA_{}_{}".format(j, k),"MM_{}".format(SubtractedParticle), 100, inpDict["mm_min"], inpDict["mm_max"])
                subDict["H_MM_nosub_SUB_DATA_{}_{}".format(j, k)]  \
                    = TH1D("H_MM_nosub_SUB_DATA_{}_{}".format(j, k),"MM_nosub_{}".format(SubtractedParticle), 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)

                subDict["H_Q2_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_Q2_SUB_RAND_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
                subDict["H_W_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_W_SUB_RAND_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_Q2_vs_W_SUB_RAND_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_SUB_RAND_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_theta_cm_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_theta_cm_SUB_RAND_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
                subDict["H_t_SUB_RAND_{}_{}".format(j, k)]       = TH1D("H_t_SUB_RAND_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_hsxptar_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_hsxptar_SUB_RAND_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
                subDict["H_hsyptar_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_hsyptar_SUB_RAND_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
                subDict["H_ssxptar_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_ssxptar_SUB_RAND_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
                subDict["H_ssyptar_SUB_RAND_{}_{}".format(j, k)] = TH1D("H_ssyptar_SUB_RAND_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
                subDict["H_t_vs_tmin_SUB_RAND_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_SUB_RAND_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_MM_SUB_RAND_{}_{}".format(j, k)]  = TH1D("H_MM_SUB_RAND_{}_{}".format(j, k),"MM_{}".format(SubtractedParticle), 100, inpDict["mm_min"], inpDict["mm_max"])
                subDict["H_MM_nosub_SUB_RAND_{}_{}".format(j, k)]  \
                    = TH1D("H_MM_nosub_SUB_RAND_{}_{}".format(j, k),"MM_nosub_{}".format(SubtractedParticle), 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)

                subDict["H_Q2_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_Q2_SUB_DUMMY_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
                subDict["H_W_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_W_SUB_DUMMY_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_Q2_vs_W_SUB_DUMMY_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_SUB_DUMMY_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_theta_cm_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_theta_cm_SUB_DUMMY_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
                subDict["H_t_SUB_DUMMY_{}_{}".format(j, k)]       = TH1D("H_t_SUB_DUMMY_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_hsxptar_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_hsxptar_SUB_DUMMY_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
                subDict["H_hsyptar_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_hsyptar_SUB_DUMMY_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
                subDict["H_ssxptar_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_ssxptar_SUB_DUMMY_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
                subDict["H_ssyptar_SUB_DUMMY_{}_{}".format(j, k)] = TH1D("H_ssyptar_SUB_DUMMY_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
                subDict["H_t_vs_tmin_SUB_DUMMY_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_SUB_DUMMY_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_MM_SUB_DUMMY_{}_{}".format(j, k)]  = TH1D("H_MM_SUB_DUMMY_{}_{}".format(j, k),"MM_{}".format(SubtractedParticle), 100, inpDict["mm_min"], inpDict["mm_max"])
                subDict["H_MM_nosub_SUB_DUMMY_{}_{}".format(j, k)]  \
                    = TH1D("H_MM_nosub_SUB_DUMMY_{}_{}".format(j, k),"MM_{}".format(SubtractedParticle), 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)

                subDict["H_Q2_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_Q2_SUB_DUMMY_RAND_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
                subDict["H_W_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_W_SUB_DUMMY_RAND_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_Q2_vs_W_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_SUB_DUMMY_RAND_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
                subDict["H_theta_cm_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_theta_cm_SUB_DUMMY_RAND_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
                subDict["H_t_SUB_DUMMY_RAND_{}_{}".format(j, k)]       = TH1D("H_t_SUB_DUMMY_RAND_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_hsxptar_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_hsxptar_SUB_DUMMY_RAND_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
                subDict["H_hsyptar_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_hsyptar_SUB_DUMMY_RAND_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
                subDict["H_ssxptar_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_ssxptar_SUB_DUMMY_RAND_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
                subDict["H_ssyptar_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH1D("H_ssyptar_SUB_DUMMY_RAND_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
                subDict["H_t_vs_tmin_SUB_DUMMY_RAND_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_SUB_DUMMY_RAND_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])
                subDict["H_MM_SUB_DUMMY_RAND_{}_{}".format(j, k)]  = TH1D("H_MM_SUB_DUMMY_RAND_{}_{}".format(j, k),"MM_{}".format(SubtractedParticle), 100, inpDict["mm_min"], inpDict["mm_max"])
                subDict["H_MM_nosub_SUB_DUMMY_RAND_{}_{}".format(j, k)]  \
                    = TH1D("H_MM_nosub_SUB_DUMMY_RAND_{}_{}".format(j, k),"MM_{}".format(SubtractedParticle), 100, BG_OPT_MM_PLOT_MIN, BG_OPT_MM_PLOT_MAX)
                
    if ParticleType == "kaon":
        e8_2_capture_hists = _init_e8_2_capture_hists(
            data_hists["nosub"], n_t, n_phi
        )

    hole_contains = hgcer_cutg.IsInside if hgcer_cutg is not None else None

    print("\nBinning data...")
    MM_offset_DATA = _process_yield_data_tree(
        TBRANCH_DATA,
        ave_event_cache["prompt"],
        data_hists,
        get_shifted_mm,
        get_shifted_t,
        t_bins,
        phi_bins,
        ParticleType,
        POL,
        hole_contains,
        evaluate_data_event,
        mm_min,
        mm_max,
        progress_bar,
        update_mm_offset=True,
        source_label="prompt",
        proton_cleaning_result=proton_cleaning_result,
        e8_2_capture=(e8_2_capture_hists or {}).get("prompt"),
    )

    print("\nBinning dummy...")
    _process_yield_data_tree(
        TBRANCH_DUMMY,
        ave_event_cache["dummy"],
        dummy_hists,
        get_shifted_mm,
        get_shifted_t,
        t_bins,
        phi_bins,
        ParticleType,
        POL,
        hole_contains,
        evaluate_data_event,
        mm_min,
        mm_max,
        progress_bar,
        source_label="dummy_prompt",
        proton_cleaning_result=proton_cleaning_result,
        e8_2_capture=(e8_2_capture_hists or {}).get("dummy_prompt"),
    )

    print("\nBinning rand...")
    _process_yield_data_tree(
        TBRANCH_RAND,
        ave_event_cache["rand"],
        rand_hists,
        get_shifted_mm,
        get_shifted_t,
        t_bins,
        phi_bins,
        ParticleType,
        POL,
        hole_contains,
        evaluate_data_event,
        mm_min,
        mm_max,
        progress_bar,
        source_label="rand",
        proton_cleaning_result=proton_cleaning_result,
        e8_2_capture=(e8_2_capture_hists or {}).get("random"),
    )

    print("\nBinning dummy_rand...")
    _process_yield_data_tree(
        TBRANCH_DUMMY_RAND,
        ave_event_cache["dummy_rand"],
        dummy_rand_hists,
        get_shifted_mm,
        get_shifted_t,
        t_bins,
        phi_bins,
        ParticleType,
        POL,
        hole_contains,
        evaluate_data_event,
        mm_min,
        mm_max,
        progress_bar,
        source_label="dummy_rand",
        proton_cleaning_result=proton_cleaning_result,
        e8_2_capture=(e8_2_capture_hists or {}).get("dummy_random"),
    )

    # Component t-bin production consumes the cuts-stage pion-control cache.
    # It is the same signed source definition used to construct the frozen
    # parents, not a second pion-control tree loop.
    if ParticleType == "kaon":
        authoritative_cache = (
            (inpDict.get("_authoritative_pion_control_cache_by_phi") or {})
            .get(phi_setting)
        )
        if (
            particle_subtraction_mode == "simc_shape_components"
            and pion_subtraction_scope == "t_bin"
        ):
            sub_event_cache = (authoritative_cache or {}).get("child_event_cache")
            if sub_event_cache is None:
                raise RuntimeError(
                    "missing_authoritative_pion_control_cache_for_t_bin_consumer"
                )
        else:
            subDict["nWindows"] = nWindows
            subDict["phi_setting"] = phi_setting
            subDict["MM_offset_DATA"] = MM_offset_DATA
            particle_subtraction_yield(t_bins, phi_bins, subDict, inpDict, SubtractedParticle, hgcer_cutg)
            sub_event_cache = subDict.get("_sub_event_cache")
        
    # Initialize list saving scaled pion values    
    n_t = len(t_bins) - 1
    n_phi = len(phi_bins) - 1
    arr_scale_factor = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]
    stage_snapshot_dict = {}
    e8_2_early_stage_captures = [[None for _ in range(n_phi)] for _ in range(n_t)]

    # Per-(t,phi) fractional uncertainty from the background fits (background_fit1/2)
    bg_fit1_frac_err = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]    
    bg_fit2_frac_err = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]  
    bg_oversub_diagnostics = [
        [{"fit1": {}, "fit2": {}} for _ in range(n_phi)]
        for _ in range(n_t)
    ]

    # Loop through bins in t_data and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):
            stage_snapshot_dict["H_MM_RAW_PROMPT_DATA_{}_{}".format(j, k)] = _clone_hist_for_plot(
                hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)]
            )
                            
            hist_bin_dict["H_Q2_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_W_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_Q2_vs_W_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_theta_cm_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_fit1sub_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_pisub_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_nosub_RAND_{}_{}".format(j, k)].Scale(1/nWindows)            
            hist_bin_dict["H_t_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_hsxptar_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_hsyptar_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_ssxptar_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_ssyptar_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_t_vs_tmin_RAND_{}_{}".format(j, k)].Scale(1/nWindows)

            hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_Q2_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_W_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_W_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_Q2_vs_W_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_theta_cm_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_fit1sub_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_pisub_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_nosub_RAND_{}_{}".format(j, k)],-1)            
            hist_bin_dict["H_t_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_t_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_hsxptar_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_hsyptar_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_ssxptar_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_ssyptar_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_t_vs_tmin_RAND_{}_{}".format(j, k)],-1)

            hist_bin_dict["H_Q2_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_W_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_Q2_vs_W_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_theta_cm_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_fit1sub_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_pisub_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_MM_nosub_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)            
            hist_bin_dict["H_t_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_hsxptar_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_hsyptar_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_ssxptar_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_ssyptar_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)
            hist_bin_dict["H_t_vs_tmin_DUMMY_RAND_{}_{}".format(j, k)].Scale(1/nWindows)

            hist_bin_dict["H_Q2_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_Q2_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_W_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_W_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_Q2_vs_W_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_Q2_vs_W_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_theta_cm_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_theta_cm_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_fit1sub_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_fit1sub_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_pisub_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_pisub_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_MM_nosub_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_nosub_DUMMY_RAND_{}_{}".format(j, k)],-1)            
            hist_bin_dict["H_t_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_t_DUMMY_RAND_{}_{}".format(j, k)],-1)        
            hist_bin_dict["H_hsxptar_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_hsxptar_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_hsyptar_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_hsyptar_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_ssxptar_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_ssxptar_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_ssyptar_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_ssyptar_DUMMY_RAND_{}_{}".format(j, k)],-1)
            hist_bin_dict["H_t_vs_tmin_DUMMY_{}_{}".format(j, k)].Add(hist_bin_dict["H_t_vs_tmin_DUMMY_RAND_{}_{}".format(j, k)],-1)

            # Data Normalization
            hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_W_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            stage_snapshot_dict["H_MM_RAW_PROMPT_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_t_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)].Scale(normfac_data)
            hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)].Scale(normfac_data)

            # Dummy Normalization
            hist_bin_dict["H_Q2_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_W_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_Q2_vs_W_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_theta_cm_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_MM_fit1sub_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_MM_pisub_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_MM_nosub_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_MM_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)            
            hist_bin_dict["H_t_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)        
            hist_bin_dict["H_hsxptar_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_hsyptar_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_ssxptar_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_ssyptar_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)
            hist_bin_dict["H_t_vs_tmin_DUMMY_{}_{}".format(j, k)].Scale(normfac_dummy)

            dummy_norm_hist_dict["H_MM_DUMMY_NORM_{}_{}".format(j, k)] = clone_root_histogram(
                hist_bin_dict["H_MM_DUMMY_{}_{}".format(j, k)],
                scope="yield_t{}_phi{}".format(j + 1, k + 1),
                role="dummy_normalized",
                name="H_MM_DUMMY_NORM_{}_{}".format(j, k),
                sumw2=False,
            )
            stage_snapshot_dict["H_MM_AFTER_RANDOM_DATA_{}_{}".format(j, k)] = _clone_hist_for_plot(
                hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)]
            )
            
            # Dummy subtraction            
            hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_Q2_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_W_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_W_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_Q2_vs_W_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_theta_cm_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_fit1sub_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_pisub_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_nosub_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_MM_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_t_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_t_DUMMY_{}_{}".format(j, k)], -1) 
            hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_hsxptar_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_hsyptar_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_ssxptar_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_ssyptar_DUMMY_{}_{}".format(j, k)], -1)
            hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)].Add(hist_bin_dict["H_t_vs_tmin_DUMMY_{}_{}".format(j, k)], -1)

            # Remove histograms with less than event_threshold entries and negative integrals
            event_threshold = 1
            prune_hist(
                hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)],
                event_threshold
            )  
            prune_hist(
                hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)],
                event_threshold
            )   
            e8_2_after_proton_pre_prune = None
            if ParticleType == "kaon":
                # This is the authoritative, factor-cleaned production spectrum
                # immediately before its established pruning treatment.  It is
                # observational only: do not reconstruct or prune this clone.
                e8_2_after_proton_pre_prune = _clone_hist_for_plot(
                    hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
                    scope="e8_2",
                    role="production_after_proton_pre_prune_t{}_phi{}".format(
                        j + 1, k + 1,
                    ),
                )
            prune_hist(
                hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
                event_threshold
            )                               
            e8_2_after_proton_post_prune = None
            if ParticleType == "kaon":
                # Preserve the separately owned production handoff that enters
                # the exact accepted pion application below.
                e8_2_after_proton_post_prune = _clone_hist_for_plot(
                    hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
                    scope="e8_2",
                    role="production_after_proton_post_prune_t{}_phi{}".format(
                        j + 1, k + 1,
                    ),
                )
            prune_hist(
                hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)],
                event_threshold
            )
            prune_hist(
                hist_bin_dict["H_t_DATA_{}_{}".format(j, k)],
                event_threshold
            )

            if ParticleType == "kaon":
                e8_2_early_stage_captures[j][k] = _build_e8_2_early_stage_capture(
                    e8_2_capture_hists,
                    j,
                    k,
                    nWindows,
                    normfac_data,
                    normfac_dummy,
                    e8_2_after_proton_pre_prune,
                    e8_2_after_proton_post_prune,
                )

            # Pion subtraction by scaling pion background to peak size
            if ParticleType == "kaon":
                scale_factor = 0.0
                component_payload = None
                use_legacy_scalar_subtraction = True

                if use_t_bin_parent:
                    parent_entry, scope_result = _resolve_required_t_bin_parent(
                        parent_results,
                        inpDict,
                        phi_setting,
                        j,
                        t_bins,
                    )
                    # The parent owns every fit/protected ROOT object.  This
                    # child only builds a local event/control template from
                    # the parent's MM-dependent accepted weight.
                    component_fit_results[j][k] = scope_result
                    parent_policy = resolve_frozen_parent_application_policy(
                        parent_entry, {**inpDict, "phi_setting": phi_setting}
                    )
                    if parent_policy["action"] == "component_weight":
                        component_payload = _apply_component_pion_subtraction_for_bin(
                            hist_bin_dict,
                            j,
                            k,
                            scope_result,
                            sub_event_cache,
                            normfac_data,
                            normfac_dummy,
                            nWindows,
                            ParticleType,
                            POL,
                            {**inpDict, "phi_setting": phi_setting},
                            parent_metadata=parent_entry,
                        )
                    elif parent_policy["action"] == "single_scale":
                        component_payload = _apply_single_scale_parent_pion_subtraction_for_bin(
                            hist_bin_dict, j, k, scope_result, sub_event_cache,
                            normfac_data, normfac_dummy, nWindows, ParticleType, POL,
                            {**inpDict, "phi_setting": phi_setting}, parent_policy,
                        )
                    elif parent_policy["action"] == "zero":
                        component_payload = _apply_zero_parent_pion_subtraction_for_bin(
                            hist_bin_dict, j, k, parent_policy
                        )
                    elif parent_policy["action"] == "skip_bin":
                        component_payload = {
                            "accepted": False,
                            "fallback_used": True,
                            "fallback_mode": "skip_bin",
                            "application_action": "skip_bin",
                            "child_valid": False,
                            "pion_parent_id": parent_policy.get("parent_id"),
                            "parent_fit_accepted": parent_policy.get("fit_accepted"),
                            "fallback_reason": parent_policy.get("reason"),
                            "application_policy": dict(parent_policy),
                        }
                    else:
                        raise RuntimeError(
                            "calculate_yield parent pion subtraction ({}, t{}, phi{}) rejected: {}".format(
                                phi_setting, int(j) + 1, int(k) + 1,
                                parent_policy.get("reason") or "policy=error",
                            )
                        )
                    component_payload["parent_scope"] = "t_bin{}".format(j + 1)
                    component_subtraction_payloads[j][k] = component_payload
                    if component_payload.get("accepted"):
                        use_legacy_scalar_subtraction = False
                        scale_factor = float(
                            component_payload.get("particle_subtraction_effective_scale", 0.0) or 0.0
                        )
                    else:
                        # ``skip_bin`` is diagnostic-only: do not reconstruct
                        # an averages/tree scalar fallback for an invalid child.
                        use_legacy_scalar_subtraction = False
                        scale_factor = 0.0

                elif component_shape_payload is not None:
                    if pion_subtraction_scope == "t_bin":
                        raise RuntimeError("free_t_phi_pion_fit_forbidden_in_t_bin_scope")
                    scope_component_shapes = resolve_scope_component_shapes(
                        component_shape_payload,
                        analysis_scope="t_bin{}phi_bin{}".format(j + 1, k + 1),
                        t_bin_index=j,
                        phi_bin_index=k,
                    )
                    alignment_bin_key = {
                        "kinematic_setting": get_particle_subtraction_setting_key(inpDict),
                        "epsilon": EPSSET,
                        "phi_setting": phi_setting,
                        "analysis_scope": "yield_t_phi",
                        "t_bin": {"index": int(j), "edges": [float(t_bins[j]), float(t_bins[j + 1])]},
                        "phi_bin": {"index": int(k), "edges": [float(phi_bins[k]), float(phi_bins[k + 1])]},
                        "active_dimensions": {
                            "particle_type": ParticleType,
                            "polarization": inpDict.get("POL"),
                            "target": inpDict.get("target") or inpDict.get("Target"),
                        },
                    }
                    active_alignment, persistence_status, persistence_reasons, alignment_paths = load_or_resolve_pion_component_alignment(
                        OUTPATH,
                        get_particle_subtraction_setting_key(inpDict),
                        phi_setting,
                        EPSSET,
                        "yield_t_phi",
                        alignment_bin_key,
                        subDict[f"H_MM_nosub_SUB_DATA_{j}_{k}"],
                        scope_component_shapes,
                        parent_alignment=parent_pion_alignment,
                        inp_dict=inpDict,
                        common_setting_shift_gev=MM_offset_DATA,
                    )
                    scope_result = build_particle_subtraction_component_result(
                        subDict[f"H_MM_nosub_SUB_DATA_{j}_{k}"],
                        hist_bin_dict[f"H_MM_nosub_DATA_{j}_{k}"],
                        scope_component_shapes,
                        inpDict,
                        analysis_scope="t_bin{}phi_bin{}".format(j + 1, k + 1),
                        kaon_signal_shape=resolve_scope_single_shape(
                            kaon_signal_shape_payload,
                            analysis_scope="t_bin{}phi_bin{}".format(j + 1, k + 1),
                            t_bin_index=j,
                            phi_bin_index=k,
                        ),
                        kaon_sigma0_shape=resolve_scope_single_shape(
                            kaon_sigma0_shape_payload,
                            analysis_scope="t_bin{}phi_bin{}".format(j + 1, k + 1),
                            t_bin_index=j,
                            phi_bin_index=k,
                        ),
                        kaon_sigma0_source_diagnostics=(
                            (kaon_sigma0_shape_payload or {}).get("diagnostics") or {}
                        ),
                        mm_offset_data=MM_offset_DATA,
                        phi_setting=phi_setting,
                        context="yield_{}_t{}_phi{}".format(phi_setting, j + 1, k + 1),
                        parent_alignment=parent_pion_alignment,
                        pion_component_alignment=active_alignment,
                        alignment_bin_key=alignment_bin_key,
                    )
                    alignment_payload = scope_result.get("pion_component_alignment")
                    if isinstance(alignment_payload, dict):
                        alignment_payload["persistence_status"] = persistence_status
                        alignment_payload["persistence_rejection_reasons"] = list(persistence_reasons)
                        alignment_payload["artifact_paths"] = list(alignment_paths)
                        for path in alignment_paths:
                            if path not in inpDict.setdefault("pion_component_alignment_artifacts", []):
                                inpDict["pion_component_alignment_artifacts"].append(path)
                    component_fit_results[j][k] = scope_result
                    component_payload = _apply_component_pion_subtraction_for_bin(
                        hist_bin_dict,
                        j,
                        k,
                        scope_result,
                        sub_event_cache,
                        normfac_data,
                        normfac_dummy,
                        nWindows,
                        ParticleType,
                        POL,
                        {**inpDict, "phi_setting": phi_setting},
                    )
                    component_subtraction_payloads[j][k] = component_payload
                    if component_payload.get("accepted"):
                        use_legacy_scalar_subtraction = False
                        scale_factor = float(component_payload.get("particle_subtraction_effective_scale", 0.0) or 0.0)
                    else:
                        fallback_mode = component_payload.get("fallback_mode") or "single_scale"
                        if fallback_mode == "error":
                            raise RuntimeError(
                                "calculate_yield component pion subtraction ({}, t{}, phi{}) rejected: {}".format(
                                    phi_setting,
                                    int(j) + 1,
                                    int(k) + 1,
                                    component_payload.get("fallback_reason") or "unknown reason",
                                )
                            )
                        if fallback_mode == "single_scale":
                            use_legacy_scalar_subtraction = True
                        elif fallback_mode in ("zero", "skip_bin"):
                            use_legacy_scalar_subtraction = False
                            scale_factor = 0.0
                        else:
                            use_legacy_scalar_subtraction = True

                if use_legacy_scalar_subtraction:
                    if particle_subtraction_scale_factor is not None:
                        scale_factor = float(particle_subtraction_scale_factor)
                    else:
                        try:
                            subtraction_windows = resolve_particle_subtraction_windows(
                                ParticleType,
                                SubtractedParticle,
                                MM_offset_DATA,
                                inp_dict=inpDict,
                                phi_setting=phi_setting,
                            )
                            scale_components = compute_staged_particle_subtraction_scales(
                                hist_bin_dict[f"H_MM_nosub_DATA_{j}_{k}"],
                                subDict[f"H_MM_nosub_SUB_DATA_{j}_{k}"],
                                subtraction_windows,
                                context="pion subtraction (t-bin {}, phi-bin {})".format(j, k),
                                quiet=suppress_scale_warnings,
                            )
                            scale_factor = scale_components["total_scale_factor"]

                            # Check that pion background is not over subtracting within kaon MM range
                            kaon_range_check = integrate_hist_range(
                                hist_bin_dict[f"H_MM_nosub_DATA_{j}_{k}"],
                                mm_min, mm_max
                            )

                            pion_range_check = integrate_hist_range(
                                subDict[f"H_MM_nosub_SUB_DATA_{j}_{k}"],
                                mm_min, mm_max
                            )

                            if pion_range_check > kaon_range_check:
                                if not suppress_scale_warnings:
                                    print("\n\nWARNING: Pion background larger than kaon peak in t-bin {}, phi-bin {}. Setting scaling factor to zero....".format(j, k))
                                scale_factor = 0.0
                        except ZeroDivisionError:
                            scale_factor = 0.0
                    '''
                    if scale_factor > 10.0:
                        print("\n\nWARNING: Pion scaling factor too large, likely no pion peak. Setting to zero....")
                        scale_factor = 0.0
                    '''

                    if phi_setting == "Center":
                        phi_scale = 0.95
                    elif phi_setting == "Left":
                        phi_scale = 0.65
                    elif phi_setting == "Right":
                        phi_scale = 0.65
                    else:
                        raise ValueError("Invalid phi_setting: {}".format(phi_setting))

                    scale_factor = scale_factor #* phi_scale

                    # Scale pion to subtraction proper peak
                    subDict["H_Q2_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_W_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_Q2_vs_W_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_theta_cm_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_t_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_hsxptar_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_hsyptar_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_ssxptar_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_ssyptar_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_t_vs_tmin_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_MM_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)
                    subDict["H_MM_nosub_SUB_DATA_{}_{}".format(j, k)].Scale(scale_factor)

                    # Apply pion subtraction
                    hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)].Add(subDict["H_Q2_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_W_DATA_{}_{}".format(j, k)].Add(subDict["H_W_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)].Add(subDict["H_Q2_vs_W_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)].Add(subDict["H_theta_cm_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_t_DATA_{}_{}".format(j, k)].Add(subDict["H_t_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)].Add(subDict["H_hsxptar_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)].Add(subDict["H_hsyptar_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)].Add(subDict["H_ssxptar_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)].Add(subDict["H_ssyptar_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)].Add(subDict["H_t_vs_tmin_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)].Add(subDict["H_MM_nosub_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)].Add(subDict["H_MM_nosub_SUB_DATA_{}_{}".format(j, k)],-1)
                    hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Add(subDict["H_MM_SUB_DATA_{}_{}".format(j, k)],-1)

                arr_scale_factor[j][k] = scale_factor

            # Fit background and subtract
            # ---- Statistic‑scale for this (t,phi) bin ----------------
            inpDict["bg_stat_scale1"] = resolve_bg_stat_scale1(inpDict, phi_setting)
            # ----------------------------------------------------------------
            residual_bg_weights1 = None

            # Resolve the current cell once.  Fit 1 and Fit 2 must see the
            # same accepted parent/child application payload.
            active_component_payload = _accepted_component_payload(
                component_subtraction_payloads[j][k]
            )

            if inpDict["bg_stat_scale1"] > 0.0:
                # Fit background and subtract
                fitDict["background_fit1_{}_{}".format(j, k)] = bg_fit(
                    phi_setting,
                    inpDict,
                    hist_bin_dict[f"H_MM_pisub_DATA_{j}_{k}"],   # wide / no-MM-cut
                    hist_bin_dict[f"H_MM_DATA_{j}_{k}"],          # cut-window axis 
                    scaling=inpDict["bg_stat_scale1"],
                    model_key=f"fixquad_{phi_setting}_{EPSSET}e",
                    fit_name="Fit 1"
                )

                mm_stage1_input = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
                bg_weights1, fit1_diagnostics = _subtract_yield_mm_background_for_bin(
                    hist_bin_dict,
                    j,
                    k,
                    mm_stage1_input,
                    fitDict["background_fit1_{}_{}".format(j, k)][0],
                    ave_event_cache,
                    sub_event_cache,
                    normfac_data,
                    normfac_dummy,
                    nWindows,
                    arr_scale_factor[j][k],
                    ParticleType,
                    POL,
                    pion_component_payload=active_component_payload,
                )
                bg_oversub_diagnostics[j][k]["fit1"] = fit1_diagnostics
                _warn_if_oversub_diagnostics(
                    inpDict,
                    fit1_diagnostics,
                    phi_setting,
                    j,
                    k,
                    "Fit 1",
                )
                residual_bg_weights1 = build_mm_residual_weights(bg_weights1)
                hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)].Add(fitDict["background_fit1_{}_{}".format(j, k)][1], -1)
                hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Add(fitDict["background_fit1_{}_{}".format(j, k)][0], -1)                       

                # Estimate fractional yield uncertainty from background_fit1 (covariance-propagated)
                try:
                    # This is dN_bg_norm returned by bg_fit(): (fit_hist_inrange, fit_vis, bg_par, f_sig, N_bg_norm_err)
                    dN_bg_norm = float(fitDict[f"background_fit1_{j}_{k}"][4])

                    mm_min = float(inpDict["mm_min"])
                    mm_max = float(inpDict["mm_max"])

                    hmm = hist_bin_dict[f"H_MM_DATA_{j}_{k}"]
                    ax  = hmm.GetXaxis()
                    ib_lo = max(1, ax.FindBin(mm_min))
                    ib_hi = min(ax.GetNbins(), ax.FindBin(mm_max))

                    # normalize BG uncertainty to signal-region counts only (same window as bg_fit() uses for N_bg_norm_err)
                    N_sig_norm = float(hmm.Integral(ib_lo, ib_hi))
                    if N_sig_norm < 0.0:
                        N_sig_norm = 0.0

                    if N_sig_norm > 0.0:
                        if (not math.isfinite(dN_bg_norm)) or (dN_bg_norm < 0.0):
                            # missing/invalid covariance => flag bin with large (100%) fractional BG uncertainty
                            bg_fit1_frac_err[j][k] = 1.0
                        else:
                            bg_fit1_frac_err[j][k] = abs(dN_bg_norm) / N_sig_norm
                    else:
                        bg_fit1_frac_err[j][k] = 0.0

                except KeyError:
                    bg_fit1_frac_err[j][k] = 0.0
                except Exception:
                    # Any unexpected failure: make it obvious in the error budget (but don’t change yields here)
                    bg_fit1_frac_err[j][k] = 1.0        

                # Remove histograms with less than event_threshold entries and negative integrals
                prune_hist(
                    hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)],
                    event_threshold
                )          
                prune_hist(
                    hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)],
                    event_threshold
                )   
                prune_hist(
                    hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
                    event_threshold
                )                                
                prune_hist(
                    hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)],
                    event_threshold
                )
                prune_hist(
                    hist_bin_dict["H_t_DATA_{}_{}".format(j, k)],
                    event_threshold
                )

            # Fit background and subtract
            # ---- Statistic‑scale for this (t,phi) bin ----------------
            inpDict["bg_stat_scale2"] = resolve_bg_stat_scale2(inpDict, phi_setting)
            # ----------------------------------------------------------------

            if inpDict["bg_stat_scale2"] > 0.0:
                # Fit background and subtract
                fitDict["background_fit2_{}_{}".format(j, k)] = bg_fit(
                    phi_setting,
                    inpDict,
                    hist_bin_dict[f"H_MM_fit1sub_DATA_{j}_{k}"],   # wide / no-MM-cut
                    hist_bin_dict[f"H_MM_DATA_{j}_{k}"],          # cut-window axis 
                    scaling=inpDict["bg_stat_scale2"],
                    model_key=f"cheb2_{phi_setting}_{EPSSET}e",
                    fit_name="Fit 2"
                )

                mm_stage2_input = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
                _, fit2_diagnostics = _subtract_yield_mm_background_for_bin(
                    hist_bin_dict,
                    j,
                    k,
                    mm_stage2_input,
                    fitDict["background_fit2_{}_{}".format(j, k)][0],
                    ave_event_cache,
                    sub_event_cache,
                    normfac_data,
                    normfac_dummy,
                    nWindows,
                    arr_scale_factor[j][k],
                    ParticleType,
                    POL,
                    pion_component_payload=active_component_payload,
                    residual_weights=residual_bg_weights1,
                )
                bg_oversub_diagnostics[j][k]["fit2"] = fit2_diagnostics
                _warn_if_oversub_diagnostics(
                    inpDict,
                    fit2_diagnostics,
                    phi_setting,
                    j,
                    k,
                    "Fit 2",
                )
                hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)].Add(fitDict["background_fit2_{}_{}".format(j, k)][0], -1)            

                # Estimate fractional yield uncertainty from background_fit2 (covariance-propagated)
                try:
                    dN_bg_norm = float(fitDict[f"background_fit2_{j}_{k}"][4])

                    mm_min = float(inpDict["mm_min"])
                    mm_max = float(inpDict["mm_max"])

                    hmm = hist_bin_dict[f"H_MM_DATA_{j}_{k}"]
                    ax  = hmm.GetXaxis()
                    ib_lo = max(1, ax.FindBin(mm_min))
                    ib_hi = min(ax.GetNbins(), ax.FindBin(mm_max))

                    N_sig_norm = float(hmm.Integral(ib_lo, ib_hi))
                    if N_sig_norm < 0.0:
                        N_sig_norm = 0.0

                    if N_sig_norm > 0.0:
                        if (not math.isfinite(dN_bg_norm)) or (dN_bg_norm < 0.0):
                            bg_fit2_frac_err[j][k] = 1.0
                        else:
                            bg_fit2_frac_err[j][k] = abs(dN_bg_norm) / N_sig_norm
                    else:
                        bg_fit2_frac_err[j][k] = 0.0

                except KeyError:
                    bg_fit2_frac_err[j][k] = 0.0
                except Exception:
                    bg_fit2_frac_err[j][k] = 1.0

                # Remove histograms with less than event_threshold entries and negative integrals
                prune_hist(
                    hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)],
                    event_threshold
                ) 
                prune_hist(
                    hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)],
                    event_threshold
                ) 
                prune_hist(
                    hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
                    event_threshold
                )                                     
                prune_hist(
                    hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)],
                    event_threshold
                )
                prune_hist(
                    hist_bin_dict["H_t_DATA_{}_{}".format(j, k)],
                    event_threshold
                )            

            support_hist_dict["Q2"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)])
            support_hist_dict["W"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_W_DATA_{}_{}".format(j, k)])
            support_hist_dict["q2_w"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)])
            support_hist_dict["theta_cm"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)])
            support_hist_dict["mm"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)])
            support_hist_dict["t"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_t_DATA_{}_{}".format(j, k)])
            support_hist_dict["xptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)])
            support_hist_dict["yptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)])
            support_hist_dict["ssxptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)])
            support_hist_dict["ssyptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)])
            support_hist_dict["hsxptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)])
            support_hist_dict["hsyptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)])
            support_hist_dict["t_vs_tmin"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)])

    canvas_iter = 0
    pdf_name = outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_yield_data_".format(phi_setting, ParticleType))
    pdf_opened = False

    if emit_plots and ParticleType == "kaon" and component_shape_payload is not None:
        open_canvas = ROOT.TCanvas("yield_component_templates_open_{}".format(phi_setting), "Canvas", 10, 10)
        pdf_opened = _open_root_pdf_page_stream(open_canvas, pdf_name, pdf_opened)
        open_canvas.Close()
        print_particle_subtraction_component_template_pages(
            pdf_name,
            component_shape_payload,
            title_prefix="{} yield".format(phi_setting),
            cut_window=(float(inpDict["mm_min"]), float(inpDict["mm_max"])),
            kaon_signal_payload=kaon_signal_shape_payload,
            kaon_sigma0_payload=kaon_sigma0_shape_payload,
        )
    
    # Loop through bins in t_data and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1): 
            component_payload = component_subtraction_payloads[j][k]
            display_mm_sub_hist = subDict["H_MM_SUB_DATA_{}_{}".format(j, k)]
            display_t_sub_hist = subDict["H_t_SUB_DATA_{}_{}".format(j, k)]
            if isinstance(component_payload, dict):
                if component_payload.get("accepted"):
                    display_mm_sub_hist = component_payload.get("H_pion_subtraction_template_MM") or display_mm_sub_hist
                    display_t_sub_hist = component_payload.get("H_pion_subtraction_template_t") or display_t_sub_hist
                elif component_payload.get("fallback_mode") in ("zero", "skip_bin"):
                    display_mm_sub_hist = clone_reset_hist(subDict["H_MM_SUB_DATA_{}_{}".format(j, k)], "_component_empty_display")
                    display_t_sub_hist = clone_reset_hist(subDict["H_t_SUB_DATA_{}_{}".format(j, k)], "_component_empty_display")
            
            processed_entry = {
                "H_MM_DATA" : hist_bin_dict["H_MM_DATA_{}_{}".format(j, k)],
                "H_MM_DUMMY_NORM" : dummy_norm_hist_dict["H_MM_DUMMY_NORM_{}_{}".format(j, k)],
                "H_MM_RAW_PROMPT_DATA" : stage_snapshot_dict["H_MM_RAW_PROMPT_DATA_{}_{}".format(j, k)],
                "H_MM_AFTER_RANDOM_DATA" : stage_snapshot_dict["H_MM_AFTER_RANDOM_DATA_{}_{}".format(j, k)],
                "H_t_DATA" : hist_bin_dict["H_t_DATA_{}_{}".format(j, k)],
                "H_MM_SUB_DATA" : display_mm_sub_hist,
                "H_t_SUB_DATA" : display_t_sub_hist,
                "scale_factor" : arr_scale_factor[j][k],
                "particle_subtraction_component_fit" : component_fit_results[j][k],
                "particle_subtraction_component_fit_summary" : serialize_particle_subtraction_component_result(
                    component_fit_results[j][k]
                ) if component_fit_results[j][k] is not None else None,
                "particle_subtraction_component_payload" : component_subtraction_payloads[j][k],
                "particle_subtraction_component_payload_summary" : summarize_particle_subtraction_component_payload(
                    component_subtraction_payloads[j][k]
                ) if component_subtraction_payloads[j][k] is not None else None,
                "particle_subtraction_component_applied" : bool(
                    isinstance(component_subtraction_payloads[j][k], dict)
                    and component_subtraction_payloads[j][k].get("accepted")
                ),
                "child_valid": bool(
                    not isinstance(component_subtraction_payloads[j][k], dict)
                    or component_subtraction_payloads[j][k].get("child_valid", True)
                ),
                "child_invalid_reason": (
                    (component_subtraction_payloads[j][k] or {}).get("fallback_reason")
                    if isinstance(component_subtraction_payloads[j][k], dict)
                    and not bool(component_subtraction_payloads[j][k].get("child_valid", True))
                    else None
                ),
                # Fractional background-fit error for this bin
                "bg_fit1_frac_err" : bg_fit1_frac_err[j][k],        
                "bg_fit2_frac_err" : bg_fit2_frac_err[j][k],
                "oversub_diagnostics" : bg_oversub_diagnostics[j][k],
            }
            if ParticleType == "kaon":
                early_stages, early_reason = e8_2_early_stage_captures[j][k] or (
                    None, "e8_2_early_capture_not_created"
                )
                pion_stage = _build_e8_2_pion_stage_capture(component_payload)
                processed_entry["_e8_2_baseline_stage_capture"] = {
                    "schema_version": "e8_2_baseline_stage_source/v1",
                    "available": bool(early_stages is not None),
                    "reason": early_reason,
                    "early_stages": early_stages or {},
                    "pion_stage": pion_stage,
                }
            processed_entry.update({
                "H_Q2_DATA" : hist_bin_dict["H_Q2_DATA_{}_{}".format(j, k)],
                "H_W_DATA" : hist_bin_dict["H_W_DATA_{}_{}".format(j, k)],
                "H_Q2_vs_W_DATA" : hist_bin_dict["H_Q2_vs_W_DATA_{}_{}".format(j, k)],
                "H_theta_cm_DATA" : hist_bin_dict["H_theta_cm_DATA_{}_{}".format(j, k)],
                "H_hsxptar_DATA" : hist_bin_dict["H_hsxptar_DATA_{}_{}".format(j, k)],
                "H_hsyptar_DATA" : hist_bin_dict["H_hsyptar_DATA_{}_{}".format(j, k)],
                "H_ssxptar_DATA" : hist_bin_dict["H_ssxptar_DATA_{}_{}".format(j, k)],
                "H_ssyptar_DATA" : hist_bin_dict["H_ssyptar_DATA_{}_{}".format(j, k)],
                "H_MM_fit1sub_DATA" : hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)],
                "H_MM_pisub_DATA" : hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)],
                "H_MM_nosub_DATA" : hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)],
                "H_t_vs_tmin_DATA" : hist_bin_dict["H_t_vs_tmin_DATA_{}_{}".format(j, k)],
            })
            processed_entry["stage_window_yields"] = _extract_stage_window_yields(
                processed_entry,
                float(inpDict["mm_min"]),
                float(inpDict["mm_max"]),
            )
            processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)] = processed_entry

            # Sort dictionary keys alphabetically
            processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)] = {key : processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)][key] \
                                                                  for key in sorted(processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)].keys())}

            if not emit_plots:
                continue
            
            # Include Stat box
            ROOT.gStyle.SetOptStat(1)
            plot_entry = processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)]
            for i, (key,val) in enumerate(plot_entry.items()):

                #print("Processing plot: {}, Canvas iter: {}".format(key, canvas_iter))

                if is_hist(val):
                    
                    if "MM_DATA" in key:
                        # Create a new canvas for each plot
                        canvas2 = ROOT.TCanvas("canvas2_{}".format(canvas_iter), "Canvas", 800, 600)

                        mm_nosub_plot = _clone_hist_for_plot(hist_bin_dict["H_MM_nosub_DATA_{}_{}".format(j, k)])
                        mm_nosub_plot.SetLineColor(1)
                        mm_nosub_plot.SetFillStyle(3001)  # Set fill style to dots
                        mm_nosub_plot.SetFillColor(kBlack)  # Set fill color to black
                        mm_nosub_plot.Draw()
                        if ParticleType == "kaon":
                            if isinstance(component_payload, dict) and component_payload.get("accepted"):
                                mm_sub_plot = _clone_hist_for_plot(component_payload.get("H_pion_subtraction_template_MM_nosub"))
                            elif isinstance(component_payload, dict) and component_payload.get("fallback_mode") in ("zero", "skip_bin"):
                                mm_sub_plot = clone_reset_hist(subDict["H_MM_nosub_SUB_DATA_{}_{}".format(j, k)], "_component_empty_plot")
                            else:
                                mm_sub_plot = _clone_hist_for_plot(subDict["H_MM_nosub_SUB_DATA_{}_{}".format(j, k)])
                            mm_sub_plot.SetLineColor(2)
                            mm_sub_plot.Draw("same, E1")
                        mm_nosub_plot.SetTitle(mm_nosub_plot.GetName())
                        
                        pdf_opened = _open_root_pdf_page_stream(canvas2, pdf_name, pdf_opened)
                        canvas2.Print(pdf_name)
                            
                        # Close the canvas2 to free up memory
                        canvas2.Close()

                        # Create a new canvas for each plot
                        canvas3 = ROOT.TCanvas("canvas3_{}".format(canvas_iter), "Canvas", 800, 600)

                        mm_pisub_plot = _clone_hist_for_plot(hist_bin_dict["H_MM_pisub_DATA_{}_{}".format(j, k)])
                        mm_pisub_plot.SetLineColor(1)
                        mm_pisub_plot.SetFillStyle(3001)  # Set fill style to dots
                        mm_pisub_plot.SetFillColor(kBlack)  # Set fill color to black
                        mm_pisub_plot.Draw("hist same")
                        if inpDict["bg_stat_scale1"] > 0.0:
                            fit_plot = _clone_hist_for_plot(fitDict["background_fit1_{}_{}".format(j, k)][1])
                            fit_plot.SetLineColor(3)
                            fit_plot.Draw("same")
                        mm_pisub_plot.SetTitle(mm_pisub_plot.GetName())
                        
                        pdf_opened = _open_root_pdf_page_stream(canvas3, pdf_name, pdf_opened)
                        canvas3.Print(pdf_name)
                            
                        # Close the canvas2 to free up memory
                        canvas3.Close()      

                        # Create a new canvas for each plot
                        canvas4 = ROOT.TCanvas("canvas4_{}".format(canvas_iter), "Canvas", 800, 600)

                        mm_fit1sub_plot = _clone_hist_for_plot(hist_bin_dict["H_MM_fit1sub_DATA_{}_{}".format(j, k)])
                        mm_fit1sub_plot.SetLineColor(1)
                        mm_fit1sub_plot.SetFillStyle(3001)  # Set fill style to dots
                        mm_fit1sub_plot.SetFillColor(kBlack)  # Set fill color to black
                        mm_fit1sub_plot.Draw("hist same")
                        if inpDict["bg_stat_scale2"] > 0.0:
                            fit_plot = _clone_hist_for_plot(fitDict["background_fit2_{}_{}".format(j, k)][1])
                            fit_plot.SetLineColor(3)
                            fit_plot.Draw("same")
                        mm_fit1sub_plot.SetTitle(mm_fit1sub_plot.GetName())
                        
                        pdf_opened = _open_root_pdf_page_stream(canvas4, pdf_name, pdf_opened)
                        canvas4.Print(pdf_name)
                            
                        # Close the canvas2 to free up memory
                        canvas4.Close()                                          

                        if component_fit_results[j][k] is not None:
                            print_particle_subtraction_component_fit_pages(
                                pdf_name,
                                component_fit_results[j][k],
                                title_prefix="{} t{} phi{}".format(phi_setting, j + 1, k + 1),
                                cut_window=(float(inpDict["mm_min"]), float(inpDict["mm_max"])),
                            )
                        if isinstance(component_payload, dict):
                            print_particle_subtraction_component_application_pages(
                                pdf_name,
                                component_payload,
                                title_prefix="{} t{} phi{}".format(phi_setting, j + 1, k + 1),
                                cut_window=(float(inpDict["mm_min"]), float(inpDict["mm_max"])),
                                component_fit_result=component_fit_results[j][k],
                            )

                    # Create a new canvas for each plot
                    canvas = ROOT.TCanvas("canvas_{}".format(canvas_iter), "Canvas", 800, 600)
                    plot_hist = _clone_hist_for_plot(val)
                    plot_hist.Draw()
                    plot_hist.SetTitle(plot_hist.GetName())
                    
                    if "MM_DATA" in key:
                        
                        # Create a TLatex object to add text to the plot
                        text = ROOT.TLatex()
                        text.SetNDC()
                        text.SetTextSize(0.04)
                        text.SetTextAlign(22) # Centered alignment
                        text.SetTextColor(ROOT.kBlack)

                        # Add the number of mesons to the plot
                        text.DrawLatex(0.7, 0.65, "{} Yield: {:.3e}".format(ParticleType.capitalize(), plot_hist.Integral()))
                    
                    pdf_opened = _open_root_pdf_page_stream(canvas, pdf_name, pdf_opened)
                    canvas.Print(pdf_name)

                    # Close the canvas to free up memory
                    canvas.Close()
                        
                    # Increment canvas iterator AFTER printing
                    canvas_iter += 1

    if emit_plots:
        if isinstance(proton_cleaning_result, dict):
            if not pdf_opened:
                open_canvas = ROOT.TCanvas("yield_data_open_{}".format(phi_setting), "Canvas", 10, 10)
                pdf_opened = _open_root_pdf_page_stream(open_canvas, pdf_name, pdf_opened)
                open_canvas.Close()
            print_kaon_proton_cleaning_pages(
                pdf_name,
                proton_cleaning_result,
                title_prefix="{} yield".format(phi_setting),
            )
        _close_root_pdf_page_stream(
            pdf_name,
            pdf_opened,
            "yield_data_close_{}".format(phi_setting),
        )
            
    return processed_dict, support_hist_dict, _freeze_ave_event_cache(ave_event_cache), sub_event_cache


def prepare_bg_opt_data_base_cache(hist, inpDict, t_bins, phi_bins):
    base_inp = build_bg_optimization_prepass_config(inpDict)
    cache_key = _make_bg_opt_bin_cache_key(t_bins, phi_bins, base_inp.get("shift_mode", "raw"))
    cache_store = hist.setdefault("_bg_opt_data_base_cache_store", {})
    cache_contract = _build_bg_opt_data_cache_contract(
        base_inp,
        hist["phi_setting"],
        t_bins,
        phi_bins,
    )
    if cache_key in cache_store:
        _validate_bg_opt_data_cache_contract(
            cache_store[cache_key],
            base_inp,
            hist["phi_setting"],
            t_bins,
            phi_bins,
        )
        return cache_store[cache_key]

    # The early optimizer runs before authoritative RF-restored per-t parents
    # exist.  Its cache is therefore a scalar-only, non-authoritative baseline.
    base_inp["bg_stat_scale1"] = 0.0
    base_inp["bg_stat_scale1_by_setting"] = {
        get_bg_scale_setting_key(base_inp["EPSSET"], hist["phi_setting"]): 0.0
    }
    base_inp["bg_stat_scale2"] = 0.0
    base_inp["bg_stat_scale2_by_setting"] = {
        get_bg_scale_setting_key(base_inp["EPSSET"], hist["phi_setting"]): 0.0
    }

    kaon_signal_shape_payload = _get_cached_kaon_signal_shape_payload(
        hist,
        base_inp,
        t_bins,
        phi_bins,
        "calculate_yield_bg_opt_signal",
    )
    kaon_sigma0_shape_payload = _get_cached_kaon_sigma0_shape_payload(
        hist,
        base_inp,
        t_bins,
        phi_bins,
        "calculate_yield_bg_opt_sigma0",
    )
    proton_cleaning_result = hist.get("_proton_contamination_cleaning_result_setting")
    parent_pion_alignment = (
        (hist.get("_particle_subtraction_component_fit_setting") or {}).get("pion_component_alignment")
    )
    processed_dict, _, ave_event_cache, sub_event_cache = process_hist_data(
        hist["InFile_DATA"],
        hist["InFile_DUMMY"],
        hist["normfac_data"],
        hist["normfac_dummy"],
        t_bins,
        phi_bins,
        hist["nWindows"],
        hist["phi_setting"],
        base_inp,
        kaon_signal_shape_payload=kaon_signal_shape_payload,
        kaon_sigma0_shape_payload=kaon_sigma0_shape_payload,
        parent_pion_alignment=parent_pion_alignment,
        proton_cleaning_result=proton_cleaning_result,
    )

    base_cache = {
        "processed_dict": _clone_processed_dict(processed_dict),
        "ave_event_cache": ave_event_cache,
        "sub_event_cache": sub_event_cache,
        "_cache_contract": cache_contract,
    }
    cache_store[cache_key] = base_cache
    return base_cache


def _process_hist_data_from_base_cache(data_base_cache, t_bins, phi_bins, phi_setting, normfac_data, normfac_dummy, nWindows, inpDict):
    processed_dict = _clone_processed_dict(data_base_cache["processed_dict"])
    ave_event_cache = data_base_cache["ave_event_cache"]
    sub_event_cache = data_base_cache["sub_event_cache"]
    authoritative_cache = (
        (inpDict.get("_authoritative_pion_control_cache_by_phi") or {})
        .get(phi_setting)
    )
    if (
        resolve_particle_subtraction_mode(inpDict) == "simc_shape_components"
        and resolve_pion_subtraction_scope(inpDict) == "t_bin"
        and str(inpDict.get("ParticleType", "")).strip().lower() == "kaon"
    ):
        sub_event_cache = (authoritative_cache or {}).get("child_event_cache")
        if sub_event_cache is None:
            raise RuntimeError("missing_authoritative_pion_control_cache_for_t_bin_consumer")
    support_hist_dict = _init_hist_group_matrices(
        ("Q2", "W", "q2_w", "theta_cm", "theta_cm_true", "mm", "t", "t_vs_tmin", "xptar", "yptar", "ssxptar", "ssyptar", "hsxptar", "hsyptar"),
        len(t_bins) - 1,
        len(phi_bins) - 1,
    )

    ParticleType = inpDict["ParticleType"]
    EPSSET = inpDict["EPSSET"]
    POL = inpDict["POL"]
    mm_min = float(inpDict["mm_min"])
    mm_max = float(inpDict["mm_max"])
    event_threshold = 1

    from background_fit import bg_fit

    bg_scale1 = resolve_bg_stat_scale1(inpDict, phi_setting)
    bg_scale2 = resolve_bg_stat_scale2(inpDict, phi_setting)
    for j in range(len(t_bins) - 1):
        for k in range(len(phi_bins) - 1):
            entry = processed_dict["t_bin{}phi_bin{}".format(j + 1, k + 1)]
            # Resolve once per cached cell so both empirical-background stages
            # receive the identical accepted application payload.
            active_component_payload = _accepted_component_payload(
                entry.get("particle_subtraction_component_payload")
            )
            residual_bg_weights1 = None
            entry.setdefault("oversub_diagnostics", {})
            if bg_scale1 > 0.0 or bg_scale2 > 0.0:
                hist_bin_dict = {
                    "H_Q2_DATA_{}_{}".format(j, k): entry["H_Q2_DATA"],
                    "H_W_DATA_{}_{}".format(j, k): entry["H_W_DATA"],
                    "H_Q2_vs_W_DATA_{}_{}".format(j, k): entry["H_Q2_vs_W_DATA"],
                    "H_theta_cm_DATA_{}_{}".format(j, k): entry["H_theta_cm_DATA"],
                    "H_MM_DATA_{}_{}".format(j, k): entry["H_MM_DATA"],
                    "H_t_DATA_{}_{}".format(j, k): entry["H_t_DATA"],
                    "H_hsxptar_DATA_{}_{}".format(j, k): entry["H_hsxptar_DATA"],
                    "H_hsyptar_DATA_{}_{}".format(j, k): entry["H_hsyptar_DATA"],
                    "H_ssxptar_DATA_{}_{}".format(j, k): entry["H_ssxptar_DATA"],
                    "H_ssyptar_DATA_{}_{}".format(j, k): entry["H_ssyptar_DATA"],
                    "H_t_vs_tmin_DATA_{}_{}".format(j, k): entry["H_t_vs_tmin_DATA"],
                }

            if bg_scale1 > 0.0:
                fit_result1 = bg_fit(
                    phi_setting,
                    inpDict,
                    entry["H_MM_pisub_DATA"],
                    entry["H_MM_DATA"],
                    scaling=bg_scale1,
                    model_key=f"fixquad_{phi_setting}_{EPSSET}e",
                    fit_name="Fit 1",
                )

                mm_stage1_input = _clone_hist_for_plot(entry["H_MM_DATA"])
                bg_weights1, fit1_diagnostics = _subtract_yield_mm_background_for_bin(
                    hist_bin_dict,
                    j,
                    k,
                    mm_stage1_input,
                    fit_result1[0],
                    ave_event_cache,
                    sub_event_cache,
                    normfac_data,
                    normfac_dummy,
                    nWindows,
                    entry["scale_factor"],
                    ParticleType,
                    POL,
                    pion_component_payload=active_component_payload,
                )
                entry["oversub_diagnostics"]["fit1"] = fit1_diagnostics
                _warn_if_oversub_diagnostics(
                    inpDict,
                    fit1_diagnostics,
                    phi_setting,
                    j,
                    k,
                    "Fit 1",
                )
                residual_bg_weights1 = build_mm_residual_weights(bg_weights1)
                entry["H_MM_fit1sub_DATA"].Add(fit_result1[1], -1)
                entry["H_MM_DATA"].Add(fit_result1[0], -1)

                try:
                    dN_bg_norm = float(fit_result1[4])
                    hmm = entry["H_MM_DATA"]
                    ax = hmm.GetXaxis()
                    ib_lo = max(1, ax.FindBin(mm_min))
                    ib_hi = min(ax.GetNbins(), ax.FindBin(mm_max))
                    N_sig_norm = float(hmm.Integral(ib_lo, ib_hi))
                    if N_sig_norm < 0.0:
                        N_sig_norm = 0.0
                    if N_sig_norm > 0.0:
                        if (not math.isfinite(dN_bg_norm)) or (dN_bg_norm < 0.0):
                            entry["bg_fit1_frac_err"] = 1.0
                        else:
                            entry["bg_fit1_frac_err"] = abs(dN_bg_norm) / N_sig_norm
                    else:
                        entry["bg_fit1_frac_err"] = 0.0
                except Exception:
                    entry["bg_fit1_frac_err"] = 1.0
            else:
                entry["bg_fit1_frac_err"] = 0.0

            if bg_scale2 > 0.0:
                fit_result2 = bg_fit(
                    phi_setting,
                    inpDict,
                    entry["H_MM_fit1sub_DATA"],
                    entry["H_MM_DATA"],
                    scaling=bg_scale2,
                    model_key=f"cheb2_{phi_setting}_{EPSSET}e",
                    fit_name="Fit 2",
                )

                mm_stage2_input = _clone_hist_for_plot(entry["H_MM_DATA"])
                _, fit2_diagnostics = _subtract_yield_mm_background_for_bin(
                    hist_bin_dict,
                    j,
                    k,
                    mm_stage2_input,
                    fit_result2[0],
                    ave_event_cache,
                    sub_event_cache,
                    normfac_data,
                    normfac_dummy,
                    nWindows,
                    entry["scale_factor"],
                    ParticleType,
                    POL,
                    pion_component_payload=active_component_payload,
                    residual_weights=residual_bg_weights1,
                )
                entry["oversub_diagnostics"]["fit2"] = fit2_diagnostics
                _warn_if_oversub_diagnostics(
                    inpDict,
                    fit2_diagnostics,
                    phi_setting,
                    j,
                    k,
                    "Fit 2",
                )
                entry["H_MM_DATA"].Add(fit_result2[0], -1)

                try:
                    dN_bg_norm = float(fit_result2[4])
                    hmm = entry["H_MM_DATA"]
                    ax = hmm.GetXaxis()
                    ib_lo = max(1, ax.FindBin(mm_min))
                    ib_hi = min(ax.GetNbins(), ax.FindBin(mm_max))
                    N_sig_norm = float(hmm.Integral(ib_lo, ib_hi))
                    if N_sig_norm < 0.0:
                        N_sig_norm = 0.0
                    if N_sig_norm > 0.0:
                        if (not math.isfinite(dN_bg_norm)) or (dN_bg_norm < 0.0):
                            entry["bg_fit2_frac_err"] = 1.0
                        else:
                            entry["bg_fit2_frac_err"] = abs(dN_bg_norm) / N_sig_norm
                    else:
                        entry["bg_fit2_frac_err"] = 0.0
                except Exception:
                    entry["bg_fit2_frac_err"] = 1.0
            else:
                entry["bg_fit2_frac_err"] = 0.0

            if bg_scale1 > 0.0 or bg_scale2 > 0.0:
                prune_hist(entry["H_MM_fit1sub_DATA"], event_threshold)
                prune_hist(entry["H_MM_pisub_DATA"], event_threshold)
                prune_hist(entry["H_MM_nosub_DATA"], event_threshold)
                prune_hist(entry["H_MM_DATA"], event_threshold)
                prune_hist(entry["H_t_DATA"], event_threshold)

            entry["stage_window_yields"] = _extract_stage_window_yields(entry, mm_min, mm_max)

            support_hist_dict["Q2"][j][k] = _clone_hist_for_plot(entry["H_Q2_DATA"])
            support_hist_dict["W"][j][k] = _clone_hist_for_plot(entry["H_W_DATA"])
            support_hist_dict["q2_w"][j][k] = _clone_hist_for_plot(entry["H_Q2_vs_W_DATA"])
            support_hist_dict["theta_cm"][j][k] = _clone_hist_for_plot(entry["H_theta_cm_DATA"])
            support_hist_dict["mm"][j][k] = _clone_hist_for_plot(entry["H_MM_DATA"])
            support_hist_dict["t"][j][k] = _clone_hist_for_plot(entry["H_t_DATA"])
            support_hist_dict["xptar"][j][k] = _clone_hist_for_plot(entry["H_ssxptar_DATA"])
            support_hist_dict["yptar"][j][k] = _clone_hist_for_plot(entry["H_ssyptar_DATA"])
            support_hist_dict["ssxptar"][j][k] = _clone_hist_for_plot(entry["H_ssxptar_DATA"])
            support_hist_dict["ssyptar"][j][k] = _clone_hist_for_plot(entry["H_ssyptar_DATA"])
            support_hist_dict["hsxptar"][j][k] = _clone_hist_for_plot(entry["H_hsxptar_DATA"])
            support_hist_dict["hsyptar"][j][k] = _clone_hist_for_plot(entry["H_hsyptar_DATA"])
            support_hist_dict["t_vs_tmin"][j][k] = _clone_hist_for_plot(entry["H_t_vs_tmin_DATA"])

    return processed_dict, support_hist_dict, ave_event_cache, sub_event_cache

def bin_data(
    kin_type,
    tree_data,
    tree_dummy,
    normfac_data,
    normfac_dummy,
    t_bins,
    phi_bins,
    nWindows,
    phi_setting,
    inpDict,
    data_base_cache=None,
    particle_subtraction_scale_factor=None,
    kaon_signal_shape_payload=None,
    kaon_sigma0_shape_payload=None,
    proton_cleaning_result=None,
    parent_pion_alignment=None,
    pion_t_bin_parent_results=None,
    require_t_bin_parent=False,
):

    if data_base_cache is None:
        processed_dict, support_hist_dict, ave_event_cache, sub_event_cache = process_hist_data(
            tree_data,
            tree_dummy,
            normfac_data,
            normfac_dummy,
            t_bins,
            phi_bins,
            nWindows,
            phi_setting,
            inpDict,
            particle_subtraction_scale_factor=particle_subtraction_scale_factor,
            kaon_signal_shape_payload=kaon_signal_shape_payload,
            kaon_sigma0_shape_payload=kaon_sigma0_shape_payload,
            proton_cleaning_result=proton_cleaning_result,
            parent_pion_alignment=parent_pion_alignment,
            pion_t_bin_parent_results=pion_t_bin_parent_results,
            require_t_bin_parent=require_t_bin_parent,
        )
    else:
        processed_dict, support_hist_dict, ave_event_cache, sub_event_cache = _process_hist_data_from_base_cache(
            data_base_cache,
            t_bins,
            phi_bins,
            phi_setting,
            normfac_data,
            normfac_dummy,
            nWindows,
            inpDict,
        )
    
    binned_dict = {}

    # Initialize lists for binned_t_data, binned_hist_data, and binned_hist_sub
    binned_t_data = []
    binned_hist_data = []
    binned_hist_sub = []
    mm_hist_data = []
    mm_hist_sub = []
    mm_hist_dummy_norm = []

    # Initialize list saving scaled pion values    
    n_t = len(t_bins) - 1
    n_phi = len(phi_bins) - 1
    arr_scale_factor = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]

    # Background-fit fractional errors
    arr_bg_fit1_frac_err = [[0.0 for _ in range(n_phi)] for _ in range(n_t)] 
    arr_bg_fit2_frac_err = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]     

    # Loop through bins in t_data and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):

            H_MM_DATA = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_MM_DATA"]
            H_MM_DUMMY_NORM = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_MM_DUMMY_NORM"]
            H_t_DATA = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_t_DATA"]

            H_MM_SUB_DATA = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_MM_SUB_DATA"]
            H_t_SUB_DATA = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_t_SUB_DATA"]

            arr_scale_factor[j][k] = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["scale_factor"]

            # Background-fit fractional error for this (t,phi) bin
            if "bg_fit1_frac_err" in processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]:
                arr_bg_fit1_frac_err[j][k] = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["bg_fit1_frac_err"]
            else:
                arr_bg_fit1_frac_err[j][k] = 0.0        
            if "bg_fit2_frac_err" in processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]:
                arr_bg_fit2_frac_err[j][k] = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["bg_fit2_frac_err"]
            else:
                arr_bg_fit2_frac_err[j][k] = 0.0

            mm_hist_data.append(_clone_hist_for_plot(H_MM_DATA, scope="yield", role="data_mm"))
            mm_hist_dummy_norm.append(_clone_hist_for_plot(H_MM_DUMMY_NORM, scope="yield", role="dummy_mm"))
            mm_hist_sub.append(_clone_hist_for_plot(H_MM_SUB_DATA, scope="yield", role="subtracted_mm"))

            # Initialize lists for tmp_binned_t_data, tmp_binned_hist_data, and tmp_binned_hist_sub
            tmp_binned_t_data = []
            tmp_binned_hist_data = []
            tmp_binned_hist_sub = []

            tmp_hist_data = [[],[]]
            for i in range(1, H_t_DATA.GetNbinsX() + 1):
                tmp_hist_data[0].append(H_t_DATA.GetBinCenter(i))
                tmp_hist_data[1].append(H_t_DATA.GetBinContent(i))                
            tmp_binned_t_data.append(tmp_hist_data)

            tmp_hist_data = [[],[]]                
            for i in range(1, H_MM_DATA.GetNbinsX() + 1):        
                tmp_hist_data[0].append(H_MM_DATA.GetBinCenter(i))
                tmp_hist_data[1].append(H_MM_DATA.GetBinContent(i))
            tmp_binned_hist_data.append(tmp_hist_data)

            tmp_hist_sub = [[],[]]                
            for i in range(1, H_MM_SUB_DATA.GetNbinsX() + 1):
                tmp_hist_sub[0].append(H_MM_SUB_DATA.GetBinCenter(i))
                tmp_hist_sub[1].append(H_MM_SUB_DATA.GetBinContent(i))                    
            tmp_binned_hist_sub.append(tmp_hist_sub)

            binned_t_data.append(tmp_binned_t_data[0]) # Save a list of hists where each one is a t-bin
            binned_hist_data.append(tmp_binned_hist_data[0])
            binned_hist_sub.append(tmp_binned_hist_sub[0])

    child_validity = [
        [
            bool(processed_dict["t_bin{}phi_bin{}".format(j + 1, k + 1)].get("child_valid", True))
            for k in range(n_phi)
        ]
        for j in range(n_t)
    ]
    binned_dict[kin_type] = {
        "processed_dict": processed_dict,
        "binned_t_data" : binned_t_data,
        "binned_hist_data" : binned_hist_data,
        "binned_hist_sub" : binned_hist_sub,
        "mm_hist_data" : mm_hist_data,
        "mm_hist_dummy_norm" : mm_hist_dummy_norm,
        "mm_hist_sub" : mm_hist_sub,
        "scale_factor" : arr_scale_factor,                                  
        "child_validity": child_validity,
    }
    if inpDict["bg_stat_scale1"] > 0.0:                 
        binned_dict[kin_type]["bg_fit1_frac_err"] = arr_bg_fit1_frac_err                  
    if inpDict["bg_stat_scale2"] > 0.0:
        binned_dict[kin_type]["bg_fit2_frac_err"] = arr_bg_fit2_frac_err 
    binned_dict[kin_type]["support_hist_dict"] = support_hist_dict

    return binned_dict, ave_event_cache, sub_event_cache


def _build_e8_2_baseline_stage_source(hist, processed_dict, t_bins, phi_bins,
                                      inpDict, yield_measurements):
    """Assemble the private E.8.2 baseline sidecar after existing yields exist.

    This routine only selects detached diagnostic snapshots and existing yield
    results.  It does not call a fit, touch a production histogram, or alter the
    public yield dictionary.
    """
    profile_name = str(get_active_bg_profile_name()).strip()
    source = {
        "schema_version": "e8_2_baseline_stage_source/v1",
        "available": False,
        "reason": None,
        "non_authoritative": True,
        "production_objects_mutated": False,
        "active_profile": profile_name,
        "setting": str(hist.get("phi_setting") or ""),
        "epsilon": str(inpDict.get("EPSSET") or ""),
        "t_edges": [float(value) for value in t_bins],
        "phi_edges": [float(value) for value in phi_bins],
        "mm_edges": None,
        "lambda_window": [float(inpDict["mm_min"]), float(inpDict["mm_max"])],
        "children": [],
    }
    if profile_name != "no_empirical_residual":
        source["reason"] = "active_profile_not_no_empirical_residual"
        return source
    if len(t_bins) < 2 or len(phi_bins) < 2:
        source["reason"] = "canonical_geometry_malformed"
        return source

    def fail_closed_for_authority(child, reason):
        """Keep the child record while making the whole E.8.2 source unusable.

        A defined zero/skip/rejected child is an authoritative presentation state.
        By contrast, a populated current-chain child that loses an object or yield
        authority cannot be represented faithfully and must not be downgraded to
        an ordinary unavailable panel.
        """
        child["valid"] = False
        child["reason"] = str(reason)
        source["children"].append(child)
        source["reason"] = str(reason)
        return source

    valid_child_count = 0
    for j in range(len(t_bins) - 1):
        for k in range(len(phi_bins) - 1):
            entry = processed_dict.get("t_bin{}phi_bin{}".format(j + 1, k + 1)) or {}
            capture = entry.get("_e8_2_baseline_stage_capture") or {}
            early = capture.get("early_stages") or {}
            pion = capture.get("pion_stage") or {}
            child = {
                "t_index": int(j),
                "t_low": float(t_bins[j]),
                "t_high": float(t_bins[j + 1]),
                "phi_index": int(k),
                "phi_low": float(phi_bins[k]),
                "phi_high": float(phi_bins[k + 1]),
                "valid": False,
                "reason": None,
                "pion_application_status": pion.get("pion_application_status"),
                "pion_application_reason": pion.get("pion_application_reason"),
                "stages": {},
                "stage_window_integrals": [],
                "final_yield": None,
                "statistical_error": None,
                "total_error": None,
            }
            current_chain_child = bool(entry.get("child_valid", True))
            if not bool(capture.get("available")):
                child["reason"] = str(capture.get("reason") or "early_stage_capture_unavailable")
                if current_chain_child:
                    return fail_closed_for_authority(
                        child, "e8_2_authority_failure_early_stage_capture_missing"
                    )
                source["children"].append(child)
                continue
            if not bool(pion.get("available")):
                child["reason"] = str(pion.get("reason") or "pion_stage_unavailable")
                if pion.get("pion_application_status") == "accepted":
                    return fail_closed_for_authority(
                        child,
                        "e8_2_authority_failure_{}".format(
                            child["reason"]
                        ),
                    )
                source["children"].append(child)
                continue
            stages = dict(early)
            stages.update(dict(pion.get("stages") or {}))
            required = (
                "prompt_pre_proton", "random_component_pre_proton",
                "after_random_pre_proton", "dummy_component_pre_proton",
                "after_dummy_pre_proton", "proton_component_removed",
                "after_proton_pre_prune", "after_proton_post_prune",
                "pion_input", "pion_component_removed", "after_pion_final",
            )
            if any(stages.get(name) is None for name in required):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_required_stage_histogram_missing"
                )
            edges = _e8_2_histogram_edges(stages["after_proton_pre_prune"])
            if (
                edges is None
                or _e8_2_histogram_edges(stages["after_proton_post_prune"]) != edges
            ):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_pre_post_prune_binning_inconsistent"
                )
            if _e8_2_histogram_edges(stages["pion_input"]) != edges:
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_post_prune_pion_input_binning_inconsistent"
                )
            if any(_e8_2_histogram_edges(stages[name]) != edges for name in required):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_stage_histogram_binning_inconsistent"
                )
            if not _e8_2_histogram_closure(
                stages["after_dummy_pre_proton"],
                stages["proton_component_removed"],
                stages["after_proton_pre_prune"],
            ):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_pre_prune_proton_closure_failed"
                )
            if not _e8_2_histogram_content_match(
                stages["after_proton_post_prune"], stages["pion_input"],
            ):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_post_prune_pion_input_content_mismatch"
                )
            if source["mm_edges"] is None:
                source["mm_edges"] = edges
            elif source["mm_edges"] != edges:
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_canonical_mm_binning_inconsistent"
                )
            measurement = yield_measurements.get((j, k))
            if not isinstance(measurement, dict):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_final_yield_missing"
                )
            try:
                final_yield = float(measurement["yield"])
                stat_error = float(measurement["statistical_error"])
                total_error = float(measurement["total_error"])
            except (KeyError, TypeError, ValueError):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_final_yield_malformed"
                )
            if not all(math.isfinite(value) for value in (final_yield, stat_error, total_error)):
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_final_yield_nonfinite"
                )
            try:
                child["stage_window_integrals"] = _e8_2_stage_integrals(
                    stages, float(inpDict["mm_min"]), float(inpDict["mm_max"])
                )
            except Exception:
                return fail_closed_for_authority(
                    child, "e8_2_authority_failure_stage_window_integral_unavailable"
                )
            child.update({
                "valid": True,
                "reason": None,
                "stages": {name: stages[name] for name in required},
                "final_yield": final_yield,
                "statistical_error": stat_error,
                "total_error": total_error,
            })
            valid_child_count += 1
            source["children"].append(child)
    if source["mm_edges"] is None:
        source["reason"] = "no_valid_e8_2_canonical_child"
        return source
    source["available"] = True
    source["reason"] = None
    source["valid_child_count"] = int(valid_child_count)
    return source


def _f6_3_setting_id(hist, inpDict):
    epsilon = str(inpDict.get("EPSSET", "")).strip().lower()
    if epsilon in ("low", "high"):
        epsilon += "e"
    return "{}-{}".format(str(hist.get("phi_setting", "")).strip(), epsilon)


def _f6_3_clone_reset(histogram, name):
    if histogram is None:
        raise MethodAParallelFullProcedureError("f6_3_required_baseline_histogram_missing")
    return clone_root_histogram(histogram, scope="f6_3_parallel_method_a", role="parallel_template", name=name, reset=True, sumw2=True)


_F6_3_IDENTITY_TOLERANCE = 1.0e-12
_F6_3_IDENTITY_SCHEMA = "f6_3_current_lineage_identity_audit/v1"


def _f6_3_audit_digest(record):
    return hashlib.sha256(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")).hexdigest()


def _f6_3_identity_close(left, right):
    return abs(left - right) <= _F6_3_IDENTITY_TOLERANCE * max(1.0, abs(left), abs(right))


def _f6_3_signed_support(values):
    positive = sum(value for value in values if value > 0.0)
    negative = sum(value for value in values if value < 0.0)
    return {"positive_support": positive, "negative_support": negative,
            "signed_integral": sum(values), "absolute_support": positive - negative}


def _build_f6_3_identity_audit(source, final_baseline_histograms, t_bins, phi_bins):
    """Audit existing private objects; never adjust a bin, scalar or factor.

    Scalar integration is exactly integral_with_stat_error: normal bins in
    order, without bin-width weighting. Flow bins are excluded from algebra,
    yield and aggregates, but included in content/error ownership fingerprints.
    """
    expected = {(j, k) for j in range(len(t_bins) - 1) for k in range(len(phi_bins) - 1)}
    children = source["children"]
    coordinates = [(child["t_index"], child["phi_index"]) for child in children]
    if len(coordinates) != len(expected) or set(coordinates) != expected:
        raise MethodAParallelFullProcedureError("f6_3_identity_child_inventory_invalid")
    result = {"schema_version": _F6_3_IDENTITY_SCHEMA,
              "lineage": "current_f6_3_candidate_lineage",
              "selected_setting_id": source["selected_setting_id"],
              "authority": deepcopy(source["authority"]),
              "t_edges": list(t_bins), "phi_edges": list(phi_bins),
              "lambda_integration_window": list(source["lambda_integration_window"]),
              "integration": "normal_bins_in_order_no_width_weighting_flows_excluded",
              "floating_identity_tolerance": _F6_3_IDENTITY_TOLERANCE,
              "children": [], "aggregates": []}
    common_edges = None
    for child in sorted(children, key=lambda row: (row["t_index"], row["phi_index"])):
        coordinate = (child["t_index"], child["phi_index"])
        if child.get("status") != "available" or child.get("valid") is not True:
            raise MethodAParallelFullProcedureError("f6_3_identity_child_unavailable")
        names = ("B_pi_0", "B_pi_A", "MM_0", "MM_A")
        histograms = {name: child[name] for name in names}
        histograms["final_baseline"] = final_baseline_histograms[coordinate]
        edges = {name: _e8_2_histogram_edges(histogram) for name, histogram in histograms.items()}
        if any(edge != edges["MM_0"] for edge in edges.values()) or not edges["MM_0"]:
            raise MethodAParallelFullProcedureError("f6_3_identity_mm_binning_mismatch")
        if common_edges is not None and common_edges != edges["MM_0"]:
            raise MethodAParallelFullProcedureError("f6_3_identity_mm_binning_mismatch")
        common_edges = edges["MM_0"]
        fingerprints = {name: fingerprint_histogram_content_error(histogram) for name, histogram in histograms.items()}
        if fingerprints["MM_0"] != fingerprints["final_baseline"]:
            raise MethodAParallelFullProcedureError("f6_3_identity_final_baseline_fingerprint_mismatch")
        values = {name: [float(histogram.GetBinContent(i)) for i in range(1, histogram.GetNbinsX() + 1)]
                  for name, histogram in histograms.items() if name in names}
        delta = [a - b for a, b in zip(values["MM_A"], values["MM_0"])]
        residuals, scaled = [], []
        for b0, ba, m0, ma in zip(*(values[name] for name in names)):
            residual = (ma - m0) + (ba - b0)
            scale = max(1.0, abs(b0), abs(ba), abs(m0), abs(ma))
            residuals.append(abs(residual)); scaled.append(abs(residual) / scale)
        integrals = {name: integral_with_stat_error(histograms[name])[0] for name in ("MM_0", "MM_A")}
        y0, ya = float(child["Y0"]), float(child["YA"])
        dy, dm = ya - y0, sum(delta)
        if not all(math.isfinite(value) for value in (*residuals, *scaled, *integrals.values(), y0, ya, dy, dm)):
            raise MethodAParallelFullProcedureError("f6_3_identity_nonfinite")
        failing = sum(value > _F6_3_IDENTITY_TOLERANCE for value in scaled)
        yield_passed = all(_f6_3_identity_close(left, right) for left, right in (
            (integrals["MM_0"], y0), (integrals["MM_A"], ya), (dm, dy)))
        record = {"t_index": coordinate[0], "phi_index": coordinate[1],
                  "mm_edges": list(common_edges), "histogram_fingerprints": fingerprints,
                  "baseline_ownership_identity_passed": True,
                  "maximum_absolute_bin_residual": max(residuals, default=0.0),
                  "maximum_scaled_bin_residual": max(scaled, default=0.0),
                  "failing_bin_count": failing, "algebra_identity_passed": failing == 0,
                  "MM_0_integral": integrals["MM_0"], "MM_A_integral": integrals["MM_A"],
                  "delta_MM_integral": dm, "Y0": y0, "YA": ya, "delta_Y": dy,
                  "MM_0_minus_Y0": integrals["MM_0"] - y0,
                  "MM_A_minus_YA": integrals["MM_A"] - ya,
                  "delta_integral_minus_delta_Y": dm - dy, "yield_identity_passed": yield_passed,
                  "signed_support": {"MM_0": _f6_3_signed_support(values["MM_0"]),
                                     "MM_A": _f6_3_signed_support(values["MM_A"]),
                                     "delta_MM": _f6_3_signed_support(delta)},
                  "pion_normal_bin_contents": {name: values[name] for name in ("B_pi_0", "B_pi_A")},
                  "populated": any(value != 0.0 for row in values.values() for value in row)}
        result["children"].append(record)
    for j in range(len(t_bins) - 1):
        rows = [row for row in result["children"] if row["t_index"] == j]
        b0 = [sum(row["pion_normal_bin_contents"]["B_pi_0"][i] for row in rows) for i in range(len(common_edges) - 1)]
        ba = [sum(row["pion_normal_bin_contents"]["B_pi_A"][i] for row in rows) for i in range(len(common_edges) - 1)]
        result["aggregates"].append({"t_index": j, "lineage": result["lineage"],
            "child_inventory": [[j, row["phi_index"]] for row in rows],
            "populated_child_inventory": [[j, row["phi_index"]] for row in rows if row["populated"]],
            "mm_edges": list(common_edges), "B_pi_0_current": b0, "B_pi_A_current": ba,
            "Delta_B_pi_current": [a - b for a, b in zip(ba, b0)],
            "aggregate_B_pi_0_integral": sum(b0), "aggregate_B_pi_A_integral": sum(ba),
            "aggregate_delta_integral": sum(a - b for a, b in zip(ba, b0)),
            "candidate_f4_parent_sum_comparable": False,
            "candidate_f4_parent_sum_reason": "F4_application_population_includes_nommcut_support;_MM_template_uses_allcuts_lambda_window_only"})
    result["identity_passed"] = all(row["algebra_identity_passed"] and row["yield_identity_passed"] for row in result["children"])
    result["fingerprint"] = _f6_3_audit_digest(result)
    return result


def _attach_f6_3_identity_audit(source, yield_measurements, t_bins, phi_bins):
    if source.get("available") is not True:
        return source
    try:
        final_histograms = {(j, k): yield_measurements[(j, k)]["final_histogram"]
                            for j in range(len(t_bins) - 1) for k in range(len(phi_bins) - 1)}
        audit = _build_f6_3_identity_audit(source, final_histograms, t_bins, phi_bins)
        source["identity_audit"] = audit
        if audit["identity_passed"] is not True:
            source.update(available=False, reason="f6_3_current_lineage_numerical_identity_failed")
    except (KeyError, TypeError, ValueError, RuntimeError) as exc:
        source.update(available=False, reason="f6_3_identity_audit_failed:{}".format(exc))
    return source


def _build_f6_3_parallel_method_a_source(hist, processed_dict, sub_event_cache, t_bins, phi_bins, inpDict, yield_measurements, normfac_data, normfac_dummy, nWindows):
    """Construct the private branch after baseline yield extraction, never before."""
    setting_id = None
    try:
        setting_id = _f6_3_setting_id(hist, inpDict)
        if str(get_active_bg_profile_name()).strip() != "no_empirical_residual":
            return unavailable_parallel_source("f6_3_active_background_profile_unsupported", setting_id=setting_id)
        if not (str(inpDict.get("ParticleType", "")).strip().lower() == "kaon" and resolve_particle_subtraction_mode(inpDict) == "simc_shape_components" and resolve_pion_subtraction_scope(inpDict) == "t_bin"):
            return unavailable_parallel_source("f6_3_kinematic_or_mode_unsupported", setting_id=setting_id)
        paths = accepted_f6_3_artifact_paths(OUTPATH, get_particle_subtraction_setting_key(inpDict))
        f1, f2, f3, f4, observed = load_accepted_f6_3_authority(paths, include_f2=True)
        f1_hashes = {key: value for key, value in observed.items() if key not in ("f2", "f3", "f4")}
        multipliers, authority, accepted_rows = reconstruct_transient_factor_map(
            f1, f3, f4, f1_input_file_hashes=f1_hashes,
            f2_artifact=f2, f2_input_file_sha256=observed["f2"],
            f3_input_file_sha256=observed["f3"], f4_input_file_sha256=observed["f4"],
            setting_id=setting_id,
        )
        live_rows, child_inputs = [], []
        for j in range(len(t_bins) - 1):
            for k in range(len(phi_bins) - 1):
                entry = processed_dict.get("t_bin{}phi_bin{}".format(j + 1, k + 1)) or {}
                payload = entry.get("particle_subtraction_component_payload")
                if not bool(entry.get("child_valid", True)) or not isinstance(payload, dict) or not payload.get("accepted"):
                    raise MethodAParallelFullProcedureError("f6_3_child_baseline_payload_unavailable:t{}phi{}".format(j + 1, k + 1))
                reference, weights = payload.get("H_pion_control_model"), payload.get("weights")
                if reference is None or weights is None:
                    raise MethodAParallelFullProcedureError("f6_3_child_baseline_weight_authority_missing")
                for spec in iter_component_control_source_specs(sub_event_cache, normfac_data, normfac_dummy, nWindows, positive_template=True):
                    section = spec.get("cache_section") or {}
                    indices = set()
                    for index_name in ("allcut_bin_index", "nommcut_bin_index"):
                        indices.update(
                            int(index)
                            for index in section.get(index_name, {}).get((j, k), ())
                        )
                    for index in sorted(indices):
                        coefficient = _component_cache_event_coefficient(spec, index)
                        mm_value = float(section["adj_MM"][index])
                        w0 = simc_shape_pion_weight_from_value(mm_value, reference, weights)
                        live_rows.append({"source_label": str(spec["label"]), "entry_index": int(section["entry_index"][index]), "t_index": int(section["t_index"][index]), "phi_index": int(section["phi_index"][index]), "analysis_MM": mm_value, "analysis_t": float(section["adj_t"][index]), "signed_source_coefficient": coefficient, "baseline_pion_weight_w0": w0, "signed_baseline_event_contribution": coefficient * w0})
                child_inputs.append((j, k, entry, payload))
        live_authority = validate_live_cache_parity(multipliers, live_rows, accepted_rows)
        source = {"schema_version": "f6_3_parallel_method_a_source/v1", "available": True, "reason": None, "selected_setting_id": setting_id, "branch_role": "parallel_nonproduction_method_a_full_analysis", "baseline_production_mutated": False, "production_promotion_performed": False, "method_b_numerical_dependency": False, "empirical_residual_used": False, "event_correction_persisted": False, "canonical_child_renormalization_performed": False, "baseline_public_output_unchanged": True, "authority": {**authority, **live_authority}, "lambda_integration_window": [float(inpDict["mm_min"]), float(inpDict["mm_max"])], "children": []}
        for j, k, entry, payload in child_inputs:
            templates = {
                "mm": _f6_3_clone_reset(payload.get("H_pion_subtraction_template_MM"), "H_MM_f6_3_method_a_t{}_phi{}".format(j + 1, k + 1)),
                "mm_nosub": _f6_3_clone_reset(payload.get("H_pion_subtraction_template_MM_nosub"), "H_MM_nosub_f6_3_method_a_t{}_phi{}".format(j + 1, k + 1)),
            }
            fill_simc_shape_pion_subtraction_templates(templates, iter_component_control_source_specs(sub_event_cache, normfac_data, normfac_dummy, nWindows, positive_template=True), payload["H_pion_control_model"], payload["weights"], {"t_index": j, "phi_index": k}, "kaon", inpDict.get("POL"), method_a_event_multipliers=multipliers)
            pion_input = _clone_hist_for_plot(payload.get("H_MM_before_pion_subtraction"), scope="f6_3", role="pion_input")
            baseline_template = _clone_hist_for_plot(payload.get("H_pion_subtraction_template_MM"), scope="f6_3", role="baseline_template")
            baseline_mm = _clone_hist_for_plot(payload.get("H_MM_after_pion_subtraction"), scope="f6_3", role="baseline_mm")
            if pion_input is None or baseline_template is None or baseline_mm is None:
                raise MethodAParallelFullProcedureError("f6_3_child_histogram_clone_failed")
            method_a_mm = _clone_hist_for_plot(pion_input, scope="f6_3", role="method_a_mm")
            method_a_mm.Add(templates["mm"], -1.0)
            baseline = yield_measurements.get((j, k))
            if not isinstance(baseline, dict):
                raise MethodAParallelFullProcedureError("f6_3_baseline_yield_authority_missing")
            ya, ya_stat, ya_total = _measure_yield_with_current_uncertainty(method_a_mm, entry["H_MM_DUMMY_NORM"], inpDict["data_charge_err_{}".format(hist["phi_setting"].lower())], inpDict["dummy_charge_err_{}".format(hist["phi_setting"].lower())], float(entry.get("bg_fit1_frac_err", 0.0)), float(entry.get("bg_fit2_frac_err", 0.0)))
            source["children"].append({"t_index": j, "t_low": float(t_bins[j]), "t_high": float(t_bins[j + 1]), "phi_index": k, "phi_low": float(phi_bins[k]), "phi_high": float(phi_bins[k + 1]), "valid": True, "status": "available", "pion_input": pion_input, "B_pi_0": baseline_template, "B_pi_A": templates["mm"], "MM_0": baseline_mm, "MM_A": method_a_mm, "Y0": float(baseline["yield"]), "Y0_statistical_error": float(baseline["statistical_error"]), "Y0_total_error": float(baseline["total_error"]), "YA": ya, "YA_statistical_error": ya_stat, "YA_total_error": ya_total})
        return source
    except Exception as exc:
        if isinstance(exc, MethodAParallelFullProcedureError):
            reason = str(exc)
        else:
            reason = "f6_3_branch_exception:{}:{}".format(
                type(exc).__name__, exc,
            )
        return unavailable_parallel_source(reason, setting_id=setting_id)


def _calculate_joint_d_candidate_yields(hist, t_bins, phi_bins, inp_dict, request):
    """Produce separate iteration-zero native candidate yields and U1 records.

    U3/U5 and external covariance are unavailable here, never implicit zeros.
    This result cannot enter ordinary MM_0/Y0 or ratio/cross-section consumers.
    """
    from pion_component_subtraction import apply_joint_d_candidate_parent, joint_d_candidate_freeze
    from background_config import BG_OPT_PREPASS_CONTEXT
    if (request.get("schema") != "joint_d_candidate_yield/v1"
            or request.get("iteration") != 0 or request.get("fully_uncertain", False)
            or inp_dict.get("bg_opt_prepass_mode")
            or inp_dict.get("analysis_subtraction_context") == BG_OPT_PREPASS_CONTEXT):
        raise ValueError("candidate yield request/prepass/full-uncertainty unsupported")
    kinematics = {key: inp_dict.get(key) for key in ("Q2", "W")}
    if kinematics != {"Q2": "4p4", "W": "2p74"}:
        raise ValueError("candidate yield kinematic identity missing/mismatched")
    parents = hist.get("_joint_d_candidate_parent_results")
    if not isinstance(parents, tuple) or len(parents) != 3:
        raise ValueError("candidate parent collection missing")
    # Reject a stale collection before applying any parent, including when the
    # mismatched identity is on a later member of the collection.
    for parent in parents:
        provenance = parent["provenance"]
        if (dict(provenance.get("kinematics", {})) != kinematics
                or {key: provenance["binding"].get(key) for key in kinematics} != kinematics):
            raise ValueError("candidate parent kinematic identity missing/mismatched")
    if tuple(request.get("parent_ids", ())) != tuple(p["candidate_id"] for p in parents):
        raise ValueError("candidate yield parent identity mismatch")
    np.testing.assert_allclose(t_bins, np.linspace(.4, .9, 4), rtol=0, atol=4e-16)
    np.testing.assert_allclose(phi_bins, np.linspace(-180., 180., 10), rtol=0, atol=4e-14)
    records = []
    for index, parent in enumerate(parents):
        binding = parent["provenance"]["binding"]
        if (binding["setting"] != str(hist["phi_setting"])+"_"+str(inp_dict["EPSSET"])
                or binding["t_index"] != index):
            raise ValueError("candidate yield cohort/parent mismatch")
        spectra = apply_joint_d_candidate_parent(parent, parent["populations"])
        edges = np.asarray(binding["mm_edges"])
        centres = (edges[:-1]+edges[1:])/2
        window = np.flatnonzero((centres >= 1.102-1e-12) & (centres < 1.156-1e-12))+1
        integrated = {}
        for model, data in spectra.items():
            if not data["available"]:
                integrated[model] = {"available": False, "yield": None, "variance_U1": None,
                                     "valid": np.zeros(10, dtype=bool), "children": None}
                continue
            valid = ~data["unsupported"][:, window].any(axis=1)
            values = np.sum(data["Liso"][:, window], axis=1)
            variance = np.sum(data["Vcount"][:, window], axis=1)
            values[~valid] = np.nan
            variance[~valid] = np.nan
            retained_valid = bool(valid[:9][parent["mask"]].all())
            complete_valid = bool(valid[:9].all())
            children = tuple(dict(phi_index=j if j < 9 else None,
                phi_center_deg=-160.+40*j if j < 9 else None,
                outside_phi=j == 9, retained=bool(parent["mask"][j]) if j < 9 else False,
                valid=bool(valid[j]), yield_Lambda=float(values[j]) if valid[j] else None,
                variance_U1=float(variance[j]) if valid[j] else None,
                original_Lambda_reference=float(np.sum(data["Lref"][j, window]))) for j in range(10))
            common = ~data["unsupported"].any(axis=0)
            integrated[model] = dict(available=True, yield_Lambda=values, variance_U1=variance,
                valid=valid, children=children, complete_valid=complete_valid,
                retained_valid=retained_valid,
                complete_sum=float(np.sum(values[:9])) if complete_valid else None,
                retained_sum=float(np.sum(values[:9][parent["mask"]])) if retained_valid else None,
                parent_MM_common_support=common,
                parent_Liso_MM=np.sum(data["Liso"], axis=0),
                parent_Sigma_MM=np.sum(data["Sfit"], axis=0))
        nominal = integrated["nominal_1.0"]
        responses = {}
        for model in ("W01", "W11", "L27"):
            variant = integrated[model]
            valid = nominal["valid"] & variant["valid"]
            shift = np.full(10, np.nan)
            if nominal["available"] and variant["available"]:
                shift[valid] = variant["yield_Lambda"][valid]-nominal["yield_Lambda"][valid]
            responses[model] = dict(available=bool(nominal["available"] and variant["available"]),
                                    valid=valid, signed_response=shift)
        records.append(dict(candidate_id=parent["candidate_id"], provenance=parent["provenance"],
            t_index=index, t_edges=tuple(t_bins[index:index+2]), mask=parent["mask"],
            lambda_bin_keys=window, spectra=spectra, integrated=integrated,
            model_responses=responses, missing_event_identity=parent["missing_event_identity"],
            uncertainty_scope="U1 conditional fixed transfer only", U3=None, U5=None,
            external_covariance=None, ready_for_ratio_or_LT=False, production_admitted=False))
    result = joint_d_candidate_freeze(dict(schema="joint_d_candidate_yields/v1", parents=records,
        production_admitted=False, ready_for_ratio_or_LT=False))
    hist["_joint_d_candidate_yields"] = result
    return result


def calculate_yield_data(kin_type, hist, t_bins, phi_bins, inpDict, *, candidate_request=None):

    if candidate_request is not None:
        return _calculate_joint_d_candidate_yields(hist, t_bins, phi_bins, inpDict, candidate_request)
    from background_config import resolve_joint_d_selection
    if resolve_joint_d_selection(inpDict)["estimator"] == "joint_d" and not inpDict.get("bg_opt_prepass_mode"):
        return _calculate_joint_d_runtime_yields(kin_type,hist,t_bins,phi_bins,inpDict)


    tree_data, tree_dummy = hist["InFile_DATA"], hist["InFile_DUMMY"]
    normfac_data, normfac_dummy = hist["normfac_data"], hist["normfac_dummy"]
    nWindows, phi_setting = hist["nWindows"], hist["phi_setting"]
    particle_subtraction_scale_factor = hist.get("particle_subtraction_scale_factor")
    if resolve_particle_subtraction_mode(inpDict) == "simc_shape_components":
        particle_subtraction_scale_factor = None

    # Grab the setting by setting normalized error
    data_charge_err = inpDict["data_charge_err_{}".format(hist["phi_setting"].lower())]
    dummy_charge_err = inpDict["dummy_charge_err_{}".format(hist["phi_setting"].lower())]
    mm_min = inpDict["mm_min"] 
    mm_max = inpDict["mm_max"]

    data_base_cache = _resolve_bg_opt_prepass_data_cache(
        hist,
        inpDict,
        t_bins,
        phi_bins,
        phi_setting,
    )
    kaon_signal_shape_payload = _get_cached_kaon_signal_shape_payload(
        hist,
        inpDict,
        t_bins,
        phi_bins,
        "calculate_yield_signal",
    )
    kaon_sigma0_shape_payload = _get_cached_kaon_sigma0_shape_payload(
        hist,
        inpDict,
        t_bins,
        phi_bins,
        "calculate_yield_sigma0",
    )
    proton_cleaning_result = hist.get("_proton_contamination_cleaning_result_setting")
    if (
        resolve_particle_subtraction_mode(inpDict) == "simc_shape_components"
        and resolve_pion_subtraction_scope(inpDict) == "t_bin"
        and str(inpDict.get("ParticleType", "")).strip().lower() == "kaon"
    ):
        validate_frozen_t_bin_pion_parent_collection(hist, inpDict, t_bins)
        inpDict.setdefault("_authoritative_pion_control_cache_by_phi", {})[
            phi_setting
        ] = hist.get("_authoritative_pion_control_source_cache")
    parent_pion_alignment = (
        (hist.get("_particle_subtraction_component_fit_setting") or {}).get("pion_component_alignment")
    )
    
    # Initialize lists for binned_t_data, binned_hist_data, and binned_hist_dummy
    binned_dict, ave_event_cache, sub_event_cache = bin_data(
        kin_type,
        tree_data,
        tree_dummy,
        normfac_data,
        normfac_dummy,
        t_bins,
        phi_bins,
        nWindows,
        phi_setting,
        inpDict,
        data_base_cache=data_base_cache,
        particle_subtraction_scale_factor=particle_subtraction_scale_factor,
        kaon_signal_shape_payload=kaon_signal_shape_payload,
        kaon_sigma0_shape_payload=kaon_sigma0_shape_payload,
        parent_pion_alignment=parent_pion_alignment,
        proton_cleaning_result=proton_cleaning_result,
        pion_t_bin_parent_results=hist.get("_pion_t_bin_parent_results"),
        require_t_bin_parent=(
            resolve_particle_subtraction_mode(inpDict) == "simc_shape_components"
            and resolve_pion_subtraction_scope(inpDict) == "t_bin"
            and str(inpDict.get("ParticleType", "")).strip().lower() == "kaon"
        ),
    )
    hist["_yield_data_event_cache"] = ave_event_cache
    hist["_yield_sub_event_cache"] = sub_event_cache
    if (
        os.environ.get("LT_ANALYSIS_PION_T_PHI_TEMPLATE_COMPARISON") == "1"
        and not bool(inpDict.get("bg_opt_prepass_mode"))
        and str(inpDict.get("analysis_subtraction_context", "")).strip() != BG_OPT_PREPASS_CONTEXT
        and str(inpDict.get("ParticleType", "")).strip().lower() == "kaon"
        and resolve_particle_subtraction_mode(inpDict) == "simc_shape_components"
        and resolve_pion_subtraction_scope(inpDict) == "t_bin"
    ):
        from pion_t_phi_template_comparison import observe as observe_t_phi_comparison
        observe_t_phi_comparison(hist, inpDict, t_bins, phi_bins, OUTPATH,
                                 kaon_signal_shape_payload, kaon_sigma0_shape_payload)
    if (
        os.environ.get("LT_ANALYSIS_PION_LOCAL_T_EVENT_VALIDATION") == "1"
        and not bool(inpDict.get("bg_opt_prepass_mode"))
        and str(inpDict.get("analysis_subtraction_context", "")).strip() != BG_OPT_PREPASS_CONTEXT
        and str(inpDict.get("ParticleType", "")).strip().lower() == "kaon"
        and resolve_particle_subtraction_mode(inpDict) == "simc_shape_components"
        and resolve_pion_subtraction_scope(inpDict) == "t_bin"
    ):
        # Detached scalar observer; default path performs no diagnostic import.
        # The frozen-parent collection was validated above. Prepass candidates
        # must never import the observer, hash inputs or write a packet.
        import importlib.util
        from pathlib import Path
        observer_path = Path(__file__).resolve().parents[2] / "testing" / "pion_local_t_event_validation_capture.py"
        observer_spec = importlib.util.spec_from_file_location("pion_local_t_event_validation_capture", observer_path)
        observer = importlib.util.module_from_spec(observer_spec)
        observer_spec.loader.exec_module(observer)
        observer.observe(hist, inpDict, t_bins, phi_bins, OUTPATH)
    hist["_yield_data_processed_dict"] = binned_dict[kin_type]["processed_dict"]
    hist["_xsect_support_data"] = binned_dict[kin_type]["support_hist_dict"]

    binned_t_data = binned_dict[kin_type]["binned_t_data"]
    binned_hist_data = binned_dict[kin_type]["binned_hist_data"]
    binned_hist_sub = binned_dict[kin_type]["binned_hist_sub"]
    mm_hist_data = binned_dict[kin_type]["mm_hist_data"]
    mm_hist_dummy_norm = binned_dict[kin_type]["mm_hist_dummy_norm"]
    mm_hist_sub = binned_dict[kin_type]["mm_hist_sub"]
    child_validity = binned_dict[kin_type].get("child_validity") or []

    # Initialize list saving scaled pion values    
    n_t = len(t_bins) - 1
    n_phi = len(phi_bins) - 1
    arr_scale_factor = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]

    # Background-fit fractional error per (t,phi) bin
    arr_bg_fit1_frac_err = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]  
    arr_bg_fit2_frac_err = [[0.0 for _ in range(n_phi)] for _ in range(n_t)]  

    # Loop through bins in t_data and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):
            arr_scale_factor[j][k] = binned_dict[kin_type]["scale_factor"][j][k]
            # Protect older files in case bg_fit1_frac_err is not present
            if "bg_fit1_frac_err" in binned_dict[kin_type]:
                arr_bg_fit1_frac_err[j][k] = binned_dict[kin_type]["bg_fit1_frac_err"][j][k]
            else:
                arr_bg_fit1_frac_err[j][k] = 0.0     
            if "bg_fit2_frac_err" in binned_dict[kin_type]:
                arr_bg_fit2_frac_err[j][k] = binned_dict[kin_type]["bg_fit2_frac_err"][j][k]
            else:
                arr_bg_fit2_frac_err[j][k] = 0.0                          

    nphi = len(phi_bins) - 1
    yield_hist = []
    yield_err_hist = []
    e8_2_yield_measurements = {}
    binned_sub_data = [[],[]]
    i=0 # iter
    print("-"*25)
    for data, final_hist, dummy_hist in zip(binned_hist_data, mm_hist_data, mm_hist_dummy_norm):
        j = i // nphi
        k = i %  nphi
        # Data is dummy, background (if used) subtracted and normalized
        bin_val_data, hist_val_data = data
        arr_data = np.array(hist_val_data)
        bg_fit1_err = arr_bg_fit1_frac_err[j][k]
        bg_fit2_err = arr_bg_fit2_frac_err[j][k]
        # ``yld, yld_stat_err = integral_with_stat_error(final_hist)`` is
        # executed by the shared producer-owned helper used for public Y0 and
        # private YA alike.
        yld, yld_stat_err, yld_err = _measure_yield_with_current_uncertainty(
            final_hist,
            dummy_hist,
            data_charge_err,
            dummy_charge_err,
            bg_fit1_err,
            bg_fit2_err,
        )
        yield_hist.append(yld)
        yield_err_hist.append(yld_err)
        e8_2_yield_measurements[(j, k)] = {
            "final_histogram": final_hist,
            "yield": float(yld),
            "statistical_error": float(yld_stat_err),
            "total_error": float(yld_err),
        }
        binned_sub_data[0].append(bin_val_data)
        binned_sub_data[1].append(arr_data)
        i+=1

    # Print statements to check sizes
    #print("Size of binned_t_data:", len(binned_t_data))
    #print("Size of binned_phi_data:", len(binned_phi_data))
    #print("Size of binned_hist_data:", len(binned_hist_data))
    #print("Size of binned_hist_dummy:", len(binned_hist_dummy))
    #print("Size of binned_sub_data:", len(binned_sub_data[1]))
    #print("Size of yield_hist:", len(yield_hist))
    #print("Size of t_bins:", len(t_bins)-1)
    #print("Size of phi_bins:", len(phi_bins)-1, "\n")

    i = 0
    dict_lst = []
    invalid_child_bins = []
    for j in range(len(t_bins) - 1):
        tbin_index = j
        for k in range(len(phi_bins) - 1):
            phibin_index = k
            yield_val = yield_hist[i]
            yield_err_val = yield_err_hist[i]
            is_valid_child = bool(
                j < len(child_validity)
                and k < len(child_validity[j])
                and child_validity[j][k]
            )
            if not is_valid_child:
                invalid_child_bins.append({
                    "t_bin_index": j,
                    "phi_bin_index": k,
                    "reason": "frozen_parent_skip_bin",
                })
                print("Skipping invalid data yield for t-bin {} phi-bin {}".format(j + 1, k + 1))
                i += 1
                continue
            print("Data yield for t-bin {} phi-bin {}: {:.3e} +/- {:.3e}".format(j+1, k+1, yield_val, yield_err_val))
            dict_lst.append((tbin_index, phibin_index, yield_val, yield_err_val))
            i+=1

    # Group the tuples by the first two elements using defaultdict
    groups = defaultdict(list)
    for tup in dict_lst:
        key = (tup[0], tup[1])
        groups[key] = {
            "{}".format(kin_type) : tup[2],
            "{}_err".format(kin_type) : tup[3],
        }            
    if invalid_child_bins:
        hist.setdefault("_pion_invalid_child_bins", []).extend(invalid_child_bins)
    if str(inpDict.get("ParticleType", "")).strip().lower() == "kaon":
        hist["_e8_2_baseline_stage_source"] = _build_e8_2_baseline_stage_source(
            hist,
            hist["_yield_data_processed_dict"],
            t_bins,
            phi_bins,
            inpDict,
            e8_2_yield_measurements,
        )
        hist["_f6_3_parallel_method_a_source"] = _build_f6_3_parallel_method_a_source(
            hist,
            hist["_yield_data_processed_dict"],
            sub_event_cache,
            t_bins,
            phi_bins,
            inpDict,
            e8_2_yield_measurements,
            normfac_data,
            normfac_dummy,
            nWindows,
        )
        _attach_f6_3_identity_audit(
            hist["_f6_3_parallel_method_a_source"], e8_2_yield_measurements, t_bins, phi_bins,
        )
            
    return groups

def find_yield_data(histlist, inpDict):
    
    for hist in histlist:
        t_bins = hist["t_bins"]
        phi_bins = hist["phi_bins"]
    _assert_canonical_t_edges(inpDict, t_bins, "calculate_yield.find_yield_data", phi_bins)

    yieldDict = {
        "t_bins" : t_bins,
        "phi_bins" : phi_bins
    }
        
    # Loop through histlist and update yieldDict
    for hist in histlist:
        print("\n\n")
        print("-"*25)
        print("-"*25)
        print("Finding data yields for {}...".format(hist["phi_setting"]))
        print("-"*25)
        print("-"*25)
        yieldDict[hist["phi_setting"]] = {}
        yieldDict[hist["phi_setting"]]["yield"] = calculate_yield_data("yield", hist, t_bins, phi_bins, inpDict)

    return {"binned_DATA" : yieldDict}

##################################################################################################################################################

def process_hist_simc(tree_simc, normfac_simc, t_bins, phi_bins, phi_setting, inpDict, iteration):
    emit_plots = inpDict.get("yield_emit_plots", True)
    progress_bar = Misc.progressBar if bool(inpDict.get("yield_show_progress", True)) else _noop_progress_bar

    processed_dict = {}
    support_hist_dict = _init_hist_group_matrices(
        ("Q2", "W", "q2_w", "theta_cm", "theta_cm_true", "mm", "t", "t_vs_tmin", "xptar", "yptar", "ssxptar", "ssyptar", "hsxptar", "hsyptar"),
        len(t_bins) - 1,
        len(phi_bins) - 1,
    )
    ave_simc_event_cache = _init_ave_simc_event_cache()
    check1_sink = None
    check1_sub_cuts = None
    if (os.environ.get("LT_ANALYSIS_CHECK1_EVIDENCE") == "1" and iteration == 0
            and inpDict.get("check1_export_context") != "optimizer_simc_reference"
            and not inpDict.get("bg_opt_prepass_mode")
            and str(inpDict.get("analysis_subtraction_context", "")).strip() != BG_OPT_PREPASS_CONTEXT
            and inpDict.get("ParticleType") == "kaon" and str(inpDict.get("Q2")) == "4p4"
            and str(inpDict.get("W")) == "2p74"
            and ((str(inpDict.get("EPSSET")).lower() in ("low", "lowe") and phi_setting in ("Center", "Left"))
                 or (str(inpDict.get("EPSSET")).lower() in ("high", "highe") and phi_setting in ("Center", "Left", "Right")))
            and resolve_particle_subtraction_mode(inpDict) == "simc_shape_components"
            and resolve_pion_subtraction_scope(inpDict) == "t_bin"):
        from check1_acceptance_evidence import SimcSink, authority
        authority(inpDict, phi_setting, OUTPATH)
        from apply_cuts import apply_simc_sub_cuts
        check1_sink = SimcSink()
        check1_sub_cuts = apply_simc_sub_cuts
    
    OutFilename = inpDict["OutFilename"] 
    
    ParticleType = inpDict["ParticleType"]

    tmin = inpDict["tmin"] 
    tmax = inpDict["tmax"] 
    mm_min = inpDict["mm_min"] 
    mm_max = inpDict["mm_max"]    
    
    Q2 = inpDict["Q2"]
    W = inpDict["W"]
    EPSSET = inpDict["EPSSET"]
    POL = inpDict["POL"]
    theta_cm_min = 0.0
    theta_cm_max = 180.0
    tmin_plot_min = 0.0
    tmin_plot_max = max(inpDict["tmax"], 0.0)
    
    ################################################################################################################################################

    foutname = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".root"
    fouttxt  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".txt"
    outputpdf  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".pdf"
    
    ################################################################################################################################################
    # Import function to define cut bools
    from apply_cuts import apply_simc_cuts, set_val
    set_val(inpDict) # Set global variables for optimization

    ################################################################################################################################################
    # Define HGCer hole cut for KaonLT 2018-19
    if ParticleType == "kaon":
        sys.path.append("cuts")
        from hgcer_hole import apply_HGCer_hole_cut
        hgcer_cutg = apply_HGCer_hole_cut(Q2, W, EPSSET, phi_setting)
        
    ################################################################################################################################################
        
    TBRANCH_SIMC  = tree_simc.Get("h10")
    
    hist_bin_dict = {}
    n_t = len(t_bins) - 1
    n_phi = len(phi_bins) - 1
    simc_hists = _init_hist_group_matrices(("Q2", "W", "q2_w", "theta_cm", "theta_cm_true", "mm", "t", "mm_unweighted", "t_vs_tmin", "ssxptar", "ssyptar", "hsxptar", "hsyptar"), n_t, n_phi)
    
    # Loop through bins in t_simc and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):

            hist_bin_dict["H_Q2_SIMC_{}_{}".format(j, k)] = TH1D("H_Q2_SIMC_{}_{}".format(j, k), "Q2", 100, inpDict["Q2min"], inpDict["Q2max"])
            hist_bin_dict["H_W_SIMC_{}_{}".format(j, k)] = TH1D("H_W_SIMC_{}_{}".format(j, k), "W", 100, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_Q2_vs_W_SIMC_{}_{}".format(j, k)] = TH2D("H_Q2_vs_W_SIMC_{}_{}".format(j, k), "Q^{2} vs W; Q^{2}; W", 50, inpDict["Q2min"], inpDict["Q2max"], 50, inpDict["Wmin"], inpDict["Wmax"])
            hist_bin_dict["H_theta_cm_SIMC_{}_{}".format(j, k)] = TH1D("H_theta_cm_SIMC_{}_{}".format(j, k), "theta_cm", 100, theta_cm_min, theta_cm_max)
            hist_bin_dict["H_theta_cm_true_SIMC_{}_{}".format(j, k)] = TH1D("H_theta_cm_true_SIMC_{}_{}".format(j, k), "theta_cm true", 100, theta_cm_min, theta_cm_max)
            hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)]       = TH1D("H_MM_SIMC_{}_{}".format(j, k),"MM", 100, inpDict["mm_min"], inpDict["mm_max"])
            hist_bin_dict["H_t_SIMC_{}_{}".format(j, k)]       = TH1D("H_t_SIMC_{}_{}".format(j, k),"-t", 100, inpDict["tmin"], inpDict["tmax"])
            hist_bin_dict["H_hsxptar_SIMC_{}_{}".format(j, k)] = TH1D("H_hsxptar_SIMC_{}_{}".format(j, k), "HMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_hsyptar_SIMC_{}_{}".format(j, k)] = TH1D("H_hsyptar_SIMC_{}_{}".format(j, k), "HMS yptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssxptar_SIMC_{}_{}".format(j, k)] = TH1D("H_ssxptar_SIMC_{}_{}".format(j, k), "SHMS xptar", 100, -0.1, 0.1)
            hist_bin_dict["H_ssyptar_SIMC_{}_{}".format(j, k)] = TH1D("H_ssyptar_SIMC_{}_{}".format(j, k), "SHMS yptar", 100, -0.04, 0.04)
            hist_bin_dict["H_t_vs_tmin_SIMC_{}_{}".format(j, k)] = TH2D("H_t_vs_tmin_SIMC_{}_{}".format(j, k), "; -t_{min}; -t", 100, tmin_plot_min, tmin_plot_max, 100, inpDict["tmin"], inpDict["tmax"])
            hist_bin_dict["H_MM_SIMC_unweighted_{}_{}".format(j, k)] = TH1D("H_MM_SIMC_unweighted_{}_{}".format(j, k),"MM", 100, inpDict["mm_min"], inpDict["mm_max"])            
            #hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)]       = TH1D("H_MM_SIMC_{}_{}".format(j, k),"MM", 1000, 0.0, 2.0)
            #hist_bin_dict["H_t_SIMC_{}_{}".format(j, k)]       = TH1D("H_t_SIMC_{}_{}".format(j, k),"-t", 100, 0.0, 2.0)
            #hist_bin_dict["H_MM_SIMC_unweighted_{}_{}".format(j, k)] = TH1D("H_MM_SIMC_unweighted_{}_{}".format(j, k),"MM", 100, 0.0, 2.0)
            simc_hists["Q2"][j][k] = hist_bin_dict["H_Q2_SIMC_{}_{}".format(j, k)]
            simc_hists["W"][j][k] = hist_bin_dict["H_W_SIMC_{}_{}".format(j, k)]
            simc_hists["q2_w"][j][k] = hist_bin_dict["H_Q2_vs_W_SIMC_{}_{}".format(j, k)]
            simc_hists["theta_cm"][j][k] = hist_bin_dict["H_theta_cm_SIMC_{}_{}".format(j, k)]
            simc_hists["theta_cm_true"][j][k] = hist_bin_dict["H_theta_cm_true_SIMC_{}_{}".format(j, k)]
            simc_hists["mm"][j][k] = hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)]
            simc_hists["t"][j][k] = hist_bin_dict["H_t_SIMC_{}_{}".format(j, k)]
            simc_hists["hsxptar"][j][k] = hist_bin_dict["H_hsxptar_SIMC_{}_{}".format(j, k)]
            simc_hists["hsyptar"][j][k] = hist_bin_dict["H_hsyptar_SIMC_{}_{}".format(j, k)]
            simc_hists["ssxptar"][j][k] = hist_bin_dict["H_ssxptar_SIMC_{}_{}".format(j, k)]
            simc_hists["ssyptar"][j][k] = hist_bin_dict["H_ssyptar_SIMC_{}_{}".format(j, k)]
            simc_hists["t_vs_tmin"][j][k] = hist_bin_dict["H_t_vs_tmin_SIMC_{}_{}".format(j, k)]
            simc_hists["mm_unweighted"][j][k] = hist_bin_dict["H_MM_SIMC_unweighted_{}_{}".format(j, k)]

    for hist in hist_bin_dict.values():
        hist.Sumw2()

    print("\nBinning simc...")
    hole_contains = hgcer_cutg.IsInside if ParticleType == "kaon" else None
    _process_yield_simc_tree(
        TBRANCH_SIMC,
        simc_hists,
        ave_simc_event_cache,
        ParticleType,
        POL,
        hole_contains,
        apply_simc_cuts,
        mm_min,
        mm_max,
        t_bins,
        phi_bins,
        progress_bar,
        **({"check1_sink": check1_sink, "apply_simc_sub_cuts": check1_sub_cuts}
           if check1_sink is not None else {}),
    )

    canvas_iter = 0
    pdf_name = outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_yield_simc_".format(phi_setting, ParticleType))
    pdf_opened = False

    # Loop through bins in t_simc and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):

            # Normalize for yields
            hist_bin_dict["H_Q2_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_W_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_Q2_vs_W_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_theta_cm_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_theta_cm_true_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_t_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_hsxptar_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_hsyptar_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_ssxptar_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_ssyptar_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)
            hist_bin_dict["H_t_vs_tmin_SIMC_{}_{}".format(j, k)].Scale(normfac_simc)

            #print("SIMC yield for t-bin {} phi-bin {}: {:.3e}".format(j+1, k+1, hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)].Integral()))
            
            processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)] = {
                "H_MM_SIMC" : hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)],
                "H_t_SIMC" : hist_bin_dict["H_t_SIMC_{}_{}".format(j, k)],
                "NumEvts_bin_MM_SIMC_unweighted" : hist_bin_dict["H_MM_SIMC_unweighted_{}_{}".format(j, k)].Integral(),
            }

            support_hist_dict["Q2"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_Q2_SIMC_{}_{}".format(j, k)])
            support_hist_dict["W"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_W_SIMC_{}_{}".format(j, k)])
            support_hist_dict["q2_w"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_Q2_vs_W_SIMC_{}_{}".format(j, k)])
            support_hist_dict["theta_cm"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_theta_cm_SIMC_{}_{}".format(j, k)])
            support_hist_dict["theta_cm_true"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_theta_cm_true_SIMC_{}_{}".format(j, k)])
            support_hist_dict["mm"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)])
            support_hist_dict["t"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_t_SIMC_{}_{}".format(j, k)])
            support_hist_dict["xptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssxptar_SIMC_{}_{}".format(j, k)])
            support_hist_dict["yptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssyptar_SIMC_{}_{}".format(j, k)])
            support_hist_dict["ssxptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssxptar_SIMC_{}_{}".format(j, k)])
            support_hist_dict["ssyptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_ssyptar_SIMC_{}_{}".format(j, k)])
            support_hist_dict["hsxptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_hsxptar_SIMC_{}_{}".format(j, k)])
            support_hist_dict["hsyptar"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_hsyptar_SIMC_{}_{}".format(j, k)])
            support_hist_dict["t_vs_tmin"][j][k] = _clone_hist_for_plot(hist_bin_dict["H_t_vs_tmin_SIMC_{}_{}".format(j, k)])

            # Sort dictionary keys alphabetically
            processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)] = {key : processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)][key] \
                                                                      for key in sorted(processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)].keys())}

            if not emit_plots:
                continue

            # Include Stat box
            ROOT.gStyle.SetOptStat(1)
            plot_entry = processed_dict["t_bin{}phi_bin{}".format(j+1,k+1)]
            for i, (key,val) in enumerate(plot_entry.items()):
                
                # Create a new canvas for each plot
                canvas = ROOT.TCanvas("canvas_{}".format(canvas_iter), "Canvas", 800, 600)

                #print("Processing plot: {}, Canvas iter: {}".format(key, canvas_iter))

                if is_hist(val):
                    
                    if "MM_SIMC" in key:
                        simc_plot = _clone_hist_for_plot(hist_bin_dict["H_MM_SIMC_{}_{}".format(j, k)])
                        simc_plot.SetLineColor(1)
                        simc_plot.Draw()
                        simc_plot.SetTitle(simc_plot.GetName())

                        # Create a TLatex object to add text to the plot
                        text = ROOT.TLatex()
                        text.SetNDC()
                        text.SetTextSize(0.04)
                        text.SetTextAlign(22) # Centered alignment
                        text.SetTextColor(ROOT.kBlack)

                        # Add the number of mesons to the plot
                        text.DrawLatex(0.7, 0.65, "{} Yield: {:.3e}".format(ParticleType.capitalize(), simc_plot.Integral()))

                    else:
                        plot_hist = _clone_hist_for_plot(val)
                        plot_hist.Draw()
                        plot_hist.SetTitle(plot_hist.GetName())

                    pdf_opened = _open_root_pdf_page_stream(canvas, pdf_name, pdf_opened)
                    canvas.Print(pdf_name)

                    # Increment canvas iterator AFTER printing
                    canvas_iter += 1

                    # Close the canvas to free up memory
                    canvas.Close()

    if emit_plots:
        _close_root_pdf_page_stream(
            pdf_name,
            pdf_opened,
            "yield_simc_close_{}".format(phi_setting),
        )
                
    if check1_sink is not None:
        from check1_acceptance_evidence import export_simc
        export_simc(check1_sink, tree_simc, normfac_simc, inpDict, phi_setting,
                    t_bins, phi_bins, simc_hists, OUTPATH)
    return processed_dict, support_hist_dict, _freeze_ave_simc_event_cache(ave_simc_event_cache)

def bin_simc(kin_type, tree_simc, normfac_simc, t_bins, phi_bins, phi_setting, inpDict, iteration):

    processed_dict, support_hist_dict, ave_simc_event_cache = process_hist_simc(tree_simc, normfac_simc, t_bins, phi_bins, phi_setting, inpDict, iteration)
    
    binned_dict = {}

    # Initialize lists for binned_t_simc, binned_hist_simc, and binned_hist_dummy
    binned_t_simc = []
    binned_hist_simc = []
    mm_hist_simc = []
    
    binned_unweighted_NumEvts_simc = []

    # Loop through bins in t_simc and identify events in specified bins
    for j in range(len(t_bins)-1):
        for k in range(len(phi_bins)-1):

            H_MM_SIMC = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_MM_SIMC"]
            H_t_SIMC = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["H_t_SIMC"]
            NumEvts_bin_MM_SIMC_unweighted = processed_dict["t_bin{}phi_bin{}".format(j+1, k+1)]["NumEvts_bin_MM_SIMC_unweighted"]

            mm_hist_simc.append(_clone_hist_for_plot(H_MM_SIMC, scope="yield", role="simc_mm"))
            
            # Initialize lists for tmp_binned_t_simc, tmp_binned_hist_simc, and tmp_binned_hist_dummy
            tmp_binned_t_simc = []
            tmp_binned_hist_simc = []

            tmp_hist_simc = [[],[]]
            for i in range(1, H_t_SIMC.GetNbinsX() + 1):
                tmp_hist_simc[0].append(H_t_SIMC.GetBinCenter(i))
                tmp_hist_simc[1].append(H_t_SIMC.GetBinContent(i))                
            tmp_binned_t_simc.append(tmp_hist_simc)

            tmp_hist_simc = [[],[]]                
            for i in range(1, H_MM_SIMC.GetNbinsX() + 1):        
                tmp_hist_simc[0].append(H_MM_SIMC.GetBinCenter(i))
                tmp_hist_simc[1].append(H_MM_SIMC.GetBinContent(i))                    
            tmp_binned_hist_simc.append(tmp_hist_simc)

            binned_t_simc.append(tmp_binned_t_simc[0]) # Save a list of hists where each one is a t-bin
            binned_hist_simc.append(tmp_binned_hist_simc[0])
            
            binned_unweighted_NumEvts_simc.append(NumEvts_bin_MM_SIMC_unweighted)

    binned_dict[kin_type] = {
        "binned_t_simc" : binned_t_simc,
        "binned_hist_simc" : binned_hist_simc,
        "mm_hist_simc" : mm_hist_simc,
        "binned_unweighted_NumEvts_simc" : binned_unweighted_NumEvts_simc,
        "support_hist_dict" : support_hist_dict,
    }
        
    return binned_dict, ave_simc_event_cache

def _build_f6_3_simc_provenance(hist, support, t_bins, phi_bins, inpDict):
    """Describe the existing SIMC producer without asserting undocumented units."""
    record = {"schema_version": _F6_3_IDENTITY_SCHEMA, "record_kind": "simc_normalization_provenance",
              "selected_setting_id": _f6_3_setting_id(hist, inpDict),
              "kinematic_token": get_particle_subtraction_setting_key(inpDict),
              "t_edges": list(t_bins), "phi_edges": list(phi_bins),
              "lambda_integration_window": [float(inpDict["mm_min"]), float(inpDict["mm_max"])],
              "source_root_file": str(hist["InFile_SIMC"].GetName()), "source_tree": "h10",
              "normalization_producer": "get_eff_charge.find_events",
              "histogram_producer": "calculate_yield.process_hist_simc",
              "normalization_factor_applied": float(hist["normfac_simc"]),
              "simc_normfactor": float(hist["simc_normfactor"]),
              "simc_ncontribute": int(hist["simc_nevents"]),
              "normalization_semantics": "SIMC_.hist_normfac_divided_by_Ncontribute",
              "model_weight_semantics": "h10.iter_weight_from_iter_weight.py_and_param_active.iterWeight",
              "model_reweighting_semantics": "previous_event_weight_times_new_model_cross_section_divided_by_previous_cross_section",
              "luminosity_semantics": "not_declared_by_normfac_or_iter_weight_source",
              "histogram_units": "sum_iter_weight_times_normfac_divided_by_Ncontribute",
              "data_units": "yield_per_effective_data_charge",
              "absolute_comparison_available": False,
              "absolute_comparison_reason": "SIMC_normfac_luminosity_and_charge_units_not_source_proven",
              "display_normalization_applied": False, "children": []}
    for j in range(len(t_bins) - 1):
        for k in range(len(phi_bins) - 1):
            histogram = support["mm"][j][k]
            record["children"].append({"t_index": j, "phi_index": k,
                "mm_edges": list(_e8_2_histogram_edges(histogram)),
                "histogram_fingerprint": fingerprint_histogram_content_error(histogram),
                "SIMC_integral_in_the_same_lambda_window": integral_with_stat_error(histogram)[0]})
    record["fingerprint"] = _f6_3_audit_digest(record)
    return record


def calculate_yield_simc(kin_type, hist, t_bins, phi_bins, inpDict, iteration):

    from background_config import resolve_joint_d_selection
    if resolve_joint_d_selection(inpDict)["estimator"]=="joint_d":
        return _joint_d_selected_reference(kin_type,hist,t_bins,phi_bins,inpDict,iteration)

    tree_simc, normfac_simc = hist["InFile_SIMC"], hist["normfac_simc"]
    phi_setting = hist["phi_setting"]

    mm_min = inpDict["mm_min"] 
    mm_max = inpDict["mm_max"]
    
    # Initialize lists for binned_t_data, binned_hist_data
    binned_dict, ave_simc_event_cache = bin_simc(kin_type, tree_simc, normfac_simc, t_bins, phi_bins, phi_setting, inpDict, iteration)
    hist["_yield_simc_event_cache"] = ave_simc_event_cache
    hist["_xsect_support_simc"] = binned_dict[kin_type]["support_hist_dict"]
    if str(inpDict.get("ParticleType", "")).strip().lower() == "kaon":
        try:
            hist["_xsect_support_simc"]["normalization_audit"] = _build_f6_3_simc_provenance(
                hist, hist["_xsect_support_simc"], t_bins, phi_bins, inpDict,
            )
        except (AttributeError, KeyError, TypeError, ValueError, RuntimeError) as exc:
            hist["_xsect_support_simc"]["normalization_audit"] = {
                "available": False, "reason": "simc_normalization_provenance_failed:{}".format(exc),
            }

    binned_t_simc = binned_dict[kin_type]["binned_t_simc"]
    binned_hist_simc = binned_dict[kin_type]["binned_hist_simc"]
    mm_hist_simc = binned_dict[kin_type]["mm_hist_simc"]
    
    yield_hist = []
    yield_err_hist = []
    binned_sub_simc = [[],[]]
    i=0 # iter
    print("-"*25)
    for simc, simc_hist in zip(binned_hist_simc, mm_hist_simc):
        bin_val_simc, hist_val_simc = simc
        arr_simc = np.array(hist_val_simc)
        try:
            yld, yld_err = integral_with_stat_error(simc_hist)
        except ZeroDivisionError:
            yld = 0.0
            yld_err = 0.0
        if yld < 0.0:
            yld = 0.0
            yld_err = 0.0
        if math.isnan(yld) or math.isnan(yld_err):
            yld = 0.0
            yld_err = 0.0
        if math.isinf(yld) or math.isinf(yld_err):
            yld = 0.0
            yld_err = 0.0            
        yield_hist.append(yld)
        yield_err_hist.append(yld_err)
        binned_sub_simc[0].append(bin_val_simc)
        binned_sub_simc[1].append(arr_simc)
        i+=1

    # Print statements to check sizes
    #print("Size of binned_t_simc:", len(binned_t_simc))
    #print("Size of binned_phi_simc:", len(binned_phi_simc))
    #print("Size of binned_hist_simc:", len(binned_hist_simc))
    #print("Size of binned_sub_simc:", len(binned_sub_simc[1]))
    #print("Size of yield_hist:", len(yield_hist))
    #print("Size of t_bins:", len(t_bins)-1)
    #print("Size of phi_bins:", len(phi_bins)-1, "\n")

    i = 0
    dict_lst = []
    for j in range(len(t_bins) - 1):
        tbin_index = j
        for k in range(len(phi_bins) - 1):
            phibin_index = k
            yield_val = yield_hist[i]
            yield_err_val = yield_err_hist[i]
            print("Simc yield for t-bin {} phi-bin {}: {:.3e} +/- {:.3e}".format(j+1, k+1, yield_val, yield_err_val))
            dict_lst.append((tbin_index, phibin_index, yield_val, yield_err_val))
            i+=1

    # Group the tuples by the first two elements using defaultdict
    groups = defaultdict(list)
    for tup in dict_lst:
        key = (tup[0], tup[1])
        groups[key] = {
            "{}".format(kin_type) : tup[2],
            "{}_err".format(kin_type) : tup[3],
        }            
            
    return groups

def find_yield_simc(histlist, inpDict, iteration=False):
    
    for hist in histlist:
        t_bins = hist["t_bins"]
        phi_bins = hist["phi_bins"]
    _assert_canonical_t_edges(inpDict, t_bins, "calculate_yield.find_yield_simc", phi_bins)

    yieldDict = {
        "t_bins" : t_bins,
        "phi_bins" : phi_bins
    }
        
    # Loop through histlist and update yieldDict
    for hist in histlist:
        print("\n\n")
        print("-"*25)
        print("-"*25)
        print("Finding simc yields for {}...".format(hist["phi_setting"]))
        print("-"*25)
        print("-"*25)
        yieldDict[hist["phi_setting"]] = {}
        yieldDict[hist["phi_setting"]]["yield"] = calculate_yield_simc("yield", hist, t_bins, phi_bins, inpDict, iteration)
            
    return {"binned_SIMC" : yieldDict}

##################################################################################################################################################

def grab_yield_data(histlist, phisetlist, inpDict):

    from background_config import resolve_joint_d_selection
    if resolve_joint_d_selection(inpDict)["estimator"]=="joint_d":
        from frozen_manifest import load_joint_d_iteration_zero
        result={"t_bins":histlist[0]["t_bins"],"phi_bins":histlist[0]["phi_bins"]}
        for hist in histlist:
            receipt=hist.get("joint_d_payload_receipt")
            if not receipt: raise ValueError("selected iteration-zero payload receipt missing; refit forbidden")
            meta,a=load_joint_d_iteration_zero(receipt["path"],expected_sha256=receipt["sha256"],selection_fingerprint=receipt["selection_fingerprint"])
            groups={}
            for ti in range(len(hist["t_bins"])-1):
                for j in range(len(hist["phi_bins"])-1):
                    value=a[f"t{ti}_nominal_1.0_yield"][j]
                    draws=a[f"t{ti}_U5_data_reference_draws"][:,j,0]
                    good=np.isfinite(draws)
                    if not np.isfinite(value) or good.sum()<2: continue
                    groups[(ti,j)]={"yield":float(value),"yield_err":float(np.std(draws[good],ddof=1)),
                        "estimator":"joint_d","retained":bool(a[f"t{ti}_mask"][j])}
            hist["_joint_d_selected_yields"]=dict(metadata=meta,arrays=a)
            result[hist["phi_setting"]]={"yield":groups}
        return {"binned_DATA":result}

    OutFilename = inpDict["OutFilename"]
    
    Ws = inpDict["W"]
    Qs = inpDict["Q2"]
    Q2 = float(Qs.replace("p","."))
    W = float(Ws.replace("p","."))
    EPSVAL = float(inpDict["EPSVAL"] )
    runNumRight = inpDict["runNumRight"] 
    runNumLeft = inpDict["runNumLeft"] 
    runNumCenter = inpDict["runNumCenter"]    
    ParticleType = inpDict["ParticleType"]
    pThetaValRight = inpDict["pThetaValRight"]
    EbeamValRight = inpDict["EbeamValRight"]
    pThetaValLeft = inpDict["pThetaValLeft"]
    EbeamValLeft = inpDict["EbeamValLeft"]
    pThetaValCenter = inpDict["pThetaValCenter"]
    EbeamValCenter = inpDict["EbeamValCenter"]    
    POL = float(inpDict["POL"])
    
    if POL > 0:
        polID = 'pl'
    else:
        polID = 'mn'
            
    for hist in histlist:
        t_bins = hist["t_bins"]
        phi_bins = hist["phi_bins"]

    yieldDict = {
        "t_bins" : t_bins,
        "phi_bins" : phi_bins
    }
        
    # Loop through histlist and update yieldDict
    for hist in histlist:

        phiset = hist["phi_setting"]
        
        if phiset == "Right":
            runNums = np.array([int(x) for x in runNumRight.split(' ')])
            for i, run in enumerate(runNums):
                pid_log = f"{LTANAPATH}/log/{phiset}_{ParticleType}_{run}_{OutFilename.replace('FullAnalysis_','')}.log"
                if os.path.exists(pid_log):
                    thpq_right = float("{:.3f}".format(abs(float(pThetaValCenter[i])-float(pThetaValRight[i]))))
                    ebeam_right = float(EbeamValRight[i])
                    break
                else:
                    continue            
            f_yield = '{}/src/{}/yields/yield_data.{}_Q{}W{}_{:.0f}_-{}.dat'.format(LTANAPATH, ParticleType, polID, Qs.replace("p",""), \
                                                                                    Ws.replace("p",""), float(EPSVAL)*100, int(thpq_right*1000))

        if phiset == "Left":
            runNums = np.array([int(x) for x in runNumLeft.split(' ')])
            for i, run in enumerate(runNums):
                pid_log = f"{LTANAPATH}/log/{phiset}_{ParticleType}_{run}_{OutFilename.replace('FullAnalysis_','')}.log"
                if os.path.exists(pid_log):
                    thpq_left = float("{:.3f}".format(abs(float(pThetaValCenter[i])-float(pThetaValLeft[i]))))
                    ebeam_left = float(EbeamValLeft[i])
                    break
                else:
                    continue            
            f_yield = '{}/src/{}/yields/yield_data.{}_Q{}W{}_{:.0f}_+{}.dat'.format(LTANAPATH, ParticleType, polID, Qs.replace("p",""), \
                                                                                    Ws.replace("p",""), float(EPSVAL)*100, int(thpq_left*1000))

        if phiset == "Center":
            runNums = np.array([int(x) for x in runNumCenter.split(' ')])
            for i, run in enumerate(runNums):
                pid_log = f"{LTANAPATH}/log/{phiset}_{ParticleType}_{run}_{OutFilename.replace('FullAnalysis_','')}.log"
                if os.path.exists(pid_log):
                    thpq_center = float("{:.3f}".format(abs(float(pThetaValCenter[i])-float(pThetaValCenter[i]))))
                    ebeam_center = float(EbeamValCenter[i])
                    break
                else:
                    continue            
            f_yield = '{}/src/{}/yields/yield_data.{}_Q{}W{}_{:.0f}_+0000.dat'.format(LTANAPATH, ParticleType, polID, Qs.replace("p",""), \
                                                                                      Ws.replace("p",""), float(EPSVAL)*100)
            
        print("\n\n")
        print("-"*25)
        print("-"*25)
        print("Finding data yields for {}...".format(hist["phi_setting"]))
        print("\nIteration, therefore grabbing data from {}...".format(f_yield))
        print("-"*25)
        print("-"*25)
        yieldDict[hist["phi_setting"]] = {}
        with open(f_yield, 'r') as f:
            lines = f.readlines()
        dict_lst = []
        for line in lines:
            line_lst = line.split(" ") # yield, yield_err, phibin, tbin
            yield_val = float(line_lst[0])
            yield_err_val = float(line_lst[1])
            phibin_index = int(line_lst[2])-1
            tbin_index = int(line_lst[3])-1
            print("Data yield for t-bin {} phi-bin {}: {:.3e} +/- {:.3e}".format(tbin_index+1, phibin_index+1, yield_val, yield_err_val))
            dict_lst.append((tbin_index, phibin_index, yield_val, yield_err_val))
        
        # Group the tuples by the first two elements using defaultdict
        groups = defaultdict(list)
        for tup in dict_lst:
            key = (tup[0], tup[1])
            groups[key] = {
                "{}".format("yield") : tup[2],
                "{}_err".format("yield") : tup[3],
            }

        yieldDict[hist["phi_setting"]]["yield"] = groups
        
    return {"binned_DATA" : yieldDict}


def _calculate_joint_d_runtime_yields(kin_type,hist,t_bins,phi_bins,inp_dict):
    """Apply selected central refits and paired U3/U5 exactly once at iteration zero.

    Returns the ordinary keyed yield interface with U5 as conditional statistical
    SD, while retaining U1, U3, model vectors and joint MC realizations separately.
    """
    import hashlib
    import json
    from pathlib import Path
    from copy import deepcopy
    from background_config import resolve_joint_d_selection
    from joint_d_statistics import (MODELS,refit_parent,parent_ensembles,window_vector,
        common_covariance,StatisticsUnavailable)
    from pion_component_subtraction import joint_d_candidate_digest
    from frozen_manifest import write_joint_d_iteration_zero
    selection=resolve_joint_d_selection(inp_dict)
    operands=hist.get("_joint_d_runtime_operands")
    owners=hist.get("_joint_d_runtime_owners")
    if not isinstance(operands,tuple) or len(operands)!=3 or owners is None:
        raise ValueError("Joint D runtime parent/source binding unavailable")
    if hist.get("_joint_d_selected_yields") is not None:
        raise ValueError("Joint D physical population cannot be applied twice")
    nphi=len(phi_bins)-1
    arrays={}; parents=[]; groups={}; source_ids=[];parent_seeds=[]
    for ti,original in enumerate(operands):
        operand=deepcopy(original)
        np.testing.assert_array_equal(operand["binding"]["phi_edges"],phi_bins)
        norm=float(hist["normfac_simc"])
        if not np.isfinite(norm) or norm<=0:
            raise ValueError("Joint D original Lambda normalization unavailable")
        # Existing normalization owner supplies normfac/Ncontribute; applied once.
        operand["populations"]["klambda_simc"]["w"] *= norm
        pop={**operand["populations"],**operand["raw_pion_populations"]}
        order=tuple(pop)
        one={key:np.ones(len(value["w"]),dtype=np.int64) for key,value in pop.items()}
        raw=operand["sigma_raw"]
        sigma=(np.asarray(raw["values"]).sum(axis=0),np.asarray(raw["variances"]).sum(axis=0))
        models={m:refit_parent(operand,one,sigma,owners,model=m) for m in MODELS}
        edges=np.asarray(operand["binding"]["mm_edges"])
        centres=(edges[:-1]+edges[1:])/2
        window=np.flatnonzero((centres>=1.102-1e-12)&(centres<1.156-1e-12))+1
        if not models["nominal_1.0"]["available"]:
            raise StatisticsUnavailable("Joint D nominal parent unavailable: "+models["nominal_1.0"]["reason"])
        data=models["nominal_1.0"]["spectra"]
        central=window_vector(models["nominal_1.0"],window)
        # Retain the SAME final signed event coefficients for the established
        # downstream kinematic means. No legacy fit/application is repeated.
        roles=("kaon_pre_pion","physical_pion","sigma_population")
        kin={name:[] for name in ("Q2","W","t","epsilon","weight","phi","source","tree","entry","role","base_weight","mm_bin")}
        for role in roles:
            population=(operand["sigma_population"] if role=="sigma_population" else operand["populations"][role])
            use=np.isin(population["bins"],window)
            slots=np.flatnonzero(use)
            weights=np.asarray(population["w"],float)[use].copy()
            if role=="physical_pion": weights *= -data["W"][population["bins"][use]]
            if role=="sigma_population":
                weights *= -models["nominal_1.0"]["fit"]["kaon_coefficients"][4]/sigma[0][1:-1].sum()
            for name in ("Q2","W","t","epsilon","phi","source","tree","entry"):
                if name not in population: raise ValueError("Joint D selected average missing original field: "+name)
                kin[name].extend(population[name][use].tolist())
            kin["weight"].extend(weights.tolist());kin["role"].extend([role]*len(slots))
            kin["base_weight"].extend(population["w"][use].tolist())
            kin["mm_bin"].extend(population["bins"][use].tolist())
        kin={name:np.asarray(values) for name,values in kin.items()}
        for name,value in kin.items(): arrays[f"t{ti}_kinematic_{name}"]=value
        for model,result in models.items():
            model_weight=kin["base_weight"].copy()
            if result["available"]:
                pion_role=kin["role"]=="physical_pion"
                sigma_role=kin["role"]=="sigma_population"
                model_weight[pion_role] *= -result["spectra"]["W"][kin["mm_bin"][pion_role].astype(int)]
                model_weight[sigma_role] *= -result["fit"]["kaon_coefficients"][4]/sigma[0][1:-1].sum()
            else: model_weight[:]=np.nan
            arrays[f"t{ti}_kinematic_weight_{model}"]=model_weight
        finite=np.isfinite(kin["weight"])
        closed=np.bincount(np.where((kin["phi"][finite]>=0)&(kin["phi"][finite]<nphi),
            kin["phi"][finite],nphi).astype(int),weights=kin["weight"][finite],minlength=nphi+1)
        good=np.isfinite(central)
        np.testing.assert_allclose(closed[good],central[good],rtol=2e-13,atol=2e-15,
                                   err_msg="Joint D kinematic/yield final signed-population closure")
        # Adopted four criteria, with original counts distinct from signed yield.
        k=operand["populations"]["kaon_pre_pion"]
        total=np.bincount(np.where((k["phi"]>=0)&(k["phi"]<nphi),k["phi"],nphi),minlength=nphi+1)
        signal=(np.asarray(k["allcuts"],bool)&(k["bins"]>=np.searchsorted(edges,1.114,side="right"))
                &(k["bins"]<np.searchsorted(edges,1.126,side="right")))
        count=np.bincount(np.where((k["phi"][signal]>=0)&(k["phi"][signal]<nphi),k["phi"][signal],nphi),minlength=nphi+1)
        sums=[]
        for low,high in ((1.102,1.114),(1.114,1.126),(1.126,1.138)):
            bins=np.flatnonzero((centres>=low-1e-12)&(centres<high-1e-12))+1
            sums.append(np.sum(data["Liso"][:,bins],axis=1))
        mask=(total>=30)&(count>=20)&(sums[1]>=sums[0])&(sums[1]>=sums[2])
        mask[-1]=False
        # Scientific/draw identity excludes observed checker/custody paths and
        # receipt serialization. Actual receipt bytes stay separately bound.
        scientific_binding={key:value for key,value in operand["binding"].items()
            if key not in ("sigma_checker_sha256","colleague_selection")}
        alignment=operand["alignment"]
        scientific_alignment=dict(resolved_config=alignment["resolved_config"],components={name:{key:value for key,value in item.items() if key in ("total_shift_gev","effective_windows")} for name,item in alignment["components"].items()})
        fingerprint=joint_d_candidate_digest(dict(selection=selection,binding=scientific_binding,
            populations=pop,parameters=operand["parameters"],sigma_raw=raw,alignment=scientific_alignment))
        for role,population in {**pop,"sigma_population":operand["sigma_population"]}.items():
            for field,value in population.items(): arrays[f"t{ti}_population_{role}_{field}"]=np.asarray(value)
        for field,value in raw.items(): arrays[f"t{ti}_sigma_raw_{field}"]=np.asarray(value)
        seed=int.from_bytes(hashlib.sha256((str(selection["seed"])+fingerprint).encode()).digest()[:8],"little")
        parent_seeds.append(seed)
        rng=np.random.default_rng(seed); srng=np.random.default_rng(seed^0x5A17D0)
        draws={mode:np.full((selection["draws"],nphi+1,2),np.nan) for mode in ("U3","U5")}
        reasons={mode:[] for mode in draws}
        lambda_multiplicities=np.zeros((selection["draws"],len(pop["klambda_simc"]["w"])),dtype=np.int64)
        for item in parent_ensembles(operand,owners,order=order,sizes={},rng=rng,sigma_rng=srng,
                                    draws=selection["draws"],schedule="runtime_shared_original_event"):
            mode,j,result=item["ensemble"],item["draw"],item["result"]
            reasons[mode].append(result["reason"])
            if mode=="U5": lambda_multiplicities[j]=item["multiplicity"]["klambda_simc"]
            if result["available"]:
                draws[mode][j,:,0]=window_vector(result,window)
                draws[mode][j,:,1]=window_vector(result,window,"Lref")
        covariances={}
        for mode in draws:
            valid=np.isfinite(draws[mode]).all(axis=0).all(axis=1)
            available=np.flatnonzero(np.isfinite(central))
            vector=draws[mode][:,available,0]
            covariances[mode]=common_covariance(vector,[int(j) for j in available])
            arrays[f"t{ti}_{mode}_data_reference_draws"]=draws[mode]
            arrays[f"t{ti}_{mode}_draw_valid"]=np.isfinite(draws[mode]).all(axis=2)
            arrays[f"t{ti}_{mode}_reason"]=np.asarray(reasons[mode],dtype=str)
        for model,result in models.items():
            arrays[f"t{ti}_{model}_yield"]=(window_vector(result,window) if result["available"]
                                                  else np.full(nphi+1,np.nan))
        arrays[f"t{ti}_lambda_multiplicities"]=lambda_multiplicities
        for field in ("w","bins","phi","source","tree","entry","Q2","W","t","epsilon","mm","phi_value"):
            arrays[f"t{ti}_lambda_original_{field}"]=pop["klambda_simc"][field]
        arrays[f"t{ti}_lambda_initial_normalization"]=np.asarray(norm)
        arrays[f"t{ti}_lambda_tree_entries"]=np.asarray(operand["binding"]["lambda_tree_entries"])
        arrays[f"t{ti}_mask"]=mask
        arrays[f"t{ti}_U1_variance"]=np.sum(data["Vcount"][:,window],axis=1)
        arrays[f"t{ti}_original_reference"]=np.sum(data["Lref"][:,window],axis=1)
        for mode in draws:
            arrays[f"t{ti}_{mode}_covariance"]=covariances[mode]["covariance"]
            arrays[f"t{ti}_{mode}_common_draws"]=covariances[mode]["common"]
        for j in range(nphi):
            # The primary SD is computed on this cell's joint valid realizations.
            # A consumer requiring several cells recomputes common vector support.
            good=np.isfinite(draws["U5"][:,j]).all(axis=1)
            if not np.isfinite(central[j]) or good.sum()<2: continue
            groups[(ti,j)]={kin_type:float(central[j]),kin_type+"_err":float(np.std(draws["U5"][good,j,0],ddof=1)),
                "estimator":"joint_d","retained":bool(mask[j]),"payload_parent":fingerprint}
        parents.append(dict(t_index=ti,operand=operand,models=models,draws=draws,
            mask=mask,fingerprint=fingerprint,covariances=covariances,window=window))
        source_ids.append(fingerprint)
    keys=[(ti,j,float((phi_bins[j]+phi_bins[j+1])/2)) for ti in range(3) for j in range(nphi)]
    metadata=dict(estimator="joint_d",models=list(MODELS),profile=selection["profile"],selection=selection,keys=keys,
        parent_bindings=[row["binding"] for row in operands],parent_parameters=[row["parameters"] for row in operands],
        parent_alignment=[row["alignment"] for row in operands],
        mm_edges=edges.tolist(),lambda_window=[1.102,1.156],units=dict(mm="GeV",phi="degree",t="GeV^2",yield_normalization="existing normalization owners applied once"),
        source_fingerprints=source_ids,selection_fingerprint=joint_d_candidate_digest(dict(selection=selection,keys=keys,source=source_ids)),
        uncertainty_scope="U5 primary conditional; U1 comparator and U3 separate; external systematics unavailable",
        draw_schedule=dict(kind="runtime_shared_original_event",numpy=np.__version__,bit_generator="PCG64",seed=selection["seed"],parent_derived_seeds=parent_seeds,draws=selection["draws"]),
        sigma_scope="conditional effective-Poisson parent-MM; fixed child composition",
        production_admitted=False)
    filename="joint_d_{}_Q{}W{}_{}_{}.npz".format(hist["phi_setting"],inp_dict["Q2"],inp_dict["W"],
        inp_dict["EPSSET"],Path(str(inp_dict["OutFilename"])).name)
    path=Path(inp_dict["OUTPATH"])/filename
    digest=write_joint_d_iteration_zero(path,metadata,arrays)
    hist["joint_d_payload_receipt"]=dict(path=str(path),sha256=digest,
        selection_fingerprint=metadata["selection_fingerprint"])
    hist["_joint_d_selected_yields"]=dict(metadata=metadata,arrays=arrays,
        receipt=dict(path=str(path),sha256=digest,selection_fingerprint=metadata["selection_fingerprint"]))
    hist.pop("_joint_d_runtime_owners",None)
    hist.pop("_joint_d_runtime_context",None)
    return groups


def _joint_d_selected_reference(kin_type,hist,t_bins,phi_bins,inp_dict,iteration):
    """Evolve only Lambda MC using the original multiplicities; data stay frozen."""
    import hashlib
    from pathlib import Path
    from frozen_manifest import load_joint_d_iteration_zero
    receipt=hist.get("joint_d_payload_receipt")
    if not receipt: raise ValueError("Joint D selected reference payload missing")
    meta,a=load_joint_d_iteration_zero(receipt["path"],expected_sha256=receipt["sha256"],
        selection_fingerprint=receipt["selection_fingerprint"])
    nphi=len(phi_bins)-1;groups={};current={}
    tree=hist["InFile_SIMC"].Get("h10") if iteration else None
    if iteration:
        from frozen_manifest import lambda_ancestry
        binding=meta["parent_bindings"][0]
        if tree is None or lambda_ancestry(tree,binding["lambda_ancestry_fields"])!=binding["lambda_ancestry_sha256"]:
            raise ValueError("selected original Lambda immutable tree/selection ancestry changed")
    for ti in range(len(t_bins)-1):
        initial=a[f"t{ti}_lambda_original_w"]
        weights=initial.copy()
        if iteration:
            if tree is None or int(tree.GetEntries())!=int(a[f"t{ti}_lambda_tree_entries"]):
                raise ValueError("selected original Lambda tree ancestry/size changed")
            entries=a[f"t{ti}_lambda_original_entry"]
            if float(hist["normfac_simc"])!=float(a[f"t{ti}_lambda_initial_normalization"]):
                raise ValueError("selected Lambda normalization changed during iteration")
            for i,entry in enumerate(entries):
                if tree.GetEntry(int(entry))<=0: raise ValueError("selected original Lambda entry unavailable in iteration")
                for name,value in (("Q2",tree.Q2),("W",tree.W),("t",-tree.t),("epsilon",tree.epsilon),("mm",tree.missmass),("phi_value",float(tree.phipq)*180./np.pi)):
                    if float(value)!=float(a[f"t{ti}_lambda_original_{name}"][i]):
                        raise ValueError("selected original Lambda ancestry/kinematics changed: "+name)
                weights[i]=float(tree.iter_weight)*float(hist["normfac_simc"])
        bins=a[f"t{ti}_lambda_original_bins"].astype(int)
        phi=a[f"t{ti}_lambda_original_phi"].astype(int)
        use=(bins>=68)&(bins<=76)
        phi=np.where((phi>=0)&(phi<nphi),phi,nphi)
        reference=np.bincount(phi[use],weights=weights[use],minlength=nphi+1)
        m=a[f"t{ti}_lambda_multiplicities"]
        reference_draws=np.stack([np.bincount(phi[use],weights=weights[use]*draw[use],minlength=nphi+1) for draw in m])
        for mode in ("U3","U5"):
            realized=a[f"t{ti}_{mode}_data_reference_draws"].copy()
            realized[:,:,1]=reference if mode=="U3" else reference_draws
            current[f"t{ti}_{mode}_data_reference_draws"]=realized
            a[f"t{ti}_{mode}_data_reference_draws"]=realized
        current[f"t{ti}_current_lambda_weights"]=weights
        current[f"t{ti}_original_reference"]=reference
        a[f"t{ti}_original_reference"]=reference
        for j in range(nphi):
            if not np.isfinite(reference[j]) or reference[j]<=0: continue
            groups[(ti,j)]={kin_type:float(reference[j]),kin_type+"_err":float(np.std(reference_draws[:,j],ddof=1)),
                "estimator":"joint_d","shared_original_multiplicity":True}
    if iteration:
        path=Path(inp_dict["OUTPATH"])/("joint_d_reference_{}_{}_iter{}.npz".format(hist["phi_setting"],inp_dict["EPSSET"],inp_dict.get("iter_num",1)))
        with path.open("xb") as stream: np.savez_compressed(stream,
            __selection_fingerprint__=np.asarray(meta["selection_fingerprint"]),**current)
        hist["joint_d_current_reference_receipt"]=dict(path=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    hist["_joint_d_selected_yields"]=dict(metadata=meta,arrays=a)
    return groups
