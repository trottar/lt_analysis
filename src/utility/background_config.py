#! /usr/bin/python

"""
Shared analysis configuration for stage-2 background tuning and bin finding.

Edit the constants in this file when you want one place to control the
fallback BG scale, binning thresholds, and optimizer search behavior.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from copy import deepcopy


#BG_STAT_SCALE1 = 0.5
#BG_STAT_SCALE2 = 0.5
BG_STAT_SCALE1 = 0.0
BG_STAT_SCALE2 = 0.0

# Background-fit shape guards. These are used to reject pathological
# empirical-fit curves before they can be subtracted or chosen by the
# optimizer.
BG_FIT_NEG_TOL = 1e-8
BG_FIT_SHAPE_SAMPLES = 128
BG_FIT_CONCAVITY_REL_TOL = 0.02
BG_FIT_INTERIOR_MIN_REL_TOL = 0.05
BG_FIT_MAX_NONPOSITIVE_FRACTION = 0.05
BG_FIT_MAX_NONPOSITIVE_SPAN = 0.006

# Candidate selection strategy for the Step-4 optimizer.
# "weighted" ranks candidates by a config-controlled weighted score.
# "lexicographic" preserves the older strict fail->mean_dev->rms->kin order.
BG_OPT_SELECTION_MODE = "weighted"

# Relative weights for the weighted selection mode. Lower is better for the
# first four metrics; higher is better for valid_ratio_bins.
BG_OPT_METRIC_WEIGHTS = {
    "kinematic_score": 0.5,
    "ratio_rms": 0.25,
    "ratio_mean_dev": 0.15,
    "ratio_fail_count": 0.05,
    "valid_ratio_bins": 0.05,
}

#BG_OPT_ACTIVE_PROFILE = "nominal_weighted"
BG_OPT_ACTIVE_PROFILE = "no_empirical_residual"

BG_OPT_PROFILES = {
    "nominal_weighted": {
        "selection_mode": "weighted",
        "metric_weights": deepcopy(BG_OPT_METRIC_WEIGHTS),
    },
    "ratio_first": {
        "selection_mode": "lexicographic",
    },
    "kinematic_diagnostic_only": {
        "selection_mode": "weighted",
        "metric_weights": {
            "kinematic_score": 0.00,
            "ratio_rms": 0.40,
            "ratio_mean_dev": 0.35,
            "ratio_fail_count": 0.20,
            "valid_ratio_bins": 0.05,
        },
    },
    "no_empirical_residual": {
        "force_bg_stat_scale1": 0.0,
        "force_bg_stat_scale2": 0.0,
    },
    "fit1_only": {
        "force_bg_stat_scale2": 0.0,
    },
    "fit2_only": {
        "force_bg_stat_scale1": 0.0,
    },
    "high_uses_low_epsilon_scales": {
        "selection_mode": "lexicographic",
        "common_epsilon_scale_behavior": "reuse_low_epsilon_scales_for_high",
    },
}

BG_SYSTEMATIC_PROFILES = [
    "nominal_weighted",
    "ratio_first",
    "kinematic_diagnostic_only",
    "no_empirical_residual",
    "fit1_only",
    "fit2_only",
    "high_uses_low_epsilon_scales",
]

# Sigma cut used when ranking data/SIMC ratio agreement.
RATIO_SIGMA_THRESHOLD = 3.0

ALLOW_CONFIG_DRIFT = False
EMP_EPS_DIFF_WARN_THRESHOLD = 0.03
EMP_EPS_DIFF_FAIL_THRESHOLD = None
BG_OVERSUB_WARN_FRACTION = 0.02
BG_OVERSUB_WARN_MAX_RATIO = 1.10
BG_SYSTEMATICS_USE_ISOLATED_WORKSPACE = False
REGRESSION_ABS_TOL = 1e-9
REGRESSION_REL_TOL = 1e-6

# Shared bin-finding controls migrated from find_bins.py.
PHI_BIN_MIN_EVENTS = 10
# Canonical-t support is defined in selected event records, not histogram
# normalization.  Keep the long-standing effective threshold (the duplicate
# 500 declaration below it was dead configuration).
T_BIN_MIN_EVENTS = 100
MIN_PHI_BINS = 8
MIN_T_BINS = 2
PHI_BIN_MIN_DEG = -180.0
PHI_BIN_MAX_DEG = 180.0
T_BIN_ADJUST_TOLERANCE = 1e-3
T_BIN_ADJUST_MAX_ITERATIONS = 50000
T_BIN_EDGE_BIAS = 2.0

# Analysis-level kinematic choices belong here rather than in the production
# launcher.  Keep the historical values verbatim while the command-line
# interface transitions to configuration-owned inputs.
ANALYSIS_RUNTIME_DEFAULTS = {
    "mm_min": 1.10,
    "mm_max": 1.16,
    "ratio_threshold_spread_percent": 15.0,
    "auto_rebin_phi": True,
    "min_phi_bins": MIN_PHI_BINS,
    "t_phi_support_policy": "all_cells",
    "t_phi_support_min_events": PHI_BIN_MIN_EVENTS,
    "pion_subtraction_scope": "t_bin",
    "emit_setting_wide_pion_diagnostic": True,
    "pion_parent_diagnostic_strict": False,
    "require_shared_canonical_preflight": True,
}

# Part 1 of the pion HGCer study is a read-only diagnostic.  It deliberately
# lives outside the pion-component and proton-cleaning physics settings: its
# thresholds only control page/status classification, never an event weight or
# a production selection.
PION_HGCER_DIAGNOSTIC_CONFIG = {
    "enabled": True,
    "delta_range": (-10.0, 20.0),
    "delta_bins": 10,
    # Prefer the resolved proton timing-#delta edges.  The explicit range/bin
    # values remain the deterministic fallback for disabled/missing cleaners.
    "reuse_proton_delta_edges": True,
    "hgcer_npe_range": (0.0, 20.0),
    "hgcer_npe_bins": 100,
    "mm_range": (0.70, 1.50),
    "mm_bins": 100,
    "support_thresholds": {
        "supported_absolute_weight": 1.0e-2,
        "marginal_absolute_weight": 1.0e-3,
        "supported_effective_entries": 10.0,
        "marginal_effective_entries": 1.0,
    },
    # ``supported_marginal`` exposes sparse cells without manufacturing an
    # adaptive merge or a physics decision from them.
    "emit_cell_pages": "supported_marginal",
    "emit_status_pages": True,
    "production_hgcer_threshold": 2.0,
    # Part 1.5 keeps the production split as a reference boundary only.  These
    # values control diagnostic accounting and presentation, never a PID cut.
    "hgcer_boundary": {
        "threshold": 2.0,
        "zoom_min": 0.0,
        "zoom_max": 4.0,
        "boundary_band_width": 0.5,
    },
    "boundary_readiness_thresholds": {
        "ready_absolute_weight": 1.0e-2,
        "marginal_absolute_weight": 1.0e-3,
        "ready_effective_entries": 10.0,
        "marginal_effective_entries": 1.0,
    },
    "emit_boundary_cell_pages": "ready_marginal",
}
PION_HGCER_DIAGNOSTIC_CONFIG_OVERRIDES = {}
PION_HGCER_DIAGNOSTIC_CONFIG_MERGE_KEYS = frozenset({
    "support_thresholds",
    "hgcer_boundary",
    "boundary_readiness_thresholds",
})

# Part 2 is an analysis-stage, non-authoritative response diagnostic.  These
# masks describe already-written PID trees and the existing downstream pion
# control selection; they must never be used to alter replay-tree production.
PION_HGCER_PID_MASK_CONFIG = {
    "kaon_tree": {"field": "P_hgcer_npeSum", "operator": "==", "value": 0.0},
    "pion_tree": {"field": "P_hgcer_npeSum", "operator": ">", "value": 0.0},
    "physical_pion_control": {
        "field": "P_hgcer_npeSum", "operator": ">", "value": 2.0,
    },
}

PION_HGCER_TRANSFER_CONFIG = {
    "enabled": True,
    "response_family": "auto",
    "fit_range": (0.0, 20.0),
    "integer_tolerance": 1.0e-6,
    "minimum_prompt_pion_records": 20,
    "toy_count": 2000,
    "minimum_accepted_toy_fraction": 0.50,
    "profile_delta_nll": 0.5,
    "profile_log_mu_half_range": 3.0,
    "profile_points": 31,
    "covariance_condition_number_max": 1.0e8,
    "pair_correlation_max": 0.995,
    "fallback": {
        "bracketing_relative_uncertainty": 0.20,
        "edge_relative_uncertainty": 0.30,
        "pooled_minimum_prompt_pion_records": 20,
        "setting_wide_enabled": False,
    },
    "render_direct_fit_cells": True,
}
PION_HGCER_TRANSFER_CONFIG_OVERRIDES = {}
PION_HGCER_TRANSFER_CONFIG_MERGE_KEYS = frozenset({"fallback"})


ANALYSIS_BINNING_CONFIG = {
    ("0p4", "2p20"): {"num_t_bins": 5, "num_phi_bins": 16, "tmin": 0.001, "tmax": 0.035},
    ("2p1", "2p95"): {"num_t_bins": 3, "num_phi_bins": 8, "tmin": 0.150, "tmax": 0.400},
    ("3p0", "2p32"): {"num_t_bins": 3, "num_phi_bins": 9, "tmin": 0.400, "tmax": 0.800},
    ("3p0", "3p14"): {"num_t_bins": 3, "num_phi_bins": 10, "tmin": 0.180, "tmax": 0.600},
    ("4p4", "2p74"): {"num_t_bins": 3, "num_phi_bins": 9, "tmin": 0.400, "tmax": 0.900},
    ("5p5", "3p02"): {"num_t_bins": 2, "num_phi_bins": 7, "tmin": 0.400, "tmax": 0.900},
}

# This was the launcher's historical catch-all.  Name it explicitly so a
# production setting can never silently receive test binning.
ANALYSIS_TEST_BINNING_CONFIG = {
    "num_t_bins": 1,
    "num_phi_bins": 1,
    "tmin": 0.001,
    "tmax": 0.990,
}
ANALYSIS_TEST_SETTING_KEYS = frozenset({("0p5", "2p40")})
ANALYSIS_RUNTIME_CONFIG_SENTINEL = "__CONFIG__"


def resolve_joint_d_selection(inp_dict=None, *, environ=None):
    """Default-off selector; inherited by the ordinary launcher and consumers.

    LT_ANALYSIS_ESTIMATOR=joint_d selects the simultaneous estimator.
    LT_ANALYSIS_JOINT_D_PROFILE is native or colleague_q4p4. Missing optional
    controls preserve legacy config hashes and argv behavior exactly.
    """
    env = os.environ if environ is None else environ
    supplied = (inp_dict or {}).get("joint_d_selection")
    if supplied is None:
        estimator = env.get("LT_ANALYSIS_ESTIMATOR", "legacy")
        profile = env.get("LT_ANALYSIS_JOINT_D_PROFILE", "native")
        draws = env.get("LT_ANALYSIS_JOINT_D_DRAWS", "128")
        seed = env.get("LT_ANALYSIS_JOINT_D_SEED", "202612040701")
    else:
        estimator = supplied.get("estimator")
        profile = supplied.get("profile")
        draws = supplied.get("draws")
        seed = supplied.get("seed")
    if estimator not in ("legacy", "joint_d") or profile not in ("native", "colleague_q4p4"):
        raise ValueError("unsupported Joint D estimator/profile selection")
    try:
        count, stream = int(draws), int(seed)
    except (ValueError, TypeError) as exc:
        raise ValueError("invalid Joint D draw count/seed") from exc
    if str(count) != str(draws) or str(stream) != str(seed) or count < 2 or stream < 0:
        raise ValueError("invalid Joint D draw count/seed")
    if estimator == "legacy" and profile != "native":
        raise ValueError("colleague profile requires explicitly selected Joint D")
    if estimator == "legacy" and supplied is None and any(
            key in env for key in ("LT_ANALYSIS_JOINT_D_DRAWS", "LT_ANALYSIS_JOINT_D_SEED")):
        raise ValueError("Joint D controls require explicitly selected estimator")
    result=dict(estimator=estimator, profile=profile, draws=count, seed=stream)
    if estimator=="joint_d":
        aliases={"traditional":"traditional","standard":"traditional","plain":"traditional",
                 "cauchy":"cauchy","hard":"cauchy","bounded":"cauchy","physical":"cauchy"}
        requested=(supplied or {}).get("rosenbluth_mode",env.get("LT_ROSENBLUTH_MODE","traditional"))
        mode=aliases.get(str(requested).strip().lower())
        if mode is None: raise ValueError("unsupported selected Rosenbluth parameterization")
        result["rosenbluth_mode"]=mode
    return result



def validate_joint_d_launch_arguments(arguments, *, environ=None):
    """Selected unsupported kinematics stop before launcher clean/link writes."""
    selection=resolve_joint_d_selection(environ=environ)
    if selection["estimator"]=="joint_d":
        positional=[str(value) for value in arguments if not str(value).startswith("-")]
        if positional[:2]!=["4p4","2p74"]:
            raise ValueError("Joint D launcher requires explicit Q4p4 W2p74 before destructive setup")
    return selection


def joint_d_colleague_configuration(inp_dict, phi_setting):
    """Authenticated scientific projection; no private custody paths in source."""
    from pathlib import Path
    path = Path(__file__).resolve().parents[2]/"input/kaon/joint_d_q4p4_colleague_profile.json"
    profile = json.loads(path.read_text(encoding="utf-8"))
    epsilon = str(inp_dict["EPSSET"]).lower().removesuffix("e")+"e"
    key = str(phi_setting).lower()+"_"+epsilon
    row = profile["settings"].get(key)
    if profile.get("schema") != "joint_d_q4p4_colleague_profile/v1" or row is None:
        raise ValueError("Joint D colleague configuration/setting unavailable: "+key)
    scientific = row["scientific_configuration"]
    if scientific["analysis"]["mm_cut"]!=profile["common_mm_configuration"]["mm_cut"]:
        raise ValueError("Joint D colleague/common-MM configuration mismatch")
    encoded = json.dumps(scientific,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    if hashlib.sha256(encoded).hexdigest() != row["scientific_projection_sha256"]:
        raise ValueError("Joint D colleague scientific projection hash mismatch")
    if (profile["t_edges"] != [.4,.58,.75,.9] or profile["phi_edges"] != list(range(-180,181,45))
            or len(scientific["analysis"]["hgcer_hole"]) != 360):
        raise ValueError("Joint D colleague grid/polygon mismatch")
    return row


def validate_joint_d_sigma_source(filename, inp_dict, phi_setting):
    """Authenticate the existing reconstructed input, without historical raw files.

    Production applies its CURRENT selection below this byte identity check.
    Historical downstream grids/receipts do not describe that new population.
    No generator normalization or Lambda iteration is applied to Sigma Weight.
    """
    from pathlib import Path
    profile = json.loads((Path(__file__).resolve().parents[2] /
        "input/kaon/joint_d_q4p4_colleague_profile.json").read_text())
    epsilon = str(inp_dict["EPSSET"]).lower().removesuffix("e")+"e"
    key = str(phi_setting).lower()+"_"+epsilon
    retained = profile["sigma_simc"]["settings"].get(key)
    if retained is None:
        raise ValueError("Joint D Sigma genuine input unavailable for setting: "+key)
    if not filename or not Path(filename).is_file():
        raise ValueError("Joint D Sigma configured reconstructed input missing: "+str(filename))
    digest=hashlib.sha256()
    with open(filename,"rb") as stream:
        for block in iter(lambda: stream.read(1024*1024),b""): digest.update(block)
    if Path(filename).stat().st_size != retained["bytes"] or digest.hexdigest()!=retained["sha256"]:
        raise ValueError("Joint D Sigma reconstructed input mismatch: "+key+" expected "+retained["sha256"]+" actual "+digest.hexdigest())
    return dict(schema="joint_d_sigma_runtime_input/v1",setting=key,
        source_sha256=digest.hexdigest(),archive_sha256=profile["sigma_simc"]["archive_sha256"],
        member=retained["member"],weight_branch="Weight",normalization="native Weight once; parent composition normalization only",
        historical_evidence="retained five-setting reconstructed products; no historical owner admission implied",
        selection="current production cuts, HGCer hole and canonical grid")


def apply_joint_d_colleague_selection(inp_dict, phi_setting):
    """Apply the released analysis selection through the existing cut owner."""
    selected=resolve_joint_d_selection(inp_dict)
    if selected["estimator"]!="joint_d" or selected["profile"]!="colleague_q4p4":
        return inp_dict
    row=joint_d_colleague_configuration(inp_dict,phi_setting)
    analysis=row["scientific_configuration"]["analysis"]
    result=deepcopy(inp_dict)
    result.update(phi_setting=phi_setting,cut_mode="poly",
        poly_points=deepcopy(analysis["diamond_vertices"]),
        mm_min=analysis["mm_cut"][0],mm_max=analysis["mm_cut"][1],
        joint_d_colleague_projection=row["scientific_projection_sha256"])
    return result


def joint_d_colleague_tree_expression(configuration, kind, branches, *, rf_state="noRF"):
    """Released cuts expressed on the existing uncut skim's canonical aliases.

    Called by the existing combine owner; no replay/reconstruction or new input
    files are requested. Missing retained fields are real input mismatches.
    """
    aliases={"CTime_eKCoinTime_ROC1":"CTime_ROC1", "H_cal_etottracknorm":"H_cal_etottracknorm",
        "P_cal_etottracknorm":"P_cal_etottracknorm", "RFTime_SHMS_RFtimeDist":"P_RF_Dist",
        "H_gtr_dp":"hsdelta", "H_gtr_th":"hsxptar", "H_gtr_ph":"hsyptar",
        "P_gtr_dp":"ssdelta", "P_gtr_th":"ssxptar", "P_gtr_ph":"ssyptar"}
    if rf_state not in ("noRF","RF"):
        raise ValueError("Joint D colleague unknown RF tree state: "+str(rf_state))
    cuts=configuration["analysis"][kind+"_cuts"]
    expressions=[]
    for original,windows in cuts.items():
        # The proton estimator consumes the complete noRF population. Only
        # its downstream RF companion defines restored membership.
        if original=="RFTime_SHMS_RFtimeDist" and rf_state=="noRF": continue
        field=aliases.get(original,original)
        if field not in branches:
            raise ValueError("Joint D colleague retained uncut skim missing selection field: "+field)
        expression=field
        if original=="H_gtr_dp":
            if "hsxpfp" not in branches: raise ValueError("Joint D colleague retained skim missing hsxpfp")
            expression="(hsdelta+({:.17g})*hsxpfp)".format(configuration["analysis"]["hms_sat_factor"])
        expressions.append("("+"||".join("({}>={:.17g}&&{}<={:.17g})".format(expression,float(lo),expression,float(hi)) for lo,hi in windows)+")")
    # Original released RF shifts are all zero. Do not silently ignore a future
    # nonzero per-run shift in a chain that has no retained run-number branch.
    if rf_state=="RF" and any(float(v)!=0 for v in configuration["analysis"]["rf_shifts"].values()):
        raise ValueError("Joint D colleague nonzero per-run RF shifts require retained run identity")
    return "&&".join(expressions)


def _joint_d_merged_run_metadata(root, particle_type):
    """Read the actual combine inventory shared by both selected profiles."""
    marker=root.Get("joint_d_merged_runs")
    if not marker: raise ValueError("Joint D merged run membership missing")
    metadata=json.loads(str(marker.GetTitle()))
    runs=list(map(int,metadata.get("runs",[])))
    role=metadata.get("role")
    if (metadata.get("schema")!="joint_d_merged_runs/v1" or not runs
            or len(runs)!=len(set(runs)) or role not in ("data","dummy")
            or metadata.get("particle")!=particle_type):
        raise ValueError("Joint D invalid merged run membership")
    tree_runs=metadata.get("tree_runs",{})
    required={"Cut_"+particle_type.capitalize()+"_Events_"+kind+"_noRF" for kind in ("prompt","rand")}
    if not required<=set(tree_runs) or any(sorted(map(int,value))!=sorted(runs) for value in tree_runs.values()):
        raise ValueError("Joint D "+role+" merged tree/run membership mismatch")
    entries=metadata.get("tree_entries",{})
    for name in tree_runs:
        tree=root.Get(name)
        if not tree or name not in entries or int(tree.GetEntries())!=int(entries[name]):
            raise ValueError("Joint D "+role+" merged tree inventory mismatch: "+name)
    return metadata


def bind_joint_d_effective_charge(merged_filename, requested_runs, particle_type, payload):
    """Bind the current ordinary charge producer's actual seven-line result.

    This is run by the launcher before summing charge. Missing/skipped runs or
    misaligned value columns cannot survive as a smaller denominator. The
    generated binding lives with this merge, never in a manual declaration.
    """
    import math,ROOT
    root=ROOT.TFile.Open(str(merged_filename),"UPDATE")
    if not root or root.IsZombie(): raise ValueError("Joint D merged charge input unreadable: "+str(merged_filename))
    try:
        metadata=_joint_d_merged_run_metadata(root,particle_type)
        role=metadata["role"]
        lines=payload.strip().splitlines()
        if len(lines)!=7: raise ValueError("Joint D "+role+" effective-charge result must contain seven lines")
        actual=list(map(int,lines[6].split()))
        expected=list(map(int,str(requested_runs).split()))
        merged=list(map(int,metadata["runs"]))
        if (len(actual)!=len(set(actual)) or len(expected)!=len(set(expected))
                or sorted(actual)!=sorted(merged) or sorted(expected)!=sorted(merged)):
            raise ValueError("Joint D "+role+" effective-charge contributor mismatch: merged="+str(merged)+" actual="+str(actual)+" requested="+str(expected))
        columns=[[float(v) for v in line.split()] for line in lines[:6]]
        if any(len(values)!=len(actual) for values in columns):
            raise ValueError("Joint D "+role+" missing/skipped effective-charge value contributor")
        if (not all(math.isfinite(v) for values in columns for v in values)
                or any(v<=0 for v in columns[0]) or any(v<0 for v in columns[1])):
            raise ValueError("Joint D "+role+" invalid effective-charge contribution")
        metadata["effective_charge"]=dict(contributors=actual,columns=columns,
            producer="src/setup/findEffectiveCharge.py",result=payload,
            result_sha256=hashlib.sha256(payload.encode()).hexdigest())
        root.cd()
        written=ROOT.TNamed("joint_d_merged_runs",json.dumps(metadata,sort_keys=True)).Write("joint_d_merged_runs",ROOT.TObject.kOverwrite)
        if written<=0: raise ValueError("Joint D "+role+" effective-charge binding write failed")
    finally: root.Close()


def validate_joint_d_charge_binding(inp_dict, phi_setting, sources):
    """Reject stale or absent data/dummy contributor bindings before subtraction."""
    if resolve_joint_d_selection(inp_dict)["estimator"]!="joint_d": return None
    import ROOT
    result={}
    for role,filename in sources.items():
        root=ROOT.TFile.Open(str(filename),"READ")
        if not root or root.IsZombie(): raise ValueError("Joint D "+role+" merged charge binding unreadable")
        try:
            metadata=_joint_d_merged_run_metadata(root,inp_dict["ParticleType"])
            charge=metadata.get("effective_charge",{})
            actual=charge.get("contributors",[])
            if (metadata["role"]!=role or len(actual)!=len(set(actual))
                    or sorted(actual)!=sorted(metadata["runs"]) or not charge.get("result_sha256")
                    or hashlib.sha256(charge.get("result","").encode()).hexdigest()!=charge["result_sha256"]
                    or len(charge.get("columns",[]))!=6
                    or any(len(column)!=len(actual) for column in charge.get("columns",[]))):
                raise ValueError("Joint D "+role+" effective-charge contributor binding missing/mismatched")
            if role=="data" and sorted(map(int,str(inp_dict["runNum"+phi_setting]).split()))!=sorted(actual):
                raise ValueError("Joint D data subtraction/charge run membership mismatch")
            result[role]=dict(runs=actual,result_sha256=charge["result_sha256"])
        finally: root.Close()
    if set(result)!={"data","dummy"}: raise ValueError("Joint D requires both data and dummy charge contributors")
    return result


def joint_d_colleague_random_windows(inp_dict, phi_setting, ordinary):
    selected=resolve_joint_d_selection(inp_dict)
    if selected["estimator"]!="joint_d" or selected["profile"]!="colleague_q4p4": return ordinary
    analysis=joint_d_colleague_configuration(inp_dict,phi_setting)["scientific_configuration"]["analysis"]
    field="CTime_eKCoinTime_ROC1"
    prompt=sum(hi-lo for lo,hi in analysis["prompt_cuts"][field])
    random=sum(hi-lo for lo,hi in analysis["random_cuts"][field])
    if not prompt>0 or not random>0: raise ValueError("Joint D colleague timing widths invalid")
    return float(random/prompt)


def joint_d_profile_shifts(preparation, inp_dict, phi_setting):
    """Bind the existing coordinate owner to the released selected shifts."""
    selection=resolve_joint_d_selection(inp_dict)
    if selection["estimator"]!="joint_d" or selection["profile"]!="colleague_q4p4":
        return preparation
    if not isinstance(preparation,dict) or preparation.get("mm_shift") is None:
        return preparation
    row=joint_d_colleague_configuration(inp_dict,phi_setting)
    result=deepcopy(preparation)
    for name in ("mm_shift","t_shift"):
        result[name]=dict(shift=float(row["scientific_configuration"]["analysis"][name]),
            source="authenticated_colleague_configuration",
            scientific_projection_sha256=row["scientific_projection_sha256"],
            native_shift_preparation="separate diagnostic; not selected coordinate authority")
    return result


def joint_d_hgcer_cut(inp_dict, phi_setting, ordinary_cut):
    """Same outside-hole sense/coordinates, exact released selected polygon."""
    selection=resolve_joint_d_selection(inp_dict)
    if selection["estimator"] != "joint_d" or selection["profile"] != "colleague_q4p4":
        return ordinary_cut
    row=joint_d_colleague_configuration(inp_dict,phi_setting)
    from ROOT import TCutG
    vertices=row["scientific_configuration"]["analysis"]["hgcer_hole"]
    cut=TCutG("joint_d_colleague_"+str(phi_setting)+str(inp_dict["EPSSET"]),len(vertices))
    for index,(x,y) in enumerate(vertices): cut.SetPoint(index,float(x),float(y))
    return cut


def validate_joint_d_colleague_inputs(inp_dict, phi_setting, sources):
    """Check the selections actually made by ordinary production, automatically."""
    from pathlib import Path
    row=joint_d_colleague_configuration(inp_dict,phi_setting)
    active_runs=(inp_dict.get("runNum"+str(phi_setting)) or "").split()
    if sorted(map(int,active_runs))!=sorted(row["scientific_configuration"]["data_runs"]):
        raise ValueError("Joint D colleague actual data run membership differs from released configuration")
    applied=apply_joint_d_colleague_selection(inp_dict,phi_setting)
    for name in ("cut_mode","poly_points","mm_min","mm_max","joint_d_colleague_projection"):
        if inp_dict.get(name)!=applied[name]:
            raise ValueError("Joint D colleague selection not applied: "+name)
    import ROOT
    hashes={}
    for role,filename in sources.items():
        root=ROOT.TFile.Open(str(filename),"READ")
        if not root or root.IsZombie(): raise ValueError("Joint D colleague selected input unreadable: "+role)
        try:
            marker=root.Get("joint_d_colleague_selection")
            if not marker: raise ValueError("Joint D colleague current combine selection missing: "+role)
            metadata=json.loads(str(marker.GetTitle()))
            runs=row["scientific_configuration"]["dummy_runs" if role=="dummy" else "data_runs"]
            if (metadata.get("schema")!="joint_d_colleague_combined_input/v1"
                    or metadata.get("scientific_projection_sha256")!=row["scientific_projection_sha256"]
                    or sorted(metadata.get("runs",[]))!=sorted(runs)
                    or not metadata.get("input_sha256")):
                raise ValueError("Joint D colleague current combine selection mismatch: "+role)
            for name,count in metadata.get("counts",{}).items():
                tree=root.Get(name)
                if tree is None or int(tree.GetEntries())!=count:
                    raise ValueError("Joint D colleague combined population mismatch: "+name)
        finally: root.Close()
        h=hashlib.sha256()
        with open(filename,"rb") as stream:
            for block in iter(lambda:stream.read(1024*1024),b""): h.update(block)
        hashes[role]=h.hexdigest()
    return dict(scientific_projection_sha256=row["scientific_projection_sha256"],
        classified_sources=hashes,status="current production selection checked",
        upstream_configuration="released classification on retained uncut skim; reconstruction offsets and luminosity equivalence not inferred")


def resolve_analysis_runtime_config(q2, w, *, allow_test_setting=True):
    """Return the single authoritative runtime configuration for ``Q2,W``.

    The result is JSON-safe and carries a stable hash for interval/provenance
    validation.  Unknown settings are never silently assigned test values.
    """
    key = (str(q2).strip(), str(w).strip())
    if key in ANALYSIS_BINNING_CONFIG:
        resolved = deepcopy(ANALYSIS_RUNTIME_DEFAULTS)
        resolved.update(deepcopy(ANALYSIS_BINNING_CONFIG[key]))
        source = "production_setting"
    elif key in ANALYSIS_TEST_SETTING_KEYS and bool(allow_test_setting):
        resolved = deepcopy(ANALYSIS_RUNTIME_DEFAULTS)
        resolved.update(deepcopy(ANALYSIS_TEST_BINNING_CONFIG))
        source = "explicit_test_setting"
    else:
        raise ValueError(
            "No authoritative analysis runtime configuration for Q{} W{}. "
            "Add an explicit ANALYSIS_BINNING_CONFIG entry instead of using test defaults.".format(
                key[0], key[1]
            )
        )
    selection = resolve_joint_d_selection()
    if selection["estimator"] == "joint_d":
        if key != ("4p4", "2p74"):
            raise ValueError("Joint D runtime profile only supports Q4p4W2p74")
        resolved["joint_d_selection"] = selection
        resolved["auto_rebin_phi"] = False
        if selection["profile"] == "colleague_q4p4":
            resolved["num_phi_bins"] = 8
    resolved.update({"Q2": key[0], "W": key[1], "source": source})
    serialized = json.dumps(resolved, sort_keys=True, separators=(",", ":"), allow_nan=False)
    resolved["config_hash"] = hashlib.sha256(serialized.encode("utf-8")).hexdigest()
    return resolved


def resolve_pion_subtraction_scope(inp_dict=None):
    value = (inp_dict or {}).get(
        "pion_subtraction_scope", ANALYSIS_RUNTIME_DEFAULTS["pion_subtraction_scope"]
    )
    scope = str(value).strip().lower()
    if scope not in {"t_bin", "setting_wide"}:
        raise ValueError("pion_subtraction_scope must be 't_bin' or 'setting_wide'")
    return scope

# Joint optimizer search space.
# The bash-script bin counts are assumed to be close, so only scan local
# neighbors within +/- 1 bin for the shared bin-count optimization.
NUM_T_BIN_SEARCH_OFFSETS = (-1, 0)
NUM_PHI_BIN_SEARCH_OFFSETS = (-1, 0)

BG_STAT_SCALE1_COARSE_MIN = 0.0
BG_STAT_SCALE1_COARSE_MAX = 1.0
BG_STAT_SCALE1_COARSE_STEP = 0.1
BG_STAT_SCALE1_REFINE_WINDOW = 0.1
BG_STAT_SCALE1_REFINE_STEP = 0.025

BG_STAT_SCALE2_COARSE_MIN = 0.0
BG_STAT_SCALE2_COARSE_MAX = 1.0
BG_STAT_SCALE2_COARSE_STEP = 0.1
BG_STAT_SCALE2_REFINE_WINDOW = 0.1
BG_STAT_SCALE2_REFINE_STEP = 0.025
BG_STAT_SCALE2_FINALIST_COUNT = 2

# Shared full-spectrum MM histogram and diagnostic-plot controls.
# These do not change the active MM cut window used elsewhere.
BG_OPT_MM_PLOT_MIN = 0.7
BG_OPT_MM_PLOT_MAX = 1.30
BG_OPT_MM_PLOT_NBINS = 100
# window: SIMC scaled to data inside MM cut window
# proper: SIMC kept at proper archived normalization
BG_OPT_MM_SIMC_SCALE_MODE = "proper"
#BG_OPT_MM_SIMC_SCALE_MODE = "window"

PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE = "single_scale"
PARTICLE_SUBTRACTION_MODE_COMPONENTS = "simc_shape_components"
PARTICLE_SUBTRACTION_MODE_DEFAULT = PARTICLE_SUBTRACTION_MODE_COMPONENTS
#PARTICLE_SUBTRACTION_MODE_DEFAULT = PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE
PARTICLE_SUBTRACTION_MODES = (
    PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE,
    PARTICLE_SUBTRACTION_MODE_COMPONENTS,
)
PARTICLE_SUBTRACTION_ROOT_OWNERSHIP_DEBUG_DEFAULT = False
PARTICLE_SUBTRACTION_FALLBACK_MODE_DEFAULT = "error"
#PARTICLE_SUBTRACTION_FALLBACK_MODE_DEFAULT = PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE
PARTICLE_SUBTRACTION_FALLBACK_MODES = (
    "error",
    PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE,
    "zero",
    "skip_bin",
)
PARTICLE_SUBTRACTION_WEIGHT_DENOM_FLOOR_DEFAULT = 1e-12
PARTICLE_SUBTRACTION_WEIGHT_CLIP_MIN_DEFAULT = 0.0
PARTICLE_SUBTRACTION_WEIGHT_CLIP_MAX_DEFAULT = None
PARTICLE_SUBTRACTION_WEIGHT_WARN_MAX_DEFAULT = 10.0
SIMC_TREE_NAME_DEFAULT = "h10"
SIMC_PION_COMPONENT_BACKGROUND_MAP = {
    "pi_n": "neutron",
    "pi_delta": "delta",
    "pi_sidis": "sidis",
}

# Separate normalization windows used when scaling the pion-selected
# subtraction sample in kaon analyses.
PARTICLE_SUBTRACTION_WINDOW_CONFIG = {
    "kaon": {
        "pion": {
            "apply_mm_offset_data": True,
            "enabled_windows": {
                "pi_n": True,
                "pi_delta": False,
            },
            "windows": {
                "pi_n": (0.88, 0.94),
                "pi_delta": (1.35, 1.40),
            },
        },
    },
}

PARTICLE_SUBTRACTION_COMPONENT_FIT_WINDOW_CONFIG = {
    "pion_control": {
        "apply_mm_offset_data": True,
        "pion_component_fit_mode": "staged_plus_regularized_joint",
        "staged_fit_passes": 1,
        "fit_order": ("pi_n", "pi_sidis", "pi_delta", "k_sigma0_signal"),
        "stage_amplitude_windows": {
            "k_sigma0_signal": (1.18, 1.23),
        },
        "stage_amplitude_modes": {
            "k_sigma0_signal": "window_integral",
        },
        "prior_scales": {
            "pi_n": 1.0,
            "pi_delta": 1.5,
            "pi_sidis": 2.0,
            "k_sigma0_signal": 1.0,
        },
        # Keep pion_control post-fit scales fixed at unity.
        # This fit defines the control-model denominator in w_pi(MM), so only
        # the kaon_nosub side should be manually tuned with post-fit scales.
        "postfit_component_scales": {
            "pi_n": 1.0,
            "pi_delta": 1.0,
            "pi_sidis": 1.0,
            "k_sigma0_signal": 1.0,
        },
        "postrefine_component_scales": {
            "pi_n": 1.0,
            "pi_delta": 1.0,
            "pi_sidis": 1.0,
            "k_sigma0_signal": 1.0,
        },
        "residual_component_shifts_enabled": False,
        "residual_component_shift_components": (
            "pi_delta",
            "pi_sidis",
        ),
        "residual_component_shift_mode": "fixed",
        "residual_component_shift_values": {
            "pi_delta": 0.0,
            "pi_sidis": 0.0,
        },
        "residual_component_shift_scan_grid": {
            "pi_delta": (-0.020, -0.010, 0.0, 0.010, 0.020),
            "pi_sidis": (-0.020, -0.010, 0.0, 0.010, 0.020),
        },
        "residual_component_shift_bounds": {
            "pi_delta": (-0.020, 0.020),
            "pi_sidis": (-0.020, 0.020),
        },
        "residual_component_shift_units": "GeV",
        "residual_component_shift_selection_metric": "chi2_data",
        "residual_shift_lost_integral_warn_fraction": 0.01,
        "cleanup_validation_mm_max": None,
        "joint_refinement_enabled": True,
        "joint_refinement_amplitude_floor": 1e-3,
        "template_corr_warn": 0.95,
        "particle_subtraction_max_fit_cycles": 50,
        "particle_subtraction_fit_tolerance": 1e-5,
        "oversub_sigma_tolerance": 2.0,
        "max_oversub_bin_count": None,
        "max_oversub_bin_fraction": None,
        #"max_oversub_bin_count": 8,
        #"max_oversub_bin_fraction": 0.20,
        "max_full_range_chi2_ndf": None,
        "enabled_windows": {
            "pi_n": True,
            "pi_delta": True,
            "pi_sidis": True,
            #"k_sigma0_signal": True,
            "k_sigma0_signal": False,
        },
        "windows": {
            "pi_n": (0.88, 0.94),
            "pi_delta": ((1.16, 1.18), (1.24, 1.26)),
            #"pi_sidis": ((1.07, 1.10),(1.45, 1.50)),
            "pi_sidis": (1.05, 1.10),
            #"pi_sidis": ((1.05, 1.10), (1.25, 1.30), (1.45, 1.50)),
            "k_sigma0_signal": (1.17, 1.23),
        },
    },
    "kaon_nosub": {
        "apply_mm_offset_data": True,
        "pion_component_fit_mode": "staged_only",
        #"pion_component_fit_mode": "staged_plus_regularized_joint",
        "staged_fit_passes": 1,
        "fit_order": ("pi_n", "pi_sidis", "k_sigma0_signal", "pi_delta"),
        "stage_amplitude_windows": {
            "k_sigma0_signal": (1.17, 1.23),
        },
        "stage_amplitude_modes": {
            "k_sigma0_signal": "window_integral",
        },
        "prior_scales": {
            "pi_n": 1.0,
            "pi_delta": 1.5,
            "pi_sidis": 2.0,
            "k_sigma0_signal": 1.0,
        },
        '''
        # Kaon-side post-fit scales may be tuned phenomenologically after the
        # raw component fit if the unscaled kaon pion-background model is too
        # large or shape-misaligned relative to the kaon no-sub spectrum.
        "postfit_component_scales": {
            "pi_n": 0.95,
            "pi_delta": 0.40,
            "pi_sidis": 0.35,
            "k_sigma0_signal": 1.0,
        },
        "postrefine_component_scales": {
            "pi_n": 0.95,
            "pi_delta": 0.40,
            "pi_sidis": 0.35,
            "k_sigma0_signal": 1.0,
        },
        '''
        "postfit_component_scales": {
            "pi_n": 1.0,
            "pi_delta": 1.0,
            "pi_sidis": 1.0,
            "k_sigma0_signal": 1.0,
        },
        "postrefine_component_scales": {
            "pi_n": 1.0,
            "pi_delta": 1.0,
            "pi_sidis": 1.0,
            "k_sigma0_signal": 1.0,
        },
        "residual_component_shifts_enabled": True,
        "residual_component_shift_components": (
            "pi_delta",
            "pi_sidis",
        ),
        "residual_component_shift_mode": "fixed",
        "residual_component_shift_values": {
            "pi_delta": 0.0,
            "pi_sidis": 0.0,
        },
        "residual_component_shift_scan_grid": {
            "pi_delta": (-0.020, -0.010, 0.0, 0.010, 0.020),
            "pi_sidis": (-0.020, -0.010, 0.0, 0.010, 0.020),
        },
        "residual_component_shift_bounds": {
            "pi_delta": (-0.020, 0.020),
            "pi_sidis": (-0.020, 0.020),
        },
        "residual_component_shift_units": "GeV",
        "residual_component_shift_selection_metric": "chi2_data",
        "residual_shift_lost_integral_warn_fraction": 0.01,
        "cleanup_validation_mm_max": None,
        "include_kaon_signal_template": False,
        "joint_refinement_enabled": True,
        "joint_refinement_amplitude_floor": 1e-3,
        "template_corr_warn": 0.95,
        "particle_subtraction_prior_scale_k_lambda_signal": 1.0,
        "particle_subtraction_max_fit_cycles": 50,
        "particle_subtraction_fit_tolerance": 1e-5,
        "oversub_sigma_tolerance": 2.0,
        "max_oversub_bin_count": None,
        "max_oversub_bin_fraction": None,
        #"max_oversub_bin_count": 8,
        #"max_oversub_bin_fraction": 0.20,
        "max_full_range_chi2_ndf": None,
        "kaon_signal_tail_extension": 0.02,
        # The final kaon-side pi-delta amplitude is resolved after the
        # existing pion-control alignment and the early pi-n/pi-SIDIS stages.
        # K-Lambda and K-Sigma0 are fit only as protected signal templates;
        # neither is ever included in the pion event-subtraction weight.
        "pi_delta_signal_protected_fit": {
            "enabled": True,
            "require_k_lambda_template": True,
            "require_k_sigma0_template": True,
            # Sigma0 remains a required template for the preferred protected
            # model.  This explicit policy only permits the conservative
            # K-Lambda + pi-delta fallback when Sigma0 is unavailable before
            # a three-template design is constructed.
            "allow_lambda_only_fallback": True,
            # The final protected subsystem is intentionally narrower than the
            # generic MM closure range.  Lambda anchor, Sigma0, and pi-delta
            # support all lie inside this interval.
            "fit_window": (1.10, 1.30),
            # None means use the canonical proton-cleaning Lambda validation
            # window for the active setting/phi; an explicit pair overrides it.
            "lambda_gauge_window": None,
            "lambda_gauge_constraint_mode": "gaussian",
            "lambda_gauge_min_relative_uncertainty": 0.05,
            # A failed or poor standalone gauge keeps Lambda constrained with
            # a deliberately broad pre-delta canonical-SIMC prior.
            "lambda_gauge_poor_relative_uncertainty": 0.35,
            "lambda_gauge_min_fraction": None,
            "lambda_gauge_max_fraction": None,
            "lambda_gauge_min_fit_bins": 2,
            "lambda_gauge_maximum_chi2_ndf": 10.0,
            "lambda_gauge_minimum_p_value": None,
            "lambda_gauge_min_retention_fraction": 0.90,
            "maximum_chi2_ndf": 5.0,
            "minimum_p_value": 1.0e-6,
            "nonnegative_amplitudes": True,
            "failure_policy": "zero_pi_delta",
            "template_corr_warn": 0.95,
            "affects_pi_n": False,
            "affects_pi_sidis": False,
        },
        "enabled_windows": {
            "pi_n": True,
            #"pi_delta": True,
            "pi_delta": False,
            "pi_sidis": True,
            #"k_sigma0_signal": True,
            "k_sigma0_signal": False,
        },
        "windows": {
            "pi_n": (0.88, 0.94),
            "pi_delta": ((1.16, 1.18), (1.24, 1.26)),
            #"pi_sidis": ((1.07, 1.10),(1.45, 1.50)),
            "pi_sidis": (1.05, 1.10),
            #"pi_sidis": ((1.05, 1.10), (1.25, 1.30), (1.45, 1.50)),
            "k_sigma0_signal": (1.17, 1.23),
        },
        "enabled_excluded_windows": {
            "sigma_peak": False,
        },
        "excluded_windows": {
            "sigma_peak": (1.17, 1.23),
        },
    },
}

PROTON_CONTAMINATION_CLEANING_METHOD_DISABLED = "disabled"
PROTON_CONTAMINATION_CLEANING_METHOD_CTIME_AERO_EVENT_WEIGHT = (
    "ctime_aero_event_weight"
)
PROTON_CONTAMINATION_CLEANING_METHOD_TIMING_T_EVENT_WEIGHT = (
    "timing_t_event_weight"
)
PROTON_CONTAMINATION_CLEANING_IMPLEMENTATION_C_SCRIPT_EXACT = (
    "c_script_exact"
)
PROTON_CONTAMINATION_CLEANING_IMPLEMENTATION_TIMING_T_BINNED = (
    "timing_t_binned"
)
PROTON_CONTAMINATION_CLEANING_IMPLEMENTATIONS = frozenset(
    {
        PROTON_CONTAMINATION_CLEANING_IMPLEMENTATION_C_SCRIPT_EXACT,
        PROTON_CONTAMINATION_CLEANING_IMPLEMENTATION_TIMING_T_BINNED,
    }
)
PROTON_CONTAMINATION_RF_BRANCH_CANDIDATES = (
    "RF",
    "RFTime",
    "RF_time",
    "RFTime_ROC1",
    "P_RFTime",
    "P_RF_tdcTime",
    "P_RF_adcTime",
    "RF_Dist",
    "RF_Distance",
    "P_RF_Dist",
    "P_RF_Distance",
    "P_RF_Dist_Track",
    "H_RFTime",
    "H_RF_tdcTime",
)
PROTON_CONTAMINATION_CLEANING_METHODS = frozenset(
    {
        PROTON_CONTAMINATION_CLEANING_METHOD_DISABLED,
        PROTON_CONTAMINATION_CLEANING_METHOD_CTIME_AERO_EVENT_WEIGHT,
        PROTON_CONTAMINATION_CLEANING_METHOD_TIMING_T_EVENT_WEIGHT,
    }
)
PROTON_CONTAMINATION_CLEANING_TREE_POLICIES = frozenset(
    {
        "explicit_norf_required",
        "allow_missing_norf_bypass",
    }
)
PROTON_CONTAMINATION_CLEANING_RF_POLICIES = frozenset(
    {
        "epsset_default_after_cleaning",
        "skip_rf_after_cleaning",
    }
)

PROTON_CONTAMINATION_CLEANING_DEFAULTS = {
    "enabled": True,
    "method": PROTON_CONTAMINATION_CLEANING_METHOD_CTIME_AERO_EVENT_WEIGHT,
    "implementation": PROTON_CONTAMINATION_CLEANING_IMPLEMENTATION_C_SCRIPT_EXACT,
    "timing_probe_policy": "rf_then_ct_best",
    "rf_branch_candidates": PROTON_CONTAMINATION_RF_BRANCH_CANDIDATES,
    "timing_t_branch_preference": (
        *PROTON_CONTAMINATION_RF_BRANCH_CANDIDATES,
        "CTime_ROC1",
    ),
    "allow_rf_probe": True,
    "disable_rf_timing_env": "PROTON_CHECKER_DISABLE_RF",
    "force_rf_branch_env": "PROTON_CHECKER_RF_BRANCH",
    "debug_flares_enabled": True,
    "tree_policy": "explicit_norf_required",
    "rf_policy": "epsset_default_after_cleaning",
    "strict_mode": True,
    "failure_policy": "bypass",
    "allow_missing_norf_trees": False,
    "allow_missing_rf_reference": False,
    # RF membership is a separate post-cleaning decision.  Keep it opt-in so
    # the final kaon product can remain on the no-RF proton-cleaning source.
    "apply_post_proton_rf": False,
    "apply_only_low_epsilon_rf": True,
    "signature_round_digits": 9,
    "rf_signature_fields": (
        "CTime_ROC1",
        "ssdelta",
        "MM",
        "Q2",
        "W",
        "ph_q",
    ),
    "aero_slice_edges": (0.0, 3.0, 6.0, 10.0, 15.0, 25.0),
    "aero_hist_range": (0.0, 25.0),
    # Canonical analysis bins are owned by ``find_bins``.  The t-indexed
    # cleaner may consume them, but is never allowed to invent a private set.
    "t_binning": {
        "source": "canonical_find_bins",
        "require_canonical_edges": True,
        "allow_authoritative_interval_file": True,
        "allow_internal_rebinning": False,
        "minimum_t_bins": 1,
        "metadata_schema_version": 1,
        "require_metadata_sidecar": True,
        "require_phi_metadata_sidecar": True,
        "allow_legacy_interval_without_metadata": False,
        "edge_tolerance": 1.0e-9,
        "cross_stage_t_tolerance": 1.0e-10,
        "canonical_bin_support_metric": "raw_event_count",
        "canonical_bin_support_threshold": T_BIN_MIN_EVENTS,
        "allowed_support_metrics": (
            "raw_event_count",
            "absolute_weighted_support",
            "positive_weighted_support",
        ),
        "allowed_algorithm_identifiers": ("find_bins_adjust_t_bins",),
        "allowed_algorithm_versions": (1,),
        "allowed_phi_algorithm_identifiers": (
            "find_bins_phi_minimum_events",
            "find_bins_t_phi_raw_support",
        ),
        "allowed_phi_algorithm_versions": (1, 2),
    },
    "t_cell_fit": {
        "maximum_chi2_ndf": 5.0,
        "maximum_poisson_deviance_per_entry": 1.00,
        "minimum_model_data_ratio": 0.50,
        "maximum_model_data_ratio": 1.50,
        "minimum_entries": 30,
    },
    "t_support_thresholds": {
        "minimum_supported_t_slices": 2,
        "minimum_marginal_t_slices": 1,
        "minimum_supported_coverage": 0.35,
        "minimum_marginal_coverage": 0.15,
        "minimum_modeled_yield": 5.0,
        # A single fitted delta x canonical-t cell is useful diagnostics but
        # cannot accept a production timing-t cleaning result by itself.
        "minimum_setting_valid_t_cells": 2,
    },
    "aerogel_validation": {
        "enabled": True,
        # ``slice_edges`` remains a compatibility alias for older setting
        # overrides.  New timing-t diagnostics use these summary bins only
        # for scalar/matrix reporting; fine display histograms are independent.
        "summary_slice_edges": (0.0, 3.0, 6.0, 10.0, 15.0, 25.0),
        "slice_edges": (0.0, 3.0, 6.0, 10.0, 15.0, 25.0),
        "display_range": (0.0, 25.0),
        "display_bins": 100,
        "hist_range": (0.0, 25.0),
        "low_reference_max_npe": 5.0,
        "high_reference_min_npe": 10.0,
        "write_global_aero_vs_t_pages": True,
        "write_per_t_pid_pages": True,
        "write_full_per_t_pid_pages": False,
        "write_t_aero_heatmaps": True,
        # These controls govern diagnostic rendering/validation only.  They
        # deliberately do not participate in timing-candidate selection,
        # fitting, support classification, or the frozen event lookup.
        "diagnostic_strict": False,
        "diagnostic_integrity_tolerance": 1.0e-10,
        "cross_stage_visual_threshold": 0.0,
        "per_t_absolute_support_tolerance": 0.0,
        "minimum_events_per_t_bin": 20,
        "maximum_high_aero_average_weight": 0.10,
        "maximum_high_to_low_weight_ratio": 1.0,
        "maximum_high_aero_lambda_removed_fraction": 0.10,
        "minimum_low_aero_proton_fraction": 0.50,
        "warn_if_high_fraction_exceeds_low_fraction": True,
        "high_aero_lambda_removal_excess_threshold": 0.0,
        "affects_event_weights": False,
        "affects_fit_acceptance": False,
    },
    # Missing-mass products for the opt-in timing-t cleaner are a frozen-row
    # diagnostic only.  They deliberately share neither fit inputs nor any
    # event-weight controls with the production cleaning path.
    "mm_diagnostics": {
        "enabled": True,
        "display_range": (0.70, 1.50),
        "display_bins": 100,
        "write_overview_page": True,
        "write_t_binned_pages": True,
        "write_window_accounting_page": True,
        # Signed MM yields can be small after random/dummy subtraction.  Give
        # each |t| interval a full page by default so its local scale and
        # labels remain readable.
        "max_t_panels_per_page": 1,
        "affects_event_weights": False,
        "affects_fit_acceptance": False,
    },
    # This gate is deliberately part of the opt-in timing-t workflow.  It is
    # evaluated from the proposed, pre-RF frozen lookup and may only decide
    # whether that setting-wide correction is committed; it never changes a
    # timing fit or its support classification.
    "lambda_preservation_gate": {
        "enabled": True,
        "validation_window_key": "lambda_peak",
        "maximum_lambda_removed_fraction": 0.10,
        "minimum_raw_prompt_events": 20,
        # Physical source coefficients are setting-dependent.  Keep these
        # disabled until production support/cancellation diagnostics justify
        # a physics-reviewed threshold.
        "minimum_absolute_support": None,
        "minimum_positive_signed_yield": None,
        # Cancellation can be informative for later physics review, but it is
        # intentionally not a Lambda-gate criterion.  Leave the warning off
        # until a physics-reviewed value is configured.
        "signed_to_absolute_support_warn_threshold": None,
        # These checks validate arithmetic and immutable lookup commitment;
        # they do not participate in timing-fit or setting-support acceptance.
        "closure_tolerance": 1.0e-10,
        "diagnostic_strict": False,
        "insufficient_support_policy": "bypass",
        "affects_event_weights": True,
        "affects_fit_acceptance": False,
    },
    "ctime_hist_range": (-2.0, 2.0),
    "ctime_hist_bins": 131,
    "ctime_hist_range_high_epsilon": (-4.0, 4.0),
    "ctime_hist_bins_high_epsilon": 262,
    "delta_hist_range": (-10.0, 20.0),
    "delta_bins": 10,
    "mm_validation_range": (0.70, 1.50),
    "global_fit": {
        "kaon_mean_range": (-0.45, 0.20),
        "proton_mean_range": (0.20, 0.95),
        "sigma_range": (0.03, 0.45),
        "minimum_separation": 0.75,
        "minimum_amplitude_significance": 2.0,
        "maximum_chi2_ndf": 5.0,
        "maximum_poisson_deviance_per_entry": 0.85,
        "bound_fraction_tolerance": 0.02,
        "minimum_entries": 200,
    },
    "slice_fit": {
        "maximum_chi2_ndf": 5.0,
        "maximum_poisson_deviance_per_entry": 1.00,
        "minimum_model_data_ratio": 0.50,
        "maximum_model_data_ratio": 1.50,
        "minimum_entries": 30,
    },
    "support_thresholds": {
        "minimum_supported_slices": 2,
        "minimum_marginal_slices": 1,
        "minimum_supported_coverage": 0.35,
        "minimum_marginal_coverage": 0.15,
        "minimum_modeled_yield": 5.0,
    },
    "weighting": {
        "denominator_floor": 1.0e-12,
    },
    "validation_windows": {
        "low_mm": (0.80, 0.90),
        "lambda_peak": (1.105, 1.125),
    },
    "tof_offset_validation": {
        "maximum_offset_error_ns": 0.10,
        "maximum_chi2_ndf": 5.0,
        "minimum_component_significance": 2.0,
        "minimum_smaller_component_fraction": 0.02,
        "reject_bound_hit_with_large_error": True,
        "bound_hit_large_error_fraction": 0.50,
    },
    "tof_summary_validation": {
        "minimum_prompt_tof_events": 30,
        "minimum_valid_tof_fraction": 0.90,
    },
    "low_aero_offset": {
        "primary_range": (0.0, 5.0),
        "fallback_range": (0.0, 6.0),
        "full_diagnostic_range": (0.0, 25.0),
        "minimum_prompt_events": 20,
        "minimum_valid_tof_events": 10,
        "minimum_valid_tof_fraction": 0.50,
        "show_reference_npe": 5.0,
        # Most settings may use the stable center when a local offset is sparse.
        "allow_stable_global_center_fallback": True,
    },
}

PROTON_CONTAMINATION_CLEANING_RUNTIME_OVERRIDES = {
    "enabled": True,
    "method": PROTON_CONTAMINATION_CLEANING_METHOD_TIMING_T_EVENT_WEIGHT,
    "implementation": PROTON_CONTAMINATION_CLEANING_IMPLEMENTATION_TIMING_T_BINNED,
}
PROTON_CONTAMINATION_CLEANING_CONFIG_OVERRIDES = {
    "Q3p0W2p32": {
        "default": {
            "low_aero_offset": {
                # This setting's sparse, displaced slow-proton RF population
                # cannot safely inherit the setting-wide timing center.
                "allow_stable_global_center_fallback": False,
            },
        },
    },
}

PARTICLE_SUBTRACTION_WINDOW_CONFIG_OVERRIDES = {}

PARTICLE_SUBTRACTION_COMPONENT_FIT_WINDOW_CONFIG_OVERRIDES = {}

# Pion-template alignment is deliberately independent from the legacy
# residual-component-shift switches above.  The legacy switches remain the
# compatibility path when this layer is disabled; when enabled, one
# pion-control calibration is shared by the pion and kaon fits.
PION_COMPONENT_DYNAMIC_ALIGNMENT_SCHEMA_VERSION = 2
PION_COMPONENT_DYNAMIC_ALIGNMENT = {
    "enabled": True,
    "components": {
        "pi_n": {
            "enabled": True,
            "global_offset_scan_gev": {"minimum": -0.020, "maximum": 0.020, "step": 0.001},
            "fine_bin_offset_scan_gev": {
                "minimum_relative_to_parent": -0.010,
                "maximum_relative_to_parent": 0.010,
                "step": 0.001,
            },
            "window_expansion_candidates_gev": [0.000, 0.005, 0.010, 0.015, 0.020],
        },
        "pi_delta": {
            "enabled": True,
            "global_offset_scan_gev": {"minimum": -0.030, "maximum": 0.030, "step": 0.002},
            "fine_bin_offset_scan_gev": {
                "minimum_relative_to_parent": -0.012,
                "maximum_relative_to_parent": 0.012,
                "step": 0.002,
            },
            "window_expansion_candidates_gev": [0.000, 0.010, 0.020, 0.030],
        },
        "pi_sidis": {
            "enabled": False,
            "inherit_parent_by_default": True,
            "global_offset_scan_gev": {"minimum": -0.010, "maximum": 0.010, "step": 0.002},
            "fine_bin_offset_scan_gev": {
                "minimum_relative_to_parent": -0.005,
                "maximum_relative_to_parent": 0.005,
                "step": 0.002,
            },
            "window_expansion_candidates_gev": [0.000, 0.010, 0.020],
        },
    },
    "acceptance": {
        "minimum_active_fit_bins": 6,
        "minimum_evaluation_bins": 8,
        "minimum_data_integral": 1.0,
        # The staged residual can have substantial positive and negative
        # structure.  Use a non-cancelling support measure for scan acceptance.
        "data_support_metric": "positive_integral",
        "minimum_template_integral": 1.0,
        "minimum_relative_score_improvement": 0.02,
        "maximum_lost_template_integral_fraction": 0.05,
        "reject_offset_boundary": True,
        "reject_expansion_boundary": False,
        "require_localized_minimum": True,
        "maximum_near_minimum_candidate_fraction": 0.35,
        "near_minimum_relative_score_tolerance": 0.01,
    },
    "ranking": {
        "metric": "fixed_envelope_chi2_ndf",
        "window_expansion_penalty": 0.0,
        "offset_magnitude_penalty": 0.0,
        # Keep boundary penalties independent.  ``boundary_penalty`` remains
        # the backwards-compatible fallback for either enabled policy.
        "offset_boundary_penalty": 1.0e6,
        "expansion_boundary_penalty": 0.0,
        "boundary_penalty": 1.0e6,
    },
    "interpolation_mode": "linear",
    "renormalize_shifted_templates": True,
}

# Follow the same setting/phi override convention as the existing particle
# subtraction configuration.  Runtime callers may also provide a complete or
# partial ``pion_component_dynamic_alignment`` mapping in ``inpDict``.
PION_COMPONENT_DYNAMIC_ALIGNMENT_OVERRIDES = {}

PARTICLE_SUBTRACTION_CONFIG_MERGE_KEYS = frozenset(
    {
        "enabled_windows",
        "windows",
        "enabled_excluded_windows",
        "excluded_windows",
        "stage_amplitude_windows",
        "stage_amplitude_modes",
        "prior_scales",
        "postfit_component_scales",
        "postrefine_component_scales",
        "residual_component_shift_values",
        "residual_component_shift_scan_grid",
        "residual_component_shift_bounds",
        "pi_delta_signal_protected_fit",
    }
)

PROTON_CONTAMINATION_CLEANING_CONFIG_MERGE_KEYS = frozenset(
    {
        "global_fit",
        "slice_fit",
        "support_thresholds",
        "weighting",
        "validation_windows",
        "tof_offset_validation",
        "tof_summary_validation",
        "low_aero_offset",
        "t_binning",
        "t_cell_fit",
        "t_support_thresholds",
        "aerogel_validation",
        "mm_diagnostics",
        "lambda_preservation_gate",
    }
)

PARTICLE_SUBTRACTION_COMPONENT_PRIOR_SCALE_LEGACY_KEYS = {
    "pi_n": "particle_subtraction_prior_scale_pi_n",
    "pi_delta": "particle_subtraction_prior_scale_pi_delta",
    "pi_sidis": "particle_subtraction_prior_scale_pi_sidis",
    "k_lambda_signal": "particle_subtraction_prior_scale_k_lambda_signal",
    "k_sigma0_signal": "particle_subtraction_prior_scale_k_sigma0_signal",
}

PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_ONLY = "staged_only"
PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_JOINT = "staged_plus_joint"
PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_REGULARIZED_JOINT = (
    "staged_plus_regularized_joint"
)
PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_VALUES = frozenset(
    {
        PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_ONLY,
        PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_JOINT,
        PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_REGULARIZED_JOINT,
    }
)
PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFT_MODES = frozenset(
    {
        "fixed",
        "scan",
        "profile",
    }
)
PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFT_SELECTION_METRICS = frozenset(
    {
        "chi2_data",
        "cleanup_region_chi2",
        "cleanup_region_yield_stability",
    }
)
PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFTABLE_NAMES = frozenset(
    {
        "pi_n",
        "pi_delta",
        "pi_sidis",
        "k_lambda_signal",
        "k_sigma0_signal",
    }
)

_PROFILE_OVERRIDE_ENV = "LT_BG_PROFILE_SNAPSHOT_JSON"

# Variables used for lightweight SIMC-vs-data kinematic scoring.
KINEMATIC_SCORE_VARS = ("Q2", "W", "t", "mm", "xptar", "yptar")

# -------------------------------------------------------------------------
# Catalogue of background-shape models and their default side-bands
# -------------------------------------------------------------------------
BG_MODELS = {
    "Q3p0W2p32" : {

            "Fit 1" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },
            },

            "Fit 2" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },
        },

        # --- Sigma peak 2nd-order Chebyshev ---------------------------
        "sigma_peak": {
            "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
            "n_par":      3,
            "sidebands": {
                #"left":  (1.00, 1.06),
                #"right": (1.14, 1.20),
                "left":  (1.165, 1.20),
                "right": (1.20, 1.21),
            }
        },
    },
    "Q4p4W2p74" : {

            "Fit 1" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },
            },

            "Fit 2" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },
        },

        # --- Sigma peak 2nd-order Chebyshev ---------------------------
        "sigma_peak": {
            "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
            "n_par":      3,
            "sidebands": {
                #"left":  (1.00, 1.06),
                #"right": (1.14, 1.20),
                "left":  (1.165, 1.20),
                "right": (1.20, 1.21),
            }
        },
    },
    "Q5p5W3p02" : {

            "Fit 1" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_lowe": {
                    # quadratic, forced to be 0 at x = 1.12
                    "func_expr": "[0]*(x-1.12) + [1]*(x-1.12)*(x-1.12)",
                    "n_par":      2,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.12, 1.15),
                        "right": (1.16, 1.21),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_lowe": {
                    # quadratic, forced to be 0 at x = 1.15
                    "func_expr": "[0]*(x-1.12) + [1]*(x-1.12)*(x-1.12)",
                    "n_par":      2,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.12, 1.15),
                        "right": (1.16, 1.21),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_highe": {
                    # quadratic, forced to be 0 at x = 1.15
                    "func_expr": "[0]*(x-1.12) + [1]*(x-1.12)*(x-1.12)",
                    "n_par":      2,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.12, 1.15),
                        "right": (1.16, 1.21),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_highe": {
                    # quadratic, forced to be 0 at x = 1.15
                    "func_expr": "[0]*(x-1.12) + [1]*(x-1.12)*(x-1.12)",
                    "n_par":      2,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.12, 1.15),
                        "right": (1.16, 1.21),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Right_highe": {
                    # quadratic, forced to be 0 at x = 1.15
                    "func_expr": "[0]*(x-1.12) + [1]*(x-1.12)*(x-1.12)",
                    "n_par":      2,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.12, 1.15),
                        "right": (1.16, 1.21),
                    }
                },
            },

            "Fit 2" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.05, 1.10),
                        "right": (1.12, 1.17),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.05, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.22), #Q5p5W3p02
                        #"left":  (1.06, 1.11),
                        #"right": (1.14, 1.20),
                        "left":  (1.05, 1.10),
                        "right": (1.12, 1.17),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.08, 1.10),
                        #"right": (1.18, 1.23),
                        "left":  (1.05, 1.10),
                        "right": (1.12, 1.17),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.05, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.22), #Q5p5W3p02
                        #"left":  (1.08, 1.10),
                        #"right": (1.18, 1.20),
                        "left":  (1.05, 1.10),
                        "right": (1.12, 1.17),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q5p5W3p02
                        #"right": (1.20, 1.25), #Q5p5W3p02
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.05, 1.10),
                        "right": (1.12, 1.17),
                    }
                },
        },

        # --- Sigma peak 2nd-order Chebyshev ---------------------------
        "sigma_peak": {
            "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
            "n_par":      3,
            "sidebands": {
                #"left":  (1.00, 1.06),
                #"right": (1.14, 1.20),
                "left":  (1.165, 1.20),
                "right": (1.20, 1.21),
            }
        },
    },
    "Q2p1W2p95" : { 

            "Fit 1" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },
            },

            "Fit 2" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },
        },

        # --- Sigma peak 2nd-order Chebyshev ---------------------------
        "sigma_peak": {
            "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
            "n_par":      3,
            "sidebands": {
                #"left":  (1.00, 1.06),
                #"right": (1.14, 1.20),
                "left":  (1.165, 1.20),
                "right": (1.20, 1.21),
            }
        },
    },
    "Q3p0W3p14" : {

            "Fit 1" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "fixquad_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
                        #"left":  (1.08, 1.10), #Q4p4W2p74
                        #"right": (1.20, 1.25), #Q4p4W2p74
                        #"left":  (1.06, 1.10),
                        #"right": (1.18, 1.21),
                        "left":  (1.10, 1.15),
                        "right": (1.25, 1.30),
                    }
                },
            },

            "Fit 2" : {
                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_lowe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Center_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Left_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },

                    # --- ** GOOD ** 2nd-order Chebyshev ---------------------------
                "cheb2_Right_highe": {
                    "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
                    "n_par":      3,
                    "sidebands": {
 #                       "left":  (1.05, 1.10), #Q4p4W2p74
#                        "right": (1.30, 1.35), #Q4p4W2p74
                        "left":  (1.05, 1.10),                       
                        "right": (1.15, 1.20),
                    }
                },
        },

        # --- Sigma peak 2nd-order Chebyshev ---------------------------
        "sigma_peak": {
            "func_expr": "cheb2", # 2nd-order Chebyshev polynomial
            "n_par":      3,
            "sidebands": {
                #"left":  (1.00, 1.06),
                #"right": (1.14, 1.20),
                "left":  (1.165, 1.20),
                "right": (1.20, 1.21),
            }
        },
    },
}

################################################################################################################################################


def _load_runtime_overrides():
    override_path = os.environ.get(_PROFILE_OVERRIDE_ENV, "").strip()
    if not override_path:
        return {}
    if not os.path.exists(override_path):
        raise FileNotFoundError(
            "Background-config override file from {} was not found: {}".format(
                _PROFILE_OVERRIDE_ENV,
                override_path,
            )
        )
    with open(override_path, "r") as handle:
        payload = json.load(handle)
    if not isinstance(payload, dict):
        raise ValueError(
            "Background-config override file {} must contain a JSON object".format(
                override_path
            )
        )
    return payload


_RUNTIME_BG_CONFIG_OVERRIDES = _load_runtime_overrides()
for _override_key, _override_value in _RUNTIME_BG_CONFIG_OVERRIDES.items():
    if isinstance(_override_key, str) and _override_key.isupper():
        globals()[_override_key] = _override_value


def get_available_bg_profile_names():
    return sorted(BG_OPT_PROFILES.keys())


def get_active_bg_profile_name():
    return str(BG_OPT_ACTIVE_PROFILE).strip()


def _normalize_selection_mode(value):
    mode = str(value).strip().lower()
    if mode not in {"weighted", "lexicographic"}:
        raise ValueError(
            "Invalid background selection mode '{}' in profile '{}'. "
            "Allowed values are 'weighted' or 'lexicographic'.".format(
                value,
                get_active_bg_profile_name(),
            )
        )
    return mode


def _normalize_metric_weights(weights):
    if weights is None:
        return deepcopy(BG_OPT_METRIC_WEIGHTS)
    if not isinstance(weights, dict):
        raise ValueError(
            "metric_weights for background profile '{}' must be a dictionary".format(
                get_active_bg_profile_name()
            )
        )
    normalized = deepcopy(BG_OPT_METRIC_WEIGHTS)
    for key, value in weights.items():
        normalized[str(key)] = float(value)
    return normalized


def _normalize_common_epsilon_scale_behavior(raw_profile, profile_name):
    if profile_name == "common_epsilon_scales":
        raise ValueError(
            "Background profile 'common_epsilon_scales' was renamed to "
            "'high_uses_low_epsilon_scales'. The current implementation reuses "
            "the frozen low-epsilon scale map on the high-epsilon pass rather "
            "than performing a true joint low/high optimization."
        )

    behavior = raw_profile.get("common_epsilon_scale_behavior")
    if behavior is None:
        if raw_profile.get("use_low_epsilon_scales_for_high"):
            behavior = "reuse_low_epsilon_scales_for_high"
        elif raw_profile.get("use_common_epsilon_scales"):
            behavior = "reuse_low_epsilon_scales_for_high"
        else:
            behavior = "independent"

    behavior = str(behavior).strip().lower()
    allowed = {"independent", "reuse_low_epsilon_scales_for_high"}
    if behavior not in allowed:
        raise ValueError(
            "Invalid common_epsilon_scale_behavior '{}' in profile '{}'. "
            "Allowed values are {}.".format(
                behavior,
                profile_name,
                ", ".join(sorted(allowed)),
            )
        )
    return behavior


def get_active_bg_profile():
    profile_name = get_active_bg_profile_name()
    if profile_name == "common_epsilon_scales":
        raise ValueError(
            "Background profile 'common_epsilon_scales' was renamed to "
            "'high_uses_low_epsilon_scales'. The current implementation reuses "
            "the frozen low-epsilon scale map on the high-epsilon pass rather "
            "than performing a true joint low/high optimization."
        )
    if profile_name not in BG_OPT_PROFILES:
        raise ValueError(
            "Invalid BG_OPT_ACTIVE_PROFILE '{}'. Allowed profiles: {}".format(
                profile_name,
                ", ".join(get_available_bg_profile_names()),
            )
        )
    raw_profile = deepcopy(BG_OPT_PROFILES[profile_name])
    resolved = {
        "name": profile_name,
        "selection_mode": _normalize_selection_mode(
            raw_profile.get("selection_mode", BG_OPT_SELECTION_MODE)
        ),
        "metric_weights": _normalize_metric_weights(
            raw_profile.get("metric_weights", BG_OPT_METRIC_WEIGHTS)
        ),
        "force_bg_stat_scale1": raw_profile.get("force_bg_stat_scale1"),
        "force_bg_stat_scale2": raw_profile.get("force_bg_stat_scale2"),
        "common_epsilon_scale_behavior": _normalize_common_epsilon_scale_behavior(
            raw_profile,
            profile_name,
        ),
        "constraints": deepcopy(raw_profile.get("constraints", {})),
        "raw_profile": raw_profile,
    }
    resolved["use_common_epsilon_scales"] = bool(
        resolved["common_epsilon_scale_behavior"] != "independent"
    )
    return resolved


def get_active_selection_mode():
    return get_active_bg_profile()["selection_mode"]


def get_active_metric_weights():
    return deepcopy(get_active_bg_profile()["metric_weights"])


def get_forced_bg_scale1():
    value = get_active_bg_profile().get("force_bg_stat_scale1")
    return None if value is None else float(value)


def get_forced_bg_scale2():
    value = get_active_bg_profile().get("force_bg_stat_scale2")
    return None if value is None else float(value)


def use_common_epsilon_scales():
    return bool(get_active_bg_profile().get("use_common_epsilon_scales", False))


def get_common_epsilon_scale_behavior():
    return str(get_active_bg_profile().get("common_epsilon_scale_behavior", "independent"))


def get_resolved_bg_profile_settings():
    return deepcopy(get_active_bg_profile())


def get_runtime_bg_config_overrides():
    return deepcopy(_RUNTIME_BG_CONFIG_OVERRIDES)


_ACTIVE_BG_PROFILE_VALIDATION = get_active_bg_profile()


def _round_scale(value):
    return round(float(value), 6)


def get_bg_scale_setting_key(epsset, phi_setting):
    return "{}:{}".format(str(epsset).lower(), str(phi_setting))


def resolve_bg_stat_scale1(inpDict, phi_setting=None):
    if phi_setting is None:
        phi_setting = inpDict.get("phi_setting")
    key = get_bg_scale_setting_key(inpDict.get("EPSSET", ""), phi_setting)
    scale_map = inpDict.get("bg_stat_scale1_by_setting", {})
    if key in scale_map:
        return float(scale_map[key])
    if "bg_stat_scale1" in inpDict:
        return float(inpDict["bg_stat_scale1"])
    return float(BG_STAT_SCALE1)


def resolve_bg_stat_scale2(inpDict, phi_setting=None):
    if phi_setting is None:
        phi_setting = inpDict.get("phi_setting")
    key = get_bg_scale_setting_key(inpDict.get("EPSSET", ""), phi_setting)
    scale_map = inpDict.get("bg_stat_scale2_by_setting", {})
    if key in scale_map:
        return float(scale_map[key])
    if "bg_stat_scale2" in inpDict:
        return float(inpDict["bg_stat_scale2"])
    return float(BG_STAT_SCALE2)


def _normalize_particle_subtraction_mode(value):
    mode = str(value or PARTICLE_SUBTRACTION_MODE_DEFAULT).strip().lower()
    if mode not in PARTICLE_SUBTRACTION_MODES:
        raise ValueError(
            "Invalid particle_subtraction_mode '{}'. Allowed values are {}.".format(
                value,
                ", ".join(PARTICLE_SUBTRACTION_MODES),
            )
        )
    return mode


def resolve_particle_subtraction_mode(inp_dict=None, mode=None):
    if mode is None and isinstance(inp_dict, dict):
        mode = inp_dict.get(
            "particle_subtraction_mode",
            PARTICLE_SUBTRACTION_MODE_DEFAULT,
        )
    elif mode is None:
        mode = PARTICLE_SUBTRACTION_MODE_DEFAULT
    return _normalize_particle_subtraction_mode(mode)


def resolve_particle_subtraction_root_ownership_debug(inp_dict=None):
    """Return the opt-in ROOT ownership tracker setting."""
    if isinstance(inp_dict, dict):
        return bool(
            inp_dict.get(
                "particle_subtraction_root_ownership_debug",
                PARTICLE_SUBTRACTION_ROOT_OWNERSHIP_DEBUG_DEFAULT,
            )
        )
    return bool(PARTICLE_SUBTRACTION_ROOT_OWNERSHIP_DEBUG_DEFAULT)


def _normalize_particle_subtraction_fallback_mode(value):
    mode = str(value or PARTICLE_SUBTRACTION_FALLBACK_MODE_DEFAULT).strip().lower()
    if mode not in PARTICLE_SUBTRACTION_FALLBACK_MODES:
        raise ValueError(
            "Invalid particle_subtraction_fallback_mode '{}'. Allowed values are {}.".format(
                value,
                ", ".join(PARTICLE_SUBTRACTION_FALLBACK_MODES),
            )
        )
    return mode


def resolve_particle_subtraction_fallback_mode(inp_dict=None, mode=None):
    if mode is None and isinstance(inp_dict, dict):
        mode = inp_dict.get(
            "particle_subtraction_fallback_mode",
            PARTICLE_SUBTRACTION_FALLBACK_MODE_DEFAULT,
        )
    elif mode is None:
        mode = PARTICLE_SUBTRACTION_FALLBACK_MODE_DEFAULT
    return _normalize_particle_subtraction_fallback_mode(mode)


BG_OPT_PREPASS_CONTEXT = "bg_optimizer_pre_parent"


def build_bg_optimization_prepass_config(inp_dict):
    """Build the local, non-authoritative pion-subtraction optimizer config.

    The early residual-background optimizer runs before RF-restored per-t pion
    parents exist.  It must therefore use the legacy scalar pion prepass for
    both its base cache and candidate evaluations, without altering the final
    production configuration supplied by the caller.
    """
    if not isinstance(inp_dict, dict):
        raise TypeError("bg optimizer prepass configuration requires a dictionary")
    result = dict(inp_dict)
    result["particle_subtraction_mode"] = PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE
    result["particle_subtraction_fallback_mode"] = PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE
    result["bg_opt_prepass_mode"] = True
    result["analysis_subtraction_context"] = BG_OPT_PREPASS_CONTEXT
    result["yield_emit_plots"] = False
    result["yield_show_progress"] = False
    result["suppress_bg_opt_warnings"] = True
    return result


def validate_bg_optimization_prepass_config(inp_dict):
    """Validate the explicit scalar-only contract used by BG optimization."""
    if not isinstance(inp_dict, dict) or not bool(inp_dict.get("bg_opt_prepass_mode")):
        raise RuntimeError("bg_optimizer_data_cache_requires_prepass_mode")
    if str(inp_dict.get("analysis_subtraction_context", "")).strip() != BG_OPT_PREPASS_CONTEXT:
        raise RuntimeError("bg_optimizer_prepass_context_mismatch")
    if (
        resolve_particle_subtraction_mode(inp_dict)
        != PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE
        or resolve_particle_subtraction_fallback_mode(inp_dict)
        != PARTICLE_SUBTRACTION_MODE_SINGLE_SCALE
    ):
        raise RuntimeError("bg_optimizer_prepass_requires_single_scale_particle_subtraction")
    return True


def resolve_particle_subtraction_weight_denominator_floor(inp_dict=None):
    if isinstance(inp_dict, dict):
        return float(
            inp_dict.get(
                "particle_subtraction_weight_denom_floor",
                PARTICLE_SUBTRACTION_WEIGHT_DENOM_FLOOR_DEFAULT,
            )
        )
    return float(PARTICLE_SUBTRACTION_WEIGHT_DENOM_FLOOR_DEFAULT)


def resolve_particle_subtraction_weight_clip_bounds(inp_dict=None):
    clip_min = PARTICLE_SUBTRACTION_WEIGHT_CLIP_MIN_DEFAULT
    clip_max = PARTICLE_SUBTRACTION_WEIGHT_CLIP_MAX_DEFAULT
    if isinstance(inp_dict, dict):
        clip_min = inp_dict.get(
            "particle_subtraction_weight_clip_min",
            PARTICLE_SUBTRACTION_WEIGHT_CLIP_MIN_DEFAULT,
        )
        clip_max = inp_dict.get(
            "particle_subtraction_weight_clip_max",
            PARTICLE_SUBTRACTION_WEIGHT_CLIP_MAX_DEFAULT,
        )
    clip_min = None if clip_min is None else float(clip_min)
    clip_max = None if clip_max is None else float(clip_max)
    return clip_min, clip_max


def resolve_particle_subtraction_weight_warn_max(inp_dict=None):
    if isinstance(inp_dict, dict):
        return float(
            inp_dict.get(
                "particle_subtraction_weight_warn_max",
                PARTICLE_SUBTRACTION_WEIGHT_WARN_MAX_DEFAULT,
            )
        )
    return float(PARTICLE_SUBTRACTION_WEIGHT_WARN_MAX_DEFAULT)


def resolve_simc_tree_name(inp_dict=None):
    tree_name = ""
    if isinstance(inp_dict, dict):
        tree_name = str(inp_dict.get("simc_tree_name", SIMC_TREE_NAME_DEFAULT)).strip()
    return tree_name or SIMC_TREE_NAME_DEFAULT


def _build_default_simc_pion_component_file_map(background_samples):
    resolved = {phi_setting: {} for phi_setting in ("Center", "Left", "Right")}
    by_phi = {}
    if isinstance(background_samples, dict):
        by_phi = background_samples.get("by_phi", {}) or {}

    for phi_setting in resolved:
        phi_samples = by_phi.get(phi_setting, {}) or {}
        for component_name, background_name in SIMC_PION_COMPONENT_BACKGROUND_MAP.items():
            sample_entry = phi_samples.get(background_name, {}) or {}
            resolved[phi_setting][component_name] = sample_entry.get("root")

    return resolved


def resolve_simc_pion_component_files(inp_dict=None, phi_setting=None):
    raw_map = None
    background_samples = None
    if isinstance(inp_dict, dict):
        raw_map = inp_dict.get("simc_pion_component_files")
        background_samples = inp_dict.get("background_samples")

    resolved = _build_default_simc_pion_component_file_map(background_samples)
    if isinstance(raw_map, dict):
        for raw_phi_setting, raw_components in raw_map.items():
            if raw_phi_setting not in resolved:
                resolved[str(raw_phi_setting)] = {}
            if not isinstance(raw_components, dict):
                continue
            for component_name, filename in raw_components.items():
                resolved[str(raw_phi_setting)][str(component_name)] = filename

    for resolved_phi_setting, component_map in resolved.items():
        for component_name in SIMC_PION_COMPONENT_BACKGROUND_MAP:
            component_map.setdefault(component_name, None)

    if phi_setting is None:
        return deepcopy(resolved)
    return deepcopy(resolved.get(str(phi_setting), {}))


def _normalize_particle_subtraction_setting_key(q2=None, w=None):
    q2_text = str(q2 or "").strip()
    w_text = str(w or "").strip()
    if not q2_text or not w_text:
        return None
    if q2_text.lower().startswith("q"):
        q2_text = q2_text[1:]
    if w_text.lower().startswith("w"):
        w_text = w_text[1:]
    if not q2_text or not w_text:
        return None
    return "Q{}W{}".format(q2_text, w_text)


def get_particle_subtraction_setting_key(inp_dict=None, q2=None, w=None):
    if isinstance(inp_dict, dict):
        if q2 is None:
            q2 = inp_dict.get("Q2")
        if w is None:
            w = inp_dict.get("W")
    return _normalize_particle_subtraction_setting_key(q2=q2, w=w)


def _get_casefold_mapping_entry(mapping, key):
    if not isinstance(mapping, dict):
        return None
    normalized_key = str(key or "").strip().lower()
    if not normalized_key:
        return None
    for candidate_key, candidate_value in mapping.items():
        if str(candidate_key or "").strip().lower() == normalized_key:
            return candidate_value
    return None


def _deep_merge_particle_subtraction_config(
    base_config,
    override_config,
    merge_keys=None,
):
    merge_keys = (
        PARTICLE_SUBTRACTION_CONFIG_MERGE_KEYS
        if merge_keys is None
        else frozenset(merge_keys)
    )
    if base_config is None:
        merged = {}
    else:
        merged = deepcopy(base_config)
    if not isinstance(override_config, dict):
        return merged
    for raw_key, raw_value in override_config.items():
        key = str(raw_key)
        if (
            key in merge_keys
            and isinstance(merged.get(key), dict)
            and isinstance(raw_value, dict)
        ):
            child = deepcopy(merged.get(key) or {})
            for child_key, child_value in raw_value.items():
                child[str(child_key)] = deepcopy(child_value)
            merged[key] = child
        else:
            merged[key] = deepcopy(raw_value)
    return merged


def _resolve_particle_subtraction_override_context(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    resolved_setting_key = str(setting_key).strip() if setting_key is not None else ""
    if not resolved_setting_key:
        resolved_setting_key = get_particle_subtraction_setting_key(inp_dict)
    resolved_setting_key = resolved_setting_key or None
    resolved_phi_setting = phi_setting
    if resolved_phi_setting is None and isinstance(inp_dict, dict):
        resolved_phi_setting = inp_dict.get("phi_setting")
    resolved_phi_setting = str(resolved_phi_setting).strip() if resolved_phi_setting is not None else None
    if resolved_phi_setting == "":
        resolved_phi_setting = None
    return resolved_setting_key, resolved_phi_setting


def _resolve_particle_subtraction_override_layers(
    override_root,
    setting_key=None,
    phi_setting=None,
):
    if not isinstance(override_root, dict) or not setting_key:
        return []
    setting_entry = override_root.get(str(setting_key))
    if not isinstance(setting_entry, dict):
        return []

    layers = []
    default_override = setting_entry.get("default")
    if isinstance(default_override, dict) and default_override:
        layers.append(
            {
                "layer": "default",
                "path": "{}:default".format(setting_key),
                "payload": default_override,
            }
        )

    if phi_setting:
        phi_override = _get_casefold_mapping_entry(setting_entry.get("by_phi"), phi_setting)
        if isinstance(phi_override, dict) and phi_override:
            layers.append(
                {
                    "layer": "by_phi",
                    "path": "{}:by_phi:{}".format(setting_key, phi_setting),
                    "payload": phi_override,
                }
            )

    return layers


def _deep_merge_pion_alignment_config(base, override):
    """Recursively merge dynamic-alignment configuration mappings."""
    merged = deepcopy(base) if isinstance(base, dict) else {}
    if not isinstance(override, dict):
        return merged
    for key, value in override.items():
        key = str(key)
        if isinstance(merged.get(key), dict) and isinstance(value, dict):
            merged[key] = _deep_merge_pion_alignment_config(merged[key], value)
        else:
            merged[key] = deepcopy(value)
    return merged


def get_pion_component_dynamic_alignment_config(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    """Return the resolved, serializable dynamic pion-alignment settings."""
    config = deepcopy(PION_COMPONENT_DYNAMIC_ALIGNMENT)
    if isinstance(inp_dict, dict) and isinstance(inp_dict.get("pion_component_dynamic_alignment"), dict):
        config = _deep_merge_pion_alignment_config(
            config,
            inp_dict.get("pion_component_dynamic_alignment"),
        )

    resolved_setting_key, resolved_phi_setting = _resolve_particle_subtraction_override_context(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    override_layers = _resolve_particle_subtraction_override_layers(
        PION_COMPONENT_DYNAMIC_ALIGNMENT_OVERRIDES,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
    )
    for override_layer in override_layers:
        config = _deep_merge_pion_alignment_config(config, override_layer.get("payload"))

    components = config.get("components") or {}
    for component_name in ("pi_n", "pi_delta", "pi_sidis"):
        component_config = components.get(component_name) or {}
        for field_name in ("global_offset_scan_gev", "fine_bin_offset_scan_gev"):
            scan = component_config.get(field_name) or {}
            for value in scan.values():
                try:
                    float(value)
                except (TypeError, ValueError):
                    raise ValueError(
                        "Dynamic pion alignment {}.{} must contain numeric values".format(
                            component_name, field_name
                        )
                    )
        for value in component_config.get("window_expansion_candidates_gev") or []:
            if float(value) < 0.0:
                raise ValueError(
                    "Dynamic pion alignment expansion candidates for '{}' must be non-negative".format(
                        component_name
                    )
                )

    support_metric = str((config.get("acceptance") or {}).get("data_support_metric") or "positive_integral")
    if support_metric not in {"signed_integral", "absolute_integral", "positive_integral"}:
        raise ValueError(
            "Dynamic pion alignment data_support_metric must be signed_integral, "
            "absolute_integral, or positive_integral"
        )

    config["alignment_schema_version"] = int(PION_COMPONENT_DYNAMIC_ALIGNMENT_SCHEMA_VERSION)
    config["particle_subtraction_setting_key"] = resolved_setting_key
    config["particle_subtraction_phi_setting"] = resolved_phi_setting
    config["particle_subtraction_override_layers"] = [
        layer.get("path") for layer in override_layers
    ]
    return config


def _attach_particle_subtraction_resolution_metadata(
    config,
    setting_key=None,
    phi_setting=None,
    override_layers=None,
):
    if config is None:
        return None
    metadata_ready = deepcopy(config)
    metadata_ready["particle_subtraction_setting_key"] = setting_key
    metadata_ready["particle_subtraction_phi_setting"] = phi_setting
    metadata_ready["particle_subtraction_override_layers"] = list(override_layers or [])
    metadata_ready["particle_subtraction_override_applied"] = bool(override_layers)
    return metadata_ready


def _attach_proton_contamination_cleaning_resolution_metadata(
    config,
    setting_key=None,
    phi_setting=None,
    override_layers=None,
):
    if config is None:
        return None
    metadata_ready = deepcopy(config)
    metadata_ready["proton_contamination_setting_key"] = setting_key
    metadata_ready["proton_contamination_phi_setting"] = phi_setting
    metadata_ready["proton_contamination_override_layers"] = list(override_layers or [])
    metadata_ready["proton_contamination_override_applied"] = bool(override_layers)
    metadata_ready["proton_contamination_strict_mode"] = bool(
        metadata_ready.get("strict_mode", False)
    )
    metadata_ready["proton_contamination_failure_policy"] = str(
        metadata_ready.get("failure_policy", "bypass")
    ).strip().lower()
    return metadata_ready


def get_proton_contamination_cleaning_config(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = _deep_merge_particle_subtraction_config(
        PROTON_CONTAMINATION_CLEANING_DEFAULTS,
        PROTON_CONTAMINATION_CLEANING_RUNTIME_OVERRIDES,
        merge_keys=PROTON_CONTAMINATION_CLEANING_CONFIG_MERGE_KEYS,
    )

    resolved_setting_key, resolved_phi_setting = _resolve_particle_subtraction_override_context(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    override_layers = _resolve_particle_subtraction_override_layers(
        PROTON_CONTAMINATION_CLEANING_CONFIG_OVERRIDES,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
    )
    for override_layer in override_layers:
        layer_payload = override_layer.get("payload")
        if isinstance(layer_payload, dict):
            config = _deep_merge_particle_subtraction_config(
                config,
                layer_payload,
                merge_keys=PROTON_CONTAMINATION_CLEANING_CONFIG_MERGE_KEYS,
            )

    return _attach_proton_contamination_cleaning_resolution_metadata(
        config,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
        override_layers=["runtime_global"] + [layer.get("path") for layer in override_layers],
    )


def get_pion_hgcer_diagnostic_config(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    """Resolve the non-authoritative Part-1 HGCer diagnostic configuration.

    The returned mapping is intentionally separate from production pion and
    proton configuration.  Runtime/setting overrides can change diagnostic
    presentation and support labels only; callers must not consult it for a
    production selection or weight.
    """
    config = deepcopy(PION_HGCER_DIAGNOSTIC_CONFIG)
    resolved_setting_key, resolved_phi_setting = _resolve_particle_subtraction_override_context(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    override_layers = _resolve_particle_subtraction_override_layers(
        PION_HGCER_DIAGNOSTIC_CONFIG_OVERRIDES,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
    )
    for override_layer in override_layers:
        config = _deep_merge_particle_subtraction_config(
            config,
            override_layer.get("payload"),
            merge_keys=PION_HGCER_DIAGNOSTIC_CONFIG_MERGE_KEYS,
        )
    runtime_override = (
        inp_dict.get("pion_hgcer_diagnostic_config")
        if isinstance(inp_dict, dict)
        else None
    )
    config = _deep_merge_particle_subtraction_config(
        config,
        runtime_override,
        merge_keys=PION_HGCER_DIAGNOSTIC_CONFIG_MERGE_KEYS,
    )
    delta_range = config.get("delta_range") or (-10.0, 20.0)
    npe_range = config.get("hgcer_npe_range") or (0.0, 20.0)
    mm_range = config.get("mm_range") or (0.70, 1.50)
    for key, bounds in (("delta_range", delta_range), ("hgcer_npe_range", npe_range), ("mm_range", mm_range)):
        if len(bounds) != 2 or not float(bounds[0]) < float(bounds[1]):
            raise ValueError("Pion HGCer diagnostic {} must be an increasing pair".format(key))
    for key in ("delta_bins", "hgcer_npe_bins", "mm_bins"):
        if int(config.get(key, 0)) <= 0:
            raise ValueError("Pion HGCer diagnostic {} must be positive".format(key))
    emit_cell_pages = str(config.get("emit_cell_pages") or "supported_marginal").strip().lower()
    if emit_cell_pages not in {"none", "supported", "supported_marginal", "all"}:
        raise ValueError("Unsupported pion HGCer diagnostic emit_cell_pages '{}'".format(emit_cell_pages))
    config["emit_cell_pages"] = emit_cell_pages
    boundary = dict(config.get("hgcer_boundary") or {})
    production_threshold = float(config.get("production_hgcer_threshold", 2.0))
    boundary_threshold = float(boundary.get("threshold", production_threshold))
    zoom_min = float(boundary.get("zoom_min", 0.0))
    zoom_max = float(boundary.get("zoom_max", 4.0))
    boundary_band_width = float(boundary.get("boundary_band_width", 0.5))
    if abs(boundary_threshold - production_threshold) > 1.0e-12:
        raise ValueError("Pion HGCer boundary threshold must match production_hgcer_threshold")
    if not zoom_min < zoom_max or not zoom_min <= boundary_threshold <= zoom_max:
        raise ValueError("Pion HGCer boundary zoom must contain its threshold")
    if boundary_band_width <= 0.0:
        raise ValueError("Pion HGCer boundary_band_width must be positive")
    config["hgcer_boundary"] = {
        "threshold": boundary_threshold,
        "zoom_min": zoom_min,
        "zoom_max": zoom_max,
        "boundary_band_width": boundary_band_width,
    }
    readiness_thresholds = dict(config.get("boundary_readiness_thresholds") or {})
    readiness_keys = (
        "ready_absolute_weight",
        "marginal_absolute_weight",
        "ready_effective_entries",
        "marginal_effective_entries",
    )
    for key in readiness_keys:
        if float(readiness_thresholds.get(key, 0.0)) < 0.0:
            raise ValueError("Pion HGCer boundary readiness {} must be non-negative".format(key))
    if (
        float(readiness_thresholds.get("ready_absolute_weight", 0.0))
        < float(readiness_thresholds.get("marginal_absolute_weight", 0.0))
        or float(readiness_thresholds.get("ready_effective_entries", 0.0))
        < float(readiness_thresholds.get("marginal_effective_entries", 0.0))
    ):
        raise ValueError("Pion HGCer ready thresholds must be at least marginal thresholds")
    config["boundary_readiness_thresholds"] = {
        key: float(readiness_thresholds.get(key, 0.0)) for key in readiness_keys
    }
    emit_boundary_cell_pages = str(
        config.get("emit_boundary_cell_pages") or "ready_marginal"
    ).strip().lower()
    if emit_boundary_cell_pages not in {"none", "ready", "ready_marginal", "all"}:
        raise ValueError(
            "Unsupported pion HGCer diagnostic emit_boundary_cell_pages '{}'".format(
                emit_boundary_cell_pages
            )
        )
    config["emit_boundary_cell_pages"] = emit_boundary_cell_pages
    config["pion_hgcer_diagnostic_setting_key"] = resolved_setting_key
    config["pion_hgcer_diagnostic_phi_setting"] = resolved_phi_setting
    config["pion_hgcer_diagnostic_override_layers"] = [
        layer.get("path") for layer in override_layers
    ] + (["runtime"] if isinstance(runtime_override, dict) else [])
    return config


def normalize_hgcer_mask(mask, *, name="HGCer mask"):
    """Return the canonical analysis-stage HGCer mask representation.

    This deliberately accepts only the small comparison language used by the
    analysis contract.  It is not a replay-cut parser.
    """
    candidate = dict(mask or {})
    field = str(candidate.get("field") or "").strip()
    operator = str(candidate.get("operator") or "").strip()
    if field != "P_hgcer_npeSum":
        raise ValueError("{} must select P_hgcer_npeSum".format(name))
    if operator not in {"==", ">", ">=", "<", "<="}:
        raise ValueError("{} has unsupported operator '{}'".format(name, operator))
    try:
        value = float(candidate.get("value"))
    except (TypeError, ValueError) as exc:
        raise ValueError("{} requires a finite numeric value".format(name)) from exc
    if not math.isfinite(value):
        raise ValueError("{} requires a finite numeric value".format(name))
    return {"field": field, "operator": operator, "value": value}


def hgcer_mask_accepts(value, mask):
    """Evaluate a normalized HGCer mask without inferring any tree cut."""
    import math
    try:
        scalar = float(value)
    except (TypeError, ValueError):
        return False
    if not math.isfinite(scalar):
        return False
    normalized = normalize_hgcer_mask(mask)
    threshold = normalized["value"]
    operator = normalized["operator"]
    return {
        "==": scalar == threshold,
        ">": scalar > threshold,
        ">=": scalar >= threshold,
        "<": scalar < threshold,
        "<=": scalar <= threshold,
    }[operator]


def fingerprint_hgcer_pid_contract(contract=None):
    """Return normalized masks plus a stable analysis-stage contract hash."""
    source = PION_HGCER_PID_MASK_CONFIG if contract is None else contract
    required = ("kaon_tree", "pion_tree", "physical_pion_control")
    if not isinstance(source, dict) or set(source) != set(required):
        raise ValueError("HGCer PID contract must contain exactly {}".format(", ".join(required)))
    normalized = {
        key: normalize_hgcer_mask(source[key], name="HGCer PID mask '{}'".format(key))
        for key in required
    }
    # These expected selection semantics are part of the Part-2 safety
    # contract, rather than an interpretation of strings from a ROOT file.
    expected = {
        "kaon_tree": ("==", 0.0),
        "pion_tree": (">", 0.0),
        "physical_pion_control": (">", 2.0),
    }
    for key, (operator, value) in expected.items():
        if normalized[key]["operator"] != operator or normalized[key]["value"] != value:
            raise ValueError("Part-2 {} must be P_hgcer_npeSum {} {}".format(key, operator, value))
    encoded = json.dumps(normalized, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return {
        "masks": normalized,
        "fingerprint": hashlib.sha256(encoded.encode("utf-8")).hexdigest(),
    }


def get_pion_hgcer_transfer_config(inp_dict=None, phi_setting=None, setting_key=None):
    """Resolve the isolated Part-2 response-map configuration."""
    config = deepcopy(PION_HGCER_TRANSFER_CONFIG)
    resolved_setting_key, resolved_phi_setting = _resolve_particle_subtraction_override_context(
        inp_dict=inp_dict, phi_setting=phi_setting, setting_key=setting_key,
    )
    override_layers = _resolve_particle_subtraction_override_layers(
        PION_HGCER_TRANSFER_CONFIG_OVERRIDES,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
    )
    for layer in override_layers:
        config = _deep_merge_particle_subtraction_config(
            config, layer.get("payload"), merge_keys=PION_HGCER_TRANSFER_CONFIG_MERGE_KEYS,
        )
    runtime_override = inp_dict.get("pion_hgcer_transfer_config") if isinstance(inp_dict, dict) else None
    config = _deep_merge_particle_subtraction_config(
        config, runtime_override, merge_keys=PION_HGCER_TRANSFER_CONFIG_MERGE_KEYS,
    )
    lower, upper = [float(value) for value in (config.get("fit_range") or ())]
    if not lower < upper or lower < 0.0:
        raise ValueError("Part-2 HGCer fit_range must be an increasing non-negative pair")
    config["fit_range"] = (lower, upper)
    for key in ("minimum_prompt_pion_records", "toy_count", "profile_points"):
        if int(config.get(key, 0)) <= 0:
            raise ValueError("Part-2 HGCer {} must be positive".format(key))
    for key in (
        "integer_tolerance", "minimum_accepted_toy_fraction", "profile_delta_nll",
        "profile_log_mu_half_range", "covariance_condition_number_max", "pair_correlation_max",
    ):
        if float(config.get(key, 0.0)) <= 0.0:
            raise ValueError("Part-2 HGCer {} must be positive".format(key))
    if float(config["minimum_accepted_toy_fraction"]) > 1.0:
        raise ValueError("Part-2 HGCer minimum_accepted_toy_fraction must not exceed one")
    fallback = dict(config.get("fallback") or {})
    if bool(fallback.get("setting_wide_enabled", False)):
        raise ValueError("Part-2 HGCer setting-wide fallback is deliberately disabled")
    if int(fallback.get("pooled_minimum_prompt_pion_records", 0)) <= 0:
        raise ValueError("Part-2 HGCer pooled minimum prompt-pion records must be positive")
    config["fallback"] = {
        "bracketing_relative_uncertainty": float(fallback.get("bracketing_relative_uncertainty", 0.20)),
        "edge_relative_uncertainty": float(fallback.get("edge_relative_uncertainty", 0.30)),
        "pooled_minimum_prompt_pion_records": int(fallback["pooled_minimum_prompt_pion_records"]),
        "setting_wide_enabled": False,
    }
    family = str(config.get("response_family") or "auto").strip().lower()
    if family != "auto":
        raise ValueError("Part-2 HGCer response_family currently supports only 'auto'")
    config["response_family"] = family
    config["pid_contract"] = fingerprint_hgcer_pid_contract()
    config["pion_hgcer_transfer_setting_key"] = resolved_setting_key
    config["pion_hgcer_transfer_phi_setting"] = resolved_phi_setting
    config["pion_hgcer_transfer_override_layers"] = [
        layer.get("path") for layer in override_layers
    ] + (["runtime"] if isinstance(runtime_override, dict) else [])
    return config



def _resolve_proton_contamination_cleaning_method(value):
    method = str(value or "").strip().lower()
    if not method:
        method = PROTON_CONTAMINATION_CLEANING_METHOD_DISABLED
    if method not in PROTON_CONTAMINATION_CLEANING_METHODS:
        raise ValueError(
            "Unsupported proton-contamination cleaning method '{}'. Allowed values are {}.".format(
                value,
                ", ".join(sorted(PROTON_CONTAMINATION_CLEANING_METHODS)),
            )
        )
    return method


def resolve_proton_contamination_cleaning_enabled(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_proton_contamination_cleaning_config(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    method = _resolve_proton_contamination_cleaning_method(config.get("method"))
    if method == PROTON_CONTAMINATION_CLEANING_METHOD_DISABLED:
        return False
    return bool(config.get("enabled", False))


def resolve_proton_contamination_cleaning_method(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_proton_contamination_cleaning_config(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not bool(config.get("enabled", False)):
        return PROTON_CONTAMINATION_CLEANING_METHOD_DISABLED
    return _resolve_proton_contamination_cleaning_method(config.get("method"))


def resolve_proton_contamination_cleaning_tree_policy(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_proton_contamination_cleaning_config(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    policy = str(config.get("tree_policy") or "explicit_norf_required").strip().lower()
    if policy not in PROTON_CONTAMINATION_CLEANING_TREE_POLICIES:
        raise ValueError(
            "Unsupported proton-contamination tree policy '{}'. Allowed values are {}.".format(
                policy,
                ", ".join(sorted(PROTON_CONTAMINATION_CLEANING_TREE_POLICIES)),
            )
        )
    return policy


def resolve_proton_contamination_cleaning_rf_policy(
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_proton_contamination_cleaning_config(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    policy = str(config.get("rf_policy") or "epsset_default_after_cleaning").strip().lower()
    if policy not in PROTON_CONTAMINATION_CLEANING_RF_POLICIES:
        raise ValueError(
            "Unsupported proton-contamination RF policy '{}'. Allowed values are {}.".format(
                policy,
                ", ".join(sorted(PROTON_CONTAMINATION_CLEANING_RF_POLICIES)),
            )
        )
    return policy


def get_particle_subtraction_window_config(
    particle_type,
    subtracted_particle,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    particle_key = str(particle_type or "").strip().lower()
    subtracted_key = str(subtracted_particle or "").strip().lower()
    particle_config = PARTICLE_SUBTRACTION_WINDOW_CONFIG.get(particle_key, {})
    config = deepcopy(particle_config.get(subtracted_key)) if subtracted_key in particle_config else None

    resolved_setting_key, resolved_phi_setting = _resolve_particle_subtraction_override_context(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    override_layers = _resolve_particle_subtraction_override_layers(
        PARTICLE_SUBTRACTION_WINDOW_CONFIG_OVERRIDES,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
    )

    for override_layer in override_layers:
        layer_payload = override_layer.get("payload")
        particle_override = _get_casefold_mapping_entry(layer_payload, particle_key)
        config_override = _get_casefold_mapping_entry(particle_override, subtracted_key)
        if isinstance(config_override, dict):
            config = _deep_merge_particle_subtraction_config(config, config_override)

    if config is None:
        return None
    return _attach_particle_subtraction_resolution_metadata(
        config,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
        override_layers=[layer.get("path") for layer in override_layers],
    )


def resolve_particle_subtraction_windows(
    particle_type,
    subtracted_particle,
    mm_offset_data=0.0,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_window_config(
        particle_type,
        subtracted_particle,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    offset = float(mm_offset_data) if bool(config.get("apply_mm_offset_data", False)) else 0.0
    enabled_windows = config.get("enabled_windows") or {}
    resolved = {}
    for window_name, bounds in (config.get("windows") or {}).items():
        if not bool(enabled_windows.get(window_name, True)):
            continue
        if len(bounds) != 2:
            raise ValueError(
                "Particle subtraction window '{}' for {} -> {} must contain exactly two bounds".format(
                    window_name,
                    particle_type,
                    subtracted_particle,
                )
            )
        low_edge, high_edge = bounds
        resolved[str(window_name)] = (float(low_edge) + offset, float(high_edge) + offset)
    return resolved


def get_particle_subtraction_component_fit_window_config(
    fit_target,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    fit_target_key = str(fit_target or "").strip()
    config = (
        deepcopy(PARTICLE_SUBTRACTION_COMPONENT_FIT_WINDOW_CONFIG.get(fit_target_key))
        if fit_target_key in PARTICLE_SUBTRACTION_COMPONENT_FIT_WINDOW_CONFIG
        else None
    )

    resolved_setting_key, resolved_phi_setting = _resolve_particle_subtraction_override_context(
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    override_layers = _resolve_particle_subtraction_override_layers(
        PARTICLE_SUBTRACTION_COMPONENT_FIT_WINDOW_CONFIG_OVERRIDES,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
    )

    for override_layer in override_layers:
        config_override = _get_casefold_mapping_entry(
            override_layer.get("payload"),
            fit_target_key,
        )
        if isinstance(config_override, dict):
            config = _deep_merge_particle_subtraction_config(config, config_override)

    if config is None:
        return None
    return _attach_particle_subtraction_resolution_metadata(
        config,
        setting_key=resolved_setting_key,
        phi_setting=resolved_phi_setting,
        override_layers=[layer.get("path") for layer in override_layers],
    )


def _is_particle_subtraction_numeric_pair(bounds):
    if not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
        return False
    try:
        float(bounds[0])
        float(bounds[1])
    except (TypeError, ValueError):
        return False
    return True


def _resolve_particle_subtraction_window_collection(bounds, offset, context):
    if bounds is None:
        return []

    if _is_particle_subtraction_numeric_pair(bounds):
        return [(float(bounds[0]) + offset, float(bounds[1]) + offset)]

    resolved = []
    if not isinstance(bounds, (list, tuple)):
        raise ValueError("{} must contain one window pair or an iterable of window pairs".format(context))

    for window_bounds in bounds:
        if not _is_particle_subtraction_numeric_pair(window_bounds):
            raise ValueError(
                "{} must contain only window pairs of the form (min, max)".format(context)
            )
        resolved.append(
            (float(window_bounds[0]) + offset, float(window_bounds[1]) + offset)
        )
    return resolved


def resolve_particle_subtraction_component_fit_windows(
    fit_target,
    mm_offset_data=0.0,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    offset = float(mm_offset_data) if bool(config.get("apply_mm_offset_data", False)) else 0.0
    enabled_windows = config.get("enabled_windows") or {}
    resolved = {}
    for window_name, bounds in (config.get("windows") or {}).items():
        if not bool(enabled_windows.get(window_name, True)):
            continue
        resolved[str(window_name)] = _resolve_particle_subtraction_window_collection(
            bounds,
            offset,
            "Particle subtraction component-fit window '{}' for '{}'".format(
                window_name,
                fit_target,
            ),
        )
    return resolved


def resolve_particle_subtraction_component_fit_excluded_windows(
    fit_target,
    mm_offset_data=0.0,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return []

    offset = float(mm_offset_data) if bool(config.get("apply_mm_offset_data", False)) else 0.0
    enabled_windows = config.get("enabled_excluded_windows") or {}
    resolved = []
    for window_name, bounds in (config.get("excluded_windows") or {}).items():
        if not bool(enabled_windows.get(window_name, True)):
            continue
        resolved.extend(
            _resolve_particle_subtraction_window_collection(
                bounds,
                offset,
                "Particle subtraction component-fit excluded window '{}' for '{}'".format(
                    window_name,
                    fit_target,
                ),
            )
        )
    return resolved


def resolve_particle_subtraction_component_stage_amplitude_windows(
    fit_target,
    mm_offset_data=0.0,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    offset = float(mm_offset_data) if bool(config.get("apply_mm_offset_data", False)) else 0.0
    resolved = {}
    for component_name, bounds in (config.get("stage_amplitude_windows") or {}).items():
        resolved[str(component_name)] = _resolve_particle_subtraction_window_collection(
            bounds,
            offset,
            "Particle subtraction component stage-amplitude window '{}' for '{}'".format(
                component_name,
                fit_target,
            ),
        )
    return resolved


def resolve_particle_subtraction_component_stage_amplitude_modes(
    fit_target,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    resolved = {}
    for component_name, mode_name in (config.get("stage_amplitude_modes") or {}).items():
        normalized_mode = str(mode_name or "").strip().lower() or "least_squares"
        if normalized_mode not in ("least_squares", "window_integral"):
            raise ValueError(
                "Particle subtraction component stage-amplitude mode '{}' for '{}' must be 'least_squares' or 'window_integral'".format(
                    component_name,
                    fit_target,
                )
            )
        resolved[str(component_name)] = normalized_mode
    return resolved


def resolve_particle_subtraction_component_prior_scales(
    fit_target,
    component_names=None,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    configured_scales = config.get("prior_scales") or {}
    requested_names = [str(name) for name in (component_names or []) if str(name)]
    if not requested_names:
        requested_names = list(configured_scales.keys()) or ["pi_n", "pi_delta", "pi_sidis"]

    resolved = {}
    for component_name in requested_names:
        if component_name in configured_scales:
            scale_value = configured_scales.get(component_name, 1.0)
        else:
            legacy_key = PARTICLE_SUBTRACTION_COMPONENT_PRIOR_SCALE_LEGACY_KEYS.get(component_name)
            scale_value = config.get(legacy_key, 1.0) if legacy_key else 1.0
        scale_value = float(scale_value)
        if scale_value != scale_value or scale_value < 0.0:
            raise ValueError(
                "Particle subtraction prior scale '{}' for '{}' must be finite and non-negative".format(
                    component_name,
                    fit_target,
                )
            )
        resolved[component_name] = scale_value
    return resolved


def resolve_particle_subtraction_component_fit_mode(
    fit_target,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_JOINT

    explicit_mode = str(config.get("pion_component_fit_mode") or "").strip().lower()
    if explicit_mode:
        if explicit_mode not in PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_VALUES:
            raise ValueError(
                "Particle subtraction fit mode '{}' for '{}' must be one of {}".format(
                    explicit_mode,
                    fit_target,
                    sorted(PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_VALUES),
                )
            )
        return explicit_mode

    if "joint_refinement_enabled" in config:
        return (
            PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_JOINT
            if bool(config.get("joint_refinement_enabled"))
            else PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_ONLY
        )

    return PARTICLE_SUBTRACTION_COMPONENT_FIT_MODE_STAGED_PLUS_JOINT


def resolve_particle_subtraction_component_postfit_scales(
    fit_target,
    component_names=None,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    configured_scales = config.get("postfit_component_scales") or {}
    requested_names = [str(name) for name in (component_names or []) if str(name)]
    if not requested_names:
        requested_names = ["pi_n", "pi_delta", "pi_sidis"]
        for component_name in configured_scales.keys():
            component_name = str(component_name)
            if component_name not in requested_names:
                requested_names.append(component_name)

    resolved = {}
    for component_name in requested_names:
        scale_value = float(configured_scales.get(component_name, 1.0))
        if scale_value != scale_value or scale_value < 0.0:
            raise ValueError(
                "Particle subtraction post-fit scale '{}' for '{}' must be finite and non-negative".format(
                    component_name,
                    fit_target,
                )
            )
        resolved[component_name] = scale_value
    return resolved


def resolve_particle_subtraction_component_postrefine_scales(
    fit_target,
    component_names=None,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {}

    configured_scales = config.get("postrefine_component_scales") or {}
    requested_names = [str(name) for name in (component_names or []) if str(name)]
    if not requested_names:
        requested_names = ["pi_n", "pi_delta", "pi_sidis"]
        for component_name in configured_scales.keys():
            component_name = str(component_name)
            if component_name not in requested_names:
                requested_names.append(component_name)

    resolved = {}
    for component_name in requested_names:
        scale_value = float(configured_scales.get(component_name, 1.0))
        if scale_value != scale_value or scale_value < 0.0:
            raise ValueError(
                "Particle subtraction post-refine scale '{}' for '{}' must be finite and non-negative".format(
                    component_name,
                    fit_target,
                )
            )
        resolved[component_name] = scale_value
    return resolved


def resolve_particle_subtraction_component_residual_shift_settings(
    fit_target,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return {
            "enabled": False,
            "mode": "fixed",
            "components": [],
            "values": {},
            "scan_grid": {},
            "bounds": {},
            "units": "GeV",
            "selection_metric": "chi2_data",
            "lost_integral_warn_fraction": 0.01,
        }

    enabled = bool(config.get("residual_component_shifts_enabled", False))
    mode = str(config.get("residual_component_shift_mode") or "fixed").strip().lower() or "fixed"
    if mode not in PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFT_MODES:
        raise ValueError(
            "Particle subtraction residual shift mode '{}' for '{}' must be one of {}".format(
                mode,
                fit_target,
                sorted(PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFT_MODES),
            )
        )

    selection_metric = str(
        config.get("residual_component_shift_selection_metric") or "chi2_data"
    ).strip().lower() or "chi2_data"
    if selection_metric not in PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFT_SELECTION_METRICS:
        raise ValueError(
            "Particle subtraction residual shift selection metric '{}' for '{}' must be one of {}".format(
                selection_metric,
                fit_target,
                sorted(PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFT_SELECTION_METRICS),
            )
        )

    configured_components = config.get("residual_component_shift_components")
    if configured_components is None:
        configured_components = []
        for mapping_name in (
            "residual_component_shift_values",
            "residual_component_shift_scan_grid",
            "residual_component_shift_bounds",
        ):
            for component_name in (config.get(mapping_name) or {}).keys():
                component_name = str(component_name)
                if component_name not in configured_components:
                    configured_components.append(component_name)
    components = [str(component_name) for component_name in configured_components if str(component_name)]

    invalid_components = [
        component_name
        for component_name in components
        if component_name not in PARTICLE_SUBTRACTION_COMPONENT_RESIDUAL_SHIFTABLE_NAMES
    ]
    if invalid_components:
        raise ValueError(
            "Particle subtraction residual shift components for '{}' contain unsupported names: {}".format(
                fit_target,
                ", ".join(sorted(invalid_components)),
            )
        )

    configured_values = config.get("residual_component_shift_values") or {}
    configured_scan_grid = config.get("residual_component_shift_scan_grid") or {}
    configured_bounds = config.get("residual_component_shift_bounds") or {}

    values = {}
    bounds = {}
    scan_grid = {}
    for component_name in components:
        shift_value = float(configured_values.get(component_name, 0.0) or 0.0)
        if shift_value != shift_value:
            raise ValueError(
                "Particle subtraction residual shift value '{}' for '{}' must be finite".format(
                    component_name,
                    fit_target,
                )
            )
        values[component_name] = shift_value

        raw_bounds = configured_bounds.get(component_name)
        if raw_bounds is None:
            bounds[component_name] = None
        else:
            if not _is_particle_subtraction_numeric_pair(raw_bounds):
                raise ValueError(
                    "Particle subtraction residual shift bounds '{}' for '{}' must be numeric pairs".format(
                        component_name,
                        fit_target,
                    )
                )
            bound_min = float(raw_bounds[0])
            bound_max = float(raw_bounds[1])
            if bound_min > bound_max:
                raise ValueError(
                    "Particle subtraction residual shift bounds '{}' for '{}' must satisfy min <= max".format(
                        component_name,
                        fit_target,
                    )
                )
            bounds[component_name] = (bound_min, bound_max)
            if shift_value < bound_min or shift_value > bound_max:
                raise ValueError(
                    "Particle subtraction residual shift value '{}' for '{}' must lie within configured bounds".format(
                        component_name,
                        fit_target,
                    )
                )

        raw_grid = configured_scan_grid.get(component_name)
        if raw_grid is None:
            scan_grid[component_name] = [shift_value]
        else:
            if not isinstance(raw_grid, (list, tuple)):
                raise ValueError(
                    "Particle subtraction residual shift grid '{}' for '{}' must be a list/tuple of numeric values".format(
                        component_name,
                        fit_target,
                    )
                )
            resolved_grid = []
            for grid_value in raw_grid:
                grid_value = float(grid_value)
                if grid_value != grid_value:
                    raise ValueError(
                        "Particle subtraction residual shift grid '{}' for '{}' must contain only finite values".format(
                            component_name,
                            fit_target,
                        )
                    )
                resolved_grid.append(grid_value)
            resolved_grid = sorted(set(resolved_grid))
            if not resolved_grid:
                raise ValueError(
                    "Particle subtraction residual shift grid '{}' for '{}' must not be empty".format(
                        component_name,
                        fit_target,
                    )
                )
            if bounds.get(component_name) is not None:
                bound_min, bound_max = bounds[component_name]
                if any(grid_value < bound_min or grid_value > bound_max for grid_value in resolved_grid):
                    raise ValueError(
                        "Particle subtraction residual shift grid '{}' for '{}' must lie within configured bounds".format(
                            component_name,
                            fit_target,
                        )
                    )
            scan_grid[component_name] = resolved_grid

    lost_integral_warn_fraction = float(
        config.get("residual_shift_lost_integral_warn_fraction", 0.01) or 0.0
    )
    if lost_integral_warn_fraction != lost_integral_warn_fraction or lost_integral_warn_fraction < 0.0:
        raise ValueError(
            "Particle subtraction residual shift lost-integral warning fraction for '{}' must be finite and non-negative".format(
                fit_target,
            )
        )

    return {
        "enabled": enabled,
        "mode": mode,
        "components": components,
        "values": values,
        "scan_grid": scan_grid,
        "bounds": bounds,
        "units": str(config.get("residual_component_shift_units") or "GeV"),
        "selection_metric": selection_metric,
        "lost_integral_warn_fraction": lost_integral_warn_fraction,
    }


def resolve_particle_subtraction_component_cleanup_validation_mm_max(
    fit_target,
    mm_offset_data=0.0,
    inp_dict=None,
    phi_setting=None,
    setting_key=None,
):
    config = get_particle_subtraction_component_fit_window_config(
        fit_target,
        inp_dict=inp_dict,
        phi_setting=phi_setting,
        setting_key=setting_key,
    )
    if not config:
        return None

    cleanup_mm_max = config.get("cleanup_validation_mm_max")
    if cleanup_mm_max is None:
        return None
    cleanup_mm_max = float(cleanup_mm_max)
    if cleanup_mm_max != cleanup_mm_max:
        raise ValueError(
            "Particle subtraction cleanup_validation_mm_max for '{}' must be finite when configured".format(
                fit_target,
            )
        )
    if bool(config.get("apply_mm_offset_data", False)):
        cleanup_mm_max += float(mm_offset_data)
    return cleanup_mm_max


def build_bin_count_candidates(requested_t_bins, requested_phi_bins):
    candidates = []
    seen = set()
    for t_offset in NUM_T_BIN_SEARCH_OFFSETS:
        for phi_offset in NUM_PHI_BIN_SEARCH_OFFSETS:
            t_bins = max(MIN_T_BINS, int(requested_t_bins) + int(t_offset))
            phi_bins = max(MIN_PHI_BINS, int(requested_phi_bins) + int(phi_offset))
            key = (t_bins, phi_bins)
            if key not in seen:
                seen.add(key)
                candidates.append(key)
    return candidates


def _build_scale_coarse_candidates(default_value, coarse_min, coarse_max, coarse_step):
    values = []
    candidate = coarse_min
    while candidate <= coarse_max + 1e-12:
        values.append(_round_scale(candidate))
        candidate += coarse_step
    if _round_scale(default_value) not in values:
        values.append(_round_scale(default_value))
    return sorted(set(values))


def _build_scale_refined_candidates(best_value, coarse_min, coarse_max, refine_window, refine_step):
    lo = max(coarse_min, float(best_value) - refine_window)
    hi = min(coarse_max, float(best_value) + refine_window)
    values = []
    candidate = lo
    while candidate <= hi + 1e-12:
        values.append(_round_scale(candidate))
        candidate += refine_step
    values.append(_round_scale(best_value))
    return sorted(set(values))


def get_bg_scale1_coarse_candidates():
    return _build_scale_coarse_candidates(
        BG_STAT_SCALE1,
        BG_STAT_SCALE1_COARSE_MIN,
        BG_STAT_SCALE1_COARSE_MAX,
        BG_STAT_SCALE1_COARSE_STEP,
    )


def get_bg_scale1_refined_candidates(best_value):
    return _build_scale_refined_candidates(
        best_value,
        BG_STAT_SCALE1_COARSE_MIN,
        BG_STAT_SCALE1_COARSE_MAX,
        BG_STAT_SCALE1_REFINE_WINDOW,
        BG_STAT_SCALE1_REFINE_STEP,
    )


def get_bg_scale_coarse_candidates():
    return _build_scale_coarse_candidates(
        BG_STAT_SCALE2,
        BG_STAT_SCALE2_COARSE_MIN,
        BG_STAT_SCALE2_COARSE_MAX,
        BG_STAT_SCALE2_COARSE_STEP,
    )


def get_bg_scale_refined_candidates(best_value):
    return _build_scale_refined_candidates(
        best_value,
        BG_STAT_SCALE2_COARSE_MIN,
        BG_STAT_SCALE2_COARSE_MAX,
        BG_STAT_SCALE2_REFINE_WINDOW,
        BG_STAT_SCALE2_REFINE_STEP,
    )
