#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2024-12-02 06:05:13 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#
import numpy as np
import sys, os, math

from data_coordinates import (
    analysis_event_coordinates,
    validate_kaon_data_coordinate_contract,
)

BINNING_PATH = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", "binning"))
if BINNING_PATH not in sys.path:
    sys.path.append(BINNING_PATH)

from theta_cm import calculate_tmin

###############################################################################################################################################
# Establish global variables so that they're not called each iteration of loop

# First, define empty variables
W = ""
Q2 = ""
EPSSET = ""
POL = ""
ParticleType = ""
tmin = ""
tmax = ""
cut_poly = []
c0_dict = {}
cut_poly_xmin = None
cut_poly_xmax = None
cut_poly_ymin = None
cut_poly_ymax = None
c0_value = 0.0
ACTIVE_PHI_SETTING = ""
SHIFT_MODE = "raw"
MM_SHIFT_SUMMARY = {}
T_SHIFT_SUMMARY = {}
KAON_DATA_COORDINATE_SUMMARY = {}
KAON_DATA_COORDINATE = None
#TMIN_RESOLUTION_THRESHOLD = 0.0
#TMIN_RESOLUTION_THRESHOLD = -1e-3 # 1 MeV^2, adjust as needed based on resolution studies
TMIN_RESOLUTION_THRESHOLD = 1e-5


def _sort_ccw_points(points):
    pts = [(float(p[0]), float(p[1])) for p in points]
    if len(pts) < 3:
        return pts
    cx = sum(p[0] for p in pts) / float(len(pts))
    cy = sum(p[1] for p in pts) / float(len(pts))
    pts = sorted(pts, key=lambda p: math.atan2(p[1] - cy, p[0] - cx))
    return pts


def _point_in_convex_poly(x, y, poly, eps=1e-12):
    if poly is None or len(poly) < 3:
        return False
    px, py = float(x), float(y)
    if (
        cut_poly_xmin is not None
        and (px < cut_poly_xmin or px > cut_poly_xmax or py < cut_poly_ymin or py > cut_poly_ymax)
    ):
        return False
    for i in range(len(poly)):
        a = poly[i]
        b = poly[(i + 1) % len(poly)]
        if ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0])) < -eps:
            return False
    return True

# Then, set global variables which is called with arguments
def set_shift_context(
    phi_setting=None,
    shift_mode=None,
    mm_shift_summary=None,
    t_shift_summary=None,
    kaon_data_coordinate=None,
    kaon_data_coordinate_summary=None,
):

    global ACTIVE_PHI_SETTING, SHIFT_MODE, MM_SHIFT_SUMMARY, T_SHIFT_SUMMARY
    global KAON_DATA_COORDINATE_SUMMARY, KAON_DATA_COORDINATE

    if phi_setting is not None:
        ACTIVE_PHI_SETTING = phi_setting
    if shift_mode is not None:
        SHIFT_MODE = shift_mode
    if mm_shift_summary is not None:
        MM_SHIFT_SUMMARY = mm_shift_summary
    if t_shift_summary is not None:
        T_SHIFT_SUMMARY = t_shift_summary
    if kaon_data_coordinate_summary is not None:
        KAON_DATA_COORDINATE_SUMMARY = kaon_data_coordinate_summary
    if kaon_data_coordinate is not None:
        KAON_DATA_COORDINATE = validate_kaon_data_coordinate_contract(
            kaon_data_coordinate, phi_setting=ACTIVE_PHI_SETTING or None
        )
    elif ACTIVE_PHI_SETTING:
        candidate = (KAON_DATA_COORDINATE_SUMMARY or {}).get(ACTIVE_PHI_SETTING)
        KAON_DATA_COORDINATE = (
            validate_kaon_data_coordinate_contract(
                candidate, phi_setting=ACTIVE_PHI_SETTING
            )
            if candidate is not None
            else None
        )


def get_shift_mode():
    # Existing consumers use this as an offset-application guard.  A resolved
    # kaon coordinate contract is already shifted even when old callers pass
    # ``shift_mode='raw'`` for compatibility.
    return "shifted" if KAON_DATA_COORDINATE is not None else SHIFT_MODE


def get_kaon_data_coordinate(*, required=False):
    if KAON_DATA_COORDINATE is None and required:
        raise RuntimeError(
            "kaon_data_coordinate_contract_required_for_phi:{}".format(
                ACTIVE_PHI_SETTING or "unknown"
            )
        )
    return KAON_DATA_COORDINATE


def _get_active_shift(summary_dict):
    coordinate = get_kaon_data_coordinate()
    if coordinate is not None:
        key = "mm_shift" if summary_dict is MM_SHIFT_SUMMARY else "t_shift"
        return float(coordinate[key])
    if SHIFT_MODE != "shifted":
        return 0.0
    if not ACTIVE_PHI_SETTING:
        return 0.0

    shift_info = summary_dict.get(ACTIVE_PHI_SETTING, {})
    try:
        return float(shift_info.get("shift", 0.0))
    except (TypeError, ValueError, AttributeError):
        return 0.0


def get_active_mm_shift():
    return _get_active_shift(MM_SHIFT_SUMMARY)


def get_active_t_shift():
    return _get_active_shift(T_SHIFT_SUMMARY)


def get_effective_mm_offset(mm_offset=0.0):
    if get_kaon_data_coordinate() is not None or SHIFT_MODE == "shifted":
        return 0.0
    return mm_offset


def _format_setting_token(value):
    return str(value).strip().replace(".", "p")


def _format_epsset_key(epsset):
    eps_key = str(epsset).strip().lower()
    if not eps_key:
        return ""
    if not eps_key.endswith("e"):
        eps_key = "{}e".format(eps_key)
    return eps_key


def _build_c0_dict(particle_type):

    c0_map = {}

    # Adjusted HMS delta to fix hsxfp correlation
    # See Dave Gaskell's slides for more info: https://redmine.jlab.org/attachments/2316
    # Note: these momenta are from Dave's slides and may not reflect what is used here
    h_momentum_list = [0.889, 0.968, 2.185, 2.328, 3.266, 4.2, 4.712, 5.292, 6.59]
    c0_list = [-1.0, -2.0, -2.0, -2.0, -3.0, -5.0, -6.0, -6.0, -3.0]

    if particle_type == "kaon":
        for c0, p in zip(c0_list, h_momentum_list):
            if p == 0.889:
                c0_map["Q2p1W2p95_lowe"] = c0 # Proper value 0.888
            elif p == 0.968:
                c0_map["Q0p5W2p40_lowe"] = c0
                c0_map["Q3p0W3p14_lowe"] = c0 # Proper value 1.821
                c0_map["Q5p5W3p02_lowe"] = c0 # Proper value 0.962
            elif p == 2.185:
                c0_map["Q0p5W2p40_highe"] = c0 # Proper value 2.066
                c0_map["Q3p0W2p32_lowe"] = c0
            elif p == 2.328:
                c0_map["Q4p4W2p74_lowe"] = c0
            elif p == 3.266:
                c0_map["Q5p5W3p02_highe"] = c0
            elif p == 4.2:
                c0_map["Q3p0W3p14_highe"] = c0 # Proper value 4.204
            elif p == 4.712:
                c0_map["Q4p4W2p74_highe"] = c0
            elif p == 5.292:
                c0_map["Q2p1W2p95_highe"] = c0
            elif p == 6.59:
                c0_map["Q3p0W2p32_highe"] = c0
    else:
        c0_map["Q0p4W2p20_lowe"] = 0.0
        c0_map["Q0p4W2p20_highe"] = 0.0

    return c0_map


def get_acceptance_c0_value(q2, w, epsset, particle_type):
    setting_key = "Q{}W{}_{}".format(
        _format_setting_token(q2),
        _format_setting_token(w),
        _format_epsset_key(epsset),
    )
    return _build_c0_dict(particle_type).get(setting_key, 0.0)


def evaluate_data_acceptance(evt, c0=0.0):
    adj_hsdelta = evt.hsdelta + c0 * evt.hsxpfp

    if evt.P_hod_goodstarttime != 1 or evt.P_dc_InsideDipoleExit != 1:
        return False, adj_hsdelta
    if evt.ssdelta < -10.0 or evt.ssdelta > 20.0 or evt.ssxptar < -0.06 or evt.ssxptar > 0.06 or evt.ssyptar < -0.04 or evt.ssyptar > 0.04:
        return False, adj_hsdelta

    if evt.H_hod_goodstarttime != 1 or evt.H_dc_InsideDipoleExit != 1:
        return False, adj_hsdelta
    if adj_hsdelta < -8.0 or adj_hsdelta > 8.0 or evt.hsxptar < -0.08 or evt.hsxptar > 0.08 or evt.hsyptar < -0.045 or evt.hsyptar > 0.045:
        return False, adj_hsdelta

    return True, adj_hsdelta


def set_val(inpDict):
    
    global W, Q2, EPSSET, POL, ParticleType
    global tmin, tmax
    global cut_poly
    global cut_poly_xmin, cut_poly_xmax, cut_poly_ymin, cut_poly_ymax
    global c0_value
    
    W = inpDict["W"] 
    Q2 = inpDict["Q2"] 
    EPSSET = inpDict["EPSSET"]
    POL = inpDict["POL"]
    ParticleType = inpDict["ParticleType"]

    tmin = float(inpDict["tmin"] )
    tmax = float(inpDict["tmax"] )

    if inpDict.get("cut_mode") != "poly":
        print("ERROR: Invalid cut_mode. Expected 'poly'.")
        sys.exit(2)

    points = inpDict.get("poly_points", [])
    if len(points) < 3:
        print("ERROR: Invalid polygon cut. Expected at least 3 vertices.")
        sys.exit(2)
    cut_poly = _sort_ccw_points(points)
    cut_poly_xmin = min(p[0] for p in cut_poly)
    cut_poly_xmax = max(p[0] for p in cut_poly)
    cut_poly_ymin = min(p[1] for p in cut_poly)
    cut_poly_ymax = max(p[1] for p in cut_poly)
    
    ##############
    # HARD CODED #
    ##############

    global c0_dict
    
    c0_dict = _build_c0_dict(ParticleType)
    c0_value = get_acceptance_c0_value(Q2, W, EPSSET, ParticleType)
    from background_config import resolve_joint_d_selection, joint_d_colleague_configuration
    selection=resolve_joint_d_selection(inpDict)
    if selection["estimator"]=="joint_d" and selection["profile"]=="colleague_q4p4":
        analysis=joint_d_colleague_configuration(inpDict,inpDict["phi_setting"])["scientific_configuration"]["analysis"]
        c0_value=float(analysis["hms_sat_factor"])


    set_shift_context(
        phi_setting=inpDict.get("phi_setting"),
        shift_mode=inpDict.get("shift_mode"),
        mm_shift_summary=inpDict.get("mm_shift_summary", {}),
        t_shift_summary=inpDict.get("t_shift_summary", {}),
        kaon_data_coordinate_summary=inpDict.get("kaon_data_coordinate_summary", {}),
    )
            
    ##############
    ##############        
    ##############
    
###############################################################################################################################################

def _compute_base_data_cut_state(evt):
    passes_acceptance, adj_hsdelta = evaluate_data_acceptance(evt, c0_value)
    if not passes_acceptance:
        return False, adj_hsdelta

    return _point_in_convex_poly(evt.Q2, evt.W, cut_poly), adj_hsdelta


def _in_window(value, lower, upper):
    return (lower <= value) and (value < upper)


def _passes_tmin_resolution(minus_t, w, q2):
    minus_tmin = calculate_tmin(ParticleType, POL, float(w), float(q2))
    if not (math.isfinite(minus_t) and math.isfinite(minus_tmin)):
        return False
    return (minus_t - minus_tmin) > TMIN_RESOLUTION_THRESHOLD


def get_shifted_mm(evt, mm_offset=0.0):
    coordinate = get_kaon_data_coordinate()
    if coordinate is not None:
        return analysis_event_coordinates(evt, coordinate)["analysis_mm"]
    return evt.MM + get_effective_mm_offset(mm_offset) + get_active_mm_shift()


def _compute_data_cut_state(evt, mm_min=0.7, mm_max=1.5, mm_offset=0.0):
    base_cuts, adj_hsdelta = _compute_base_data_cut_state(evt)
    if not base_cuts:
        return False, False, adj_hsdelta

    adj_t = get_shifted_t(evt)
    adj_mm = get_shifted_mm(evt, mm_offset=mm_offset)
    t_in_range = _in_window(adj_t, tmin, tmax)
    tmin_resolved = _passes_tmin_resolution(adj_t, evt.W, evt.Q2)
    mm_in_range = _in_window(adj_mm, mm_min, mm_max)
    return base_cuts and t_in_range and tmin_resolved and mm_in_range, base_cuts and t_in_range and tmin_resolved, adj_hsdelta


def evaluate_data_event(evt, mm_min=0.7, mm_max=1.5, mm_offset=0.0):
    return _compute_data_cut_state(evt, mm_min, mm_max, mm_offset)


def evaluate_pre_particle_subtraction_event(
    evt,
    mm_min=0.7,
    mm_max=1.5,
    mm_offset=0.0,
    hole_contains=None,
):
    """Return the common non-particle-subtraction event state.

    The canonical-bin prepass, proton-cleaning source preparation, and the
    downstream data loops all need the same shifted kinematics and the same
    no-missing-mass-window selection.  Keeping that state here prevents a
    second implementation from drifting from ``evaluate_data_event``.
    """
    allcuts_base, nommcuts_base, adj_hsdelta = evaluate_data_event(
        evt, mm_min, mm_max, mm_offset
    )
    hole_rejected = (
        bool(hole_contains(evt.P_hgcer_xAtCer, evt.P_hgcer_yAtCer))
        if hole_contains is not None
        else False
    )
    return {
        "allcuts": bool(allcuts_base and not hole_rejected),
        "nommcuts": bool(nommcuts_base and not hole_rejected),
        "noholecuts": bool(allcuts_base),
        "hole_rejected": bool(hole_rejected),
        "adj_hsdelta": float(adj_hsdelta),
        "adj_mm": float(get_shifted_mm(evt, mm_offset=mm_offset)),
        "adj_t": float(get_shifted_t(evt)),
    }


def evaluate_data_cut_bools(evt, mm_min=0.7, mm_max=1.5, mm_offset=0.0):
    allcuts, subcuts, _ = _compute_data_cut_state(evt, mm_min, mm_max, mm_offset)
    return allcuts, subcuts


def apply_data_cuts(evt, mm_min=0.7, mm_max=1.5, mm_offset=0.0):
    return _compute_data_cut_state(evt, mm_min, mm_max, mm_offset)[0]

###############################################################################################################################################

def get_shifted_t(evt):
    coordinate = get_kaon_data_coordinate()
    if coordinate is not None:
        return analysis_event_coordinates(evt, coordinate)["analysis_t"]
    return -evt.MandelT + get_active_t_shift()

# Subtraction cuts
def apply_data_sub_cuts(evt, mm_min=0.7, mm_max=1.5, mm_offset=0.0):
    return _compute_data_cut_state(evt, mm_min, mm_max, mm_offset)[1]

################################################################################################################################################

def _compute_simc_cut_state(evt, mm_min=0.7, mm_max=1.5):

    ##############
    # HARD CODED #
    ##############

    adj_missmass = evt.missmass

    ##############
    ##############        
    ##############        
    
    # Define the acceptance cuts  
    SHMS_Acceptance = (evt.ssdelta>=-10.0) & (evt.ssdelta<=20.0) & (evt.ssxptar>=-0.06) & (evt.ssxptar<=0.06) & (evt.ssyptar>=-0.04) & (evt.ssyptar<=0.04)
    HMS_Acceptance = (evt.hsdelta>=-8.0) & (evt.hsdelta<=8.0) & (evt.hsxptar>=-0.08) & (evt.hsxptar<=0.08) & (evt.hsyptar>=-0.045) & (evt.hsyptar<=0.045)

    Diamond = _point_in_convex_poly(evt.Q2, evt.W, cut_poly)

    minus_t = -evt.t
    t_in_range = _in_window(minus_t, tmin, tmax)
    tmin_resolved = _passes_tmin_resolution(minus_t, evt.W, evt.Q2)
    mm_in_range = _in_window(adj_missmass, mm_min, mm_max)
    base_cuts = HMS_Acceptance and SHMS_Acceptance and Diamond and t_in_range and tmin_resolved
    return base_cuts and mm_in_range, base_cuts


def apply_simc_cuts(evt, mm_min=0.7, mm_max=1.5):
    return _compute_simc_cut_state(evt, mm_min, mm_max)[0]


def apply_simc_sub_cuts(evt, mm_min=0.7, mm_max=1.5):
    return _compute_simc_cut_state(evt, mm_min, mm_max)[1]


class SelectedSkimEntries:
    """Read-only entry selection over one ordinary skim chain."""

    def __init__(self, tree, original_entries, label):
        self.tree = tree
        self.original_entries = tuple(original_entries)
        self.label = label

    def GetEntries(self):
        return len(self.original_entries)

    def GetName(self):
        return str(self.tree.GetName()) if self.tree is not None else self.label

    def GetBranch(self, name):
        return self.tree.GetBranch(name) if self.tree is not None else None

    def GetEntry(self, original_entry):
        return self.tree.GetEntry(original_entry)

    def __getattr__(self, name):
        return getattr(self.tree, name)

    def iter_original_entries(self):
        for entry in self.original_entries:
            if self.GetEntry(entry) <= 0:
                raise ValueError(f"{self.label}: unreadable original chain entry {entry}")
            yield entry, self.tree

    def __iter__(self):
        for _, event in self.iter_original_entries():
            yield event


def select_joint_d_colleague_skim(tree, configuration, label, *, apply_rf):
    """Build prompt/random views from uncut entries, including RF references."""
    from ROOT import TTreeFormula
    from background_config import joint_d_colleague_tree_expression

    keys = [(kind, "noRF") for kind in ("prompt", "random")]
    if apply_rf:
        keys += [(kind, "RF") for kind in ("prompt", "random")]
    entries = {key: [] for key in keys}
    if tree.GetEntries():
        if tree.LoadTree(0) < 0:
            raise ValueError(f"{label}: cannot load Uncut_Kaon_Events")
        branches = {str(branch.GetName()) for branch in tree.GetListOfBranches()}
        formulas = {}
        for kind, state in keys:
            expression = joint_d_colleague_tree_expression(configuration, kind, branches, rf_state=state)
            formula = TTreeFormula(f"joint_d_{kind}_{state}", expression, tree)
            if formula.GetNdim() <= 0:
                raise ValueError(f"{label}: invalid {kind} {state} skim expression")
            formulas[kind, state] = formula
        previous_tree_number = None
        for entry in range(tree.GetEntries()):
            if tree.LoadTree(entry) < 0:
                raise ValueError(f"{label}: cannot load original uncut chain entry {entry}")
            tree_number = tree.GetTreeNumber()
            if tree_number != previous_tree_number:
                for formula in formulas.values():
                    formula.UpdateFormulaLeaves()
                previous_tree_number = tree_number
            for key, formula in formulas.items():
                if bool(formula.EvalInstance()):
                    entries[key].append(entry)
    return {key: SelectedSkimEntries(tree, indices, label) for key, indices in entries.items()}


def original_skim_entry(tree, entry):
    """Resolve a chain index to its physical file, tree name and local entry."""
    if hasattr(tree, "LoadTree"):
        local_entry = int(tree.LoadTree(entry))
        physical_tree = tree.GetTree() if hasattr(tree, "GetTree") else tree
    else:
        local_entry = int(entry)
        physical_tree = tree
    source = tree.GetCurrentFile()
    if local_entry < 0 or not source or not physical_tree:
        raise ValueError(f"Joint D original event identity unavailable for {tree.GetName()} entry {entry}")
    return str(source.GetName()), str(physical_tree.GetName()), local_entry
