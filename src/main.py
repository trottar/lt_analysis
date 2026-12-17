#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2025-04-18 09:36:52 trottar"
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
import sys, math, os, subprocess, hashlib
import traceback
from array import array
from copy import deepcopy
from ROOT import TCanvas, TH1D, TH2D, gStyle, gPad, TPaveText, TArc, TGraphErrors, TGraphPolar, TFile, TLegend, TMultiGraph, TLine
from ROOT import kBlack, kCyan, kRed, kGreen, kMagenta
from functools import reduce
import csv
import json
import shutil
import atexit
from time import perf_counter

##################################################################################################################################################
# Importing utility functions

sys.path.append("utility")
from utility import open_root_file, show_pdf_with_evince, create_dir, is_root_obj, is_hist, hist_to_root, custom_encoder, json_ready_value, set_dynamic_axis_ranges, notify_email, request_yn_response, run_bash_script
from background_config import (
    get_active_bg_profile_name,
    resolve_particle_subtraction_mode,
    resolve_analysis_runtime_config,
    resolve_simc_pion_component_files,
    resolve_simc_tree_name,
    get_proton_contamination_cleaning_config,
)
from background_sample_manifest import build_background_sample_manifest
from correction_ledger import build_correction_ledger, write_correction_ledger
from epsilon_correction_compare import load_ledgers_and_compare, validate_epsilon_compare
from frozen_manifest import (
    build_frozen_manifest_payload,
    get_analysis_artifact_paths,
    get_correction_ledger_paths,
    load_zeroth_iteration_input_bundle,
    write_frozen_manifest,
    write_zeroth_iteration_input_bundle,
)
from write_final_analysis_summary import (
    build_final_analysis_summary,
    collect_xsect_payload,
    write_final_analysis_summary,
)

##################################################################################################################################################
# Check the number of arguments provided to the script

if len(sys.argv)-1!=47:
    print("!!!!! ERROR !!!!!\n Expected 47 arguments\n Usage is with - KIN W Q2 LOEPS HIEPS OutDATAFilename OutDUMMYFilename OutFullAnalysisFilename tmin tmax mm_min mm_max NumtBins NumPhiBins runNumRight runNumLeft runNumCenter data_charge_right data_charge_left data_charge_center dummy_charge_right dummy_charge_left dummy_charge_center data_charge_err_right data_charge_err_left data_charge_err_center dummy_charge_err_right dummy_charge_err_left dummy_charge_err_center InData_efficiency_right InData_efficiency_left InData_efficiency_center InData_error_efficiency_right InData_error_efficiency_left InData_error_efficiency_center efficiency_table ParticleType EPSSET pThetaValRight pThetaValLeft pThetaValCenter EbeamValRight EbeamValLeft EbeamValCenter POL formatted_date inp_debug\n!!!!! ERROR !!!!!")
    sys.exit(1)

##################################################################################################################################################    

# Input params
kinematics = sys.argv[1].split("_")
W = sys.argv[2]
Q2 = sys.argv[3]
LOEPS = sys.argv[4]
HIEPS = sys.argv[5]
InDATAFilename = sys.argv[6]
InDUMMYFilename = sys.argv[7]
OutFilename = sys.argv[8]
analysis_runtime_config = resolve_analysis_runtime_config(Q2, W)


def _resolve_legacy_analysis_argument(raw_value, config_key, caster):
    """Accept the temporary positional contract without granting it authority."""
    configured_value = analysis_runtime_config[config_key]
    if str(raw_value).strip() == "__CONFIG__":
        return caster(configured_value), "config_only"
    legacy_value = caster(raw_value)
    if isinstance(legacy_value, float):
        matches = math.isclose(legacy_value, float(configured_value), rel_tol=0.0, abs_tol=1.0e-12)
    else:
        matches = legacy_value == caster(configured_value)
    if not matches:
        raise ValueError(
            "Deprecated positional {}={} conflicts with authoritative configuration value {}".format(
                config_key, raw_value, configured_value
            )
        )
    return legacy_value, "legacy_validated"


tmin, _legacy_tmin = _resolve_legacy_analysis_argument(sys.argv[9], "tmin", float)
tmax, _legacy_tmax = _resolve_legacy_analysis_argument(sys.argv[10], "tmax", float)
mm_min, _legacy_mm_min = _resolve_legacy_analysis_argument(sys.argv[11], "mm_min", float)
mm_max, _legacy_mm_max = _resolve_legacy_analysis_argument(sys.argv[12], "mm_max", float)
NumtBins, _legacy_num_t = _resolve_legacy_analysis_argument(sys.argv[13], "num_t_bins", int)
NumPhiBins, _legacy_num_phi = _resolve_legacy_analysis_argument(sys.argv[14], "num_phi_bins", int)
runNumRight = sys.argv[15]
runNumLeft = sys.argv[16]
runNumCenter = sys.argv[17]
data_charge_right = float(sys.argv[18])
data_charge_left = float(sys.argv[19])
data_charge_center = float(sys.argv[20])
dummy_charge_right = float(sys.argv[21])
dummy_charge_left = float(sys.argv[22])
dummy_charge_center = float(sys.argv[23])
data_charge_err_right = float(sys.argv[24])
data_charge_err_left = float(sys.argv[25])
data_charge_err_center = float(sys.argv[26])
dummy_charge_err_right = float(sys.argv[27])
dummy_charge_err_left = float(sys.argv[28])
dummy_charge_err_center = float(sys.argv[29])
InData_efficiency_right = sys.argv[30]
InData_efficiency_left = sys.argv[31]
InData_efficiency_center = sys.argv[32]
InData_error_efficiency_right = sys.argv[33]
InData_error_efficiency_left = sys.argv[34]
InData_error_efficiency_center = sys.argv[35]
efficiency_table = sys.argv[36]
ParticleType = sys.argv[37]
EPSSET = sys.argv[38]
pThetaValRight = list(sys.argv[39].split(" "))
pThetaValLeft = list(sys.argv[40].split(" "))
pThetaValCenter = list(sys.argv[41].split(" "))
EbeamValRight = list(sys.argv[42].split(" "))
EbeamValLeft = list(sys.argv[43].split(" "))
EbeamValCenter = list(sys.argv[44].split(" "))
POL = sys.argv[45]
formatted_date = sys.argv[46]
inp_debug =  sys.argv[47]

if inp_debug == "False":
    DEBUG = False # Flag for no plot splash
else:
    DEBUG = True # Flag for plot splash

if int(POL) == 1:
    pol_str = "pl"
elif int(POL) == -1:
    pol_str = "mn"
else:
    print("ERROR: Invalid polarity...must be +1 or -1")
    sys.exit(2)

if EPSSET == "low":
    EPSVAL = LOEPS
else:
    EPSVAL = HIEPS
    
inpDict = {
    "kinematics" : kinematics,
    "W" : W,
    "Q2" : Q2,
    "EPSVAL" : EPSVAL,
    "InDATAFilename" : InDATAFilename,
    "InDUMMYFilename" : InDUMMYFilename,
    "OutFilename" : OutFilename,
    "tmin" : tmin,
    "tmax" : tmax,
    "mm_min" : mm_min,
    "mm_max" : mm_max,    
    "NumtBins" : NumtBins,
    "NumPhiBins" : NumPhiBins,
    "analysis_runtime_config": analysis_runtime_config,
    "analysis_runtime_config_hash": analysis_runtime_config["config_hash"],
    "analysis_runtime_argument_sources": {
        "tmin": _legacy_tmin,
        "tmax": _legacy_tmax,
        "mm_min": _legacy_mm_min,
        "mm_max": _legacy_mm_max,
        "num_t_bins": _legacy_num_t,
        "num_phi_bins": _legacy_num_phi,
    },
    "auto_rebin_phi": analysis_runtime_config["auto_rebin_phi"],
    "min_phi_bins": analysis_runtime_config["min_phi_bins"],
    "t_phi_support_policy": analysis_runtime_config["t_phi_support_policy"],
    "t_phi_support_min_events": analysis_runtime_config["t_phi_support_min_events"],
    "pion_subtraction_scope": analysis_runtime_config["pion_subtraction_scope"],
    "emit_setting_wide_pion_diagnostic": analysis_runtime_config[
        "emit_setting_wide_pion_diagnostic"
    ],
    "pion_parent_diagnostic_strict": analysis_runtime_config[
        "pion_parent_diagnostic_strict"
    ],
    "require_shared_canonical_preflight": analysis_runtime_config[
        "require_shared_canonical_preflight"
    ],
    "allow_unpaired_canonical_binning": os.environ.get(
        "LT_ANALYSIS_ALLOW_UNPAIRED_CANONICAL_BINNING", ""
    ).strip().lower() in {"1", "true", "yes"},
    "runNumRight" : runNumRight,
    "runNumLeft" : runNumLeft,
    "runNumCenter" : runNumCenter,
    "data_charge_right" : data_charge_right,
    "data_charge_left" : data_charge_left,
    "data_charge_center" : data_charge_center,
    "dummy_charge_right" : dummy_charge_right,
    "dummy_charge_left" : dummy_charge_left,
    "dummy_charge_center" : dummy_charge_center,
    "data_charge_err_right" : data_charge_err_right,
    "data_charge_err_left" : data_charge_err_left,
    "data_charge_err_center" : data_charge_err_center,
    "dummy_charge_err_right" : dummy_charge_err_right,
    "dummy_charge_err_left" : dummy_charge_err_left,
    "dummy_charge_err_center" : dummy_charge_err_center,    
    "InData_efficiency_right" : InData_efficiency_right,
    "InData_efficiency_left" : InData_efficiency_left,
    "InData_efficiency_center" : InData_efficiency_center,
    "InData_error_efficiency_right" : InData_error_efficiency_right,
    "InData_error_efficiency_left" : InData_error_efficiency_left,
    "InData_error_efficiency_center" : InData_error_efficiency_center,    
    "efficiency_table" : efficiency_table,
    "ParticleType" : ParticleType,
    "EPSSET" : EPSSET,
    "pThetaValRight" : pThetaValRight,
    "pThetaValLeft" : pThetaValLeft,
    "pThetaValCenter" : pThetaValCenter,
    "EbeamValRight" : EbeamValRight,
    "EbeamValLeft" : EbeamValLeft,
    "EbeamValCenter" : EbeamValCenter,
    "POL" : POL,
    "formatted_date" : formatted_date,
}

###############################################################################################################################################
# ltsep package import and pathing definitions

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
CACHEPATH=lt.CACHEPATH

selected_joint_d = "joint_d_selection" in analysis_runtime_config
if "joint_d_selection" in analysis_runtime_config:
    inpDict["joint_d_selection"] = deepcopy(analysis_runtime_config["joint_d_selection"])

inpDict["LTANAPATH"] = LTANAPATH
inpDict["OUTPATH"] = OUTPATH
inpDict["background_samples"] = build_background_sample_manifest(LTANAPATH, Q2, W, EPSSET)
inpDict["particle_subtraction_mode"] = resolve_particle_subtraction_mode()
inpDict["simc_tree_name"] = resolve_simc_tree_name(inpDict)
inpDict["simc_pion_component_files"] = resolve_simc_pion_component_files(inpDict)
output_file_lst = []
output_file_lst.append("utility/background_config.py")
inpDict["bg_active_profile"] = get_active_bg_profile_name()
write_zeroth_iteration_input_bundle(
    OUTPATH,
    ParticleType,
    Q2,
    W,
    EPSSET,
    sys.argv,
    inpDict,
    active_profile=inpDict["bg_active_profile"],
)
analysis_artifact_paths = get_analysis_artifact_paths(
    OUTPATH,
    ParticleType,
    Q2,
    W,
    active_profile=inpDict["bg_active_profile"],
)
output_file_lst.append(analysis_artifact_paths["input_bundle"])
if analysis_artifact_paths["input_bundle_profile"] != analysis_artifact_paths["input_bundle"]:
    output_file_lst.append(analysis_artifact_paths["input_bundle_profile"])

TEMP_CACHEPATH=f"{OUTPATH}/cache_transfer"

foutroot = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".root"
fouttxt  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".txt"
foutjson  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".json"
outputpdf  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".pdf"

phisetlist = ["Center", "Left", "Right"]
#phisetlist = ["Center"]

debug_left_low = os.environ.get("LT_ANALYSIS_DEBUG_LEFT_LOW", "").strip().lower()
if debug_left_low:
    if debug_left_low not in {"1", "true", "yes"}:
        raise RuntimeError(
            "LT_ANALYSIS_DEBUG_LEFT_LOW must be an explicit enabled value for Left / lowe debug execution."
        )
    if ParticleType != "kaon" or str(EPSSET).strip().lower() != "low":
        raise RuntimeError(
            "LT_ANALYSIS_DEBUG_LEFT_LOW supports only kaon low-epsilon full-analysis execution."
        )
    if os.environ.get("LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE"):
        raise RuntimeError(
            "LT_ANALYSIS_DEBUG_LEFT_LOW is not allowed during canonical prepass capture."
        )

###############################################################################################################################################
ROOT.gROOT.SetBatch(ROOT.kTRUE) # Set ROOT to batch mode explicitly, does not splash anything to screen
###############################################################################################################################################

analysis_start_time = perf_counter()
stage_timings = []
timing_summary_printed = False
current_debug_stage = "startup"


def format_elapsed(seconds):
    if seconds < 60.0:
        return "{:.2f} s".format(seconds)
    minutes, remainder = divmod(seconds, 60.0)
    if minutes < 60.0:
        return "{:.0f} m {:.2f} s".format(minutes, remainder)
    hours, minutes = divmod(minutes, 60.0)
    return "{:.0f} h {:.0f} m {:.2f} s".format(hours, minutes, remainder)


def record_stage_time(stage_name, start_time):
    elapsed = perf_counter() - start_time
    stage_timings.append((stage_name, elapsed))
    print("\n[TIMER] {}: {}".format(stage_name, format_elapsed(elapsed)))
    return elapsed


def print_timing_summary():
    global timing_summary_printed
    if timing_summary_printed:
        return

    timing_summary_printed = True
    total_elapsed = perf_counter() - analysis_start_time
    summary_rows = list(stage_timings)
    epsset_value = str(globals().get("EPSSET", "")).lower()
    has_step7 = any(stage_name.startswith("Step 7") for stage_name, _ in summary_rows)
    if (not has_step7) and epsset_value.startswith("low"):
        step8_index = next(
            (index for index, (stage_name, _) in enumerate(summary_rows) if stage_name.startswith("Step 8")),
            len(summary_rows),
        )
        summary_rows.insert(step8_index, ("Step 7 xsect separation", None))

    print("\n" + "=" * 40)
    print("Analysis Timing Summary")
    print("=" * 40)
    for index, (stage_name, elapsed) in enumerate(summary_rows, start=1):
        if elapsed is None:
            print("{:02d}. {}: skipped (low epsilon run)".format(index, stage_name))
        else:
            print("{:02d}. {}: {}".format(index, stage_name, format_elapsed(elapsed)))
    print("-" * 40)
    print("Total elapsed: {}".format(format_elapsed(total_elapsed)))
    print("=" * 40)


atexit.register(print_timing_summary)


def debug_checkpoint(stage_name, **details):
    global current_debug_stage
    current_debug_stage = stage_name
    print("\n[DEBUG] {}".format(stage_name))
    for key, value in details.items():
        print("  {} = {}".format(key, value))


def debug_file_status(label, path):
    exists = os.path.exists(path)
    print("\n[DEBUG] {}: exists={} path={}".format(label, exists, path))
    if exists and os.path.isfile(path):
        try:
            print("  size_bytes = {}".format(os.path.getsize(path)))
        except OSError as exc:
            print("  size_bytes = unavailable ({})".format(exc))


def handle_uncaught_exception(exc_type, exc_value, exc_traceback):
    if issubclass(exc_type, KeyboardInterrupt):
        sys.__excepthook__(exc_type, exc_value, exc_traceback)
        return

    print("\n[FATAL] Unhandled exception while in stage: {}".format(current_debug_stage))
    traceback.print_exception(exc_type, exc_value, exc_traceback)


sys.excepthook = handle_uncaught_exception


def copy_with_context(src_path, dst_path, description):
    try:
        print("\nCopying {} to {}".format(src_path, dst_path))
        shutil.copy(src_path, dst_path)
    except Exception as exc:
        raise RuntimeError(
            "{} failed while copying '{}' -> '{}': {}".format(
                description,
                src_path,
                dst_path,
                exc,
            )
        ) from exc

inpDict["mm_shift_summary"] = {}
inpDict["t_shift_summary"] = {}

# Removes this file to reset iteration count (see below for more details)
f_path = "{}/{}_Q{}W{}_iter.dat".format(LTANAPATH,ParticleType,Q2,W)
# Check if the file exists
if os.path.exists(f_path):
    os.remove(f_path)

# Create a new directory for each iteration in cache
new_dir = "{}/{}/Q{}W{}".format(TEMP_CACHEPATH, ParticleType.lower(), Q2, W)
create_dir(new_dir)
new_dir_cache = "{}/{}/{}/Q{}W{}/{}".format(CACHEPATH, USER, ParticleType.lower(), Q2, W, formatted_date)
new_dir = "{}/{}/Q{}W{}/{}".format(TEMP_CACHEPATH, ParticleType.lower(), Q2, W, formatted_date)
create_dir(new_dir)
    
##############################
# Step 1 of the lt_analysis: # DONE
##############################
'''
* All analysis cuts per run (i.e. PID, acceptance, timing) are applied. 
* This should have been completed before this script using...

> lt_analysis/init/analyze_prod.py

* This is script is called when using the '-a' flag in...

> lt_analysis/run_Prod_Analysis.sh
'''

##############################
# Step 2 of the lt_analysis: # DONE
##############################
'''
* Diamond cuts are drawn on the CENTER setting.

* Make sure to check that high and low eps overlap in...

> lt_analysis/OUTPUT/Analysis/<ANATYPE>LT/<ParticleType>_<KIN>_Center_Diamond_Cut.pdf

'''

# Importing diamond cut script
sys.path.append("cuts")
from diamond import DiamondPlot

Q2Val = float(Q2.replace("p","."))
WVal = float(W.replace("p","."))

##############
# HARD CODED #
##############
# May need to adjust these for diamond plots to work
if Q2Val == 2.1:
    inpDict["Q2min"] = 2.115 - (1/4)*2.115
    inpDict["Q2max"] = 2.115 + (1/4)*2.115
    inpDict["Wmin"] = WVal - (1/10)*WVal
    inpDict["Wmax"] = WVal + (1/10)*WVal
elif Q2Val == 0.4: # Q2=0.38, pion
    inpDict["Q2min"] = 0.385 - (1/4)*0.385
    inpDict["Q2max"] = 0.385 + (1/4)*0.385
    inpDict["Wmin"] = WVal - (1/9)*WVal
    inpDict["Wmax"] = WVal + (1/9)*WVal
else:
    inpDict["Q2min"] = Q2Val - (1/4)*Q2Val
    inpDict["Q2max"] = Q2Val + (1/4)*Q2Val
    inpDict["Wmin"] = WVal - (1/10)*WVal
    inpDict["Wmax"] = WVal + (1/10)*WVal
##############
##############
##############

print("\n")
print("-"*25)
print(f"Q2 range: ({inpDict['Q2min']:.3f}, {inpDict['Q2max']:.3f})")
print(f"W range: ({inpDict['Wmin']:.3f}, {inpDict['Wmax']:.3f})")
print("-"*25)

# Default starting values no need to change
inpDict["Epsmin"] = 0.0
inpDict["Epsmax"] = 1.0
# The selected released polygon is an input to the existing cut machinery;
# do not refit a native polygon and then demand an external equivalence receipt.
from background_config import apply_joint_d_colleague_selection
colleague_joint_d = selected_joint_d and inpDict["joint_d_selection"]["profile"] == "colleague_q4p4"
if selected_joint_d and EPSSET == "low":
    phisetlist.remove("Right")
diamond_settings = [] if colleague_joint_d else phisetlist
stage_start = perf_counter()
for phiset in diamond_settings:
    setting_start = perf_counter()
    # Call diamond cut script and append paramters to dictionary
    inpDict.update(DiamondPlot(ParticleType, Q2Val, inpDict["Q2min"], inpDict["Q2max"], WVal, inpDict["Wmin"], inpDict["Wmax"], phiset, tmin, tmax, inpDict))
    record_stage_time("Diamond cut {}".format(phiset), setting_start)

record_stage_time("Step 2 diamond cuts total", stage_start)
 
if not colleague_joint_d:
    print("\n\nDiamond cut polygon:")
    if inpDict.get("cut_mode") != "poly":
        print("ERROR: Invalid cut mode. Expected polygon cut.")
        sys.exit(2)

    poly_points = inpDict.get("poly_points", [])
    if len(poly_points) < 3:
        print("ERROR: Invalid polygon cut parameters")
        sys.exit(2)

    print("vertices = {}".format(len(poly_points)))
    for i, p in enumerate(poly_points, start=1):
        print("v{} = ({:.6f}, {:.6f})".format(i, float(p[0]), float(p[1])))

    print("\n\n")

    if DEBUG:
        # Show plot pdf for each setting
        for phiset in diamond_settings:
            show_pdf_with_evince(OUTPATH+"/{}_{}_diamond_{}.pdf".format(phiset, ParticleType, 'Q'+Q2+'W'+W))
    for phiset in diamond_settings:
        output_file_lst.append(OUTPATH+"/{}_{}_diamond_{}.pdf".format(phiset, ParticleType, 'Q'+Q2+'W'+W))

# Preserve the ordinary Center-produced common Diamond cut before narrowing
# only the downstream debug analysis population.
if debug_left_low:
    phisetlist = ["Left"]

stage_start = perf_counter()
mm_shift_summary = {}
t_shift_summary = {}
kaon_data_coordinate_summary = {}

sys.path.append("cuts")
from data_coordinates import build_kaon_data_coordinate_contract
from shift_prep import shift_prep

for phiset in phisetlist:
    setting_start = perf_counter()
    prep_result = shift_prep(phiset, apply_joint_d_colleague_selection(inpDict, phiset))
    if prep_result.get("mm_shift") is None:
        print("Skipping {} setting during shift_prep...".format(phiset))
        record_stage_time("MM/t shift {}".format(phiset), setting_start)
        continue

    mm_shift_summary[phiset] = prep_result["mm_shift"]
    if prep_result.get("t_shift") and prep_result["t_shift"].get("shift") is not None:
        t_shift_summary[phiset] = prep_result["t_shift"]
    try:
        kaon_data_coordinate_summary[phiset] = build_kaon_data_coordinate_contract(
            phiset,
            prep_result["mm_shift"],
            prep_result.get("t_shift"),
            require_t_shift=(str(ParticleType).strip().lower() == "kaon"),
        )
    except RuntimeError as exc:
        raise RuntimeError(
            "Unable to resolve authoritative kaon data coordinate for {}: {}".format(
                phiset, exc
            )
        ) from exc

    for artifact_key in ("json_filename", "root_filename", "mm_plot_filename", "t_plot_filename"):
        artifact = prep_result.get("artifacts", {}).get(artifact_key)
        if artifact:
            output_file_lst.append(artifact)

    record_stage_time("MM/t shift {}".format(phiset), setting_start)

inpDict["mm_shift_summary"] = mm_shift_summary
inpDict["t_shift_summary"] = t_shift_summary
inpDict["kaon_data_coordinate_summary"] = kaon_data_coordinate_summary
inpDict["shift_mode"] = "raw"
record_stage_time("MM/t shift setup total", stage_start)

# shift_prep is the existing availability gate for phi settings.  Do not
# prepare SIMC templates or run subtraction for settings without input files.
available_phisetlist = [
    phiset for phiset in phisetlist
    if phiset in mm_shift_summary and phiset in kaon_data_coordinate_summary
]
skipped_phisetlist = [phiset for phiset in phisetlist if phiset not in available_phisetlist]
if skipped_phisetlist:
    print("Skipping unavailable phi settings: {}".format(", ".join(skipped_phisetlist)))
if not available_phisetlist:
    raise RuntimeError("No phi settings have both data and archived SIMC inputs.")
phisetlist = available_phisetlist

if DEBUG:
    for phiset in phisetlist:
        mm_plot = mm_shift_summary.get(phiset, {}).get("plot_filename")
        if mm_plot:
            show_pdf_with_evince(mm_plot)
        t_plot = t_shift_summary.get(phiset, {}).get("plot_filename")
        if t_plot:
            show_pdf_with_evince(t_plot)
        
##############################
# Step 3 of the lt_analysis: # DONE
##############################
'''
Apply random subtraction to data and dummy.
'''

'''
##############
# HARD CODED #
##############
# Redefine boundaries of Q2, W and eps
# May need to adjust these for binning
# Too many zero bins can result in empty bins when t/phi binning
# Good method is to use std dev around central set value
if Q2 == "2p1" and W == "2p95":
    inpDict["Q2min"] = Q2Val - (0.24)*Q2Val
    inpDict["Q2max"] = Q2Val + (0.24)*Q2Val
    inpDict["Wmin"] = WVal - (0.06)*WVal
    inpDict["Wmax"] = WVal + (0.06)*WVal
    inpDict["Epsmin"] = float(EPSVAL) - (0.02)*float(EPSVAL)
    inpDict["Epsmax"] = float(EPSVAL) + (0.02)*float(EPSVAL)
if Q2 == "5p5" and W == "3p02":
    inpDict["Q2min"] = Q2Val - (0.24)*Q2Val
    inpDict["Q2max"] = Q2Val + (0.24)*Q2Val
    inpDict["Wmin"] = WVal - (0.06)*WVal
    inpDict["Wmax"] = WVal + (0.06)*WVal
    inpDict["Epsmin"] = float(EPSVAL) - (0.09)*float(EPSVAL)
    inpDict["Epsmax"] = float(EPSVAL) + (0.09)*float(EPSVAL)
##############
##############
##############
'''

##############
# HARD CODED #
##############
# Reset Q2, W, eps TH1F range dynamically
# Adjust range_factor argument for plot limits (Default=0.005)
#inpDict["Q2min"], inpDict["Q2max"] = set_dynamic_axis_ranges("Q2", histlist)
#inpDict["Wmin"], inpDict["Wmax"] = set_dynamic_axis_ranges("W", histlist)
#inpDict["Epsmin"], inpDict["Epsmax"] = set_dynamic_axis_ranges("epsilon", histlist)
##############
##############
##############

# DATA
sys.path.append("cuts")
from rand_sub import build_pre_particle_subtraction_binning_payload, rand_sub
sys.path.append("binning")
from find_bins import resolve_canonical_analysis_bins_pre_subtraction

sys.path.append("normalize")
from get_eff_charge import find_events

# ***Moved from main.py location below because needed for weight iteration***
# Save fortran scripts that contain iteration functional form of parameterization
py_param = 'models/param_{}_{}.py'.format(ParticleType, pol_str)
output_file_lst.append(py_param)

# Active scripts to make file selection dynamic
# Needs to be done this way because of fortran compiler limitations
py_param_active = 'models/param_active.py'
# \nCopying content of used models to actively used files
copy_with_context(
    LTANAPATH+"/src/"+py_param,
    LTANAPATH+"/src/"+py_param_active,
    "Activating parameter model",
)

# ***Parameter file from last iteration!***
# ***These old parameters are needed for this iteration. See README for more info on procedure!***
initial_param_file = '{}/src/models/par_{}_Q{}W{}'.format(LTANAPATH, pol_str, Q2.replace("p",""), W.replace("p",""))

sys.path.append("simc_ana")
from iter_weight import iter_weight
from compare_simc import compare_simc
sys.path.append("utility")
from pion_component_shapes import (
    attach_pion_component_payload,
    load_kaon_simc_signal_shape,
    load_kaon_simc_sigma0_shape,
    load_setting_pion_component_shapes,
)
sys.path.append("plotting")
from pion_component_backgrounds import plot_pion_component_background_payload


def _prepare_iter_weighted_kaon_simc(phi_setting):
    """Create the K-Lambda model file consumed by component subtraction."""
    archived_filename = "Prod_Coin_Q{}W{}{}_{}e.root".format(
        Q2,
        W,
        phi_setting.lower(),
        EPSSET,
    )
    model_filename = "{}_kaon_Simc_Q{}W{}_{}e.root".format(
        phi_setting,
        Q2,
        W,
        EPSSET,
    )
    archived_root = os.path.join(OUTPATH, archived_filename)
    model_root = os.path.join(OUTPATH, model_filename)
    archived_hist = archived_root.replace(".root", ".hist")
    model_hist = model_root.replace(".root", ".hist")

    if not os.path.isfile(archived_root):
        raise FileNotFoundError(
            "Missing archived SIMC input required to create the K-Lambda model: {}".format(
                archived_root
            )
        )
    if not os.path.isfile(archived_hist):
        raise FileNotFoundError(
            "Missing archived SIMC histogram file required to create the K-Lambda model: {}".format(
                archived_hist
            )
        )

    print("\nCopying {} to {}".format(archived_root, model_root))
    shutil.copy(archived_root, model_root)
    print("\nCopying {} to {}".format(archived_hist, model_hist))
    shutil.copy(archived_hist, model_hist)
    iter_weight(initial_param_file, model_root, inpDict, phi_setting)
    if not os.path.isfile(model_root):
        raise RuntimeError(
            "K-Lambda model preparation did not produce the iter-weighted SIMC file: {}".format(
                model_root
            )
        )

    for path in (archived_root, archived_hist, model_root, model_hist):
        if path not in output_file_lst:
            output_file_lst.append(path)
    return model_root


# Call histogram function above to define dictonaries for right, left, center settings
# Put these all into an array so that if we are missing a setting it is easier to remove
# Plus it makes the code below less repetitive
histlist = []
pion_component_payloads = {}
kaon_signal_shape_payloads = {}
kaon_sigma0_shape_payloads = {}
kaon_model_simc_roots = {}
# The launcher invokes this raw-record-only mode twice, after both input
# bundles exist but before either full analysis starts.  Keep it ahead of SIMC
# preparation so shared binning has no fit/model side effects.
preflight_capture_path = os.environ.get("LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE")
if preflight_capture_path and ParticleType == "kaon":
    capture_records = []
    for phiset in phisetlist:
        payload = build_pre_particle_subtraction_binning_payload(phiset, inpDict)
        capture_records.extend(payload.get("records") or [])
    np.savez_compressed(
        preflight_capture_path,
        adj_t=np.asarray([record["adj_t"] for record in capture_records], dtype=float),
        phi_value=np.asarray([record["phi_value"] for record in capture_records], dtype=float),
        physical_coefficient=np.asarray(
            [record["physical_coefficient"] for record in capture_records], dtype=float
        ),
    )
    print(
        "Captured {} selected pre-particle records for shared canonical preflight: {}".format(
            len(capture_records), preflight_capture_path
        )
    )
    sys.exit(0)
if inpDict.get("particle_subtraction_mode") == "simc_shape_components":
    if str(ParticleType).strip().lower() == "kaon":
        stage_start = perf_counter()
        for phiset in phisetlist:
            setting_start = perf_counter()
            kaon_model_simc_roots[phiset] = _prepare_iter_weighted_kaon_simc(phiset)
            record_stage_time("Step 3 K-Lambda model preparation {}".format(phiset), setting_start)
        record_stage_time("Step 3 K-Lambda model preparation total", stage_start)

    stage_start = perf_counter()
    for phiset in phisetlist:
        setting_start = perf_counter()
        pion_component_payloads[phiset] = load_setting_pion_component_shapes(
            inpDict,
            phiset,
            particle_type=ParticleType,
            context="main_step3_pre_rand_sub",
        )
        record_stage_time("Step 3 pion component shapes {}".format(phiset), setting_start)
    record_stage_time("Step 3 pion component shapes total", stage_start)

    if str(ParticleType).strip().lower() == "kaon":
        stage_start = perf_counter()
        for phiset in phisetlist:
            setting_start = perf_counter()
            kaon_signal_shape_payloads[phiset] = load_kaon_simc_signal_shape(
                kaon_model_simc_roots[phiset],
                inpDict,
                phiset,
                context="main_step3_pre_rand_sub_signal",
            )
            record_stage_time("Step 3 kaon signal shape {}".format(phiset), setting_start)
        record_stage_time("Step 3 kaon signal shapes total", stage_start)

        stage_start = perf_counter()
        for phiset in phisetlist:
            setting_start = perf_counter()
            sigma0_root = (
                (((inpDict.get("background_samples") or {}).get("by_phi") or {}).get(phiset, {}) or {})
                .get("sigma0", {})
                .get("root")
            )
            kaon_sigma0_shape_payloads[phiset] = load_kaon_simc_sigma0_shape(
                sigma0_root,
                inpDict,
                phiset,
                context="main_step3_pre_rand_sub_sigma0",
            )
            record_stage_time("Step 3 sigma0 signal shape {}".format(phiset), setting_start)
        record_stage_time("Step 3 sigma0 signal shapes total", stage_start)

    stage_start = perf_counter()
    for phiset in phisetlist:
        setting_start = perf_counter()
        component_plot_path = os.path.join(
            OUTPATH,
            "{}_{}_pion_component_bg_{}.pdf".format(
                phiset,
                ParticleType,
                OutFilename,
            ),
        )
        created_plot = plot_pion_component_background_payload(
            pion_component_payloads.get(phiset),
            phiset,
            inpDict,
            component_plot_path,
            kaon_signal_payload=kaon_signal_shape_payloads.get(phiset),
            kaon_sigma0_payload=kaon_sigma0_shape_payloads.get(phiset),
        )
        if created_plot:
            output_file_lst.append(created_plot)
            if DEBUG:
                show_pdf_with_evince(created_plot)
        record_stage_time(
            "Step 3 pion component background plot {}".format(phiset),
            setting_start,
        )
    record_stage_time("Step 3 pion component background plots total", stage_start)

canonical_t_enabled = ParticleType == "kaon"
if canonical_t_enabled:
    canonical_prepass_start = perf_counter()
    canonical_prepass_payloads = []
    canonical_prepass_samples = {}
    canonical_prepass_sampling = {}
    for phiset in phisetlist:
        payload = build_pre_particle_subtraction_binning_payload(phiset, inpDict)
        canonical_prepass_payloads.append(payload)
        source_entry_counts = {
            str(label): int((stats or {}).get("entries_seen", 0) or 0)
            for label, stats in (payload.get("source_stats") or {}).items()
        }
        source_selected_entry_counts = {}
        sample_candidates = []
        for record in payload.get("records") or []:
            label = str(record.get("source_label", ""))
            source_selected_entry_counts[label] = source_selected_entry_counts.get(label, 0) + 1
            entry_index = int(record.get("entry_index", -1))
            signature = "{}:{}".format(label, entry_index)
            rank = hashlib.sha256(signature.encode("utf-8")).hexdigest()
            sample_candidates.append((rank, label, entry_index, float(record["adj_t"]), record.get("original_source")))
        selected_samples = sorted(sample_candidates)[:128]
        canonical_prepass_samples[phiset] = {
            "{}:{}".format(label, entry_index): (
                {"adj_t": adj_t, "original_source": original_source}
                if original_source is not None else adj_t
            )
            for _, label, entry_index, adj_t, original_source in selected_samples
        }
        canonical_prepass_sampling[phiset] = {
            "sampling_method": "deterministic_hash_ranked_source_label_entry_index",
            "sample_limit": 128,
            "source_entry_count": source_entry_counts,
            "source_selected_entry_count": source_selected_entry_counts,
            "sampled_entry_count": len(selected_samples),
        }
    canonical_bin_resolution = resolve_canonical_analysis_bins_pre_subtraction(
        canonical_prepass_payloads,
        inpDict,
        allow_interval_file=True,
        write_interval_files=True,
        quiet=not DEBUG,
    )
    inpDict["canonical_t_prepass_samples"] = canonical_prepass_samples
    inpDict["canonical_t_prepass_sampling"] = canonical_prepass_sampling
    prepass_provenance_path = os.path.join(
        OUTPATH, "{}_{}_canonical_t_prepass_{}.json".format(ParticleType, OutFilename, EPSSET)
    )
    prepass_provenance_payloads = []
    for payload in canonical_prepass_payloads:
        payload = dict(payload or {})
        prepass_provenance_payloads.append(
            {
                "phi_setting": payload.get("phi_setting"),
                "raw_event_support": int(payload.get("raw_event_support", 0) or 0),
                "source_stats": payload.get("source_stats") or {},
                "selection_provenance": payload.get("selection_provenance") or {},
            }
        )
    with open(prepass_provenance_path, "w", encoding="utf-8") as handle:
        json.dump(
            {
                "resolution": canonical_bin_resolution.get("metadata"),
                "payloads": prepass_provenance_payloads,
                "cross_stage_prepass_samples": canonical_prepass_samples,
                "cross_stage_sampling": canonical_prepass_sampling,
            },
            handle,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
    output_file_lst.append(prepass_provenance_path)
    for source_artifact in (
        "{}/{}".format(ParticleType, os.path.basename(canonical_bin_resolution["metadata"]["interval_file"])),
        "{}/{}".format(ParticleType, os.path.basename(canonical_bin_resolution["metadata"]["metadata_file"])),
        "{}/{}".format(ParticleType, os.path.basename(canonical_bin_resolution["metadata"]["artifacts"]["phi_path"])),
        "{}/{}".format(ParticleType, os.path.basename(canonical_bin_resolution["metadata"]["artifacts"]["phi_metadata_path"])),
    ):
        if source_artifact not in output_file_lst:
            output_file_lst.append(source_artifact)
    record_stage_time("Step 3 canonical t prepass/resolution", canonical_prepass_start)

stage_start = perf_counter()
for phiset in phisetlist:
    setting_start = perf_counter()
    hist = rand_sub(
        phiset,
        inpDict,
        shift_mode="raw",
        component_payload=pion_component_payloads.get(phiset),
        kaon_signal_shape_payload=kaon_signal_shape_payloads.get(phiset),
        kaon_sigma0_shape_payload=kaon_sigma0_shape_payloads.get(phiset),
    )
    if len(hist.keys()) <= 1:
        if selected_joint_d:
            raise RuntimeError(f"Joint D {phiset}/{EPSSET}: required subtraction output missing")
        print("No {} setting found...".format(phiset))
        record_stage_time("Step 3 rand_sub {}".format(phiset), setting_start)
        continue
    attach_pion_component_payload(hist, pion_component_payloads.get(phiset))
    hist["_simc_kaon_signal_shape_payload"] = kaon_signal_shape_payloads.get(phiset)
    hist["_simc_kaon_sigma0_shape_payload"] = kaon_sigma0_shape_payloads.get(phiset)
    for artifact in hist.get("proton_contamination_cleaning_artifacts") or []:
        if artifact not in output_file_lst:
            output_file_lst.append(artifact)
    histlist.append(hist)
    record_stage_time("Step 3 rand_sub {}".format(phiset), setting_start)
record_stage_time("Step 3 rand_sub total", stage_start)
    
print("\n\n")

settingList = []
for hist in histlist:
    settingList.append(hist["phi_setting"])
    hist["background_samples"] = deepcopy(
        inpDict["background_samples"]["by_phi"].get(hist["phi_setting"], {})
    )
phisetlist = settingList

if not selected_joint_d:
    if DEBUG:
        # Show plot pdf for each setting
        for hist in histlist:
            show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_rand_sub_".format(hist["phi_setting"],ParticleType)))
    for hist in histlist:
        output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_rand_sub_".format(hist["phi_setting"],ParticleType)))

# Add root file with cut data and dummy
for d in ["Dummy", "Data"]:
    for phiset in phisetlist:
        output_file_lst.append(f"{OUTPATH}/{phiset}_{ParticleType}_Analysed_{d}_Q{Q2}W{W}_{EPSSET}e.root")

stage_start = perf_counter()
for hist in histlist:
    setting_start = perf_counter()
    hist.update(find_events(hist, inpDict))
    record_stage_time("Step 3 find_events {}".format(hist["phi_setting"]), setting_start)
record_stage_time("Step 3 find_events total", stage_start)

stage_start = perf_counter()
for hist in histlist:
    setting_start = perf_counter()

    InSIMCFilename_original = f"Prod_Coin_Q{Q2}W{W}{hist['phi_setting'].lower()}_{EPSSET}e.root"
    InSIMCFilename = f"{hist['phi_setting']}_{ParticleType}_Simc_Q{Q2}W{W}_{EPSSET}e.root"
    original_rootFileSimc = OUTPATH+"/"+InSIMCFilename_original
    rootFileSimc = OUTPATH+"/"+InSIMCFilename
    hist["InSIMCFilename"] = InSIMCFilename

    prepared_model_root = kaon_model_simc_roots.get(hist["phi_setting"])
    if not prepared_model_root or os.path.normcase(os.path.normpath(rootFileSimc)) != os.path.normcase(os.path.normpath(prepared_model_root)):
        print("\nCopying {} to {}".format(original_rootFileSimc, rootFileSimc))
        shutil.copy(original_rootFileSimc, rootFileSimc)

        print("\nCopying {} to {}".format(original_rootFileSimc.replace(".root", ".hist"), rootFileSimc.replace(".root", ".hist")))
        shutil.copy(original_rootFileSimc.replace(".root", ".hist"), rootFileSimc.replace(".root", ".hist"))

        for f in [original_rootFileSimc, original_rootFileSimc.replace(".root", ".hist"), rootFileSimc, rootFileSimc.replace(".root", ".hist")]:
            if f not in output_file_lst:
                output_file_lst.append(f)

        if os.path.exists(rootFileSimc):
            iter_weight(initial_param_file, rootFileSimc, inpDict, hist["phi_setting"])
        else:
            print("ERROR: Issue with simc root file {}".format(rootFileSimc))
            sys.exit(2)

    record_stage_time("Step 3 iter_weight {}".format(hist["phi_setting"]), setting_start)
record_stage_time("Step 3 iter_weight total", stage_start)

# Upate hist dictionary with effective charge and simc histograms
stage_start = perf_counter()
for hist in histlist:
    setting_start = perf_counter()
    hist.update(compare_simc(hist, inpDict))
    record_stage_time("Step 3 compare_simc {}".format(hist["phi_setting"]), setting_start)
record_stage_time("Step 3 compare_simc total", stage_start)

if DEBUG:
    # Show plot pdf for each setting
    for hist in histlist:
        show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_simc_".format(hist["phi_setting"],ParticleType)))
for hist in histlist:
    output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_simc_".format(hist["phi_setting"],ParticleType)))

for hist in histlist:
    print("\n\n{} data total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_DATA"]))
    print("{} dummy total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_DUMMY"]))  
    print("{} simc weighted total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_SIMC"]))
    print("{} simc unweighted total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_unweighted_SIMC"]))
    
##############################
# Step 4 of the lt_analysis: # Done
##############################
'''
* Combine all settings and choose t/phi bins for low eps.

* These bins will also be used of high eps, so check high eps as well.
'''

print("\n\n")
sys.path.append("binning")
from find_bins import check_bins
sys.path.append("utility")
from bg_optimization import (
    optimize_high_epsilon_configuration,
    optimize_low_epsilon_configuration,
    write_optimization_csv,
    write_optimization_summary,
)
sys.path.append("plotting")
from bg_opt_diagnostics import plot_bg_optimization_diagnostics

print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)
print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)
	
stage_start = perf_counter()
if EPSSET == "low" and not selected_joint_d:
    low_opt_start = perf_counter()
    histlist, bg_opt_summary = optimize_low_epsilon_configuration(histlist, inpDict)
    record_stage_time("Step 4 low-e BG optimization", low_opt_start)

    low_bg_artifact_start = perf_counter()
    bg_opt_path = OUTPATH + "/" + "{}_{}_bg_opt_{}.json".format(ParticleType, OutFilename, EPSSET)
    bg_opt_csv_path = OUTPATH + "/" + "{}_{}_bg_opt_{}.csv".format(ParticleType, OutFilename, EPSSET)
    write_optimization_summary(bg_opt_summary, bg_opt_path)
    write_optimization_csv(bg_opt_summary, inpDict, bg_opt_csv_path)
    output_file_lst.append(bg_opt_path)
    output_file_lst.append(bg_opt_csv_path)
    record_stage_time("Step 4 low-e BG summary export", low_bg_artifact_start)

    try:
        low_bg_pdf_start = perf_counter()
        bg_opt_pdf_path = os.path.splitext(bg_opt_csv_path)[0] + ".pdf"
        print("[BG OPT] Writing diagnostics PDF {}".format(bg_opt_pdf_path))
        bg_opt_pdf_path = plot_bg_optimization_diagnostics(
            bg_opt_csv_path,
            bg_opt_pdf_path,
            histlist=histlist,
            inpDict=inpDict,
        )
        if not os.path.exists(bg_opt_pdf_path):
            raise FileNotFoundError("Expected diagnostics PDF was not created: {}".format(bg_opt_pdf_path))
        if DEBUG:
            show_pdf_with_evince(bg_opt_pdf_path)
        output_file_lst.append(bg_opt_pdf_path)
        record_stage_time("Step 4 low-e BG diagnostics PDF", low_bg_pdf_start)
    except Exception as exc:
        print("WARNING: Failed to generate BG optimization diagnostics PDF {}: {}".format(bg_opt_csv_path, exc))

if canonical_t_enabled:
    if not inpDict.get("canonical_t_binning"):
        raise RuntimeError("canonical t bins were not resolved before Step 4")
    t_bins = np.asarray(inpDict["t_bins"], dtype=float)
    phi_bins = np.asarray(inpDict["phi_bins"], dtype=float)
    canonical_t_edges = np.asarray(inpDict["canonical_t_binning"]["t_edges"], dtype=float)
    canonical_phi_edges = np.asarray(inpDict["canonical_t_binning"]["phi_edges"], dtype=float)
    canonical_edge_tolerance = float(
        (get_proton_contamination_cleaning_config(inp_dict=inpDict).get("t_binning") or {}).get(
            "edge_tolerance", 1.0e-9
        )
    )
    maximum_edge_difference = (
        float(np.max(np.abs(t_bins - canonical_t_edges)))
        if t_bins.shape == canonical_t_edges.shape and t_bins.size
        else float("inf")
    )
    canonical_edge_match = bool(
        t_bins.shape == canonical_t_edges.shape
        and t_bins.size >= 2
        and np.all(np.isfinite(t_bins))
        and maximum_edge_difference <= canonical_edge_tolerance
    )
    maximum_phi_edge_difference = (
        float(np.max(np.abs(phi_bins - canonical_phi_edges)))
        if phi_bins.shape == canonical_phi_edges.shape and phi_bins.size
        else float("inf")
    )
    canonical_phi_edge_match = bool(
        phi_bins.shape == canonical_phi_edges.shape
        and phi_bins.size >= 2
        and np.all(np.isfinite(phi_bins))
        and maximum_phi_edge_difference <= canonical_edge_tolerance
    )
    inpDict["canonical_t_binning"]["canonical_edge_match"] = canonical_edge_match
    inpDict["canonical_t_binning"]["maximum_edge_difference"] = maximum_edge_difference
    inpDict["canonical_t_binning"]["canonical_phi_edge_match"] = canonical_phi_edge_match
    inpDict["canonical_t_binning"]["maximum_phi_edge_difference"] = maximum_phi_edge_difference
    inpDict["canonical_t_binning"].setdefault("edge_validation_by_stage", {})["main.Step4"] = {
        "canonical_edge_match": canonical_edge_match,
        "maximum_edge_difference": maximum_edge_difference,
        "edge_tolerance": canonical_edge_tolerance,
        "canonical_phi_edge_match": canonical_phi_edge_match,
        "maximum_phi_edge_difference": maximum_phi_edge_difference,
    }
    if not (canonical_edge_match and canonical_phi_edge_match):
        raise RuntimeError("Step 4 attempted to replace immutable canonical t/phi edges")
else:
    # Keep pion/non-kaon interval ownership unchanged.
    interval_root = "{}/src/{}".format(LTANAPATH, ParticleType)
    t_interval = "{}/t_bin_interval_Q{}W{}".format(interval_root, Q2.replace("p", ""), W.replace("p", ""))
    phi_interval = "{}/phi_bin_interval_Q{}W{}".format(interval_root, Q2.replace("p", ""), W.replace("p", ""))
    output_file_lst.extend((
        "{}/t_bin_interval_Q{}W{}".format(ParticleType, Q2.replace("p", ""), W.replace("p", "")),
        "{}/phi_bin_interval_Q{}W{}".format(ParticleType, Q2.replace("p", ""), W.replace("p", "")),
    ))
    with open(t_interval, "r", encoding="utf-8") as handle:
        t_bins = np.asarray([float(value) for value in handle.readlines()[1].split("\t") if value.strip()], dtype=float)
    with open(phi_interval, "r", encoding="utf-8") as handle:
        phi_bins = np.asarray([float(value) for value in handle.readlines()[1].split("\t") if value.strip()], dtype=float)
    
for hist in histlist:
    hist["t_bins"] = t_bins
    hist["phi_bins"] = phi_bins

if EPSSET == "high" and not selected_joint_d:
    high_opt_start = perf_counter()
    histlist, bg_opt_summary = optimize_high_epsilon_configuration(histlist, inpDict)
    record_stage_time("Step 4 high-e BG optimization", high_opt_start)

    high_bg_artifact_start = perf_counter()
    bg_opt_path = OUTPATH + "/" + "{}_{}_bg_opt_{}.json".format(ParticleType, OutFilename, EPSSET)
    bg_opt_csv_path = OUTPATH + "/" + "{}_{}_bg_opt_{}.csv".format(ParticleType, OutFilename, EPSSET)
    write_optimization_summary(bg_opt_summary, bg_opt_path)
    write_optimization_csv(bg_opt_summary, inpDict, bg_opt_csv_path)
    output_file_lst.append(bg_opt_path)
    output_file_lst.append(bg_opt_csv_path)
    record_stage_time("Step 4 high-e BG summary export", high_bg_artifact_start)

    try:
        high_bg_pdf_start = perf_counter()
        bg_opt_pdf_path = os.path.splitext(bg_opt_csv_path)[0] + ".pdf"
        print("[BG OPT] Writing diagnostics PDF {}".format(bg_opt_pdf_path))
        bg_opt_pdf_path = plot_bg_optimization_diagnostics(
            bg_opt_csv_path,
            bg_opt_pdf_path,
            histlist=histlist,
            inpDict=inpDict,
        )
        if not os.path.exists(bg_opt_pdf_path):
            raise FileNotFoundError("Expected diagnostics PDF was not created: {}".format(bg_opt_pdf_path))
        if DEBUG:
            show_pdf_with_evince(bg_opt_pdf_path)
        output_file_lst.append(bg_opt_pdf_path)
        record_stage_time("Step 4 high-e BG diagnostics PDF", high_bg_pdf_start)
    except Exception as exc:
        print("WARNING: Failed to generate BG optimization diagnostics PDF {}: {}".format(bg_opt_csv_path, exc))
    for hist in histlist:
        hist["t_bins"] = t_bins
        hist["phi_bins"] = phi_bins

    if canonical_t_enabled:
        current_t_edges = np.asarray(inpDict.get("t_bins", []), dtype=float)
        current_phi_edges = np.asarray(inpDict.get("phi_bins", []), dtype=float)
        high_t_match = bool(
            current_t_edges.shape == canonical_t_edges.shape
            and np.allclose(current_t_edges, canonical_t_edges, rtol=0.0, atol=canonical_edge_tolerance)
        )
        high_phi_match = bool(
            current_phi_edges.shape == canonical_phi_edges.shape
            and np.allclose(current_phi_edges, canonical_phi_edges, rtol=0.0, atol=canonical_edge_tolerance)
        )
        inpDict["canonical_t_binning"].setdefault("edge_validation_by_stage", {})[
            "main.Step4.high_bg_optimization"
        ] = {
            "canonical_edge_match": high_t_match,
            "canonical_phi_edge_match": high_phi_match,
            "maximum_edge_difference": (
                float(np.max(np.abs(current_t_edges - canonical_t_edges)))
                if current_t_edges.shape == canonical_t_edges.shape and current_t_edges.size else float("inf")
            ),
            "maximum_phi_edge_difference": (
                float(np.max(np.abs(current_phi_edges - canonical_phi_edges)))
                if current_phi_edges.shape == canonical_phi_edges.shape and current_phi_edges.size else float("inf")
            ),
            "edge_tolerance": canonical_edge_tolerance,
        }
        if not (high_t_match and high_phi_match):
            raise RuntimeError("high-epsilon BG optimization attempted to replace canonical t/phi edges")

if selected_joint_d:
    bg_opt_summary = dict(estimator="joint_d",status="not_applicable",active_profile="no_empirical_residual",
        reason="Joint D selected; no legacy empirical optimization or quality switching")
    inpDict["bg_optimization_summary"] = bg_opt_summary
    bg_opt_path = OUTPATH+"/{}_{}_bg_opt_{}.json".format(ParticleType,OutFilename,EPSSET)
    with open(bg_opt_path,"w") as stream: json.dump(bg_opt_summary,stream,sort_keys=True)
    output_file_lst.append(bg_opt_path)

bin_check_start = perf_counter()
if not selected_joint_d:
    check_bins(histlist, inpDict)
record_stage_time("Step 4 bin checker", bin_check_start)

record_stage_time("Step 4 bin finding/check total", stage_start)
print("\n")
print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)
print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)

##############################
# Step 5 of the lt_analysis: #
##############################
'''
* Compare SIMC to data/dummy setting by setting.

* SIMC weight may need to be recalculated.

* If so...

** Need to put physics_iterate.f (found in src/simc_ana) in simc_gfortran (adjust reaction for specific needs)
** Once physics_iterate.f is in simc_gfortran, change object in Makefile from physics_<PID>.o to physics_iterate.o
   Note: This also needs initial parameterization. 
         par_pl (rename to par.pl in SIMC )is currently in there, Q2=2.45 of FPI2 analysis
** Run SIMC with this new cross section (the hard coded q2_set value in physics_iterate.f is dynamically updated using the set_ProdInput script). 
   There is no need to rerun SIMC from this point on unless model functional form changes.
** Run this script (i.e. src/main.py) for first iteration. This will generate json and root file with data info
   and current simc info. It will generate new parameters (located src/<PID>/parameters/par.<pol>_<Q2>.dat) from
   calc_xsect.f script.
** With these new parameters, you will be prompted if you would like to rerun script. Keep rerunning until ratio of
   data/simc yields start to approach unity. Once they approach unity, the correct parameterization has been found.
   If after many iterations, things don't improve, the functional form (i.e. defined in physics_iterate.f and in
   src/models/param*.f and src/models/xmodel*.f) may need to be changed. Make sure to change these across all files.
** Once unseparated cross sections are achieved with good parameterization, cross section separation can be performed.

'''
    
sys.path.append("plotting")
from data_vs_simc import plot_data_vs_simc

# Variable defines string of cuts applied during analysis
stage_start = perf_counter()
cut_summary_lst = ("Joint D selected; authoritative signed populations and covariance are in the frozen selected payload."
    if selected_joint_d else plot_data_vs_simc(t_bins, phi_bins, histlist, phisetlist, inpDict))
record_stage_time("Step 5 data_vs_simc plots", stage_start)

if DEBUG:
    show_pdf_with_evince(outputpdf)
output_file_lst.append(outputpdf)

##############################
# Step 6 of the lt_analysis: #
##############################
'''
* Combine settings again at for each 
  Q2,W,tbin,phibin,eps for data, dummy, and SIMC.

* Find the mean data values of W,Q2,theta,eps for each t bin of high and low epsilon
  for both data and SIMC.

* Dummy is subtracted from data bin by bin.
* The yield is calculated using the effective charge from data and 
  normfactor/nevents is applied to normalize simc.

* The data and SIMC yields are compared and the R value per bin is obtained.

'''

sys.path.append("binning")
from calculate_yield import find_yield_data, find_yield_simc
from full_background_subtraction_plots import (
    finalize_full_background_subtraction_e8_2,
)
from xsect_support import write_xsect_support
from ave_per_bin import ave_per_bin_data
from pion_component_subtraction import validate_frozen_t_bin_pion_parent_collection

yieldDict = {}
# Parents were built, diagnosed, and frozen during rand_sub after committed
# proton cleaning and RF restoration.  Step 6 is strictly consumer-only.
stage_start = perf_counter()
debug_checkpoint(
    "Step 6 validating frozen particle-subtraction-stage pion parents",
    hist_count=len(histlist),
)
for hist in histlist:
    parents = validate_frozen_t_bin_pion_parent_collection(hist, inpDict, t_bins)
    print(
        "[SIMC PION PARENTS] Step 6 validated setting={} parent_count={} canonical_count={}".format(
            hist.get("phi_setting"), len(parents), len(t_bins) - 1
        )
    )
record_stage_time("Step 6 frozen t-bin pion parent validation", stage_start)

stage_start = perf_counter()
yieldDict.update(find_yield_data(histlist, inpDict))
record_stage_time("Step 6 data yields", stage_start)
stage_start = perf_counter()
yieldDict.update(find_yield_simc(histlist, inpDict))
record_stage_time("Step 6 simc yields", stage_start)
stage_start = perf_counter()
for hist in histlist:
    if str(hist.get("ParticleType", ParticleType)).strip().lower() != "kaon":
        continue
    if selected_joint_d:
        continue
    finalization = finalize_full_background_subtraction_e8_2(hist)
    print(
        "[E.8.2] post-yield procedure finalization setting={} status={} reason={}".format(
            hist.get("phi_setting"), finalization.get("status"),
            finalization.get("reason"),
        )
    )
record_stage_time("Step 6 E.8.2 post-yield procedure finalization", stage_start)

stage_start = perf_counter()
debug_checkpoint(
    "Step 6 correction ledger export start",
    epsset=EPSSET,
    outfilename=OutFilename,
    active_profile=inpDict.get("bg_active_profile"),
)
correction_ledger_payload = build_correction_ledger(
    histlist,
    inpDict,
    bg_summary=inpDict.get("bg_optimization_summary"),
)
correction_ledger_paths = write_correction_ledger(
    correction_ledger_payload,
    OUTPATH,
    ParticleType,
    OutFilename,
    active_profile=inpDict.get("bg_active_profile"),
)
for artifact in correction_ledger_paths:
    if artifact not in output_file_lst:
        output_file_lst.append(artifact)
inpDict["correction_ledger_path"] = get_correction_ledger_paths(
    OUTPATH,
    ParticleType,
    OutFilename,
    active_profile=inpDict.get("bg_active_profile"),
)["json_profile"]
debug_file_status("Correction ledger JSON", inpDict["correction_ledger_path"])
record_stage_time("Step 6 correction ledger export", stage_start)

stage_start = perf_counter()
debug_checkpoint(
    "Step 6 xsect support start",
    hist_count=len(histlist),
)
write_xsect_support(histlist, inpDict, output_file_lst)
if "joint_d_selection" in inpDict:
    write_zeroth_iteration_input_bundle(OUTPATH,ParticleType,Q2,W,EPSSET,sys.argv,inpDict,
                                      active_profile=inpDict.get("bg_active_profile"))
record_stage_time("Step 6 xsect support", stage_start)
#sys.exit(2)

sys.path.append("binning")
from calculate_ratio import find_ratio

ratioDict = {}
stage_start = perf_counter()
debug_checkpoint(
    "Step 6 ratio calculation start",
    yield_keys=len(yieldDict),
)
ratioDict.update(find_ratio(histlist, inpDict, yieldDict))
record_stage_time("Step 6 ratios", stage_start)

aveDict = {}
stage_start = perf_counter()
debug_checkpoint(
    "Step 6 average calculation start",
    hist_count=len(histlist),
)
aveDict.update(ave_per_bin_data(histlist, inpDict))
record_stage_time("Step 6 averages", stage_start)

# Parent and fine-bin pion-alignment maps are normal analysis artifacts.  The
# individual workflows append them as they are written; register their shared
# JSON/CSV store once here so the standard archive stage preserves provenance.
for alignment_artifact in inpDict.get("pion_component_alignment_artifacts", []):
    if alignment_artifact not in output_file_lst:
        output_file_lst.append(alignment_artifact)

if not selected_joint_d:
    sys.path.append("plotting")
    from binned import plot_binned

    stage_start = perf_counter()
    debug_checkpoint(
        "Step 6 plot_binned start",
        phi_settings=",".join(hist["phi_setting"] for hist in histlist),
    )
    plot_binned(t_bins, phi_bins, histlist, phisetlist, inpDict, yieldDict, ratioDict, aveDict)
    record_stage_time("Step 6 plot_binned", stage_start)
    #notify_email(email_address="trotta@cua.edu")

    if DEBUG:
        # Show plot pdf for each setting
        for hist in histlist:
            show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_averages_data_".format(hist["phi_setting"], ParticleType)))
    for hist in histlist:
        output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_averages_data_".format(hist["phi_setting"], ParticleType)))

    if DEBUG:
        # Show plot pdf for each setting
        for hist in histlist:
            show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_yield_data_".format(hist["phi_setting"], ParticleType)))
            show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_yield_simc_".format(hist["phi_setting"], ParticleType)))
    for hist in histlist:
        output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_yield_data_".format(hist["phi_setting"], ParticleType)))
        output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_yield_simc_".format(hist["phi_setting"], ParticleType)))

    if DEBUG:
        show_pdf_with_evince(outputpdf.replace("{}_".format(ParticleType),"{}_binned_".format(ParticleType)))
    output_file_lst.append(outputpdf.replace("{}_".format(ParticleType),"{}_binned_".format(ParticleType)))

# Save histograms to root file
# Check that root file doesnt already exist    
#if not os.path.exists(foutroot):
#if os.path.exists(foutroot):
stage_start = perf_counter()
root_file = open_root_file(foutroot, "UPDATE")
root_dir_cache = {}
for hist in histlist:
    print("\nSaving {} histograms to {}".format(hist["phi_setting"],foutroot))
    # Loop through all keggys,values of dictionary
    for i, (key, val) in enumerate(hist.items()):
        # Progress bar
        Misc.progressBar(i, len(hist.items())-1,bar_length=25)
        if "G_data_eff" in key:
            hist_to_root(val, root_file, "{}/data".format(hist["phi_setting"]), root_dir_cache)
        if is_hist(val):
            if "SIMC" in key:
                if "yield" in key:
                    continue
                elif "bin" in key:
                    continue
                elif "totevts" in key:
                    continue
                else:
                    hist_to_root(val, root_file, "{}/simc".format(hist["phi_setting"]), root_dir_cache)
            if "DATA" in key:
                if "yield" in key:
                    continue
                elif "bin" in key:
                    continue
                elif "totevts" in key:
                    continue
                else:
                    hist_to_root(val, root_file, "{}/data".format(hist["phi_setting"]), root_dir_cache)
            if "DUMMY" in key:
                hist_to_root(val, root_file, "{}/dummy".format(hist["phi_setting"]), root_dir_cache)

# Check if the file was opened successfully
if root_file.IsOpen():
    # Close the file
    root_file.Close()
    print("\nThe root file {} has been successfully closed.".format(foutroot))
else:
    print("\nError: Unable to close the root file {}.".format(foutroot))
record_stage_time("Step 6 ROOT histogram export", stage_start)
    
# Add root file with data histograms        
output_file_lst.append(foutroot)

# Check that root file doesnt already exist
#if not os.path.exists(foutjson):
#if os.path.exists(foutjson):
# Create combined dictionary of all non-histogram information        
combineDict = {}
combineDict.update({"inpDict" : inpDict})
tmp_lst = []
stage_start = perf_counter()
debug_checkpoint(
    "Step 6 JSON export start",
    foutjson=foutjson,
    hist_count=len(histlist),
)
for hist in histlist:
    print("\nSaving {} information to {}".format(hist["phi_setting"],foutjson))
    tmp_dict = {}
    for i, (key, val) in enumerate(hist.items()):
        # Progress bar
        Misc.progressBar(i, len(hist.items())-1,bar_length=25)
        if key.startswith("_"):
            continue
        if not is_root_obj(val):
            tmp_dict[key] = val
    tmp_lst.append(tmp_dict)
combineDict.update({ "histlist" : tmp_lst})

# Save combined dictionary to json file
# Open the file in write mode and use json.dump() to save the dictionary to JSON
with open(foutjson, 'w') as f_json:
    json.dump(json_ready_value(combineDict), f_json, default=custom_encoder)
output_file_lst.append(foutjson)
debug_file_status("Combined analysis JSON", foutjson)
record_stage_time("Step 6 JSON export", stage_start)

from physics_lists import create_lists
stage_start = perf_counter()
debug_checkpoint(
    "Step 6 create_lists start",
    output_artifacts=len(output_file_lst),
)
create_lists(aveDict, yieldDict, histlist, inpDict, phisetlist, output_file_lst)
record_stage_time("Step 6 create_lists", stage_start)

# Copy initial parameterization to specific particle type directory
debug_file_status(
    "Source parameterization before copy",
    '{}/src/models/par_{}_Q{}W{}'.format(LTANAPATH, pol_str, Q2.replace("p",""), W.replace("p","")),
)
copy_with_context(
    '{}/src/models/par_{}_Q{}W{}'.format(LTANAPATH, pol_str, Q2.replace("p",""), W.replace("p","")),
    '{}/src/{}/parameters/par.{}_Q{}W{}.dat'.format(LTANAPATH, ParticleType, pol_str, Q2.replace("p",""), W.replace("p","")),
    "Saving current parameterization",
)

# Copy input model to specific particle type directory
debug_file_status(
    "Source input model before copy",
    '{}/src/models/Q{}W{}.model'.format(LTANAPATH, Q2, W),
)
copy_with_context(
    '{}/src/models/Q{}W{}.model'.format(LTANAPATH, Q2, W),
    '{}/src/{}/functions/Q{}W{}.model'.format(LTANAPATH, ParticleType, Q2, W),
    "Saving input model",
)

# Save input model
output_file_lst.append('{}/functions/Q{}W{}.model'.format(ParticleType, Q2, W))

# ***Parameter file from last iteration!***
# ***These old parameters are needed for this iteration. See README for more info on procedure!***
old_param_file = '{}/src/{}/parameters/par.{}_Q{}W{}.dat'.format(LTANAPATH, ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""))
cut_summary_lst += "\n\nUnsep Parameterization for {}...\n".format(formatted_date)
debug_file_status("Old parameter file before summary read", old_param_file)
with open(old_param_file, 'r') as file:
    for line in file:
        cut_summary_lst += line

if inpDict.get("bg_optimization_report"):
    cut_summary_lst += "\n\n{}".format(inpDict["bg_optimization_report"])
        
print("\n\n")
print("="*25)
print("{} Epsilon Summary...".format(EPSSET.capitalize()),cut_summary_lst)
print("="*25)
inpDict["cut_summary_lst"] = cut_summary_lst

##############################
# Step 7 of the lt_analysis: #
##############################
'''
* Calculate error weighted average of data

* Calculate the unseparated cross section
'''

if EPSSET == "high":
    stage_start = perf_counter()
    debug_checkpoint(
        "Step 7 high-epsilon separation start",
        q2=Q2,
        w=W,
        particle=ParticleType,
    )
    
    zeroth_bundle = load_zeroth_iteration_input_bundle(
        OUTPATH,
        ParticleType,
        Q2,
        W,
        active_profile=inpDict.get("bg_active_profile"),
    ) or {}
    low_bundle_entry = zeroth_bundle.get("low", {})
    high_bundle_entry = zeroth_bundle.get("high", {})
    low_outfilename = low_bundle_entry.get("inp_dict", {}).get("OutFilename")
    if not low_outfilename:
        raise RuntimeError("Low-epsilon entry was not found in the 0th-iteration input bundle")

    low_ledger_path = get_correction_ledger_paths(
        OUTPATH,
        ParticleType,
        low_outfilename,
        active_profile=inpDict.get("bg_active_profile"),
    )["json_profile"]
    high_ledger_path = get_correction_ledger_paths(
        OUTPATH,
        ParticleType,
        OutFilename,
        active_profile=inpDict.get("bg_active_profile"),
    )["json_profile"]
    low_bg_opt_path = OUTPATH + "/" + "{}_{}_bg_opt_low.json".format(ParticleType, low_outfilename)
    high_bg_opt_path = OUTPATH + "/" + "{}_{}_bg_opt_high.json".format(ParticleType, OutFilename)

    with open(low_ledger_path, "r") as handle:
        low_ledger_payload = json.load(handle)
    with open(high_ledger_path, "r") as handle:
        high_ledger_payload = json.load(handle)
    with open(low_bg_opt_path, "r") as handle:
        low_bg_summary = json.load(handle)
    with open(high_bg_opt_path, "r") as handle:
        high_bg_summary = json.load(handle)

    # Save fortran scripts that contain iteration functional form of parameterization
    py_param = 'models/param_{}_{}.py'.format(ParticleType, pol_str)
    output_file_lst.append(py_param) 
    fort_xmodel = 'models/xmodel_{}_{}.f'.format(ParticleType, pol_str)
    output_file_lst.append(fort_xmodel)

    # Active scripts to make file selection dynamic
    # Needs to be done this way because of fortran compiler limitations
    py_param_active = 'models/param_active.py'
    fort_xmodel_active = 'models/xmodel_active.f'
    # \nCopying content of used models to actively used files
    copy_with_context(
        LTANAPATH+"/src/"+fort_xmodel,
        LTANAPATH+"/src/"+fort_xmodel_active,
        "Activating xmodel source",
    )
    copy_with_context(
        LTANAPATH+"/src/"+py_param,
        LTANAPATH+"/src/"+py_param_active,
        "Activating parameter model",
    )

    # Save python script that contain separated xsect models for lt script
    py_lt = 'models/lt_{}_{}.py'.format(ParticleType, pol_str)
    output_file_lst.append(py_lt)
    # Active scripts to make file selection dynamic
    # Needs to be done this way because of fortran compiler limitations
    py_lt_active = 'models/lt_active.py'
    # \nCopying content of used models to actively used files
    copy_with_context(
        LTANAPATH+"/src/"+py_lt,
        LTANAPATH+"/src/"+py_lt_active,
        "Activating LT fit model",
    )
    
    # run_xsect bash script calls average_kinematics.f to find error weighted average of data.
    # It then runs calc_xsect.f to find unseparated cross section as well as new set of parameters
    # if still iterating weights
    try: 
        # Run the xsect bash script to get ratio, average kinematics, xsects
        run_bash_script('{}/run_xsect.sh'.format(LTANAPATH), Q2, W, ParticleType, POL, str(inpDict["NumtBins"]), str(inpDict["NumPhiBins"]))        
    except Exception as e:
        print("1 ERROR: {}".format(e))
        sys.exit(2)

    if DEBUG:
        show_pdf_with_evince(OUTPATH+"/{}_lt_fit_Q{}W{}.pdf".format(ParticleType, Q2, W))
        show_pdf_with_evince(OUTPATH+"/{}_xsects_Q{}W{}.pdf".format(ParticleType, Q2, W))
    output_file_lst.append(OUTPATH+"/{}_xsects_Q{}W{}.pdf".format(ParticleType, Q2, W))
    output_file_lst.append(OUTPATH+"/{}_lt_fit_Q{}W{}.pdf".format(ParticleType, Q2, W))
    output_file_lst.append(f"{OUTPATH}/{ANATYPE}LT_Q{Q2.replace('.','p')}W{W.replace('.','p')}.csv")
    output_file_lst.append('models/lt_2D_fit.py')
    
    # Save new parameters and unsep values from current iteration
    # ***Old parameter file defined in step 7, the new parameter values are saved here!***
    # ***The old parameters, used for this iteration, are saved in the summary!***
    new_param_file = '{}/parameters/par.{}_Q{}W{}.dat'.format(ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""))
    output_file_lst.append(new_param_file) 
    sep_file = '{}/xsects/x_sep.{}_Q{}W{}.dat'.format(ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""))
    output_file_lst.append(sep_file)    
    unsep_lo_file = '{}/xsects/x_unsep.{}_Q{}W{}_{:.0f}.dat'.format(ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""), float(LOEPS)*100)
    output_file_lst.append(unsep_lo_file)
    unsep_hi_file = '{}/xsects/x_unsep.{}_Q{}W{}_{:.0f}.dat'.format(ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""), float(HIEPS)*100)
    output_file_lst.append(unsep_hi_file)
    unsep_file = '{}/xsects/unsep_Q{}W{}.csv'.format(ParticleType, Q2.replace("p",""), W.replace("p",""))
    output_file_lst.append(unsep_file)
    avek_file = '{}/averages/avek.Q{}W{}.dat'.format(ParticleType, Q2.replace("p",""), W.replace("p",""))
    output_file_lst.append(avek_file)
    aver_lo_file = '{}/averages/aver.{}_Q{}W{}_{:.0f}.dat'.format(ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""), float(LOEPS)*100)
    output_file_lst.append(aver_lo_file)
    aver_hi_file = '{}/averages/aver.{}_Q{}W{}_{:.0f}.dat'.format(ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""), float(HIEPS)*100)
    output_file_lst.append(aver_hi_file)    
    record_stage_time("Step 7 xsect separation", stage_start)

    stage_start = perf_counter()
    manifest_payload = build_frozen_manifest_payload(
        ParticleType,
        Q2,
        W,
        LOEPS,
        HIEPS,
        histlist,
        low_bg_summary,
        high_bg_summary,
        low_bundle_entry,
        high_bundle_entry,
        inpDict,
        LTANAPATH,
    )
    manifest_paths = write_frozen_manifest(
        OUTPATH,
        ParticleType,
        Q2,
        W,
        manifest_payload,
        active_profile=inpDict.get("bg_active_profile"),
    )
    if selected_joint_d:
        for settings in manifest_payload["joint_d_payloads"].values():
            for receipt in settings.values():
                if receipt["path"] not in output_file_lst: output_file_lst.append(receipt["path"])
        for name in ("joint_d_combined_ratios.npz","joint_d_average_kinematics.json","joint_d_unseparated.npz","joint_d_separated.npz"):
            output_file_lst.append(ParticleType+"/"+name)
        for filename in os.listdir(os.path.join(LTANAPATH,"src",ParticleType)):
            if filename.startswith("joint_d_setting_Q") and filename.endswith(".json"):
                output_file_lst.append(ParticleType+"/"+filename)
    for artifact in manifest_paths:
        if artifact not in output_file_lst:
            output_file_lst.append(artifact)

    epsilon_compare_payload = None
    if not selected_joint_d:
        epsilon_compare_payload = load_ledgers_and_compare(
            low_ledger_path,
            high_ledger_path,
            outpath=OUTPATH,
            particle_type=ParticleType,
            q2=Q2,
            w=W,
            active_profile=inpDict.get("bg_active_profile"),
        )
        validate_epsilon_compare(epsilon_compare_payload)
        for artifact in (
            analysis_artifact_paths["epsilon_compare_json"],
            analysis_artifact_paths["epsilon_compare_csv"],
            analysis_artifact_paths["epsilon_compare_json_profile"],
            analysis_artifact_paths["epsilon_compare_csv_profile"],
        ):
            if artifact not in output_file_lst:
                output_file_lst.append(artifact)

    systematics_payload = None
    if os.path.exists(analysis_artifact_paths["systematics_json"]):
        with open(analysis_artifact_paths["systematics_json"], "r") as handle:
            systematics_payload = json.load(handle)
    nonklambda_payload = None
    nonklambda_path = analysis_artifact_paths["nonklambda_json_profile"]
    if not os.path.exists(nonklambda_path):
        nonklambda_path = analysis_artifact_paths["nonklambda_json"]
    if os.path.exists(nonklambda_path):
        with open(nonklambda_path, "r") as handle:
            nonklambda_payload = json.load(handle)

    inpDict["convergence_status"] = "0th_iteration_complete"
    final_summary_payload = build_final_analysis_summary(
        manifest_payload,
        low_ledger_payload,
        high_ledger_payload,
        epsilon_compare_payload=epsilon_compare_payload,
        systematics_payload=systematics_payload,
        nonklambda_payload=nonklambda_payload,
        xsect_payload=collect_xsect_payload(OUTPATH, LTANAPATH, ParticleType, Q2, W, ANATYPE, POL),
        current_inp_dict=inpDict,
        manifest_path=manifest_paths[0],
    )
    final_summary_paths = write_final_analysis_summary(
        final_summary_payload,
        OUTPATH,
        ParticleType,
        Q2,
        W,
        active_profile=inpDict.get("bg_active_profile"),
    )
    for artifact in final_summary_paths:
        if artifact not in output_file_lst:
            output_file_lst.append(artifact)
    record_stage_time("Step 7 frozen-manifest/final-summary export", stage_start)
else:
    debug_checkpoint(
        "Step 7 skipped for low epsilon",
        epsset=EPSSET,
        outfilename=OutFilename,
    )
    
##############################
# Step 8 of the lt_analysis: #
##############################
'''
* Save all information for this iteration
'''

# Create a new directory for each iteration in cache
stage_start = perf_counter()
new_dir = "{}/{}/Q{}W{}/{}".format(TEMP_CACHEPATH, ParticleType.lower(), Q2, W, formatted_date)
create_dir(new_dir)
debug_checkpoint(
    "Step 8 cache/archive start",
    epsset=EPSSET,
    new_dir=new_dir,
    outpath=OUTPATH,
    output_artifact_count=len(output_file_lst),
)

if EPSSET == "high":
    
    print("\n\n")

    # Grab simc root file
    for hist in histlist:
        for eps in ["highe","lowe"]:
            f_simc_original_root = OUTPATH+"/Prod_Coin_{}.root".format(kinematics[0]+hist["phi_setting"].lower()+"_"+eps)
            f_simc_root = f"{OUTPATH}/{hist['phi_setting']}_{ParticleType}_Simc_Q{Q2}W{W}_{eps}.root"
            f_simc_original_hist = OUTPATH+"/Prod_Coin_{}.hist".format(kinematics[0]+hist["phi_setting"].lower()+"_"+eps)
            f_simc_hist = f"{OUTPATH}/{hist['phi_setting']}_{ParticleType}_Simc_Q{Q2}W{W}_{eps}.hist"            
            if os.path.exists(f_simc_original_root):
                output_file_lst.append(f_simc_original_root) 
            if os.path.exists(f_simc_root):
                output_file_lst.append(f_simc_root)                               
            if os.path.exists(f_simc_original_hist):
                output_file_lst.append(f_simc_original_hist) 
            if os.path.exists(f_simc_hist):
                output_file_lst.append(f_simc_hist)    

    # Update iteration file of dates
    f_path = "{}/{}_Q{}W{}_iter.dat".format(LTANAPATH,ParticleType,Q2,W)
    # Check if the file exists
    if os.path.exists(f_path):
        # If it exists, update it with the string
        with open(f_path, 'a') as file:
            file.write('\n'+formatted_date)
    else:
        # If not, create it and fill it with the string
        with open(f_path, 'x') as file:
            file.write(formatted_date)
                
    f_path_new = f_path.replace(LTANAPATH,new_dir).replace("iter","iter_0") # Zeroth iteration
    copy_with_context(
        f_path,
        f_path_new,
        "Archiving iteration stamp",
    )

support_prefix = f"{ParticleType}_xsect_support_Q{Q2}W{W}_"
for f in os.listdir(OUTPATH):
    if f.startswith(support_prefix) and f.endswith(".npz"):
        support_npz = os.path.join(OUTPATH, f)
        if support_npz not in output_file_lst:
            output_file_lst.append(support_npz)

for f in list(output_file_lst):
    if OUTPATH not in f or not f.endswith(".csv") or "_bg_opt_" not in os.path.basename(f):
        continue

    bg_opt_pdf_path = os.path.splitext(f)[0] + ".pdf"
    if bg_opt_pdf_path not in output_file_lst:
        output_file_lst.append(bg_opt_pdf_path)

    if not os.path.exists(f):
        print("\nWARNING: BG optimization CSV not found, skipping diagnostics PDF regeneration: {}".format(f))
        continue

    if os.path.exists(bg_opt_pdf_path):
        continue

    try:
        print("\n[BG OPT] Regenerating missing diagnostics PDF {} from {}".format(bg_opt_pdf_path, f))
        plot_bg_optimization_diagnostics(f, bg_opt_pdf_path)
    except Exception as exc:
        print("\nWARNING: Failed to regenerate BG optimization diagnostics PDF {}: {}".format(bg_opt_pdf_path, exc))

for f in output_file_lst:
    if OUTPATH in f:
        if not os.path.exists(f):
            print("\nWARNING: Output artifact not found, skipping copy: {}".format(f))
            continue
        if ".pdf" in f:
            create_dir(new_dir+"/plots")
            f_new = f.replace(OUTPATH,new_dir+"/plots")
            copy_with_context(f, f_new, "Caching PDF artifact")
        if ".json" in f:
            create_dir(new_dir+"/json")
            f_new = f.replace(OUTPATH,new_dir+"/json")
            copy_with_context(f, f_new, "Caching JSON artifact")
        if ".csv" in f:
            create_dir(new_dir+"/csv")
            f_new = f.replace(OUTPATH,new_dir+"/csv")
            copy_with_context(f, f_new, "Caching CSV artifact")
        if ".root" in f:
            create_dir(new_dir+"/root")
            f_new = f.replace(OUTPATH,new_dir+"/root")
            copy_with_context(f, f_new, "Caching ROOT artifact")
        if ".hist" in f:
            create_dir(new_dir+"/root")
            f_new = f.replace(OUTPATH,new_dir+"/root")
            copy_with_context(f, f_new, "Caching HIST artifact")
        if ".npz" in f:
            create_dir(new_dir+"/root")
            f_new = f.replace(OUTPATH,new_dir+"/root")
            copy_with_context(f, f_new, "Caching NPZ artifact")
    elif "{}/".format(ParticleType) in f:
        src_path = LTANAPATH+"/src/"+f
        if not os.path.exists(src_path):
            print("\nWARNING: Source artifact not found, skipping copy: {}".format(src_path))
            continue
        f_arr = f.split("/")
        f_tmp = f_arr.pop()
        if len(f_arr) > 1:
            for f_dir in f_arr:
                if "{}".format(ParticleType) not in f_dir:
                    create_dir(new_dir+"/"+f_dir)
                    f_new = new_dir+"/"+f_dir+"/"+f_tmp    
                    copy_with_context(src_path, f_new, "Caching source artifact")
        else:
            f_new = new_dir+"/"+f_tmp
            copy_with_context(src_path, f_new, "Caching source artifact")
    else:
        src_path = LTANAPATH+"/src/"+f
        if not os.path.exists(src_path):
            print("\nWARNING: Source artifact not found, skipping copy: {}".format(src_path))
            continue
        f_new = new_dir
        copy_with_context(src_path, f_new, "Caching source artifact")
    
# Need summary for both high and low eps.
# All others should be saved once both are complete
summary_output_path = new_dir+'/{}_{}_summary_{}.txt'.format(ParticleType,OutFilename,formatted_date)
debug_checkpoint(
    "Step 8 summary write start",
    summary_output_path=summary_output_path,
)
with open(summary_output_path, 'w') as file:
    file.write(inpDict["cut_summary_lst"])
debug_file_status("Summary text output", summary_output_path)
record_stage_time("Step 8 cache/archive copy", stage_start)
print_timing_summary()

'''
for hist in histlist:
    key_str = ', '.join(hist.keys())
    print("{} keys: {}".format(hist["phi_setting"],key_str))
'''    

'''
if EPSSET == "high":
    print("\n\n\nWould you like to save iteration to cache?")
    if request_yn_response(string=f"Updating {new_dir_cache} with {new_dir}..."):
        # List the contents of new_dir
        files = os.listdir(new_dir + '/')
        # Split into directories and files
        directories = [f for f in files if os.path.isdir(os.path.join(new_dir, f))]
        only_files = [f for f in files if not os.path.isdir(os.path.join(new_dir, f))]
        # Collect all files recursively from directories of directories
        all_files = []
        for directory in directories:
            directory_path = os.path.join(new_dir, directory)
            for subdir, _, subfiles in os.walk(directory_path):
                for file in subfiles:
                    all_files.append(os.path.join(subdir, file))
        # Combine the files and top-level files into f_str
        all_files.extend([os.path.join(new_dir, file) for file in only_files])
        f_str = " ".join(all_files)
        # Attempt to retrieve file from cache
        subprocess.call(f"jput -r {new_dir} {new_dir_cache} {f_str}", shell=True) # HERE!!!!!!
    else:
        print("Cache not updated! Exiting without saving...")
        sys.exit(2)
'''
