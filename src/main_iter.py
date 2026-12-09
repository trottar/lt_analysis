#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2025-04-17 16:17:06 trottar"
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
import sys, math, os, subprocess
from array import array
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
from utility import open_root_file, show_pdf_with_evince, create_dir, is_root_obj, is_hist, hist_to_root, last_iter, get_histogram, hist_in_dir, custom_encoder, notify_email, request_yn_response, run_bash_script
from background_config import (
    resolve_analysis_runtime_config,
    resolve_particle_subtraction_mode,
    resolve_simc_pion_component_files,
    resolve_simc_tree_name,
)
from frozen_manifest import (
    get_analysis_artifact_paths,
    get_correction_ledger_paths,
    get_iteration_manifest_hash_policy,
    load_or_reconstruct_frozen_manifest,
    read_interval_file,
    validate_iteration_inputs_against_manifest,
)
from write_final_analysis_summary import (
    build_final_analysis_summary,
    collect_xsect_payload,
    write_final_analysis_summary,
)

##################################################################################################################################################
# Check the number of arguments provided to the script

if len(sys.argv)-1!=13:
    print("!!!!! ERROR !!!!!\n Expected 13 arguments\n Usage is with - KIN W Q2 LOEPS HIEPS ParticleType EPSSET POL OutFilename formatted_date NumtBins NumPhiBins inp_debug\n!!!!! ERROR !!!!!")
    sys.exit(1)

##################################################################################################################################################    

# Input params
kinematics = sys.argv[1].split("_")
W = sys.argv[2]
Q2 = sys.argv[3]
LOEPS = sys.argv[4]
HIEPS = sys.argv[5]
ParticleType = sys.argv[6]
EPSSET = sys.argv[7]
POL = sys.argv[8]
OutFilename = sys.argv[9]
formatted_date = sys.argv[10]
analysis_runtime_config = resolve_analysis_runtime_config(Q2, W)


def _resolve_legacy_bin_count(raw_value, config_key):
    expected = int(analysis_runtime_config[config_key])
    if str(raw_value).strip() == "__CONFIG__":
        return expected
    value = int(raw_value)
    if value != expected:
        raise ValueError(
            "Deprecated positional {}={} conflicts with authoritative configuration value {}".format(
                config_key, raw_value, expected
            )
        )
    return value


NumtBins = _resolve_legacy_bin_count(sys.argv[11], "num_t_bins")
NumPhiBins = _resolve_legacy_bin_count(sys.argv[12], "num_phi_bins")
inp_debug =  sys.argv[13]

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

TEMP_CACHEPATH=f"{OUTPATH}/cache_transfer"

foutroot = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".root"
fouttxt  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".txt"
foutjson  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".json"
outputpdf  = OUTPATH + "/" + ParticleType + "_" + OutFilename + ".pdf"

output_file_lst = []
output_file_lst.append("utility/background_config.py")
analysis_artifact_paths = get_analysis_artifact_paths(OUTPATH, ParticleType, Q2, W)

################################################################################################################################################    
ROOT.gROOT.SetBatch(ROOT.kTRUE) # Set ROOT to batch mode explicitly, does not splash anything to screen
###############################################################################################################################################

analysis_start_time = perf_counter()
stage_timings = []
timing_summary_printed = False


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

################################
# Step 1-4 of the lt_analysis: #
################################
'''
* Analysis already done for data, see main.py

* Here is just appending files to list so it can be copied to iteration in cache

* Need to read in previous iteration histograms, information, etc.

'''
    
# Find last iteration, based of closest date
stage_start = perf_counter()
f_iter = "{}/{}_Q{}W{}_iter.dat".format(LTANAPATH,ParticleType,Q2,W)
closest_date = last_iter(f_iter, formatted_date)
print("\n\n")
print("="*50)
print("The last iteration was",closest_date)
# Get the total number of lines in the file
with open(f_iter, 'r') as file:
    iter_num = len(file.readlines())
print("\n\tIteration number", iter_num)
print("="*50)
print("\n\n")

prev_iter_dir_cache = "{}/{}/{}/Q{}W{}/{}".format(CACHEPATH, USER, ParticleType.lower(), Q2, W, closest_date)
prev_iter_dir = "{}/{}/Q{}W{}/{}".format(TEMP_CACHEPATH, ParticleType.lower(), Q2, W, closest_date)
'''
if EPSSET == "low":
    # Save this as the directory to grab further information
    print("\nCopying {} to {}".format(prev_iter_dir_cache, prev_iter_dir))
    shutil.copytree(prev_iter_dir_cache, prev_iter_dir, symlinks=False, ignore=None, dirs_exist_ok=False)
'''

if not os.path.exists(prev_iter_dir):
    print("\n\n\tERROR: {} does not exist...".format(prev_iter_dir))
    sys.exit(2)

support_prefix = f"{ParticleType}_xsect_support_Q{Q2}W{W}_"
copied_support_files = set()
for support_dir in [os.path.join(prev_iter_dir, "root"), prev_iter_dir]:
    if not os.path.isdir(support_dir):
        continue
    for f in os.listdir(support_dir):
        if f.startswith(support_prefix) and f.endswith(".npz") and f not in copied_support_files:
            support_path = os.path.join(support_dir, f)
            print("\nCopying {} to {}".format(support_path, OUTPATH))
            shutil.copy(support_path, OUTPATH)
            copied_support_files.add(f)

for artifact_subdir in ["json", "csv"]:
    src_dir = os.path.join(prev_iter_dir, artifact_subdir)
    if not os.path.isdir(src_dir):
        continue
    for f in os.listdir(src_dir):
        src_path = os.path.join(src_dir, f)
        if os.path.isfile(src_path):
            print("\nCopying {} to {}".format(src_path, OUTPATH))
            shutil.copy(src_path, OUTPATH)
            copied_path = os.path.join(OUTPATH, f)
            if copied_path not in output_file_lst:
                output_file_lst.append(copied_path)

if EPSSET == "low":
    # Copy all files from previous iteration to OUTPATH to assure consistency
    # List all files in the source directory
    files = os.listdir(prev_iter_dir+'/')
    for f in files:
        if ".txt" not in f and ".npz" not in f and not os.path.isdir(prev_iter_dir+'/'+f) and '.py' not in f and '.f' not in f and 'iter' not in f:
            print("\nCopying {} to {}".format(prev_iter_dir+'/'+f, '{}/src/{}/'.format(LTANAPATH, ParticleType)))
            shutil.copy(prev_iter_dir+'/'+f, '{}/src/{}/'.format(LTANAPATH, ParticleType))
    files = os.listdir(prev_iter_dir+'/averages/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/averages/'+f, '{}/src/{}/averages/'.format(LTANAPATH, ParticleType)))
        shutil.copy(prev_iter_dir+'/averages/'+f, '{}/src/{}/averages/'.format(LTANAPATH, ParticleType))
    files = os.listdir(prev_iter_dir+'/kindata/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/kindata/'+f, '{}/src/{}/kindata/'.format(LTANAPATH, ParticleType)))
        shutil.copy(prev_iter_dir+'/kindata/'+f, '{}/src/{}/kindata/'.format(LTANAPATH, ParticleType))
    files = os.listdir(prev_iter_dir+'/parameters/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/parameters/'+f, '{}/src/{}/parameters/'.format(LTANAPATH, ParticleType)))
        shutil.copy(prev_iter_dir+'/parameters/'+f, '{}/src/{}/parameters/'.format(LTANAPATH, ParticleType))
    files = os.listdir(prev_iter_dir+'/xsects/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/xsects/'+f, '{}/src/{}/xsects/'.format(LTANAPATH, ParticleType)))
        shutil.copy(prev_iter_dir+'/xsects/'+f, '{}/src/{}/xsects/'.format(LTANAPATH, ParticleType))
    files = os.listdir(prev_iter_dir+'/yields/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/yields/'+f, '{}/src/{}/yields/'.format(LTANAPATH, ParticleType)))
        shutil.copy(prev_iter_dir+'/yields/'+f, '{}/src/{}/yields/'.format(LTANAPATH, ParticleType))
    #print("\nCopying {} to {}".format(prev_iter_dir+'/lt_2D_fit.py', '{}/src/models/lt_2D_fit.py'.format(LTANAPATH)))
    #shutil.copy(prev_iter_dir+'/lt_2D_fit.py', '{}/src/models/lt_2D_fit.py'.format(LTANAPATH))
    # *********** Need to convert to implicit
    #print("\nCopying {} to {}".format(prev_iter_dir+'/lt_kaon_pl.py', '{}/src/models/lt_kaon_pl.py'.format(LTANAPATH)))
    #shutil.copy(prev_iter_dir+'/lt_kaon_pl.py', '{}/src/models/lt_kaon_pl.py'.format(LTANAPATH))
    #print("\nCopying {} to {}".format(prev_iter_dir+'/param_kaon_pl.py', '{}/src/models/param_kaon_pl.py'.format(LTANAPATH)))
    #shutil.copy(prev_iter_dir+'/param_kaon_pl.py', '{}/src/models/param_kaon_pl.py'.format(LTANAPATH))
    #print("\nCopying {} to {}".format(prev_iter_dir+'/xmodel_kaon_pl.f', '{}/src/models/xmodel_kaon_pl.f'.format(LTANAPATH)))
    #shutil.copy(prev_iter_dir+'/xmodel_kaon_pl.f', '{}/src/models/xmodel_kaon_pl.f'.format(LTANAPATH))
    files = os.listdir(prev_iter_dir+'/root/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/root/'+f, OUTPATH))
        shutil.copy(prev_iter_dir+'/root/'+f, OUTPATH)
    files = os.listdir(prev_iter_dir+'/json/')
    for f in files:
        print("\nCopying {} to {}".format(prev_iter_dir+'/json/'+f, OUTPATH))
        shutil.copy(prev_iter_dir+'/json/'+f, OUTPATH)
        
prev_iter_root = foutroot.replace(OUTPATH,prev_iter_dir+"/root")
prev_iter_json = foutjson.replace(OUTPATH,prev_iter_dir+"/json")
manifest_path_prev, manifest_payload_prev, manifest_reconstructed = load_or_reconstruct_frozen_manifest(
    prev_iter_dir,
    ParticleType,
    Q2,
    W,
)
if manifest_reconstructed:
    print("[ITER] Using reconstructed frozen manifest from cached artifacts")
manifest_active_profile = manifest_payload_prev.get("active_profile")
analysis_artifact_paths = get_analysis_artifact_paths(
    OUTPATH,
    ParticleType,
    Q2,
    W,
    active_profile=manifest_active_profile,
)
correction_ledger_paths_prev = [
    os.path.join(prev_iter_dir, "json", filename)
    for filename in os.listdir(os.path.join(prev_iter_dir, "json"))
    if filename.endswith("_correction_ledger.json")
]
if not correction_ledger_paths_prev:
    print(
        "\nWARNING: No correction ledger JSON files were found in {}. "
        "Continuing with legacy cached iteration artifacts.".format(
            os.path.join(prev_iter_dir, "json")
        )
    )
support_npz_paths_prev = []
for support_dir in [os.path.join(prev_iter_dir, "root"), prev_iter_dir]:
    if not os.path.isdir(support_dir):
        continue
    for filename in os.listdir(support_dir):
        if (filename.startswith(support_prefix) or (manifest_payload_prev.get("joint_d_selection") and filename.startswith("joint_d_"))) and filename.endswith(".npz"):
            support_npz_paths_prev.append(os.path.join(support_dir, filename))
if not support_npz_paths_prev:
    raise FileNotFoundError("No xsect-support NPZ files were found in {}".format(prev_iter_dir))

# Redefine dictionaries from old iteration information, see main.py
with open(prev_iter_json, 'r') as f:
    prev_iter_combineDict = json.load(f)

inpDict = prev_iter_combineDict["inpDict"]
from background_config import resolve_joint_d_selection
if ("joint_d_selection" in inpDict or resolve_joint_d_selection()["estimator"]=="joint_d"):
    if inpDict.get("joint_d_selection")!=resolve_joint_d_selection():
        raise ValueError("selected iteration requires matching explicit estimator/profile/draw configuration")

histlist = prev_iter_combineDict["histlist"]
if "joint_d_selection" in inpDict:
    from frozen_manifest import bind_joint_d_cached_payloads
    bind_joint_d_cached_payloads(manifest_payload_prev,histlist,prev_iter_dir)

# Carry forward newer shift metadata safely when reading older cached iterations.
inpDict.setdefault("mm_shift_summary", {})
inpDict.setdefault("t_shift_summary", {})
inpDict.setdefault("shift_mode", "raw")
inpDict["particle_subtraction_mode"] = resolve_particle_subtraction_mode()
inpDict["simc_tree_name"] = resolve_simc_tree_name(inpDict)
inpDict["simc_pion_component_files"] = resolve_simc_pion_component_files(inpDict)

# Add closest and formatted dates to inpDict (used in plot comparison)
inpDict["OutFilename"] = OutFilename
inpDict["NumtBins"] = int(NumtBins)
inpDict["NumPhiBins"] = int(NumPhiBins)
inpDict["closest_date"] = closest_date
inpDict["formatted_date"] = formatted_date
inpDict["iter_num"] = iter_num

# Copy input model to specific particle type directory
print("\nCopying {} to {}".format('{}/src/models/Q{}W{}.model'.format(LTANAPATH, Q2, W), '{}/src/{}/functions/Q{}W{}.model'.format(LTANAPATH, ParticleType, Q2, W)))
shutil.copy('{}/src/models/Q{}W{}.model'.format(LTANAPATH, Q2, W), '{}/src/{}/functions/Q{}W{}.model'.format(LTANAPATH, ParticleType, Q2, W))

# Save input model
output_file_lst.append('{}/functions/Q{}W{}.model'.format(ParticleType, Q2, W))
record_stage_time("Iteration previous-output setup", stage_start)

validation_start = perf_counter()
t_bin_interval_relpath = "{}/t_bin_interval_Q{}W{}".format(ParticleType, Q2.replace("p",""), W.replace("p",""))
phi_bin_interval_relpath = "{}/phi_bin_interval_Q{}W{}".format(ParticleType, Q2.replace("p",""), W.replace("p",""))
if t_bin_interval_relpath not in output_file_lst:
    output_file_lst.append(t_bin_interval_relpath)
if phi_bin_interval_relpath not in output_file_lst:
    output_file_lst.append(phi_bin_interval_relpath)

t_bin_interval_path = "{}/src/{}".format(LTANAPATH, t_bin_interval_relpath)
phi_bin_interval_path = "{}/src/{}".format(LTANAPATH, phi_bin_interval_relpath)
try:
    t_bins = read_interval_file(t_bin_interval_path)
except FileNotFoundError:
    print("{} not found...".format(t_bin_interval_path))
    sys.exit(2)
except Exception as exc:
    print("Error reading {}... {}".format(t_bin_interval_path, exc))
    sys.exit(2)

try:
    phi_bins = read_interval_file(phi_bin_interval_path)
except FileNotFoundError:
    print("{} not found...".format(phi_bin_interval_path))
    sys.exit(2)
except Exception as exc:
    print("Error reading {}... {}".format(phi_bin_interval_path, exc))
    sys.exit(2)

for hist in histlist:
    hist["t_bins"] = t_bins
    hist["phi_bins"] = phi_bins

frozen_num_t_bins = len(t_bins) - 1
frozen_num_phi_bins = len(phi_bins) - 1
if inpDict.get("NumtBins") != frozen_num_t_bins or inpDict.get("NumPhiBins") != frozen_num_phi_bins:
    print(
        "[ITER] Using frozen manifest bin counts: NumtBins={} NumPhiBins={} "
        "(requested {} / {})".format(
            frozen_num_t_bins,
            frozen_num_phi_bins,
            inpDict.get("NumtBins"),
            inpDict.get("NumPhiBins"),
        )
    )
inpDict["NumtBins"] = frozen_num_t_bins
inpDict["NumPhiBins"] = frozen_num_phi_bins

strict_hash_paths, warn_only_hash_paths = get_iteration_manifest_hash_policy("src/main_iter.py")
try:
    validate_iteration_inputs_against_manifest(
        manifest_payload_prev,
        inpDict,
        t_bins,
        phi_bins,
        LTANAPATH,
        manifest_path=manifest_path_prev,
        required_paths=[
            manifest_path_prev,
            prev_iter_root,
            prev_iter_json,
            *correction_ledger_paths_prev,
            *support_npz_paths_prev,
        ],
        strict_hash_paths=strict_hash_paths,
        warn_only_hash_paths=warn_only_hash_paths,
    )
except (FileNotFoundError, ValueError) as exc:
    print("\n" + "=" * 72)
    print("FROZEN MANIFEST VALIDATION FAILED")
    print("=" * 72)
    print("Manifest: {}".format(manifest_path_prev))
    print("Cached iteration directory: {}".format(prev_iter_dir))
    print("")
    print(exc)
    print("=" * 72)
    sys.exit(2)
if manifest_path_prev not in output_file_lst:
    output_file_lst.append(os.path.join(OUTPATH, os.path.basename(manifest_path_prev)))
record_stage_time("Iteration frozen-contract validation", validation_start)

if EPSSET == "low":
    stage_start = perf_counter()
#if EPSSET == "low":
    # Save python script that contain separated xsect models for xfit script
    py_xfit = 'models/xfit_{}_{}.py'.format(ParticleType, pol_str)
    output_file_lst.append(py_xfit)

    # Active scripts to make file selection dynamic
    # Needs to be done this way because of fortran compiler limitations
    py_xfit_active = 'models/xfit_active.py'
    # Copying content of used models to actively used files
    print("\nCopying {} to {}".format(LTANAPATH+"/src/"+py_xfit, LTANAPATH+"/src/"+py_xfit_active))
    shutil.copy(LTANAPATH+"/src/"+py_xfit, LTANAPATH+"/src/"+py_xfit_active)
    
    # Run weight iteration script for optimizing parameterization
    sys.path.append("models")
    from xfit_in_t import x_fit_in_t
    x_fit_in_t(ParticleType, pol_str, closest_date, Q2, W, inpDict, output_file_lst)
    if DEBUG:
        show_pdf_with_evince(OUTPATH+"/{}_xfit_in_t_Q{}W{}*.pdf".format(ParticleType, Q2, W))
    record_stage_time("Iteration x_fit_in_t optimization", stage_start)

# ***Parameter file for new iteration!***
# ***These parameters are newly generated for this iteration above. See README for more info on procedure!***
new_param_file = '{}/src/{}/parameters/par.{}_Q{}W{}.dat'.format(LTANAPATH, ParticleType, pol_str, Q2.replace("p",""), W.replace("p",""))

# Create a new directory for each iteration in cache
# ***Moved up in procedure vs main.py since required for weight iteration***
new_dir_cache = "{}/{}/{}/Q{}W{}/{}".format(CACHEPATH, USER, ParticleType.lower(), Q2, W, formatted_date)
new_dir = "{}/{}/Q{}W{}/{}".format(TEMP_CACHEPATH, ParticleType.lower(), Q2, W, formatted_date)
create_dir(new_dir)

create_dir(new_dir+"/parameters")
print("\nCopying {} to {}".format(new_param_file, '{}/parameters/par.{}_Q{}W{}.dat'.format(new_dir, pol_str, Q2.replace("p",""), W.replace("p",""))))
shutil.copy(new_param_file, '{}/parameters/par.{}_Q{}W{}.dat'.format(new_dir, pol_str, Q2.replace("p",""), W.replace("p","")))\

prev_root_file = open_root_file(prev_iter_root, "READ")
# Grab weight from previous iteration
for hist in histlist:
    hist.update(hist_in_dir(prev_root_file, "{}/data".format(hist["phi_setting"])))
    hist.update(hist_in_dir(prev_root_file, "{}/dummy".format(hist["phi_setting"])))
    
sys.path.append("binning")
from find_bins import check_bins

print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)
print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)

stage_start = perf_counter()
if resolve_joint_d_selection(inpDict)["estimator"] != "joint_d":
    check_bins(histlist, inpDict)
record_stage_time("Step 4 bin finding/check total", stage_start)
print("\n")
print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)
print(f"{chr(sum(range(ord(min(str(not()))))))}"*25)

phisetlist = []
for hist in histlist:
    phisetlist.append(hist["phi_setting"])

# Add root file with cut data and dummy
for d in ["Dummy", "Data"]:
    for phiset in phisetlist:
        output_file_lst.append(f"{OUTPATH}/{phiset}_{ParticleType}_Analysed_{d}_Q{Q2}W{W}_{EPSSET}e.root")
    
for phiset in phisetlist:
    output_file_lst.append(OUTPATH+"/{}_{}_diamond_{}.pdf".format(phiset, ParticleType, 'Q'+Q2+'W'+W))
        
for hist in histlist:
    output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_rand_sub_".format(hist["phi_setting"],ParticleType)))
    
'''
EXAMPLE: How to get histograms from previous iteration

# Open the ROOT file, must pass open root file so object exists here and in function
prev_root_file = open_root_file(prev_iter_root, "READ")
# Grab weight from previous iteration
iter_weight = get_histogram(prev_root_file, "{}/simc".format(hist["phi_setting"]), "H_Weight_SIMC")
'''
    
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
** Run SIMC with this new cross section. There is no need to rerun SIMC from this point on unless model functional
   form changes.
** Run this script (i.e. src/main.py) for first iteration. This will generate json and root file with data info
   and current simc info. It will generate new parameters (located src/<PID>/parameters/par.<pol>_<Q2>.dat) from
   calc_xsect.f script.
** With these new parameters, you will be prompted if you would like to rerun script. Keep rerunning until ratio of
   data/simc yields start to approach unity. Once they approach unity, the correct parameterization has been found.
   If after many iterations, things don't improve, the functional form (i.e. defined in physics_iterate.f and in
   src/models/param*.f and src/models/xmodel*.f) may need to be changed. Make sure to change these across all files.
** Once unseparated cross sections are achieved with good parameterization, cross section separation can be performed.

'''

print("\n\n")

# ***Removed effective charge calculation since it is grabbed from prev iter***

# ***Moved from main.py location below because needed for weight iteration***
# Save fortran scripts that contain iteration functional form of parameterization
py_param = 'models/param_{}_{}.py'.format(ParticleType, pol_str)
output_file_lst.append(py_param)

# Active scripts to make file selection dynamic
# Needs to be done this way because of fortran compiler limitations
py_param_active = 'models/param_active.py'
# \nCopying content of used models to actively used files
print("\nCopying {} to {}".format(LTANAPATH+"/src/"+py_param, LTANAPATH+"/src/"+py_param_active))    
shutil.copy(LTANAPATH+"/src/"+py_param, LTANAPATH+"/src/"+py_param_active)

sys.path.append("simc_ana")
from iter_weight import iter_weight
from compare_simc_iter import compare_simc
sys.path.append("utility")
from pion_component_shapes import (
    attach_pion_component_payload,
    load_kaon_simc_sigma0_shape,
    load_setting_pion_component_shapes,
)
sys.path.append("plotting")
from pion_component_backgrounds import plot_pion_component_background_payload

if inpDict.get("particle_subtraction_mode") == "simc_shape_components":
    stage_start = perf_counter()
    for hist in histlist:
        setting_start = perf_counter()
        component_payload = load_setting_pion_component_shapes(
            inpDict,
            hist["phi_setting"],
            particle_type=ParticleType,
            t_bins=hist.get("t_bins"),
            phi_bins=hist.get("phi_bins"),
            context="main_iter_step5_pre_compare",
        )
        attach_pion_component_payload(hist, component_payload)
        kaon_sigma0_payload = None
        if ParticleType == "kaon":
            sigma0_root = (((inpDict.get("background_samples") or {}).get("by_phi") or {}).get(hist["phi_setting"], {}) or {}).get("sigma0", {}).get("root")
            kaon_sigma0_payload = load_kaon_simc_sigma0_shape(
                sigma0_root,
                inpDict,
                hist["phi_setting"],
                t_bins=hist.get("t_bins"),
                phi_bins=hist.get("phi_bins"),
                context="main_iter_step5_pre_compare_sigma0",
            )
        hist["_simc_kaon_sigma0_shape_payload"] = kaon_sigma0_payload
        record_stage_time(
            "Step 5 pion component shapes {}".format(hist["phi_setting"]),
            setting_start,
        )
    record_stage_time("Step 5 pion component shapes total", stage_start)

    stage_start = perf_counter()
    for hist in histlist:
        setting_start = perf_counter()
        component_plot_path = os.path.join(
            OUTPATH,
            "{}_{}_pion_component_bg_{}.pdf".format(
                hist["phi_setting"],
                ParticleType,
                OutFilename,
            ),
        )
        created_plot = plot_pion_component_background_payload(
            hist.get("_simc_pion_component_payload"),
            hist["phi_setting"],
            inpDict,
            component_plot_path,
            kaon_sigma0_payload=hist.get("_simc_kaon_sigma0_shape_payload"),
        )
        if created_plot:
            output_file_lst.append(created_plot)
            if DEBUG:
                show_pdf_with_evince(created_plot)
        record_stage_time(
            "Step 5 pion component background plot {}".format(hist["phi_setting"]),
            setting_start,
        )
    record_stage_time("Step 5 pion component background plots total", stage_start)

# Upate hist dictionary with effective charge and simc histograms
iter_stage_start = perf_counter()
compare_stage_start = perf_counter()
for hist in histlist:
    if iter_num > 1:
        # SIMC file with weight from last iteration
        old_simc_root = f"{prev_iter_dir}/root/{hist['phi_setting']}_{ParticleType}_Simc_Q{Q2}W{W}_{EPSSET}e_iter_{iter_num-1}.root"
    else:
        # SIMC file with weight from last iteration
        old_simc_root = f"{prev_iter_dir}/root/{hist['phi_setting']}_{ParticleType}_Simc_Q{Q2}W{W}_{EPSSET}e.root"
    # Copying previous iteration root file to new iteration's directory (variable redefined and naming fixed after weight applied)
    new_simc_root = old_simc_root.replace(closest_date, formatted_date)
    old_simc_hist = f"{prev_iter_dir}/root/{hist['phi_setting']}_{ParticleType}_Simc_Q{Q2}W{W}_{EPSSET}e.hist"
    new_simc_hist = old_simc_hist.replace(closest_date, formatted_date)
    # ***Create root directory here since it is used for weight iteration***
    create_dir(new_dir+"/root")
    # Make sure old simc root file exists
    if os.path.exists(old_simc_root):
        # Copy to new iteration so and then edit the weight
        print("\nCopying {} to {}".format(old_simc_root, new_simc_root))
        shutil.copy(old_simc_root,new_simc_root)
        shutil.copy(old_simc_hist,new_simc_hist)
        # Make sure new simc root file exists
        if os.path.exists(new_simc_root):
            # Function to calculation new weight and apply it to simc root file 
            setting_start = perf_counter()
            iter_weight(new_param_file, new_simc_root, inpDict, hist["phi_setting"])
            record_stage_time("Step 5 iter_weight {}".format(hist["phi_setting"]), setting_start)
            if iter_num > 1:
                # SIMC file with weight from last iteration
                new_simc_root = new_simc_root.replace("iter_{}".format(iter_num-1),"iter_{}".format(iter_num))
            else:
                # SIMC file with weight from last iteration
                new_simc_root = new_simc_root.replace(".root","_iter_{}.root".format(iter_num))
            setting_start = perf_counter()
            hist.update(compare_simc(new_simc_root, hist, inpDict))
            record_stage_time("Step 5 compare_simc {}".format(hist["phi_setting"]), setting_start)
        else:
            print("ERROR: {} not properly copied to {}".format(old_simc_root, new_simc_root))
            sys.exit(2)
record_stage_time("Step 5 iter_weight total", iter_stage_start)
record_stage_time("Step 5 compare_simc total", compare_stage_start)
            
if DEBUG:
    # Show plot pdf for each setting
    for hist in histlist:        
        show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_simc_".format(hist["phi_setting"],ParticleType)))
for hist in histlist:
    output_file_lst.append(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_simc_".format(hist["phi_setting"],ParticleType)))

print("\n\n")
sys.path.append("plotting")
from iter_check import plot_iteration

# Comparison plots of 0th to current iteration
stage_start = perf_counter()
plot_iteration(histlist, phisetlist, inpDict)
record_stage_time("Step 5 iter_check plots", stage_start)

for hist in histlist:
    print("\n\n{} data total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_DATA"]))
    print("{} dummy total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_DUMMY"]))
    print("{} simc weighted total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_SIMC"]))
    print("{} simc unweighted total number of events: {:.3e}".format(hist["phi_setting"], hist["NumEvts_MM_unweighted_SIMC"]))
    print("\n\n{} data normalization: {:.3e}".format(hist["phi_setting"], hist["normfac_data"]))
    print("{} dummy normalization: {:.3e}".format(hist["phi_setting"], hist["normfac_dummy"]))
    print("{} simc normalization: {:.3e}".format(hist["phi_setting"], hist["normfac_simc"]))

if DEBUG:
    show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_simc_".format(ParticleType,formatted_date)))
#show_pdf_with_evince(outputpdf.replace("{}_FullAnalysis_".format(ParticleType),"{}_{}_simc_".format(ParticleType,formatted_date)))

from data_vs_simc import plot_data_vs_simc

# Variable defines string of cuts applied during analysis
stage_start = perf_counter()
cut_summary_lst = ("Joint D selected; experimental populations/realizations remain frozen."
    if resolve_joint_d_selection(inpDict)["estimator"] == "joint_d" else plot_data_vs_simc(t_bins, phi_bins, histlist, phisetlist, inpDict))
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

# ***Grabbing data yield and average values from previous iteration rather than rebinning***
sys.path.append("binning")
from calculate_yield import grab_yield_data, find_yield_simc
from xsect_support import write_xsect_support

yieldDict = {}
stage_start = perf_counter()
yieldDict.update(grab_yield_data(histlist, phisetlist, inpDict))
record_stage_time("Step 6 data yields", stage_start)
print("[XSECT SUPPORT][main_iter] iter_num={}, EPSSET={}, Q2={}, W={}".format(iter_num, inpDict["EPSSET"], Q2, W))
stage_start = perf_counter()
yieldDict.update(find_yield_simc(histlist, inpDict, iteration=True))
for hist in histlist:
    print(
        "[XSECT SUPPORT][main_iter] after find_yield_simc {} data_support={} simc_support={}".format(
            hist["phi_setting"],
            hist.get("_xsect_support_data") is not None,
            hist.get("_xsect_support_simc") is not None,
        )
    )
record_stage_time("Step 6 simc yields", stage_start)
stage_start = perf_counter()
support_path = write_xsect_support(histlist, inpDict, output_file_lst)
print("[XSECT SUPPORT][main_iter] write_xsect_support returned {}".format(support_path))
record_stage_time("Step 6 xsect support", stage_start)

sys.path.append("binning")
from calculate_ratio import find_ratio

ratioDict = {}
stage_start = perf_counter()
ratioDict.update(find_ratio(histlist, inpDict, yieldDict))
record_stage_time("Step 6 ratios", stage_start)

sys.path.append("binning")
from ave_per_bin import grab_ave_data

aveDict = {}
stage_start = perf_counter()
aveDict.update(grab_ave_data(histlist, inpDict))
record_stage_time("Step 6 averages", stage_start)

if resolve_joint_d_selection(inpDict)["estimator"] != "joint_d":
    sys.path.append("plotting")
    from binned import plot_binned

    stage_start = perf_counter()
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
stage_start = perf_counter()
root_file = open_root_file(foutroot, "UPDATE")
root_dir_cache = {}
for hist in histlist:
    print("\nUpdating simc {} histograms in {}...".format(hist["phi_setting"],foutroot))
    # Loop through all keys,values of dictionary
    for i, (key, val) in enumerate(hist.items()):
        # Progress bar
        Misc.progressBar(i, len(hist.items())-1,bar_length=25)
        if is_hist(val):
            if "ratio" in key:
                continue
            if "SIMC" in key:
                if "yield" in key:
                    continue
                elif "bin" in key:
                    continue
                elif "totevts" in key:
                    continue
                else:
                    hist_to_root(val, root_file, "{}/simc".format(hist["phi_setting"]), root_dir_cache)

# Check if the file was opened successfully
if root_file.IsOpen():
    # Close the file
    root_file.Close()
    print("\nThe root file {} has been successfully closed.".format(foutroot))
else:
    print("\nError: Unable to close the root file {}.".format(foutroot))
output_file_lst.append(foutroot)
record_stage_time("Step 6 ROOT histogram export", stage_start)

# Create combined dictionary of all non-histogram information
combineDict = {}
combineDict.update({"inpDict" : inpDict})
tmp_lst = []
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
stage_start = perf_counter()
with open(foutjson, 'w') as f_json:
    json.dump(combineDict, f_json, default=custom_encoder)
output_file_lst.append(foutjson)
record_stage_time("Step 6 JSON export", stage_start)

from physics_lists import create_lists
stage_start = perf_counter()
create_lists(aveDict, yieldDict, histlist, inpDict, phisetlist, output_file_lst)
record_stage_time("Step 6 create_lists", stage_start)

# Redefinition from above, but should be the same! This is just to stay consistent with main.py
# ***Parameter files from last and this iteration!***
old_param_file = '{}/parameters/par.{}_Q{}W{}.dat'.format(prev_iter_dir, pol_str, Q2.replace("p",""), W.replace("p",""))

cut_summary_lst += "\nUnsep Parameterization for {}...".format(closest_date)
with open(old_param_file, 'r') as file:
    for line in file:
        cut_summary_lst += line
cut_summary_lst += "\nUnsep Parameterization for {}...".format(formatted_date)
with open(new_param_file, 'r') as file:
    for line in file:
        cut_summary_lst += line            
    
print("\n\n")
print("="*50)
print("{} Epsilon Summary...".format(EPSSET.capitalize()),cut_summary_lst)
print("="*50)
inpDict["cut_summary_lst"] = cut_summary_lst

##############################
# Step 7 of the lt_analysis: #
##############################
'''
* Calculate error weighted average of data

* Calculate the unseparated cross section
'''

stage_start = perf_counter()
if EPSSET == "high":

    # ***param python script is moved from main.py location to before weight iteration***
    
    # Save fortran scripts that contain iteration functional form of parameterization
    fort_xmodel = 'models/xmodel_{}_{}.f'.format(ParticleType, pol_str)
    output_file_lst.append(fort_xmodel)

    # Active scripts to make file selection dynamic
    # Needs to be done this way because of fortran compiler limitations
    fort_xmodel_active = 'models/xmodel_active.f'
    # \nCopying content of used models to actively used files
    print("\nCopying {} to {}".format(LTANAPATH+"/src/"+fort_xmodel, LTANAPATH+"/src/"+fort_xmodel_active))
    shutil.copy(LTANAPATH+"/src/"+fort_xmodel, LTANAPATH+"/src/"+fort_xmodel_active)

    # Save python script that contain separated xsect models for lt script
    py_lt = 'models/lt_{}_{}.py'.format(ParticleType, pol_str)
    output_file_lst.append(py_lt)
    # Active scripts to make file selection dynamic
    # Needs to be done this way because of fortran compiler limitations
    py_lt_active = 'models/lt_active.py'
    # \nCopying content of used models to actively used files
    print("\nCopying {} to {}".format(LTANAPATH+"/src/"+py_lt, LTANAPATH+"/src/"+py_lt_active))
    shutil.copy(LTANAPATH+"/src/"+py_lt, LTANAPATH+"/src/"+py_lt_active)
    
    # run_xsect bash script calls average_kinematics.f to find error weighted average of data.
    # It then runs calc_xsect.f to find unseparated cross section as well as new set of parameters
    # if still iterating weights
    try:
        # Run the xsect bash script to get ratio, average kinematics, xsects
        run_bash_script('{}/run_xsect.sh'.format(LTANAPATH), Q2, W, ParticleType, POL, str(inpDict["NumtBins"]), str(inpDict["NumPhiBins"]), str(iter_num))        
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
    
    # Save sep and unsep values from current iteration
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

    # Plot model on this iteration's data
    sys.path.append("models")
    from xfit_in_t import x_fit_in_t
    x_fit_in_t(ParticleType, pol_str, formatted_date, Q2, W, inpDict, output_file_lst, skip_optimization=True)
    if DEBUG:
        show_pdf_with_evince(OUTPATH+"/{}_lt_fit_in_t_Q{}W{}.pdf".format(ParticleType, Q2, W))
    record_stage_time("Step 7 xsect separation", stage_start)

    stage_start = perf_counter()
    low_outfilename = manifest_payload_prev.get("zeroth_iteration_inputs", {}).get("low", {}).get("inp_dict", {}).get("OutFilename")
    high_outfilename = manifest_payload_prev.get("zeroth_iteration_inputs", {}).get("high", {}).get("inp_dict", {}).get("OutFilename")
    if low_outfilename and high_outfilename:
        low_ledger_paths = get_correction_ledger_paths(
            OUTPATH,
            ParticleType,
            low_outfilename,
            active_profile=manifest_active_profile,
        )
        high_ledger_paths = get_correction_ledger_paths(
            OUTPATH,
            ParticleType,
            high_outfilename,
            active_profile=manifest_active_profile,
        )
        low_ledger_path = low_ledger_paths["json_profile"]
        if not os.path.exists(low_ledger_path):
            low_ledger_path = low_ledger_paths["json"]
        high_ledger_path = high_ledger_paths["json_profile"]
        if not os.path.exists(high_ledger_path):
            high_ledger_path = high_ledger_paths["json"]

        if not os.path.exists(low_ledger_path) or not os.path.exists(high_ledger_path):
            print(
                "\nWARNING: Skipping final summary refresh because correction ledgers are missing "
                "(low={}, high={})".format(low_ledger_path, high_ledger_path)
            )
        else:
            low_ledger_payload = json.load(open(low_ledger_path, "r"))
            high_ledger_payload = json.load(open(high_ledger_path, "r"))
            epsilon_compare_payload = None
            if os.path.exists(analysis_artifact_paths["epsilon_compare_json_profile"]):
                with open(analysis_artifact_paths["epsilon_compare_json_profile"], "r") as handle:
                    epsilon_compare_payload = json.load(handle)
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
            inpDict["convergence_status"] = "iteration_update"
            final_summary_payload = build_final_analysis_summary(
                manifest_payload_prev,
                low_ledger_payload,
                high_ledger_payload,
                epsilon_compare_payload=epsilon_compare_payload,
                systematics_payload=systematics_payload,
                nonklambda_payload=nonklambda_payload,
                xsect_payload=collect_xsect_payload(OUTPATH, LTANAPATH, ParticleType, Q2, W, ANATYPE, POL),
                current_inp_dict=inpDict,
                manifest_path=os.path.join(OUTPATH, os.path.basename(manifest_path_prev)),
            )
            final_summary_paths = write_final_analysis_summary(
                final_summary_payload,
                OUTPATH,
                ParticleType,
                Q2,
                W,
                active_profile=manifest_payload_prev.get("active_profile"),
            )
            for artifact in final_summary_paths:
                if artifact not in output_file_lst:
                    output_file_lst.append(artifact)
    record_stage_time("Step 7 final summary refresh", stage_start)
    
##############################
# Step 8 of the lt_analysis: #
##############################
'''
* Save all information for this iteration
'''

# ***Moved creation of iteration directory up from where it is in main.py. Now is near the new weight calculation***
# ***Likewise for SIMC root/hist files***

stage_start = perf_counter()
support_prefix = f"{ParticleType}_xsect_support_Q{Q2}W{W}_"
for f in os.listdir(OUTPATH):
    if f.startswith(support_prefix) and f.endswith(".npz"):
        support_npz = os.path.join(OUTPATH, f)
        if support_npz not in output_file_lst:
            output_file_lst.append(support_npz)

if EPSSET == "high":
    f_iter_new = f_iter.replace(LTANAPATH,new_dir).replace("iter","iter_{}".format(iter_num))
    shutil.copy(f_iter,f_iter_new)

for f in output_file_lst:
    if OUTPATH in f:
        if not os.path.exists(f):
            print("\nWARNING: Output artifact not found, skipping copy: {}".format(f))
            continue
        if ".pdf" in f:
            create_dir(new_dir+"/plots")
            f_new = f.replace(OUTPATH,new_dir+"/plots")
            print("\nCopying {} to {}".format(f,f_new))
            shutil.copy(f, f_new)
        if ".json" in f:
            create_dir(new_dir+"/json")
            f_new = f.replace(OUTPATH,new_dir+"/json")
            print("\nCopying {} to {}".format(f,f_new))
            shutil.copy(f, f_new)
        if ".csv" in f:
            create_dir(new_dir+"/csv")
            f_new = f.replace(OUTPATH,new_dir+"/csv")
            print("\nCopying {} to {}".format(f,f_new))
            shutil.copy(f, f_new)
        if ".root" in f:
            create_dir(new_dir+"/root")
            f_new = f.replace(OUTPATH,new_dir+"/root")
            print("\nCopying {} to {}".format(f,f_new))
            shutil.copy(f, f_new)
        if ".hist" in f:
            create_dir(new_dir+"/root")
            f_new = f.replace(OUTPATH,new_dir+"/root")
            print("\nCopying {} to {}".format(f,f_new))
            shutil.copy(f, f_new)
        if ".npz" in f:
            create_dir(new_dir+"/root")
            f_new = f.replace(OUTPATH,new_dir+"/root")
            print("\nCopying {} to {}".format(f,f_new))
            shutil.copy(f, f_new)
    elif "{}/".format(ParticleType) in f:
        if not os.path.exists(LTANAPATH+"/src/"+f):
            print("\nWARNING: Source artifact not found, skipping copy: {}".format(LTANAPATH+"/src/"+f))
            continue
        f_arr = f.split("/")
        f_tmp = f_arr.pop()
        if len(f_arr) > 1:
            for f_dir in f_arr:
                if "{}".format(ParticleType) not in f_dir:
                    create_dir(new_dir+"/"+f_dir)
                    f_new = new_dir+"/"+f_dir+"/"+f_tmp    
                    print("\nCopying {} to {}".format(LTANAPATH+"/src/"+f,f_new))
                    shutil.copy(LTANAPATH+"/src/"+f, f_new)
        else:
            f_new = new_dir+"/"+f_tmp
            print("\nCopying {} to {}".format(LTANAPATH+"/src/"+f,f_new))
            shutil.copy(LTANAPATH+"/src/"+f, f_new)
    else:
        if not os.path.exists(LTANAPATH+"/src/"+f):
            print("\nWARNING: Source artifact not found, skipping copy: {}".format(LTANAPATH+"/src/"+f))
            continue
        f_new = new_dir
        print("\nCopying {} to {}".format(LTANAPATH+"/src/"+f,f_new))
        shutil.copy(LTANAPATH+"/src/"+f, f_new)
               
# Need summary for both high and low eps.
# All others should be saved once both are complete
with open(new_dir+'/{}_{}_summary_{}.txt'.format(ParticleType,OutFilename,formatted_date), 'w') as file:
    file.write(inpDict["cut_summary_lst"])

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
        print(f_str)
        # Attempt to retrieve file from cache
        subprocess.call(f"jput {f_str} {new_dir_cache}", shell=True) # HERE!!!!!!
    else:
        print("Cache not updated! Exiting without saving...")
        sys.exit(2)

    # Update iteration file of dates
    f_iter = "{}/{}_Q{}W{}_iter.dat".format(LTANAPATH,ParticleType,Q2,W)
    # Check if the file exists
    if os.path.exists(f_iter):
        # If it exists, update it with the string
        with open(f_iter, 'a') as file:
            file.write('\n'+formatted_date)
    else:
        # If not, create it and fill it with the string
        with open(f_iter, 'x') as file:
            file.write(formatted_date)

'''

if EPSSET == "high":
    
    # Update iteration file of dates
    f_iter = "{}/{}_Q{}W{}_iter.dat".format(LTANAPATH,ParticleType,Q2,W)
    # Check if the file exists
    if os.path.exists(f_iter):
        # If it exists, update it with the string
        with open(f_iter, 'a') as file:
            file.write('\n'+formatted_date)
    else:
        # If not, create it and fill it with the string
        with open(f_iter, 'x') as file:
            file.write(formatted_date)

    #sys.path.append("setup")
    #from compare_iterations import compare_iters
    #compare_iters(pol_str, ParticleType, Q2, W, LOEPS, HIEPS)
record_stage_time("Step 8 cache/archive copy", stage_start)
print_timing_summary()
