
#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2024-11-27 11:40:10 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#
import sys, os, subprocess
from pathlib import Path
import ROOT

input_root_path = Path(sys.argv[1]).expanduser()
output_root_path = Path(sys.argv[2]).expanduser()
inp_file_name = sys.argv[3]
inp_tree_names = sys.argv[4]
output_file_name = sys.argv[5]
string_run_nums = sys.argv[6]
particle = sys.argv[7]
err_fout = sys.argv[8]

###############################################################################################################################################
'''
ltsep package import and pathing definitions
'''

# Import progres bar
from ltsep import Misc

##################################################################################################################################################
# Importing utility functions

sys.path.append("../utility")
from utility import open_root_file, process_lines

###############################################################################################################################################

# Overwrite error file if already exists
with open(err_fout, 'w') as f:
    f.write("Bad runs for {}...\n\n".format(output_file_name))

def log_bad_runs(inp_root_file, err_fout, warning):
    print(warning)
    with open(err_fout, 'a') as f:
        f.write(warning+'\n')

def resolve_absolute_path(path_obj):
    return path_obj.resolve(strict=False)


def absolute_path_has_cache(path_obj):
    return "cache" in str(path_obj).lower()


def mss_path_to_cache(path_obj):
    path_text = str(path_obj)

    for prefix, replacement in (
        ("/w/mss/hallc/kaonlt", "/cache/hallc/kaonlt"),
        ("/mss/hallc/kaonlt", "/cache/hallc/kaonlt"),
        ("/w/mss", "/cache"),
        ("/mss", "/cache"),
    ):
        index = path_text.find(prefix)
        if index != -1:
            suffix = path_text[index + len(prefix):]
            return Path(replacement + suffix)

    return None


def resolve_runtime_input_root(path_obj):
    resolved = resolve_absolute_path(path_obj)
    cache_equivalent = mss_path_to_cache(resolved)
    if cache_equivalent is not None:
        return cache_equivalent
    return resolved


def cache_path_to_mss(path_obj):
    path_text = str(path_obj)
    kaonlt_cache_index = path_text.find("/cache/hallc/kaonlt")
    if kaonlt_cache_index != -1:
        suffix = path_text[kaonlt_cache_index + len("/cache/hallc/kaonlt"):]
        return Path("/mss/hallc/kaonlt" + suffix)

    generic_cache_index = path_text.find("/cache/")
    if generic_cache_index != -1:
        suffix = path_text[generic_cache_index + len("/cache"):]
        return Path("/mss" + suffix)

    return None


def run_jcache_in_batches(mss_files, batch_size=50):
    unique_files = []
    seen = set()
    for mss_file in mss_files:
        mss_text = str(mss_file)
        if mss_text not in seen:
            unique_files.append(mss_text)
            seen.add(mss_text)

    if not unique_files:
        return

    total_batches = (len(unique_files) + batch_size - 1) // batch_size
    print("\nCache-backed skim source detected; requesting jcache staging for combine inputs...")
    for batch_index in range(total_batches):
        start = batch_index * batch_size
        batch = unique_files[start:start + batch_size]
        command = ["jcache", "get"] + batch
        print("  Batch {}/{}: {}".format(batch_index + 1, total_batches, " ".join(command)))
        try:
            subprocess.run(command, check=True)
        except FileNotFoundError:
            print("ERROR: jcache command not found. Cannot stage cache-backed skim inputs.")
            sys.exit(1)
        except subprocess.CalledProcessError as exc:
            print("ERROR: jcache staging failed for combine inputs (exit code {}).".format(exc.returncode))
            sys.exit(exc.returncode if exc.returncode != 0 else 1)


input_root_abs = resolve_absolute_path(input_root_path)
runtime_input_root = resolve_runtime_input_root(input_root_path)
output_root_abs = resolve_absolute_path(output_root_path)
print("\nCombining ROOT files from: {}".format(input_root_path))
print("Absolute skim source path: {}".format(runtime_input_root))
print("Writing merged ROOT file to: {}".format(output_root_abs))

arr_run_nums = [int(x) for x in string_run_nums.split()]
input_root_files = [
    runtime_input_root / (particle + "_" + str(run_num) + inp_file_name + ".root")
    for run_num in arr_run_nums
]
absolute_input_root_files = [
    runtime_input_root / (particle + "_" + str(run_num) + inp_file_name + ".root")
    for run_num in arr_run_nums
]

if absolute_path_has_cache(runtime_input_root):
    mss_stage_files = []
    for path_obj in absolute_input_root_files:
        if path_obj.exists():
            print("Cache file already present, skipping jcache: {}".format(path_obj))
            continue
        mss_path = cache_path_to_mss(path_obj)
        if mss_path is None:
            print("WARNING: Could not map cache-backed input to MSS for jcache staging: {}".format(path_obj))
            continue
        mss_stage_files.append(mss_path)
    run_jcache_in_batches(mss_stage_files)

os.makedirs(output_root_path, exist_ok=True)
out_root_file = os.path.join(output_root_path, output_file_name + ".root")

from background_config import resolve_joint_d_selection, joint_d_colleague_configuration, joint_d_colleague_tree_expression
selection=resolve_joint_d_selection()
if selection["estimator"]=="joint_d":
    # Preserve physical-pion classification, but never silently drop a required
    # selected run (or delete a corrupt retained source as legacy merge can).
    if not arr_run_nums or len(arr_run_nums)!=len(set(arr_run_nums)):
        raise ValueError("Joint D empty/duplicate merged run membership")
    for filename in input_root_files:
        if not filename.is_file(): raise ValueError("Joint D selected retained skim missing: "+str(filename))
        source=ROOT.TFile.Open(str(filename),"READ")
        if not source or source.IsZombie() or source.TestBit(ROOT.TFile.kRecovered):
            raise ValueError("Joint D selected retained skim unreadable: "+str(filename))
        required_trees=(["Uncut_Kaon_Events"] if selection["profile"]=="colleague_q4p4" and particle=="kaon" else inp_tree_names.split())
        for name in required_trees:
            if not source.Get(name): raise ValueError("Joint D selected retained tree missing: "+name+" in "+str(filename))
        source.Close()
if selection["estimator"]=="joint_d" and selection["profile"]=="colleague_q4p4" and particle=="kaon":
    # Reclassify the retained uncut skim at the ordinary combine owner. A
    # previously classified tree cannot recover rejected events.
    import re,json,hashlib
    match=re.search(r"^(Right|Left|Center)_kaon_.*_(lowe|highe)(?:_|$)",output_file_name)
    if not match: raise ValueError("Joint D colleague combined input identity mismatch: "+output_file_name)
    phi,epsilon=match.groups()
    row=joint_d_colleague_configuration(dict(EPSSET=epsilon),phi)
    configuration=row["scientific_configuration"]
    role="dummy_runs" if "dummy" in output_file_name.lower() else "data_runs"
    if sorted(arr_run_nums)!=sorted(configuration[role]):
        raise ValueError("Joint D colleague combined run membership mismatch: "+role)
    chain=ROOT.TChain("Uncut_Kaon_Events")
    input_hashes={}
    for filename in input_root_files:
        if not filename.is_file(): raise ValueError("Joint D colleague retained skim missing: "+str(filename))
        source=ROOT.TFile.Open(str(filename),"READ")
        if not source or source.IsZombie() or source.TestBit(ROOT.TFile.kRecovered):
            raise ValueError("Joint D colleague retained skim unreadable: "+str(filename))
        tree=source.Get("Uncut_Kaon_Events")
        if not tree: raise ValueError("Joint D colleague retained uncut population missing: "+str(filename))
        branches={str(b.GetName()) for b in tree.GetListOfBranches()}
        for kind in ("prompt","random"):
            for rf_state in ("noRF","RF"):
                joint_d_colleague_tree_expression(configuration,kind,branches,rf_state=rf_state)
        source.Close()
        digest=hashlib.sha256()
        with open(filename,"rb") as stream:
            for block in iter(lambda: stream.read(1024*1024),b""): digest.update(block)
        input_hashes[str(filename)]=digest.hexdigest()
        if chain.Add(str(filename))!=1: raise ValueError("Joint D colleague skim chain add failed")
    if not input_hashes: raise ValueError("Joint D colleague combined input empty")
    output=ROOT.TFile(out_root_file,"RECREATE")
    if not output or output.IsZombie(): raise ValueError("Joint D colleague combine output unavailable")
    counts={}
    for name in inp_tree_names.split():
        if name=="Uncut_Kaon_Events": expression=""
        else:
            kind="random" if "_rand_" in name else "prompt"
            rf_state="RF" if name.endswith("_RF") else "noRF"
            expression=joint_d_colleague_tree_expression(configuration,kind,branches,rf_state=rf_state)
            if "_all_" in name:
                expression="("+expression+")||("+joint_d_colleague_tree_expression(configuration,"random",branches,rf_state=rf_state)+")"
        copied=chain.CopyTree(expression)
        if copied is None: raise ValueError("Joint D colleague selected tree creation failed: "+name)
        copied.SetName(name)
        if copied.Write(name,ROOT.TObject.kWriteDelete)<=0:
            raise ValueError("Joint D colleague selected tree write failed: "+name)
        counts[name]=int(copied.GetEntries())
        copied.SetDirectory(0)
    metadata=dict(schema="joint_d_colleague_combined_input/v1",scientific_projection_sha256=row["scientific_projection_sha256"],
        runs=arr_run_nums,role=role,input_sha256=input_hashes,counts=counts,
        classification="released prompt/random/RF/PID selection from retained Uncut_Kaon_Events")
    ROOT.TNamed("joint_d_colleague_selection",json.dumps(metadata,sort_keys=True)).Write()
    ROOT.TNamed("joint_d_merged_runs",json.dumps(dict(schema="joint_d_merged_runs/v1",
        particle=particle,role="dummy" if role=="dummy_runs" else "data",runs=arr_run_nums,
        tree_runs={name:list(arr_run_nums) for name in counts},tree_entries=counts),sort_keys=True)).Write()
    output.Close()
    sys.exit(0)

outfile = ROOT.TFile(out_root_file, "RECREATE")
if not outfile.IsOpen():
    print("ERROR: Output file {} cannot be opened. Exiting the function.".format(outfile.GetName()))
    sys.exit(1)

selected_tree_runs={}
selected_tree_entries={}
for tree in inp_tree_names.split():

    added_runs=[]
    chain = ROOT.TChain(tree)

    for i,n in enumerate(arr_run_nums):
        # Progress bar
        if len(arr_run_nums) > 1:
            Misc.progressBar(i, len(arr_run_nums)-1,bar_length=25)
        else:
            Misc.progressBar(len(arr_run_nums), len(arr_run_nums),bar_length=25)
        inp_root_file = os.path.join(str(runtime_input_root), particle + "_" + str(n) + inp_file_name + ".root")
        if not os.path.isfile(inp_root_file):
            warning = "WARNING: File {} not found. Removing...".format(inp_root_file)
            log_bad_runs(inp_root_file, err_fout, warning)
            continue
        tempfile = open_root_file(inp_root_file)
        if tempfile == None or not tempfile.IsOpen() or tempfile.TestBit(ROOT.TFile.kRecovered):
            warning = "WARNING: File {} not found or not opened or corrupted. Removing...".format(inp_root_file)
            log_bad_runs(inp_root_file, err_fout, warning)
            if os.path.exists(inp_root_file):        
                os.remove(inp_root_file)            
            continue
        # Get the tree from the temporary file using the tree_name
        tree_temp = tempfile.Get(tree)
        # Check if the tree exists
        if tree_temp:
            # Get the number of entries in the tree
            num_entries = tree_temp.GetEntries()
            if num_entries == 0 and selection["estimator"]!="joint_d":
                warning = "WARNING: Tree {} in file {} is empty. Removing...".format(tree, inp_root_file)
                log_bad_runs(inp_root_file, err_fout, warning)
                continue
        #print("Adding {}...".format(inp_root_file))
        added=chain.Add(inp_root_file)
        if selection["estimator"]=="joint_d" and added!=1:
            raise ValueError("Joint D merged run add failed: "+str(n))
        added_runs.append(int(n))

    if os.path.exists(inp_root_file):
        
        if chain.GetEntries() == 0 and selection["estimator"]!="joint_d":
            warning = "WARNING: No entries found for tree {}.  Removing...".format(tree)        
            log_bad_runs(inp_root_file, err_fout, warning)
            continue

        outfile.cd()
        written=chain.Write(tree, ROOT.TObject.kWriteDelete)
        if selection["estimator"]=="joint_d" and written<=0:
            raise ValueError("Joint D merged tree write failed: "+tree)
        selected_tree_runs[tree]=added_runs
        selected_tree_entries[tree]=int(chain.GetEntries())
        print("\n\tTree {} added to {}.root".format(tree,output_file_name))
    else:
        continue
    
if selection["estimator"]=="joint_d":
    import json
    outfile.cd()
    ROOT.TNamed("joint_d_merged_runs",json.dumps(dict(schema="joint_d_merged_runs/v1",
        particle=particle,role="dummy" if "dummy" in output_file_name.lower() else "data",
        runs=arr_run_nums,tree_runs=selected_tree_runs,tree_entries=selected_tree_entries),sort_keys=True)).Write()

outfile.Close()

# Remove superfluous statements in error file
for n in arr_run_nums:
    process_lines(str(n), err_fout)
