#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2023-01-24 12:27:19 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#
import sys, os

inp_f = sys.argv[1]

if not os.path.exists(inp_f):
    print("")
else:
    # Read in run numbers from run list and save as a string where each run is separated by a space (format for bash input)
    f_data = ''
    with open(inp_f, 'r') as f:
        for line in f:
            f_data += str(line)+' '
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1]/"utility"))
    from background_config import resolve_joint_d_selection, joint_d_colleague_configuration
    selection=resolve_joint_d_selection()
    if selection["estimator"]=="joint_d" and selection["profile"]=="colleague_q4p4":
        import re
        match=re.fullmatch(r"Q4p4W2p74(right|left|center)_(lowe|highe)(_dummy)?",os.path.basename(inp_f))
        if not match: raise ValueError("Joint D colleague run-list identity mismatch: "+inp_f)
        phi,epsilon,dummy=match.groups()
        if phi=="right" and epsilon=="lowe":
            f_data=""
        else:
            row=joint_d_colleague_configuration(dict(EPSSET=epsilon),phi)
            expected=row["scientific_configuration"]["dummy_runs" if dummy else "data_runs"]
            actual=list(map(int,f_data.split()))
            missing=sorted(set(expected)-set(actual))
            if missing: raise ValueError("Joint D colleague required runs absent from configured run list: "+str(missing))
            removed=sorted(set(actual)-set(expected))
            if removed: print("Joint D colleague excludes unselected runs: "+str(removed),file=sys.stderr)
            f_data=" ".join(map(str,expected))
    print(f_data)
