#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2024-09-01 20:12:20 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trottar.iii@gmail.com>
#
# Copyright (c) trottar
#
import subprocess
import sys

from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parent/"utility"),str(Path(__file__).resolve().parent/"cuts"),str(Path(__file__).resolve().parent/"binning")]
from background_config import resolve_joint_d_selection
def selected_average_kinematics(source_dir,pid,q2,w):
    """Preserve the existing inverse-SEM combination across settings/epsilons."""
    import numpy as np
    from frozen_manifest import selected_setting_states
    from joint_d_statistics import MODELS, StatisticsUnavailable
    from pathlib import Path
    import json
    from theta_cm import calculate_theta_cm_deg
    states=selected_setting_states(source_dir,pid,q2,w)
    out={};nt=len(states[0][0]["t_edges"])-1
    for model in MODELS:
        rows=[]
        for ti in range(nt):
            row={}
            for name in ("Q2","W","t"):
                estimates=[]
                for state,meta,a in states:
                    if not np.asarray(a[f"t{ti}_mask"][:-1]).any(): continue
                    mean=state["averages"][model][ti][name]
                    value,error=mean[name+"_ave"],mean[name+"_ave_err"]
                    if not mean.get("available") or value is None or error is None or error<=0 or value<=0:
                        raise StatisticsUnavailable("selected required kinematic moment unavailable: "+state["setting"]+":"+name)
                    estimates.append((value,error))
                if not estimates: raise StatisticsUnavailable("selected required kinematic contributors missing")
                precision=sum(1/error**2 for value,error in estimates)
                row[name]=sum(value/error**2 for value,error in estimates)/precision
                row[name+"_err"]=1/np.sqrt(precision)
            tm=sum(states[0][0]["t_edges"][ti:ti+2])/2
            row["theta_cm_deg"]=float(calculate_theta_cm_deg(pid,states[0][0]["polarity"],row["W"],row["Q2"],tm))
            rows.append(row)
        out[model]=rows
    directory=Path(source_dir)/pid
    (directory/"joint_d_average_kinematics.json").write_text(json.dumps(out,sort_keys=True,indent=2,allow_nan=False)+"\n")
    # Existing xmodel reader still owns beam, parameter file and t-center use.
    settings=[];beam=[]
    for state,meta,a in states:
        settings.append(" ".join(format(v,".17g") for v in (state["polarity"],float(state["Q2"].replace("p",".")),
            float(state["W"].replace("p",".")),state["EPSVAL"],state["theta"],state["t_edges"][0],state["t_edges"][-1])))
        beam.append(" ".join(format(v,".17g") for v in (state["beam"],float(state["Q2"].replace("p",".")),
            float(state["W"].replace("p",".")),state["EPSVAL"])))
    (directory/"list.settings").write_text("\n".join(settings)+"\n")
    (directory/"beam").mkdir(exist_ok=True)
    (directory/"beam/Eb_KLT.dat").write_text("\n".join(dict.fromkeys(beam))+"\n")
    return out



if resolve_joint_d_selection()["estimator"]=="joint_d":
    selected_average_kinematics(Path(__file__).resolve().parent,sys.argv[1],sys.argv[3],sys.argv[4])
    raise SystemExit(0)

# Read command-line arguments
inp_pid = sys.argv[1]
inp_pol = sys.argv[2]
inp_Q2 = sys.argv[3]
inp_W = sys.argv[4]
inp_loeps = sys.argv[5]
inp_hieps = sys.argv[6]

# Command to execute the Fortran program
cmd = ['./average_kinematics']

# Run the Fortran program and interact with it
process = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

# Wait for the prompt and send input
stdout, stderr = process.communicate(input=f"{inp_pid}\n{inp_pol}\n{inp_Q2}\n{inp_W}\n{inp_loeps}\n{inp_hieps}\n")

# Print the output for verification
print(stdout)
if stderr:
    print("Errors:", stderr)
