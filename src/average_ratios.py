#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2024-09-01 20:13:05 trottar"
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
def combine_selected_settings(source_dir,pid,q2,w):
    """Ordinary average_ratios selected route; coherent model vectors stay separate."""
    import numpy as np
    from frozen_manifest import selected_setting_states
    from joint_d_statistics import MODELS, EXPERIMENTAL, PIONS, event_keys, StatisticsUnavailable, combine_strata
    import json
    from pathlib import Path
    states=selected_setting_states(source_dir,pid,q2,w)
    nphi=len(states[0][0]["phi_edges"])-1;nt=len(states[0][0]["t_edges"])-1
    arrays={};support=[]
    for eps in ("lowe","highe"):
        cohort=[r for r in states if r[0]["epsilon"]==eps]
        for ti in range(nt):
            keys=[(eps,ti,j,float((cohort[0][0]["phi_edges"][j]+cohort[0][0]["phi_edges"][j+1])/2)) for j in range(nphi)]
            for mode in ("U3","U5"):
                strata=[]
                for state,meta,a in cohort:
                    reference=a[f"t{ti}_original_reference"][:nphi]
                    nominal=a[f"t{ti}_nominal_1.0_yield"][:nphi]
                    draw=a[f"t{ti}_{mode}_data_reference_draws"][:,:nphi]
                    originals=[]
                    for role in (*EXPERIMENTAL,*PIONS,"klambda_simc","sigma_population"):
                        fields={field:a[f"t{ti}_population_{role}_{field}"] for field in ("source","tree","entry","w")}
                        originals.extend(event_keys(fields))
                    strata.append(dict(stratum_id=state["setting"]+"_"+eps,keys=keys,data=nominal,simc=reference,
                        valid=np.isfinite(nominal)&np.isfinite(reference),retained=a[f"t{ti}_mask"][:nphi],
                        data_draws=draw[:,:,0],simc_draws=draw[:,:,1],event_keys=originals))
                result=combine_strata(strata)
                prefix=f"{eps}_t{ti}_{mode}"
                arrays[prefix+"_covariance"]=result["covariance"]
                arrays[prefix+"_valid"]=result["valid"]
                if mode=="U5":
                    support.append(dict(epsilon=eps,t_index=ti,keys=keys,contributors=result["contributors"],
                        common_count=result["common_count"],unavailable_combinations=result["unavailable_combinations"],
                        statistical_scope=result["uncertainty_interpretation"]))
                for model in MODELS:
                    numerator=np.zeros(nphi)
                    for state,meta,a in cohort:
                        use=a[f"t{ti}_mask"][:nphi]
                        value=a[f"t{ti}_{model}_yield"][:nphi]
                        if not np.isfinite(value[use]).all():
                            raise StatisticsUnavailable("incomplete selected model response: "+state["setting"]+":"+model)
                        numerator[use]+=value[use]
                    ratio=np.full(nphi,np.nan);good=result["valid"]
                    ratio[good]=numerator[good]/result["simc"][good]
                    arrays[f"{eps}_t{ti}_{model}_ratio"]=ratio
    metadata=dict(schema="joint_d_combined_ratios/v1",estimator="joint_d",profile=states[0][0]["profile"],
        models=list(MODELS),selection=states[0][1].get("selection"),t_edges=states[0][0]["t_edges"],phi_edges=states[0][0]["phi_edges"],support=support,
        source_payload_sha256=[r[0]["payload_receipt"]["sha256"] for r in states],
        current_reference_sha256=[(r[0].get("reference_state") or {}).get("sha256") for r in states],
        covariance_scope="conditional independent empirical strata; unknown physical cross terms unavailable")
    target=Path(source_dir)/pid/"joint_d_combined_ratios.npz"
    with target.open("wb") as stream:
        np.savez_compressed(stream,__metadata__=np.asarray(json.dumps(metadata,sort_keys=True)),**arrays)
    return target



if resolve_joint_d_selection()["estimator"]=="joint_d":
    combine_selected_settings(Path(__file__).resolve().parent,sys.argv[1],sys.argv[3],sys.argv[4])
    raise SystemExit(0)

# Read command-line arguments
inp_pid = sys.argv[1]
inp_pol = sys.argv[2]
inp_Q2 = sys.argv[3]
inp_W = sys.argv[4]
inp_loeps = sys.argv[5]
inp_hieps = sys.argv[6]

# Command to execute the Fortran program
cmd = ['./average_ratios']

# Start the Fortran program
process = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

# Wait for the prompt and send input when prompted
stdout, stderr = process.communicate(input=f"{inp_pid}\n{inp_pol}\n{inp_Q2}\n{inp_W}\n{inp_loeps}\n{inp_hieps}\n")

# Print the output for verification
print(stdout)
if stderr:
    print("Errors:", stderr)
