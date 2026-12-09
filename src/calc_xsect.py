#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2024-09-01 20:12:41 trottar"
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
def selected_unseparated(source_dir,pid,pol,q2,w,loweps,higheps):
    """Actual existing Fortran xmodel factors, then full-precision Cx=Dk CR Dk."""
    import numpy as np
    from joint_d_statistics import MODELS, StatisticsUnavailable, transform_cross_section
    import os,json,subprocess
    from pathlib import Path
    root=Path(source_dir);directory=root/pid
    qnum=str(q2).replace("p","").replace(".","");wnum=str(w).replace("p","").replace(".","")
    polarity="pl" if float(pol)>0 else "mn"
    with np.load(directory/"joint_d_combined_ratios.npz",allow_pickle=False) as bank:
        metadata=json.loads(str(bank["__metadata__"]));a={key:bank[key].copy() for key in bank.files if key!="__metadata__"}
    averages=json.loads((directory/"joint_d_average_kinematics.json").read_text())
    nt=len(metadata["t_edges"])-1;nphi=len(metadata["phi_edges"])-1
    result={};factors={};nominal_inputs={}
    for model in MODELS:
        kin=directory/"averages"/f"avek.Q{qnum}W{wnum}.dat"
        lines=[]
        for ti,row in enumerate(averages[model]):
            lines.append(" ".join(format(v,".17g") for v in (row["W"],row["W_err"],row["Q2"],row["Q2_err"],row["t"],row["t_err"],row["theta_cm_deg"],ti+1)))
        kin.write_text("\n".join(lines)+"\n")
        for eps,epsval in (("lowe",float(loweps)),("highe",float(higheps))):
            ratiofile=directory/"averages"/f"aver.{polarity}_Q{qnum}W{wnum}_{round(epsval*100):02d}.dat"
            lines=[]
            for ti in range(nt):
                values=a[f"{eps}_t{ti}_{model}_ratio"]
                cov=a[f"{eps}_t{ti}_U5_covariance"]
                for j in range(nphi): lines.append(format(float(values[j]),".17g")+" "+format(float(np.sqrt(cov[j,j])),".17g"))
            ratiofile.write_text("\n".join(lines)+"\n")
        if model=="nominal_1.0":
            nominal_inputs={path:path.read_bytes() for path in [kin,*[directory/"averages"/f"aver.{polarity}_Q{qnum}W{wnum}_{round(float(value)*100):02d}.dat" for value in (loweps,higheps)]]}
        for epsval in (loweps,higheps):
            stale=directory/"xsects"/f"x_unsep.{polarity}_Q{qnum}W{wnum}_{round(float(epsval)*100):02d}.dat.joint_d_{model}"
            if stale.exists(): stale.unlink()
        process=subprocess.run([str(root/"calc_xsect")],cwd=root,
            input="\n".join(map(str,(pid,pol,str(q2).replace("p","."),str(w).replace("p","."),loweps,higheps)))+"\n",
            text=True,capture_output=True,env={**os.environ,"LT_JOINT_D_MODEL":model})
        print(process.stdout)
        if process.returncode: raise StatisticsUnavailable("selected Fortran xmodel child failed: "+process.stderr)
        for eps,epsval in (("lowe",float(loweps)),("highe",float(higheps))):
            path=directory/"xsects"/f"x_unsep.{polarity}_Q{qnum}W{wnum}_{round(epsval*100):02d}.dat.joint_d_{model}"
            rows=np.loadtxt(path,ndmin=2)
            if rows.shape!=(nt*nphi,9): raise StatisticsUnavailable("partial selected xmodel output")
            for ti in range(nt):
                block=rows[ti*nphi:(ti+1)*nphi]
                centres=(np.asarray(metadata["phi_edges"][:-1])+np.asarray(metadata["phi_edges"][1:]))/2
                np.testing.assert_array_equal(block[:,5],centres,err_msg="selected xmodel physical phi phase mismatch")
                k=block[:,2]
                valid=a[f"{eps}_t{ti}_U5_valid"]
                if not np.isfinite(k[valid]).all(): raise StatisticsUnavailable("selected xmodel factors nonfinite")
                for mode in ("U3","U5"):
                    ids=np.flatnonzero(valid)
                    x,c=transform_cross_section(a[f"{eps}_t{ti}_{model}_ratio"][ids],
                        a[f"{eps}_t{ti}_{mode}_covariance"][np.ix_(ids,ids)],k[ids])
                    full=np.full(nphi,np.nan);full[ids]=x
                    covariance=np.full((nphi,nphi),np.nan);covariance[np.ix_(ids,ids)]=c
                    prefix=f"{eps}_t{ti}_{model}_{mode}"
                    result[prefix+"_values"]=full;result[prefix+"_covariance"]=covariance
                result[f"{eps}_t{ti}_{model}_epsilon"]=block[:,3]
                result[f"{eps}_t{ti}_{model}_phi"]=centres
                result[f"{eps}_t{ti}_{model}_factor"]=k
                result[f"{eps}_t{ti}_{model}_valid"]=valid
            factors[model+"_"+eps]=str(path)
    for path,content in nominal_inputs.items(): path.write_bytes(content)
    metadata.update(schema="joint_d_unseparated/v1",factor_products=factors,
        external_systematics="separate; not added to U3/U5",model_statistical_metric="nominal U3/U5; coherent central model responses")
    target=directory/"joint_d_unseparated.npz"
    with target.open("wb") as stream: np.savez_compressed(stream,__metadata__=np.asarray(json.dumps(metadata,sort_keys=True)),**result)
    # Full precision ordinary nominal products; no rounded Fortran errors used.
    for eps,epsval in (("lowe",float(loweps)),("highe",float(higheps))):
        rows=[]
        for ti in range(nt):
            prefix=f"{eps}_t{ti}_nominal_1.0"
            x=result[prefix+"_U5_values"];c=result[prefix+"_U5_covariance"]
            for j in range(nphi):
                row=averages["nominal_1.0"][ti]
                rows.append([x[j],np.sqrt(c[j,j]),result[prefix+"_factor"][j],result[prefix+"_epsilon"][j],
                    row["theta_cm_deg"],result[prefix+"_phi"][j],sum(metadata["t_edges"][ti:ti+2])/2,row["W"],row["Q2"]])
        np.savetxt(directory/"xsects"/f"x_unsep.{polarity}_Q{qnum}W{wnum}_{round(epsval*100):02d}.dat",rows,fmt="%.17g")
    return target



if resolve_joint_d_selection()["estimator"]=="joint_d":
    selected_unseparated(Path(__file__).resolve().parent,*sys.argv[1:7])
    raise SystemExit(0)

# Read command-line arguments
inp_pid = sys.argv[1]
inp_pol = sys.argv[2]
inp_Q2 = sys.argv[3]
inp_W = sys.argv[4]
inp_loeps = sys.argv[5]
inp_hieps = sys.argv[6]

# Command to execute the Fortran program
cmd = ['./calc_xsect']

# Start the Fortran program
process = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

# Read the output and send input when prompted
stdout, stderr = process.communicate(input=f"{inp_pid}\n{inp_pol}\n{inp_Q2}\n{inp_W}\n{inp_loeps}\n{inp_hieps}\n")

# Print the output for verification
print(stdout)
if stderr:
    print("Errors:", stderr)
