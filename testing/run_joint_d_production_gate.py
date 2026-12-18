#!/usr/bin/env python3
"""User-run isolated ordinary-launcher owner, after review/publication/sync.

Private --environment JSON holds environment controls and inputs (absolute path
-> SHA256). This owner never runs on import. Reuses existing worktree, reviewed
ltsep overlay, caller probes, launcher and generic collector without old pin edits.
"""
from __future__ import annotations
import argparse,hashlib,json,os,re,shutil,sys,zipfile
from pathlib import Path
import tempfile
from contextlib import contextmanager
from datetime import datetime, timezone

if __name__ == "__main__":
    sys.dont_write_bytecode = True
try:
    from . import run_e8_4_fix5_canonical_five_plot_gate as isolated
except ImportError:
    import run_e8_4_fix5_canonical_five_plot_gate as isolated
require=isolated.require
sha256=isolated.sha256
BASE="a3fe2ff4a5b1a9041a8b7f4d2347d61ce7ec67cb"
PROFILE="testing/joint_d_production_bundle_profile.json"
COMMAND=["./run_Prod_Analysis.sh","4p4","2p74"]
MODELS=["nominal_1.0","W01","W11","L27"]
SETTINGS=[("Left","lowe"),("Left","highe"),("Center","lowe"),("Center","highe"),("Right","highe")]

def private_inputs(path):
    payload=json.loads(Path(path).read_text());env=payload.get("environment",{});inputs=payload.get("inputs",{})
    allowed={"LT_ROSENBLUTH_MODE","LT_ANALYSIS_ESTIMATOR","LT_ANALYSIS_JOINT_D_PROFILE","LT_ANALYSIS_JOINT_D_DRAWS","LT_ANALYSIS_JOINT_D_SEED"}
    for phi,epsilon in SETTINGS:
        suffix=phi.upper()+"_"+("LOW" if epsilon=="lowe" else "HIGH")
        allowed.add("LT_BG_SIGMA0_"+suffix+"_ROOT")
    require(set(env)<=allowed and env.get("LT_ANALYSIS_ESTIMATOR")=="joint_d","private_environment_controls_invalid")
    require(bool(inputs),"original_input_bindings_missing")
    for name,digest in inputs.items():
        file=Path(name)
        require(file.is_absolute() and file.is_file() and re.fullmatch(r"[0-9a-f]{64}",digest) and sha256(file)==digest,"original_input_hash_mismatch:"+name)
    for name,value in env.items():
        require(isinstance(value,str),"environment_value_not_string:"+name)
        if name.startswith("LT_BG_SIGMA0_"):require(value in inputs,"sigma_source_not_input_bound:"+name)
    return env,inputs

def verify_selected_products(worktree,outdir,selection):
    """Science checks precede collection; copy exact producer bytes unchanged."""
    import numpy as np
    sys.path[:0]=[str(worktree/"src/utility"),str(worktree/"src/cuts")]
    from frozen_manifest import load_joint_d_iteration_zero
    root=worktree/"src/kaon";records=[];payload_hashes=[]
    def copy(source,name):
        source=Path(source).resolve(strict=True)
        require(source.is_relative_to(worktree.resolve()),"selected_product_outside_owned_write_scope")
        target=outdir/name;require(not target.exists(),"duplicate_selected_product:"+name)
        shutil.copyfile(source,target);require(sha256(source)==sha256(target),"selected_copy_changed")
        records.append(dict(source=str(source),basename=name,sha256=sha256(target),bytes=target.stat().st_size))
    for phi,epsilon in SETTINGS:
        name=f"joint_d_setting_Q4p4W2p74_{phi}_{epsilon}.json";state=json.loads((root/name).read_text())
        require(state.get("models")==MODELS and state.get("profile")==selection["profile"] and state.get("setting")==phi and state.get("epsilon")==epsilon,"selected_setting_identity_invalid")
        r=state["payload_receipt"];payload_hashes.append(r["sha256"])
        meta,a=load_joint_d_iteration_zero(r["path"],expected_sha256=r["sha256"],selection_fingerprint=r["selection_fingerprint"])
        require(meta["profile"]==selection["profile"] and meta["models"]==MODELS and meta.get("selection")==selection,"selected_payload_identity_invalid")
        require(all(meta["draw_schedule"][k]==selection[k] for k in ("draws","seed")),"selected_draw_identity_invalid")
        nphi=9 if selection["profile"]=="native" else 8
        require(len(meta["keys"])==3*nphi and len(state["phi_edges"])==nphi+1,"selected_grid_invalid")
        for ti in range(3):
            mask=a[f"t{ti}_mask"];require(mask.shape==(nphi+1,) and not mask[-1],"selected_mask_invalid")
            for model in MODELS:require(np.isfinite(a[f"t{ti}_{model}_yield"][mask]).all(),"selected_model_support_incomplete")
            for mode in ("U3","U5"):
                draws=a[f"t{ti}_{mode}_data_reference_draws"]
                require(draws.shape==(selection["draws"],nphi+1,2) and a[f"t{ti}_{mode}_reason"].shape==(selection["draws"],),"selected_draw_shape_or_reasons_invalid")
                require(np.isfinite(draws[:,mask]).all(axis=(1,2)).sum()>=2,"selected_common_draw_support_unavailable")
        copy(root/name,name);copy(r["path"],f"joint_d_payload_{phi}_{epsilon}.npz")
    for name,schema in (("joint_d_combined_ratios.npz","joint_d_combined_ratios/v1"),("joint_d_unseparated.npz","joint_d_unseparated/v1"),("joint_d_separated.npz","joint_d_separated/v1")):
        with np.load(root/name,allow_pickle=False) as bank:
            meta=json.loads(str(bank["__metadata__"]))
            require(meta.get("schema")==schema and meta.get("models")==MODELS and meta.get("profile")==selection["profile"],"selected_consumer_identity_invalid:"+name)
            require(len(meta.get("source_payload_sha256",[]))==5 and set(meta["source_payload_sha256"])==set(payload_hashes),"consumer_source_payload_mismatch:"+name)
            for key in bank.files:
                if "covariance" in key:
                    value=bank[key];valid=np.isfinite(np.diag(value));c=value[np.ix_(valid,valid)]
                    require(c.size>0 and np.isfinite(c).all(),"consumer_covariance_support_invalid:"+key)
                    scale=max(float(np.max(abs(c))),np.finfo(float).tiny)
                    require(np.allclose(c,c.T,rtol=0,atol=32*np.finfo(float).eps*scale) and np.linalg.eigvalsh(c).min()>=-64*np.finfo(float).eps*scale,"consumer_covariance_invalid:"+key)
            if schema=="joint_d_separated/v1":
                for ti in range(3):require(bank[f"t{ti}_signed_model_responses"].shape==(3,4) and np.isfinite(bank[f"t{ti}_signed_model_responses"]).all(),"separated_response_incomplete")
        copy(root/name,name)
    copy(root/"joint_d_average_kinematics.json","joint_d_average_kinematics.json")
    return records

def verify_zip(path,records):
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None and len(z.namelist())==len(set(z.namelist())),"collector_zip_integrity_failed")
        m=json.loads(z.read("manifest.json"));require(m.get("complete") is True and not m.get("errors"),"collector_incomplete")
        for row in records:
            names=[n for n in z.namelist() if n.endswith("/"+row["basename"])]
            require(len(names)==1,"collector_member_missing_or_duplicate:"+row["basename"])
            content=z.read(names[0]);require(len(content)==row["bytes"] and hashlib.sha256(content).hexdigest()==row["sha256"],"collector_member_hash_mismatch")

def collect_checked_bundle(collector,source,attempt,pending,source_commit,records,*,command_runner=None):
    """Generic collector has a manifest/returncode contract, not top-level complete."""
    profile=collector.load_validation_profile(source/PROFILE)
    require(profile["source_identity"]["required_analysis_commit"]==BASE,"tracked_profile_base_changed")
    profile["source_identity"]["required_analysis_commit"]=source_commit
    effective=attempt/"effective-profile.json";effective.write_text(json.dumps(profile,indent=2)+"\n")
    options={} if command_runner is None else dict(command_runner=command_runner)
    result=collector.collect_validation_bundle(outdir=attempt,kinematic="Q4p4W2p74",output=pending,profile_path=effective,repo_root=source,**options)
    require(result.get("returncode")==0 and result.get("manifest",{}).get("complete") is True and not result["manifest"].get("errors"),"collector_returned_incomplete")
    verify_zip(pending,records)
    return result


def volatile_destination(repo, output):
    fields = isolated.path_fields(repo, repo)
    configured = Path(fields["VOLATILEPATH"])
    require(configured.is_absolute(), "missing_absolute_volatile_path")
    volatile = configured.resolve(strict=True)
    require(volatile.is_dir() and volatile != Path(volatile.anchor)
            and not repo.is_relative_to(volatile) and not volatile.is_relative_to(repo)
            and volatile != Path.home().resolve(), "invalid_volatile_root")
    if output is None:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        output = volatile / ("KaonLT_JointD_Colleague_" + stamp + ".zip")
    output = Path(output).absolute()
    parent = output.parent.resolve(strict=True)
    require(parent.is_dir() and parent.is_relative_to(volatile) and not output.is_symlink(),
            "output_must_be_under_ltsep_volatile")
    return volatile, parent / output.name


@contextmanager
def volatile_repository(repo, volatile, commit):
    # A linked worktree alone would still write administrative files into
    # the ordinary .git directory. Only read its objects via Git alternates.
    with tempfile.TemporaryDirectory(prefix="kaonlt-joint-d-git-", dir=volatile) as tmp:
        local = Path(tmp)
        isolated.git(volatile, "clone", "--shared", "--no-checkout", "--quiet",
                     "--", str(repo), str(local))
        require(isolated.git(local, "rev-parse", "HEAD") == commit, "volatile_clone_head_changed")
        yield local


def execute(repo,source_commit,environment,output=None):
    repo=Path(repo).resolve(strict=True)
    volatile,output=volatile_destination(repo,output)
    controls = {"GIT_OPTIONAL_LOCKS": "0", "TMPDIR": str(volatile),
                "PYTHONDONTWRITEBYTECODE": "1"}
    previous = {key: os.environ.get(key) for key in controls}
    old_tempdir = tempfile.tempdir
    tempfile.tempdir = str(volatile)
    os.environ.update(controls)
    try:
        return _execute(repo,source_commit,environment,output,volatile)
    finally:
        tempfile.tempdir = old_tempdir
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def _execute(repo,source_commit,environment,output,volatile):
    require(re.fullmatch(r"[0-9a-f]{40}",source_commit) and source_commit!=BASE,"reviewed_implementation_commit_required")
    before=isolated.snapshot(repo)
    index_name=Path(isolated.git(repo,"rev-parse","--git-path","index"))
    if not index_name.is_absolute():index_name=repo/index_name
    index_hash=sha256(index_name)
    require(before["head"]==source_commit==before["origin_test"] and before["branch"]=="test","reviewed_pushed_source_mismatch")
    isolated.git(repo,"merge-base","--is-ancestor",BASE,source_commit)
    for line in before["porcelain"].splitlines():require(line[3:] in isolated.FARM_OUTPUTS or line[3:].startswith("OUTPUT/"),"dirty_gate_source:"+line)
    require(not output.exists() and not output.is_relative_to(repo),"output_must_be_fresh_and_external")
    attempt=output.with_suffix(".attempt");attempt.mkdir(mode=0o700,parents=False,exist_ok=False)
    status=dict(schema="joint_d_production_owner/v1",complete=False,stage="inputs",source_commit=source_commit,opening=before)
    pending=attempt/"pending.zip";overlay=None;records=[]
    def save(): (attempt/"status.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n")
    try:
        env,inputs=private_inputs(environment);status["inputs"]=inputs
        with volatile_repository(repo,volatile,source_commit) as local, isolated.owned_worktree(local,source_commit,"analysis") as worktree:
            status["stage"]="overlay";save()
            child,overlay=isolated.prepare_runtime_overlay(repo,worktree,workspace_repo=local)
            scratch=worktree.parent/"runtime-tmp"
            scratch.mkdir(mode=0o700)
            for key in ("HOME","TMPDIR","TEMP","TMP","XDG_CACHE_HOME","MPLCONFIGDIR","PYTHONPYCACHEPREFIX"):
                child[key]=str(scratch)
            child["PYTHONDONTWRITEBYTECODE"]="1"
            for key in list(child):
                if key.startswith(("LT_ANALYSIS_JOINT_D_","LT_JOINT_D_")) or key=="LT_ANALYSIS_ESTIMATOR":child.pop(key)
            child.update(env)
            child["LT_JOINT_D_ISOLATED_MERGE"] = "1"
            status["path_probes"]=isolated.probe_paths(worktree,child,overlay["baseline_paths"])
            paths=status["path_probes"][0]["paths"]
            require(Path(paths["VOLATILEPATH"]).resolve(strict=True)==volatile,
                    "volatile_path_changed")
            for path in (volatile/"log", volatile/"OUTPUT"/"Analysis"/(paths["ANATYPE"]+"LT")):
                require(path.resolve().is_relative_to(volatile), "volatile_link_escape")
            status["external_links"]=isolated.external_symlink_preflight(worktree,paths)
            for link in status["external_links"]["links"]:
                if Path(link["path"]).name in ("OUTPUTS", "worksim"):
                    require(Path(link["resolved_target"]).is_relative_to(volatile),
                            "simc_writable_link_outside_volatile")
            sys.path.insert(0,str(worktree/"src/utility"))
            from background_config import resolve_joint_d_selection
            selection=resolve_joint_d_selection(environ=child);status["selection"]=selection
            status["stage"]="ordinary_launcher";save();log=attempt/"joint_d_analysis.log"
            require(isolated.COMMAND==COMMAND,"ordinary_launcher_command_drift")
            code=isolated.run_analysis(worktree,log,child);status["child_returncode"]=code
            isolated.verify_completion(log,code)
            status["stage"]="science_checks";save();records=verify_selected_products(worktree,attempt,selection)
            records.append(dict(basename=log.name,sha256=sha256(log),bytes=log.stat().st_size))
            status["products"]=list(records);check=attempt/"joint_d_owner_checks.json"
            check.write_text(json.dumps(dict(source_commit=source_commit,selection=selection,products=records,inputs=inputs,scientific_admission="separate review; not implied by owner success"),indent=2)+"\n")
            records.append(dict(basename=check.name,sha256=sha256(check),bytes=check.stat().st_size))
            status["stage"]="collector";save()
            with isolated.owned_worktree(local,source_commit,"source") as source:
                with isolated.collection_module(source) as collector:
                    collect_checked_bundle(collector,source,attempt,pending,source_commit,records)
            verify_zip(pending,records);private_inputs(environment);isolated.verify_ltsep_preservation(overlay)
        status["preservation"]=isolated.verify_preservation(repo,before)
        status.update(stage="verified",complete=True,zip_sha256=sha256(pending),zip_bytes=pending.stat().st_size,zip_path=str(output))
        save();os.replace(pending,output);return output
    except BaseException as exc:
        status.update(complete=False,error=type(exc).__name__+": "+str(exc))
        if pending.exists():status["inadmissible_partial_zip"]=str(pending)
        raise
    finally:
        try:
            require(sha256(index_name)==index_hash,"ordinary_index_bytes_changed")
            status["index_preserved_sha256"]=index_hash
            status["preservation"]=isolated.verify_preservation(repo,before)
            if overlay:status["ltsep_preservation"]=isolated.verify_ltsep_preservation(overlay)
        except BaseException as exc:
            status.update(complete=False,preservation_error=str(exc));save();raise
        save()

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True);p.add_argument("--source-commit",required=True)
    p.add_argument("--environment",type=Path,required=True);p.add_argument("--output",type=Path,help="Fresh ZIP under installed ltsep VOLATILEPATH (default: timestamped there)")
    a=p.parse_args(argv)
    try: print(execute(a.repo,a.source_commit,a.environment,a.output))
    except Exception as exc:print("Joint D owner failed: "+str(exc),file=sys.stderr);return 1
    return 0
if __name__=="__main__":raise SystemExit(main())
