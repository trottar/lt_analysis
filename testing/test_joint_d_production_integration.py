"""Selected configuration/persistence boundaries; no ROOT/farm claims."""
import ast
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"src/utility"),str(ROOT/"src/cuts")]
import background_config as bg
from frozen_manifest import write_joint_d_iteration_zero,load_joint_d_iteration_zero

class IntegrationBoundaries(unittest.TestCase):
    def test_default_runtime_hash_and_values_exact(self):
        source=subprocess.check_output(["git","show","0e0efb3bbe0325d3dd02164a893d90b8f699038e:src/utility/background_config.py"],cwd=ROOT).decode()
        before={"__name__":"reference_default","__file__":str(ROOT/"src/utility/background_config.py")}
        with mock.patch.dict(os.environ,{},clear=True):
            exec(compile(source,"reference_background_config.py","exec"),before)
            for q,w in bg.ANALYSIS_BINNING_CONFIG:
                self.assertEqual(bg.resolve_analysis_runtime_config(q,w),before["resolve_analysis_runtime_config"](q,w))
    def test_selector_and_bad_controls(self):
        with mock.patch.dict(os.environ,{},clear=True):
            self.assertEqual(bg.resolve_joint_d_selection()["estimator"],"legacy")
        for env in ({"LT_ANALYSIS_ESTIMATOR":"typo"},{"LT_ANALYSIS_JOINT_D_PROFILE":"colleague_q4p4"},
                    {"LT_ANALYSIS_JOINT_D_DRAWS":"3"},{"LT_ANALYSIS_ESTIMATOR":"joint_d","LT_ANALYSIS_JOINT_D_DRAWS":"1"}):
            with mock.patch.dict(os.environ,env,clear=True),self.assertRaises(ValueError):
                bg.resolve_joint_d_selection()
        with mock.patch.dict(os.environ,{"LT_ANALYSIS_ESTIMATOR":"joint_d","LT_ANALYSIS_JOINT_D_PROFILE":"colleague_q4p4"},clear=True):
            config=bg.resolve_analysis_runtime_config("4p4","2p74")
            self.assertEqual(config["num_phi_bins"],8)
            with self.assertRaises(ValueError): bg.resolve_analysis_runtime_config("3p0","2p32")
    def test_launch_validation_precedes_mutations(self):
        with self.assertRaisesRegex(ValueError,"before destructive"):
            bg.validate_joint_d_launch_arguments(["3p0","2p32"],environ={"LT_ANALYSIS_ESTIMATOR":"joint_d"})
        self.assertEqual(bg.validate_joint_d_launch_arguments(["-d","4p4","2p74"],environ={"LT_ANALYSIS_ESTIMATOR":"joint_d"})["estimator"],"joint_d")
        self.assertEqual(bg.validate_joint_d_launch_arguments([],environ={})["estimator"],"legacy")
        for name in ("run_Prod_Analysis.sh","run_xsect.sh"):
            source=(ROOT/name).read_text()
            guard=source.index("resolve_joint_d_selection()")
            self.assertLess(guard,source.index("LTSEP_FIELDS_SCRIPT="))
            if "git clean" in source: self.assertLess(guard,source.index("git clean"))
    def test_lossless_payload_and_stale_iteration_stop(self):
        metadata=dict(selection_fingerprint="a"*64,source_fingerprints=["b"*64],keys=["phi0"],profile="native",
            estimator="joint_d",models=["nominal_1.0","W01","W11","L27"],uncertainty_scope="U5 conditional",
            draw_schedule={"draws":128,"seed":202612040701})
        arrays={"signed":np.array([-1.2345678901234567,np.nan]),"valid":np.array([True,False]),
                "shared_multiplicity":np.array([[0,3],[2,1]],dtype=np.int64)}
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"frozen.npz"
            digest=write_joint_d_iteration_zero(path,metadata,arrays)
            meta,loaded=load_joint_d_iteration_zero(path,expected_sha256=digest,selection_fingerprint="a"*64)
            self.assertEqual(meta,metadata)
            for key,value in arrays.items(): np.testing.assert_array_equal(loaded[key],value)
            with self.assertRaises(ValueError): write_joint_d_iteration_zero(path,metadata,arrays)
            with self.assertRaises(ValueError): load_joint_d_iteration_zero(path,expected_sha256=digest,selection_fingerprint="wrong")
            path.write_bytes(path.read_bytes()+b"stale")
            with self.assertRaises(ValueError): load_joint_d_iteration_zero(path,expected_sha256=digest,selection_fingerprint="a"*64)


    def test_selected_averages_route_defaults_and_physics_lists(self):
        from test_joint_d_candidate_producer import load_functions
        namespace={"np":np}
        load_functions("src/binning/ave_per_bin.py",namespace,
            {"calculate_ave_data","_joint_d_selected_kinematic_averages"})
        lists={};load_functions("src/physics_lists.py",lists,{"create_lists","_create_joint_d_selected_lists"})
        metadata=dict(selection_fingerprint="c"*64,source_fingerprints=["d"*64],
            keys=[(0,j) for j in range(9)],profile="native",estimator="joint_d",
            models=["nominal_1.0","W01","W11","L27"],uncertainty_scope="U5 conditional",draw_schedule={"draws":4})
        arrays={}
        for ti in range(3):
            arrays[f"t{ti}_mask"]=np.array([True,True]+[False]*8)
            arrays[f"t{ti}_kinematic_phi"]=np.array([0,1,0,1])
            for name,value in (("Q2",[4.3,4.4,4.5,4.6]),("W",[2.72,2.73,2.74,2.75]),
                               ("t",[.45,.5,.55,.6]),("epsilon",[.48,.481,.482,.483])):
                arrays[f"t{ti}_kinematic_{name}"]=np.array(value)
            for model in metadata["models"]:
                arrays[f"t{ti}_kinematic_weight_{model}"]=np.array([4.,3.,-1.,2.])
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/"src/kaon").mkdir(parents=True)
            path=root/"payload.npz";digest=write_joint_d_iteration_zero(path,metadata,arrays)
            receipt=dict(path=str(path),sha256=digest,selection_fingerprint=metadata["selection_fingerprint"])
            hist=dict(phi_setting="Left",t_bins=np.linspace(.4,.9,4),phi_bins=np.linspace(-180.,180.,10),joint_d_payload_receipt=receipt)
            inp=dict(joint_d_selection=dict(estimator="joint_d",profile="native",draws=128,seed=202612040701),
                Q2min=4.,Q2max=5.,Wmin=2.6,Wmax=2.9,tmin=.4,tmax=.9,Epsmin=.4,Epsmax=.8,
                LTANAPATH=str(root),ParticleType="kaon",Q2="4p4",W="2p74",POL=1,EPSSET="low",EPSVAL=.4805,
                EbeamValLeft=["8.20883"],pThetaValLeft=["13.01"],pThetaValCenter=["13.0"])
            # No ROOT trees, ordinary parent cache, legacy subtraction or fallback
            # callable exists in this namespace; the changed arithmetic is real.
            result=namespace["calculate_ave_data"](["Q2","W","t","epsilon"],hist,hist["t_bins"],hist["phi_bins"],inp)
            edges=np.linspace(4.,5.,101);counts=np.histogram([4.3,4.4,4.5,4.6],bins=edges,weights=[4,3,-1,2])[0]
            expected=np.sum(counts*(edges[1:]+edges[:-1])/2)/counts.sum()
            self.assertEqual(result["Q2"][(0,0)]["Q2_ave"],expected)
            self.assertEqual(result["Q2"][(0,8)]["Q2_ave"],expected)
            self.assertEqual(result["Q2"][(0,0)]["estimator"],"joint_d")
            outputs=[];lists["create_lists"]({}, {},[hist],inp,["Left"],outputs)
            state_path=root/"src/kaon/joint_d_setting_Q4p4W2p74_Left_lowe.json"
            state=json.loads(state_path.read_text())
            self.assertEqual(state["averages"]["nominal_1.0"][0]["Q2"]["Q2_ave"],expected)
            self.assertEqual(state["payload_receipt"],receipt)
            self.assertIn("kaon/"+state_path.name,outputs)
            # An exact signed cancellation is unavailable, never a zero mean.
            arrays["t0_kinematic_weight_nominal_1.0"]=np.array([1.,-1.,1.,-1.])
            second=root/"unavailable.npz";sha=write_joint_d_iteration_zero(second,metadata,arrays)
            hist["joint_d_payload_receipt"]=dict(path=str(second),sha256=sha,selection_fingerprint=metadata["selection_fingerprint"])
            bad=namespace["calculate_ave_data"](["Q2"],hist,hist["t_bins"],hist["phi_bins"],inp)
            self.assertIsNone(bad["Q2"][(0,0)]["Q2_ave"])
            self.assertFalse(bad["Q2"][(0,0)]["available"])
        # The entire unselected averaging calculation remains the same AST.
        base=subprocess.check_output(["git","show","0e0efb3bbe0325d3dd02164a893d90b8f699038e:src/binning/ave_per_bin.py"],cwd=ROOT).decode()
        old=next(n for n in ast.parse(base).body if isinstance(n,ast.FunctionDef) and n.name=="calculate_ave_data")
        new=next(n for n in ast.parse((ROOT/"src/binning/ave_per_bin.py").read_text()).body if isinstance(n,ast.FunctionDef) and n.name==old.name)
        new.body=new.body[2:]
        self.assertEqual(ast.dump(old),ast.dump(new))

    def test_existing_lt_script_consumes_full_covariance_without_root_graphs(self):
        with tempfile.TemporaryDirectory() as directory:
            import shutil
            root=Path(directory);src=root/"src";(src/"models").mkdir(parents=True);(src/"kaon/xsects").mkdir(parents=True)
            for name in ("src/models/lt_2D_fit.py","src/cuts/joint_d_statistics.py","src/cuts/joint_d_fit.py", "src/utility/background_config.py"):
                target=root/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/name,target)
            phi=np.arange(-160.,181.,40.);n=len(phi)
            arrays={};models=["nominal_1.0","W01","W11","L27"]
            truth={"nominal_1.0":np.array([5.,10.,-.7,.4]),"W01":np.array([5.1,10.,-.7,.4]),
                   "W11":np.array([5.,10.2,-.7,.4]),"L27":np.array([5.,10.,-.6,.4])}
            for model in models:
                for eps,val in (("lowe",.4805),("highe",.7148)):
                    design=np.column_stack((np.ones(n),np.full(n,val),np.sqrt(2*val*(1+val))*np.cos(np.deg2rad(phi)),val*np.cos(2*np.deg2rad(phi))))
                    prefix=f"{eps}_t0_{model}"
                    arrays[prefix+"_valid"]=np.ones(n,bool);arrays[prefix+"_phi"]=phi;arrays[prefix+"_epsilon"]=np.full(n,val)
                    arrays[prefix+"_U5_values"]=design@truth[model]
                    arrays[prefix+"_U5_covariance"]=np.eye(n)*.03+np.ones((n,n))*.01
                    arrays[prefix+"_U3_covariance"]=arrays[prefix+"_U5_covariance"]*.8
            meta=dict(schema="joint_d_unseparated/v1",models=models,t_edges=[.4,.58])
            np.savez_compressed(src/"kaon/joint_d_unseparated.npz",__metadata__=np.asarray(json.dumps(meta)),**arrays)
            kin={model:[dict(Q2=4.4,W=2.74,theta_cm_deg=25.)] for model in models}
            (src/"kaon/joint_d_average_kinematics.json").write_text(json.dumps(kin))
            env={**os.environ,"LT_ANALYSIS_ESTIMATOR":"joint_d"}
            process=subprocess.run([sys.executable,"-B",str(src/"models/lt_2D_fit.py"),"kaon","1","4p4","2p74",".4805",".7148"],capture_output=True,text=True,env=env)
            self.assertEqual(process.returncode,0,process.stdout+process.stderr)
            with np.load(src/"kaon/joint_d_separated.npz",allow_pickle=False) as saved:
                np.testing.assert_allclose(saved["t0_nominal_1.0_coefficients"],truth["nominal_1.0"],rtol=2e-8,atol=2e-8)
                np.testing.assert_allclose(saved["t0_signed_model_responses"],[[.1,0,0,0],[0,.2,0,0],[0,0,.1,0]],atol=2e-8)
                self.assertTrue(np.any(abs(saved["t0_nominal_1.0_covariance"]-np.diag(np.diag(saved["t0_nominal_1.0_covariance"])))>0))
                np.testing.assert_allclose(saved["t0_nominal_1.0_covariance_U3"],saved["t0_nominal_1.0_covariance"]*.8,rtol=2e-6,atol=1e-8)
            self.assertTrue((src/"kaon/xsects/x_sep.pl_Q44W274.dat").is_file())


class SelectedAdditionalGates(unittest.TestCase):
    def test_colleague_projection_and_real_run_timing_pid_polygon_source_binding(self):
        row=bg.joint_d_colleague_configuration(dict(EPSSET="low"),"Left")
        self.assertEqual(len(row["scientific_configuration"]["analysis"]["hgcer_hole"]),360)
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);sources={role:root/(role+".root") for role in ("data","dummy")}
            for role,path in sources.items():path.write_bytes((role+" fixture classified source").encode())
            owner=root/"original-owner.json";owner.write_text('{"fixture":"IO only; no farm/source admission"}')
            record=dict(schema="joint_d_colleague_upstream_selection/v1",raw_mm_field="MM",raw_t_expression="-MandelT",scientific_configuration=row["scientific_configuration"],
                scientific_projection_sha256=row["scientific_projection_sha256"],hgcer_coordinates=["P_hgcer_xAtCer","P_hgcer_yAtCer"],
                hgcer_sense="outside",hgcer_endpoint_rule="ROOT.TCutG.IsInside",rejected_event_recoverability="original upstream population retained",
                classified_sources={role:hashlib.sha256(path.read_bytes()).hexdigest() for role,path in sources.items()},
                owner_records={str(owner):hashlib.sha256(owner.read_bytes()).hexdigest()})
            inp=dict(EPSSET="low",runNumLeft=" ".join(map(str,row["scientific_configuration"]["data_runs"])),cut_mode="poly",poly_points=row["scientific_configuration"]["analysis"]["diamond_vertices"],mm_min=1.1,mm_max=1.16)
            proof=root/"proof.json";proof.write_text(json.dumps(record))
            with mock.patch.dict(os.environ,{"LT_JOINT_D_COLLEAGUE_LEFT_LOW_SELECTION":str(proof)},clear=True):
                good=bg.validate_joint_d_colleague_inputs(inp,"Left",sources)
                self.assertEqual(good["scientific_projection_sha256"],row["scientific_projection_sha256"])
                with self.assertRaisesRegex(ValueError,"diamond/preselected"):
                    bg.validate_joint_d_colleague_inputs(dict(inp,poly_points=[[0.,0.],[1.,1.],[0.,1.]]),"Left",sources)
                selected=dict(inp,joint_d_selection=dict(estimator="joint_d",profile="colleague_q4p4",draws=128,seed=1))
                shifts=bg.joint_d_profile_shifts(dict(mm_shift={"shift":99.},t_shift={"shift":98.}),selected,"Left")
                self.assertEqual(shifts["mm_shift"]["shift"],row["scientific_configuration"]["analysis"]["mm_shift"])
                self.assertEqual(shifts["t_shift"]["shift"],row["scientific_configuration"]["analysis"]["t_shift"])
                with self.assertRaisesRegex(ValueError,"run membership"):
                    bg.validate_joint_d_colleague_inputs(dict(inp,runNumLeft=inp["runNumLeft"]+" 4972"),"Left",sources)
                from copy import deepcopy
                for field in ("prompt_cuts","random_cuts","rf_shifts","hgcer_hole"):
                    bad=deepcopy(record);bad["scientific_configuration"]["analysis"][field]=[]
                    proof.write_text(json.dumps(bad))
                    with self.assertRaisesRegex(ValueError,"scientific_configuration"):
                        bg.validate_joint_d_colleague_inputs(inp,"Left",sources)
                proof.write_text(json.dumps(record));sources["data"].write_bytes(b"different source")
                with self.assertRaisesRegex(ValueError,"source hash"):
                    bg.validate_joint_d_colleague_inputs(inp,"Left",sources)
            with mock.patch.dict(os.environ,{},clear=True),self.assertRaisesRegex(ValueError,"unavailable"):
                bg.validate_joint_d_colleague_inputs(inp,"Left",sources)
        # Default callers receive the exact existing polygon object.
        ordinary=object()
        with mock.patch.dict(os.environ,{},clear=True):self.assertIs(bg.joint_d_hgcer_cut({},"Left",ordinary),ordinary)

    def test_five_setting_combination_and_closed_iteration_overlay(self):
        from frozen_manifest import selected_setting_states
        from joint_d_statistics import StatisticsUnavailable,MODELS
        nodes=ast.parse((ROOT/"src/average_ratios.py").read_text()).body
        namespace={};exec(compile(ast.Module(body=[n for n in nodes if isinstance(n,ast.FunctionDef) and n.name=="combine_selected_settings"],type_ignores=[]),"actual_average_ratios_owner","exec"),namespace)
        combine_selected_settings=namespace["combine_selected_settings"]
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);data=root/"kaon";data.mkdir();rng=np.random.default_rng(61)
            states=[]
            for index,(setting,epsilon) in enumerate((("Left","lowe"),("Center","lowe"),("Left","highe"),("Center","highe"),("Right","highe"))):
                fingerprint=hashlib.sha256((setting+epsilon+" IO fixture").encode()).hexdigest()
                arrays={};current={}
                for ti in range(3):
                    reference=np.r_[np.full(9,2.),0.];central=np.r_[np.linspace(-.2,1.5,9)+index*.01,0.]
                    m=rng.integers(1,4,size=(16,9));weights=np.full(9,3.)
                    arrays[f"t{ti}_mask"]=np.array([True]*9+[False])
                    for role in ("physical_pion","kaon_pre_pion","pi_n","pi_delta","pi_sidis","klambda_simc","sigma_population"):
                        for field,value in dict(source=np.array([f"IO_{index}_{role}"]),tree=np.array(["IO_tree"]),entry=np.array([ti]),w=np.array([1.])).items():
                            arrays[f"t{ti}_population_{role}_{field}"]=value
                    for model_index,model in enumerate(MODELS):arrays[f"t{ti}_{model}_yield"]=central+model_index*.01
                    arrays[f"t{ti}_original_reference"]=reference
                    arrays[f"t{ti}_lambda_original_w"]=np.full(9,2.);arrays[f"t{ti}_lambda_original_bins"]=np.full(9,71)
                    arrays[f"t{ti}_lambda_original_phi"]=np.arange(9);arrays[f"t{ti}_lambda_multiplicities"]=m
                    current[f"t{ti}_current_lambda_weights"]=weights;current[f"t{ti}_original_reference"]=np.r_[weights,0.]
                    for mode in ("U3","U5"):
                        draws=np.empty((16,10,2));draws[:,:,0]=central+rng.normal(0,.02,size=(16,10))
                        draws[:,:,1]=reference if mode=="U3" else np.column_stack((2*m,np.zeros(16)))
                        arrays[f"t{ti}_{mode}_data_reference_draws"]=draws
                        updated=draws.copy();updated[:,:,1]=np.r_[weights,0.] if mode=="U3" else np.column_stack((3*m,np.zeros(16)))
                        current[f"t{ti}_{mode}_data_reference_draws"]=updated
                keys=[[ti,j,float(-160+j*40)] for ti in range(3) for j in range(9)]
                metadata=dict(estimator="joint_d",models=list(MODELS),profile="native",keys=keys,source_fingerprints=[fingerprint],selection_fingerprint=fingerprint,uncertainty_scope="IO fixture",draw_schedule=dict(draws=16,seed=61))
                payload=root/(setting+epsilon+".npz");digest=write_joint_d_iteration_zero(payload,metadata,arrays)
                ref=root/(setting+epsilon+"-current.npz")
                np.savez_compressed(ref,__selection_fingerprint__=np.asarray(fingerprint),**current)
                state=dict(schema="joint_d_selected_setting/v1",estimator="joint_d",Q2="4p4",W="2p74",setting=setting,epsilon=epsilon,models=list(MODELS),profile="native",t_edges=np.linspace(.4,.9,4).tolist(),phi_edges=np.linspace(-180,180,10).tolist(),payload_receipt=dict(path=str(payload),sha256=digest,selection_fingerprint=fingerprint),reference_state=dict(path=str(ref),sha256=hashlib.sha256(ref.read_bytes()).hexdigest()))
                path=data/f"joint_d_setting_Q4p4W2p74_{setting}_{epsilon}.json";path.write_text(json.dumps(state));states.append((path,state,current))
            loaded=selected_setting_states(root,"kaon","4p4","2p74");self.assertEqual(len(loaded),5)
            result=combine_selected_settings(root,"kaon","4p4","2p74")
            with np.load(result,allow_pickle=False) as saved:
                self.assertLess(saved["lowe_t0_nominal_1.0_ratio"][0],0)
                np.testing.assert_allclose(saved["lowe_t0_W01_ratio"]-saved["lowe_t0_nominal_1.0_ratio"],np.full(9,.01/3),atol=1e-16)
            path,state,current=states[0];good=state["phi_edges"];state["phi_edges"]=np.linspace(-160,200,10).tolist();path.write_text(json.dumps(state))
            with self.assertRaisesRegex(StatisticsUnavailable,"profile/grid"):
                selected_setting_states(root,"kaon","4p4","2p74")
            state["phi_edges"]=good
            original_receipt=dict(state["payload_receipt"])
            meta,values=load_joint_d_iteration_zero(original_receipt["path"],expected_sha256=original_receipt["sha256"],selection_fingerprint=original_receipt["selection_fingerprint"])
            values["t0_mask"]=np.ones(9,bool);wrong=root/"wrong-mask.npz"
            bad_sha=write_joint_d_iteration_zero(wrong,meta,values)
            state["payload_receipt"]=dict(original_receipt,path=str(wrong),sha256=bad_sha);path.write_text(json.dumps(state))
            with self.assertRaisesRegex(StatisticsUnavailable,"mask/grid"):
                selected_setting_states(root,"kaon","4p4","2p74")
            state["payload_receipt"]=original_receipt
            current["t0_U5_data_reference_draws"][:,:,0]+=1.
            ref=Path(state["reference_state"]["path"])
            np.savez_compressed(ref,__selection_fingerprint__=np.asarray(state["payload_receipt"]["selection_fingerprint"]),**current)
            state["reference_state"]["sha256"]=hashlib.sha256(ref.read_bytes()).hexdigest();path.write_text(json.dumps(state))
            with self.assertRaisesRegex(StatisticsUnavailable,"frozen data"):
                selected_setting_states(root,"kaon","4p4","2p74")

    def test_sigma_checker_runtime_selection_moment_binding(self):
        tree=ast.parse((ROOT/"src/cuts/pion_t_bin_parents.py").read_text());node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="_validate_joint_d_sigma_moment_binding")
        ns={};exec(compile(ast.Module(body=[node],type_ignores=[]),"actual_sigma_binding","exec"),ns)
        moments=dict(count=np.array([[0,2,0],[0,1,0],[0,0,0]]),signed=np.array([[0.,3.,0.],[0.,-1.,0.],[0.,0.,0.]]),sumw2=np.array([[0.,5.,0.],[0.,1.,0.],[0.,0.,0.]]))
        receipt=dict(broad_spectra={"total":{"t_bin1/phi_bin1":{"1":dict(count=2,sum_Weight=3.,sumw2_Weight=5.)},"t_bin1/phi_bin2":{"1":dict(count=1,sum_Weight=-1.,sumw2_Weight=1.)}}})
        ns["_validate_joint_d_sigma_moment_binding"](receipt,moments,0,2)
        receipt["broad_spectra"]["total"]["t_bin1/phi_bin1"]["1"]["sumw2_Weight"]=6.
        with self.assertRaisesRegex(ValueError,"signed moment"):
            ns["_validate_joint_d_sigma_moment_binding"](receipt,moments,0,2)

    def test_exact_cached_payload_relocation_and_tamper_stop(self):
        from frozen_manifest import bind_joint_d_cached_payloads
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);(root/"root").mkdir()
            metadata=dict(estimator="joint_d",models=["nominal_1.0","W01","W11","L27"],profile="native",keys=["phi0"],source_fingerprints=["b"*64],selection_fingerprint="a"*64,uncertainty_scope="fixture",draw_schedule=dict(draws=2,seed=1))
            target=root/"root/frozen.npz";sha=write_joint_d_iteration_zero(target,metadata,{"signed":np.array([-2.,3.])})
            old=dict(path=str(root/"removed-owned-worktree/frozen.npz"),sha256=sha,selection_fingerprint="a"*64)
            manifest=dict(joint_d_payloads={"low":{"Left":dict(old)}});hist=dict(joint_d_payload_receipt=dict(old))
            bind_joint_d_cached_payloads(manifest,[hist],root)
            self.assertEqual(hist["joint_d_payload_receipt"]["path"],str(target))
            self.assertEqual(hist["joint_d_payload_receipt"]["sha256"],sha)
            target.write_bytes(target.read_bytes()+b"tampered")
            with self.assertRaisesRegex(ValueError,"outer identity"):
                bind_joint_d_cached_payloads(manifest,[hist],root)

    def test_original_colleague_archive_authentication(self):
        import zipfile
        path=Path(os.environ["LT_JOINT_D_TEST_COLLEAGUE_ARCHIVE"])
        profile=json.loads((ROOT/"input/kaon/joint_d_q4p4_colleague_profile.json").read_text())
        self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),profile["original_archive_sha256"])
        with zipfile.ZipFile(path) as archive:
            common=archive.read(profile["common_mm_configuration_member"])
            self.assertEqual(hashlib.sha256(common).hexdigest(),profile["common_mm_configuration_sha256"])
            self.assertEqual(json.loads(common),profile["common_mm_configuration"])
            for key,row in profile["settings"].items():
                content=archive.read(row["configuration_member"])
                self.assertEqual(hashlib.sha256(content).hexdigest(),row["configuration_sha256"])
                original=json.loads(content)
                self.assertEqual({name:original[name] for name in row["scientific_configuration"]},row["scientific_configuration"])
                setting,eps=key.split("_")
                self.assertEqual(bg.joint_d_colleague_configuration(dict(EPSSET=eps),setting)["scientific_projection_sha256"],row["scientific_projection_sha256"])

    def test_selected_iteration_reuses_frozen_data_and_original_mc_draws(self):
        from frozen_manifest import lambda_ancestry
        tree_source=ast.parse((ROOT/"src/binning/calculate_yield.py").read_text())
        functions=[n for n in tree_source.body if isinstance(n,ast.FunctionDef) and n.name in ("_joint_d_selected_reference","grab_yield_data")]
        ns=dict(np=np);exec(compile(ast.Module(body=functions,type_ignores=[]),"actual_selected_iteration","exec"),ns)
        class Tree:
            def __init__(self):self.rows=[dict(Q2=4.4,W=2.74,t=-.5,epsilon=.4805,missmass=1.12,phipq=-2.,iter_weight=2.),dict(Q2=4.4,W=2.74,t=-.5,epsilon=.4805,missmass=1.12,phipq=1.,iter_weight=3.)]
            def GetName(self):return "h10"
            def GetEntries(self):return len(self.rows)
            def GetEntry(self,i):self.__dict__.update(self.rows[i]);return 1
        tree=Tree();fields=["Q2","W","t","epsilon","missmass","phipq"]
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);phi=np.linspace(-180,180,10);t=[.4,.9]
            arrays={"t0_lambda_original_w":np.array([1.,2.]),"t0_lambda_original_entry":np.array([0,1]),
                "t0_lambda_initial_normalization":np.asarray(1.),"t0_lambda_tree_entries":np.asarray(2),
                "t0_lambda_original_bins":np.array([71,71]),"t0_lambda_original_phi":np.array([1,5]),
                "t0_lambda_multiplicities":np.array([[1,0],[0,1],[2,1]]),"t0_nominal_1.0_yield":np.arange(10,dtype=float),"t0_mask":np.array([True]*9+[False])}
            for name,values in dict(Q2=[4.4,4.4],W=[2.74,2.74],t=[.5,.5],epsilon=[.4805,.4805],mm=[1.12,1.12],phi_value=[-2.*180/np.pi,180/np.pi]).items():arrays["t0_lambda_original_"+name]=np.array(values)
            for mode in ("U3","U5"):
                arrays["t0_"+mode+"_data_reference_draws"]=np.arange(60,dtype=float).reshape(3,10,2)+1
            metadata=dict(estimator="joint_d",models=["nominal_1.0","W01","W11","L27"],profile="native",keys=["fixture"],
                source_fingerprints=["b"*64],selection_fingerprint="a"*64,uncertainty_scope="fixture conditional",draw_schedule=dict(draws=3,seed=7),
                parent_bindings=[dict(lambda_ancestry_fields=fields,lambda_ancestry_sha256=lambda_ancestry(tree,fields))])
            path=root/"iteration0.npz";digest=write_joint_d_iteration_zero(path,metadata,arrays)
            hist=dict(phi_setting="Left",t_bins=t,phi_bins=phi,joint_d_payload_receipt=dict(path=str(path),sha256=digest,selection_fingerprint="a"*64),normfac_simc=1.,InFile_SIMC=type("File",(),{"Get":lambda self,name:tree})())
            inp=dict(OUTPATH=str(root),EPSSET="low",iter_num=1,joint_d_selection=dict(estimator="joint_d",profile="native",draws=3,seed=7))
            result=ns["_joint_d_selected_reference"]("yield",hist,t,phi,inp,True)
            self.assertEqual(result[(0,1)]["yield"],2.);self.assertEqual(result[(0,5)]["yield"],3.)
            current=hist["_joint_d_selected_yields"]["arrays"]
            for mode in ("U3","U5"):
                np.testing.assert_array_equal(current["t0_"+mode+"_data_reference_draws"][:,:,0],arrays["t0_"+mode+"_data_reference_draws"][:,:,0])
            np.testing.assert_array_equal(current["t0_U5_data_reference_draws"][:,1,1],[2.,0.,4.])
            np.testing.assert_array_equal(current["t0_U3_data_reference_draws"][:,1,1],[2.,2.,2.])
            data=ns["grab_yield_data"]([hist],["Left"],inp)
            self.assertEqual(data["binned_DATA"]["Left"]["yield"][(0,1)]["yield"],1.)
            tree.rows[0]["missmass"]=1.2
            with self.assertRaisesRegex(ValueError,"ancestry changed"):ns["_joint_d_selected_reference"]("yield",hist,t,phi,inp,True)
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),digest)

    def test_selected_runtime_yield_calculation_with_explicit_source_io_fixture(self):
        # The archived scientific operands stay authenticated and unchanged.
        # Missing historical MC tree and kinematic columns below are explicitly
        # synthetic IO fixtures, never presented as recovered event provenance.
        import test_joint_d_candidate_producer as producer
        from joint_d_statistics import MODELS
        from copy import deepcopy
        artifacts=producer.reference.Artifacts([Path(os.environ["LT_JOINT_D_TEST_ARTIFACT_ROOT"]),Path(os.environ["LT_JOINT_D_TEST_OPERAND_ROOT"])])
        config_namespace=dict(np=np)
        producer.load_functions("src/cuts/pion_t_bin_parents.py",config_namespace,{"_joint_d_runtime_fit_parameters"})
        runtime_configs={}
        for setting in ("Left_lowe","Center_lowe","Left_highe","Center_highe","Right_highe"):
            source_fixture=producer.fixture(artifacts,setting)
            runtime_configs[setting]=[]
            for operand in source_fixture[-1]["operands"]:
                runtime_inp=dict(source_fixture[1],proton_cleaning_config=bg.get_proton_contamination_cleaning_config(inp_dict=source_fixture[1],phi_setting=setting.split("_")[0]))
                actual=config_namespace["_joint_d_runtime_fit_parameters"](runtime_inp,setting.split("_")[0],operand["alignment"],0.,artifacts.current)
                runtime_configs[setting].append(actual)
                # Scientific operand fields only: fitter options and controls.
                for model in MODELS:
                    for key in ("pion_config","kaon_config","gauge_window"):
                        reference=operand["parameters"][model][key]
                        if key in ("pion_config","kaon_config"):
                            reference={field:reference[field] for field in actual[model][key]}
                        producer.reference.equal_tree(actual[model][key],reference)
        f=producer.fixture(artifacts,"Left_lowe");operands=deepcopy(f[-1]["operands"])
        for ti,operand in enumerate(operands):
            operand["parameters"]=runtime_configs["Left_lowe"][ti]
            operand["binding"].update(lambda_tree_entries=100,lambda_ancestry_fields=["Q2"],lambda_ancestry_sha256="f"*64)
            for role in ("kaon_pre_pion","physical_pion","klambda_simc"):
                population=operand["populations"][role];n=len(population["w"])
                for name,value in dict(Q2=4.4,W=2.74,t=.48+ti*.16,epsilon=.4805).items():population[name]=np.full(n,value)
                population["mm"]=.7+(np.asarray(population["bins"])-.5)*.006
                population["phi_value"]=-180.+(np.asarray(population["phi"])+.5)*40.
                population["allcuts"]=np.ones(n,bool)
                if "tree" not in population:population["tree"]=np.full(n,"synthetic_IO_fixture_h10")
            for role,population in {**operand["populations"],**operand["raw_pion_populations"]}.items():
                n=len(population["w"])
                if "source" not in population:population["source"]=np.full(n,"synthetic_IO_"+role)
                if "tree" not in population:population["tree"]=np.full(n,"synthetic_IO_fixture_h10")
                if "entry" not in population:population["entry"]=np.arange(n)
            raw=operand["sigma_raw"];rows=[]
            for phi,bin_index in np.argwhere(raw["values"]>0):
                total=float(raw["values"][phi,bin_index]);variance=float(raw["variances"][phi,bin_index])
                n=max(2,int(np.ceil(total*total/variance))+1)
                deviation=np.sqrt(max(0.,(variance-total*total/n)/(n*(n-1))))
                weights=np.full(n,total/n-deviation);weights[-1]=total/n+(n-1)*deviation
                for j,weight in enumerate(weights):rows.append((weight,bin_index,phi,j))
            population={name:np.asarray([row[index] for row in rows]) for name,index in (("w",0),("bins",1),("phi",2),("entry",3))}
            population["entry"]=np.arange(len(rows));n=len(rows)
            for name,value in dict(Q2=4.4,W=2.74,t=.48+ti*.16,epsilon=.4805).items():population[name]=np.full(n,value)
            population.update(source=np.full(n,"synthetic_sigma_kinematic_IO"),tree=np.full(n,"fixture"),allcuts=np.ones(n,bool))
            operand["sigma_population"]=population
        namespace=dict(np=np)
        producer.load_functions("src/binning/calculate_yield.py",namespace,{"calculate_yield_data","_calculate_joint_d_runtime_yields"})
        with tempfile.TemporaryDirectory() as directory:
            hist=dict(phi_setting="Left",normfac_simc=1.,_joint_d_runtime_operands=tuple(operands),_joint_d_runtime_owners=artifacts.current)
            inp=dict(Q2="4p4",W="2p74",EPSSET="low",OUTPATH=directory,OutFilename="fixture",joint_d_selection=dict(estimator="joint_d",profile="native",draws=8,seed=71))
            result=namespace["calculate_yield_data"]("yield",hist,producer.T,producer.PHI,inp)
            self.assertTrue(result);receipt=hist["joint_d_payload_receipt"]
            metadata,a=load_joint_d_iteration_zero(receipt["path"],expected_sha256=receipt["sha256"],selection_fingerprint=receipt["selection_fingerprint"])
            self.assertEqual(metadata["draw_schedule"]["draws"],8)
            for ti in range(3):
                bank=artifacts.npz(producer.reference.RELEASE,"results/cohort_Left_lowe_"+str(ti+1)+".npz")
                expected=bank["nominal_1.0_Liso"][0,:,68:77].sum(axis=1)
                np.testing.assert_allclose(a[f"t{ti}_nominal_1.0_yield"],expected,atol=2e-10,rtol=2e-10)
                for model in MODELS:self.assertIn(f"t{ti}_{model}_yield",a)
                self.assertEqual(a[f"t{ti}_U5_data_reference_draws"].shape,(8,10,2))
            with self.assertRaisesRegex(ValueError,"parent/source binding|applied twice"):
                namespace["calculate_yield_data"]("yield",hist,producer.T,producer.PHI,inp)

    def test_existing_unseparated_adapter_directional_io_and_nominal_restore(self):
        from joint_d_statistics import MODELS,StatisticsUnavailable
        nodes=ast.parse((ROOT/"src/calc_xsect.py").read_text()).body
        namespace={};exec(compile(ast.Module(body=[n for n in nodes if isinstance(n,ast.FunctionDef) and n.name=="selected_unseparated"],type_ignores=[]),"actual_calc_xsect_owner","exec"),namespace)
        selected_unseparated=namespace["selected_unseparated"]
        # External Fortran IO fixture ONLY: actual xmodel/Fortran compilation
        # remains unverified locally. Changed ratio/covariance arithmetic is real.
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);src=root/"src";data=src/"kaon";(data/"averages").mkdir(parents=True);(data/"xsects").mkdir()
            phi=np.arange(-160.,181.,40.);n=len(phi);cov=np.eye(n)*.03+np.ones((n,n))*.01
            arrays={};kin={}
            for model_index,model in enumerate(MODELS):
                kin[model]=[dict(W=2.74+model_index*.001,W_err=.01,Q2=4.4,Q2_err=.02,t=.5,t_err=.01,theta_cm_deg=25.)]
                for eps in ("lowe","highe"):
                    arrays[f"{eps}_t0_{model}_ratio"]=np.linspace(-.2,1.,n)+model_index*.01
                    for mode in ("U3","U5"):
                        arrays[f"{eps}_t0_{mode}_covariance"]=cov*(.8 if mode=="U3" else 1.)
                        arrays[f"{eps}_t0_{mode}_valid"]=np.ones(n,bool)
            meta=dict(schema="joint_d_combined_ratios/v1",models=list(MODELS),t_edges=[.4,.58],phi_edges=np.linspace(-180,180,10).tolist(),profile="native")
            np.savez_compressed(data/"joint_d_combined_ratios.npz",__metadata__=np.asarray(json.dumps(meta)),**arrays)
            (data/"joint_d_average_kinematics.json").write_text(json.dumps(kin))
            seen=[]
            def fortran_io(command,**kw):
                model=kw["env"]["LT_JOINT_D_MODEL"];seen.append(model)
                for eps,val in (("lowe",.4805),("highe",.7148)):
                    factor=2.+.2*np.cos(np.deg2rad(phi))
                    rows=np.column_stack((np.zeros((n,2)),factor,np.full(n,val),np.full(n,25.),phi,np.full(n,.49),np.full(n,2.74),np.full(n,4.4)))
                    np.savetxt(data/"xsects"/f"x_unsep.pl_Q44W274_{round(val*100):02d}.dat.joint_d_{model}",rows,fmt="%.17g")
                return subprocess.CompletedProcess(command,0,stdout="",stderr="")
            with mock.patch("subprocess.run",side_effect=fortran_io):target=selected_unseparated(src,"kaon",1,"4p4","2p74",.4805,.7148)
            self.assertEqual(seen,list(MODELS))
            with np.load(target,allow_pickle=False) as saved:
                factor=2.+.2*np.cos(np.deg2rad(phi))
                np.testing.assert_allclose(saved["lowe_t0_nominal_1.0_U5_values"],factor*arrays["lowe_t0_nominal_1.0_ratio"],atol=0,rtol=0)
                np.testing.assert_allclose(saved["lowe_t0_nominal_1.0_U5_covariance"],factor[:,None]*cov*factor[None,:],atol=0,rtol=0)
                self.assertLess(saved["lowe_t0_nominal_1.0_U5_values"][0],0)
            ordinary=np.loadtxt(data/"averages/aver.pl_Q44W274_48.dat")
            np.testing.assert_array_equal(ordinary[:,0],arrays["lowe_t0_nominal_1.0_ratio"])
            self.assertEqual(np.loadtxt(data/"averages/avek.Q44W274.dat")[0],2.74)
            # A successful child which writes only one epsilon cannot accept
            # stale previous files. They are removed before each model child.
            def partial(command,**kw):return subprocess.CompletedProcess(command,0,stdout="",stderr="")
            with mock.patch("subprocess.run",side_effect=partial),self.assertRaises(FileNotFoundError):
                selected_unseparated(src,"kaon",1,"4p4","2p74",.4805,.7148)
        source=(ROOT/"src/calc_xsect.f").read_text()
        self.assertIn("(-180.+(ip-0.5)*360./nphi)*acos(-1.)/180.",source)
        self.assertLess(source.index("(-180.+(ip-0.5)*360./nphi)"),source.index("call xmodel("))

    def test_actual_generic_collector_positive_and_missing_product_failure(self):
        # Container/IO contract only; no scientific fixture is represented as
        # passed production evidence. The owner checks science before this call.
        import run_joint_d_production_gate as owner
        collector=owner.isolated.collector
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);attempt=root/"attempt";attempt.mkdir()
            profile=collector.load_validation_profile(ROOT/owner.PROFILE);records=[]
            for declaration in profile["artifacts"]["global"]:
                path=attempt/declaration["basename_template"];path.write_bytes(b"{}" if declaration["kind"]=="json" else b"container IO fixture")
            for setting in profile["settings"]:
                for declaration in profile["artifacts"]["settings"]:
                    path=attempt/declaration["basename_template"].format(**setting);path.write_bytes(b"{}" if declaration["kind"]=="json" else b"container IO fixture")
            for path in attempt.iterdir():records.append(dict(basename=path.name,bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
            def source_io(command,cwd):return dict(command=list(command),returncode=0,stdout=("f"*40+"\n") if list(command)[:2]==["git","rev-parse"] else "",stderr="")
            target=root/"positive.zip"
            result=owner.collect_checked_bundle(collector,ROOT,attempt,target,"f"*40,records,command_runner=source_io)
            self.assertTrue(result["manifest"]["complete"]);self.assertEqual(result["returncode"],0)
            (attempt/"joint_d_separated.npz").unlink()
            with self.assertRaisesRegex(ValueError,"incomplete"):
                owner.collect_checked_bundle(collector,ROOT,attempt,root/"failed.zip","f"*40,records,command_runner=source_io)

    def test_owner_rejects_child_partial_and_collector_failures(self):
        sys.path.insert(0,str(ROOT/"testing"))
        import run_joint_d_production_gate as owner
        from contextlib import contextmanager
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);repo=root/"repo";repo.mkdir();work=root/"analysis";work.mkdir()
            (repo/"index").write_bytes(b"original fixture index")
            state=dict(head="f"*40,origin_test="f"*40,branch="test",porcelain="",farm_local_sha256={})
            @contextmanager
            def owned(*args):yield work
            def child(worktree,path,env):path.write_text("Low Epsilon Completed!\n");return child.code
            envfile=root/"environment.json";original=root/"input";original.write_bytes(b"original")
            envfile.write_text(json.dumps(dict(environment={"LT_ANALYSIS_ESTIMATOR":"joint_d"},inputs={str(original):hashlib.sha256(original.read_bytes()).hexdigest()})))
            for code in (4,0):
                child.code=code;target=root/(str(code)+".zip")
                with mock.patch.object(owner.isolated,"snapshot",return_value=state),mock.patch.object(owner.isolated,"git",return_value="index"),mock.patch.object(owner.isolated,"owned_worktree",owned),mock.patch.object(owner.isolated,"prepare_runtime_overlay",return_value=({},dict(baseline_paths={}))),mock.patch.object(owner.isolated,"probe_paths",return_value=[dict(paths={})]),mock.patch.object(owner.isolated,"external_symlink_preflight",return_value={}),mock.patch.object(owner.isolated,"run_analysis",side_effect=child),mock.patch.object(owner.isolated,"verify_preservation",return_value={"passed":True}),mock.patch.object(owner.isolated,"verify_ltsep_preservation",return_value={"passed":True}):
                    with self.assertRaises(ValueError):owner.execute(repo,"f"*40,envfile,target)
                self.assertFalse(target.exists());status=json.loads(target.with_suffix(".attempt").joinpath("status.json").read_text())
                self.assertFalse(status["complete"]);self.assertEqual(status["stage"],"ordinary_launcher")
            import zipfile
            bad=root/"partial.zip"
            with zipfile.ZipFile(bad,"w") as archive:archive.writestr("manifest.json",json.dumps(dict(complete=False,errors=["missing required product"])))
            with self.assertRaises(ValueError):owner.verify_zip(bad,[])

if __name__=="__main__": unittest.main(verbosity=2)
