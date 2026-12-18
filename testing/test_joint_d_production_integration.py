"""Selected configuration/persistence boundaries; no ROOT/farm claims."""
import ast
import hashlib
import json
import os
import shutil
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

def _bash():
    if os.name != "nt":
        return shutil.which("bash")
    git = Path(shutil.which("git"))
    return str(git.parents[1] / "bin/bash.exe")


def _source_functions(path, names, namespace):
    tree = ast.parse((ROOT / path).read_bytes())
    definitions = [node for node in tree.body
                   if isinstance(node, ast.FunctionDef) and node.name in names]
    if {node.name for node in definitions} != set(names):
        raise AssertionError(f"Missing source functions in {path}")
    exec(compile(ast.Module(body=definitions, type_ignores=[]), str(path), "exec"), namespace)
    return namespace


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
    def test_exact_owner_launcher_arguments_reach_dispatch_without_stdin(self):
        # Execute the source-exact launcher prefix through its real combine
        # predicate. External paths, cleanup and symlink IO are disposable
        # fixtures; no production merge, analyzer or farm command is executed.
        source=(ROOT/"run_Prod_Analysis.sh").read_text(encoding="utf-8")
        boundary=source.index("    # When analysis flag is used then the analysis script")
        predicate_start=source.index("    if [[",boundary)
        predicate=source[predicate_start:source.index("\n",predicate_start)]
        prefix=source[:predicate_start]+predicate+"\n"
        prefix+='printf "DISPATCH merge %s %s %s\\n" "$Q2" "$W" "$EPSILON"\nelse\nprintf "DISPATCH legacy %s %s %s\\n" "$Q2" "$W" "$EPSILON"\nfi\ndone\n'
        with tempfile.TemporaryDirectory(prefix="joint_d_launcher_fixture_") as directory:
            fixture=Path(directory).resolve()
            self.assertEqual(fixture.parent,Path(tempfile.gettempdir()).resolve())
            self.assertTrue(fixture.name.startswith("joint_d_launcher_fixture_"))
            for relative in ("src/utility/background_config.py","input/kaon/joint_d_q4p4_colleague_profile.json"):
                target=fixture/relative;target.parent.mkdir(parents=True,exist_ok=True)
                target.write_bytes((ROOT/relative).read_bytes())
            (fixture/"run_Prod_Analysis.sh").write_bytes(prefix.encode())
            farm=fixture/"farm_env";farm.mkdir()
            (farm/"print_ltsep_path_fields.py").write_bytes(b'from pathlib import Path\np=str(Path(__file__).resolve().parents[1])+"/fixture_io"\nf=[p]*18;f[13]="kaon";f[14]="fixture";f[15]="fixture"\nprint(",".join(f))\n')
            (fixture/"set_SymLinks.sh").write_bytes(b'#!/bin/bash\nexit 0\n')
            (fixture/"fixture_env.sh").write_bytes(b'read() { echo UNEXPECTED_STDIN_READ >&2; exit 99; }\ngit() { [[ "$*" == "clean -fdx" ]] || exit 98; }\npython3() { "$TEST_PYTHON" "$@"; }\nexport -f read git python3\n')
            cases = [
                ("joint_d", profile, args, isolated, dispatch)
                for profile in ("native", "colleague_q4p4")
                for args, isolated, dispatch in (
                    (("4p4", "2p74"), "1", "merge"),
                    (("4p4", "2p74"), "0", "legacy"),
                    (("-c", "4p4", "2p74"), "0", "merge"),
                    (("-d", "4p4", "2p74"), "1", "merge"),
                )
            ]
            cases += [("legacy", "native", ("4p4", "2p74"), "0", "legacy"),
                      ("legacy", "native", ("-c", "4p4", "2p74"), "0", "merge")]
            for estimator,profile,args,isolated,dispatch in cases:
                with self.subTest(estimator=estimator,profile=profile,args=args):
                    env = {**os.environ, "LT_ANALYSIS_ESTIMATOR": estimator,
                           "LT_ANALYSIS_JOINT_D_PROFILE": profile, "LT_JOINT_D_ISOLATED_MERGE": isolated,
                           "TEST_PYTHON": Path(sys.executable).as_posix(),
                           "BASH_ENV": (fixture / "fixture_env.sh").as_posix()}
                    for key in ("GIT_DIR", "GIT_WORK_TREE", "LT_BG_PROFILE_SNAPSHOT_JSON",
                                "LT_ANALYSIS_PION_HIGH_EPSILON_COMPARISON"):
                        env.pop(key, None)
                    result = subprocess.run([_bash(), "./run_Prod_Analysis.sh", *args], cwd=fixture,
                                            env=env, stdin=subprocess.DEVNULL, capture_output=True, timeout=30)
                    self.assertEqual(result.returncode,0,result.stderr.decode()+result.stdout.decode())
                    self.assertNotIn(b"UNEXPECTED_STDIN_READ",result.stderr)
                    rows=[line for line in result.stdout.decode().splitlines() if line.startswith("DISPATCH ")]
                    self.assertEqual(rows,["DISPATCH "+dispatch+" 4p4 2p74 "+epsilon for epsilon in ("low","high")])

    def test_ordinary_merge_dispatch_preserves_defaults_and_selected_control_membership(self):
        source=(ROOT/"run_Prod_Analysis.sh").read_text(encoding="utf-8")
        start=source.index("merge_production_inputs() {")
        stop=source.index("\n}\n",start)+3
        function=source[start:stop]
        invocation='merge_production_inputs skims output suffix "Uncut_Kaon_Events Cut_Kaon_Events_prompt_noRF" Right_kaon_Prod_Data_Q4p4W2p74_highe "4965 4966" kaon Right_kaon.err'
        for estimator,profile,count in (("legacy","native",1),("joint_d","native",2),("joint_d","colleague_q4p4",2)):
            script='python3() { printf "%s\\n" "$*"; }\n'+function+'\nLT_ANALYSIS_ESTIMATOR='+estimator+'\nLT_ANALYSIS_JOINT_D_PROFILE='+profile+'\n'+invocation+'\n'
            result=subprocess.run([_bash(), "-s"],input=script.encode(),capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr)
            lines=result.stdout.decode().splitlines();self.assertEqual(len(lines),count)
            self.assertIn("Right_kaon_",lines[0])
            if count==2:
                self.assertIn("Right_pion_",lines[1]);self.assertIn("Uncut_Pion_Events",lines[1]);self.assertIn("4965 4966",lines[1])
        script='python3() { return 7; }\n'+function+'\nLT_ANALYSIS_ESTIMATOR=joint_d\nLT_ANALYSIS_JOINT_D_PROFILE=colleague_q4p4\n'+invocation+'\n'
        result=subprocess.run([_bash(), "-s"],input=script.encode(),capture_output=True)
        self.assertEqual(result.returncode,7)
        start=source.index('merge_requested="${c_flag:-false}"')
        automatic=source[start:source.index("\nfi",start)+3]
        for estimator,iteration,automated,expected in (("legacy","false","false","false"),("joint_d","false","false","true"),("joint_d","true","false","false"),("joint_d","false","true","false")):
            script='LT_JOINT_D_ISOLATED_MERGE=1\nLT_ANALYSIS_ESTIMATOR='+estimator+'\ni_flag='+iteration+'\na_flag='+automated+'\nc_flag=false\n'+automatic+'\nprintf "%s" "$merge_requested"\n'
            result=subprocess.run([_bash(), "-s"],input=script.encode(),capture_output=True)
            self.assertEqual(result.returncode,0,result.stderr);self.assertEqual(result.stdout.decode(),expected)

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
    def test_colleague_cut_survives_same_setting_simc_loads(self):
        # ROOT 6.24/08 TCutG(name, n) deletes a same-name registered object.
        registry = {}

        class Cut:
            def __init__(self, name, count):
                self.name = name
                self.points = [None] * count
                registry[name] = self

            def SetPoint(self, index, x, y):
                self.points[index] = [x, y]

            def IsInside(self, x, y):
                if registry[self.name] is not self:
                    raise ReferenceError("same-name TCutG invalidated data selection")
                return (x, y)

        control = dict(estimator="joint_d", profile="colleague_q4p4", draws=128, seed=1)
        with mock.patch.dict(sys.modules, {"ROOT": mock.Mock(TCutG=Cut)}):
            for eps, phi in (("low", "Center"), ("low", "Left"), ("high", "Center"),
                             ("high", "Left"), ("high", "Right")):
                with self.subTest(epsilon=eps, setting=phi):
                    inp = dict(EPSSET=eps, joint_d_selection=control)
                    row = bg.joint_d_colleague_configuration(inp, phi)
                    points = row["scientific_configuration"]["analysis"]["hgcer_hole"]
                    data = bg.joint_d_hgcer_cut(inp, phi, None)
                    contains = data.IsInside
                    for _ in range(5):  # pi-n, Delta, SIDIS, Lambda and Sigma0
                        sim = bg.joint_d_hgcer_cut(inp, phi, None)
                        self.assertEqual(sim.points, points)
                    self.assertEqual(contains(1., 2.), (1., 2.))
                    self.assertEqual(data.points, points)
            native = dict(EPSSET="low", joint_d_selection=dict(control, profile="native"))
            ordinary = object()
            self.assertIs(bg.joint_d_hgcer_cut(native, "Center", ordinary), ordinary)

    def test_all_released_settings_use_their_own_cuts_and_coordinates(self):
        import apply_cuts
        from data_coordinates import build_kaon_data_coordinate_contract

        selection = dict(estimator="joint_d", profile="colleague_q4p4", draws=128, seed=1)
        t_shifts = set()
        for eps, settings in (("low", ("Left", "Center")), ("high", ("Left", "Center", "Right"))):
            for phi in settings:
                inp = dict(EPSSET=eps, Q2="4p4", W="2p74", POL="+1", ParticleType="kaon",
                           tmin=.4, tmax=.9, joint_d_selection=selection)
                row = bg.joint_d_colleague_configuration(inp, phi)
                analysis = row["scientific_configuration"]["analysis"]
                applied = bg.apply_joint_d_colleague_selection(inp, phi)
                apply_cuts.set_val(applied)
                self.assertEqual(apply_cuts.ACTIVE_PHI_SETTING, phi)
                self.assertEqual(apply_cuts.c0_value, analysis["hms_sat_factor"])
                self.assertEqual(applied["poly_points"], analysis["diamond_vertices"])
                def width(kind):
                    return sum(hi - lo for lo, hi in analysis[kind + "_cuts"]["CTime_eKCoinTime_ROC1"])
                self.assertEqual(bg.joint_d_colleague_random_windows(applied, phi, 99),
                                 width("random") / width("prompt"))
                shifts = bg.joint_d_profile_shifts(applied, phi)
                coordinates = build_kaon_data_coordinate_contract(phi, shifts["mm_shift"], shifts["t_shift"])
                self.assertEqual(coordinates["mm_shift"], analysis["mm_shift"])
                self.assertEqual(coordinates["t_shift"], analysis["t_shift"])
                t_shifts.add(coordinates["t_shift"])
        self.assertEqual(len(t_shifts), 5)

    def test_colleague_selection_runs_through_existing_run_list_owner(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/"Q4p4W2p74right_highe"
            row=bg.joint_d_colleague_configuration(dict(EPSSET="high"),"Right")
            runs=row["scientific_configuration"]["data_runs"]
            path.write_text("\n".join(map(str,runs+[4972])))
            script=ROOT/"src/setup/getRunNumbers.py"
            env={**os.environ,"LT_ANALYSIS_ESTIMATOR":"joint_d","LT_ANALYSIS_JOINT_D_PROFILE":"colleague_q4p4"}
            result=subprocess.run([sys.executable,str(script),str(path)],env=env,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(list(map(int,result.stdout.split())),runs)
            self.assertIn("4972",result.stderr)
            path.write_text("\n".join(map(str,runs[:-1])))
            result=subprocess.run([sys.executable,str(script),str(path)],env=env,capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0);self.assertIn("absent from",result.stderr)
            absent = path.with_name("Q4p4W2p74right_lowe_dummy")
            result = subprocess.run([sys.executable, str(script), str(absent)], env=env, capture_output=True, text=True)
            self.assertEqual((result.returncode, result.stdout.strip()), (0, ""))
            result = subprocess.run([sys.executable, str(script), str(path.with_name("Q4p4W2p74left_highe_dummy"))],
                                    env=env, capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("required run list missing", result.stderr)
            env["LT_ANALYSIS_ESTIMATOR"]="legacy";env["LT_ANALYSIS_JOINT_D_PROFILE"]="native"
            result=subprocess.run([sys.executable,str(script),str(path)],env=env,capture_output=True,text=True)
            self.assertEqual(list(map(int,result.stdout.split())),runs[:-1])

    def test_colleague_cut_expression_uses_existing_skim_fields(self):
        from copy import deepcopy
        config=bg.joint_d_colleague_configuration(dict(EPSSET="high"),"Center")["scientific_configuration"]
        branches={"CTime_ROC1","hsdelta","hsxptar","hsyptar","ssdelta","ssxptar","ssyptar","P_RF_Dist","hsxpfp"}
        aliases={"CTime_eKCoinTime_ROC1","H_gtr_dp","H_gtr_th","H_gtr_ph","P_gtr_dp","P_gtr_th","P_gtr_ph","RFTime_SHMS_RFtimeDist"}
        branches.update(set(config["analysis"]["prompt_cuts"])-aliases)
        expression=bg.joint_d_colleague_tree_expression(config,"prompt",branches)
        self.assertIn("CTime_ROC1>=-5.25",expression)
        self.assertIn("hsxpfp",expression);self.assertIn("P_hgcer_npeSum<=0",expression)
        with self.assertRaisesRegex(ValueError,"missing selection field"):
            bg.joint_d_colleague_tree_expression(config,"prompt",branches-{"P_RF_Dist"},rf_state="RF")
        changed=deepcopy(config);changed["analysis"]["rf_shifts"][next(iter(changed["analysis"]["rf_shifts"]))]=1
        with self.assertRaisesRegex(ValueError,"per-run RF"):
            bg.joint_d_colleague_tree_expression(changed,"prompt",branches,rf_state="RF")

    def test_selected_noRF_events_reach_proton_cleaning_before_RF_rejection(self):
        import types,math
        from copy import deepcopy
        from canonical_binning import find_canonical_bin
        config=bg.joint_d_colleague_configuration(dict(EPSSET="low"),"Left")["scientific_configuration"]
        aliases={"CTime_eKCoinTime_ROC1":"CTime_ROC1","RFTime_SHMS_RFtimeDist":"P_RF_Dist",
            "H_gtr_dp":"hsdelta","H_gtr_th":"hsxptar","H_gtr_ph":"hsyptar",
            "P_gtr_dp":"ssdelta","P_gtr_th":"ssxptar","P_gtr_ph":"ssyptar"}
        base={aliases.get(name,name):float(windows[0][0]+windows[0][1])/2
              for name,windows in config["analysis"]["prompt_cuts"].items()}
        base.update(hsxpfp=0.,MM=1.12,ssdelta=0.,P_aero_npeSum=1.)
        branch_names=set(base)
        from apply_cuts import original_skim_entry, select_joint_d_colleague_skim
        from types import SimpleNamespace
        timing = {kind: sum(config["analysis"][kind+"_cuts"]["CTime_eKCoinTime_ROC1"][0])/2
                  for kind in ("prompt", "random")}
        outside = SimpleNamespace(**dict(base, CTime_ROC1=900, P_RF_Dist=2))
        rows = [outside]
        for value in (2., .5):
            rows.extend(SimpleNamespace(**dict(base, CTime_ROC1=timing[kind], P_RF_Dist=value))
                        for kind in ("prompt", "random"))

        rows[3].CTime_ROC1 = timing["prompt"] + 0.1

        class Chain:
            def GetEntries(self): return len(rows)
            def GetName(self): return "Uncut_Kaon_Events"
            def GetTree(self): return self
            def GetTreeNumber(self): return int(self.index >= 3)
            def GetCurrentFile(self): return SimpleNamespace(GetName=lambda: f"run{self.GetTreeNumber()}.root")
            def GetListOfBranches(self):
                return [SimpleNamespace(GetName=lambda name=name: name) for name in branch_names]
            def LoadTree(self, index):
                self.index = index
                return index - 3 if index >= 3 else index
            def GetEntry(self, index):
                self.LoadTree(index)
                return 1

        class Formula:
            def __init__(self, name, expression, chain):
                self.expression = expression.replace("&&", " and ").replace("||", " or ")
                self.chain = chain
            def GetNdim(self): return 1
            def UpdateFormulaLeaves(self): self.member = self.chain.GetTreeNumber()
            def EvalInstance(self):
                assert self.member == self.chain.GetTreeNumber()
                return eval(self.expression, {"__builtins__": {}}, vars(rows[self.chain.index]))

        import prompt_trees
        namespace = _source_functions("src/cuts/rand_sub.py", {"_open_kaon_proton_cleaning_tree_bundle"},
            dict(get_prompt_tree_name=prompt_trees.get_prompt_tree_name, get_rand_tree_name=prompt_trees.get_rand_tree_name,
                 _print_rand_debug=lambda *a, **k: None, _debug_tree_status=lambda *a, **k: None))
        with mock.patch.dict(sys.modules, {"ROOT": SimpleNamespace(TTreeFormula=Formula)}):
            views = {role: select_joint_d_colleague_skim(Chain(), config, role, apply_rf=True)
                     for role in ("data", "dummy")}
        self.assertEqual(views["data"]["prompt", "noRF"].original_entries, (1, 3))
        self.assertEqual(views["data"]["prompt", "RF"].original_entries, (1,))
        view = views["data"]["prompt", "noRF"]
        # Model a legacy classified skim whose prompt timing stops before this row.
        narrower_prompt_entries = tuple(
            i for i, row in enumerate(rows)
            if timing["prompt"] - 0.05 <= row.CTime_ROC1 <= timing["prompt"] + 0.05
        )
        self.assertNotIn(3, narrower_prompt_entries)
        self.assertEqual(original_skim_entry(view, 1), ("run0.root", "Uncut_Kaon_Events", 1))
        self.assertEqual(original_skim_entry(view, 3), ("run1.root", "Uncut_Kaon_Events", 0))
        bundle = namespace["_open_kaon_proton_cleaning_tree_bundle"](
            None, None, "kaon", 1, "low", "Left", 2., 3., 6., selected_views=views,
        )
        nodes=ast.parse((ROOT/"src/cuts/proton_contamination_weights.py").read_text(encoding="utf-8")).body
        needed={"_build_prepared_event_weight_lookup","_get_prepared_sources","_make_prepared_event_signature","_make_signature",
            "_build_rf_membership_lookup","apply_low_epsilon_rf_after_proton_cleaning","_find_collection_bin",
            "_evaluate_event_proton_probability","_gaussian","_json_ready_value","_is_root_object","iter_proton_source_entries"}
        owners=dict(np=np,math=math,deepcopy=deepcopy,_JSON_SKIP=object(),find_canonical_bin=find_canonical_bin,SUPPORT_UNSUPPORTED="unsupported",SUPPORT_SUPPORTED="supported",SUPPORT_MARGINAL="marginal")
        exec(compile(ast.Module(body=[n for n in nodes if isinstance(n,ast.FunctionDef) and n.name in needed],type_ignores=[]),"actual_proton_application","exec"),owners)
        rf_lookup,_=owners["_build_rf_membership_lookup"]({role:spec["tree"] for role,spec in bundle["rf_sources"].items()},["CTime_ROC1","P_RF_Dist"],9)
        prepared={role:dict(entries={i:dict(delta_value=0.,aero_value=1.,nommcuts=True,timing_values={"CTime_ROC1":rows[i].CTime_ROC1}) for i,_ in spec["tree"].iter_original_entries()},fit_coefficient=spec["coefficient"]) for role,spec in bundle["sources"].items()}
        bundle["prepared_sources"]=prepared
        shape=dict(valid=True,kaon_mean=0.,proton_mean=0.,kaon_sigma=100.,proton_sigma=100.)
        fit=dict(valid=True,kaon_amplitude=3.,proton_amplitude=1.,proton_yield=1.)
        result=dict(settings={},diagnostics=dict(rf_applied=True,rf_signature_fields=["CTime_ROC1","P_RF_Dist"]),
            _rf_signature_lookup=rf_lookup,delta_edges=[-10,20],aero_edges=[0,10],support_by_delta=["supported"],global_shapes=[shape],delta_slice_fits=[[fit]])
        lookup=owners["_build_prepared_event_weight_lookup"](result,bundle)
        self.assertEqual(len(lookup),8)
        for role in bundle["sources"]:
            first = 2 if "rand" in role else 1
            accepted,rejected=lookup[f"{role}:{first}"],lookup[f"{role}:{first+2}"]
            self.assertAlmostEqual(rejected["proton_weight"],.25)
            self.assertAlmostEqual(rejected["cleaned_factor"],.75)
            self.assertFalse(rejected["rf_accept"]);self.assertEqual(rejected["final_cleaned_factor"],0.)
            self.assertTrue(accepted["rf_accept"]);self.assertAlmostEqual(accepted["final_cleaned_factor"],.75)
        self.assertAlmostEqual(sum(spec["coefficient"] for spec in bundle["sources"].values()), -5/6)
        self.assertAlmostEqual(sum(spec["coefficient"]**2 for spec in bundle["sources"].values()), 481/36)

    def test_charge_launcher_rejects_validation_or_child_failure_before_analysis(self):
        source=(ROOT/"run_Prod_Analysis.sh").read_text(encoding="utf-8")
        start=source.index("find_production_effective_charge() {");stop=source.index("\n}\n",start)+3
        function=source[start:stop]
        payload="10 20\n.1 .1\n.9 .9\n.01 .01\n13 13\n8.2 8.2\n1 2"
        # Replace only external process IO. The actual shell helper and its
        # selected fail-closed caller remain unchanged.
        for estimator,profile in (("legacy","native"),("joint_d","native"),("joint_d","colleague_q4p4")):
            for failure in (0,9):
                stub='python3() { if [[ "$1" == "findEffectiveCharge.py" ]]; then printf "%s\\n" "'+payload+'"; else cat >/dev/null; return '+str(failure)+'; fi; }\n'
                script=stub+function+'\nREPO_ROOT=fixture\nLT_ANALYSIS_ESTIMATOR='+estimator+'\nLT_ANALYSIS_JOINT_D_PROFILE='+profile+'\n'
                script+='result=$(find_production_effective_charge fixture.csv "1 2" kaon Q4p4W2p74_lowe "Left/low dummy") || { if [[ "${LT_ANALYSIS_ESTIMATOR}" == "joint_d" ]]; then exit 1; fi; }\nprintf "%s\\n" "$result"\nprintf "ANALYSIS_REACHED\\n"\n'
                process=subprocess.run([_bash(), "-s"],input=script.encode(),capture_output=True)
                if estimator=="joint_d" and failure:
                    self.assertNotEqual(process.returncode,0);self.assertNotIn(b"ANALYSIS_REACHED",process.stdout)
                else:
                    self.assertEqual(process.returncode,0,process.stderr)
                    self.assertEqual(process.stdout.decode().splitlines()[:-1],payload.splitlines())
        self.assertEqual(source.count('STRING=$(find_production_effective_charge '), 6)
        self.assertNotIn('STRING=$(python3 findEffectiveCharge.py', source)
        for role in ("data", "dummy"):
            self.assertEqual(source.count(f'/${{EPSILON}} {role}") ||'), 3)

    def test_selected_launcher_propagates_run_list_errors(self):
        source = (ROOT / "run_Prod_Analysis.sh").read_text(encoding="utf-8")
        start = source.index("read_production_runs() {")
        end = source.index("\n}\n", start) + 3
        function = source[start:end]
        for exit_code in (0, 7):
            prefix = (
                f"python3() {{ return {exit_code}; }}\n"
                "grab_runs() { printf '4001 4002'; }\n"
                "LT_ANALYSIS_ESTIMATOR=joint_d\n"
            )
            script = (prefix + function +
                      '\nread_production_runs runs Q4p4W2p74right_lowe_dummy || exit $?\n'
                      'printf "reached %s\\n" "${#runs[@]}"\n')
            result = subprocess.run([_bash(), "-s"], input=script.encode(), capture_output=True)
            self.assertEqual(result.returncode, exit_code)
            self.assertEqual(result.stdout.decode().strip(), "reached 0" if exit_code == 0 else "")
        self.assertEqual(source.count("read_production_runs "), 24)
        self.assertEqual(source.count("LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE="), 2)

    def test_actual_charge_contributors_for_data_and_dummy(self):
        import contextlib
        import io
        import runpy
        import types

        def producer(skip=None):
            table=dict(eff_charge=10.,eff_charge_err=.1,efficiency=.9,efficiency_err=.01,pTheta=13.,ebeam=8.2)
            modules={"pandas":types.ModuleType("pandas"),"farm_env.ltsep_paths":types.SimpleNamespace(create_ltsep_root=lambda *a:types.SimpleNamespace(UTILPATH="fixture",OUTPATH="fixture",SKIMPATH="fixture",ANATYPE="Kaon",LTANAPATH="fixture")),
                "utility":types.SimpleNamespace(check_runs_in_effcharge=lambda run,*args:run!=skip),
                "getEfficiencyValue":types.SimpleNamespace(getEfficiencyValue=lambda run,eff,fout,field:table[field])}
            out=io.StringIO()
            with mock.patch.dict(sys.modules,modules),mock.patch.object(sys,"argv",["findEffectiveCharge.py","fixture.csv","1 2","kaon","Q4p4W2p74_lowe"]),contextlib.redirect_stdout(out):
                runpy.run_path(str(ROOT/"src/setup/findEffectiveCharge.py"),run_name="__main__")
            return out.getvalue()
        good = producer()
        for role in ("data", "dummy"):
            bg.validate_joint_d_charge_result("1 2", role, good)
            with self.assertRaisesRegex(ValueError, f"{role} effective-charge contributor mismatch"):
                bg.validate_joint_d_charge_result("1 2", role, producer(skip="2"))
            for actual in ("1 3", "1 1", "1 2 3"):
                lines = good.strip().splitlines()
                lines[6] = actual
                with self.assertRaisesRegex(ValueError, f"{role} effective-charge contributor mismatch"):
                    bg.validate_joint_d_charge_result("1 2", role, "\n".join(lines))
            lines = good.strip().splitlines()
            lines[0] = "10"
            with self.assertRaisesRegex(ValueError, f"{role} effective-charge missing/skipped"):
                bg.validate_joint_d_charge_result("1 2", role, "\n".join(lines))
            lines[0] = "10 nan"
            with self.assertRaisesRegex(ValueError, f"{role} effective-charge invalid"):
                bg.validate_joint_d_charge_result("1 2", role, "\n".join(lines))

    def test_ordinary_stored_chain_membership_and_zero_event_role(self):
        from types import SimpleNamespace
        from prompt_trees import get_prompt_tree_name, get_rand_tree_name

        prompt = "Cut_Pion_Events_prompt_noRF"
        random = "Cut_Pion_Events_rand_noRF"
        reads = []
        hits = []
        roots = {}

        class Tree:
            def __init__(self, count):
                self.count = count
            def InheritsFrom(self, name):
                return name == "TTree"
            def GetEntries(self):
                return self.count

        class Chain:
            def __init__(self, name, paths):
                self.files = [SimpleNamespace(GetName=lambda: name, GetTitle=lambda path=path: str(path))
                              for path in paths]
            def InheritsFrom(self, name):
                return name == "TChain"
            def GetListOfFiles(self):
                return self.files

        class File:
            def __init__(self, objects, broken=False):
                self.objects = objects
                self.broken = broken
            def Get(self, name):
                hits.append(name)
                return self.objects.get(name)
            def IsOpen(self): return True
            def IsZombie(self): return self.broken
            def TestBit(self, bit): return False
            def Close(self): pass

        def open_file(path, mode):
            reads.append(mode)
            return roots.get(Path(path))

        root = SimpleNamespace(TFile=SimpleNamespace(Open=open_file, kRecovered=1))
        names = {"_open_joint_d_root", "_joint_d_merged_trees", "_open_subtracted_particle_tree_bundle"}
        namespace = _source_functions("src/cuts/rand_sub.py", names, dict(ROOT=root, os=os,
            get_prompt_tree_name=get_prompt_tree_name, get_rand_tree_name=get_rand_tree_name,
            _print_rand_debug=lambda *a, **k: None, _debug_tree_status=lambda *a, **k: None))
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            paths = [directory / f"pion_{run}_-1_Raw_Data.root" for run in (1, 2)]
            roots[paths[0]] = File({prompt: Tree(2), random: Tree(0)})
            roots[paths[1]] = File({prompt: Tree(0), random: Tree(0)})
            merged = File({prompt: Chain(prompt, paths[:1])})
            old_source = subprocess.check_output(
                ["git", "show", "fb7819bc:src/utility/background_config.py"], cwd=ROOT,
            )
            definitions = [node for node in ast.parse(old_source).body
                           if isinstance(node, ast.FunctionDef) and node.name == "_joint_d_merged_run_metadata"]
            old = {}
            exec(compile(ast.Module(body=definitions, type_ignores=[]), "published_validator", "exec"), old)
            with self.assertRaisesRegex(ValueError, "merged run membership missing"):
                old["_joint_d_merged_run_metadata"](merged, "pion")
            hits.clear()
            ns = namespace["_joint_d_merged_trees"]

            def verify(label="Right/high pion dummy"):
                return ns(merged, directory, ("1", "2"), "pion", (prompt, random),
                          label, lambda *args: None)

            self.assertIs(verify()[prompt], merged.objects[prompt])
            self.assertEqual(verify()[random].GetEntries(), 0)
            self.assertEqual(set(reads), {"READ"})
            self.assertEqual(set(hits), {prompt, random})

            # The full subtraction caller opens both physical-pion roles
            # with ordinary filenames and passes only its actual two trees.
            for filename in ("Right_pion_Data.root", "Right_pion_Dummy.root"):
                roots[directory / filename] = merged
            namespace["_joint_d_source_trees"] = lambda root, inp, phi, particle, role, names: ns(
                root, directory, ("1", "2"), particle, names, f"{phi}/{role}", lambda *a: None,
            )
            bundle = namespace["_open_subtracted_particle_tree_bundle"](
                directory, "Right", "pion", "Data", "Dummy", "high", selected_input={},
            )
            self.assertIs(bundle["prompt_tree"], merged.objects[prompt])
            self.assertEqual(bundle["dummy_rand_tree"].GetEntries(), 0)
            for label in ("Right/high pion data", "Right/high pion dummy"):
                merged.objects[prompt] = Chain(prompt, paths)
                with self.assertRaisesRegex(ValueError, f"{label}:.*unexpected"):
                    verify(label)
                merged.objects[prompt] = Chain(prompt, [])
                with self.assertRaisesRegex(ValueError, f"{label}:.*missing"):
                    verify(label)
                merged.objects[prompt] = Chain(prompt, [paths[0], paths[0]])
                with self.assertRaisesRegex(ValueError, f"{label}:.*unexpected"):
                    verify(label)
            merged.objects[prompt] = Chain(prompt, paths[:1])
            roots[paths[1]].objects.pop(prompt)
            with self.assertRaisesRegex(ValueError, "pion dummy run 2: required tree"):
                verify()
            roots[paths[1]].broken = True
            with self.assertRaisesRegex(ValueError, "pion dummy run 2: input corrupt"):
                verify()
            del roots[paths[1]]
            with self.assertRaisesRegex(ValueError, "pion dummy run 2: input missing"):
                verify()

    def test_prepass_and_subtraction_share_ordinary_kaon_input_owner(self):
        from types import SimpleNamespace
        import apply_cuts
        import prompt_trees

        src = (ROOT / "src/cuts/rand_sub.py").read_text(encoding="utf-8")
        owner = {"_open_kaon_proton_cleaning_tree_bundle", "_open_joint_d_root",
                 "_open_joint_d_kaon_inputs", "_joint_d_kaon_source_views",
                 "build_pre_particle_subtraction_binning_payload"}
        with tempfile.TemporaryDirectory() as directory:
            reads = []
            event = SimpleNamespace(ph_q=.25)
            chain = SimpleNamespace(GetEntries=lambda: 1, GetName=lambda: "Uncut_Kaon_Events",
                                    GetEntry=lambda entry: 1, LoadTree=lambda entry: 4,
                                    GetCurrentFile=lambda: SimpleNamespace(GetName=lambda: "skim.root"))
            view = apply_cuts.SelectedSkimEntries(chain, (2,), "fixture")
            view.iter_original_entries = lambda: iter(((2, event),))
            fake_file = SimpleNamespace(IsOpen=lambda: True, IsZombie=lambda: False,
                                        TestBit=lambda bit: False, Close=lambda: None)
            def open_file(path, mode):
                reads.append((str(path), mode))
                return fake_file
            def resolve(root, inp, phi, particle, role, names, configuration=None):
                self.assertIs(root, fake_file)
                return dict.fromkeys(names, chain)
            ns = _source_functions("src/cuts/rand_sub.py", owner, dict(
                ROOT=SimpleNamespace(TFile=SimpleNamespace(Open=open_file, kRecovered=1)),
                OUTPATH=directory, sys=sys, os=os, math=__import__("math"),
                get_prompt_tree_name=prompt_trees.get_prompt_tree_name,
                get_rand_tree_name=prompt_trees.get_rand_tree_name,
                _debug_tree_status=lambda *a, **k: None, _print_rand_debug=lambda *a, **k: None,
                _joint_d_source_trees=resolve, _resolve_prepass_random_window_count=lambda *a: 6.,
            ))
            inputs = dict(Q2="4p4", W="2p74", EPSSET="low", ParticleType="kaon", POL="+1",
                          InDATAFilename="Data", InDUMMYFilename="Dummy",
                          joint_d_selection=dict(estimator="joint_d", profile="colleague_q4p4", draws=128, seed=1))
            coeffs = SimpleNamespace(get_eff_charge=lambda hist, inp, **kw: inp.update(normfac_data=2., normfac_dummy=3.))
            proton = SimpleNamespace(iter_proton_source_entries=lambda tree: tree.iter_original_entries())
            hgcer = SimpleNamespace(apply_HGCer_hole_cut=mock.Mock(side_effect=AssertionError("native hole")))
            class Polygon:
                def __init__(self, name, count):
                    self.count = count
                    self.points = {}
                def SetPoint(self, index, x, y):
                    self.points[index] = (x, y)
                def IsInside(self, x, y):
                    raise AssertionError("selection is exercised by the skim fixture")

            with mock.patch.dict(sys.modules, {"get_eff_charge": coeffs, "hgcer_hole": hgcer,
                                               "proton_contamination_weights": proton,
                                               "ROOT": SimpleNamespace(TCutG=Polygon)}), \
                 mock.patch.object(apply_cuts, "select_joint_d_colleague_skim", return_value={
                     (kind, state): view for kind in ("prompt", "random") for state in ("RF", "noRF")
                 }), mock.patch.object(apply_cuts, "set_val"), mock.patch.object(apply_cuts, "set_shift_context"), \
                 mock.patch.object(apply_cuts, "evaluate_pre_particle_subtraction_event",
                                   return_value=dict(nommcuts=True, adj_t=.5, adj_mm=1.12)):
                out = ns["build_pre_particle_subtraction_binning_payload"]("Left", inputs)
                _, _, views = ns["_open_joint_d_kaon_inputs"](
                    Path(directory) / "Left_kaon_Data.root", Path(directory) / "Left_kaon_Dummy.root",
                    inputs, "Left",
                )
            self.assertEqual(out["raw_event_support"], 4)
            self.assertEqual(out["signed_weights"], [2., -1/3, -3., .5])
            self.assertEqual({row["entry_index"] for row in out["records"]}, {2})
            self.assertEqual({tuple(row["original_source"]) for row in out["records"]},
                             {("skim.root", "Uncut_Kaon_Events", 4)})
            self.assertIs(views["data"]["prompt", "noRF"], view)
            self.assertEqual([(Path(path), mode) for path, mode in reads[:2]],
                             [(Path(path), mode) for path, mode in reads[2:]])
            self.assertTrue(all(mode == "READ" for _, mode in reads))
            self.assertIn("_open_joint_d_kaon_inputs(", src[src.index("def rand_sub("):])
            self.assertIn("n_windows=pion_nWindows", src)

    def test_pion_bundle_survives_from_open_to_authoritative_consumers(self):
        source = ROOT / "src/cuts/rand_sub.py"
        tree = ast.parse(source.read_bytes())
        functions = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}

        def project(statements):
            """Keep the real bundle writes, consumers, and their branch guards."""
            kept = []
            for stmt in statements:
                if isinstance(stmt, (ast.If, ast.Try)):
                    stmt.body = project(stmt.body)
                    stmt.orelse = project(stmt.orelse)
                    if stmt.body or stmt.orelse:
                        stmt.body = stmt.body or [ast.copy_location(ast.Pass(), stmt)]
                        kept.append(stmt)
                elif isinstance(stmt, ast.Assign):
                    target = ast.unparse(stmt.targets[0])
                    if target in {"sub_tree_bundle", "pion_control_cache",
                                  "histDict['_joint_d_runtime_context']"}:
                        kept.append(stmt)
                elif isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call):
                    if ast.unparse(stmt.value.func) == "build_setting_t_bin_pion_parents":
                        kept.append(stmt)
            return kept

        body = functions["rand_sub"].body
        through_parents = next(i for i, stmt in enumerate(body) if any(
            isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == "build_setting_t_bin_pion_parents" for node in ast.walk(stmt)
        ))
        routing = compile(ast.Module(body=project(body[:through_parents + 1]), type_ignores=[]),
                          str(source), "exec")
        # Run the authoritative cache's real input checks before leaving the
        # ROOT-dependent portion of that consumer outside this unit test.
        guard = functions["_build_authoritative_pion_control_source_cache"]
        through_check = next(i for i, stmt in enumerate(guard.body) if any(
            isinstance(node, ast.Constant)
            and node.value == "pion_control_cache_requires_subtracted_particle_tree_bundle"
            for node in ast.walk(stmt)
        ))
        guard.body = guard.body[:through_check + 1]
        checked = {"validate_kaon_data_coordinate_contract": lambda value: value}
        exec(compile(ast.Module(body=[guard], type_ignores=[]), str(source), "exec"), checked)

        for estimator in ("legacy", "joint_d"):
            with self.subTest(estimator=estimator):
                selected = estimator == "joint_d"
                inputs = {"POL": "+1", "joint_d_selection": {
                    "estimator": estimator, "profile": "native", "draws": 128, "seed": 1,
                }}
                hist = {}
                bundle = dict.fromkeys(("prompt_tree", "rand_tree", "dummy_prompt_tree", "dummy_rand_tree"), object())
                calls = mock.Mock()
                calls.open_bundle.return_value = bundle
                calls.cache.side_effect = checked[guard.name]
                values = dict.fromkeys((
                    "hole_contains", "evaluate_data_event", "get_shifted_t", "pion_hgcer_delta_edges",
                    "scope_payload", "kaon_signal_shape_payload", "kaon_sigma0_shape_payload",
                    "_build_parent_diagnostic_application",
                ))
                values.update(
                    selected_joint_d=selected, inpDict=inputs, histDict=hist, ParticleType="kaon",
                    SubtractedParticle="pion", EPSSET="low", phi_setting="Left", OUTPATH="fixture",
                    InDATAFilename="data", InDUMMYFilename="dummy", frozen_t_bins=(.4, .6, .9),
                    frozen_phi_bins=(-180, 180), proton_t_products=[{}, {}], proton_cleaning_result={},
                    proton_cleaning_tree_bundle={}, parent_inputs=[{}, {}], component_fit_result={},
                    coordinate_contract={"coordinate_fingerprint": "fixture"}, MM_offset_DATA=0.,
                    mm_min=1.1, mm_max=1.16, norm_factor_data=1., norm_factor_dummy=1., pion_nWindows=6.,
                    resolve_particle_subtraction_mode=lambda inp: "simc_shape_components",
                    resolve_pion_subtraction_scope=lambda inp: "t_bin",
                    resolve_joint_d_selection=bg.resolve_joint_d_selection,
                    _open_subtracted_particle_tree_bundle=calls.open_bundle,
                    _build_authoritative_pion_control_source_cache=calls.cache,
                    build_setting_t_bin_pion_parents=calls.build_parents,
                )
                exec(routing, values)

                self.assertEqual([call[0] for call in calls.mock_calls],
                                 ["open_bundle", "cache", "build_parents"])
                self.assertEqual(calls.open_bundle.call_args.args, ("fixture", "Left", "pion", "data", "dummy", "low"))
                self.assertEqual(calls.open_bundle.call_args.kwargs, {"selected_input": inputs} if selected else {})
                self.assertIs(calls.cache.call_args.args[0], bundle)
                parent_hist = calls.build_parents.call_args.args[0]
                if selected:
                    self.assertIs(parent_hist["_joint_d_runtime_context"]["pion_bundle"], bundle)
                else:
                    self.assertNotIn("_joint_d_runtime_context", parent_hist)

    def test_genuine_five_sigma_inputs_need_no_historical_validation_receipt(self):
        import zipfile
        archive=Path(os.environ["LT_JOINT_D_TEST_SIGMA_ARCHIVE"])
        profile=json.loads((ROOT/"input/kaon/joint_d_q4p4_colleague_profile.json").read_text())
        self.assertEqual(hashlib.sha256(archive.read_bytes()).hexdigest(),profile["sigma_simc"]["archive_sha256"])
        with zipfile.ZipFile(archive) as z,tempfile.TemporaryDirectory() as directory,mock.patch.dict(os.environ,{},clear=True):
            for key,row in profile["sigma_simc"]["settings"].items():
                path=Path(directory)/"current.root";path.write_bytes(z.read(row["member"]))
                phi,epsilon=key.split("_")
                for active in ("native","colleague_q4p4"):
                    inp=dict(EPSSET=epsilon,joint_d_selection=dict(estimator="joint_d",profile=active,draws=128,seed=1))
                    result=bg.validate_joint_d_sigma_source(path,inp,phi)
                    self.assertEqual(result["source_sha256"],row["sha256"])
                    self.assertEqual(result["weight_branch"],"Weight")
                with self.assertRaisesRegex(ValueError,"input mismatch"):
                    bg.validate_joint_d_sigma_source(path,dict(EPSSET=epsilon),"Center" if phi!="center" else "Left")
                path.write_bytes(path.read_bytes()+b"changed")
                with self.assertRaisesRegex(ValueError,"input mismatch"):
                    bg.validate_joint_d_sigma_source(path,dict(EPSSET=epsilon),phi)

    def test_retained_sigma_branch_and_native_weight_consumption(self):
        import io,zipfile,types,math,uproot
        nodes=ast.parse((ROOT/"src/utility/pion_component_shapes.py").read_text()).body
        namespace=dict(math=math)
        exec(compile(ast.Module(body=[n for n in nodes if isinstance(n,ast.FunctionDef) and n.name=="_joint_d_native_sigma_weight"],type_ignores=[]),"actual_native_sigma_weight","exec"),namespace)
        consume=namespace["_joint_d_native_sigma_weight"]
        profile=json.loads((ROOT/"input/kaon/joint_d_q4p4_colleague_profile.json").read_text())
        fields=["Weight","missmass","t","phipq","epsilon","Q2","W","ssdelta","ssxptar","ssyptar","hsdelta","hsxptar","hsyptar","phgcer_x_det","phgcer_y_det"]
        total=0
        with zipfile.ZipFile(os.environ["LT_JOINT_D_TEST_SIGMA_ARCHIVE"]) as z:
            for row in profile["sigma_simc"]["settings"].values():
                with uproot.open(io.BytesIO(z.read(row["member"]))) as f:
                    tree=f[bg.resolve_simc_tree_name({})]
                    values=tree.arrays(fields,library="np");total+=tree.num_entries
                    for name in fields:self.assertTrue(np.isfinite(values[name]).all(),row["member"]+":"+name)
                    # Genuine source rows and an explicit signed witness both
                    # bypass iter_weight/unit defaults and generator normfac.
                    for i in (0,tree.num_entries-1):
                        event=types.SimpleNamespace(**{key:values[key][i] for key in fields},iter_weight=999.)
                        self.assertEqual(consume(event,fields),values["Weight"][i])
        self.assertEqual(total,876643)
        self.assertEqual(consume(types.SimpleNamespace(Weight=-2.,iter_weight=99.),["Weight"]),-2.)
        with self.assertRaisesRegex(ValueError,"nonfinite"):
            consume(types.SimpleNamespace(Weight=float("nan")),["Weight"])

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
        for profile,nphi in (("native",9),("colleague_q4p4",8)):
            with self.subTest(profile=profile):
                self._check_unseparated_and_lt(profile,nphi)

    def _check_unseparated_and_lt(self,profile,nphi):
        from joint_d_statistics import MODELS,StatisticsUnavailable
        nodes=ast.parse((ROOT/"src/calc_xsect.py").read_text()).body
        namespace={};exec(compile(ast.Module(body=[n for n in nodes if isinstance(n,ast.FunctionDef) and n.name=="selected_unseparated"],type_ignores=[]),"actual_calc_xsect_owner","exec"),namespace)
        selected_unseparated=namespace["selected_unseparated"]
        # External Fortran IO fixture ONLY: actual xmodel/Fortran compilation
        # remains unverified locally. Changed ratio/covariance arithmetic is real.
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);src=root/"src";data=src/"kaon";(data/"averages").mkdir(parents=True);(data/"xsects").mkdir()
            edges=np.linspace(-180.,180.,nphi+1);phi=(edges[:-1]+edges[1:])/2;n=len(phi);cov=np.eye(n)*.03+np.ones((n,n))*.01
            arrays={};kin={}
            for model_index,model in enumerate(MODELS):
                kin[model]=[dict(W=2.74+model_index*.001,W_err=.01,Q2=4.4,Q2_err=.02,t=.5,t_err=.01,theta_cm_deg=25.)]
                for eps in ("lowe","highe"):
                    value=.4805 if eps=="lowe" else .7148
                    design=np.column_stack((np.ones(n),np.full(n,value),np.sqrt(2*value*(1+value))*np.cos(np.deg2rad(phi)),value*np.cos(2*np.deg2rad(phi))))
                    arrays[f"{eps}_t0_{model}_ratio"]=(design@np.array([5.,10.,20.,.4]))/(2.+.2*np.cos(np.deg2rad(phi)))+model_index*.01
                    for mode in ("U3","U5"):
                        arrays[f"{eps}_t0_{mode}_covariance"]=cov*(.8 if mode=="U3" else 1.)
                        arrays[f"{eps}_t0_{mode}_valid"]=np.ones(n,bool)
            meta=dict(schema="joint_d_combined_ratios/v1",models=list(MODELS),t_edges=[.4,.58],phi_edges=edges.tolist(),profile=profile)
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
            # Consume these exact adapter outputs at the existing LT owner;
            # fit/covariance/model arithmetic remains the real implementation.
            lt_nodes=ast.parse((ROOT/"src/models/lt_2D_fit.py").read_text(encoding="utf-8")).body
            lt_namespace=dict(np=np)
            exec(compile(ast.Module(body=[n for n in lt_nodes if isinstance(n,ast.FunctionDef) and n.name=="selected_lt"],type_ignores=[]),"actual_selected_lt_owner","exec"),lt_namespace)
            with mock.patch.dict(os.environ,{"LT_ANALYSIS_ESTIMATOR":"joint_d","LT_ANALYSIS_JOINT_D_PROFILE":profile},clear=False):
                separated=lt_namespace["selected_lt"](src,"kaon",1,"4p4","2p74")
            with np.load(separated,allow_pickle=False) as saved:
                self.assertEqual(json.loads(str(saved["__metadata__"]))["profile"],profile)
                self.assertEqual(saved["t0_signed_model_responses"].shape,(3,4))
                self.assertTrue(np.isfinite(saved["t0_nominal_1.0_covariance"]).all())
                self.assertTrue(np.any(abs(saved["t0_nominal_1.0_covariance"]-np.diag(np.diag(saved["t0_nominal_1.0_covariance"])))>0))
            self.assertTrue((data/"xsects/x_sep.pl_Q44W274.dat").is_file())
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

    def test_joint_d_volatile_only_destinations(self):
        sys.path.insert(0, str(ROOT / "testing"))
        import run_joint_d_production_gate as owner
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            repo, home, vol = root / "group" / "repo", root / "home", root / "volatile"
            for path in (repo, home, vol):
                path.mkdir(parents=True)
            with mock.patch.object(owner.isolated, "path_fields", return_value={"VOLATILEPATH": str(vol)}):
                self.assertEqual(owner.volatile_destination(repo, None)[1].parent, vol)
                self.assertEqual(owner.volatile_destination(repo, vol / "ok.zip")[1], vol / "ok.zip")
                for dest in (home, repo, repo.parent):
                    with self.assertRaisesRegex(ValueError, "under_ltsep_volatile"):
                        owner.execute(repo, "f"*40, home / "private.json", dest / "bad.zip")
                    self.assertFalse((dest / "bad.attempt").exists())
                if os.name == "posix":
                    (vol / "escape").symlink_to(home, target_is_directory=True)
                    with self.assertRaisesRegex(ValueError, "under_ltsep_volatile"):
                        owner.volatile_destination(repo, vol / "escape/bad.zip")

    @unittest.skipUnless(os.name == "posix", "farm worktree ownership requires POSIX")
    def test_volatile_worktree_admin_and_failure_cleanup(self):
        sys.path.insert(0, str(ROOT / "testing"))
        import run_joint_d_production_gate as owner
        git = owner.isolated.git
        commit = git(ROOT, "rev-parse", "HEAD")
        before = git(ROOT, "worktree", "list", "--porcelain")
        with tempfile.TemporaryDirectory() as directory:
            vol = Path(directory).resolve()
            with self.assertRaisesRegex(RuntimeError, "simulated child failure"):
                with owner.volatile_repository(ROOT, vol, commit) as local:
                    with owner.isolated.owned_worktree(local, commit, "analysis") as work:
                        with owner.isolated.owned_worktree(local, commit, "source") as source:
                            for tree in (work, source):
                                self.assertTrue(tree.is_relative_to(vol))
                                for key in ("--git-dir", "--git-common-dir"):
                                    admin = git(tree, "rev-parse", "--path-format=absolute", key)
                                    self.assertTrue(Path(admin).resolve().is_relative_to(vol))
                                self.assertEqual(git(tree, "rev-parse", "HEAD"), commit)
                            self.assertEqual(git(ROOT, "worktree", "list", "--porcelain"), before)
                            raise RuntimeError("simulated child failure")
            self.assertEqual(list(vol.iterdir()), [])
        self.assertEqual(git(ROOT, "worktree", "list", "--porcelain"), before)

    def test_owner_rejects_child_partial_and_collector_failures(self):
        sys.path.insert(0,str(ROOT/"testing"))
        import run_joint_d_production_gate as owner
        from contextlib import contextmanager
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);repo=root/"repo";repo.mkdir()
            (repo/"index").write_bytes(b"original fixture index")
            state=dict(head="f"*40,origin_test="f"*40,branch="test",porcelain="",farm_local_sha256={})
            @contextmanager
            def owned(*args):yield work
            def child(worktree,path,env):
                volatile = target.parent.resolve()
                for location in (path, worktree, env["HOME"], env["TMPDIR"], env["XDG_CACHE_HOME"]):
                    self.assertTrue(Path(location).resolve().is_relative_to(volatile))
                self.assertEqual(Path(tempfile.gettempdir()), volatile)
                path.write_text("Low Epsilon Completed!\n")
                return child.code
            envfile=root/"environment.json";original=root/"input";original.write_bytes(b"original")
            envfile.write_text(json.dumps(dict(environment={"LT_ANALYSIS_ESTIMATOR":"joint_d"},inputs={str(original):hashlib.sha256(original.read_bytes()).hexdigest()})))
            for code in (4,0):
                child.code=code
                paths={"VOLATILEPATH":str(root/"volatile"),"ANATYPE":"Kaon"}
                target=Path(paths["VOLATILEPATH"])/(str(code)+".zip")
                target.parent.mkdir(exist_ok=True)
                work=target.parent/str(code)/"analysis"
                work.mkdir(parents=True)
                with mock.patch.object(owner.isolated,"path_fields",return_value=paths),mock.patch.object(owner,"volatile_repository",owned),mock.patch.object(owner.isolated,"snapshot",return_value=state),mock.patch.object(owner.isolated,"git",return_value="index"),mock.patch.object(owner.isolated,"owned_worktree",owned),mock.patch.object(owner.isolated,"prepare_runtime_overlay",return_value=({},dict(baseline_paths={}))),mock.patch.object(owner.isolated,"probe_paths",return_value=[dict(paths=paths)]),mock.patch.object(owner.isolated,"external_symlink_preflight",return_value={"links":[]}),mock.patch.object(owner.isolated,"run_analysis",side_effect=child),mock.patch.object(owner.isolated,"verify_preservation",return_value={"passed":True}),mock.patch.object(owner.isolated,"verify_ltsep_preservation",return_value={"passed":True}):
                    with self.assertRaises(ValueError):owner.execute(repo,"f"*40,envfile,target)
                self.assertFalse(target.exists());status=json.loads(target.with_suffix(".attempt").joinpath("status.json").read_text())
                self.assertFalse(status["complete"]);self.assertEqual(status["stage"],"ordinary_launcher")
            import zipfile
            bad=root/"partial.zip"
            with zipfile.ZipFile(bad,"w") as archive:archive.writestr("manifest.json",json.dumps(dict(complete=False,errors=["missing required product"])))
            with self.assertRaises(ValueError):owner.verify_zip(bad,[])

if __name__=="__main__": unittest.main(verbosity=2)
