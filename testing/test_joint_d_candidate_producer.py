"""Candidate parent/yield interface tests; optional authenticated producer replay.

python -B testing/test_joint_d_candidate_producer.py --artifact-root DIR
    --operand-root DIR --receipt FILE
AST loading executes the real owner functions without ROOT imports. Histogram
stand-ins implement storage only; no fitting, application or yield is mocked.
"""
from __future__ import annotations

import argparse
import ast
from collections.abc import Mapping
from copy import deepcopy
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import types
import unittest
from unittest import mock

import numpy as np
import scipy
import test_joint_d_candidate_fit as reference

REPO = reference.REPO
from data_coordinates import build_kaon_data_coordinate_contract, validate_kaon_data_coordinate_contract
from root_histogram_ownership import fingerprint_histogram_content_error

ARTIFACTS = None
RECEIPT = {"scope": "local ROOT-free producer replay; no farm or production admission",
           "comparisons": [], "witnesses": []}


def load_functions(path, namespace, names=None):
    nodes = [n for n in ast.parse((REPO/path).read_text()).body
             if isinstance(n, ast.FunctionDef) and (names is None or n.name in names)]
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), namespace)
    return namespace


SUB = dict(vars(reference.bg), np=np, math=math, hashlib=hashlib, json=json, deepcopy=deepcopy,
           fingerprint_histogram_content_error=fingerprint_histogram_content_error)
load_functions("src/cuts/pion_component_subtraction.py", SUB)
# Register the actual scientific functions for their function-local imports.
module = types.ModuleType("pion_component_subtraction")
module.__dict__.update(SUB)
sys.modules[module.__name__] = module
PARENT = dict(SUB, validate_kaon_data_coordinate_contract=validate_kaon_data_coordinate_contract)
load_functions("src/cuts/pion_t_bin_parents.py", PARENT,
    {"_parent_input_contract", "_joint_d_operand_identity", "_build_joint_d_candidate_parents",
     "build_setting_t_bin_pion_parents", "_is_component_t_bin_production"})
YIELD = {"np": np}
load_functions("src/binning/calculate_yield.py", YIELD,
               {"_calculate_joint_d_candidate_yields", "calculate_yield_data"})
T = np.linspace(.4, .9, 4)
PHI = np.linspace(-180., 180., 10)
MODELS = ("nominal_1.0", "W01", "W11", "L27")


def fixture(artifacts, setting, draw=None):
    phi, epsilon = setting.split("_")
    hist = {"phi_setting": phi, "ordinary_sentinel": object()}
    inp = dict(Q2="4p4", W="2p74", EPSSET=epsilon, ParticleType="kaon",
               particle_subtraction_mode="simc_shape_components", pion_subtraction_scope="t_bin")
    coordinate = build_kaon_data_coordinate_contract(phi, {"shift": 0.}, {"shift": 0.})
    operands, direct = [], []
    table = list(csv.DictReader(artifacts.read(reference.RELEASE,
                         "results/CORRECTED_SIMULTANEOUS_MODEL.csv").decode().splitlines()))
    for index in range(3):
        key = setting+"_"+str(index+1)
        x = artifacts.inputs(key)
        mult = sv = sv2 = None
        if draw and index == draw[0]:
            x, mult, sv, sv2 = artifacts.draw_at(key, draw[1])
        built = artifacts.build(x, mult, None if sv is None else (sv, sv2))
        hs, sh, lh, sg = built
        rows = [r for r in table if r["parent"] == key and r["scope"] == "native" and r["hyperon"] == "Lambda"]
        assert sorted(int(r["phi"]) for r in rows) == list(range(1, 10))
        mask = np.asarray([next(r for r in rows if int(r["phi"]) == j)["retained"] == "True" for j in range(1, 10)])
        raw = artifacts.sg[setting.lower()+"_native_slots_count_sumw_sumw2"][:, index].copy()
        if sv is not None:
            # The authenticated draw stores parent moments. The sealed native
            # child composition is reused exactly as in corrected run.py.
            composition = np.divide(raw[1], raw[1].sum(axis=0),
                out=np.zeros_like(raw[1]), where=raw[1].sum(axis=0) > 0)
            raw[1] = composition*sv
            raw[2] = composition*sv2
        populations = {role: deepcopy(x[role]) for role in ("physical_pion", "kaon_pre_pion", "klambda_simc")}
        for role, pop in populations.items():
            if mult is not None:
                pop["multiplicity"] = mult[role]
        raw_pion = deepcopy(x["simc"])
        if mult is not None:
            for name, pop in raw_pion.items(): pop["multiplicity"] = mult[name]
        parent = next(p for p in artifacts.parents if p["setting"] == setting and p["parent"] == index+1)
        binding = dict(Q2="4p4", W="2p74", setting=setting, t_index=index, owner="direct_post_proton_pre_pion",
            coordinate_fingerprint=coordinate["coordinate_fingerprint"],
            sigma_source_status="detached_authenticated_genuine", normalization="original_absolute_once",
            lambda_constraint="L26", interval={"experimental": "left_closed_right_open_final_endpoint_included",
                "simc": "left_closed_right_open"}, lambda_window=[1.102, 1.156],
            source_fingerprints={"parent_json": parent["source_json_sha256"],
                "operand_archives": artifacts.identities},
            mm_edges=x["edges"].tolist(), phi_edges=artifacts.sg[setting.lower()+"_phi_edges"].tolist())
        operand = dict(binding=binding, parameters={m: artifacts.parameters(x, m) for m in MODELS},
            populations=populations, templates={**sh, reference.candidate.LAMBDA: lh, reference.candidate.SIGMA: sg},
            raw_pion_populations=raw_pion,
            sigma_raw=dict(count=raw[0], values=raw[1], variances=raw[2]), mask=mask,
            alignment=x["f"]["alignment"], missing_event_identity=(
                "genuine Sigma replay owner: original per-event source/tree/entry absent; raw native moments retained",
                "retained Check1C klambda_simc owner: original tree field absent; source and entry retained"))
        operand["fingerprint"] = PARENT["_joint_d_operand_identity"](operand)
        operands.append(operand)
        direct.append(dict(t_index=index, t_edges=T[index:index+2].tolist(),
            H_proton_cleaned_final_rf=hs["kaon_pre_pion"], H_pion_control=hs["physical_pion"],
            proton_final_output_fingerprint=fingerprint_histogram_content_error(hs["kaon_pre_pion"]),
            pion_control_input_fingerprint=fingerprint_histogram_content_error(hs["physical_pion"]),
            source_epsilon=epsilon, consumer_epsilon=epsilon, kaon_data_coordinate=coordinate,
            coordinate_fingerprint=coordinate["coordinate_fingerprint"],
            pion_control_coordinate_fingerprint=coordinate["coordinate_fingerprint"]))
    request = dict(schema="joint_d_candidate/v1", iteration=0,
        evidence_status="authenticated_detached_replay", release_sha256=reference.IDENTITIES[reference.RELEASE],
        operands=operands, owners=artifacts.current)
    return hist, inp, coordinate, direct, request


def run_producer(f):
    hist, inp, coordinate, direct, request = f
    parents = PARENT["build_setting_t_bin_pion_parents"](hist, inp, t_bins=T, parent_inputs=direct,
        pion_component_shape_payload=None, kaon_signal_shape_payload=None, kaon_sigma0_shape_payload=None,
        parent_pion_alignment=None, alignment_outpath=None, mm_offset_data=0.,
        coordinate_contract=coordinate, candidate_request=request)
    output = YIELD["calculate_yield_data"]("kaon", hist, T, PHI, inp,
        candidate_request=dict(schema="joint_d_candidate_yield/v1", iteration=0,
                               parent_ids=[p["candidate_id"] for p in parents]))
    return output


def compare_array(actual, expected, label):
    actual, expected = np.asarray(actual), np.asarray(expected)
    np.testing.assert_array_equal(np.isfinite(actual), np.isfinite(expected), err_msg=label+":finite")
    good = np.isfinite(expected)
    np.testing.assert_allclose(actual[good], expected[good], atol=2e-10, rtol=2e-10, err_msg=label)
    return float(np.max(abs(actual[good]-expected[good]), initial=0.))


class LocalTests(unittest.TestCase):
    @staticmethod
    def application_case(denominator=0., overlap=False):
        def population(weights, role):
            n = len(weights)
            return dict(bins=np.full(n, 72), phi=np.zeros(n, dtype=int), w=np.asarray(weights),
                source=np.full(n, "data"), tree=np.full(n, role), entry=np.arange(n))
        populations = dict(kaon_pre_pion=population([3.], "kaon"),
            physical_pion=population([1., -1.], "pion"), klambda_simc=population([2.], "lambda"))
        if overlap:
            populations["physical_pion"] = population([1.], "kaon")
        d = np.zeros(102); d[72] = denominator
        c = 2*d
        support = d > 0
        fit = dict(available=True, C=c, D=d, transfer_supported=support,
                   kaon_coefficients=np.array([0., 0., 0., 0., 1.]))
        raw = np.zeros((10, 102)); raw[0, 72] = 1.
        parent = dict(estimator="Joint D/W03/F120", production_admitted=False,
            population_fingerprint=SUB["joint_d_candidate_digest"](populations),
            sigma_raw={"values": raw}, models={m: fit for m in MODELS})
        return parent, populations

    def test_u1_event_net_cancellation(self):
        rows = []
        for label, kaon_weight, shared in (("near_cancellation", 2.+2.**-26, True),
                ("exact_cancellation", 2., True), ("independent_control", 2.+2.**-26, False)):
            parent, populations = self.application_case(1., overlap=True)
            populations["kaon_pre_pion"]["w"][0] = kaon_weight
            if not shared:
                # Same entry number and tree, different authenticated source.
                populations["physical_pion"]["source"] = np.array(["dummy"])
            parent["population_fingerprint"] = SUB["joint_d_candidate_digest"](populations)
            data = SUB["apply_joint_d_candidate_parent"](parent, populations)["nominal_1.0"]
            expected = (kaon_weight-2.)**2 if shared else kaon_weight**2+4.
            observed = float(data["Vcount"][0, 72])
            rows.append(dict(case=label, observed=observed, expected=expected,
                             shared_original_events=data["shared_original_events"]))
            with self.subTest(case=label):
                self.assertEqual(observed, expected)
                self.assertEqual(data["shared_original_events"], int(shared))
        RECEIPT["u1_cancellation_regressions"] = rows

    def test_unsupported_occupied_empty_small_and_overlap(self):
        parent, populations = self.application_case()
        data = SUB["apply_joint_d_candidate_parent"](parent, populations)["nominal_1.0"]
        self.assertTrue(data["unsupported"][0, 72])
        self.assertTrue(np.isnan(data["B"][0, 72]))
        self.assertEqual(data["B"][1, 72], 0.)
        for small in (1e-30, 1.):
            parent, populations = self.application_case(small)
            data = SUB["apply_joint_d_candidate_parent"](parent, populations)["nominal_1.0"]
            self.assertEqual(data["W"][72], 2.)
            self.assertFalse(data["unsupported"][0, 72])
            self.assertEqual(data["Vcount"][0, 72], 17.)
        parent, populations = self.application_case(1., overlap=True)
        data = SUB["apply_joint_d_candidate_parent"](parent, populations)["nominal_1.0"]
        self.assertEqual(data["shared_original_events"], 1)
        self.assertEqual(data["Vcount"][0, 72], (3.-2.)**2)

    def test_missing_model_and_stale_population(self):
        parent, populations = self.application_case(1.)
        del parent["models"]["W01"]
        data = SUB["apply_joint_d_candidate_parent"](parent, populations)
        self.assertFalse(data["W01"]["available"])
        self.assertIsNone(data["W01"]["Liso"])
        populations["physical_pion"]["w"][0] += 1.
        with self.assertRaisesRegex(ValueError, "stale population"):
            SUB["apply_joint_d_candidate_parent"](parent, populations)

    def test_signed_zero_occupancy_and_duplicate_keys(self):
        pop = dict(bins=np.array([72, 72]), phi=np.array([0, 0]), w=np.array([1., -1.]),
                   source=np.array(["data", "dummy"]), tree=np.array(["pion", "pion"]), entry=np.array([0, 0]))
        moment = SUB["joint_d_candidate_population"](pop)
        self.assertEqual(moment["signed"][0, 72], 0.)
        self.assertEqual(moment["sumw2"][0, 72], 2.)
        self.assertEqual(moment["count"][0, 72], 2.)
        pop["source"][:] = "data"
        with self.assertRaisesRegex(ValueError, "duplicate"):
            SUB["joint_d_candidate_population"](pop)

    def test_default_routing_and_prepass(self):
        # A non-component ordinary request retains its original immediate return.
        self.assertEqual(PARENT["build_setting_t_bin_pion_parents"]({}, {}, t_bins=T,
            parent_inputs=None, pion_component_shape_payload=None, kaon_signal_shape_payload=None,
            kaon_sigma0_shape_payload=None, parent_pion_alignment=None, alignment_outpath=None,
            mm_offset_data=None, coordinate_contract=None), [])
        with self.assertRaisesRegex(ValueError, "prepass"):
            PARENT["_build_joint_d_candidate_parents"]({}, {"bg_opt_prepass_mode": True},
                t_bins=T, parent_inputs=[], coordinate_contract=None, request={})
        with self.assertRaisesRegex(ValueError, "full-uncertainty"):
            YIELD["calculate_yield_data"]("kaon", {}, T, PHI, {},
                candidate_request=dict(schema="joint_d_candidate_yield/v1", iteration=0, fully_uncertain=True))
        # The default function body is the exact published source, apart from
        # its new leading explicit-request branch and keyword-only argument.
        for path, name in (("src/binning/calculate_yield.py", "calculate_yield_data"),
                           ("src/cuts/pion_t_bin_parents.py", "build_setting_t_bin_pion_parents")):
            old = subprocess.check_output(["git", "show", "870cdbdcc7724cc7fa0182be5f59eae03117a454:"+path]).decode()
            old_node = next(n for n in ast.parse(old).body if isinstance(n, ast.FunctionDef) and n.name == name)
            new_node = next(n for n in ast.parse((REPO/path).read_text()).body if isinstance(n, ast.FunctionDef) and n.name == name)
            def selected_dispatch(n):
                if isinstance(n, ast.If):
                    text = ast.unparse(n.test)
                    return text == "candidate_request is not None" or "resolve_joint_d_selection" in text or "selection['estimator']" in text
                return ((isinstance(n, ast.ImportFrom) and any(a.name == "resolve_joint_d_selection" for a in n.names))
                    or (isinstance(n, ast.Assign) and isinstance(n.value, ast.Call)
                        and isinstance(n.value.func, ast.Name) and n.value.func.id == "resolve_joint_d_selection"))
            new_node.body = [n for n in new_node.body if not selected_dispatch(n)]
            i = [a.arg for a in new_node.args.kwonlyargs].index("candidate_request")
            new_node.args.kwonlyargs.pop(i); new_node.args.kw_defaults.pop(i)
            self.assertEqual(ast.dump(new_node), ast.dump(old_node))


@unittest.skipUnless(ARTIFACTS, "authenticated caller-supplied artifacts required")
class AuthenticatedTests(unittest.TestCase):
    def test_kinematics_at_both_entrypoints(self):
        base = fixture(ARTIFACTS, "Center_highe")
        run_producer(base)
        ids = [p["candidate_id"] for p in base[0]["_joint_d_candidate_parent_results"]]
        rows = []
        for entry in ("parent", "yield"):
            for key, value in (("Q2", "5p5"), ("W", "3p1"), ("Q2", None), ("W", None)):
                inp = dict(base[1])
                if value is None:
                    inp.pop(key)
                else:
                    inp[key] = value
                target = reference.candidate if entry == "parent" else sys.modules["pion_component_subtraction"]
                operation = "fit_joint_d" if entry == "parent" else "apply_joint_d_candidate_parent"
                # Spy on the real operation: a negative guard must reject first.
                with mock.patch.object(target, operation, wraps=getattr(target, operation)) as spy:
                    rejected = False
                    try:
                        if entry == "parent":
                            run_producer((dict(base[0]), inp, *base[2:]))
                        else:
                            YIELD["calculate_yield_data"]("kaon", base[0], T, PHI, inp, candidate_request=dict(
                                schema="joint_d_candidate_yield/v1", iteration=0, parent_ids=ids))
                    except ValueError as exc:
                        rejected = "kinematic" in str(exc)
                    rows.append(dict(entry=entry, field=key, supplied=value, rejected=rejected,
                                     scientific_operation_calls=spy.call_count))
                    with self.subTest(entry=entry, field=key, supplied=value):
                        self.assertTrue(rejected)
                        self.assertEqual(spy.call_count, 0)
        RECEIPT["kinematic_regressions"] = rows
        for parent in base[0]["_joint_d_candidate_parent_results"]:
            self.assertEqual(dict(parent["provenance"].get("kinematics", {})), {"Q2": "4p4", "W": "2p74"})

    def test_aligned_errors_corrupted_with_correct_contents(self):
        base = fixture(ARTIFACTS, "Center_highe")
        rows = []
        for name in reference.candidate.PIONS:
            f = deepcopy(base[:4])+(dict(base[4], operands=deepcopy(base[4]["operands"])),)
            operand = f[4]["operands"][0]
            h = operand["templates"][name]
            contents = h.values.copy()
            slot = int(np.flatnonzero(h.variances > 0)[0])
            original_error = h.GetBinError(slot)
            h.SetBinError(slot, 2*original_error)
            np.testing.assert_array_equal(h.values, contents)
            # Exercise raw-moment validation, not merely stale-hash rejection.
            operand["fingerprint"] = PARENT["_joint_d_operand_identity"](operand)
            with mock.patch.object(reference.candidate, "fit_joint_d", wraps=reference.candidate.fit_joint_d) as spy:
                rejected = False
                try:
                    run_producer(f)
                except AssertionError as exc:
                    rejected = "alignment" in str(exc)
                rows.append(dict(component=name, bin=slot, original_error=original_error,
                    corrupted_error=h.GetBinError(slot), contents_unchanged=True,
                    rejected=rejected, fit_calls=spy.call_count))
                with self.subTest(component=name):
                    self.assertTrue(rejected)
                    self.assertEqual(spy.call_count, 0)
        RECEIPT["aligned_error_regressions"] = rows

    def test_all_parent_child_models(self):
        a = ARTIFACTS
        table = list(csv.DictReader(a.read(reference.RELEASE,
                         "results/CORRECTED_SIMULTANEOUS_MODEL.csv").decode().splitlines()))
        total = retained = 0.
        count = kept = 0
        for setting in ("Left_lowe", "Center_lowe", "Left_highe", "Center_highe", "Right_highe"):
            f = fixture(a, setting)
            original_keys = set(f[0]); original_sentinel = f[0]["ordinary_sentinel"]
            output = run_producer(f)
            self.assertEqual(set(f[0])-original_keys, {"_joint_d_candidate_parent_results", "_joint_d_candidate_yields"})
            self.assertIs(f[0]["ordinary_sentinel"], original_sentinel)
            self.assertFalse(output["ready_for_ratio_or_LT"])
            for parent in output["parents"]:
                key = setting+"_"+str(parent["t_index"]+1)
                bank = a.npz(reference.RELEASE, "results/cohort_"+key+".npz")
                for model in MODELS:
                    data = parent["spectra"][model]
                    self.assertTrue(data["available"])
                    errors = {}
                    for field in ("K", "P", "W", "B", "Y", "Lfit", "Sfit", "Liso", "Siso", "Lref", "Vcount"):
                        errors[field] = compare_array(data[field], bank[model+"_"+field][0], key+":"+model+":"+field)
                    for field, suffix in (("C", "N"), ("D", "D")):
                        errors[field] = compare_array(data[field], bank[model+"_"+suffix][0], key+":"+model+":"+field)
                    np.testing.assert_array_equal(data["unsupported"], bank[model+"_unsupported"][0])
                    np.testing.assert_array_equal(data["fit"]["control_zero"], bank[model+"_zero"][0])
                    for field, suffix in (("control_coefficients", "d"), ("kaon_coefficients", "c")):
                        errors[field] = compare_array(data["fit"][field], bank[model+"_"+suffix][0], key+":"+model+":"+field)
                    window = parent["lambda_bin_keys"]
                    integ = parent["integrated"][model]
                    errors["integrated"] = compare_array(integ["yield_Lambda"],
                        bank[model+"_Liso"][0][:, window].sum(axis=1), key+":"+model+":Lambda")
                    # Independent raw allocation closure includes the catchall.
                    compare_array(data["Sfit"].sum(axis=0), parent["integrated"][model]["parent_Sigma_MM"], key+":Sigma closure")
                    common = integ["parent_MM_common_support"]
                    compare_array(data["Liso"][:, common].sum(axis=0), integ["parent_Liso_MM"][common], key+":child closure")
                    RECEIPT["comparisons"].append(dict(parent=key, model=model, errors=errors,
                        unsupported_child_MM=np.argwhere(data["unsupported"]).tolist(),
                        lambda_valid=integ["valid"].tolist(), control_keys=list(data["fit"]["control_fit_bin_keys"]),
                        signal_keys=list(data["fit"]["signal_fit_bin_keys"]),
                        control_rank=data["fit"]["control_rank"], signal_rank=data["fit"]["signal_rank"],
                        candidate_model_id=data["fit"]["candidate_model_id"],
                        children=integ["children"], source_population_fingerprint=
                            f[0]["_joint_d_candidate_parent_results"][parent["t_index"]]["population_fingerprint"]))
                for j in range(9):
                    row = next(r for r in table if r["parent"] == key and r["scope"] == "native"
                               and r["hyperon"] == "Lambda" and int(r["phi"]) == j+1)
                    nominal = parent["integrated"]["nominal_1.0"]
                    compare_array(nominal["yield_Lambda"][j], float(row["central"]), key+":central")
                    compare_array(nominal["variance_U1"][j], float(row["U1_SD"])**2, key+":U1")
                    self.assertEqual(bool(parent["mask"][j]), row["retained"] == "True")
                    for model, field in (("W01", "upper_window_shift"), ("W11", "lower_window_shift"), ("L27", "lambda_constraint_shift")):
                        compare_array(parent["model_responses"][model]["signed_response"][j], float(row[field]), key+":"+model+":response")
                count += 9; kept += int(np.sum(parent["mask"]))
                total += parent["integrated"]["nominal_1.0"]["complete_sum"]
                retained += parent["integrated"]["nominal_1.0"]["retained_sum"]
                with self.assertRaises(TypeError): parent["production_admitted"] = True
                with self.assertRaises(ValueError): parent["mask"].setflags(write=True)
        self.assertEqual((count, kept), (135, 67))
        np.testing.assert_allclose(retained, 7.71947210956, atol=2e-10, rtol=2e-10)
        RECEIPT["native_totals"] = dict(cells=count, retained_cells=kept, complete_sum=total, retained_sum=retained)

    def test_application_witnesses(self):
        a = ARTIFACTS
        for setting, index, draw, slot in (("Center_highe", 2, 62, 34),
                ("Center_highe", 2, 103, 36), ("Center_lowe", 1, 59, 54)):
            output = run_producer(fixture(a, setting, draw=(index, draw)))
            parent = output["parents"][index]
            key = setting+"_"+str(index+1)
            member = "results/regression_"+key+".npz" if setting == "Center_highe" else "results/cohort_"+key+".npz"
            bank = a.npz(reference.RELEASE, member)
            data = parent["spectra"]["nominal_1.0"]
            errors = {field: compare_array(data[field], bank["U5_1.0_"+field][draw], key+":"+str(draw)+":"+field)
                for field in ("K", "P", "W", "B", "Y", "Lfit", "Sfit", "Liso", "Siso", "Lref", "Vcount")}
            np.testing.assert_array_equal(data["unsupported"], bank["U5_1.0_unsupported"][draw])
            if setting == "Center_highe":
                self.assertEqual(data["D"][slot], 0.)
                self.assertTrue(data["unsupported"][:, slot].any())
            else:
                self.assertGreater(data["D"][slot], 0.)
                self.assertLess(data["D"][slot], 1e-6)
                self.assertTrue(data["transfer_supported"][slot])
            valid = ~bank["U5_1.0_unsupported"][draw][:, parent["lambda_bin_keys"]].any(axis=1)
            np.testing.assert_array_equal(parent["integrated"]["nominal_1.0"]["valid"], valid)
            RECEIPT["witnesses"].append(dict(parent=key, draw=draw, slot=slot, denominator=data["D"][slot],
                unsupported_child_MM=np.argwhere(data["unsupported"]).tolist(),
                lambda_valid=valid, errors=errors, units="original reviewed units"))

    def test_rejections_and_identity(self):
        base = fixture(ARTIFACTS, "Center_highe")
        # Every failure below is at the parent binding, before any candidate fit.
        cases = (
            ("source", lambda f: f[4].update(release_sha256="wrong")),
            ("rejected_sigma", lambda f: f[4]["operands"][0]["binding"].update(sigma_source_status="rejected")),
            ("owner", lambda f: f[4]["operands"][0]["binding"].update(owner="legacy")),
            ("missing_sigma", lambda f: f[4]["operands"][0]["templates"].pop(reference.candidate.SIGMA)),
            ("missing_parent", lambda f: f[3].pop()),
            ("t_geometry", lambda f: f[3][0]["t_edges"].__setitem__(0, .41)),
            ("normalization", lambda f: f[4]["operands"][0]["binding"].update(normalization="twice")),
            ("missing_variant", lambda f: f[4]["operands"][0]["parameters"].pop("W01")),
            ("mm_geometry", lambda f: f[4]["operands"][0]["binding"]["mm_edges"].__setitem__(1, .71)),
            ("phi_geometry", lambda f: f[4]["operands"][0]["binding"]["phi_edges"].__setitem__(1, -150.)),
            ("stale_alignment", lambda f: f[4]["operands"][0]["alignment"]["components"]["pi_n"].update(total_shift_gev=.0123)),
            ("bad_raw_composition", lambda f: f[4]["operands"][0]["sigma_raw"]["values"].__setitem__((0, 72), -1.)),
            ("bad_variance", lambda f: f[4]["operands"][0]["sigma_raw"]["variances"].fill(0.)),
            ("runtime_admission", lambda f: f[4].update(evidence_status="runtime_admitted")),
            ("prepass", lambda f: f[1].update(bg_opt_prepass_mode=True)),
            ("prepass_context", lambda f: f[1].update(analysis_subtraction_context=reference.bg.BG_OPT_PREPASS_CONTEXT)),
        )
        for name, mutate in cases:
            # Numerical owner namespaces contain functions; keep those as-is.
            f = deepcopy(base[:4])+(dict(base[4], operands=deepcopy(base[4]["operands"])),)
            mutate(f)
            # Rehash selected malformed payloads to test semantics beyond stale hashes.
            if name in ("missing_variant", "mm_geometry", "phi_geometry", "stale_alignment",
                        "bad_raw_composition", "bad_variance"):
                f[4]["operands"][0]["fingerprint"] = PARENT["_joint_d_operand_identity"](f[4]["operands"][0])
            with self.subTest(case=name), self.assertRaises((ValueError, RuntimeError, AssertionError)):
                run_producer(f)
        good = run_producer(base)
        ids = [p["candidate_id"] for p in good["parents"]]
        self.assertEqual(len(set(ids)), 3)
        self.assertEqual(len({r["fit"]["candidate_model_id"] for r in good["parents"][0]["spectra"].values()}), 4)
        with self.assertRaisesRegex(ValueError, "identity"):
            YIELD["calculate_yield_data"]("kaon", base[0], T, PHI, base[1], candidate_request=dict(
                schema="joint_d_candidate_yield/v1", iteration=0, parent_ids=ids[::-1]))
        parents = base[0]["_joint_d_candidate_parent_results"]
        incomplete = dict(parents[0], models={m: fit for m, fit in parents[0]["models"].items() if m != "W01"})
        base[0]["_joint_d_candidate_parent_results"] = (SUB["joint_d_candidate_freeze"](incomplete), *parents[1:])
        missing = YIELD["calculate_yield_data"]("kaon", base[0], T, PHI, base[1], candidate_request=dict(
            schema="joint_d_candidate_yield/v1", iteration=0, parent_ids=ids))
        response = missing["parents"][0]["model_responses"]["W01"]
        self.assertFalse(response["available"])
        self.assertFalse(response["valid"].any())
        self.assertTrue(np.isnan(response["signed_response"]).all())
        RECEIPT["rejection_cases"] = [name for name, _ in cases]
        RECEIPT["missing_event_identity"] = good["parents"][0]["missing_event_identity"]


def json_ready(value):
    if isinstance(value, Mapping): return {str(k): json_ready(v) for k, v in value.items()}
    if isinstance(value, np.ndarray): return json_ready(value.tolist())
    if isinstance(value, (list, tuple)): return [json_ready(v) for v in value]
    if isinstance(value, np.generic): return json_ready(value.item())
    if isinstance(value, float) and not math.isfinite(value): return None
    return value


def main():
    global ARTIFACTS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact-root", type=Path)
    parser.add_argument("--operand-root", action="append", type=Path, default=[])
    parser.add_argument("--receipt", type=Path)
    args = parser.parse_args()
    if args.artifact_root:
        ARTIFACTS = reference.Artifacts([args.artifact_root, *args.operand_root])
        AuthenticatedTests.__unittest_skip__ = False
        RECEIPT["archives"] = ARTIFACTS.identities
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__]))
    RECEIPT.update(tests=result.testsRun, failures=len(result.failures), errors=len(result.errors),
        skips=[reason for _, reason in result.skipped], python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
        interpreter=sys.executable, platform=platform.platform())
    if args.receipt:
        args.receipt.write_text(json.dumps(json_ready(RECEIPT), indent=2, allow_nan=False)+"\n")
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
