"""ROOT-free local regressions; optional authenticated detached-release parity.

Routine: python -B testing/test_joint_d_candidate_fit.py
External: add --artifact-root DIR [--operand-root DIR] --receipt FILE
Archives and benchmarks are read only. No external data are required by the
small tests. AST binding below is testing-only, as in the detached review;
it executes current numerical owners without importing ROOT or running drivers.
"""
from __future__ import annotations

import argparse
import ast
from copy import deepcopy
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import unittest
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np
from scipy.optimize import least_squares, lsq_linear
from scipy.stats import chi2

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO/"src/cuts"), str(REPO/"src/utility")]
import background_config as bg
import joint_d_fit as candidate

BASE = "1d0733a535d2d521fd0ce2c0a9b966dc6ca384a1"
RELEASE = "KaonLT_Corrected_Statistical_Model_Uncertainty_20261204.zip"
AUDIT = "KaonLT_Candidate_Integration_Audit_Review_20261205.zip"
IDENTITIES = {
    RELEASE: "3c09e4d16be73730f1af4af1413fae52b358fe765ebedb2c0454e32840d09623",
    AUDIT: "883d13a7c8d6e45b892432ad124ea9d5f0a9bb1102ee6798f0313482a10f27a7",
}
ARTIFACTS = None
RECEIPT = {"scope": "local numerical only; no ROOT/farm/production acceptance", "comparisons": []}


class Histogram:
    """The reviewed array-histogram arithmetic, with explicit native flows."""
    def __init__(self, edges, values, variances=None, name="array"):
        self.edges = np.asarray(edges, float).copy()
        self.values = np.asarray(values, float).copy()
        self.variances = np.zeros_like(self.values) if variances is None else np.asarray(variances, float).copy()
        if self.values.shape != (len(self.edges)+1,) or self.variances.shape != self.values.shape:
            raise ValueError("incompatible native shape")
        self.name = name

    def GetNbinsX(self): return len(self.edges)-1
    def GetBinContent(self, i): return float(self.values[i])
    def GetBinError(self, i): return math.sqrt(max(float(self.variances[i]), 0.))
    def GetBinCenter(self, i): return float((self.edges[i-1]+self.edges[i])/2)
    def GetXaxis(self): return self
    def GetXmin(self): return float(self.edges[0])
    def GetXmax(self): return float(self.edges[-1])
    def GetBinLowEdge(self, i): return float(self.edges[i-1])
    def FindBin(self, x): return int(np.searchsorted(self.edges, x, side="right"))
    def SetBinContent(self, i, v): self.values[i] = v
    def SetBinError(self, i, v): self.variances[i] = v*v
    def Integral(self): return float(np.sum(self.values[1:-1]))
    def Clone(self, name): return Histogram(self.edges, self.values, self.variances, name)
    def Reset(self): self.values.fill(0); self.variances.fill(0)
    def Add(self, other, scale=1.):
        np.testing.assert_array_equal(self.edges, other.edges)
        self.values += scale*other.values
        self.variances += scale*scale*other.variances
    def Scale(self, scale): self.values *= scale; self.variances *= scale*scale
    def GetName(self): return self.name


def owners(source=None, corrected_reference=False):
    source = source or (REPO/"src/cuts/pion_component_fits.py").read_text()
    nodes = [n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef)]
    # The authenticated release's PositiveOnly correction, applied only to the
    # original reference namespace. The candidate uses the explicit policy.
    if corrected_reference:
        class PositiveOnly(ast.NodeTransformer):
            def visit_If(self, node):
                if len(node.body) == 1 and isinstance(node.body[0], ast.Assign):
                    if ast.unparse(node.body[0].value) == "max(math.sqrt(abs(y_value)), 1.0)":
                        return ast.copy_location(ast.If(test=node.test, body=[ast.Continue()], orelse=[]), node)
                return self.generic_visit(node)
        nodes = [PositiveOnly().visit(n) if n.name == "_build_single_template_fit_inputs" else n for n in nodes]
    space = dict(vars(bg))
    space.update(np=np, math=math, deepcopy=deepcopy, lsq_linear=lsq_linear,
                 least_squares=least_squares, chi2_dist=chi2,
                 COMPONENT_NAMES=candidate.PIONS, KAON_SIGNAL_TEMPLATE_NAME=candidate.LAMBDA,
                 KAON_SIGMA0_TEMPLATE_NAME=candidate.SIGMA,
                 COMPONENT_PLOT_STYLE={n: {"label": n} for n in (*candidate.PIONS, candidate.LAMBDA, candidate.SIGMA)})
    exec(compile(ast.fix_missing_locations(ast.Module(body=nodes, type_ignores=[])), "numerical_owners", "exec"), space)
    def clone(h, name, title=None, reset=False):
        if h is None: return None
        out = h.Clone(name)
        if reset: out.Reset()
        return out
    space.update(_clone_hist=clone, _is_root_hist=lambda h: isinstance(h, Histogram),
                 get_proton_contamination_cleaning_config=lambda inp_dict=None, phi_setting=None: inp_dict["proton_cleaning_config"],
                 _SIGMA0_PRE_SOLVER_SOURCE_FAILURE_REASONS=frozenset())
    return space


def sha(data): return hashlib.sha256(data).hexdigest()


class Artifacts:
    def __init__(self, roots):
        self.roots, self.zips, self.identities = roots, {}, {}
        for name in (AUDIT, RELEASE): self.open(name, IDENTITIES[name], complete=True)
        self.audit = json.loads(self.read(AUDIT, "evidence/ARCHIVE_IDENTITIES.json"))
        self.helpers = json.loads(self.read(AUDIT, "evidence/WORK_HELPERS.json"))
        self.cohort = "KaonLT_D2a_Full_Cohort_Offline_Scientific_Validation_20261116.zip"
        self.sigma = "KaonLT_Fresh_Chat_Genuine_Sigma_Handoff_9c5d0677.zip"
        self.stage3 = "KaonLT_D2a_Stage3_MM_Window_20261118.zip"
        self.stage2 = "KaonLT_D2a_Stage2_Lambda_Constraints_20261118.zip"
        # These are the fit operands, not unrelated presentation/PID archives.
        for name in (self.cohort, self.sigma, self.stage3, self.stage2,
                     "KaonLT_D2a_NumPy_Controlled_20261117.zip"):
            self.open(name, self.audit[name]["sha256"])
        self.parents = json.loads(self.read(self.cohort, "inputs/historical_parents15.json"))
        self.rows = self.npz(self.cohort, "inputs/retained_Check1C_joint_rows.npz")
        self.sg = self.npz(self.sigma, "evidence/sigma_mm_arrays.npz")
        self.design3 = json.loads(self.read(self.stage3, "d2a_stage3_20261118/predeclared_design.json"))
        self.design2 = json.loads(self.read(self.stage2, "d2a_stage2_20261118/predeclared_design.json"))
        self.schedule = json.loads(self.read(RELEASE, "references/DRAW_SCHEDULE.json"))
        self.reference_source = subprocess.check_output(["git", "show", BASE+":src/cuts/pion_component_fits.py"], cwd=REPO).decode()
        audited = json.loads(self.read(AUDIT, "evidence/LIVE_REFERENCED_FITTER_FUNCTIONS.json"))
        for row in audited:
            source = subprocess.check_output(["git", "show", BASE+":"+row["source"]], cwd=REPO).decode()
            node = next(n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef) and n.name == row["function"])
            assert sha(ast.dump(node, include_attributes=False).encode()) == row["AST_sha256"], row["function"]
        RECEIPT["authenticated_reference_AST_count"] = len(audited)
        self.current, self.reference = owners(), owners(self.reference_source, corrected_reference=True)
        # Bind the archived simultaneous assembly as an independent comparator.
        row = next(r for r in self.helpers if r["path"] == "sigma_joint/joint_model.py")
        name, member = row["sealed_member_matches"][0]
        self.open(name, self.audit[name]["sha256"])
        source = self.read(name, member)
        assert sha(source) == row["sha256"]
        self.joint = {"__name__": "sealed_joint_reference"}
        exec(compile(source, member, "exec"), self.joint)
        RECEIPT["archives"] = self.identities

    def draw_at(self, key, draw):
        inp = self.inputs(key); order = self.schedule["source_order"]
        rng = np.random.default_rng(202612040701); srng = np.random.default_rng(202612040702)
        for row in self.schedule["schedule"]:
            seed = srng.integers(0, 2**63)
            sizes = row["source_sizes"] | row["unique_source_tree_entry"]
            if row["parent"] == key: break
            for _ in range(128):
                for n in order: rng.poisson(1, sizes[n])
        ids = {}
        for n in ("physical_pion", "kaon_pre_pion"):
            z = inp[n]
            _, ids[n] = np.unique(np.rec.fromarrays([z["source"], z["tree"], z["entry"]], names=["source", "tree", "entry"]), return_inverse=True)
        native = self.sg[inp["setting"].lower()+"_native_slots_count_sumw_sumw2"][:, inp["parent"]-1].sum(axis=1)
        rv, r2 = native[1:]
        rate = np.divide(rv**2, r2, out=np.zeros_like(rv), where=r2 > 0)
        factor = np.divide(r2, rv, out=np.zeros_like(rv), where=rv > 0)
        srng = np.random.default_rng(seed)
        for _ in range(draw+1):
            mult = {}
            for n in order:
                q = rng.poisson(1, sizes[n]); mult[n] = q[ids[n]] if n in ids else q
            sigma = srng.poisson(rate)
        return inp, mult, sigma*factor, sigma*factor**2

    def open(self, name, digest, complete=False):
        if name in self.zips: return
        path = next((root/name for root in self.roots if (root/name).is_file()), None)
        if path is None: raise FileNotFoundError("required authenticated operand: "+name)
        data = path.read_bytes()
        if sha(data) != digest: raise ValueError("archive identity mismatch: "+name)
        z = self.zips[name] = ZipFile(io.BytesIO(data))
        if len(set(z.namelist())) != len(z.namelist()): raise ValueError("duplicate archive members")
        if complete:
            manifest = json.loads(z.read("PACKAGE_MANIFEST.json"))
            if set(manifest) != set(z.namelist())-{"PACKAGE_MANIFEST.json"}:
                raise ValueError("incomplete archive manifest")
            for member, info in manifest.items():
                value = z.read(member)
                if sha(value) != info["sha256"] or len(value) != info["bytes"]:
                    raise ValueError("manifest member mismatch: "+member)
        self.identities[name] = dict(sha256=digest, bytes=len(data), complete_manifest=complete)

    def read(self, archive, member): return self.zips[archive].read(member)
    def npz(self, archive, member):
        with np.load(io.BytesIO(self.read(archive, member)), allow_pickle=False) as z:
            return {k: z[k] for k in z.files}

    def inputs(self, key):
        st, t = key.rsplit("_", 1); t = int(t)
        parent = next(p for p in self.parents if (p["setting"], p["parent"]) == (st, t))
        f = parent["fits"]["historical_raw_pion_B"]
        edges = np.asarray(f["histograms"]["H_pion_control_input"]["edges"])
        inp = dict(f=f, setting=st, parent=t, edges=edges, simc={})
        for pop, field in (("physical_pion", "coefficient"), ("kaon_pre_pion", "weight"), ("klambda_simc", "weight")):
            prefix = st+"/"+pop+"/"; rows = self.rows
            use = (rows[prefix+"ti"] == t-1) & rows[prefix+"nommcuts"]
            inp[pop] = dict(bins=np.searchsorted(edges, rows[prefix+"mm"][use], side="right"),
                            w=rows[prefix+field][use], phi=rows[prefix+"pi"][use],
                            source=rows[prefix+"source"][use], entry=rows[prefix+"entry"][use])
            if pop != "klambda_simc": inp[pop]["tree"] = rows[prefix+"tree"][use]
        for n in candidate.PIONS:
            z = self.npz(self.cohort, "inputs/accepted_events/"+st+"_"+n+".npz")
            use = z["t_bin"] == t-1
            inp["simc"][n] = dict(bins=z["mm_bin"][use], w=z["weight"][use], phi=z["phi_bin"][use], entry=z["entry"][use])
        return inp

    def build(self, inp, multiplicity=None, sigma_moments=None):
        edges, f = inp["edges"], inp["f"]
        def histogram(z, n):
            mult = np.ones(len(z["w"])) if multiplicity is None else multiplicity[n]
            return Histogram(edges, np.bincount(z["bins"], weights=z["w"]*mult, minlength=102),
                             np.bincount(z["bins"], weights=z["w"]**2*mult, minlength=102), n)
        shapes = {}
        for n in candidate.PIONS:
            h = histogram(inp["simc"][n], n); h.Scale(1/h.Integral())
            rc = f["alignment"]["resolved_config"]
            shapes[n] = self.current["build_shifted_template_histogram"](
                h, f["alignment"]["components"][n]["total_shift_gev"],
                "positive_moves_peak_higher_mm", n, interpolation_mode=rc["interpolation_mode"],
                renormalize=rc["renormalize_shifted_templates"])[0]
        hs = {n: histogram(inp[n], n) for n in ("physical_pion", "kaon_pre_pion", "klambda_simc")}
        lh = hs["klambda_simc"].Clone("lambda"); lh.Scale(1/lh.Integral())
        native = self.sg[inp["setting"].lower()+"_native_slots_count_sumw_sumw2"][:, inp["parent"]-1].sum(axis=1)
        np.testing.assert_allclose(edges, self.sg[inp["setting"].lower()+"_mm_edges"], rtol=0, atol=4e-16)
        sv, sv2 = native[1:] if sigma_moments is None else sigma_moments
        sg = Histogram(edges, sv, sv2, "genuine_sigma"); sg.Scale(1/sg.Integral())
        assert f["scalars"]["template_mm_offset_data"] == 0.
        return hs, shapes, lh, sg

    def parameters(self, inp, model):
        f = inp["f"]; kd = f["diagnostics"]["kaon"]; pc = kd["pi_delta_signal_protected_fit"]
        config = {k: v for k, v in pc["resolved_configuration"].items()
                  if k not in ("fit_window_collection", "lambda_gauge_window_collection")
                  and not (isinstance(v, dict) and v.get("status") == "unavailable")}
        config.update(next(r["override"] for r in self.design3["grid"] if r["id"] == "W03"))
        if model != "nominal_1.0":
            design = self.design2 if model == "L27" else self.design3
            config.update(next(r["override"] for r in design["grid"] if r["id"] == model))
        return dict(pion_config=f["diagnostics"]["pion"], kaon_config=kd,
                    control_config=f["resolved_config"]["pion_control"],
                    protected_config=config, gauge_window=pc["lambda_gauge_window"])

    def call(self, inp, built, model="nominal_1.0", scale=1.):
        hs, sh, lh, sg = built
        h = {n: v.Clone(n) for n, v in hs.items()}
        for n in ("physical_pion", "kaon_pre_pion"): h[n].Scale(scale)
        return candidate.fit_joint_d(h["physical_pion"], h["kaon_pre_pion"], sh, lh, sg,
                                     owners=self.current, amplitude_scale=scale, **self.parameters(inp, model))

    def independent_signal(self, inp, built, model, namespace=None):
        hs, sh, lh, sg = built
        pars = self.parameters(inp, model)
        kd = pars["kaon_config"]; ns = self.reference if namespace is None else namespace
        stage = stage_call(ns, hs["kaon_pre_pion"], sh, kd, "kaon")
        stage.update(H_k_lambda_simc_reference=lh, H_k_sigma0_simc_reference=sg,
                     k_lambda_simc_input_loaded=True, k_lambda_simc_reference_available=True)
        ref = ns["_apply_signal_protected_pi_delta_fit"](
            stage, hs["kaon_pre_pion"], sh["pi_n"], sh["pi_delta"], sh["pi_sidis"], lh, sg,
            {"pi_delta_signal_protected_fit": pars["protected_config"], "windows": {}},
            kd["fit_min"], kd["fit_max"], kd["exclude_windows"],
            {"proton_cleaning_config": {"validation_windows": {"lambda_peak": pars["gauge_window"]}}},
            "reference", 0., kaon_sigma0_source_diagnostics={"normalized": True})["diagnostics"]["pi_delta_signal_protected_fit"]
        e = SimpleNamespace(space=ns)
        p = SimpleNamespace(E=e, cfg={"override": pars["protected_config"]})
        return self.joint["joint"](p, inp, sh, hs, lh, sg, ref, details=True)


def stage_call(ns, target, shapes, d, kind):
    return ns["_fit_staged_anchor_templates"](
        target, shapes, "B" if kind == "pion" else "A", d["fit_min"], d["fit_max"],
        d["anchor_windows"], d["fit_order"], stage_amplitude_windows=d["stage_amplitude_windows"],
        stage_amplitude_modes=d["stage_amplitude_modes"], exclude_windows=d["exclude_windows"],
        n_passes=d["n_passes"], prior_scale_map=d["prior_scales"], joint_refinement_enabled=kind == "pion",
        validation_options={"oversub_sigma_tolerance": 2.}, context="default_anchor",
        kaon_sidis_experimental_support=None)


def equal_tree(a, b):
    if isinstance(a, Histogram):
        assert isinstance(b, Histogram)
        for key in ("edges", "values", "variances"): np.testing.assert_array_equal(getattr(a, key), getattr(b, key))
    elif isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a: equal_tree(a[k], b[k])
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b)
        for x, y in zip(a, b): equal_tree(x, y)
    elif isinstance(a, np.ndarray): np.testing.assert_array_equal(a, b)
    elif isinstance(a, (float, np.floating)) and np.isnan(a): assert np.isnan(b)
    else: assert a == b, (a, b)


class SmallNumericalTests(unittest.TestCase):
    def test_exact_inactive_face_and_rank(self):
        a = np.eye(3)
        for scale in (.001, 1., 1000.):
            c, g, rank = candidate.certified_control(a/scale, np.array([2., -1., 0.]))
            np.testing.assert_array_equal(c, [2*scale, 0., 0.])
            self.assertEqual(rank, 1)
            self.assertTrue((g[c == 0] >= 0).all())
        with self.assertRaisesRegex(candidate.UnsupportedFit, "rank-deficient"):
            candidate.certified_control(np.ones((6, 3)), np.ones(6))
        with self.assertRaisesRegex(candidate.UnsupportedFit, "incompatible"):
            candidate.certified_control(np.ones((6, 2)), np.ones(6))
        c, _, _ = candidate.certified_control(np.eye(3), np.array([-1., 2., 1e-20]))
        np.testing.assert_array_equal(c, [0., 2., 1e-20])

    def test_coupled_retention_and_fixed_coordinate(self):
        names = [candidate.DELTA, candidate.SIDIS, candidate.LAMBDA, candidate.SIGMA]
        a = np.eye(4); lo = np.zeros(4); hi = np.full(4, np.inf)
        inactive = candidate.solve_retention(a, np.ones(4), lo, hi, names, 5., 1., 1.)
        np.testing.assert_allclose(inactive, np.ones(4), atol=1e-12)
        active = candidate.solve_retention(a, np.ones(4), lo, hi, names, 1., 1., 1.)
        np.testing.assert_allclose(active, [.5, .5, 1., 1.], atol=1e-12)
        lo[2] = hi[2] = .7
        fixed = candidate.solve_retention(a, np.ones(4), lo, hi, names, 1., 1., 1.)
        self.assertEqual(fixed[2], .7)
        lo[0] = 2.
        with self.assertRaisesRegex(candidate.UnsupportedFit, "infeasible"):
            candidate.solve_retention(a, np.ones(4), lo, hi, names, 1., 1., 1.)

    def test_recorded_variance_signed_zero_and_default(self):
        current = owners()
        source = subprocess.check_output(["git", "show", BASE+":src/cuts/pion_component_fits.py"], cwd=REPO).decode()
        original = owners(source)
        h = Histogram(np.arange(7), [0., 0., -2., 3., 1., 0., 1., 0.], [0., 4., 9., 0., np.nan, 0., 1., 0.])
        template = Histogram(h.edges, np.ones(8))
        build = current["_build_single_template_fit_inputs"]
        default = build(h, template, 0., 6.)
        anchor = original["_build_single_template_fit_inputs"](h, template, 0., 6.)
        for key in default: np.testing.assert_array_equal(default[key], anchor[key])
        strict = build(h, template, 0., 6., input_policy="recorded_sumw2")
        self.assertEqual(strict["fit_bin_indices"], [1, 2, 6])
        np.testing.assert_array_equal(strict["sigma"], [2., 3., 1.])
        with self.assertRaisesRegex(ValueError, "unknown"):
            build(h, template, 0., 6., input_policy="invented")


@unittest.skipUnless(ARTIFACTS, "caller-supplied authenticated review archives required for data parity")
class ExternalParityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.a = ARTIFACTS

    def compare(self, label, result, bank, prefix, index=0, scale=1., inp=None, multiplicity=None, sigma_moments=None):
        expected_available = bool(np.isfinite(bank[prefix+"_c"][index]).all())
        self.assertEqual(result["available"], expected_available, (label, result["failure_reason"]))
        if not expected_available:
            self.assertTrue(result["failure_reason"].startswith("joint input unavailable:"))
            RECEIPT["comparisons"].append(dict(label=label, status=result["status"], failure=result["failure_reason"],
                reference_state="joint_input_unavailable: unchanged protection or insufficient support", available=False))
            return
        row = dict(label=label, status=result["status"], control_fit_bin_keys=result["control_fit_bin_keys"],
                   signal_fit_bin_keys=result["signal_fit_bin_keys"], control_rank=result["control_rank"],
                   signal_rank=result["signal_rank"], retention_active=result["joint_retention_active"],
                   control_zero=result["control_zero"].tolist())
        for field, reference in (("control_coefficients", "d"), ("kaon_coefficients", "c"), ("D", "D"), ("C", "N")):
            x, y = result[field]/scale, bank[prefix+"_"+reference][index]
            np.testing.assert_allclose(x, y, rtol=2e-10, atol=2e-10, equal_nan=False, err_msg=label+":"+field)
            row[field+"_max_abs_error"] = float(np.max(abs(x-y)))
        np.testing.assert_array_equal(result["control_zero"], bank[prefix+"_zero"][index])
        if inp is not None:
            z = inp["physical_pion"]
            ph = np.where((z["phi"] >= 0) & (z["phi"] < 9), z["phi"], 9)
            mult = np.ones(len(z["w"])) if multiplicity is None else multiplicity["physical_pion"]
            vp = np.bincount(ph*102+z["bins"], weights=z["w"]**2*mult, minlength=1020).reshape(10, 102)
            unsupported = ~result["transfer_supported"][None, :] & (vp > 0)
            unsupported[:, [0, -1]] = False
            np.testing.assert_array_equal(unsupported, bank[prefix+"_unsupported"][index])
            row["unsupported_child_MM_keys"] = np.argwhere(unsupported).tolist()
            centres = (inp["edges"][:-1]+inp["edges"][1:])/2
            lam = np.flatnonzero((centres >= 1.102-1e-12) & (centres < 1.156-1e-12))+1
            row["lambda_integration_supported"] = (~unsupported[:, lam].any(axis=1)).tolist()
            def native_spectrum(pop):
                z = inp[pop]; phi = np.where((z["phi"] >= 0) & (z["phi"] < 9), z["phi"], 9)
                m = np.ones(len(z["w"])) if multiplicity is None else multiplicity[pop]
                ix = phi*102+z["bins"]
                return (np.bincount(ix, weights=z["w"]*m, minlength=1020).reshape(10, 102),
                        np.bincount(ix, weights=z["w"]**2*m, minlength=1020).reshape(10, 102))
            k, vk = native_spectrum("kaon_pre_pion")
            p, vp = native_spectrum("physical_pion")
            lr, _ = native_spectrum("klambda_simc")
            numerator, denominator = result["C"]/scale, result["D"]/scale
            w = np.divide(numerator, denominator, out=np.full(102, np.nan), where=result["transfer_supported"])
            wo = np.where(result["transfer_supported"], w, 0.)
            b = p*wo; b[unsupported] = np.nan
            c = result["kaon_coefficients"]/scale
            sigma_raw = self.a.sg[inp["setting"].lower()+"_native_slots_count_sumw_sumw2"][1, inp["parent"]-1]
            composition = np.divide(sigma_raw, sigma_raw.sum(axis=0), out=np.zeros_like(sigma_raw), where=sigma_raw.sum(axis=0) > 0)
            sv = sigma_raw.sum(axis=0) if sigma_moments is None else sigma_moments
            sf = (sv*composition)/sv[1:-1].sum()*c[4]
            lf = lr/lr[:, 1:-1].sum()*c[3]
            variance = vk+vp*wo**2; variance[unsupported] = np.nan
            projected = dict(K=k, P=p, W=w, B=b, Y=k-b, Sfit=sf, Lfit=lf,
                             Liso=k-b-sf, Siso=k-b-lf, Vcount=variance)
            for name, x in projected.items():
                y = bank[prefix+"_"+name][index]
                np.testing.assert_array_equal(np.isfinite(x), np.isfinite(y), err_msg=label+":"+name+":support")
                good = np.isfinite(y)
                np.testing.assert_allclose(x[good], y[good], rtol=2e-10, atol=2e-10, err_msg=label+":"+name)
                row[name+"_max_abs_error"] = float(np.max(abs(x[good]-y[good]), initial=0.))
        RECEIPT["comparisons"].append(row)

    def test_all_parents_four_models(self):
        for parent in self.a.parents:
            key = parent["setting"]+"_"+str(parent["parent"])
            inp = self.a.inputs(key); built = self.a.build(inp)
            bank = self.a.npz(RELEASE, "results/cohort_"+key+".npz")
            for model in ("nominal_1.0", "W01", "W11", "L27"):
                with self.subTest(parent=key, model=model):
                    result = self.a.call(inp, built, model)
                    self.compare(key+":"+model, result, bank, model, inp=inp)
                    ref, design = self.a.independent_signal(inp, built, model)
                    self.assertEqual(ref["status"], result["status"])
                    self.assertEqual(design["fit_bins"], result["signal_fit_bin_keys"])
                    self.assertEqual(ref["matrix_diagnostics"]["weighted_design_effective_rank"], result["signal_rank"])
                    self.assertEqual(ref["joint_retention_active"], result["joint_retention_active"])
                    self.assertEqual(design["names"], result["signal_free_names"])
                    for candidate_key, reference_value in (("joint_objective", ref["joint_objective"]),
                                                            ("physical_objective", ref["fit_metrics"]["chi2"])):
                        np.testing.assert_allclose(result[candidate_key], reference_value, rtol=2e-10, atol=2e-10)
                        RECEIPT["comparisons"][-1][candidate_key+"_abs_error"] = abs(result[candidate_key]-reference_value)

    def test_all_nominal_equivalent_units_and_unchanged_defaults(self):
        anchor = owners(self.a.reference_source)
        for parent in self.a.parents:
            key = parent["setting"]+"_"+str(parent["parent"])
            inp = self.a.inputs(key); built = self.a.build(inp)
            bank = self.a.npz(RELEASE, "results/cohort_"+key+".npz")
            for scale in (.001, 1., 1000.):
                result = self.a.call(inp, built, scale=scale)
                self.compare(key+":nominal:units:"+str(scale), result, bank, "nominal_1.0", scale=scale, inp=inp)
            hs, sh, _, _ = built
            for kind, pop in (("pion", "physical_pion"), ("kaon", "kaon_pre_pion")):
                config = inp["f"]["diagnostics"][kind]
                equal_tree(stage_call(self.a.current, hs[pop], sh, config, kind), stage_call(anchor, hs[pop], sh, config, kind))
            equal_tree(self.a.independent_signal(inp, built, "nominal_1.0", self.a.current),
                       self.a.independent_signal(inp, built, "nominal_1.0", anchor))
            RECEIPT.setdefault("exact_default_parity_parents", []).append(key)

    def test_complete_source_supported_unit_regression(self):
        key = "Center_highe_3"; inp = self.a.inputs(key)
        bank = self.a.npz(RELEASE, "results/regression_"+key+".npz")
        order = self.a.schedule["source_order"]
        rng = np.random.default_rng(202612040701); sg_rng = np.random.default_rng(202612040702)
        ids = {}
        for n in ("physical_pion", "kaon_pre_pion"):
            z = inp[n]
            _, ids[n] = np.unique(np.rec.fromarrays([z["source"], z["tree"], z["entry"]], names=["source", "tree", "entry"]), return_inverse=True)
        for row in self.a.schedule["schedule"]:
            sizes = row["source_sizes"] | row["unique_source_tree_entry"]
            subseed = int(sg_rng.integers(0, 2**63))
            # DRAW_SCHEDULE retains historical Task 2 subseeds. Corrected
            # run.py owns the new 202612040701/702 streams; rows bind sizes
            # and source order only, not the old recorded subseed.
            if row["parent"] == key: break
            for _ in range(128):
                for n in order: rng.poisson(1, sizes[n])
        one = {n: np.ones(len((inp["simc"][n] if n in candidate.PIONS else inp[n])["w"]), dtype=np.int64) for n in order}
        native = self.a.sg["center_highe_native_slots_count_sumw_sumw2"][:, 2].sum(axis=1)
        rv, r2 = native[1:]
        rate = np.divide(rv**2, r2, out=np.zeros_like(rv), where=r2 > 0)
        factor = np.divide(r2, rv, out=np.zeros_like(rv), where=rv > 0)
        srng = np.random.default_rng(subseed)
        for draw in range(-1, 128):
            if draw < 0:
                modes = [("nominal", one, rv, r2)]
            else:
                pair = {}
                for n in order:
                    q = rng.poisson(1, sizes[n]); pair[n] = q[ids[n]] if n in ids else q
                sm = srng.poisson(rate)
                u3 = {n: pair[n] if n in ("physical_pion", "kaon_pre_pion") else one[n] for n in order}
                modes = [("U3", u3, rv, r2), ("U5", pair, sm*factor, sm*factor**2)]
            for mode, mult, sv, sv2 in modes:
                built = self.a.build(inp, mult, (sv, sv2))
                for scale in (.001, 1., 1000.):
                    result = self.a.call(inp, built, scale=scale)
                    prefix = mode+"_"+str(scale)
                    self.compare(key+":"+prefix+":"+str(draw), result, bank, prefix,
                                 index=max(draw, 0), scale=scale, inp=inp, multiplicity=mult, sigma_moments=sv)
                    if mode == "U5" and draw in (62, 103):
                        slot = 34 if draw == 62 else 36
                        self.assertEqual(result["D"][slot], 0.)
                        self.assertFalse(result["transfer_supported"][slot])
                        RECEIPT.setdefault("exact_zero_witnesses", []).append(dict(draw=draw, mm=slot, scale=scale,
                            value=float(result["D"][slot]), children=RECEIPT["comparisons"][-1]["unsupported_child_MM_keys"],
                            lambda_supported=RECEIPT["comparisons"][-1]["lambda_integration_supported"]))
            if draw % 16 == 15: print("matched unit regression completed draw", draw, flush=True)

    def test_positive_small_and_failure_states(self):
        inp, mult, sv, sv2 = self.a.draw_at("Center_lowe_2", 59)
        bank = self.a.npz(RELEASE, "results/cohort_Center_lowe_2.npz")
        fluctuated = self.a.build(inp, mult, (sv, sv2))
        for scale in (.001, 1., 1000.):
            result = self.a.call(inp, fluctuated, scale=scale)
            self.compare("Center_lowe_2:U5:59:positive:"+str(scale), result, bank, "U5_1.0",
                         index=59, scale=scale, inp=inp, multiplicity=mult, sigma_moments=sv)
            self.assertGreater(float(result["D"][54]), 0.)
            self.assertTrue(result["transfer_supported"][54])
            RECEIPT.setdefault("positive_small_witness", []).append(dict(parent="Center_lowe_2", draw=59, mm=54,
                scale=scale, denominator=float(result["D"][54]/scale)))
        built = self.a.build(inp)
        hs, sh, lh, sg = built
        pars = self.a.parameters(inp, "nominal_1.0")
        for name, shapes, hyperon, sigma in (("missing_sigma", sh, lh, None),
                                           ("signal_rank", sh, sg, sg),
                                           ("dependent_pion_signal", {n: sh["pi_n"] for n in candidate.PIONS}, lh, sg)):
            r = candidate.fit_joint_d(hs["physical_pion"], hs["kaon_pre_pion"], shapes, hyperon, sigma,
                                      owners=self.a.current, **pars)
            self.assertFalse(r["available"], name)
            RECEIPT.setdefault("failure_states", []).append(dict(case=name, status=r["status"], reason=r["failure_reason"]))
        no_prior = deepcopy(pars)
        no_prior["pion_config"]["fit_mode"] = "staged_plus_joint"
        r = candidate.fit_joint_d(hs["physical_pion"], hs["kaon_pre_pion"],
            {n: sh["pi_n"] for n in candidate.PIONS}, lh, sg, owners=self.a.current, **no_prior)
        self.assertEqual(r["failure_reason"], "rank-deficient control design")
        self.assertEqual(r["status"], "rank_deficient")
        RECEIPT.setdefault("failure_states", []).append(dict(case="control_rank", status=r["status"], reason=r["failure_reason"]))
        bad = sg.Clone("incompatible"); bad.edges[1] += .0001
        r = candidate.fit_joint_d(hs["physical_pion"], hs["kaon_pre_pion"], sh, lh, bad, owners=self.a.current, **pars)
        self.assertIn("geometry", r["failure_reason"])
        empty = hs["physical_pion"].Clone("no_variance"); empty.variances.fill(0.)
        r = candidate.fit_joint_d(empty, hs["kaon_pre_pion"], sh, lh, sg, owners=self.a.current, **pars)
        self.assertFalse(r["available"])
        self.assertIn("no supported control variance", r["failure_reason"])


def main():
    global ARTIFACTS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifact-root", type=Path)
    parser.add_argument("--operand-root", action="append", type=Path, default=[])
    parser.add_argument("--receipt", type=Path)
    args, remaining = parser.parse_known_args()
    if args.artifact_root:
        ARTIFACTS = Artifacts([args.artifact_root, *args.operand_root])
        # unittest's decorator is evaluated on import; explicit external opt-in.
        ExternalParityTests.__unittest_skip__ = False
    suite = unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__])
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    RECEIPT.update(tests=result.testsRun, failures=len(result.failures), errors=len(result.errors),
                   skips=[str(reason) for _, reason in result.skipped])
    if args.receipt:
        with args.receipt.open("x", encoding="utf-8") as handle:
            json.dump(RECEIPT, handle, indent=2, allow_nan=False)
            handle.write("\n")
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
