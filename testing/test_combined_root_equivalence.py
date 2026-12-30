"""Deterministic reader/evidence fixtures. Genuine ROOT tests are optional."""

import ast
import codecs
import copy
import ctypes
import errno
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import platform
import shutil
import struct
import stat
import subprocess
import sys
import tempfile
import textwrap
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import Mock, patch
import zipfile
from contextlib import contextmanager, nullcontext, redirect_stdout

import check_combined_root_equivalence as checker
import combined_root_equivalence as core
import run_combined_root_equivalence as owner


HAS_NUMPY = importlib.util.find_spec("numpy") is not None and importlib.util.find_spec("scipy") is not None
HAS_ROOT = importlib.util.find_spec("ROOT") is not None
SCHEMA = [{"branch": "value", "leaf": "value", "branch_title": "value/L", "leaf_title": "value",
           "type": "Long64_t", "fixed_length": 1, "count": None}]
LIMITS = {"max_entries": 100, "max_row_bytes": 256, "memory_bytes": 1 << 30,
          "max_file_bytes": 64 << 20, "timeout_seconds": 30}
TIMING = (b"First,Last,Bunch,Offset,Skip,Windows,Peak\n"
          b"1,5,4,0.1,1,8,0\n3,3,4,0.2,2,12,0 # overrides the first row\n"
          b"8017,8017,4,0,1,4,0\n")


class FakeTree:
    def __init__(self, rows, name, backing=()):
        self.rows, self.name, self.backing = rows, name, backing
        self.member = 0

    def GetEntries(self):
        return len(self.rows)

    def GetName(self):
        return self.name

    def InheritsFrom(self, kind):
        return kind == "TTree"

    def GetEntry(self, row):
        self.LoadTree(row)
        self.row = row
        return 1

    def LoadTree(self, row):
        if self.backing:
            for self.member, (path, length) in enumerate(self.backing):
                if row < length:
                    self.path = path
                    return row
                row -= length
            return -1
        return row

    def GetTree(self):
        return self

    def GetTreeNumber(self):
        return self.member

    def GetCurrentFile(self):
        return SimpleNamespace(GetName=lambda: str(self.path))

    def GetLeaf(self, name):
        return self


class FakeBuffers:
    def Add(self, leaf, width):
        self.tree = leaf

    def Hex(self, bound):
        return struct.pack("<Iq", 1, self.tree.rows[self.tree.row]).hex()


def member(path, run, identity):
    return {"path": str(path), "run": run, "identity": identity, "aliases": [str(path)]}


def fixture(directory):
    from background_config import joint_d_colleague_configuration

    source = {"kind": "fixture", "pins": checker.PINS, "commit": "a" * 40, "attempt": "b" * 32,
              "request_sha256": "c" * 64, "seed": 1, "limits": LIMITS}
    binding = core.digest(source)
    cohort = {"data": {"selected": [1, 2, 3], "listed": [4, 1, 2, 3], "excluded": [4]},
              "dummy": {"selected": [8017], "listed": [8017], "excluded": []}}
    roles = {}
    for role in checker.ROLES:
        sample = role.split("_")[1]
        roles[role] = []
        for run in cohort[sample]["selected"]:
            path = directory / f"{role}-{run}"
            path.write_text(f"fixture {role} {run}", encoding="utf-8")
            roles[role].append(member(path, run, core.file_identity(path)))
    files = {role: {"size": 25, "sha256": core.digest(role)} for role in checker.ROLES}
    timing_path = directory / "timing.csv"
    timing_path.write_bytes(TIMING)
    support_ids = {"timing.csv": core.file_identity(timing_path)}
    contents = {"timing.csv": TIMING.hex()}
    projection = joint_d_colleague_configuration(owner.context(), "Left")["scientific_configuration"]
    support = {"binding": binding, "identities": support_ids, "contents": contents,
               "contents_sha256": core.digest(contents), "kaon_timing_projection": projection,
               "pid_lookup_order": cohort["data"]["selected"]}
    inputs = {"binding": binding, "cohort": cohort, "files": files, "support": support_ids,
              "backing": {role: [{"run": row["run"], "identity": row["identity"]} for row in rows]
                          for role, rows in roles.items()}}
    index = {}
    native, portable = (dict(binding=binding, side=side, pid=pid, cwd_identity=core.digest(pid), trees={},
                             files=copy.deepcopy(files), peak_rss_bytes=100,
                             charge_inputs_sha256=core.digest({"support": support_ids, "cohort": cohort}),
                             landlock_abi=None)
                        for side, pid in (("native", 11), ("portable", 44)))
    native["members"] = {}
    native["member_schema_sha256"] = {}
    populations = {"native": {}, "portable": {}}
    for label in checker.TREES:
        role, name = label.split("/")
        selected = roles[role]
        lengths = [2, 0, 2] if role.endswith("_data") else [1]
        spans, start = [], 0
        for occurrence, (item, length) in enumerate(zip(selected, lengths)):
            spans.append({"run": item["run"], "occurrence": occurrence, "length": length, "start": start,
                          "tree": name, "local_start": 0, "source": item["identity"]["sha256"]})
            start += length
        index[label] = {"schema": SCHEMA, "spans": spans}
        native["members"][label] = [span["occurrence"] for span in spans if span["length"]]
        native["member_schema_sha256"][label] = [core.digest(SCHEMA) for _ in spans]
        rows = [2 ** 60 + k for k in range(start)]
        views = {"prompt_noRF": (0,), "random_noRF": tuple(range(1, start)), "prompt_RF": (0,), "random_RF": ()} if (
            name == checker.KAON) else {"control": range(start)}
        for side in (native, portable):
            physical = side["side"] == "native"
            backing = [(row["path"], length) for row, length in zip(selected, lengths) if length]
            tree = FakeTree(rows.copy(), name, backing if physical else ())
            with patch.object(core, "schema_of", return_value=SCHEMA):
                result, keys = core.observe_tree(SimpleNamespace(CombinedROOTRow=FakeBuffers), tree, SCHEMA, spans,
                                                 views, role, name, LIMITS, physical=physical, files=selected)
            side["trees"][label] = result
            populations[side["side"]].update({f"{label}/{view}": rows for view, rows in keys.items()})
    charge = {}
    for sample, decision in cohort.items():
        runs = decision["selected"]
        tokens = [" ".join([value] * len(runs)) for value in ("1", "0", ".5", ".25", "10", "-2")]
        payload = "\n".join([*tokens, " ".join(map(str, runs))]) + "\n"
        charge[sample] = {"payload": payload, "total_formatted": f"{len(runs):.3f}\n0.00000\n",
                          "total": len(runs), "error": 0.0, "efficiency": [.5] * len(runs),
                          "efficiency_errors": [.25] * len(runs)}
    charge.update(factors={"normfac_data": 1/3, "normfac_dummy": 1/4.8579},
                  data_graph={"efficiency": [.5] * 3, "errors": [.25] * 3, "absolute_errors": [.125] * 3},
                  pid_log_diagnostics_sha256=core.digest([]))
    for side in (native, portable):
        side.update(index_sha256=core.digest(index), charge=copy.deepcopy(charge),
                    draw=core.draw_record(populations[side["side"]], seed=1),
                    timing=core.timing_records(timing_path, {"context": owner.context(), "cohort": cohort,
                                                            "support": support_ids}, charge["factors"]))
    backing_labels = sorted(["timing.csv", *checker.ROLES, *(
        f"{role}/{row['run']}" for role, rows in roles.items() for row in rows)])
    worker_ids = {"native": 11, "portable": 44, "negative": 66}
    access = {side: {"binding": binding, "side": side, "unexpected": [], "traced_opens": 30,
                    "trace_sha256": core.digest(side), "exit_code": 0, "facility": "fixture",
                    "pid": worker_ids[side], "cwd_identity": core.digest(worker_ids[side]), "landlock_abi": None,
                    "combined_reads": list(checker.ROLES) if side != "negative" else [],
                    "upstream_reads": backing_labels if side == "native" else [],
                    "support_reads": ["timing.csv"] if side == "portable" else [],
                    "denied_control": side == "negative", "control_input": "kaon_data/1" if side == "negative" else None}
              for side in ("native", "portable", "negative")}
    preservation = dict(binding=binding, before=core.digest(1), after=core.digest(1), errors=[])
    return dict(zip(("source", "inputs", "native", "portable", "index", "access", "preservation", "support"),
                    (source, inputs, native, portable, index, access, preservation, support)))


def make_zip(path, records, *, omitted=None, broken_member=None):
    raw = {f"{name}.json": core.encode(record) for name, record in records.items() if name != omitted}
    manifest = {"schema": checker.FORMAT, "files": {name: {
        "size": len(data), "sha256": hashlib.sha256(data).hexdigest()} for name, data in raw.items()}}
    with zipfile.ZipFile(path, "x") as archive:
        archive.writestr("manifest.json", core.encode(manifest))
        for name, data in raw.items():
            archive.writestr(name, data if name != broken_member else data + b" ")


@unittest.skipUnless(HAS_NUMPY, "NumPy/SciPy required by the actual selection and draw owners")
class Observations(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name).resolve()
        owner.add_source_paths()

    def test_reference_only_and_naive_identity(self):
        import numpy as np
        from apply_cuts import original_skim_entry
        from joint_d_statistics import shared_event_draw

        file = owner.REPO / "src/cuts/rand_sub.py"
        parsed = ast.parse(file.read_bytes())
        scoped = ast.Module(body=[node for node in parsed.body if isinstance(node, ast.FunctionDef)
                                 and node.name == "_joint_d_merged_trees"], type_ignores=[])

        class File:
            def Get(self, name):
                return FakeTree([1], name)

            def Close(self):
                pass

        scope = {"_open_joint_d_root": lambda *_: File()}
        exec(compile(scoped, str(file), "exec"), scope)
        with self.assertRaisesRegex(ValueError, "ordinary merged chain"):
            scope["_joint_d_merged_trees"](File(), self.root, ["1"], "kaon", [checker.KAON], "test", lambda *_: None)
        indirect = SimpleNamespace(LoadTree=lambda _: -1, GetTree=lambda: None,
                                   GetCurrentFile=lambda: None, GetName=lambda: checker.KAON)
        with self.assertRaisesRegex(ValueError, "original event identity unavailable"):
            original_skim_entry(indirect, 0)

        def population(source, entry):
            return dict(source=[source], tree=[checker.KAON], entry=[entry], w=[1])

        original = dict(noRF=population("original", 7), RF=population("original", 7))
        naive = {**original, "RF": population("combined", 0)}
        exact, replaced = (shared_event_draw(p, np.random.default_rng(1)) for p in (original, naive))
        self.assertEqual([exact[key].tolist() for key in original], [[2], [2]])
        self.assertEqual([replaced[key].tolist() for key in original], [[1], [2]])

    def test_profile_and_real_run_and_charge_validators(self):
        from background_config import joint_d_colleague_configuration, validate_joint_d_charge_result

        row = joint_d_colleague_configuration(owner.context(), "Left")
        self.assertEqual(row["scientific_projection_sha256"], checker.PINS["projection"])
        config = row["scientific_configuration"]
        plain = self.root / "Q4p4W2p74left_lowe"
        dummy = self.root / "Q4p4W2p74left_lowe_dummy"
        plain.write_text("\n".join(map(str, [1, *reversed(config["data_runs"])])))
        dummy.write_text("\n".join(map(str, config["dummy_runs"])))
        result = core.read_cohort(owner.context(), {"data": str(plain), "dummy": str(dummy)}, 32, 8017)
        self.assertEqual(result["data"]["selected"], config["data_runs"])
        self.assertEqual(result["data"]["excluded"], [1])
        with self.assertRaisesRegex(ValueError, "missing/skipped"):
            validate_joint_d_charge_result("1 2", "data", "1 2\n0 0\n.5\n0 0\n1 2\n1 2\n1 2\n")
        with self.assertRaisesRegex(ValueError, "contributor mismatch"):
            validate_joint_d_charge_result("1 2", "data", "1 2\n0 0\n.5 .5\n0 0\n1 2\n1 2\n2 1\n")
        with self.assertRaisesRegex(ValueError, "identity mismatch"):
            core.read_cohort(owner.context(), {"data": str(self.root / "Q4p4W2p74left_highe_wrong")}, 32, 8017)

    def test_independent_rows_refuse_lost_local_entry_and_changed_value(self):
        original = self.root / "original"
        original.write_bytes(b"a")
        row = member(original, 1, core.file_identity(original))
        name, role = checker.KAON, "kaon_data"
        spans = [{"run": 1, "occurrence": 0, "start": 0, "length": 3, "local_start": 0,
                  "source": row["identity"]["sha256"], "tree": name}]
        root = SimpleNamespace(CombinedROOTRow=FakeBuffers)
        with patch.object(core, "schema_of", return_value=SCHEMA):
            measured, _ = core.observe_tree(root, FakeTree([1, 2, 3], name), SCHEMA, spans, {"prompt": [0, 2]},
                                            role, name, LIMITS)
            modified, _ = core.observe_tree(root, FakeTree([1, 7, 3], name), SCHEMA, spans, {"prompt": [0, 2]},
                                            role, name, LIMITS)
            self.assertEqual(measured["views"], modified["views"])
            self.assertNotEqual(measured["content"], modified["content"])
            with patch("apply_cuts.original_skim_entry", return_value=(str(original), name, 0)):
                with self.assertRaisesRegex(ValueError, "physical entry mismatch"):
                    core.observe_tree(root, FakeTree([1, 2, 3], name, [(original, 3)]), SCHEMA, spans, {},
                                      role, name, LIMITS, physical=True, files=[row])

    def test_relocated_complete_offline_packet_and_mutations(self):
        records = fixture(self.root)
        records["check"] = checker.check_observations(*records.values())
        self.assertEqual(records["check"]["equivalence"], "FIXTURE PASS")
        records["status"] = {"binding": core.digest(records["source"]), "status": "complete", "exit_code": 0,
                             "first_failure": None, "last_durable_stage": "compared", "secondary_errors": [],
                             "children": {"native": 0, "portable": 0, "negative": 0}, "unknowns": []}
        original = self.root / "return.zip"
        make_zip(original, records)
        target = self.root / "relocated"
        target.mkdir()
        relocated = original.rename(target / original.name)
        receipt = {**core.file_identity(relocated), "status": "complete", "exit_code": 0}
        self.assertEqual(checker.check_zip(relocated, receipt)["logical_trees"], 6)
        with self.assertRaisesRegex(ValueError, "contradictory external"):
            checker.check_zip(relocated, {**receipt, "exit_code": 1})
        with self.assertRaisesRegex(ValueError, "contradictory external"):
            checker.check_zip(relocated, {**receipt, "exit_code": False})
        for index, status in enumerate(({"unknowns": ["upstream isolation"]},
                                       {"children": {"native": 0, "portable": False, "negative": 0}})):
            contradicted = copy.deepcopy(records)
            contradicted["status"].update(status)
            invalid = target / f"contradicted{index}.zip"
            make_zip(invalid, contradicted)
            with self.assertRaisesRegex(ValueError, "contradictory complete status"):
                checker.check_zip(invalid)
        for index, kwargs in enumerate((dict(omitted="index"), dict(broken_member="index.json"))):
            corrupt = target / f"corrupt{index}.zip"
            make_zip(corrupt, records, **kwargs)
            with self.assertRaises(ValueError):
                checker.check_zip(corrupt)

    def test_offline_refusals(self):
        records = fixture(self.root)
        tree = checker.TREES[0]
        cases = (
            ("native", lambda obj: obj["members"].update({tree: [2, 0]})),
            ("native", lambda obj: obj["members"].update({tree: [0, 0]})),
            ("portable", lambda obj: obj["trees"][tree]["schema"].pop()),
            ("portable", lambda obj: obj["trees"][tree]["content"].update(sha256="d" * 64)),
            ("index", lambda obj: obj[tree]["spans"][1].update(local_start=1)),
            ("index", lambda obj: obj[tree]["spans"][1].update(start=1)),
            ("portable", lambda obj: obj["draw"].update(seed=2)),
            ("portable", lambda obj: obj["draw"]["views"][obj["draw"]["order"][0]].update(sha256="e" * 64)),
            ("portable", lambda obj: obj["charge"]["data"].update(payload="1 2")),
            ("access", lambda obj: obj["portable"]["unexpected"].append("upstream")),
            ("access", lambda obj: obj["negative"].update(denied_control=False)),
            ("access", lambda obj: obj["portable"].update(exit_code=-9)),
            ("access", lambda obj: obj["portable"].update(facility="unverified")),
            ("source", lambda obj: obj.update(kind="genuine")),
            ("preservation", lambda obj: obj.update(after="f" * 64)),
            ("inputs", lambda obj: obj["files"].pop("kaon_dummy")),
            ("portable", lambda obj: obj["files"].update(kaon_data={"sha256": "f" * 64, "size": 25})),
        )
        for index, (key, mutate) in enumerate(cases):
            with self.subTest(index=index, key=key):
                changed = copy.deepcopy(records)
                mutate(changed[key])
                with self.assertRaises((ValueError, KeyError)):
                    checker.check_observations(*changed.values())

    def test_coordinated_charge_and_normalization_contradictions(self):
        records = fixture(self.root)
        mutations = (
            (lambda row: row["data"].update(total=77., error=.3, total_formatted="77.000\n0.30000\n"), "charge totals"),
            (lambda row: row["dummy"].update(error=.3, total_formatted="1.000\n0.30000\n"), "charge totals"),
            (lambda row: row["factors"].update(normfac_data=.13, normfac_dummy=.17), "experimental normalization"),
            (lambda row: row["factors"].update(normfac_dummy=1.), "experimental normalization"),
            (lambda row: row["data"].update(total=True, total_formatted="1.000\n0.00000\n"), "charge totals"),
        )
        for change, message in mutations:
            with self.subTest(message=message):
                changed = copy.deepcopy(records)
                for side in ("native", "portable"):
                    change(changed[side]["charge"])
                with self.assertRaisesRegex(ValueError, message):
                    checker.check_observations(*changed.values())

    @unittest.skipUnless(importlib.util.find_spec("pandas"), "pandas required by frozen charge CLI")
    def test_charge_verification_uses_launcher_formatted_totals(self):
        records = fixture(self.root)
        charge = records["native"]["charge"]
        values = ["0.2102", "0.3304", "0.4906"]
        errors = ["0.03", "0.07", "0.11"]
        lines = charge["data"]["payload"].splitlines()
        lines[0], lines[1] = " ".join(values), " ".join(errors)
        charge["data"]["payload"] = "\n".join(lines) + "\n"
        resolver = SimpleNamespace(Root=lambda caller: SimpleNamespace(UTILPATH="fixture", LTANAPATH="fixture"))
        with patch.dict(sys.modules, {"ltsep": resolver}):
            formatted, scope = core.owner_script(owner.REPO / "src/setup/calcTotalEffectiveCharge.py",
                                                 [lines[0], lines[1]])
        total = float(scope["tot_eff_charge"])
        charge["data"].update(total=total, error=float(scope["tot_eff_charge_err"]), total_formatted=formatted)
        charge["factors"]["normfac_data"] = 1 / float(formatted.splitlines()[0])
        checker.check_charge(charge, records["inputs"]["cohort"])
        charge["factors"]["normfac_data"] = 1 / total
        with self.assertRaisesRegex(ValueError, "experimental normalization"):
            checker.check_charge(charge, records["inputs"]["cohort"])

    def test_coordinated_draw_counts_and_isolation_contradictions(self):
        records = fixture(self.root)
        for shift in (1, records["native"]["draw"]["unique_keys"]):
            changed = copy.deepcopy(records)
            for side in ("native", "portable"):
                changed[side]["draw"]["unique_keys"] -= shift
                changed[side]["draw"]["shared_occurrences"] += shift
            with self.assertRaisesRegex(ValueError, "draw membership contradicts"):
                checker.check_observations(*changed.values())
        changed = copy.deepcopy(records)
        for side in ("native", "portable"):
            groups = changed[side]["draw"]["view_multiplicities"]
            groups[0]["views"][0][1] += 1
            changed[side]["draw"]["shared_occurrences"] += groups[0]["keys"]
        with self.assertRaisesRegex(ValueError, "draw membership contradicts selected view"):
            checker.check_observations(*changed.values())

        negatives = (("negative", {"combined_reads": list(checker.ROLES)}),
                     ("portable", {"denied_control": True}),
                     ("native", {"combined_reads": [*checker.ROLES, checker.ROLES[0]]}),
                     ("portable", {"traced_opens": 1}),
                     ("negative", {"control_input": "kaon_dummy/8017"}),
                     ("negative", {"pid": records["native"]["pid"]}),
                     ("negative", {"trace_sha256": records["access"]["native"]["trace_sha256"]}),
                     ("portable", {"cwd_identity": core.digest("foreign")}),
                     ("portable", {"exit_code": False}),
                     ("portable", {"support_reads": []}),
                     ("native", {"upstream_reads": ["unapproved/1"]}))
        for side, mutation in negatives:
            with self.subTest(side=side, mutation=mutation):
                changed = copy.deepcopy(records)
                changed["access"][side].update(mutation)
                with self.assertRaisesRegex(ValueError, "access|isolation"):
                    checker.check_observations(*changed.values())

    def test_pion_timing_matches_frozen_last_row_and_is_distinct(self):
        records = fixture(self.root)
        timing = records["native"]["timing"]
        source = (owner.REPO / "src/cuts/rand_sub.py").read_text(encoding="utf-8")
        start = source.index("    TimingCutf = open(TimingCutFile)")
        stop = source.index('    sys.path.append("normalize")', start)
        scope = {"TimingCutFile": "fixture", "open": lambda _: io.StringIO(TIMING.decode()),
                 "run": 3, "inpDict": owner.context(), "phi_setting": "Left"}
        with redirect_stdout(io.StringIO()):
            exec(compile(textwrap.dedent(source[start:stop]), "rand_sub timing fixture", "exec"), scope)
        self.assertEqual(timing["pion"]["n_windows"], scope["pion_nWindows"])
        self.assertEqual(timing["kaon"]["n_windows"], scope["nWindows"])
        self.assertEqual(timing["pion"]["matching_lines"], [2, 3])
        self.assertEqual(timing["pion"]["selected_row"]["line"], 3)
        self.assertEqual(timing["pion"]["run"], 3)
        self.assertNotEqual(timing["kaon"]["n_windows"], timing["pion"]["n_windows"])
        self.assertEqual(core.pion_timing_from_table(TIMING, 8017)["n_windows"], 4.)
        reordered = copy.deepcopy(records["inputs"]["cohort"])
        reordered["data"]["selected"] = [3, 1, 2]
        observed = core.timing_records(self.root / "timing.csv", {
            "context": owner.context(), "cohort": reordered, "support": records["inputs"]["support"]},
            records["native"]["charge"]["factors"])
        self.assertEqual((observed["pion"]["run"], observed["pion"]["n_windows"]), (2, 8.))
        with self.assertRaisesRegex(ValueError, "no pion timing"):
            core.pion_timing_from_table(TIMING, 9000)
        with self.assertRaisesRegex(ValueError, "invalid pion timing"):
            core.pion_timing_from_table(TIMING.replace(b",2,12,", b",2,0,"), 3)
        with self.assertRaisesRegex(ValueError, "invalid pion timing table line"):
            core.pion_timing_from_table(TIMING + b"unparseable\n", 3)

        for change in ("same-kaon-value", "missing-pion", "wrong-row", "wrong-coefficient", "rehash-table"):
            with self.subTest(change=change):
                changed = copy.deepcopy(records)
                if change == "rehash-table":
                    data = TIMING.replace(b",2,12,", b",2,16,")
                    changed["support"]["contents"]["timing.csv"] = data.hex()
                    changed["support"]["contents_sha256"] = core.digest(changed["support"]["contents"])
                    changed["inputs"]["support"]["timing.csv"]["sha256"] = hashlib.sha256(data).hexdigest()
                    for side in ("native", "portable"):
                        changed[side]["charge_inputs_sha256"] = core.digest({
                            "support": changed["inputs"]["support"], "cohort": changed["inputs"]["cohort"]})
                else:
                    for side in ("native", "portable"):
                        row = changed[side]["timing"]
                        if change == "same-kaon-value":
                            row["pion"]["n_windows"] = row["kaon"]["n_windows"]
                        elif change == "missing-pion":
                            del row["pion"]
                        elif change == "wrong-coefficient":
                            row["pion"]["random_coefficients"]["dummy"] = 1
                        else:
                            row["pion"]["selected_row"]["line"] = 2
                with self.assertRaisesRegex(ValueError, "timing evidence contradicts"):
                    checker.check_observations(*changed.values())


class NativeCohort(unittest.TestCase):
    def test_native_job_binds_admitted_runs_at_production_observer(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            with patch.object(sys, "path", sys.path.copy()):
                owner.add_source_paths()
                self.check_native_job(root)

    def check_native_job(self, root):
        from background_config import joint_d_colleague_configuration

        util, analysis, combined, skim, volatile, package = (root / name for name in
            ("util", "analysis", "combined", "skim", "volatile", "ltsep"))
        for directory in (util, analysis, combined, skim, volatile, package):
            directory.mkdir()
        caller = dict(ANATYPE="Kaon", LTANAPATH=str(analysis), UTILPATH=str(util), OUTPATH=str(combined),
                      SKIMPATH=str(skim), VOLATILEPATH=str(volatile))
        expected = joint_d_colleague_configuration(owner.context(), "Left")["scientific_configuration"]
        data, dummy = expected["data_runs"], expected["dummy_runs"]
        for sample, path in owner.cohort_paths(util).items():
            path.parent.mkdir(parents=True, exist_ok=True)
            runs = expected[f"{sample}_runs"]
            path.write_text(" ".join(map(str, [98701, *reversed(runs)])), encoding="utf-8")
            for species in ("kaon", "pion"):
                (combined / f"Left_{species}_Analysed_{sample.capitalize()}_{owner.KINEMATICS}.root").touch()
                for run in runs:
                    (skim / f"{species}_{run}_-1_Raw_Data.root").touch()
        for path in (util / "DB/PARAM/Timing_Parameters.csv",
                     util / "scripts/efficiency/OUTPUTS" / owner.EFFICIENCY,
                     analysis / "log" / f"Left_kaon_{data[0]}_{owner.KINEMATICS}.log"):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()

        path = owner.REPO / "src/cuts/rand_sub.py"
        functions = [node for node in ast.parse(path.read_bytes()).body
                     if isinstance(node, ast.FunctionDef) and
                     node.name in {"_joint_d_run_cohort", "_joint_d_source_trees"}]
        self.assertEqual(len(functions), 2)
        rand_sub = ModuleType("rand_sub")
        rand_sub.__dict__.update(caller, _joint_d_skim_directory=lambda: skim)
        exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), rand_sub.__dict__)

        class AtMergedTrees(Exception):
            pass

        # Observe() and the production run lookup are real. Stop at ROOT
        # membership validation, once the production reader has resolved runs.
        merged = rand_sub._joint_d_merged_trees = Mock(side_effect=AtMergedTrees)
        fake_root = SimpleNamespace(TTree=Mock(), TFile=Mock())
        fake_root.TFile.Open.return_value.IsZombie.return_value = False

        class AtPortableJob(BaseException):
            pass

        def run_child(job, directory, *_args, **_kwargs):
            if job["side"] == "portable":
                self.assertNotIn("runNumLeft", job["context"])
                self.assertNotIn("cohort", job)
                self.assertEqual(core.read_cohort(job["context"], job["run_lists"], 32, 8017), admitted)
                raise AtPortableJob
            self.assertEqual(job["context"]["runNumLeft"], " ".join(map(str, data)))
            admitted.update(job["cohort"])
            self.assertEqual(admitted["data"]["excluded"], [98701])
            self.assertEqual(admitted["dummy"]["excluded"], [98701])
            self.assertEqual(dummy, [8017])
            for role, info in job["roles"].items():
                species, sample = role.split("_")
                one_role = {**job, "roles": {role: info}}
                with self.subTest(role=role), self.assertRaises(AtMergedTrees):
                    core.observe(fake_root, one_role, native=True)
                self.assertEqual(merged.call_args.args[2:4], (list(map(str, expected[f"{sample}_runs"])), species))
                no_data = {key: value for key, value in job["context"].items() if key != "runNumLeft"}
                if sample == "dummy":
                    with self.assertRaises(AtMergedTrees):
                        core.observe(fake_root, {**one_role, "context": no_data}, native=True)
                else:
                    for bad in (no_data, {**no_data, "runNumLeft": " ".join(map(str, reversed(data)))},
                                {**no_data, "runNumLeft": " ".join(map(str, [98701, *data[1:]]))}):
                        merged.reset_mock()
                        with self.assertRaisesRegex(ValueError, "analysis and configured run lists differ"):
                            core.observe(fake_root, {**one_role, "context": bad}, native=True)
                        merged.assert_not_called()
                Path(info["export"]).write_bytes(role.encode())
            owner.write_record(directory / "index.json", {})
            return {"index_sha256": core.digest({}),
                    "files": {role: core.file_identity(info["export"]) for role, info in job["roles"].items()},
                    "charge": {sample: {"payload": ""} for sample in admitted}}, {}

        admitted = {}
        commit = "8" * 40
        opening = {"head": commit, "tracking": commit, "branch": "test"}
        calls = {name: caller for name in ("reader", "normalization", "charge", "efficiency")}
        request = root / "spec.json"
        owner.write_record(request, {"schema": checker.FORMAT, "published_commit": commit, "limits": LIMITS,
                                     "combined_dir": str(combined), "skim_dir": str(skim), "charge_skim_dir": str(skim),
                                     "volatile_dir": str(volatile), "runtime_roots": [], "python_paths": [],
                                     "library_paths": [], "strace": "unused"})

        def relocate_fixture_export(source, destination, *, follow_symlinks):
            self.assertFalse(follow_symlinks)
            self.assertTrue(source.is_relative_to(volatile))
            self.assertEqual(source, destination.parent.with_name("native") / destination.name)
            with destination.open("xb") as output:
                output.write(source.read_bytes())

        # Windows only exercises the cohort and byte checks in this fixture.
        # POSIX still exercises the owner's real no-follow hard link.
        link = patch.object(owner.os, "link", side_effect=relocate_fixture_export) if os.name == "nt" else nullcontext()
        with link, patch.dict(sys.modules, {"rand_sub": rand_sub}), patch.dict(os.environ, {"LOGNAME": "fixture"}), \
                patch.multiple(core, load_payload_reader=Mock(), read_root=Mock(), inspect_native=Mock()), \
                patch.multiple(owner, checkout=Mock(return_value=opening),
                               effective_account=Mock(return_value={"name": "fixture", "uid": 17}),
                               reviewed_source=Mock(return_value={name: {"sha256": "a" * 64} for name in (
                                   owner.LOGIN_HELPER, owner.IMPORT_CALLERS["reader"][0],
                                   owner.IMPORT_CALLERS["normalization"][0])}),
                               installed_paths=Mock(return_value=(calls, package)), validate_kaon_callers=Mock(),
                               runtime_configuration=Mock(return_value=({"read_paths": []}, {})),
                               private_identity=Mock(side_effect=lambda path, *_: path.stat()),
                               git=Mock(side_effect=[os.fsencode(owner.REPO), b"https://github.com/trottar/lt_analysis.git",
                                                    f"{commit}\trefs/heads/test".encode()]),
                               run_child=run_child), self.assertRaises(AtPortableJob):
            owner.run_attempt(request, commit)


def trace_open(path, flags, *, target=None, error=None, annotation=""):
    quoted = json.dumps(str(path), ensure_ascii=False)
    descriptor = codecs.escape_encode(os.fsencode(path if target is None else target))[0].decode("ascii")
    result = f"4<{descriptor}{annotation}>" if error is None else f"-1 {error} (fixture)"
    return f"openat(AT_FDCWD, {quoted}, {flags}) = {result}\n".encode()


BOOTSTRAP_FILE = "/etc/pki/tls/openssl.cnf"
BOOTSTRAP_DIR = "/etc/pki/tls/openssl.d"
LIST_DIRECTORY = "O_RDONLY|O_NONBLOCK|O_CLOEXEC|O_DIRECTORY"


class RuntimeMetadataTests(unittest.TestCase):
    @unittest.skipUnless(os.name == "posix", "POSIX strace path and custody fixture")
    def test_root_metadata_refusal_requires_bound_import_evidence(self):
        import importlib.util

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            install = root / "install"
            lib, scratch = install / "lib", root / "scratch"
            source = lib / "ROOT" / "__init__.py"
            package = lib / "ltsep"
            paths = package / "PATH_TO_DIR"
            for directory in (source.parent, paths, scratch):
                directory.mkdir(parents=True)
            cache = Path(importlib.util.cache_from_source(str(source)))
            cache.parent.mkdir()
            config = paths / "fixture.path"
            helper = package / "__init__.py"
            a, d = root / "allow", root / "deny"
            for file in (source, cache, config, helper, a, d):
                file.touch()
            role = owner.imports_role(lib, canonical=True)
            runtime = {"roots": [str(install)], "roles": [role], "python_paths": [str(lib)],
                       "library_paths": [str(lib)], "root_environment": {},
                       "package": {"canonical": str(package)}, "path_config": {"path": str(config)},
                       "interpreter": {"lexical": str(root / "python")}}
            job = {"side": "native", "directory": str(root), "read": [str(a), str(install)], "list": [],
                   "write": str(scratch), "allow": str(a), "deny": str(d), "runtime": runtime, "abi": 6}
            read = trace_open(a, "O_RDONLY")
            deny = trace_open(d, "O_RDONLY", error="EACCES")
            setup = [trace_open(path, "O_PATH|O_CLOEXEC|O_NOFOLLOW") for path in (a, install, scratch)]
            controls = [read, trace_open(d, "O_RDONLY"), *setup, read, deny, deny]
            target = lib / "modules.timestamp"
            call = f'openat(AT_FDCWD, "{target}", O_WRONLY|O_CREAT|O_TRUNC|O_CLOEXEC, 0666)'
            event = (call + " = -1 EROFS (Read-only file system)\n").encode()
            main, secondary = root / "access.23", root / "access.10"
            end = b"+++ exited with 0 +++\n"

            def audit(main_events, secondary_events=None, findings=None):
                main.write_bytes(b"".join([*main_events, end]))
                traces = [main]
                if secondary_events is not None:
                    secondary.write_bytes(b"".join([*secondary_events, end]))
                    traces.append(secondary)
                return owner.imports_audit_traces(traces, job, 23, 65_536, findings)

            def origin(path):
                return {"lexical": str(path), "canonical": str(path)}

            bootstrap = {"pid": 23, "sid": 19, "abi": 6, "socket_and_group_filter": True,
                         "before": [{"state": "readable"}] * 2,
                         "after": [{"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}]}
            detached = {"state": "available"}
            child = {"pid": 23, "sid": 19, "job_sha256": "fixture", "failure": None, "stage": "complete",
                     "start": {"interpreter": runtime["interpreter"]["lexical"], "site_processed": True,
                               "no_bytecode": True}, "root_batch": True, "typed_reader": True,
                     "detached_login": detached, "login_guard": {"guard": owner.LOGIN_HELPER,
                         "detached": detached, "identity_consistent": True, "fallback_used": False}}
            modules = {name: origin(helper) for name in {*owner.IMPORT_MODULES, "background_config",
                       "prompt_trees", "apply_cuts", "joint_d_statistics", "get_eff_charge"}}
            modules["ROOT"] = {**origin(source), "version": "fixture"}
            modules["ltsep"].update(Root=str(helper), Misc=str(helper))
            child["modules"] = modules
            scratch_write = trace_open(scratch / "cache", "O_WRONLY|O_CREAT|O_CLOEXEC")
            for side, module_path in (("native", source), ("relocated", cache)):
                with self.subTest(side=side):
                    job["side"] = child["side"] = side
                    stage = "rand_sub" if side == "native" else "getRunNumbers"
                    modules[stage] = origin(helper)
                    opens = [trace_open(path, "O_RDONLY") for path in (module_path, helper, config)]
                    events = [*controls, *opens, scratch_write]
                    annotation = b"AT_FDCWD<" + os.fsencode(root) + b">"
                    permuted = event.replace(b"AT_FDCWD", annotation).replace(
                        b"O_WRONLY|O_CREAT|O_TRUNC|O_CLOEXEC", b"O_TRUNC|O_CLOEXEC|O_WRONLY|O_CREAT")
                    baseline = audit(events, [])
                    findings = {}
                    result = audit([*events, event], [], findings) if side == "native" else audit(events, [permuted], findings)
                    self.assertNotEqual(result["trace_sha256"], baseline["trace_sha256"])
                    refusal = result.pop("root_metadata_write")
                    self.assertEqual(result.pop("root_metadata_library"), lib)
                    self.assertEqual(refusal, {"count": 1, "trace": main.name if side == "native" else secondary.name,
                                               "line": len(events) + 1 if side == "native" else 1,
                                               "reason": "root_modules_timestamp", "errno": "EROFS",
                                               "binding": "provisional"})
                    self.assertEqual(result, {**baseline, "trace_sha256": result["trace_sha256"]})
                    result["root_metadata_write"] = refusal
                    result["root_metadata_library"] = lib
                    for substituted in (
                        {**child, "modules": {**modules, "ROOT": {**origin(helper), "version": "fixture"}}},
                        {**child, "failure": {"type": "ImportError"}, "stage": "ROOT"},
                    ):
                        with self.assertRaisesRegex(ValueError, "unverified_root_metadata_refusal"):
                            owner.imports_check_child(job, "fixture", substituted, bootstrap, result, 19)
                    with self.assertRaisesRegex(ValueError, "module_origin_missing_from_trace"):
                        owner.imports_check_child(job, "fixture", child, bootstrap,
                                                  {**result, "opened_files": {helper, config}}, 19)
                    owner.imports_check_child(job, "fixture", child, bootstrap, result, 19)
                    self.assertEqual(result["root_metadata_write"]["binding"], "verified")
                    self.assertEqual(findings["root_metadata_write"]["binding"], "provisional")
                    del modules[stage]

            job["side"] = "native"
            altered = (
                event.replace(b"openat(AT_FDCWD, ", b"open("),
                event.replace(b"AT_FDCWD", b"4</fixture>"),
                event.replace(b"O_TRUNC", b"O_APPEND"),
                event.replace(b"O_TRUNC", b"O_TRUNC|O_TRUNC"),
                event.replace(b"0666", b"0600"),
                event.replace(b"0666", b"0666, 0"),
                event.replace(b"EROFS", b"EACCES"),
                event.replace(b"EROFS", b"EPERM"),
                event.replace(b"Read-only file system", b"Read-only file system) trailing"),
                event.replace(b"/modules.timestamp", b"/other.timestamp"),
                event.replace(b"/lib/modules.timestamp", b"/other/lib/modules.timestamp"),
                event.replace(b"/modules.timestamp", b"/./modules.timestamp"),
                event.replace(b"/modules.timestamp", b"/\\155odules.timestamp"),
                event.replace(b"-1 EROFS (Read-only file system)", b"4<" + os.fsencode(target) + b">"),
            )
            for invalid in altered:
                with self.subTest(event=invalid), self.assertRaises(ValueError):
                    audit([*controls, invalid])
            ignored = audit([*controls, event.replace(b"EROFS", b"ENOENT")])
            self.assertNotIn("root_metadata_write", ignored)
            self.assertEqual(ignored["write_capable_opens"], 0)
            compare_job = {"side": "native", "directory": str(scratch), "read_paths": [str(a), str(install)],
                           "support": {}, "roles": {"fixture": {"path": str(a)}}}
            main.write_bytes(b"".join([*setup, read]))
            before = owner.audit_traces([main], compare_job, {}, pid=23)
            main.write_bytes(main.read_bytes() + event)
            after = owner.audit_traces([main], compare_job, {}, pid=23)
            self.assertNotEqual(before["trace_sha256"], after["trace_sha256"])
            self.assertEqual(after, {**before, "trace_sha256": after["trace_sha256"]})
            for main_events, secondary_events, reason in (
                ([*controls[:-1], event, controls[-1]], None, "denied_import_write"),
                (controls[:-1], [event], "incomplete_import_control_trace"),
                (controls[:2], [event], "incomplete_import_setup_trace"),
                ([*controls, event], [event], "duplicate_root_metadata_refusal"),
                ([*controls, event, altered[-1]], None, "import_write_outside_attempt"),
            ):
                with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                    audit(main_events, secondary_events)
            job["side"] = "resolver"
            with self.assertRaisesRegex(ValueError, "denied_import_write"):
                audit([*controls, event])
            job["side"] = "native"
            runtime["root_environment"]["ROOTSYS"] = str(root / "elsewhere")
            with self.assertRaisesRegex(ValueError, "denied_import_write"):
                audit([*controls, event])
            runtime["root_environment"]["ROOTSYS"] = str(install)
            self.assertIn("root_metadata_write", audit([*controls, event]))
            runtime["library_paths"] = []
            with self.assertRaisesRegex(ValueError, "denied_import_write"):
                audit([*controls, event])
            runtime["library_paths"] = [str(lib)]
            target.symlink_to(root / "outside")
            with self.assertRaisesRegex(ValueError, "denied_import_write"):
                audit([*controls, event])

    @staticmethod
    def walk(destination, first_fd=17, reverse=False):
        root_flags = ["O_CLOEXEC", "O_PATH", "O_DIRECTORY"]
        component_flags = ["O_NOFOLLOW", "O_PATH", "O_CLOEXEC"]
        if reverse:
            root_flags = ["O_RDONLY", *reversed(root_flags)]
            component_flags = ["O_RDONLY", *reversed(component_flags)]
        events = [f'openat(AT_FDCWD</fixture/worker>, "/", {"|".join(root_flags)}) = {first_fd}</>\n']
        parent = "/"
        components = destination.split("/")[1:]
        for index, component in enumerate(components):
            fd = first_fd + 3 * index
            absolute = parent.rstrip("/") + "/" + component
            result = (f"{fd + 3}<{absolute}>" if index < len(components) - 1
                      else "-1 ENOENT (No such file or directory)")
            events.append(f'openat({fd}<{parent}>, "{component}", {"|".join(component_flags)}) = {result}\n')
            parent = absolute
        return [event.encode() for event in events]

    def test_runtime_metadata_is_bound_to_complete_worker_evidence(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            here = root / "worker"
            (here / "scratch").mkdir(parents=True)
            allowed, denied = root / "allowed", root / "denied"
            allowed.touch()
            denied.touch()
            setup_flags = "O_PATH|O_NOFOLLOW|O_CLOEXEC"
            read = trace_open(allowed, "O_RDONLY")
            deny = trace_open(denied, "O_RDONLY", error="EACCES")
            setup = [trace_open(path, setup_flags) for path in (allowed, here)]
            controls = [read, trace_open(denied, "O_RDONLY"), *setup, read, deny, deny]
            import_job = {"allow": str(allowed), "deny": str(denied), "read": [str(allowed)],
                          "write": str(here), "list": [], "directory": str(here),
                          "runtime": {"package": {"canonical": str(root)}}}
            main, secondary = root / "access.82", root / "access.10"
            exit_line = b"+++ exited with 0 +++\n"
            all_walks = []
            for index, destination in enumerate(
                    ("/etc/userdb", "/run/userdb", "/run/host", "/usr/local/lib/userdb", "/usr/lib/userdb")):
                all_walks.extend(self.walk(destination, first_fd=17 + index * 10, reverse=bool(index % 2)))

            def imports(events, other=None, findings=None):
                main.write_bytes(b"".join([*events, exit_line]))
                if other is not None:
                    secondary.write_bytes(b"".join([*other, exit_line]))
                paths = [main] if other is None else [main, secondary]
                # Exercise the trace classifier on Windows without POSIX custody syscalls.
                context = (nullcontext() if os.name == "posix" else
                           patch.object(owner, "imports_read", side_effect=lambda path, maximum: path.read_bytes()))
                with context:
                    return owner.imports_audit_traces(paths, import_job, 82, 65_536, findings)

            walk = self.walk("/usr/local/lib/userdb")
            altered = {
                "root flags": [walk[0].replace(b"O_DIRECTORY", b"O_RDWR"), *walk[1:]],
                "duplicate token": [*walk[:-1], walk[-1].replace(b"O_PATH", b"O_PATH|O_PATH")],
                "write": [*walk[:-1], walk[-1].replace(b"O_PATH", b"O_WRONLY")],
                "read-capable": [*walk[:-1], walk[-1].replace(b"O_PATH", b"O_RDONLY")],
                "syscall": [*walk[:-1], walk[-1].replace(b"openat", b"openat2")],
                "success at leaf": [*walk[:-1], walk[-1].split(b" = ")[0] + b" = 99</usr/local/lib/userdb>\n"],
                "errno": [*walk[:-1], walk[-1].replace(b"ENOENT", b"EACCES")],
                "parent fd": [*walk[:-1], walk[-1].replace(b"26<", b"27<")],
                "parent annotation": [*walk[:-1], walk[-1].replace(b"</usr/local/lib>", b"</usr/lib>")],
                "descriptor substitution": [walk[0], walk[1].replace(b"20</usr>", b"20</etc>"), *walk[2:]],
                "alias": [*walk[:-1], walk[-1].replace(b'"userdb"', b'"alias/userdb"')],
                "dot": [*walk[:-1], walk[-1].replace(b'"userdb"', b'"./userdb"')],
                "unrelated": self.walk("/usr/local/lib/host"),
                "missing step": [walk[0], *walk[2:]],
                "truncated": walk[:-1],
                "interleaved": [walk[0], read, *walk[1:]],
            }
            baseline = imports(controls, [])
            result = imports([*controls, *all_walks, *walk], all_walks)
            self.assertNotEqual(result["trace_sha256"], baseline["trace_sha256"])
            self.assertEqual(result, {**baseline, "trace_sha256": result["trace_sha256"]})
            findings = {}
            with self.assertRaisesRegex(ValueError, "unapproved_import_setup_open"):
                imports([*controls, *altered["parent fd"]], findings=findings)
            self.assertEqual(findings["runtime_metadata"],
                             {"trace": main.name, "line": len(controls) + len(walk), "reason": "invalid_walk"})
            for reason, events in altered.items():
                with self.subTest(audit="imports", reason=reason):
                    with self.assertRaisesRegex(ValueError, "unapproved_import_setup_open"):
                        imports([*controls, *events])
            for events, other in (([*walk, *controls], None), (controls[:-1], walk),
                                  ([*controls, walk[0]], walk[1:]), ([], walk)):
                with self.assertRaises(ValueError):
                    imports(events, other)
            unapproved = root / "unapproved"
            unapproved.touch()
            with self.assertRaisesRegex(ValueError, "unexpected_import_read"):
                imports([*controls, *walk, trace_open(unapproved, "O_RDONLY")])

            for side in ("native", "portable", "negative"):
                job = {"side": side, "directory": str(here), "read_paths": [str(allowed)], "support": {},
                       "control": str(denied), "roles": {"fixture": {"path": str(allowed)}}}
                expected_setup = setup if side == "native" else [*setup, trace_open(here / "scratch", setup_flags)]
                actual = [*expected_setup, deny if side == "negative" else read]

                def comparison(events, other=None):
                    main.write_bytes(b"".join(events))
                    if other is not None:
                        secondary.write_bytes(b"".join(other))
                    paths = [main] if other is None else [main, secondary]
                    return owner.audit_traces(paths, job, {denied: "control"}, pid=82)

                baseline = comparison(actual, [])
                result = comparison([*actual, *all_walks, *walk], all_walks)
                self.assertEqual(baseline["unexpected"], [])
                self.assertEqual(baseline["denied_control"], side == "negative")
                self.assertEqual(baseline["combined_reads"], [] if side == "negative" else ["fixture"])
                self.assertNotEqual(result["trace_sha256"], baseline["trace_sha256"])
                self.assertEqual(result, {**baseline, "trace_sha256": result["trace_sha256"]})
                for reason, events in altered.items():
                    with self.subTest(audit=side, reason=reason):
                        if reason in {"duplicate token", "syscall"}:
                            with self.assertRaisesRegex(ValueError, "worker open flags"):
                                comparison([*actual, *events])
                        else:
                            self.assertTrue(comparison([*actual, *events])["unexpected"])
                for events, other in (([*walk, *actual], None), ([], walk),
                                      ([*actual, walk[0]], walk[1:]),
                                      ([*actual, *walk, expected_setup[0]], None)):
                    self.assertTrue(comparison(events, other)["unexpected"])
                self.assertIn("unapproved", comparison(
                    [*actual, *walk, trace_open(unapproved, "O_RDONLY")])["unexpected"])


def bootstrap_trace_reads(cwd, directory_flags=LIST_DIRECTORY):
    events = [(path, "O_RDONLY") for path in ("/proc/sys/crypto/fips_enabled", BOOTSTRAP_FILE)]
    events += [(BOOTSTRAP_DIR, directory_flags), ("/etc/crypto-policies/back-ends/opensslcnf.config", "O_RDONLY")]
    return [trace_open(path, flags).replace(b"AT_FDCWD,", b"AT_FDCWD<" + os.fsencode(cwd) + b">,")
            for path, flags in events]


def unapproved_bootstrap_reads():
    return {
        "other file": trace_open(BOOTSTRAP_FILE + ".extra", "O_RDONLY"),
        "child of listed directory": trace_open(BOOTSTRAP_DIR + "/extra", "O_RDONLY"),
        "relative request": trace_open("openssl.cnf", "O_RDONLY", target=BOOTSTRAP_FILE),
        "lexical alias": trace_open("/etc/pki/tls/./openssl.cnf", "O_RDONLY", target=BOOTSTRAP_FILE),
        "different descriptor": trace_open(BOOTSTRAP_FILE, "O_RDONLY", target=BOOTSTRAP_FILE + ".extra"),
        "directory flags on file": trace_open(BOOTSTRAP_FILE, LIST_DIRECTORY),
        "file flags on directory": trace_open(BOOTSTRAP_DIR, "O_RDONLY"),
        "extra file flag": trace_open(BOOTSTRAP_FILE, "O_RDONLY|O_CLOEXEC"),
        "write mode": trace_open(BOOTSTRAP_FILE, "O_RDWR"),
        "numeric dirfd": trace_open(BOOTSTRAP_FILE, "O_RDONLY").replace(b"AT_FDCWD", b"5</etc/pki/tls>"),
        "open syscall": trace_open(BOOTSTRAP_FILE, "O_RDONLY").replace(b"openat(AT_FDCWD, ", b"open("),
        "openat2 syscall": trace_open(BOOTSTRAP_FILE, "O_RDONLY").replace(
            b", O_RDONLY)", b", {flags=O_RDONLY, resolve=0}, 24)").replace(b"openat(", b"openat2("),
    }


class PrivateIO(unittest.TestCase):
    def test_kaon_analysis_case_and_lowercase_particle_names(self):
        calls = {"reader": {"ANATYPE": "Kaon", "LTANAPATH": str(owner.REPO)},
                 "charge": {"ANATYPE": "Kaon", "LTANAPATH": str(owner.REPO)}}
        owner.validate_kaon_callers(calls)
        for value in ("kaon", "KAON", "Pion", "KaonLT"):
            with self.subTest(value=value):
                with self.assertRaisesRegex(ValueError, "Kaon checkout"):
                    owner.validate_kaon_callers({**calls, "charge": {**calls["charge"], "ANATYPE": value}})
        paths = owner.cohort_paths(Path("util"))
        self.assertEqual(paths["data"].parts[-3:], ("run_list", "KaonLT", "Q4p4W2p74left_lowe"))
        self.assertEqual(paths["dummy"].parent.name, "KaonLT")
        self.assertEqual(owner.ANALYSIS_LEAF, "KaonLT")
        self.assertEqual(owner.context()["ParticleType"], "kaon")

    @unittest.skipUnless(sys.platform == "linux", "Linux-only inherited setgid")
    def test_inherited_setgid_is_private_at_creation_and_publication(self):
        with tempfile.TemporaryDirectory() as tmp:
            home = Path(tmp).resolve()
            home.chmod(0o2700)
            attempt = owner.private_dir(home / "attempt")
            self.assertEqual(stat.S_IMODE(attempt.stat().st_mode), 0o2700)
            original = owner.private_identity(attempt)
            source = {"test": "failure only"}
            status = {"status": "failed", "exit_code": 1, "first_failure": "fixture", "binding": core.digest(source)}
            output = owner.publish(attempt, {"source.json": source, "status.json": status})
            self.assertEqual(checker.check_zip(output)["equivalence"], "NOT VERIFIED")
            self.assertEqual(stat.S_IMODE(attempt.stat().st_mode), 0o2700)
            for mode in (0o2750, 0o2701, 0o4700):
                attempt.chmod(mode)
                with self.assertRaisesRegex(ValueError, "unsafe or retargeted"):
                    owner.private_identity(attempt, original)
            attempt.chmod(0o2700)
            with patch.object(owner.os, "geteuid", return_value=original.st_uid + 1):
                with self.assertRaisesRegex(ValueError, "unsafe or retargeted"):
                    owner.private_identity(attempt, original)
            attempt.rename(home / "old-attempt")
            owner.private_dir(attempt)
            with self.assertRaisesRegex(ValueError, "unsafe or retargeted"):
                owner.private_identity(attempt, original)

    def test_missing_file_and_foreign_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp).resolve()
            with self.assertRaises(FileNotFoundError):
                owner.named_file(path / "pion_8017_-1_Raw_Data.root", path, "dummy")
            target = path / "record.json"
            target.write_bytes(b"foreign")
            with self.assertRaises(FileExistsError):
                owner.write_record(target, {"task": "5F"})
            self.assertEqual(target.read_bytes(), b"foreign")

    def test_file_trace_detects_denial_and_unexpected_access(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp).resolve()
            upstream = path / "upstream.root"
            here = path / "private"
            here.mkdir()
            trace = here / "access.1"
            trace.write_bytes(trace_open(upstream, "O_RDONLY|O_CLOEXEC", error="EACCES"))
            job = {"side": "negative", "directory": str(here), "read_paths": [], "control": str(upstream)}
            result = owner.audit_traces([trace], job, {upstream: "original"})
            self.assertTrue(result["denied_control"])
            trace.write_bytes(trace_open(upstream, "O_RDONLY|O_CLOEXEC"))
            result = owner.audit_traces([trace], job, {upstream: "original"})
            self.assertEqual(result["unexpected"], ["upstream.root"])
            self.assertEqual(result["upstream_reads"], ["original"])
            lookalike = upstream.with_name("upstream.root.other")
            trace.write_bytes(trace_open(lookalike, "O_RDONLY", error="EACCES"))
            self.assertFalse(owner.audit_traces([trace], job, {upstream: "original"})["denied_control"])
            support = here / "timing.csv"
            trace.write_bytes(trace_open(support, "O_RDONLY") + trace_open(lookalike, "O_RDONLY", error="EACCES"))
            portable = {**job, "side": "portable", "support": {"timing.csv": {}}}
            result = owner.audit_traces([trace], portable, {upstream: "original"}, {lookalike: upstream})
            self.assertEqual(result["support_reads"], ["timing.csv"])
            self.assertEqual(result["unexpected"], ["original"])

    def test_worker_setup_paths_and_flags_are_exact(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            source, sibling, here = (root / label for label in ("source dir", "source dir.extra", "worker"))
            for path in (source, sibling, here, here / "scratch"):
                path.mkdir()
            code = source / "declared.py"
            descendant = source / "other.py"
            for path in (code, descendant):
                path.touch()
            trace = here / "access.841"
            setup = "O_CLOEXEC|O_NOFOLLOW|O_PATH"
            permuted = "O_PATH|O_RDONLY|O_NOFOLLOW|O_CLOEXEC"
            for side in ("native", "portable", "negative"):
                job = {"directory": str(here), "side": side, "list_paths": [str(source)],
                       "read_paths": [str(code)], "support": {}, "control": str(descendant)}
                writable = here if side == "native" else here / "scratch"
                baseline = (trace_open(source, setup) + trace_open(code, permuted) + trace_open(writable, setup)
                            + trace_open(source, "O_RDONLY|O_NONBLOCK|O_CLOEXEC|O_DIRECTORY"))
                trace.write_bytes(baseline)
                result = owner.audit_traces([trace], job, {})
                self.assertEqual(result["unexpected"], [])
                self.assertEqual(result["traced_opens"], 4)
                self.assertEqual(result["trace_sha256"], hashlib.sha256(baseline).hexdigest())
                self.assertFalse(result["denied_control"])
                for invalid in (trace_open(sibling, setup), trace_open(descendant, setup),
                                trace_open(descendant, "O_RDONLY|O_CLOEXEC"),
                                trace_open(descendant, "O_RDONLY|O_DIRECTORY"),
                                trace_open(sibling, setup, target=source), trace_open(source, setup, target=sibling),
                                trace_open(source, setup + "|O_DIRECTORY"), trace_open(source, "O_PATH|O_CLOEXEC"),
                                trace_open(source, setup, error="ENOENT"),
                                trace_open(source, setup).replace(b") = ", b", 0600) = "),
                                trace_open(source, setup).replace(b"AT_FDCWD", b"5")):
                    with self.subTest(side=side, invalid=invalid):
                        trace.write_bytes(baseline + invalid)
                        self.assertTrue(owner.audit_traces([trace], job, {})["unexpected"])
            # A per-thread comparison trace does not need the capability
            # probe's exit marker or prescribed sequence of control opens.
            self.assertEqual(owner.capability_trace(baseline, code, descendant, restricted=True), (False, False))

    def test_comparison_bootstrap_reads_require_the_workers_complete_setup(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            here, source = root / "worker", root / "checkout/src/cuts"
            scratch = here / "scratch"
            scratch.mkdir(parents=True)
            source.mkdir(parents=True)
            code = source / "reader.py"
            code.touch()
            control = root / "upstream"
            control.touch()
            trace, foreign = root / "access.82", root / "access.9"
            early = bootstrap_trace_reads(here)
            setup_flags = "O_RDONLY|O_CLOEXEC|O_PATH|O_NOFOLLOW"
            for side in ("native", "portable", "negative"):
                job = {"side": side, "directory": str(here), "read_paths": [str(code)], "list_paths": [str(source)],
                       "support": {}, "control": str(control)}
                setup_paths = [code, source, here] if side == "native" else [code, here, source, scratch]
                setup = [trace_open(path, setup_flags) for path in setup_paths]
                after = (trace_open(control, "O_RDONLY", error="EACCES") if side == "negative"
                         else trace_open(code, "O_RDONLY"))

                def audit(events, *, pid=82, extra=None):
                    raw = b"".join(events)
                    trace.write_bytes(raw)
                    paths = [trace]
                    if extra is not None:
                        foreign.write_bytes(extra)
                        paths.append(foreign)
                        raw += extra  # access.82 sorts before access.9
                    result = owner.audit_traces(paths, job, {control: "upstream"}, pid=pid)
                    self.assertEqual(result["trace_sha256"], hashlib.sha256(raw).hexdigest())
                    return result

                with self.subTest(side=side):
                    ordinary = audit([*setup, after])
                    self.assertEqual(ordinary["unexpected"], [])
                    self.assertEqual(ordinary["denied_control"], side == "negative")
                    for startup in (early, bootstrap_trace_reads(here, "O_DIRECTORY|O_CLOEXEC|O_NONBLOCK|O_RDONLY"),
                                    [trace_open(BOOTSTRAP_FILE, "O_RDONLY", error="ENOENT")]):
                        result = audit([*startup, *setup, after])
                        self.assertEqual(result, {**ordinary, "trace_sha256": result["trace_sha256"]})
                    for bad_setup in ([], setup[:-1], [setup[1], setup[0], *setup[2:]], [*setup, setup[-1]],
                                      [trace_open(code, setup_flags, target=source), *setup[1:]],
                                      [trace_open(code, setup_flags, error="EACCES"), *setup]):
                        self.assertIn("openssl.cnf", audit([*early, *bad_setup, after])["unexpected"])
                    self.assertIn("openssl.cnf", audit([*early, after], extra=b"".join(setup))["unexpected"])

                    # These cases fall back to the ordinary Linux descriptor auditor.
                    if sys.platform == "linux":
                        for position in (1, len(setup)):
                            self.assertIn("openssl.cnf", audit(
                                [*setup[:position], early[1], *setup[position:], after])["unexpected"])
                        for pid in (None, 9):
                            self.assertIn("openssl.cnf", audit([*early, *setup, after], pid=pid)["unexpected"])
                        self.assertIn("openssl.cnf", audit([*setup, after], extra=b"".join(early))["unexpected"])
                        for reason, event in unapproved_bootstrap_reads().items():
                            with self.subTest(reason=reason):
                                self.assertTrue(audit([*early, event, *setup, after])["unexpected"])
                        with self.assertRaisesRegex(ValueError, "ambiguous worker open flags"):
                            audit([*early, trace_open(BOOTSTRAP_FILE, "O_RDONLY|O_RDONLY"), *setup, after])
                    for name in ("kaon", "pion"):
                        old_search = source.parent / name
                        old_search.mkdir(parents=True, exist_ok=True)
                        self.assertEqual(audit([*early, *setup, after,
                                                trace_open(old_search, LIST_DIRECTORY)])["unexpected"], [name])
                        missed = audit([*early, *setup, after, trace_open(old_search, LIST_DIRECTORY, error="EACCES")])
                        self.assertEqual(missed, {**ordinary, "trace_sha256": missed["trace_sha256"]})
                    if side != "native":
                        denied = audit([*early, *setup, after, trace_open(control, "O_RDONLY")])
                        self.assertIn("upstream", denied["unexpected"])

    def test_source_search_order_and_required_module_origins(self):
        roots = ("cuts", "binning", "utility", "normalize", "setup", "plotting", "models", "simc_ana")
        paths = sys.path.copy()
        with patch.object(sys, "path", paths.copy()):
            owner.add_source_paths()
            self.assertEqual(sys.path, [str(owner.REPO), *(str(owner.REPO / "src" / name) for name in roots), *paths])
            for module, relative in {
                "rand_sub": "src/cuts/rand_sub.py",
                "get_eff_charge": "src/normalize/get_eff_charge.py",
                "background_config": "src/utility/background_config.py",
                "getRunNumbers": "src/setup/getRunNumbers.py",
                "prompt_trees": "src/utility/prompt_trees.py",
                "apply_cuts": "src/cuts/apply_cuts.py",
                "joint_d_statistics": "src/cuts/joint_d_statistics.py",
            }.items():
                with self.subTest(module=module):
                    spec = importlib.machinery.PathFinder.find_spec(module, sys.path)
                    self.assertIsNotNone(spec)
                    self.assertEqual(Path(spec.origin).resolve(), owner.REPO / relative)

    @unittest.skipUnless(sys.platform == "linux", "Linux character-device identities")
    def test_worker_character_device_setup_requires_exact_path_and_identity(self):
        devices = (Path("/dev/null"), Path("/dev/urandom"))
        if not all(path.exists() and stat.S_ISCHR(path.lstat().st_mode) for path in devices):
            self.skipTest("local /dev/null and /dev/urandom character devices required")
        annotations = {}
        for path in devices:
            number = path.lstat().st_rdev
            annotations[path] = f"<char {os.major(number)}:{os.minor(number)}>"

        with tempfile.TemporaryDirectory() as tmp:
            here = Path(tmp).resolve()
            trace = here / "access.929"
            regular = here / "regular"
            regular.touch()
            alias = here / "device-alias"
            alias.symlink_to(devices[0])
            setup = "O_PATH|O_NOFOLLOW|O_CLOEXEC"
            for side in ("native", "portable", "negative"):
                job = {"directory": str(here), "side": side, "read_paths": [*devices, regular, alias],
                       "support": {}, "control": str(regular)}
                for path, other in (devices, devices[::-1]):
                    lines = (trace_open(path, setup) +
                             trace_open(path, "O_CLOEXEC|O_RDONLY|O_NOFOLLOW|O_PATH", annotation=annotations[path]))
                    trace.write_bytes(lines)
                    result = owner.audit_traces([trace], job, {})
                    self.assertEqual(result["unexpected"], [])
                    self.assertEqual(result["traced_opens"], 2)
                    self.assertEqual(result["trace_sha256"], hashlib.sha256(lines).hexdigest())
                    for key in ("combined_reads", "upstream_reads", "support_reads"):
                        self.assertEqual(result[key], [])
                    for invalid in (trace_open(path, setup, target=other),
                                    trace_open(path, setup, target=other, annotation=annotations[other]),
                                    trace_open(path, setup, annotation=annotations[other]),
                                    trace_open(path, setup, annotation="<char 1:3"),
                                    trace_open(path, setup, annotation=annotations[path] + ">"),
                                    trace_open(path, setup, annotation="<char 1:invalid>"),
                                    trace_open(path, setup + "|O_DIRECTORY", annotation=annotations[path])):
                        with self.subTest(side=side, path=path, line=invalid):
                            trace.write_bytes(invalid)
                            self.assertEqual(owner.audit_traces([trace], job, {})["unexpected"], [path.name])
                    trace.write_bytes(trace_open(path, setup, annotation=annotations[path]))
                    self.assertEqual(owner.audit_traces([trace], {**job, "read_paths": [other]}, {})["unexpected"],
                                     [path.name])
                for path in (regular, alias):
                    trace.write_bytes(trace_open(path, setup, annotation=annotations[devices[0]]))
                    self.assertEqual(owner.audit_traces([trace], job, {})["unexpected"], [path.name])

    def test_access_checker_requires_read_capable_worker_opens(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            originals, source = root / "upstream", root / "checkout"
            for path in (originals, source):
                path.mkdir()
            binding = core.digest("worker fixtures")
            support = dict.fromkeys(("timing.csv", "efficiency.csv", "run_lists/data", "run_lists/dummy", "log/pid"), {})
            cohort = {"data": {"selected": [5, 9]}, "dummy": {"selected": [8017]}}
            backing = {role: [{"run": run} for run in cohort[role.split("_")[1]]["selected"]]
                       for role in checker.ROLES}
            inputs = {"support": support, "cohort": cohort, "backing": backing}
            upstream = {originals / (role + ".root"): role for role in checker.ROLES}
            upstream.update({originals / role / str(row["run"]): f"{role}/{row['run']}"
                             for role, rows in backing.items() for row in rows})
            upstream.update({originals / label: label for label in support})
            for path in upstream:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.touch()
            control = next(path for path, label in upstream.items() if label == "kaon_data/5")
            setup = "O_CLOEXEC|O_NOFOLLOW|O_PATH|O_RDONLY"
            readonly = "O_RDONLY|O_CLOEXEC"
            access, traces, jobs, reads = {}, {}, {}, {}
            alias = root / "unavailable-alias.root"
            for pid, side in enumerate(("native", "portable", "negative"), 501):
                here = root / side
                here.mkdir()
                (here / "scratch").mkdir()
                paths = {role: path for path, role in upstream.items() if role in checker.ROLES}
                targets = list(upstream) if side == "native" else []
                if side == "portable":
                    paths = {role: here / (role + ".root") for role in checker.ROLES}
                    targets = [*paths.values(), *(here / label for label in support)]
                    for path in targets:
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.touch()
                if side == "negative":
                    paths = {}
                traces[side] = here / f"access.{pid}"
                jobs[side] = dict(side=side, directory=str(here), list_paths=[str(source)], support=support,
                                  control=str(control), read_paths=list(upstream) if side == "native" else [],
                                  roles={role: {"path": str(path)} for role, path in paths.items()})
                writable = here if side == "native" else here / "scratch"
                reads[side] = {path: trace_open(path, readonly) for path in targets}
                if side == "negative":
                    reads[side][control] = trace_open(control, readonly, error="EACCES")
                preamble = trace_open(source, setup) + trace_open(writable, setup)
                granted = targets if side == "native" else [here]
                preamble += b"".join(trace_open(path, setup) for path in granted)
                traces[side].write_bytes(preamble + b"".join(reads[side].values()))
                access[side] = dict(binding=binding, side=side, pid=pid, cwd_identity=core.digest(pid),
                                    landlock_abi=6, exit_code=0, control_input="kaon_data/5" if side == "negative" else None)

            def audit(side):
                return {**owner.audit_traces([traces[side]], jobs[side], upstream, {alias: control}), **access[side]}

            records = {side: audit(side) for side in jobs}

            def check(side=None):
                evidence = {**records, side: audit(side)} if side else records
                checker.check_access(evidence, binding, records["native"], records["portable"], inputs, fixture=False)

            check()
            native_paths = {label: path for path, label in upstream.items()}
            original = traces["native"].read_bytes()
            path = native_paths["kaon_data"]
            read = reads["native"][path]
            openat2 = trace_open(path, "O_RDWR|O_CLOEXEC").replace(b"openat(", b"openat2(").replace(
                b", O_RDWR|O_CLOEXEC)", b", {flags=O_RDWR|O_CLOEXEC, resolve=0}, 24)")
            traces["native"].write_bytes(original.replace(read, openat2))
            check("native")
            traces["native"].write_bytes(original.replace(read, read[:read.index(b" = ")] + b" = 4\n"))
            with self.assertRaisesRegex(ValueError, "uninterpretable worker open"):
                check("native")
            traces["native"].write_bytes(original)
            cases = [("native", native_paths[label]) for label in
                     ("kaon_data", "pion_data/9", "timing.csv", "efficiency.csv")]
            cases += [("portable", root / "portable" / label) for label in ("pion_dummy.root", "run_lists/dummy")]
            for side, path in cases:
                original = traces[side].read_bytes()
                read = reads[side][path]
                for alternative in (b"", trace_open(path, "O_WRONLY|O_CLOEXEC"),
                                    trace_open(path, readonly, error="EACCES")):
                    with self.subTest(side=side, path=path.name, alternative=alternative):
                        traces[side].write_bytes(original.replace(read, alternative))
                        result = audit(side)
                        self.assertEqual(result["unexpected"], [])
                        with self.assertRaises(ValueError):
                            check(side)
                traces[side].write_bytes(original)
            for side, extra in (("portable", trace_open(control, readonly)),
                                ("portable", trace_open(alias, readonly, error="EACCES")),
                                ("portable", trace_open(alias, readonly, target=control))):
                original = traces[side].read_bytes()
                traces[side].write_bytes(original + extra)
                with self.assertRaisesRegex(ValueError, "unexpected access"):
                    check(side)
                traces[side].write_bytes(original)
            original = traces["negative"].read_bytes()
            for replacement in (b"", trace_open(control, readonly, error="EPERM"),
                                trace_open(control, setup, error="EACCES"),
                                trace_open(alias, readonly, error="EACCES")):
                traces["negative"].write_bytes(original.replace(reads["negative"][control], replacement))
                self.assertFalse(audit("negative")["denied_control"])
                with self.assertRaises(ValueError):
                    check("negative")

    @unittest.skipUnless(sys.platform == "linux", "Linux-only kernel confinement")
    def test_landlock_refuses_unsupported_kernel_or_denies_upstream(self):
        import subprocess

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp).resolve()
            writable = owner.private_dir(path / "writable")
            upstream = path / "existing-skim"
            upstream.write_bytes(b"unmodified")
            program = """import ctypes, errno, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import run_combined_root_equivalence as owner
abi = ctypes.CDLL(None, use_errno=True).syscall(444, 0, 0, 1)
try:
    owner.confine([], Path(sys.argv[2]))
except ValueError as error:
    assert abi < 3 and 'NOT VERIFIED' in str(error), error
else:
    try:
        Path(sys.argv[3]).read_bytes()
    except PermissionError as error:
        assert error.errno == errno.EACCES
    else:
        raise AssertionError('opened forbidden input')
    (Path(sys.argv[2]) / 'control').write_bytes(b'writable')
"""
            result = subprocess.run([sys.executable, "-B", "-c", program, str(owner.OWNER.parent),
                                     str(writable), str(upstream)], capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            self.assertEqual(upstream.read_bytes(), b"unmodified")

    @unittest.skipUnless(sys.platform == "linux", "Linux-only containment and publication")
    def test_path_alias_and_foreign_zip(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()
            private = owner.private_dir(folder / "attempt")
            foreign = folder / "foreign"
            foreign.mkdir()
            (private / "alias").symlink_to(foreign, target_is_directory=True)
            with self.assertRaisesRegex(ValueError, "unsafe directory alias"):
                owner.directory(str(private / "alias"), "writable")
            (foreign / "file").write_bytes(b"data")
            (private / "file").symlink_to(foreign / "file")
            with self.assertRaisesRegex(ValueError, "escapes its approved input role"):
                owner.named_file(private / "file", private, "combined")
            (private / "evidence.zip").write_bytes(b"foreign")
            source = {"test": "failure only"}
            status = {"status": "failed", "exit_code": 1, "first_failure": "interrupted child", "binding": core.digest(source)}
            with self.assertRaises(FileExistsError):
                owner.publish(private, {"source.json": source, "status.json": status})
            self.assertEqual((private / "evidence.zip").read_bytes(), b"foreign")


class Capabilities(unittest.TestCase):
    EXPECTED = "a" * 40
    ARGS = ["--capabilities-only", "--expected-published", EXPECTED]
    MODULES = ("ltsep", "ROOT", "numpy", "scipy", "pandas", "matplotlib")

    def observe(self, *, machine="x86_64", host="linux", abi=3, number=None, tracer="/bin/strace",
                source_failure=None, missing=False, probe_failure=None):
        flags = SimpleNamespace(isolated=True, no_site=True, dont_write_bytecode=True)

        def source(expected, identity):
            identity["files"][owner.SOURCE_PATHS[0]] = {"sha256": "b" * 64}
            return source_failure

        output = io.StringIO()
        with patch.object(owner.sys, "flags", flags), patch.object(owner.sys, "platform", host), \
                patch.object(platform, "machine", return_value=machine), patch.object(platform, "release", return_value="fixture"), \
                patch.object(owner, "capability_source", side_effect=source), \
                patch.object(owner, "capability_modules",
                             return_value={"ROOT": {"state": "not_visible" if missing else "visible"}}), \
                patch.object(owner, "landlock_library", return_value=object()), \
                patch.object(owner, "landlock_abi", return_value=(abi, number)) as query, \
                patch.object(owner, "capability_binary", return_value=tracer), \
                patch.object(owner, "probe_capability", return_value=probe_failure) as probe, \
                patch.object(owner, "checkout", side_effect=AssertionError("inventory executed")), \
                patch.object(owner, "installed_paths", side_effect=AssertionError("storage executed")), \
                patch.object(owner, "run_attempt", side_effect=AssertionError("analysis executed")), \
                redirect_stdout(output):
            code = owner.capabilities_only(self.ARGS)
        lines = output.getvalue().splitlines()
        self.assertEqual(len(lines), 1)
        receipt = json.loads(lines[0])
        self.assertEqual(receipt["exit_code"], code)
        return receipt, query.call_count, probe.call_count

    def test_platform_abi_and_independent_findings(self):
        for host, machine, abi, number, blocker, calls in (
                ("win32", "AMD64", 3, None, "unsupported_landlock_platform", 0),
                ("linux", "riscv64", 3, None, "unsupported_landlock_platform", 0),
                ("linux", "x86_64", -1, errno.ENOSYS, "landlock_abi_query_failed", 1),
                ("linux", "x86_64", -1, errno.EOPNOTSUPP, "landlock_abi_query_failed", 1),
                ("linux", "x86_64", 1, None, "landlock_abi_below_3", 1),
                ("linux", "x86_64", 2, None, "landlock_abi_below_3", 1),
                ("linux", "aarch64", 3, None, None, 1),
                ("linux", "x86_64", 6, None, None, 1)):
            with self.subTest(host=host, machine=machine, abi=abi, number=number):
                receipt, queries, probes = self.observe(host=host, machine=machine, abi=abi, number=number)
                self.assertEqual((queries, probes), (calls, calls))
                self.assertEqual(receipt["first_blocker"], blocker)
                self.assertEqual(receipt["landlock"]["errno"], number)
                if calls:
                    self.assertEqual(receipt["landlock"]["abi"], abi if abi >= 0 else None)
        receipt, _, probes = self.observe(source_failure="source_bytes_mismatch", tracer=None, missing=True)
        self.assertEqual(receipt["first_blocker"], "source_bytes_mismatch")
        self.assertEqual(receipt["additional_failures"], ["dependencies_not_visible", "tracer_unavailable"])
        self.assertEqual(probes, 0)
        receipt, _, probes = self.observe(source_failure="source_bytes_mismatch")
        self.assertEqual(receipt["tracer"]["state"], "present_unverified")
        self.assertEqual(probes, 0)
        receipt, _, probes = self.observe(missing=True)
        self.assertEqual(receipt["first_blocker"], "dependencies_not_visible")
        self.assertEqual(probes, 1)

    def test_abi_query_reports_the_syscall_errno(self):
        syscall = Mock(side_effect=lambda *args: ctypes.set_errno(errno.ENOSYS) or -1)
        self.assertEqual(owner.landlock_abi(SimpleNamespace(syscall=syscall)), (-1, errno.ENOSYS))
        syscall.assert_called_once_with(444, 0, 0, 1)
        syscall.side_effect = None
        syscall.return_value = 4
        self.assertEqual(owner.landlock_abi(SimpleNamespace(syscall=syscall)), (4, None))

    def test_child_controls_and_no_writable_grant(self):
        read = {"state": "readable"}
        refused = {"state": "open_failed", "errno": errno.EACCES}
        with patch.object(owner, "control_open", side_effect=[read, read, read, refused]), \
                patch.object(owner, "confine", return_value=3) as confine, redirect_stdout(io.StringIO()) as output:
            owner.capability_child(3)
        confine.assert_called_once_with([owner.REPO / owner.CONTROL_FILES[0]], None)
        self.assertEqual(json.loads(output.getvalue()), {"before": [read, read],
                         "restriction": {"state": "installed", "abi": 3}, "after": [read, refused]})
        with patch.object(owner, "control_open", side_effect=[read, refused]), \
                patch.object(owner, "confine") as confine, redirect_stdout(io.StringIO()) as output:
            owner.capability_child(3)
        confine.assert_not_called()
        self.assertEqual(json.loads(output.getvalue())["restriction"], {"state": "not_attempted"})

    def test_exact_control_trace(self):
        allowed, denied = "/reviewed/allow.py", "/reviewed/deny.py"
        success = "3</reviewed/allow.py>"
        read_flags = "O_RDONLY|O_CLOEXEC"
        setup_flags = "O_RDONLY|O_NOFOLLOW|O_CLOEXEC|O_PATH"

        def opened(path, flags, result, dirfd="AT_FDCWD</reviewed>"):
            return f'openat({dirfd}, "{path}", {flags}) = {result}\n'.encode()

        first = opened(allowed, read_flags, success)
        second = opened(denied, read_flags, "3</reviewed/deny.py>")
        setup = opened(allowed, setup_flags, success)
        denied_result = "-1 EACCES (Permission denied)"
        refusal = opened(denied, read_flags, denied_result)
        events = [first, second, setup, first, refusal]

        def check(sequence, *, restricted=True):
            return owner.capability_trace(b"".join(sequence) + b"+++ exited with 0 +++\n",
                                          allowed, denied, restricted=restricted)

        self.assertEqual(check(events), (True, True))
        self.assertEqual(check([first, second, opened(allowed, "O_PATH|O_CLOEXEC|O_NOFOLLOW", success),
                                first, refusal]), (True, True))
        self.assertEqual(check(events[:2], restricted=False), (True, False))
        self.assertEqual(check(events[:3], restricted=False), (False, False))
        for position, event in enumerate(events):
            with self.subTest(missing=position):
                self.assertEqual(check(events[:position] + events[position + 1:]), (False, False))
            with self.subTest(duplicated=position):
                self.assertEqual(check(events[:position] + [event] + events[position:]), (False, False))
        for position in range(len(events) - 1):
            reordered = events.copy()
            reordered[position:position + 2] = reversed(reordered[position:position + 2])
            with self.subTest(reordered=position):
                self.assertEqual(check(reordered), (False, False))

        substitutions = (
            (0, opened(allowed, "O_RDWR|O_CLOEXEC", success)),
            (1, opened(denied, "O_RDONLY", "3</reviewed/deny.py>")),
            (2, opened(denied, setup_flags, "3</reviewed/deny.py>")),
            (2, opened(allowed, "O_PATH|O_CLOEXEC", success)),
            (2, opened(allowed, "O_PATH|O_NOFOLLOW", success)),
            (2, opened(allowed, setup_flags + "|O_RDONLY", success)),
            (2, opened(allowed, setup_flags + "|O_DIRECTORY", success)),
            (2, opened(allowed, setup_flags, success, dirfd="4</reviewed>")),
            (2, opened(allowed, setup_flags, "3</reviewed/deny.py>")),
            (2, opened(allowed, setup_flags, "-1 EACCES (Permission denied)")),
            (2, opened("/other/allow.py", setup_flags, success)),
            (2, first),
            (2, setup.replace(b"openat(", b"openat2(")),
            (3, setup),
            (4, opened(denied, setup_flags, denied_result)),
            (4, opened(denied, read_flags, "-1 EPERM (Operation not permitted)")),
            (4, second),
        )
        for position, replacement in substitutions:
            with self.subTest(substituted=position, replacement=replacement):
                self.assertEqual(check(events[:position] + [replacement] + events[position + 1:]), (False, False))
        self.assertEqual(check([opened("/other/allow.py", read_flags, success), *events]), (False, False))

    def test_tracer_evidence_and_failure_modes(self):
        allowed, denied = (os.fsencode(owner.REPO / name).replace(b"\\", b"\\\\")
                           for name in owner.CONTROL_FILES)

        def opened(path, flags=b"O_RDONLY|O_CLOEXEC"):
            return b'openat(AT_FDCWD, "' + path + b'", ' + flags + b') = 3<' + path + b'>\n'

        initial = opened(allowed) + opened(denied)
        setup = opened(allowed, b"O_RDONLY|O_NOFOLLOW|O_CLOEXEC|O_PATH")
        denial = b'openat(AT_FDCWD, "' + denied + b'", O_RDONLY|O_CLOEXEC) = -1 EACCES (Permission denied)\n'
        end = b"+++ exited with 0 +++\n"
        trace = initial + setup + opened(allowed) + denial + end
        read = {"state": "readable"}
        child = {"before": [read, read], "restriction": {"state": "installed", "abi": 3},
                 "after": [read, {"state": "open_failed", "errno": errno.EACCES}]}
        output = json.dumps(child).encode()
        with tempfile.TemporaryDirectory() as tmp:
            tracer = Path(tmp) / "strace"
            tracer.write_bytes(b"\x7fELF")
            for expected, abi, observation in (
                    (None, 3, (None, 0, output, trace)),
                    (None, 1, (None, 0, json.dumps({**child, "after": None,
                     "restriction": {"state": "not_attempted"}}).encode(), initial + end)),
                    ("trace_missing_or_unexpected", 3, (None, 0, output, trace[:-len(end)])),
                    ("trace_missing_or_unexpected", 3, (None, 0, output, initial + opened(allowed) + denial + end)),
                    ("trace_missing_or_unexpected", 3, (None, 0, output, initial + setup + opened(allowed) + end)),
                    ("trace_missing_or_unexpected", 3, (None, 0, output,
                     initial + setup + opened(allowed) + opened(denied) + end)),
                    ("initial_controls_unreadable", 3, (None, 0, json.dumps({**child, "before": [
                     read, {"state": "open_failed", "errno": errno.EACCES}]}).encode(), trace)),
                    ("child_controls_failed", 3, (None, 0, json.dumps({**child, "after": [read, read]}).encode(), trace)),
                    ("child_controls_failed", 3, (None, 0, json.dumps({**child, "after": [
                     read, {"state": "open_failed", "errno": errno.EPERM}]}).encode(), trace)),
                    ("landlock_restriction_failed", 3, (None, 0, json.dumps({**child, "after": None,
                     "restriction": {"state": "failed", "stage": "ruleset", "errno": errno.EPERM}}).encode(), initial + end)),
                    ("ptrace_denied", 3, (None, 1, b"", b"strace: ptrace: Operation not permitted")),
                    ("tracer_or_child_failed", 3, (None, 1, b"", b"invalid option")),
                    ("trace_timeout", 3, ("trace_timeout", None, b"", b"")),
                    ("trace_capture_limit", 3, ("trace_capture_limit", None, b"", b"")),
                    ("invalid_child_receipt", 3, (None, 0, b"{}", trace))):
                with self.subTest(expected=expected, abi=abi), \
                        patch.object(owner, "capture_capability", return_value=observation) as capture:
                    receipt = {}
                    self.assertEqual(owner.probe_capability(str(tracer), "b" * 64, abi, receipt), expected)
                    command = capture.call_args.args[0]
                    self.assertEqual(command[:1 + len(owner.OPEN_TRACE_OPTIONS)], [str(tracer), *owner.OPEN_TRACE_OPTIONS])
                    self.assertNotIn("-o", command)
                    self.assertNotIn("-p", command)
                    if expected is None:
                        self.assertEqual(receipt["state"], "usable")
                        self.assertEqual(receipt["trace_denial"], abi >= 3)
            tracer.write_bytes(b"#!/bin/sh\n")
            with patch.object(owner, "capture_capability") as capture:
                self.assertEqual(owner.probe_capability(str(tracer), "b" * 64, 3, {}), "tracer_not_native")
                capture.assert_not_called()

    @unittest.skipUnless(sys.platform == "linux", "Linux-only pipe and process group")
    def test_capture_bounds_real_disposable_children(self):
        prefix = [sys.executable, "-I", "-S", "-B", "-c"]
        with patch.object(owner, "CAPABILITY_TIMEOUT", 0.2):
            self.assertEqual(owner.capture_capability(prefix + ["import time; time.sleep(20)"])[0], "trace_timeout")
        self.assertEqual(owner.capture_capability(prefix + ["print('x' * 5000)"])[0], "trace_capture_limit")
        self.assertEqual(owner.capture_capability(prefix + ["print('x')"]), (None, 0, b"x\n", b""))

    @unittest.skipUnless(shutil.which("git"), "local Git unavailable")
    def test_real_cli_reads_only_reviewed_fixture_and_external_module_locations(self):
        with tempfile.TemporaryDirectory() as tmp:
            home = Path(tmp).resolve()
            root = home / "checkout"
            root.mkdir()
            (root / "testing").mkdir()
            modules = home / "outside-python"
            modules.mkdir()
            for module in (*self.MODULES, "sitecustomize"):
                (modules / (module + ".py")).write_text("raise AssertionError('imported')\n", encoding="utf-8")
            environment = {key: value for key, value in os.environ.items() if not key.startswith("GIT_")}
            environment.update(PYTHONPATH=str(modules), GIT_OPTIONAL_LOCKS="0", GIT_CONFIG_NOSYSTEM="1",
                               GIT_CONFIG_GLOBAL=os.devnull, GIT_ALLOW_PROTOCOL="")

            def git(*args, data=None):
                return subprocess.check_output(["git", "-c", "core.autocrlf=false", "-c", "diff.autoRefreshIndex=false",
                                                "-c", "user.name=5F fixture", "-c", "user.email=5f@invalid", *args],
                                               cwd=root, env=environment, input=data, stderr=subprocess.PIPE).strip()

            git("init", "-b", "test")
            paths = (owner.SOURCE_PATHS[0], *owner.CONTROL_FILES)
            leaves = []
            for name in paths:
                raw = (owner.REPO / name).read_bytes()
                (root / name).write_bytes(raw)
                leaves.append(b"100644 blob " + git("hash-object", "-w", "--stdin", data=raw)
                              + b"\t" + Path(name).name.encode() + b"\n")
            subtree = git("mktree", data=b"".join(leaves))
            tree = git("mktree", data=b"040000 tree " + subtree + b"\ttesting\n")
            commit = git("commit-tree", tree.decode(), "-m", "disposable 5F fixture").decode()
            git("update-ref", "refs/heads/test", commit)
            git("update-ref", "refs/remotes/origin/test", commit)
            # No index or checkout inventory is needed. Preserve this untracked input.
            (root / "pending.root").write_bytes(b"frozen synthetic input")

            def contents():
                return {p.relative_to(home).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else None
                        for p in home.rglob("*")}

            def invoke(args, *, python_flags=("-I", "-S", "-B"), driver=()):
                before = contents()
                result = subprocess.run([sys.executable, *python_flags, *driver, str(root / paths[0]), *args],
                                        cwd=root, env=environment, capture_output=True, timeout=20)
                self.assertEqual(contents(), before)
                self.assertEqual(result.stderr, b"")
                self.assertEqual(len(result.stdout.splitlines()), 1)
                receipt = json.loads(result.stdout)
                self.assertEqual(receipt["exit_code"], result.returncode)
                return receipt

            args = ["--capabilities-only", "--expected-published", commit]
            receipt = invoke(args)
            self.assertEqual(receipt["source"]["state"], "local_match")
            self.assertEqual(set(receipt["source"]["files"]), set(paths))
            for name in self.MODULES:
                self.assertEqual(receipt["modules"][name], {"state": "visible", "locations": [str(modules / (name + ".py"))]})
            # Drive the same argument, identity and discovery path with a
            # simulated kernel/tracer result. The unmocked invocation above
            # records the actual local platform without claiming a live pass.
            driver = textwrap.dedent("""\
                import platform
                import runpy
                import sys
                from unittest.mock import patch

                sys.argv = sys.argv[1:]
                call = runpy.run_path(sys.argv[0], run_name="_kaonlt_capability_child")["main"]
                globals_ = call.__globals__
                git_path = globals_["capability_binary"]("git")
                def forbidden():
                    raise AssertionError("comparison path executed")
                with patch.object(platform, "machine", return_value="x86_64"), \\
                     patch.object(sys, "platform", "linux"), \\
                     patch.dict(globals_, checkout=forbidden, installed_paths=forbidden, run_attempt=forbidden,
                                landlock_library=object, landlock_abi=lambda _: (3, None),
                                capability_binary=lambda name: "/fixture/strace" if name == "strace" else git_path,
                                probe_capability=lambda tracer, sha, abi, receipt:
                                    receipt.update(state="usable", trace_state="complete", trace_denial=True)):
                    raise SystemExit(call())
                """)
            simulated = invoke(args, driver=("-c", driver))
            self.assertEqual(simulated["status"], "scoped_capability_established", simulated)
            self.assertTrue(simulated["tracer"]["trace_denial"])
            for bad in (args + ["--spec", "pending.root"], ["--worker", "pending.root", *args],
                        args + ["--expected-published", commit], args + ["--capabilities-only"],
                        args[:-1], ["--capabilities-only=yes", *args[1:]], ["--capabilities-only", commit]):
                with self.subTest(bad=bad):
                    self.assertEqual(invoke(bad)["first_blocker"], "invalid_capability_arguments")
            self.assertEqual(invoke(args, python_flags=("-I", "-S"))["first_blocker"], "requires_python_I_S_B")
            self.assertEqual(invoke(args[:-1] + [self.EXPECTED])["first_blocker"], "local_commit_mismatch")
            git("symbolic-ref", "HEAD", "refs/heads/other")
            self.assertEqual(invoke(args)["first_blocker"], "local_branch_mismatch")
            git("symbolic-ref", "HEAD", "refs/heads/test")
            (root / paths[1]).write_bytes(b"changed control")
            self.assertEqual(invoke(args)["first_blocker"], "source_bytes_mismatch")


class IsolatedImportCLI(unittest.TestCase):
    EXPECTED = "a" * 40

    def arguments(self, spec, volatile):
        return ["--imports-only", "--spec", str(spec), "--expected-published", self.EXPECTED,
                "--expected-volatile", str(volatile)]

    def invoke(self, arguments, *, flags=("-I", "-S", "-B"), environment=None):
        return subprocess.run([sys.executable, *flags, str(owner.OWNER), *arguments],
                              capture_output=True, text=True, env=environment, timeout=15)

    def test_early_dispatch_rejects_collisions_and_does_not_process_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            spec = root / "unopened.json"
            site = root / "sitecustomize.py"
            sentinel = root / "site-hook-ran"
            site.write_text(f"from pathlib import Path\nPath({str(sentinel)!r}).touch()\n", encoding="utf-8")
            environment = {**os.environ, "PYTHONPATH": str(root)}
            args = self.arguments(spec, root)
            for bad in (args[:-2], args + args[1:3], args + ["--imports-only"],
                        ["--imp", *args[1:]], ["--imports-only=yes", *args[1:]],
                        ["--worker", str(spec), *args], ["--capabilities-only", *args],
                        [*args[:-2], "--expected-v", str(root)]):
                with self.subTest(bad=bad):
                    result = self.invoke(bad, environment=environment)
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stderr, "")
                    receipt = json.loads(result.stdout)
                    self.assertEqual(receipt["first_blocker"]["reason"], "invalid_imports_arguments")
                    self.assertIsNone(receipt["attempt"])
                    self.assertFalse(receipt["children"])
            result = self.invoke(args, flags=("-I", "-S"), environment=environment)
            self.assertEqual(json.loads(result.stdout)["first_blocker"]["reason"], "requires_python_I_S_B")
            self.assertEqual({item.name for item in root.iterdir()}, {site.name})
            help_result = self.invoke(["--help"], environment=environment)
            self.assertEqual(help_result.returncode, 0)
            self.assertIn("<independently-approved-canonical-volatile-root>", help_result.stdout)
            self.assertFalse(sentinel.exists())

    def test_ordinary_interfaces_are_invariant(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            capability = self.invoke(["--capabilities-only", "--spec", str(root)])
            receipt = json.loads(capability.stdout)
            self.assertEqual(receipt["schema"], owner.CAPABILITY_SCHEMA)
            self.assertEqual(receipt["first_blocker"], "invalid_capability_arguments")
            normal = self.invoke(["--spec", str(root / "absent.json"), "--expected-published", self.EXPECTED],
                                 flags=("-B",))
            self.assertEqual(normal.returncode, 1)
            self.assertEqual(normal.stdout, "")
            self.assertIn("BLOCKED:", normal.stderr)
            self.assertFalse(list(root.iterdir()))


@unittest.skipUnless(sys.platform == "linux", "POSIX descriptor and permission fixtures")
class IsolatedImportPlacement(unittest.TestCase):
    def layout(self, root):
        checkout, volatile, skim, runtime = [root / name for name in ("checkout", "volatile", "skim", "runtime")]
        for path in (checkout, volatile, skim, runtime):
            path.mkdir(mode=0o700)
        combined = volatile / "OUTPUT/Analysis/KaonLT"
        combined.mkdir(parents=True)
        (checkout / "OUTPUT").symlink_to(volatile / "OUTPUT", target_is_directory=True)
        request = root / "spec.json"
        request.write_bytes(b"fixture request")
        request.chmod(0o600)
        config = {"combined_dir": str(checkout / "OUTPUT/Analysis/KaonLT"), "skim_dir": str(skim),
                  "charge_skim_dir": str(skim), "volatile_dir": str(volatile), "runtime_roots": [str(runtime)]}
        return checkout, volatile, combined, skim, runtime, request, config

    def test_output_link_anchor_and_attempt_disjointness(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            checkout, volatile, combined, skim, runtime, request, config = self.layout(root)
            runtime_record = owner.imports_role(runtime)
            with patch.object(owner, "REPO", checkout), patch.object(owner, "imports_runtime",
                    return_value={"roots": [str(runtime)], "roles": [runtime_record]}):
                anchor, roles, _, protected = owner.imports_configuration(config, str(volatile), request)
                self.assertEqual(Path(roles["combined_dir"]["canonical"]), combined)
                self.assertEqual(Path(roles["skim_dir_cache"]["canonical"]), skim)
                name = "kaonlt-5f-imports-" + "1" * 32
                intended = volatile / name
                with self.assertRaisesRegex(ValueError, "overlaps_protected_role"):
                    owner.imports_placement(anchor, name, {*protected, intended / "input"})
                self.assertFalse(intended.exists())
                intended.symlink_to(root / "missing", target_is_directory=True)
                with self.assertRaisesRegex(ValueError, "redirected_attempt"):
                    owner.imports_placement(anchor, name, protected)
                intended.unlink()
                intended.mkdir()
                with self.assertRaisesRegex(ValueError, "occupied_attempt"):
                    owner.imports_placement(anchor, name, protected)
                intended.rmdir()
                path = owner.imports_placement(anchor, name, protected)
                previous = os.umask(0o077)
                try:
                    info = owner.imports_create_attempt(anchor, path, protected)
                finally:
                    os.umask(previous)
                self.assertEqual(stat.S_IMODE(info.st_mode), 0o700)
                self.assertEqual(owner.imports_placement(anchor, name, protected, attempt=info), path)
                self.assertEqual((checkout / "OUTPUT").resolve(), volatile / "OUTPUT")
                self.assertEqual(list(combined.iterdir()), [])
                with self.assertRaisesRegex(ValueError, "independent_volatile_mismatch"):
                    owner.imports_configuration(config, str(runtime), request)
            config["runtime_roots"] = [str(volatile)]
            with self.assertRaisesRegex(ValueError, "runtime_root_overlaps_protected_role"):
                owner.imports_runtime(config, {volatile, combined})
            volatile.rename(root / "old-anchor")
            volatile.mkdir()
            with self.assertRaisesRegex(ValueError, "bound_role_retargeted"):
                owner.imports_placement(anchor, name, protected)

    def test_spec_alias_mode_and_byte_binding(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            private = root / "spec.json"
            private.write_bytes(b'{"request":1}')
            with self.assertRaisesRegex(ValueError, "unsafe_private_request"):
                owner.imports_spec(private)
            private.chmod(0o600)
            first = owner.imports_spec(private)
            alias = root / "alias.json"
            alias.symlink_to(private)
            with self.assertRaisesRegex(ValueError, "unsafe_private_request"):
                owner.imports_spec(alias)
            private.write_bytes(b'{"request":2}')
            self.assertNotEqual(first, owner.imports_spec(private))

    def test_lexical_library_alias_and_installed_package_roles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            checkout, volatile, _, _, runtime, request, config = self.layout(root)
            lib = runtime / "lib"
            lib.mkdir()
            alias = runtime / "lib64"
            alias.symlink_to(lib, target_is_directory=True)
            platform_source = root / "installed-utility"
            platform_source.mkdir()
            package = lib / "ltsep/PATH_TO_DIR"
            package.mkdir(parents=True)
            (package.parent / "__init__.py").touch()
            path_config = package / "fixture.path"
            path_config.write_text(f"LTANAPATH = {checkout}\nVOLATILEPATH = {volatile}\nUTILPATH = {platform_source}\n")
            for name in ("python", "strace"):
                binary = runtime / name
                binary.write_bytes(b"\x7fELFfixture")
                binary.chmod(0o700)
            config.update(strace=str(runtime / "strace"), library_paths=[str(alias)], python_paths=[str(lib)])
            with patch.object(owner, "REPO", checkout), patch.object(sys, "executable", str(runtime / "python")), \
                    patch.object(sys, "path", [str(lib)]), \
                    patch.object(owner, "effective_account", return_value={"name": "fixture", "uid": os.geteuid()}):
                record = owner.imports_runtime(config, {checkout, volatile, request})
                self.assertEqual(record["library_paths"], [str(alias)])
                owner.imports_package(record, set())
                self.assertEqual(record["package"]["canonical"], str(package.parent))
                self.assertEqual(record["utility"]["canonical"], str(platform_source))
                path_config.write_text(f"LTANAPATH = {checkout}\nUTILPATH = {runtime}\n")
                with self.assertRaisesRegex(ValueError, "runtime_grant_covers_ltsep_inputs"):
                    owner.imports_package(record, set())
                alias.unlink()
                alias.symlink_to(platform_source, target_is_directory=True)
                with self.assertRaisesRegex(ValueError, "unapproved_runtime_path"):
                    owner.imports_runtime(config, {checkout, volatile, request})

    def test_reviewed_source_binds_dependency_bytes_without_pending_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            names = {*owner.IMPORT_CALLERS_PATHS, *owner.CONTROL_FILES, owner.SOURCE_PATHS[0],
                     owner.MERGER, owner.PROFILE, "farm_env/ltsep_paths.py"}
            records = []
            for name in names:
                raw = (owner.REPO / name).read_bytes()
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(raw)
                blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
                records.append(f"100644 blob {blob}\t{name}\0".encode())
            pending = root / "src/read-me-never.py"
            pending.write_text("raise AssertionError('pending work is not a dependency')")
            actual_read = owner.imports_read

            def checked_read(path, limit):
                self.assertNotEqual(path, pending)
                return actual_read(path, limit)

            with patch.object(owner, "REPO", root), patch.object(owner, "capability_source", return_value=None), \
                    patch.object(owner, "imports_git", return_value=b"".join(sorted(records))), \
                    patch.object(owner, "imports_read", side_effect=checked_read):
                _, reviewed = owner.imports_source("a" * 40)
                self.assertEqual(set(reviewed), names)
                (root / "farm_env/ltsep_paths.py").write_bytes(b"replacement")
                with self.assertRaisesRegex(ValueError, "reviewed_dependency_bytes_mismatch"):
                    owner.imports_source("a" * 40)


@unittest.skipUnless(sys.platform == "linux", "POSIX worker trace file access")
class IsolatedImportTrace(unittest.TestCase):
    def test_bootstrap_reads_precede_all_controls_in_the_bound_main_trace(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            here, source = root / "worker", root / "checkout/src/cuts"
            for path in (here, source):
                path.mkdir(parents=True)
            allow, deny, code = root / "allow", root / "deny", source / "reader.py"
            for path in (allow, deny, code):
                path.touch()
            trace, foreign = root / "access.83", root / "access.12"
            science = root / "science"
            job = {"side": "native", "directory": str(here), "write": str(here),
                   "read": [str(allow), str(code)], "list": [str(source)],
                   "allow": str(allow), "deny": str(deny), "forbidden_inputs": [str(science)],
                   "runtime": {"package": {"canonical": str(root / "runtime/ltsep")}}}
            read = "O_RDONLY|O_CLOEXEC"
            initial = [trace_open(path, read) for path in (allow, deny)]
            setup = [trace_open(path, "O_RDONLY|O_NOFOLLOW|O_CLOEXEC|O_PATH") for path in (allow, code, source, here)]
            refused = trace_open(deny, read, error="EACCES")
            confined = [trace_open(allow, read), refused, refused]
            exit_line = b"+++ exited with 0 +++\n"
            early = bootstrap_trace_reads(here)
            controls = [*initial, *setup, *confined, trace_open(code, read), exit_line]

            def audit(events, *, extra=None, findings=None):
                raw = b"".join(events)
                trace.write_bytes(raw)
                paths = [trace]
                chunks = [trace.name.encode() + b"\0" + raw]
                if extra is not None:
                    foreign.write_bytes(extra)
                    paths.append(foreign)
                    chunks.insert(0, foreign.name.encode() + b"\0" + extra)
                result = owner.imports_audit_traces(paths, job, 83, 65_536, findings)
                self.assertEqual(result["trace_sha256"], hashlib.sha256(b"".join(chunks)).hexdigest())
                return result

            ordinary = audit(controls)
            self.assertEqual(ordinary["bootstrap_opens"], 0)
            self.assertEqual(ordinary["opened_files"], {code})
            for startup in (early, bootstrap_trace_reads(here, "O_CLOEXEC|O_DIRECTORY|O_RDONLY|O_NONBLOCK")):
                observed = audit([*startup, *controls])
                self.assertEqual(observed, {**ordinary, "bootstrap_opens": 4, "trace_sha256": observed["trace_sha256"]})
            missed = audit([trace_open(BOOTSTRAP_FILE, "O_RDONLY", error="EACCES"), *controls])
            self.assertEqual(missed, {**ordinary, "trace_sha256": missed["trace_sha256"]})

            for index, phase in ((1, "before_observed_setup"), (3, "during_setup_or_confined_controls"),
                                 (len(controls) - 1, "after_confined_controls")):
                findings = {}
                with self.subTest(index=index), self.assertRaisesRegex(ValueError, "unexpected_import_read"):
                    audit([*early, *controls[:index], early[1], *controls[index:]], findings=findings)
                self.assertEqual(findings["unexpected_read"]["phase"], phase)
            findings = {}
            with self.assertRaisesRegex(ValueError, "unexpected_import_read"):
                audit(controls, extra=b"".join([*early, exit_line]), findings=findings)
            self.assertEqual(findings["unexpected_read"]["phase"], "unknown")
            self.assertEqual(findings["unexpected_read"]["trace"], foreign.name)

            for events, reason in (
                ([*initial, *setup[:-1], *confined, exit_line], "incomplete_import_setup_trace"),
                ([*initial, *confined, exit_line], "incomplete_import_setup_trace"),
                ([*initial, *setup, *confined[:-1], exit_line], "incomplete_import_control_trace"),
                ([*initial, *setup, *confined[:-1], trace_open(deny, read, error="EPERM"), exit_line],
                 "incomplete_import_control_trace"),
                ([setup[1], *controls], "misordered_import_setup_trace"),
                ([*initial[:1], *setup, *confined, exit_line], "misordered_import_setup_trace"),
                ([*initial, *setup, *setup[1:2], *confined, exit_line], "incomplete_import_setup_trace"),
                (controls[:-1], "incomplete_or_failed_import_trace"),
            ):
                with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                    audit([*early, *events])

            for reason, event in unapproved_bootstrap_reads().items():
                with self.subTest(reason=reason), self.assertRaisesRegex(
                        ValueError, "unexpected_import_read|import_write_outside_attempt"):
                    audit([*early, event, *controls])
            with self.assertRaisesRegex(ValueError, "ambiguous worker open flags"):
                audit([*early, trace_open(BOOTSTRAP_FILE, "O_RDONLY|O_RDONLY"), *controls])
            with self.assertRaisesRegex(ValueError, "scientific_input_open_attempt"):
                audit([*early, trace_open(science / "forbidden.root", read), *controls])
            for name in ("kaon", "pion"):
                path = source.parent / name
                path.mkdir()
                with self.subTest(dir=name), self.assertRaisesRegex(ValueError, "unexpected_import_read"):
                    audit([*early, *controls[:-1], trace_open(path, LIST_DIRECTORY), exit_line])
                missed = audit([*early, *controls[:-1], trace_open(path, LIST_DIRECTORY, error="EACCES"), exit_line])
                self.assertEqual(missed, {**ordinary, "bootstrap_opens": 4, "trace_sha256": missed["trace_sha256"]})

    def test_strict_trace_denial_and_file_access(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            allowed, denied, scratch = root / "allowed", root / "forbidden", root / "scratch"
            allowed.touch()
            denied.touch()
            scratch.mkdir()
            trace = root / "access.23"
            science = root / "protected"
            science.mkdir()
            job = {"allow": str(allowed), "deny": str(denied), "read": [str(allowed)],
                   "directory": str(scratch), "write": str(scratch), "list": [],
                   "forbidden_inputs": [str(science)],
                   "runtime": {"package": {"canonical": str(root / "package")}}}
            setup = "O_CLOEXEC|O_RDONLY|O_NOFOLLOW|O_PATH"
            read = "O_RDONLY|O_CLOEXEC"
            events = [trace_open(allowed, read), trace_open(denied, read),
                      trace_open(allowed, setup), trace_open(scratch, setup),
                      trace_open(allowed, read), trace_open(denied, read, error="EACCES"),
                      trace_open(denied, read, error="EACCES"), b"+++ exited with 0 +++\n"]

            def audit(lines, findings=None):
                trace.write_bytes(b"".join(lines))
                return owner.imports_audit_traces([trace], job, 23, 65_536, findings)

            record = audit(events)
            self.assertTrue(record["confined_read_and_eacces"])
            self.assertEqual(record["setup_opens"], 2)
            self.assertEqual(record["read_capable_opens"], 0)
            tty = trace_open("/dev/tty", "O_RDWR|O_NONBLOCK", error="EACCES")
            tty = tty.replace(b"AT_FDCWD,", b"AT_FDCWD<" + os.fsencode(scratch) + b">,")
            terminal = audit([*events[:-1], tty, tty, events[-1]])
            self.assertEqual(terminal, {**record, "trace_sha256": terminal["trace_sha256"],
                                        "denied_terminal_lookups": 2})
            foreign_alias = scratch / "alias"
            foreign = root / "unapproved"
            foreign.touch()
            foreign_alias.symlink_to(foreign)
            findings = {}
            with self.assertRaisesRegex(ValueError, "unexpected_import_read"):
                audit([*events[:-1], trace_open(foreign_alias, read, target=foreign), tty, events[-1]], findings)
            self.assertEqual(findings, {"denied_terminal_lookups": 1, "unexpected_read": {
                "trace": trace.name, "line": len(events), "syscall": "openat", "request": str(foreign_alias),
                "decoded_target": str(foreign), "flags": ["O_CLOEXEC", "O_RDONLY"],
                "result": {"state": "opened", "fd": 4}, "phase": "after_confined_controls", "truncated": False}})
            extra = root / "access.24"
            extra.write_bytes(trace_open(foreign, read) + events[-1])
            trace.write_bytes(b"".join(events))
            findings = {}
            with self.assertRaisesRegex(ValueError, "unexpected_import_read"):
                owner.imports_audit_traces([trace, extra], job, 23, 65_536, findings)
            self.assertEqual(findings["unexpected_read"]["phase"], "unknown")
            self.assertEqual(findings["unexpected_read"]["trace"], extra.name)
            enotty = trace_open("/dev/tty", "O_RDWR|O_NONBLOCK", error="ENOTTY")
            self.assertEqual(audit([*events[:-1], enotty, events[-1]])["denied_terminal_lookups"], 0)
            write = trace_open(root / "escaped", "O_WRONLY|O_CREAT|O_CLOEXEC")
            denied_cache = trace_open(scratch / "cache", "O_WRONLY|O_CLOEXEC", error="EACCES")
            rejected_terminals = [
                trace_open(path, "O_RDWR|O_NONBLOCK", error="EACCES")
                for path in ("/dev/tty0", "tty", "../dev/tty", "/dev//tty")
            ] + [
                trace_open("/dev/tty", flags, error="EACCES")
                for flags in ("O_RDWR", "O_RDWR|O_NONBLOCK|O_CLOEXEC", "O_RDWR|O_NONBLOCK|O_TRUNC",
                              "O_RDWR|O_NONBLOCK|O_CREAT")
            ] + [
                tty.replace(b"AT_FDCWD<" + os.fsencode(scratch) + b">", b"3</dev>"),
                trace_open("/dev/tty", "O_RDWR|O_NONBLOCK", error="EPERM"),
                trace_open("/dev/tty", "O_RDWR|O_NONBLOCK"),
            ]
            for attempt in rejected_terminals:
                with self.assertRaisesRegex(ValueError, "denied_import_write|import_write_outside_attempt"):
                    audit([*events[:-1], attempt, events[-1]])
            for bad in (events[:-1], events[:2] + events[3:], events[:6] + events[7:],
                        [*events[:5], trace_open(denied, read, error="EPERM"), *events[6:]],
                        [*events[:5], trace_open(denied, read), *events[6:]],
                        [*events[:-1], write, events[-1]], [*events[:-1], denied_cache, events[-1]],
                        [*events[:-1], trace_open(root / "foreign", read), events[-1]],
                        [*events[:-1], trace_open(science / "unused", read, error="EACCES"), events[-1]],
                        [*events[:2], trace_open(allowed, setup, target=denied), *events[3:]]):
                with self.subTest(bad=bad):
                    with self.assertRaises(ValueError):
                        audit(bad)


@contextmanager
def fresh_login_namespace():
    with patch.dict(sys.modules):
        sys.modules.pop("farm_env", None)
        sys.modules.pop("farm_env.ltsep_paths", None)
        yield


@contextmanager
def deny_checkout_listing(checkout):
    from importlib import _bootstrap_external

    listdir = _bootstrap_external._os.listdir

    def confined_listdir(path):
        if path == str(checkout):
            raise PermissionError(errno.EACCES, "checkout listing denied")
        return listdir(path)

    with patch.object(_bootstrap_external._os, "listdir", side_effect=confined_listdir):
        yield


@unittest.skipUnless(sys.platform == "linux", "Linux startup and process-bound fixtures")
class IsolatedImportProcesses(unittest.TestCase):
    def test_bootstrap_orders_denial_and_confinement_before_normal_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            here = owner.private_dir(root / "native")
            scratch = owner.private_dir(here / "scratch")
            diagnostics = owner.private_dir(root / "native-diagnostics")
            job = {"directory": str(here), "scratch": str(scratch), "side": "native",
                   "diagnostics": str(diagnostics),
                   "allow": str(root / "allow.txt"), "deny": str(root / "deny.txt"),
                   "read": [str(root / "allow.txt")], "list": [], "write": str(here), "abi": 6,
                   "runtime": {"interpreter": {"lexical": sys.executable}, "binary_paths": ["/usr/bin"],
                               "python_paths": ["/approved/python"], "library_paths": ["/approved/lib"],
                               "user": "fixture", "root_environment": {}}}
            events = []

            def open_control(path):
                events.append(path.name)
                if events.count("deny.txt") == 2:
                    return {"state": "open_failed", "errno": errno.EACCES}
                return {"state": "readable"}

            def execute(executable, arguments, environment):
                events.append("exec")
                self.assertEqual(executable, sys.executable)
                self.assertEqual(arguments[:2], [sys.executable, "-B"])
                self.assertEqual(environment["LD_LIBRARY_PATH"], "/approved/lib")
                self.assertNotIn("ROOTSYS", environment)
                self.assertEqual(environment["PYTHONNOUSERSITE"], "1")
                self.assertEqual(environment["MPLCONFIGDIR"], str(scratch))
                self.assertTrue((scratch / "bootstrap.json").is_file())
                raise SystemExit(71)

            flags = SimpleNamespace(isolated=True, no_site=True, dont_write_bytecode=True)
            def confines(read, writable, *, list_paths):
                self.assertEqual(read, job["read"])
                self.assertEqual(writable, here)
                self.assertEqual(list_paths, [])
                events.append("confine")
                return 6

            with patch.object(owner.sys, "flags", flags), patch.object(owner.Path, "cwd", return_value=here), \
                    patch.object(owner, "control_open", side_effect=open_control), \
                    patch.object(owner, "confine", side_effect=confines), \
                    patch.object(owner, "imports_restrict_process", side_effect=lambda: events.append("filter")), \
                    patch.object(os, "execve", side_effect=execute):
                with self.assertRaisesRegex(SystemExit, "71"):
                    owner.imports_child_entry(json.dumps(job), "bootstrap", str(diagnostics / "job.json"), "a", "b")
            self.assertEqual(events, ["allow.txt", "deny.txt", "confine", "filter", "allow.txt", "deny.txt", "exec"])

    def test_timeout_reaps_owned_process_and_preserves_private_storage(self):
        import time

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            here = owner.private_dir(root / "native")
            scratch = owner.private_dir(here / "scratch")
            diagnostics = owner.private_dir(root / "native-diagnostics")
            job = {"directory": str(here), "scratch": str(scratch),
                   "diagnostics": str(diagnostics),
                   "runtime": {"tracer": {"lexical": "/fixture/strace"},
                               "interpreter": {"lexical": sys.executable}, "binary_paths": ["/usr/bin"],
                               "python_paths": [], "library_paths": [], "user": "fixture", "root_environment": {}},
                   "sources": {owner.SOURCE_PATHS[0]: {"sha256": "b" * 64}}}
            limits = {"file": 1_000_000, "memory": 256 * 1024**2, "space": 1_000_000,
                      "entries": 100, "deadline": time.monotonic() + 0.3}
            spawn = subprocess.Popen
            children = []

            def replacement(command, **kwargs):
                process = spawn([sys.executable, "-I", "-S", "-B", "-c", "import time; time.sleep(20)"], **kwargs)
                children.append(process)
                return process

            status = {}
            previous = os.umask(0o077)
            try:
                with patch.object(owner.subprocess, "Popen", side_effect=replacement):
                    with self.assertRaisesRegex(ValueError, "import_probe_timeout"):
                        owner.imports_run_child(job, root, limits, status, lambda: None)
            finally:
                os.umask(previous)
            self.assertIsNotNone(children[0].poll())
            self.assertNotEqual(status["exit_code"], 0)
            self.assertTrue((diagnostics / "job.json").is_file())
            self.assertTrue((diagnostics / "child.log").is_file())

    def test_detached_resolver_observes_different_outpath_without_running_charge(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            checkout = root / "checkout"
            volatile = root / "volatile"
            combined = volatile / "OUTPUT/Analysis/KaonLT"
            combined.mkdir(parents=True)
            charge = checkout / owner.IMPORT_CALLERS["charge"][0]
            charge.parent.mkdir(parents=True)
            charge.write_bytes((owner.REPO / owner.IMPORT_CALLERS["charge"][0]).read_bytes())
            helper = checkout / owner.LOGIN_HELPER
            helper.parent.mkdir()
            helper.write_bytes((owner.REPO / owner.LOGIN_HELPER).read_bytes())
            (checkout / "OUTPUT").symlink_to(volatile / "OUTPUT", target_is_directory=True)
            skim = root / "Skim_ROOTfiles/Analysis/KaonLT"
            skim.mkdir(parents=True)
            util = root / "utility"
            util.mkdir()
            callers = {}
            for label, (_, *mode) in owner.IMPORT_CALLERS.items():
                callers[label] = {"LTANAPATH": str(checkout), "VOLATILEPATH": str(volatile), "ANATYPE": "Kaon",
                                  "UTILPATH": str(util), "SKIMPATH": str(skim.parent.parent),
                                  "OUTPATH": str(checkout / "OUTPUT/Analysis/KaonLT" if mode else util / "OUTPUT/None")}
            runtime = {"package": {"canonical": str(root)}, "utility": {"canonical": str(util)},
                       "account": {"name": "fixture", "uid": os.geteuid()}}
            job = {"runtime": runtime, "volatile": str(volatile), "inputs": {
                       "charge_skim_dir": {"canonical": str(skim)}, "skim_dir_cache": {"canonical": str(skim)},
                       "combined_dir": {"canonical": str(combined)}},
                   "sources": {path.relative_to(checkout).as_posix(): {"sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                               for path in (charge, helper)}}

            def installed(caller, *mode):
                label, = (label for label, (name, *expected) in owner.IMPORT_CALLERS.items()
                          if Path(caller) == checkout / name and mode == tuple(expected))
                return SimpleNamespace(USER=os.getlogin(), **callers[label])

            def observe_resolver():
                with patch.object(owner, "REPO", checkout), patch.object(sys, "path", sys.path.copy()), \
                        fresh_login_namespace(), deny_checkout_listing(checkout), \
                        patch.dict(sys.modules, {"ltsep": SimpleNamespace(Root=installed, __file__=str(root / "ltsep.py"))}), \
                        patch.dict(os.environ, {"USER": "fixture", "LOGNAME": "fixture"}, clear=True), \
                        patch.object(os, "getlogin", side_effect=OSError(errno.ENOTTY, "detached fixture")):
                    return owner.imports_resolver_observation(job)

            (root / "ltsep.py").touch()
            result = observe_resolver()
            self.assertTrue(result["login_fallback_used"])
            self.assertEqual(result["callers"]["reader"]["outpath"][1], str(combined))
            self.assertEqual(result["callers"]["charge"]["outpath"][1], str(util / "OUTPUT/None"))
            self.assertEqual(result["charge_presence"]["canonical"], str(skim))
            job["volatile"] = str(root)
            with self.assertRaisesRegex(ValueError, "installed_volatile_mismatch"):
                observe_resolver()


@unittest.skipUnless(sys.platform == "linux", "POSIX import origin and lifecycle fixtures")
class IsolatedImportResults(unittest.TestCase):
    SOURCE_MODULES = {"rand_sub": "src/cuts/rand_sub.py", "get_eff_charge": "src/normalize/get_eff_charge.py",
                      "background_config": "src/utility/background_config.py", "prompt_trees": "src/utility/prompt_trees.py",
                      "apply_cuts": "src/cuts/apply_cuts.py", "joint_d_statistics": "src/cuts/joint_d_statistics.py",
                      "getRunNumbers": "src/setup/getRunNumbers.py"}

    def test_authenticated_namespace_load_without_checkout_listing(self):
        import importlib

        raw = (owner.REPO / owner.LOGIN_HELPER).read_bytes()
        sources = {owner.LOGIN_HELPER: {"sha256": hashlib.sha256(raw).hexdigest()}}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            checkout = root / "checkout"
            helper = checkout / owner.LOGIN_HELPER
            helper.parent.mkdir(parents=True)
            helper.write_bytes(raw)
            shadow = root / "shadow/farm_env"
            shadow.mkdir(parents=True)
            (shadow / "__init__.py").write_text("raise AssertionError('shadow executed')\n", encoding="utf-8")
            with patch.object(owner, "REPO", checkout), deny_checkout_listing(checkout):
                with fresh_login_namespace(), patch.object(sys, "path", [str(checkout)]):
                    with self.assertRaisesRegex(ModuleNotFoundError, "farm_env"):
                        importlib.import_module("farm_env.ltsep_paths")
                search = [str(shadow.parent), *sys.path]
                with fresh_login_namespace(), patch.object(sys, "path", search.copy()):
                    module = owner.load_confined_login_helper(sources)
                    from farm_env import ltsep_paths
                    from farm_env.ltsep_paths import create_ltsep_root

                    self.assertIs(module, ltsep_paths)
                    self.assertIs(module.create_ltsep_root, create_ltsep_root)
                    self.assertEqual(Path(module.__file__), helper)
                    self.assertEqual(sys.modules["farm_env"].__path__, [str(helper.parent)])
                    self.assertEqual(sys.path, search)
                with fresh_login_namespace():
                    substitute = ModuleType("farm_env.ltsep_paths")
                    substitute.__file__ = str(helper)
                    sys.modules[substitute.__name__] = substitute
                    with self.assertRaisesRegex(ValueError, "login_helper_preloaded"):
                        owner.load_confined_login_helper(sources)
                    self.assertIs(sys.modules[substitute.__name__], substitute)
                with fresh_login_namespace():
                    helper.write_text("raise AssertionError('changed source executed')\n", encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "confined_caller_source_drift"):
                        owner.load_confined_login_helper(sources)
                    self.assertNotIn("farm_env", sys.modules)
                    helper.unlink()
                    alias_target = root / "ltsep_paths.py"
                    alias_target.write_bytes(raw)
                    helper.symlink_to(alias_target)
                    with self.assertRaisesRegex(ValueError, "confined_caller_source_drift"):
                        owner.load_confined_login_helper(sources)
                    self.assertNotIn("farm_env.ltsep_paths", sys.modules)

    def test_real_login_guard_checks_parent_worker_and_source_identity(self):
        import pwd

        account = {"name": "fixture", "uid": os.geteuid()}
        sources = {owner.LOGIN_HELPER: {"sha256": hashlib.sha256(
            (owner.REPO / owner.LOGIN_HELPER).read_bytes()).hexdigest()}}
        environment = {"USER": account["name"], "LOGNAME": account["name"]}
        record = SimpleNamespace(pw_name=account["name"], pw_uid=account["uid"])
        with patch.dict(os.environ, environment, clear=True), patch.object(pwd, "getpwuid", return_value=record) as lookup:
            self.assertEqual(owner.effective_account(), account)
            lookup.assert_called_once_with(account["uid"])
            with patch.object(pwd, "getpwuid", side_effect=KeyError):
                with self.assertRaisesRegex(ValueError, "effective_login_unresolved"):
                    owner.effective_account()
            for key in owner.LOGIN_NAMES:
                with patch.dict(os.environ, {key: "different"}):
                    with self.assertRaisesRegex(ValueError, "conflicting_or_invalid_login_identity"):
                        owner.effective_account()
            with fresh_login_namespace(), patch.object(os, "getlogin", return_value=account["name"]) as direct:
                result = owner.confined_login(account, sources)
                self.assertEqual(result["detached"], {"state": "available"})
                self.assertFalse(result["fallback_used"])
                self.assertIs(os.getlogin, direct)
                with self.assertRaisesRegex(ValueError, "confined_login_binding_mismatch"):
                    owner.confined_login({**account, "uid": account["uid"] + 1}, sources)
                with self.assertRaisesRegex(ValueError, "confined_caller_source_drift"):
                    owner.confined_login(account, {owner.LOGIN_HELPER: {"sha256": "0" * 64}})
            with fresh_login_namespace(), patch.object(os, "getlogin", return_value="different"):
                with self.assertRaisesRegex(ValueError, "confined_login_identity_mismatch"):
                    owner.confined_login(account, sources)
            for number in (errno.EACCES, errno.ENOTTY):
                with fresh_login_namespace(), patch.object(os, "getlogin", side_effect=OSError(number, "fixture")) as fresh:
                    self.assertIs(os.getlogin, fresh)
                    result = owner.confined_login(account, sources)
                    self.assertEqual(result, {"guard": owner.LOGIN_HELPER, "identity_consistent": True,
                                              "detached": {"state": "failed", "errno": number}, "fallback_used": True})
                    self.assertIs(os.getlogin, sys.modules["farm_env.ltsep_paths"]._safe_login_name)
                    self.assertEqual(os.getlogin(), account["name"])
                    self.assertNotIn(account["name"], json.dumps(result))
                    child = subprocess.run(
                        [sys.executable, "-I", "-S", "-B", "-c",
                         "import os, posix; assert os.getlogin is posix.getlogin"],
                        start_new_session=True, capture_output=True, timeout=10, check=False)
                    self.assertEqual(child.returncode, 0, child.stderr)

    def test_worker_import_order_errors_and_module_origins(self):
        import importlib
        import importlib.metadata
        import inspect

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            checkout, runtime, scratch = [owner.private_dir(root / name) for name in ("checkout", "runtime", "scratch")]
            package = owner.private_dir(runtime / "ltsep")
            init = package / "__init__.py"
            init.touch()
            definition = package / "ltsep.py"
            definition.touch()
            events = []
            sources, modules = {}, {}
            fields = dict(USER="fixture", ANATYPE="Kaon", LTANAPATH=str(checkout), UTILPATH=str(root),
                          VOLATILEPATH=str(root), OUTPATH=str(root), SKIMPATH=str(root))
            for name in (*owner.IMPORT_MODULES, *self.SOURCE_MODULES):
                if name in self.SOURCE_MODULES:
                    relative = self.SOURCE_MODULES[name]
                    path = checkout / relative
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.write_bytes(b"# simulated source\n")
                    sources[relative] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                elif name == "ltsep":
                    path = init
                else:
                    path = runtime / (name + ".py")
                    path.touch()
                modules[name] = SimpleNamespace(__file__=str(path), __version__="fixture", lt=SimpleNamespace(**fields))
            modules["ltsep"].Root = object()
            modules["ltsep"].Misc = object()
            helper = checkout / owner.LOGIN_HELPER
            helper.parent.mkdir()
            helper.write_bytes((owner.REPO / owner.LOGIN_HELPER).read_bytes())
            sources[owner.LOGIN_HELPER] = {"sha256": hashlib.sha256(helper.read_bytes()).hexdigest()}
            modules["ROOT"].gROOT = SimpleNamespace(SetBatch=lambda mode: events.append(("batch", mode)),
                                                   IsBatch=lambda: True, GetVersion=lambda: "simulated-root")
            modules["ROOT"].TH1 = SimpleNamespace(AddDirectory=lambda mode: events.append(("TH1", mode)))
            modules["ROOT"].gInterpreter = SimpleNamespace(Declare=lambda code: events.append("declare") or True)
            fake_sys = SimpleNamespace(path=["", str(runtime)], modules=sys.modules, executable=sys.executable,
                                       prefix=str(runtime), base_prefix=sys.base_prefix,
                                       version=sys.version, flags=sys.flags)
            job = {"side": "native", "directory": str(root), "scratch": str(scratch), "sources": sources,
                   "runtime": {"package": {"canonical": str(package)}, "roots": [str(runtime)],
                               "account": {"name": "fixture", "uid": os.geteuid()},
                               "python_paths": [str(runtime)]}, "inputs": {"skim_dir": {"lexical": str(root)}}}
            cases = (
                ("native", None, None, None, errno.EACCES),
                ("relocated", None, None, None, errno.ENOTTY),
                ("relocated", None, None, None, None),
                ("native", "rand_sub", ModuleNotFoundError("fixture", name="root_numpy"), "ModuleNotFoundError", errno.ENOTTY),
                ("relocated", "get_eff_charge", ImportError("fixture binary load failed"), "ImportError", errno.EACCES),
                ("native", "matplotlib", PermissionError(errno.EACCES, "fixture cache"), "PermissionError", errno.EACCES),
                ("native", "uproot", SimpleNamespace(__file__=str(root / "foreign.py")), "ImportProbeError", errno.ENOTTY),
            )
            find_spec = importlib.machinery.PathFinder.find_spec

            def find_runtime_module(name, *args, **kwargs):
                return SimpleNamespace(origin=str(init)) if name == "ltsep" else find_spec(name, *args, **kwargs)

            for side, name, behavior, error_type, login_errno in cases:
                with self.subTest(side=side, name=name, errno=login_errno):
                    events.clear()
                    job["side"] = side
                    fake_sys.path = ["", str(runtime)]
                    (root / "foreign.py").touch()

                    def load(module):
                        events.append(module)
                        if module in ("rand_sub", "get_eff_charge"):
                            self.assertEqual(os.getlogin(), "fixture")
                        if module != name:
                            return modules[module]
                        if isinstance(behavior, Exception):
                            raise behavior
                        return behavior

                    with fresh_login_namespace(), deny_checkout_listing(checkout), \
                            patch.object(owner, "sys", fake_sys), patch.object(owner, "REPO", checkout), \
                            patch.object(owner, "OWNER", checkout / "testing/run_combined_root_equivalence.py"), \
                            patch.object(owner, "imports_load_helpers", return_value=(core, checker)), \
                            patch.object(importlib, "import_module", side_effect=load), \
                            patch.object(importlib.machinery.PathFinder, "find_spec", side_effect=find_runtime_module), \
                            patch.object(inspect, "getfile", return_value=str(definition)), \
                            patch.object(os, "getlogin", return_value="fixture",
                                         side_effect=OSError(login_errno, "fixture login") if login_errno else None), \
                            patch.dict(os.environ, {"USER": "fixture", "LOGNAME": "fixture"}, clear=True), \
                            patch.object(owner, "read_cohort", side_effect=AssertionError("cohort must not run")), \
                            patch.object(owner, "observe", side_effect=AssertionError("comparison must not run")), \
                            patch.object(owner, "charge_records", side_effect=AssertionError("charge must not run")):
                        owner.imports_worker(job, "b" * 64)
                    output = scratch / "imports.json"
                    receipt = json.loads(output.read_bytes())
                    output.unlink()
                    self.assertEqual(events[:3], ["ROOT", "ltsep", "numpy"])
                    self.assertIn("login_guard", receipt, receipt)
                    if side == "native":
                        self.assertLess(events.index("declare"), events.index("rand_sub"))
                    else:
                        self.assertNotIn("rand_sub", events)
                    self.assertEqual(receipt["detached_login"], {"state": "failed", "errno": login_errno}
                                     if login_errno else {"state": "available"})
                    self.assertEqual(receipt["login_guard"]["fallback_used"], bool(login_errno))
                    if error_type is None:
                        self.assertEqual(receipt["stage"], "complete")
                        self.assertTrue(receipt["typed_reader"])
                        self.assertIsNone(receipt["failure"])
                    else:
                        self.assertEqual(receipt["stage"], name)
                        self.assertEqual(receipt["failure"]["type"], error_type)

    def test_incomplete_and_contradictory_child_success_are_refused(self):
        job = {"side": "native", "abi": 6, "runtime": {"interpreter": {"lexical": "/fixture/python"}}}
        child = {"side": "native", "pid": 17, "sid": 19, "job_sha256": "a", "stage": "complete", "failure": None,
                 "start": {"interpreter": "/fixture/python", "site_processed": True, "no_bytecode": True}}
        controls = {"pid": 17, "sid": 19, "abi": 6, "socket_and_group_filter": True,
                    "before": [{"state": "readable"}] * 2,
                    "after": [{"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}]}
        access = {"confined_read_and_eacces": True}
        with self.assertRaisesRegex(ValueError, "incomplete_worker_import_observation"):
            owner.imports_check_child(job, "a", child, controls, access, 19)
        with self.assertRaisesRegex(ValueError, "contradictory_import_child_failure"):
            owner.imports_check_child(job, "a", {**child, "failure": {"type": "ImportError"}}, controls, access, 19)
        with self.assertRaisesRegex(ValueError, "import_child_binding_mismatch"):
            owner.imports_check_child(job, "a", child, controls, {"confined_read_and_eacces": False}, 19)

    def test_comparison_workers_apply_real_guard_after_confinement(self):
        checkout = owner.REPO
        path_by_label = {label: checkout / owner.IMPORT_CALLERS[label][0]
                         for label in ("reader", "normalization")}
        sources = {str(path.relative_to(checkout).as_posix()): {"sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                   for path in [checkout / owner.LOGIN_HELPER, *path_by_label.values()]}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            fields = dict.fromkeys(owner.CALLER_FIELDS, str(root))
            fields["ANATYPE"] = owner.ANATYPE
            modules = {path.stem: SimpleNamespace(__file__=str(path), lt=SimpleNamespace(USER="fixture", **fields))
                       for path in path_by_label.values()}
            fake_root = SimpleNamespace(__name__="ROOT", __file__="fixture-root.py",
                                        gROOT=Mock(), TH1=Mock())
            for side in ("native", "portable", "negative", "wrong_mapping"):
                with self.subTest(side=side):
                    here = owner.private_dir(root / side)
                    scratch = owner.private_dir(here / "scratch")
                    job_path = here / "job.json"
                    job = {"side": "portable" if side == "wrong_mapping" else side,
                           "binding": "fixture", "limits": LIMITS, "read_paths": [], "support": {}, "cohort": {},
                           "account": {"uid": os.geteuid(), "name": "fixture"}, "caller_sources": sources,
                           "caller_paths": dict.fromkeys(path_by_label, fields), "context": {}, "run_lists": {},
                           "control": str(root / "control"), "timing_path": str(root / "timing.csv")}
                    if side == "wrong_mapping":
                        job["caller_paths"]["normalization"] = {**fields, "ANATYPE": "different"}
                    job_path.write_bytes(core.encode(job))
                    order = []

                    def observe(*_args, **_kwargs):
                        order.append("reader")
                        from farm_env import ltsep_paths
                        self.assertIs(os.getlogin, ltsep_paths._safe_login_name)
                        self.assertEqual(ltsep_paths.__file__, str(checkout / owner.LOGIN_HELPER))
                        sys.modules.update(modules)
                        return {}, {}

                    def charge(*_args, **_kwargs):
                        order.append("normalization")
                        from farm_env.ltsep_paths import create_ltsep_root
                        self.assertIs(create_ltsep_root, sys.modules["farm_env.ltsep_paths"].create_ltsep_root)
                        self.assertEqual(os.getlogin(), "fixture")
                        return {"factors": {}}

                    def control_open(path, *args, **kwargs):
                        if path == job["control"]:
                            raise PermissionError(errno.EACCES, "fixture")
                        return open(path, *args, **kwargs)

                    output = io.StringIO()
                    with fresh_login_namespace(), deny_checkout_listing(checkout), \
                            patch.object(Path, "cwd", return_value=here), patch.object(sys, "path", sys.path.copy()), \
                            patch.dict(sys.modules, {"ROOT": fake_root, "numpy": SimpleNamespace(
                                __name__="numpy", __file__="fixture-numpy.py"), "ltsep": SimpleNamespace(
                                __name__="ltsep", __file__="fixture-ltsep.py")}), \
                            patch.dict(os.environ, {"USER": "fixture", "LOGNAME": "fixture"}, clear=True), \
                            patch.object(os, "getlogin", side_effect=OSError(errno.EACCES, "fixture")) as fresh, \
                            patch("resource.setrlimit"), patch.object(owner, "open", create=True, side_effect=control_open), \
                            patch.multiple(owner, confine=Mock(side_effect=lambda *_a, **_k: order.append("confined") or 6),
                                           file_identity=Mock(return_value={}), observe=observe, charge_records=charge,
                                           read_cohort=Mock(return_value={}), timing_records=Mock(return_value={})), \
                            redirect_stdout(output):
                        if side == "wrong_mapping":
                            with self.assertRaisesRegex(ValueError, "comparison_caller_mapping_mismatch"):
                                owner.child(job_path)
                            self.assertEqual(order, ["confined", "reader"])
                            continue
                        owner.child(job_path)
                        if side == "negative":
                            self.assertIs(os.getlogin, fresh)
                            fresh.assert_not_called()
                            self.assertNotIn("farm_env", sys.modules)
                    result = json.loads((scratch / "observation.json").read_bytes())
                    self.assertNotIn("confined_login", result)
                    if side == "negative":
                        self.assertEqual(order, ["confined"])
                        self.assertTrue(result["denied_control"])
                        self.assertEqual(output.getvalue(), "")
                    else:
                        self.assertEqual(order, ["confined", "reader", "normalization"])
                        login = json.loads(output.getvalue())["confined_login"]
                        self.assertEqual(login["detached"], {"state": "failed", "errno": errno.EACCES})
                        self.assertTrue(login["identity_consistent"] and login["fallback_used"])

    def simulated_receipt(self, *, abi=6, drift=None, child_check=None):
        """Synthetic parent lifecycle. No package import, tracer or kernel claim."""
        import pwd
        import resource

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            checkout, volatile, combined, skim, platform_dir, request, config = IsolatedImportPlacement().layout(root)
            expected = "a" * 40
            config.update(schema=checker.FORMAT, published_commit=expected, strace="/fixture/strace",
                          library_paths=[], python_paths=[], limits={"memory_bytes": 256 * 1024**2,
                          "max_file_bytes": checker.MAX_EVIDENCE_BYTES, "max_entries": 128,
                          "max_row_bytes": 65_536, "timeout_seconds": 5})
            request.write_bytes(core.encode(config))
            package = platform_dir / "ltsep"
            pathing = package / "PATH_TO_DIR"
            pathing.mkdir(parents=True)
            utility = root / "utility"
            utility.mkdir()
            roles = {"canonical": str(package), "lexical": str(package)}
            platform_config = pathing / "fixture.path"
            platform_config.write_bytes(b"# synthetic binding")
            runtime = {"roots": [str(platform_dir)], "platform": [], "roles": [owner.imports_role(platform_dir)],
                       "interpreter": {"lexical": "/fixture/python"}, "tracer": {"lexical": "/fixture/strace"},
                       "package": roles, "library_paths": [], "python_paths": [], "root_environment": {},
                       "binary_paths": [], "user": "fixture",
                       "path_config": {"path": str(platform_config),
                                       "sha256": hashlib.sha256(platform_config.read_bytes()).hexdigest()},
                       "declared_inputs": {}, "utility": owner.imports_role(utility)}
            identity = {"branch": "refs/heads/test", "head": expected, "local_test": expected, "tracking_test": expected}
            sources = {owner.SOURCE_PATHS[0]: {"sha256": "1" * 64}}
            fields = {"ANATYPE": "Kaon", "LTANAPATH": str(checkout), "UTILPATH": str(root),
                      "VOLATILEPATH": str(volatile), "OUTPATH": str(combined), "SKIMPATH": str(skim)}
            resolved = {"anatype": "Kaon", "checkout": str(checkout), "utility": str(root),
                        "volatile": str(volatile), "outpath": [str(combined)] * 2, "skimpath": [str(skim)] * 2}
            children = []
            run_child = owner.imports_run_child
            if child_check in ("approved_trace", "unapproved_success"):
                for relative in self.SOURCE_MODULES.values():
                    path = checkout / relative
                    path.parent.mkdir(parents=True, exist_ok=True)
                    path.touch()
                    sources[relative] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest()}

            def observe_child(job, attempt, limits, status, recheck):
                recheck()
                side = job["side"]
                children.append(side)
                self.assertTrue(attempt.is_relative_to(volatile))
                self.assertFalse(attempt.is_relative_to(volatile / "OUTPUT"))
                protected = {str(checkout), str(volatile), str(combined), str(skim), str(request)}
                self.assertFalse(protected & set(job["read"] + job["list"]))
                self.assertTrue(Path(job["write"]).is_relative_to(attempt))
                if side == "native" and child_check is not None:
                    with patch.object(owner.subprocess, "Popen",
                                      side_effect=lambda *args, **kwargs: self.simulated_failed_worker(job, child_check)):
                        monitor = (patch.object(owner, "imports_footprint",
                                   side_effect=owner.ImportProbeError("import_attempt_space_limit"))
                                   if child_check == "monitor" else nullcontext())
                        with monitor:
                            run_child(job, attempt, limits, status, recheck)
                    return
                serial = len(children) + 10
                callers = {"normalization": fields}
                if side == "native":
                    callers["reader"] = fields
                imported = ("ltsep",) if side == "resolver" else (
                    *owner.IMPORT_MODULES, "get_eff_charge", "rand_sub" if side == "native" else "getRunNumbers")
                modules = {name: {"version": "simulated", "lexical": f"/fixture/runtime/{name}.py",
                                  "canonical": f"/fixture/runtime/{name}.py"} for name in imported}
                status.update(exit_code=0, child={"pid": serial, "sid": serial + 100,
                              "failure": None, "stage": "complete", "direct_callers": callers,
                              "modules": modules, "root_batch": side != "resolver", "typed_reader": side != "resolver",
                              "resolver": {"callers": {label: resolved for label in owner.IMPORT_CALLERS}}},
                              access={"synthetic": True, "traced_processes": 1, "read_capable_opens": len(modules),
                                      "initial_controls_readable": True, "confined_read_and_eacces": True},
                              controls={"synthetic": True, "abi": 6, "before": [{"state": "readable"}] * 2,
                                        "after": [{"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}]})
                if drift == "request":
                    request.write_bytes(b"changed by fixture")

            def source(_):
                if children and drift == "source":
                    return identity, {}
                return identity, sources

            args = ["--imports-only", "--spec", str(request), "--expected-published", expected,
                    "--expected-volatile", str(volatile)]
            flags = SimpleNamespace(isolated=True, no_site=True, dont_write_bytecode=True, optimize=sys.flags.optimize)
            output = io.StringIO()
            with patch.object(owner.sys, "flags", flags), patch.object(owner, "REPO", checkout), \
                    patch.object(owner, "imports_source", side_effect=source), \
                    patch.object(owner, "imports_load_helpers", return_value=(core, checker)), \
                    patch.object(owner, "imports_runtime", return_value=runtime), \
                    patch.object(owner, "imports_package"), patch.object(owner, "landlock_abi", return_value=(abi, None)), \
                    patch.object(owner, "imports_run_child", side_effect=observe_child), redirect_stdout(output):
                code = owner.imports_only(args)
            receipt = json.loads(output.getvalue())
            self.assertEqual(code, receipt["exit_code"])
            self.assertEqual(list(combined.iterdir()), [])
            self.assertEqual(list(skim.iterdir()), [])
            if abi < 3:
                self.assertEqual({path.name for path in volatile.iterdir()}, {"OUTPUT"})
            else:
                self.assertTrue(Path(receipt["attempt"]["path"]).is_dir())
            return receipt

    def simulated_failed_worker(self, job, child_check):
        diagnostics, scratch = Path(job["diagnostics"]), Path(job["scratch"])
        job_sha = hashlib.sha256((diagnostics / "job.json").read_bytes()).hexdigest()
        fault = {"type": "ModuleNotFoundError", "errno": None, "dependency": "root_numpy"}
        child = {"side": "native", "pid": 17, "sid": 19, "job_sha256": job_sha,
                 "stage": "rand_sub", "failure": fault, "modules": {"unverified-payload": {"version": "fixture"}}}
        module_reads = []
        if child_check == "combined":
            child["failure"] = {"type": "PermissionError", "errno": errno.EACCES}
        if child_check in ("approved_trace", "unapproved_success"):
            runtime = job["runtime"]
            package = Path(runtime["package"]["canonical"])
            module_dir = package.parent
            module_names = (set(owner.IMPORT_MODULES) | set(self.SOURCE_MODULES)) - {"getRunNumbers"}
            modules = {}
            for name in sorted(module_names):
                relative = self.SOURCE_MODULES.get(name)
                path = owner.REPO / relative if relative else (
                    package / "__init__.py" if name == "ltsep" else module_dir / (name + ".py"))
                path.touch()
                module_reads.append(path)
                modules[name] = {"lexical": str(path), "canonical": str(path), "version": "simulated"}
            modules["ltsep"].update(Root=str(package / "ltsep.py"), Misc=str(package / "ltsep.py"))
            module_reads.append(Path(runtime["path_config"]["path"]))
            resolved = {"ANATYPE": owner.ANATYPE, "LTANAPATH": str(owner.REPO),
                        "UTILPATH": str(Path(job["volatile"]).parent),
                        "VOLATILEPATH": job["volatile"], "OUTPATH": job["inputs"]["combined_dir"]["canonical"],
                        "SKIMPATH": job["inputs"]["skim_dir"]["canonical"]}
            detached = {"state": "failed", "errno": errno.EACCES}
            child.update(stage="complete", failure=None, modules=modules, root_batch=True, typed_reader=True,
                         direct_callers=dict.fromkeys(("reader", "normalization"), resolved),
                         detached_login=detached, login_guard={"guard": owner.LOGIN_HELPER, "detached": detached,
                                                               "fallback_used": True, "identity_consistent": True},
                         start={"interpreter": runtime["interpreter"]["lexical"],
                                "site_processed": True, "no_bytecode": True})
        if child_check == "unbound":
            child["job_sha256"] = "f" * 64
        if child_check == "contradictory":
            child.update(stage="complete", failure=None)
        if child_check == "malformed":
            fault["child_stage"] = "override"
        controls = {"pid": 17, "sid": 19, "abi": 5 if child_check == "verification" else 6,
                    "socket_and_group_filter": True, "before": [{"state": "readable"}] * 2,
                    "after": [{"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}]}
        (scratch / "imports.json").write_bytes(core.encode(child))
        (scratch / "bootstrap.json").write_bytes(core.encode(controls))
        if child_check == "scratch_retargeted":
            scratch.rename(scratch.with_name("old-scratch"))
            scratch.mkdir(mode=0o700)
            child.update(stage="complete", failure=None)
            (scratch / "imports.json").write_bytes(core.encode(child))
        allowed, denied = Path(job["allow"]), Path(job["deny"])
        setup = set(job["read"]) | set(job["list"]) | {job["write"]}
        read = "O_RDONLY|O_CLOEXEC"
        events = [trace_open(allowed, read), trace_open(denied, read)]
        events += [trace_open(path, "O_PATH|O_NOFOLLOW|O_CLOEXEC") for path in sorted(setup)]
        events += [trace_open(allowed, read), trace_open(denied, read, error="EACCES"),
                   trace_open(denied, read, error="EACCES")]
        events += [trace_open(path, read) for path in module_reads]
        if child_check in ("combined", "approved_trace", "unapproved_success"):
            events[:0] = bootstrap_trace_reads(job["directory"])
        if child_check in ("combined", "unapproved_success"):
            events.append(trace_open("/fixture-unlisted/read", read, target="/fixture-unlisted/descriptor"))
        if child_check in ("combined", "approved_trace", "unapproved_success"):
            tty = trace_open("/dev/tty", "O_RDWR|O_NONBLOCK", error="EACCES")
            events.append(tty.replace(b"AT_FDCWD,", b"AT_FDCWD<" + os.fsencode(job["directory"]) + b">,"))
        if child_check not in ("trace", "contradictory"):
            events.append(b"+++ exited with 0 +++\n")
        (diagnostics / "access.17").write_bytes(b"".join(events))
        process = Mock(pid=19, returncode=1 if child_check == "exit" else 0)
        process.wait.return_value = process.returncode
        context = Mock()
        context.__enter__ = Mock(return_value=process)
        context.__exit__ = Mock(return_value=False)
        return context

    def test_terminal_classification_and_unapproved_read_at_real_admission(self):
        for check in ("combined", "unapproved_success", "approved_trace"):
            with self.subTest(check=check):
                receipt = self.simulated_receipt(child_check=check, drift="source" if check == "combined" else None)
                native = receipt["children"]["native"]
                if check == "approved_trace":
                    self.assertEqual(receipt["status"], "scoped_imports_observed", receipt)
                    self.assertEqual(native["access"]["bootstrap_opens"], 4)
                    self.assertEqual(native["access"]["denied_terminal_lookups"], 1)
                    self.assertEqual(native["access"]["write_capable_opens"], 0)
                    continue
                self.assertEqual(receipt["status"], "blocked")
                self.assertEqual(set(receipt["children"]), {"native"})
                self.assertFalse({"child", "controls", "access"} & native.keys())
                self.assertNotIn("unverified-payload", json.dumps(receipt))
                if check == "combined":
                    self.assertEqual(receipt["first_blocker"], {
                        "stage": "native", "child_stage": "rand_sub", "type": "PermissionError", "errno": errno.EACCES,
                        "reason": "confined_child_failed", "child_evidence": "unverified",
                    })
                    self.assertEqual([item["reason"] for item in receipt["secondary_failures"]],
                                     ["unexpected_import_read", "reviewed_source_drift"])
                else:
                    self.assertEqual(receipt["first_blocker"]["reason"], "unexpected_import_read")
                findings = native["trace_findings"]
                self.assertEqual(findings["denied_terminal_lookups"], 1)
                self.assertEqual(findings["unexpected_read"]["decoded_target"], "/fixture-unlisted/descriptor")
                self.assertEqual(findings["unexpected_read"]["phase"], "after_confined_controls")

    def test_child_failure_precedes_trace_verification_and_preservation_failures(self):
        for check, expected in (("trace", "incomplete_or_failed_import_trace"),
                                ("verification", "import_child_binding_mismatch"),
                                ("scratch_retargeted", "probe_operation_failed"),
                                ("monitor", "import_attempt_space_limit"),
                                ("exit", "tracer_bootstrap_or_child_failed")):
            with self.subTest(check=check):
                receipt = self.simulated_receipt(child_check=check, drift="source")
                self.assertEqual(receipt["exit_code"], 1)
                self.assertEqual(receipt["status"], "blocked")
                self.assertEqual(receipt["first_blocker"], {
                    "stage": "native", "child_stage": "rand_sub", "type": "ModuleNotFoundError", "errno": None,
                    "reason": "confined_child_failed", "dependency": "root_numpy", "child_evidence": "unverified",
                })
                reasons = [failure["reason"] for failure in receipt["secondary_failures"]]
                if check == "scratch_retargeted":
                    # Depending on the imported helper, private_identity's
                    # Refusal is the origin of this blocked parent gate.
                    self.assertEqual(receipt["secondary_failures"][0]["check"], "worker_preservation")
                self.assertEqual(reasons, [expected, "reviewed_source_drift"], receipt)
                self.assertEqual(set(receipt["children"]), {"native"})
                self.assertFalse({"child", "controls", "access"} & receipt["children"]["native"].keys())
                self.assertNotIn("unverified-payload", json.dumps(receipt))

    def test_unauthenticated_diagnostics_and_unverified_success_are_not_admitted(self):
        for check, expected in (("unbound", "import_child_binding_mismatch"),
                                ("malformed", "contradictory_import_child_failure"),
                                ("contradictory", "incomplete_or_failed_import_trace")):
            with self.subTest(check=check):
                receipt = self.simulated_receipt(child_check=check)
                self.assertEqual(receipt["status"], "blocked")
                self.assertEqual(receipt["first_blocker"]["reason"], expected, receipt)
                self.assertNotIn("child_stage", receipt["first_blocker"])
                self.assertFalse({"child", "controls", "access"} & receipt["children"]["native"].keys())
                self.assertNotIn("unverified-payload", json.dumps(receipt))

    def test_exit_binding_failure_invalidates_previously_checked_child_observations(self):
        receipt = self.simulated_receipt(child_check="complete", drift="source")
        self.assertEqual(receipt["status"], "blocked")
        self.assertEqual(receipt["first_blocker"]["child_stage"], "rand_sub")
        self.assertEqual(receipt["first_blocker"]["child_evidence"], "unverified")
        self.assertEqual([item["reason"] for item in receipt["secondary_failures"]], ["reviewed_source_drift"])
        self.assertEqual(set(receipt["children"]), {"native", "relocated", "resolver"})
        for status in receipt["children"].values():
            self.assertFalse({"child", "controls", "access"} & status.keys())

    def test_simulated_terminal_receipt_and_drift(self):
        receipt = self.simulated_receipt()
        self.assertEqual(receipt["status"], "scoped_imports_observed", receipt)
        self.assertEqual(set(receipt["children"]), {"native", "relocated", "resolver"})
        self.assertEqual(receipt["startup"]["parity"], "withheld")
        for abi, drift, reason in ((1, None, "landlock_abi_below_3"),
                                    (6, "source", "reviewed_source_drift"), (6, "request", "private_request_drift")):
            with self.subTest(abi=abi, drift=drift):
                receipt = self.simulated_receipt(abi=abi, drift=drift)
                self.assertEqual(receipt["status"], "blocked", receipt)
                self.assertEqual(receipt["first_blocker"]["reason"], reason, receipt)


@unittest.skipUnless(HAS_ROOT and HAS_NUMPY, "disposable real PyROOT runtime unavailable")
class TinyROOT(unittest.TestCase):
    def test_typed_clone_and_portable_value_observation(self):
        from array import array
        import ROOT

        owner.add_source_paths()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp).resolve() / "tiny.root"
            output = ROOT.TFile.Open(str(path), "CREATE")
            tree = ROOT.TTree(checker.KAON, checker.KAON)
            count, value, floats = array("i", [0]), array("q", [0]), array("d", [0.0, -0.0])
            tree.Branch("n", count, "n/I")
            tree.Branch("value", value, "value/L")
            tree.Branch("floats", floats, "floats[n]/D")
            for n in (0, 2, 1):
                count[0], value[0] = n, 2 ** 60 + n
                tree.Fill()
            tree.Write()
            output.Close()
            infile = ROOT.TFile.Open(str(path), "READ")
            source = core.root_key(infile, checker.KAON, "TTree")
            schema = core.schema_of(source)
            span = [{"run": 1, "occurrence": 0, "start": 0, "length": 3, "local_start": 0,
                     "source": core.file_identity(path)["sha256"], "tree": checker.KAON}]
            core.load_payload_reader(ROOT)
            expected, _ = core.observe_tree(ROOT, source, schema, span, {"all": range(3)}, "kaon_data", checker.KAON, LIMITS)
            destination = ROOT.TFile.Open(str(path.with_name("relocated.root")), "CREATE")
            clone = source.CloneTree(-1, "fast")
            clone.Write(checker.KAON, ROOT.TObject.kOverwrite)
            destination.Close()
            infile.Close()
            exported = ROOT.TFile.Open(str(path.with_name("relocated.root")), "READ")
            actual, _ = core.observe_tree(ROOT, core.root_key(exported, checker.KAON, "TTree"),
                                          schema, span, {"all": range(3)}, "kaon_data", checker.KAON, LIMITS)
            exported.Close()
            self.assertEqual(expected, actual)


if __name__ == "__main__":
    unittest.main(verbosity=2)
