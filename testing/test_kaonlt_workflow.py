"""Workflow regression fixtures, not analysis or farm validation."""
import copy
from contextlib import redirect_stdout
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import zipfile

MODULE = Path(__file__).resolve().parents[1] / "tools/kaonlt_workflow.py"
spec = importlib.util.spec_from_file_location("kaonlt_workflow", MODULE)
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.repo = self.base / "repo"
        self.repo.mkdir()
        (self.base / "reviewed-evidence").write_bytes(b"actual fixture review evidence\n")
        self.g("init", "-q")
        self.g("config", "user.name", "workflow-fixture")
        self.g("config", "user.email", "fixture@example.invalid")
        self.g("config", "core.autocrlf", "false")
        self.g("remote", "add", "origin", "https://github.com/trottar/lt_analysis.git")
        for name in w.CORE:
            self.write(name, "fixture " + name + "\n")
        self.write("tools/kaonlt_workflow.py", MODULE.read_text(encoding="utf-8"))
        self.write("tools/check_memory_health.py", "print('MEMORY HEALTH: PASS')\n")
        self.write("tools/update_memory_manifest.py", "# fixture control\n")
        self.write("docs/memory/manifest.json", "{}\n")
        self.write(".gitattributes", "* text=auto\n")
        self.write("src/physics.py", "VALUE=1\n")
        self.write("run_Prod_Analysis.sh", "#!/bin/bash\nexit 0\n")
        self.write("testing/owner.py", "COMMAND=['./run_Prod_Analysis.sh','4p4','2p74']\n"
                   "import argparse\np=argparse.ArgumentParser()\n"
                   "p.add_argument('--source-commit')\np.add_argument('--repo')\n")
        self.write("testing/checker.py", "# existing checker\n")
        self.write("testing/collector.py", "# existing collector\n")
        self.g("add", ".")
        # These commits exist only in disposable fixture repositories.
        self.g("commit", "-qm", "fixture")
        self.head = self.g("rev-parse", "HEAD").strip()
        self.req = {"schema": w.SCHEMA, "id": "fixture", "operation": "analysis",
                    "objective": "Check workflow only", "science_gate": "unchanged",
                    "model": {"name": "GPT-6.2", "reasoning": "High"},
                    "source_paths": ["src", "testing", "run_Prod_Analysis.sh"],
                    "new_files": [], "inputs": [], "expected_outputs": []}
        self.count = 0

    def g(self, *args):
        return subprocess.run(["git", *args], cwd=self.repo, check=True,
                              capture_output=True, text=True).stdout

    def write(self, name, text):
        p = self.repo / name
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("w", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
        return p

    def out(self):
        self.count += 1
        return self.base / (str(self.count) + ".zip")

    def prepare(self, req=None):
        path = self.out()
        w.prepare(self.repo, req or self.req, path)
        return path

    def receipt(self, packet, gate):
        members, req, source = w.packet_read(packet)
        return {**w.review_binding(req, source, gate, members), "actor": "external-reviewer",
                "status": "PASS", "checks": {k: "PASS" for k in w.REVIEW_CHECKS[gate]},
                "evidence": [{"reference": "reviewed-evidence",
                              "sha256": w.sha((self.base / "reviewed-evidence").read_bytes())}]}

    def reviewed(self, packet):
        _, req, _ = w.packet_read(packet)
        for gate in w.required_gates(req["operation"]):
            out = self.out()
            w.record(packet, gate, self.receipt(packet, gate), out)
            packet = out
        return packet

    def remote(self):
        original = w.git
        def observed(root, *args, **kwargs):
            if args[:1] == ("ls-remote",):
                return (self.g("rev-parse", "HEAD").strip() + "\trefs/heads/test\n").encode()
            return original(root, *args, **kwargs)
        return patch.object(w, "git", side_effect=observed)

    def ready(self, req):
        packet = self.reviewed(self.prepare(req))
        out = self.out()
        with self.remote():
            w.synchronize(self.repo, packet, out)
        return out

    def retrieval(self):
        req = copy.deepcopy(self.req)
        req["operation"] = "retrieval"
        req["inputs"] = [{"role": "RETAINED", "path": "run/native.json",
                          "sha256": None, "producer": "older-producer-source",
                          "cohort": "exact-requested-cohort"}]
        return req

    def production(self):
        req = copy.deepcopy(self.req)
        req["operation"] = "production"
        req["production"] = {"owner": "testing/owner.py", "mode": "full",
            "argv": ["--source-commit", "{SOURCE_COMMIT}", "--repo", "{REPO_ROOT}"],
            "chain": {"launcher": "run_Prod_Analysis.sh", "producer": "src/physics.py",
                      "checker": "testing/checker.py", "collector": "testing/collector.py",
                      "invocation": "testing/owner.py"}}
        req["expected_outputs"] = ["returned.zip"]
        return req

    def native_fixture(self):
        """Real native receipt/profile layout; no producer or science is run.

        Frozen candidate bytes/pins are explicitly synthetic in this disposable
        reviewed-source repository. The installed scientific owner is unchanged.
        """
        root = MODULE.parents[1]
        owner = (root / w.NATIVE_OWNER).read_text(encoding="utf-8")
        pins = {k: w.sha(w.encode({"fixture_candidate": k})) for k in ("f2", "f3", "f4")}
        # Only the fixture's reviewed source pins change, not the real owner.
        import ast
        for node in ast.parse(owner).body:
            if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and
                    t.id == "MATERIALIZATION_SHA256" for t in node.targets):
                original = ast.literal_eval(node.value)
                for key, digest in pins.items():
                    owner = owner.replace(original[key], digest)
        self.write(w.NATIVE_OWNER, owner)
        profile = json.loads((root / w.NATIVE_PROFILE).read_text())
        self.write(w.NATIVE_PROFILE, json.dumps(profile))
        self.write(w.NATIVE_AUTHORITY, (root / w.NATIVE_AUTHORITY).read_text(encoding="utf-8"))
        self.write("src/main.py", "# fixture producer, never executed\n")
        self.write("testing/collect_pion_hgcer_validation_bundle.py", "# fixture collector, never executed\n")
        self.g("add", "."); self.g("commit", "-qm", "native receipt source fixture")
        self.head = self.g("rev-parse", "HEAD").strip()
        req = self.production()
        p = req["production"]
        p["owner"] = w.NATIVE_OWNER
        p["chain"] = {"launcher": "run_Prod_Analysis.sh", "producer": "src/main.py",
                      "checker": w.NATIVE_OWNER, "collector": "testing/collect_pion_hgcer_validation_bundle.py",
                      "invocation": w.NATIVE_OWNER}
        p["argv"] += ["--outdir", "{ARTIFACT_ROOT}", "--output", "{BUNDLE_ROOT}/returned.zip",
                      "--candidate-materialization-dir", "{ARTIFACT_ROOT}/candidate"]
        req["expected_outputs"] = [{"role": "BUNDLE_ROOT", "path": "returned.zip"}]
        # Approved science is resolved from the existing source authority BEFORE
        # constructing any simulated returned artifact, timestamp or worktree.
        assert not (self.base / "returned.zip").exists()
        planned = {eps: {"EPSVAL": "0.3" if eps == "lowe" else "0.6", "POL": "1",
                        "runNumLeft": "1001 1002", "runNumCenter": "1003",
                        "runNumRight": "" if eps == "lowe" else "1004",
                        "data_charge_left": 10.0, "dummy_charge_left": 2.0}
                   for eps in ("lowe", "highe")}
        approved = {eps: w.native_expected_configuration(self.repo, eps, planned[eps])
                    for eps in ("lowe", "highe")}
        raw = {}
        for scope in ("global", "settings"):
            for setting in ([{}] if scope == "global" else w.NATIVE_SETTINGS):
                prefix = "global" if scope == "global" else setting["phi"] + "_" + setting["epsilon"]
                for d in profile["artifacts"][scope]:
                    name = d["basename_template"].format(kinematic="Q4p4W2p74", **setting)
                    if d["key"] == "run_summary":
                        continue
                    if d["key"].startswith("candidate_"):
                        content = w.encode({"fixture_candidate": d["key"][-2:]})
                    elif d["key"] == "procedure_pdf":
                        content = b"%PDF-1.4\n% LOCAL fixture, not a rendered analysis PDF\n%%EOF\n"
                    elif d["key"] == "correction_ledger_csv":
                        content = ("row_kind,phi_setting\n" + "".join("setting_total," + s["phi"] + "\n"
                            for s in w.NATIVE_SETTINGS if s["epsilon"] == setting["epsilon"])).encode()
                    elif d["key"] == "page_manifest":
                        content = w.encode({"schema_version": "full_background_subtraction_page_manifest/v1",
                            "setting": {"kinematic_token": "Q4p4W2p74", "phi_setting": setting["phi"],
                                        "epsilon_filename_token": setting["epsilon"]},
                            "renderer_failures": [], "pages": [{"fixture_page": i} for i in range(6)]})
                    elif d["key"] == "full_analysis":
                        eps = setting["epsilon"]
                        inp = copy.deepcopy(approved[eps]["inpDict"])
                        inp.update(iter_num=0, OutFilename="FullAnalysis_Q4p4W2p74_" + eps,
                                   formatted_date="20261208_040000", LTANAPATH="/fixture/execution-A/analysis",
                                   OUTPATH="/fixture/execution-A/outputs", NumtBins=3, NumPhiBins=9,
                                   bg_optimization_summary={"observed_candidate_count": 4})
                        content = w.encode({"inpDict": inp, "histlist": [
                            {"phi_setting": s["phi"]} for s in w.NATIVE_SETTINGS if s["epsilon"] == eps]})
                    elif d["key"] == "correction_ledger_json":
                        content = w.encode({"active_profile": "no_empirical_residual",
                            "resolved_optimizer_settings": approved[setting["epsilon"]]["resolved_optimizer_settings"]})
                    else:
                        content = w.encode({"fixture_artifact": name})
                    raw[prefix + "/" + name] = content
        p["native"] = {"configuration_sha256": {eps: c["sha256"] for eps, c in approved.items()},
                       "attempt_sha256": w.sha((self.base / "returned.zip").as_posix().encode())}
        checks = [{"name": n, "returncode": 0, "stdout": "", "stderr": ""} for n in sorted(w.NATIVE_CHECKS)]
        path = (self.base / "returned.zip").as_posix()
        worktree = {"head": self.head, "detached": True, "owner_created": True,
                    "path": "/fixture/execution-A/analysis"}
        log = b"LOCAL fixture owner log; no launcher execution\n"
        artifacts = {Path(n).name: {"sha256": w.sha(v), "bytes": len(v)} for n, v in raw.items()}
        summary = {"schema_version": "e8_4_fix5_canonical_five_run_summary/v1",
                   "source_commit": self.head, "settings": w.NATIVE_SETTINGS,
                   "analysis_command": ["./run_Prod_Analysis.sh", "4p4", "2p74"],
                   "analysis_returncode": 0, "log_sha256": w.sha(log), "analysis_worktree": worktree,
                   "zip_identity": {"path": path, "success_receipt": path[:-4] + "-gate-status.json"},
                   "artifacts": artifacts,
                   "collector_source_checks": checks, "setting_verification": [
                       {**s, "page_count": 6, "renderer_failures": [],
                        "producer_e8_4_authority_and_parent_gates_passed": True} for s in w.NATIVE_SETTINGS]}
        summary_raw = w.encode(summary)
        raw["global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"] = summary_raw
        manifest = {"schema_version": "pion_hgcer_validation_bundle/v4", "complete": True, "errors": [],
                    "git_head": self.head, "required_analysis_commit": self.head,
                    "required_analysis_commit_is_ancestor": True,
                    "unexpected_committed_files_after_required_analysis_commit": [],
                    "validation_profile": profile["validation_profile"], "requested_kinematic": "Q4p4W2p74",
                    "requested_settings": w.NATIVE_SETTINGS, "source_checks": checks,
                    "global_artifacts": {}, "settings": []}
        for scope in ("global", "settings"):
            for setting in ([{}] if scope == "global" else w.NATIVE_SETTINGS):
                prefix = "global" if scope == "global" else setting["phi"] + "_" + setting["epsilon"]
                row = {} if scope == "global" else {**setting, "kinematic": "Q4p4W2p74", "artifacts": {}}
                inventory = manifest["global_artifacts"] if scope == "global" else row["artifacts"]
                for d in profile["artifacts"][scope]:
                    name = d["basename_template"].format(kinematic="Q4p4W2p74", **setting)
                    archive_name = prefix + "/" + name
                    inventory[d["key"]] = {"archive_path": archive_name, "status": "exists",
                        "sha256": w.sha(raw[archive_name]), "byte_size": len(raw[archive_name])}
                    if d["kind"] == "json":
                        inventory[d["key"]]["json_status"] = "valid"
                if scope == "settings":
                    manifest["settings"].append(row)
        raw.update({"source_state.txt": b"LOCAL source fixture", "source_checks.txt": b"LOCAL check fixture"})
        status = {"schema_version": "e8_4_fix5_canonical_five_owner_gate_status/v1",
                  "source_commit": self.head, "kinematic": "Q4p4W2p74", "settings": w.NATIVE_SETTINGS,
                  "expected_zip_path": path, "status": "success", "stage": "complete", "failure_reason": None,
                  "analysis_log_path": path[:-4] + ".log",
                  "analysis_returncode": 0, "analysis_worktree": worktree, "collector_source_checks": checks,
                  "started_at_utc": "2026-12-08T04:00:00Z", "updated_at_utc": "2026-12-08T04:10:00Z",
                  "delivered_gate_status_path": path[:-4] + "-gate-status.json",
                  "companion_evidence": {k: {"path": path[:-4] + suffix, "sha256": w.sha(v), "bytes": len(v)}
                    for k, suffix, v in (("log", ".log", log), ("run_summary", "-run-summary.json", summary_raw))}}
        for flag in ("analysis_started", "analysis_completed", "artifact_verification_completed",
                     "collector_source_preflight_completed", "collection_completed", "zip_verification_completed",
                     "worktree_cleanup_completed"):
            status[flag] = True
        native = {"request": req, "raw": raw, "manifest": manifest, "status": status, "log": log,
                  "summary": summary, "environment": {"BUNDLE_ROOT": str(self.base)},
                  "approved_science": approved, "planned_scientific_inputs": planned}
        return native

    def write_native(self, native, *, extra=(), omit=(), nonzip=False):
        path = self.base / "returned.zip"
        if nonzip:
            path.write_bytes(b"not a native zip")
        else:
            with zipfile.ZipFile(path, "w", zipfile.ZIP_STORED) as z:
                for directory in ["global", *(s["phi"] + "_" + s["epsilon"] for s in w.NATIVE_SETTINGS)]:
                    z.writestr(directory + "/", b"")
                for name, value in {**native["raw"], "manifest.json": w.encode(native["manifest"])}.items():
                    if name not in omit:
                        z.writestr(name, value)
                for name, value in extra:
                    z.writestr(name, value)
        status = native["status"]
        status["zip_identity"] = {"path": native.get("original_path", path.as_posix()),
                                  "sha256": w.sha(path.read_bytes()), "bytes": path.stat().st_size}
        (self.base / "returned.log").write_bytes(native["log"])
        summary_raw = native["raw"]["global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"]
        (self.base / "returned-run-summary.json").write_bytes(summary_raw)
        (self.base / "returned-gate-status.json").write_bytes(w.encode(status))
        return status

    def refresh_native_inventory(self, native):
        """Keep independent envelope hashes valid while changing native semantics."""
        summary_name = "global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"
        native["summary"]["artifacts"] = {Path(n).name: {"sha256": w.sha(raw), "bytes": len(raw)}
            for n, raw in native["raw"].items() if "/" in n and n != summary_name}
        raw = w.encode(native["summary"])
        native["raw"][summary_name] = raw
        native["status"]["companion_evidence"]["run_summary"].update(sha256=w.sha(raw), bytes=len(raw))
        for inventory in [native["manifest"]["global_artifacts"], *(
                r["artifacts"] for r in native["manifest"]["settings"])]:
            for entry in inventory.values():
                raw = native["raw"][entry["archive_path"]]
                entry.update(sha256=w.sha(raw), byte_size=len(raw))

    def test_prepare_is_repeatable_and_preserves_git_state(self):
        before = self.g("status", "--porcelain=v1")
        one, two = self.prepare(), self.prepare()
        self.assertEqual(one.read_bytes(), two.read_bytes())
        self.assertEqual(before, self.g("status", "--porcelain=v1"))
        self.assertEqual(self.head, self.g("rev-parse", "HEAD").strip())

    def test_packet_contains_startup_context_and_source_binding(self):
        members, req, source = w.packet_read(self.prepare())
        self.assertTrue(all("context/" + p in members for p in w.CORE))
        self.assertEqual(source["observed_head"], self.head)
        self.assertEqual(req, self.req)

    def test_complete_new_addition_without_staging(self):
        self.write("tools/new.py", "# complete new file\n")
        self.req["new_files"] = ["tools/new.py"]
        members, _, source = w.packet_read(self.prepare())
        self.assertEqual(members["review/additions/tools/new.py"], b"# complete new file\n")
        self.assertIn("tools/new.py", source["entries"])
        self.assertIn("?? tools/new.py", self.g("status", "--porcelain=v1"))

    def test_source_drift_invalidates_packet(self):
        _, req, source = w.packet_read(self.prepare())
        self.write("src/physics.py", "VALUE=2\n")
        with self.assertRaisesRegex(w.Blocked, "source_or_current_drift"):
            w.check_source(self.repo, req, source)

    def test_current_drift_invalidates_packet(self):
        _, req, source = w.packet_read(self.prepare())
        self.write("docs/memory/CURRENT.md", "changed NEXT\n")
        with self.assertRaisesRegex(w.Blocked, "source_or_current_drift"):
            w.check_source(self.repo, req, source)

    def test_unrelated_untracked_work_is_preserved(self):
        p = self.write("unrelated.txt", "pending\n")
        _, req, source = w.packet_read(self.prepare())
        p.write_text("still pending\n")
        w.check_source(self.repo, req, source)
        self.assertEqual(p.read_text(), "still pending\n")

    def test_review_requires_order(self):
        packet = self.prepare(self.production())
        with self.assertRaisesRegex(w.Blocked, "review_prerequisite:work_review"):
            w.record(packet, "diff_review", self.receipt(packet, "diff_review"), self.out())

    def test_stale_review_binding_is_rejected(self):
        packet = self.prepare()
        receipt = self.receipt(packet, "work_review")
        receipt["request_digest"] = "0" * 64
        with self.assertRaisesRegex(w.Blocked, "stale_review_binding"):
            w.record(packet, "work_review", receipt, self.out())

    def test_failed_review_and_incomplete_checks_are_rejected(self):
        packet = self.prepare()
        for key in ("status", "checks"):
            receipt = self.receipt(packet, "work_review")
            receipt[key] = "FAIL" if key == "status" else {}
            with self.assertRaises(w.Blocked):
                w.record(packet, "work_review", receipt, self.out())

    def test_review_needs_evidence_identity(self):
        packet = self.prepare()
        receipt = self.receipt(packet, "work_review")
        receipt["evidence"] = []
        with self.assertRaisesRegex(w.Blocked, "review_evidence_missing"):
            w.record(packet, "work_review", receipt, self.out())

    def test_retrieval_cannot_declare_production(self):
        req = self.retrieval()
        req["production"] = self.production()["production"]
        with self.assertRaisesRegex(w.Blocked, "retrieval_cannot_run_production"):
            self.prepare(req)

    def test_missing_production_owner_chain_is_blocked(self):
        req = self.production()
        del req["production"]["chain"]["checker"]
        with self.assertRaisesRegex(w.Blocked, "production_chain_incomplete"):
            self.prepare(req)

    def test_direct_launcher_is_not_an_orchestration_owner(self):
        req = self.production()
        req["production"]["owner"] = "run_Prod_Analysis.sh"
        with self.assertRaisesRegex(w.Blocked, "production_requires_tracked_owner"):
            self.prepare(req)

    def test_owner_must_declare_actual_launcher(self):
        self.write("testing/owner.py", "COMMAND=['other.sh']\n")
        with self.assertRaisesRegex(w.Blocked, "production_owner_launcher_not_declared"):
            self.prepare(self.production())

    def test_sync_needs_reviews(self):
        with self.assertRaisesRegex(w.Blocked, "review_missing"):
            w.synchronize(self.repo, self.prepare(self.retrieval()), self.out())

    def test_sync_uses_published_postimages_not_precommit_head(self):
        self.write("src/physics.py", "VALUE=2\n")
        packet = self.reviewed(self.prepare(self.retrieval()))
        self.g("add", "src/physics.py")
        self.g("commit", "-qm", "fixture user publication")
        with self.remote():
            out = self.out()
            w.synchronize(self.repo, packet, out)
        members = w.archive_read(out)
        self.assertNotEqual(w.decode(members["publication.json"])["commit"], self.head)

    def test_unpublished_change_blocks_sync(self):
        self.write("src/physics.py", "VALUE=2\n")
        packet = self.reviewed(self.prepare(self.retrieval()))
        with self.remote(), self.assertRaisesRegex(w.Blocked, "published_source_mismatch"):
            w.synchronize(self.repo, packet, self.out())

    def test_analysis_cannot_generate_farm_command(self):
        with self.assertRaisesRegex(w.Blocked, "analysis_cannot_run_farm"):
            w.command(self.repo, self.prepare())

    def test_unsupported_owner_cannot_generate_production_command(self):
        packet = self.ready(self.production())
        with self.remote(), self.assertRaisesRegex(w.Blocked, "native_production_command_unsupported"):
            w.command(self.repo, packet)

    def test_publication_advance_invalidates_command(self):
        packet = self.ready(self.production())
        self.write("unrelated.txt", "fixture\n")
        self.g("add", "unrelated.txt")
        self.g("commit", "-qm", "fixture publication advance")
        with self.remote(), self.assertRaisesRegex(w.Blocked, "publication_changed_since_review"):
            w.command(self.repo, packet)

    def test_command_rejects_shell_injection(self):
        for value in ("$(touch bad)", "x;exit", "!history", "{UNKNOWN}", "x\ny"):
            with self.subTest(value=value), self.assertRaises(w.Blocked):
                w.tcsh_token(value, self.head)

    def test_retrieval_returns_only_named_files_with_original_provenance(self):
        retained = self.base / "retained"
        (retained / "run").mkdir(parents=True)
        (retained / "run/native.json").write_bytes(b'{"signed":-1}\n')
        (retained / "unrelated").write_bytes(b"do not collect")
        req = self.retrieval()
        packet = self.ready(req)
        output = self.out()
        with self.remote():
            w.retrieve(self.repo, packet, {"RETAINED": str(retained), "BUNDLE_ROOT": str(self.base)}, output)
        members = w.archive_read(output)
        with members["payload/RETAINED/run/native.json"].open() as f:
            self.assertEqual(f.read(), b'{"signed":-1}\n')
        self.assertFalse(any("unrelated" in name for name in members))
        result = w.decode(members["result.json"])
        self.assertEqual(result["inputs"][0]["producer"], "older-producer-source")
        self.assertEqual(result["inputs"][0]["cohort"], "exact-requested-cohort")
        self.assertEqual(result["scientific_acceptance"], "NOT VERIFIED")
        self.assertNotIn(str(retained), b"".join(v for v in members.values() if isinstance(v, bytes)).decode(errors="replace"))

    def test_missing_file_and_wrong_hash_produce_no_output(self):
        root = self.base / "retained"
        root.mkdir()
        req = self.retrieval()
        with self.assertRaisesRegex(w.Blocked, "file_missing"):
            w.collect_files(req, {"RETAINED": str(root)})
        (root / "run").mkdir()
        (root / "run/native.json").write_bytes(b"actual")
        req["inputs"][0]["sha256"] = "0" * 64
        with self.assertRaisesRegex(w.Blocked, "input_hash_mismatch"):
            w.collect_files(req, {"RETAINED": str(root)})

    def test_paths_and_duplicate_inputs_are_rejected(self):
        for name in ("../x", "/x", "a/../x", "a//x", "a\\x", "C:/x", ".git/config"):
            with self.subTest(name=name), self.assertRaises(w.Blocked):
                w.relative(name)
        req = self.retrieval()
        req["inputs"] *= 2
        with self.assertRaisesRegex(w.Blocked, "input_duplicate"):
            w.validate_request(req)

    def test_symlink_escape_and_root_alias(self):
        root = self.base / "retained"
        (root / "run").mkdir(parents=True)
        outside = self.base / "outside"
        outside.write_text("outside")
        try:
            (root / "run/native.json").symlink_to(outside)
            alias = self.base / "alias"
            alias.symlink_to(root, target_is_directory=True)
        except OSError:
            self.skipTest("OS does not permit fixture symlinks")
        with self.assertRaisesRegex(w.Blocked, "outside_role"):
            w.collect_files(self.retrieval(), {"RETAINED": str(alias)})
        (root / "run/native.json").unlink()
        (root / "run/native.json").write_text("inside")
        payload, _ = w.collect_files(self.retrieval(), {"RETAINED": str(alias)})
        self.assertTrue(payload)

    def test_archive_corruption_extra_duplicate_and_traversal(self):
        packet = self.prepare()
        for name, raw in (("extra", b"extra"), ("request.json", b"bad"), ("../escape", b"bad")):
            corrupt = self.out()
            corrupt.write_bytes(packet.read_bytes())
            with zipfile.ZipFile(corrupt, "a") as z:
                z.writestr(name, raw)
            with self.subTest(name=name), self.assertRaises(w.Blocked):
                w.archive_read(corrupt)

    def test_archive_changed_payload_hash(self):
        packet = self.prepare()
        corrupt = self.out()
        with zipfile.ZipFile(packet) as src, zipfile.ZipFile(corrupt, "w") as dst:
            for name in src.namelist():
                dst.writestr(name, b"changed" if name == "handoff.txt" else src.read(name))
        with self.assertRaisesRegex(w.Blocked, "archive_checksum_mismatch"):
            w.archive_read(corrupt)

    def test_refuse_overwrite(self):
        packet = self.prepare()
        before = packet.read_bytes()
        with self.assertRaisesRegex(w.Blocked, "output_exists"):
            w.prepare(self.repo, self.req, packet)
        self.assertEqual(packet.read_bytes(), before)

    def test_owner_failure_not_hidden_by_child_success(self):
        packet = self.ready(self.production())
        status = {"status": "failed", "failure_reason": "checker", "analysis_returncode": 0,
                  "source_commit": self.head}
        with self.assertRaisesRegex(w.Blocked, "owner_not_successful"):
            w.ingest_result(packet, status, {}, self.out())

    def test_production_result_needs_complete_owner_flags_and_matching_source(self):
        packet = self.ready(self.production())
        status = {"status": "success", "failure_reason": None, "analysis_returncode": 0,
                  "source_commit": self.head, "artifact_verification_completed": True,
                  "collection_completed": True, "zip_verification_completed": False}
        with self.assertRaisesRegex(w.Blocked, "owner_gate_incomplete"):
            w.ingest_result(packet, status, {}, self.out())
        status["source_commit"] = "f" * 40
        with self.assertRaisesRegex(w.Blocked, "owner_source_mismatch"):
            w.ingest_result(packet, status, {}, self.out())

    def test_evidence_review_cannot_precede_result(self):
        packet = self.prepare()
        with self.assertRaisesRegex(w.Blocked, "result_not_collected"):
            w.record(packet, "evidence_review", self.receipt(packet, "evidence_review"), self.out())

    def test_duplicate_json_and_nonfinite_rejected(self):
        for raw in (b'{"x":1,"x":2}', b'{"x":NaN}'):
            with self.assertRaises(w.Blocked):
                w.decode(raw)

    def test_analysis_inputs_are_actually_packaged(self):
        req = self.retrieval()
        req["operation"] = "analysis"
        retained = self.base / "arrays"
        (retained / "run").mkdir(parents=True)
        raw = b"original-data" * 200000
        (retained / "run/native.json").write_bytes(raw)
        with self.assertRaisesRegex(w.Blocked, "analysis_inputs_environment_missing"):
            self.prepare(req)
        output = self.out()
        w.prepare(self.repo, req, output, {"RETAINED": str(retained)})
        members, _, _ = w.packet_read(output)
        with members["payload/RETAINED/run/native.json"].open() as stream:
            self.assertEqual(w.digest_stream(stream), (w.sha(raw), len(raw)))

    def test_changed_context_cannot_be_hidden_by_recomputed_zip_manifest(self):
        members = w.archive_read(self.prepare())
        members["context/AGENTS.md"] = b"wrong startup instructions\n"
        output = self.out()
        w.archive_write(output, members)
        with self.assertRaisesRegex(w.Blocked, "handoff_content_changed"):
            w.packet_read(output)

    def test_changed_review_diff_is_bound(self):
        members = w.archive_read(self.prepare())
        members["review/tracked.diff"] = b"fabricated review\n"
        output = self.out()
        w.archive_write(output, members)
        with self.assertRaisesRegex(w.Blocked, "handoff_content_changed"):
            w.packet_read(output)

    def test_review_evidence_requires_actual_matching_bytes(self):
        packet = self.prepare()
        receipt = self.receipt(packet, "work_review")
        (self.base / "reviewed-evidence").write_bytes(b"changed")
        with self.assertRaisesRegex(w.Blocked, "review_evidence_bytes_mismatch"):
            w.record(packet, "work_review", receipt, self.out())

    def test_changed_embedded_review_evidence_is_rejected(self):
        packet = self.reviewed(self.prepare())
        members = w.archive_read(packet)
        members["evidence/work_review/reviewed-evidence"] = b"different review\n"
        output = self.out()
        w.archive_write(output, members)
        with self.assertRaisesRegex(w.Blocked, "review_evidence_bytes_mismatch"):
            w.packet_read(output)

    def test_unreviewed_source_addition_is_not_silently_ignored(self):
        _, request, source = w.packet_read(self.prepare())
        self.write("src/unreviewed.py", "# could affect imports\n")
        with self.assertRaisesRegex(w.Blocked, "unreviewed_file_in_source_scope"):
            w.check_source(self.repo, request, source)

    def test_owner_mode_and_option_must_match_declarations(self):
        req = self.production()
        req["production"]["mode"] = "debug"
        with self.assertRaisesRegex(w.Blocked, "production_mode_does_not_match_owner"):
            self.prepare(req)
        req["production"]["mode"] = "full"
        req["production"]["argv"].append("--invented-option")
        with self.assertRaisesRegex(w.Blocked, "production_owner_option_not_declared"):
            self.prepare(req)

    def test_input_mutation_between_collection_and_packaging_is_rejected(self):
        req = self.retrieval()
        retained = self.base / "files"
        (retained / "run").mkdir(parents=True)
        path = retained / "run/native.json"
        path.write_bytes(b"initial")
        payload, _ = w.collect_files(req, {"RETAINED": str(retained)})
        path.write_bytes(b"mutated")
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "input_changed_before_packaging|payload_changed_during_packaging"):
            w.archive_write(output, payload)
        self.assertFalse(output.exists())

    def test_production_result_and_review_bind_actual_returned_files(self):
        packet = self.ready(self.production())
        artifacts = self.base / "artifacts"
        artifacts.mkdir()
        (artifacts / "returned.zip").write_bytes(b"fixture owner output")
        status = {"status": "success", "failure_reason": None, "analysis_returncode": 0,
                  "source_commit": self.head, "artifact_verification_completed": True,
                  "collection_completed": True, "zip_verification_completed": True}
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "production_provenance_unsupported"):
            w.ingest_result(packet, status, {"ARTIFACT_ROOT": str(artifacts)}, output)
        self.assertFalse(output.exists())

    def test_result_cannot_claim_a_different_cohort(self):
        req = self.retrieval()
        packet = self.ready(req)
        retained = self.base / "retained"
        (retained / "run").mkdir(parents=True)
        (retained / "run/native.json").write_bytes(b"saved")
        output = self.out()
        with self.remote():
            w.retrieve(self.repo, packet, {"RETAINED": str(retained), "BUNDLE_ROOT": str(self.base)}, output)
        members = w.archive_read(output)
        result = w.decode(members["result.json"])
        result["inputs"][0]["cohort"] = "wrong-cohort"
        members["result.json"] = w.encode(result)
        altered = self.out()
        w.archive_write(altered, members)
        with self.assertRaisesRegex(w.Blocked, "result_producer_or_cohort_mismatch"):
            w.packet_read(altered)

    def test_failed_memory_health_prevents_packet(self):
        self.write("tools/check_memory_health.py", "raise SystemExit(1)\n")
        with self.assertRaisesRegex(w.Blocked, "memory_health_failed"):
            self.prepare()

    def test_request_inventory_rejects_extra_payload_even_with_valid_checksums(self):
        members = w.archive_read(self.prepare())
        members["payload/RETAINED/unrequested"] = b"not requested"
        output = self.out()
        w.archive_write(output, members)
        with self.assertRaisesRegex(w.Blocked, "packet_member_set_mismatch"):
            w.packet_read(output)

    def test_production_outputs_can_span_artifact_and_bundle_roots(self):
        req = self.production()
        req["expected_outputs"] = [{"role": "ARTIFACT_ROOT", "path": "status.json"},
                                   {"role": "BUNDLE_ROOT", "path": "returned.zip"}]
        packet = self.ready(req)
        artifacts, bundles = self.base / "artifacts", self.base / "bundles"
        artifacts.mkdir()
        bundles.mkdir()
        (artifacts / "status.json").write_bytes(b"fixture status")
        (bundles / "returned.zip").write_bytes(b"fixture output")
        status = {"status": "success", "failure_reason": None, "analysis_returncode": 0,
                  "source_commit": self.head, "artifact_verification_completed": True,
                  "collection_completed": True, "zip_verification_completed": True}
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "production_provenance_unsupported"):
            w.ingest_result(packet, status, {"ARTIFACT_ROOT": str(artifacts), "BUNDLE_ROOT": str(bundles)}, output)
        self.assertFalse(output.exists())

    def test_native_success_ingestion_verify_review_and_independent_replay(self):
        native = self.native_fixture()
        status = self.write_native(native)
        packet = self.ready(native["request"])
        output = self.out()
        w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        members, _, _ = w.packet_read(output)
        result = w.decode(members["result.json"])
        self.assertTrue(result["owner_success"])
        self.assertEqual(result["native_provenance"]["producer_commit"], self.head)
        self.assertNotEqual(result["native_provenance"]["cohort"], native["request"]["id"])
        with redirect_stdout(io.StringIO()):
            self.assertEqual(w.main(["--root", str(self.repo), "verify", "--packet", str(output)]), 0)
        with members["payload/BUNDLE_ROOT/returned.zip"].open() as f:
            self.assertEqual(f.read(), (self.base / "returned.zip").read_bytes())
        replay = self.out()
        w.archive_write(replay, members)
        self.assertEqual(w.packet_read(replay)[0]["native/result/owner-status.json"], w.encode(status))
        reviewed = self.out()
        w.record(replay, "evidence_review", self.receipt(replay, "evidence_review"), reviewed)
        self.assertIn("reviews/evidence_review.json", w.packet_read(reviewed)[0])
        with self.remote():
            command = w.command(self.repo, packet)
        self.assertIn(w.NATIVE_OWNER, command)
        self.assertIn(self.head, command)

    def test_fresh_science_approved_before_two_distinct_execution_observations(self):
        resolver = w.native_expected_configuration
        expected_calls = []
        def before_execution(root, eps, planned=None):
            self.assertFalse((self.base / "returned.zip").exists())
            self.assertFalse((self.base / "returned-gate-status.json").exists())
            value = resolver(root, eps, planned)
            expected_calls.append((eps, value["sha256"]))
            return value
        # Reading an original result is forbidden while constructing the plan.
        with patch.object(w, "native_expected_configuration", side_effect=before_execution), \
             patch.object(w, "native_archive", side_effect=AssertionError("retrospective expected science")), \
             patch.object(w, "collect_files", side_effect=AssertionError("retrospective expected science")):
            first = self.native_fixture()
        self.assertEqual({e for e, _ in expected_calls}, {"lowe", "highe"})
        second = copy.deepcopy(first)
        second["request"]["id"] = "fixture-second-attempt"
        original_second = "/farm/second-attempt/returned.zip"
        second["request"]["production"]["native"]["attempt_sha256"] = w.sha(original_second.encode())
        packet_first = self.ready(first["request"])
        packet_second = self.ready(second["request"])
        approved_hashes = dict(first["request"]["production"]["native"]["configuration_sha256"])
        self.assertFalse((self.base / "returned.zip").exists())
        with self.remote():
            self.assertIn(w.NATIVE_OWNER, w.command(self.repo, packet_first))
        output_first = self.out()
        status = self.write_native(first)
        w.ingest_result(packet_first, status, first["environment"], output_first, w.encode(status))
        for path, raw in list(second["raw"].items()):
            if "/kaon_FullAnalysis_" in path and path.endswith(".json") and "correction_ledger" not in path:
                full = w.decode(raw)
                full["inpDict"].update(formatted_date="20261208_050000",
                    LTANAPATH="/fixture/execution-B/analysis", OUTPATH="/fixture/execution-B/outputs")
                second["raw"][path] = w.encode(full)
        second["summary"]["analysis_worktree"]["path"] = "/fixture/execution-B/analysis"
        second["status"]["analysis_worktree"]["path"] = "/fixture/execution-B/analysis"
        second["status"].update(started_at_utc="2026-12-08T05:00:00Z", updated_at_utc="2026-12-08T05:10:00Z")
        self.original_attempt(second, original_second)
        output_second = self.out()
        status = self.write_native(second)
        w.ingest_result(packet_second, status, second["environment"], output_second, w.encode(status))
        results = []
        dates = []
        for packet in (output_first, output_second):
            members, _, _ = w.packet_read(packet)
            result = w.decode(members["result.json"])
            self.assertEqual(result["native_provenance"]["configuration_sha256"], approved_hashes)
            with w.native_archive(members["payload/BUNDLE_ROOT/returned.zip"]) as archive:
                full = w.native_json(archive, "Left_lowe/kaon_FullAnalysis_Q4p4W2p74_lowe.json")
                dates.append((full["inpDict"]["formatted_date"], full["inpDict"]["LTANAPATH"]))
            reviewed = self.out()
            w.record(packet, "evidence_review", self.receipt(packet, "evidence_review"), reviewed)
            self.assertIn("reviews/evidence_review.json", w.packet_read(reviewed)[0])
            results.append(result)
        self.assertNotEqual(dates[0], dates[1])
        self.assertNotEqual(results[0]["outputs"][0]["sha256"], results[1]["outputs"][0]["sha256"])
        self.assertEqual(first["request"]["production"]["native"]["configuration_sha256"], approved_hashes)

    def test_closed_scientific_projection_rejects_real_control_and_input_changes(self):
        original = self.native_fixture()
        packet = self.ready(original["request"])
        for defect in ("cut", "active profile", "requested binning", "support policy", "rebin policy", "subtraction scope",
                       "subtraction mode", "fallback", "weight floor", "clip bounds", "tree selection",
                       "alignment override", "optimizer weights", "optimizer forced scale", "optimizer constraints",
                       "optimizer mirror", "scientific run identity", "unknown runtime policy", "missing runtime policy"):
            with self.subTest(defect=defect):
                native = copy.deepcopy(original)
                for path, raw in list(native["raw"].items()):
                    if "/kaon_FullAnalysis_" not in path or not path.endswith(".json") or "correction_ledger" in path:
                        continue
                    full = w.decode(raw)
                    inp = full["inpDict"]
                    if defect == "cut": inp["mm_max"] = 1.15
                    elif defect == "active profile": inp["bg_active_profile"] = "ratio_first"
                    elif defect == "requested binning":
                        runtime = inp["analysis_runtime_config"]
                        runtime["num_phi_bins"] = 10
                        runtime["config_hash"] = w.sha(json.dumps({k: v for k, v in runtime.items() if k != "config_hash"},
                            sort_keys=True, separators=(",", ":")).encode())
                        inp["analysis_runtime_config_hash"] = runtime["config_hash"]
                    elif defect == "support policy": inp["t_phi_support_policy"] = "occupied_cells"
                    elif defect == "rebin policy": inp["auto_rebin_phi"] = False
                    elif defect == "subtraction scope": inp["pion_subtraction_scope"] = "setting_wide"
                    elif defect == "subtraction mode": inp["particle_subtraction_mode"] = "single_scale"
                    elif defect == "fallback": inp["particle_subtraction_fallback_mode"] = "zero"
                    elif defect == "weight floor": inp["particle_subtraction_weight_denom_floor"] = 1e-6
                    elif defect == "clip bounds": inp["particle_subtraction_weight_clip_max"] = 2.0
                    elif defect == "tree selection": inp["simc_tree_name"] = "another_tree"
                    elif defect == "alignment override": inp["pion_component_dynamic_alignment"] = {"enabled": False}
                    elif defect == "optimizer weights": inp["bg_resolved_profile"]["metric_weights"]["ratio_rms"] = 0.9
                    elif defect == "optimizer forced scale": inp["bg_resolved_profile"]["force_bg_stat_scale1"] = 0.1
                    elif defect == "optimizer constraints": inp["bg_resolved_profile"]["constraints"] = {"fixture_limit": 0.2}
                    elif defect == "optimizer mirror": inp["bg_use_common_epsilon_scales"] = True
                    elif defect == "scientific run identity": inp["runNumLeft"] = "9999"
                    elif defect == "unknown runtime policy": inp["analysis_runtime_config"]["unreviewed_policy"] = True
                    elif defect == "missing runtime policy": inp["analysis_runtime_config"].pop("pion_subtraction_scope")
                    native["raw"][path] = w.encode(full)
                    if defect.startswith("optimizer"):
                        ledger_path = path.replace(".json", "_correction_ledger_no_empirical_residual.json")
                        ledger = w.decode(native["raw"][ledger_path])
                        ledger["resolved_optimizer_settings"] = inp["bg_resolved_profile"]
                        native["raw"][ledger_path] = w.encode(ledger)
                self.refresh_native_inventory(native)
                status = self.write_native(native)
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, "native_configuration_mismatch|native_configuration_identity_mismatch|native_runtime_configuration_schema_unsupported"):
                    w.ingest_result(packet, status, native["environment"], output, w.encode(status))
                self.assertFalse(output.exists())

    def test_packet_configuration_authority_is_data_only_and_source_bound(self):
        native = self.native_fixture()
        status = self.write_native(native)
        packet, output = self.ready(native["request"]), self.out()
        with patch.object(w.importlib.util, "spec_from_file_location", side_effect=AssertionError("executing packet code")):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
            w.packet_read(output)
        members = w.archive_read(output)
        members["native/source/background_config.py"] += b"\n# substituted authority\n"
        forged = self.out()
        w.archive_write(forged, members)
        with self.assertRaises(w.Blocked):
            w.packet_read(forged)

    def test_independently_varied_native_evidence_failures(self):
        original = self.native_fixture()
        packet = self.ready(original["request"])
        summary_path = "global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"
        artifact = next(n for n in original["raw"] if n.startswith("Left_lowe/"))
        cases = [
            ("wrong source", "owner_source_mismatch", lambda n: n["status"].update(source_commit="f" * 40)),
            ("wrong attempt", "native_attempt_mismatch", lambda n: n["status"].update(expected_zip_path="unrelated.zip")),
            ("wrong settings", "native_owner_setting_mismatch", lambda n: n["status"].update(settings=[])),
            ("wrong kinematic", "native_owner_setting_mismatch", lambda n: n["status"].update(kinematic="Q9W9")),
            ("owner running", "owner_not_successful", lambda n: n["status"].update(status="running")),
            ("failed owner child zero", "owner_not_successful", lambda n: n["status"].update(status="failed")),
            ("owner interrupted", "owner_not_successful", lambda n: n["status"].update(stage="analysis")),
            ("bool return code", "analysis_not_successful", lambda n: n["status"].update(analysis_returncode=False)),
            ("checker incomplete", "owner_gate_incomplete", lambda n: n["status"].update(artifact_verification_completed=False)),
            ("collector incomplete", "owner_gate_incomplete", lambda n: n["status"].update(collection_completed=False)),
            ("zip check incomplete", "owner_gate_incomplete", lambda n: n["status"].update(zip_verification_completed=False)),
            ("schema unsupported", "native_owner_schema_unsupported", lambda n: n["status"].update(schema_version="unsupported")),
            ("missing companion identity", "native_identity_missing", lambda n: n["status"]["companion_evidence"].pop("log")),
            ("conflicting summary", "native_identity_mismatch:companion_run_summary", lambda n: n["raw"].update({summary_path: b"{}"})),
            ("wrong inner source", "native_manifest_identity_mismatch", lambda n: n["manifest"].update(git_head="f" * 40)),
            ("wrong manifest settings", "native_manifest_identity_mismatch", lambda n: n["manifest"].update(requested_settings=[])),
            ("incomplete manifest", "native_manifest_incomplete", lambda n: n["manifest"].update(complete=False)),
            ("missing inventory", "native_inventory_keys_mismatch", lambda n: n["manifest"]["settings"][0]["artifacts"].pop("page_manifest")),
            ("wrong member size", "native_identity_mismatch", lambda n: n["manifest"]["settings"][0]["artifacts"]["procedure_pdf"].update(byte_size=12345)),
            ("wrong member hash", "native_identity_mismatch", lambda n: n["manifest"]["settings"][0]["artifacts"]["procedure_pdf"].update(sha256="0" * 64)),
            ("substituted member", "native_pdf_header_invalid", lambda n: n["raw"].update({artifact: b"substituted"})),
        ]
        for label, invariant, mutate in cases:
            with self.subTest(label=label):
                native = copy.deepcopy(original)
                mutate(native)
                status = self.write_native(native)
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, invariant):
                    w.ingest_result(packet, status, native["environment"], output, w.encode(status))
                self.assertFalse(output.exists())
        self.assertNotIn("result.json", w.packet_read(packet)[0])

    def test_native_configuration_checker_and_invocation_fail_independently(self):
        native = self.native_fixture()
        status = self.write_native(native)
        for change, reason in (("configuration", "native_configuration_mismatch"),
                               ("invocation", "native_invocation_mismatch"),
                               ("owner chain", "native_execution_chain_mismatch")):
            with self.subTest(change=change):
                req = copy.deepcopy(native["request"])
                if change == "configuration":
                    req["production"]["native"]["configuration_sha256"]["lowe"] = "0" * 64
                elif change == "invocation":
                    req["production"]["argv"][-3] = "{BUNDLE_ROOT}/wrong.zip"
                else:
                    req["production"]["chain"]["checker"] = "testing/checker.py"
                packet = self.ready(req)
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, reason):
                    w.ingest_result(packet, status, native["environment"], output, w.encode(status))
                self.assertFalse(output.exists())
        summary = copy.deepcopy(native["summary"])
        summary["setting_verification"] = summary["setting_verification"][:-1]
        raw = w.encode(summary)
        native["raw"]["global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"] = raw
        native["status"]["companion_evidence"]["run_summary"].update(sha256=w.sha(raw), bytes=len(raw))
        status = self.write_native(native)
        packet = self.ready(native["request"])
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_checker_coverage_invalid"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())

    def test_native_retrieval_preserves_older_producer_and_newer_collector(self):
        native = self.native_fixture()
        status = self.write_native(native)
        producer = self.head
        req = copy.deepcopy(native["request"])
        del req["production"]
        req["operation"] = "retrieval"
        req["expected_outputs"] = []
        req["retrieval_evidence"] = {"configuration_sha256":
            native["request"]["production"]["native"]["configuration_sha256"]}
        req["inputs"] = [{"role": "BUNDLE_ROOT", "path": "returned.zip", "sha256": None,
                          "producer": producer, "cohort": w.sha(w.encode(status["zip_identity"]))}]
        # A collector-only publication after original scientific production.
        self.write("testing/new_collector_note.txt", "fixture newer collector source\n")
        self.g("add", "."); self.g("commit", "-qm", "new collector fixture")
        self.head = self.g("rev-parse", "HEAD").strip()
        packet, output = self.ready(req), self.out()
        with self.remote():
            w.retrieve(self.repo, packet, native["environment"], output)
        members, _, _ = w.packet_read(output)
        result = w.decode(members["result.json"])
        self.assertEqual(result["collector_commit"], self.head)
        self.assertEqual(result["native_provenance"]["producer_commit"], producer)
        self.assertNotEqual(producer, self.head)
        self.assertEqual(result["inputs"][0]["historical_sha256"], status["zip_identity"]["sha256"])
        self.assertEqual(result["scientific_acceptance"], "NOT VERIFIED")
        self.write(w.NATIVE_OWNER, (self.repo / w.NATIVE_OWNER).read_text() + "\n# changed owner fixture\n")
        with self.assertRaisesRegex(w.Blocked, "native_original_owner_source_incompatible"):
            self.prepare(req)

    def test_native_substitution_after_validation_and_interrupted_publication(self):
        native = self.native_fixture()
        status = self.write_native(native)
        packet = self.ready(native["request"])
        archive_write = w.archive_write
        def substituted(output, members):
            with (self.base / "returned.zip").open("ab") as handle:
                handle.write(b"substituted after validation")
            return archive_write(output, members)
        output = self.out()
        with patch.object(w, "archive_write", side_effect=substituted), self.assertRaisesRegex(
                w.Blocked, "input_changed_before_packaging"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())
        status = self.write_native(native)
        output = self.out()
        publish = "rename" if os.name == "nt" else "link"
        with patch.object(w.os, publish, side_effect=OSError("fixture interruption")), self.assertRaises(OSError):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())
        self.assertFalse(list(self.base.glob(".kaonlt-workflow-*")))

    def test_native_e8_2_reports_exact_missing_original_zip_identity(self):
        req = self.production()
        owner = "testing/run_e8_2_canonical_five_baseline_yield_gate.py"
        self.write(owner, (MODULE.parents[1] / owner).read_text(encoding="utf-8"))
        self.g("add", "."); self.g("commit", "-qm", "e8.2 source fixture")
        self.head = self.g("rev-parse", "HEAD").strip()
        req["production"]["owner"] = owner
        req["production"]["chain"]["invocation"] = owner
        packet = self.ready(req)
        status = {"schema_version": "e8_2_baseline_five_yield_gate_status/v1", "status": "success",
                  "failure_reason": None, "analysis_returncode": 0, "source_commit": self.head,
                  "artifact_verification_completed": True, "collection_completed": True,
                  "zip_verification_completed": True}
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_identity_missing:e8_2_owner_status.zip_identity"):
            w.ingest_result(packet, status, {}, output)
        self.assertFalse(output.exists())

    def test_native_zip_structure_failure_cases(self):
        original = self.native_fixture()
        packet = self.ready(original["request"])
        link = zipfile.ZipInfo("unsafe-link")
        link.external_attr = 0o120777 << 16
        for options, reason in (({"nonzip": True}, "native_archive_unreadable"),
                ({"extra": [(link, b"outside")]}, "native_member_type_invalid"),
                ({"extra": [("../outside", b"bad")]}, "relative_path_invalid"),
                ({"extra": [("unexpected", b"extra")]}, "native_archive_inventory_mismatch"),
                ({"extra": [("source_state.txt", b"duplicate")]}, "native_duplicate_member"),
                ({"omit": ["manifest.json"]}, "native_archive_unreadable"),
                ({"omit": ["source_checks.txt"]}, "native_archive_inventory_mismatch")):
            with self.subTest(options=options):
                native = copy.deepcopy(original)
                status = self.write_native(native, **options)
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, reason):
                    w.ingest_result(packet, status, native["environment"], output, w.encode(status))
                self.assertFalse(output.exists())

    def test_native_semantic_failures_with_valid_original_and_outer_hashes(self):
        original = self.native_fixture()
        packet = self.ready(original["request"])
        for defect, reason in (("configuration", "native_configuration_mismatch"),
                ("child invocation", "native_analysis_invocation_mismatch"),
                ("checker coverage", "native_checker_coverage_invalid"),
                ("summary attempt", "native_summary_attempt_mismatch"),
                ("missing source check", "native_source_checks_incomplete"),
                ("original owner inventory", "native_identity_mismatch:owner_artifact")):
            with self.subTest(defect=defect):
                native = copy.deepcopy(original)
                if defect == "configuration":
                    for name, raw in list(native["raw"].items()):
                        if name.endswith("FullAnalysis_Q4p4W2p74_lowe.json"):
                            full = w.decode(raw)
                            full["inpDict"]["mm_max"] = 1.14
                            native["raw"][name] = w.encode(full)
                elif defect == "child invocation":
                    native["summary"]["analysis_command"] = ["./run_Prod_Analysis.sh", "-d", "4p4", "2p74"]
                elif defect == "checker coverage":
                    native["summary"]["setting_verification"] = native["summary"]["setting_verification"][:-1]
                elif defect == "summary attempt":
                    native["summary"]["zip_identity"]["path"] = "another-attempt.zip"
                elif defect == "missing source check":
                    native["summary"]["collector_source_checks"].pop()
                self.refresh_native_inventory(native)
                if defect == "original owner inventory":
                    name = next(iter(native["summary"]["artifacts"]))
                    native["summary"]["artifacts"][name]["sha256"] = "0" * 64
                    raw = w.encode(native["summary"])
                    summary_name = "global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"
                    native["raw"][summary_name] = raw
                    native["status"]["companion_evidence"]["run_summary"].update(sha256=w.sha(raw), bytes=len(raw))
                    native["manifest"]["global_artifacts"]["run_summary"].update(sha256=w.sha(raw), byte_size=len(raw))
                status = self.write_native(native)
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, reason):
                    w.ingest_result(packet, status, native["environment"], output, w.encode(status))
                self.assertFalse(output.exists())

    def test_native_crc_corruption_with_recomputed_owner_zip_hash(self):
        native = self.native_fixture()
        self.write_native(native)
        path = self.base / "returned.zip"
        raw = path.read_bytes()
        marker = b'"fixture_candidate":"f2"'
        self.assertIn(marker, raw)
        path.write_bytes(raw.replace(marker, b'"fixture_candidate":"z2"', 1))
        status = native["status"]
        status["zip_identity"].update(sha256=w.sha(path.read_bytes()))
        (self.base / "returned-gate-status.json").write_bytes(w.encode(status))
        packet, output = self.ready(native["request"]), self.out()
        with self.assertRaisesRegex(w.Blocked, "native_crc_failed|native_archive_unreadable"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())

    def test_analysis_declarations_cannot_be_promoted_by_recomputed_outer_hashes(self):
        req = self.retrieval()
        req["operation"] = "analysis"
        root = self.base / "input"
        (root / "run").mkdir(parents=True)
        (root / "run/native.json").write_bytes(b"original retained array")
        packet = self.out()
        w.prepare(self.repo, req, packet, {"RETAINED": str(root)})
        members, _, source = w.packet_read(packet)
        records = w.decode(members["inputs.json"])
        records[0]["producer"] = "invented producer"
        members["inputs.json"] = w.encode(records)
        source["handoff_digest"] = w.handoff_digest(members, source)
        members["source.json"] = w.encode(source)
        forged = self.out()
        w.archive_write(forged, members)
        with self.assertRaisesRegex(w.Blocked, "analysis_input_identity_mismatch"):
            w.packet_read(forged)

    def test_native_file_mutation_during_copy_publishes_nothing(self):
        native = self.native_fixture()
        status = self.write_native(native)
        packet = self.ready(native["request"])
        digest_stream = w.digest_stream
        def changed(stream, destination=None):
            result = digest_stream(stream, destination)
            if destination is not None and type(destination).__name__ == "_ZipWriteFile":
                with (self.base / "returned.zip").open("ab") as file:
                    file.write(b"mutation during payload copy")
            return result
        output = self.out()
        with patch.object(w, "digest_stream", side_effect=changed), self.assertRaisesRegex(
                w.Blocked, "input_changed_during_packaging|input_replaced_during_packaging"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())

    def original_attempt(self, native, path):
        native["original_path"] = path
        native["status"]["expected_zip_path"] = path
        native["status"]["analysis_log_path"] = "/farm/ARTIFACT_ROOT/returned.log"
        native["status"]["delivered_gate_status_path"] = path[:-4] + "-gate-status.json"
        native["status"]["companion_evidence"]["log"]["path"] = path[:-4] + ".log"
        native["status"]["companion_evidence"]["run_summary"]["path"] = path[:-4] + "-run-summary.json"
        native["summary"]["zip_identity"] = {"path": path,
            "success_receipt": "/farm/ARTIFACT_ROOT/returned-gate-status.json"}
        self.refresh_native_inventory(native)

    def test_native_relocated_custody_preserves_original_attempt(self):
        native = self.native_fixture()
        original = "/farm/BUNDLE_ROOT/returned.zip"
        self.original_attempt(native, original)
        native["request"]["production"]["native"]["attempt_sha256"] = w.sha(original.encode())
        status = self.write_native(native)
        packet, output = self.ready(native["request"]), self.out()
        w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        result = w.decode(w.packet_read(output)[0]["result.json"])
        self.assertEqual(result["native_provenance"]["original_output_path_sha256"], w.sha(original.encode()))

    def test_coherent_wrong_native_attempt_is_not_the_requested_attempt(self):
        native = self.native_fixture()
        # Every original receipt agrees internally; the approved attempt differs.
        self.original_attempt(native, "/farm/another-attempt/returned.zip")
        status = self.write_native(native)
        packet, output = self.ready(native["request"]), self.out()
        with self.assertRaisesRegex(w.Blocked, "native_attempt_expectation_mismatch"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())

    def test_native_forged_result_and_original_evidence_are_rechecked(self):
        native = self.native_fixture()
        status = self.write_native(native)
        packet, output = self.ready(native["request"]), self.out()
        w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        original = w.archive_read(output)
        for mutation, reason in (("claims", "native_result_claims_mismatch"),
                                 ("status", "owner_not_successful"),
                                 ("evidence", "native_identity_mismatch"),
                                 ("output record", "native_output_claims_mismatch")):
            with self.subTest(mutation=mutation):
                members = dict(original)
                if mutation in ("claims", "output record"):
                    result = w.decode(members["result.json"])
                    if mutation == "claims":
                        result["native_provenance"]["producer_commit"] = "f" * 40
                    else:
                        result["outputs"][0]["cohort"] = "forged"
                    members["result.json"] = w.encode(result)
                elif mutation == "status":
                    status = w.decode(members["native/result/owner-status.json"])
                    status["status"] = "failed"
                    members["native/result/owner-status.json"] = w.encode(status)
                else:
                    members["native/result/analysis.log"] = b"substituted original evidence"
                forged = self.out()
                w.archive_write(forged, members)
                with self.assertRaisesRegex(w.Blocked, reason):
                    w.packet_read(forged)
                reviewed = self.out()
                with self.assertRaises(w.Blocked):
                    w.record(forged, "evidence_review", {"status": "PASS"}, reviewed)
                self.assertFalse(reviewed.exists())

    def test_legacy_or_self_consistent_forged_production_packet_is_not_admitted(self):
        packet = self.ready(self.production())
        members, request, source = w.packet_read(packet)
        members["result.json"] = w.encode({**w.binding(request, source),
            "owner_success": True, "operation": "production", "outputs": []})
        forged = self.out()
        w.archive_write(forged, members)  # deliberately recompute outer integrity
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported"):
            w.packet_read(forged)
        review = {"status": "PASS"}
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported"):
            w.record(forged, "evidence_review", review, output)
        self.assertFalse(output.exists())

    def test_historical_and_observed_retrieval_identity_stay_distinct(self):
        root = self.base / "retained"
        (root / "run").mkdir(parents=True)
        (root / "run/native.json").write_bytes(b"signed original")
        request = self.retrieval()
        for historical in (None, w.sha(b"signed original")):
            request["inputs"][0]["sha256"] = historical
            _, records = w.collect_files(request, {"RETAINED": str(root)})
            self.assertEqual(records[0]["historical_sha256"], historical)
            self.assertEqual(records[0]["observed_sha256"], w.sha(b"signed original"))
            self.assertEqual(records[0]["provenance_status"], "DECLARED / NOT VERIFIED")
            self.assertEqual(records[0]["prior_hash_verified"], historical is not None)

    def test_output_role_confinement_and_collisions(self):
        root = self.base / "outputs"
        root.mkdir()
        env = {"BUNDLE_ROOT": str(root)}
        output = root / "new.zip"
        self.assertEqual(w.collection_destination(env, output), output)
        with self.assertRaisesRegex(w.Blocked, "output_outside_bundle_role"):
            w.collection_destination(env, self.base / "outside.zip")
        output.write_bytes(b"original evidence")
        with self.assertRaisesRegex(w.Blocked, "output_exists"):
            w.collection_destination(env, output)
        self.assertEqual(output.read_bytes(), b"original evidence")
        with self.assertRaisesRegex(w.Blocked, "environment_role_missing"):
            w.collection_destination({}, self.out())

    def test_output_external_alias_rejected_and_configured_root_alias_allowed(self):
        root, outside = self.base / "outputs", self.base / "outside"
        root.mkdir(); outside.mkdir()
        try:
            (root / "escape").symlink_to(outside, target_is_directory=True)
            alias = self.base / "root-alias"
            alias.symlink_to(root, target_is_directory=True)
        except OSError:
            self.skipTest("OS does not permit fixture symlinks")
        with self.assertRaisesRegex(w.Blocked, "output_outside_bundle_role"):
            w.collection_destination({"BUNDLE_ROOT": str(root)}, root / "escape/new.zip")
        with self.assertRaisesRegex(w.Blocked, "output_outside_bundle_role"):
            w.collection_destination({"BUNDLE_ROOT": str(root)}, alias / "new.zip")
        self.assertEqual(w.collection_destination({"BUNDLE_ROOT": str(alias)}, alias / "new.zip"), (alias / "new.zip").resolve())

    def test_no_production_execution_cli(self):
        self.assertNotIn("run-production", MODULE.read_text())
        self.assertNotIn("shell=True", MODULE.read_text())


if __name__ == "__main__":
    unittest.main()
