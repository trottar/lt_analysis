"""Workflow regression fixtures, not analysis or farm validation."""
import copy
import hashlib
import importlib.util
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

    def test_production_command_only_renders_existing_owner(self):
        packet = self.ready(self.production())
        with self.remote():
            text = w.command(self.repo, packet)
        self.assertIn('"testing/owner.py"', text)
        self.assertIn(self.head, text)
        self.assertIn("KAONLT_REPO_ROOT", text)
        self.assertNotIn("git clean", text)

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

    def test_original_production_evidence_gaps_never_publish_a_result(self):
        packet = self.ready(self.production())
        baseline = {"status": "success", "analysis_returncode": 0, "source_commit": self.head,
                    "artifact_verification_completed": True, "collection_completed": True,
                    "zip_verification_completed": True}
        for case in ("non_zip", "wrong_run", "wrong_configuration", "wrong_source_inside",
                     "missing_manifest_entry", "wrong_member_size", "wrong_member_hash", "substitution"):
            status = {**baseline, "fixture_defect": case, "run_id": "arbitrary-requested-run"}
            output = self.out()
            with self.subTest(case=case), self.assertRaisesRegex(w.Blocked, "production_provenance_unsupported"):
                w.ingest_result(packet, status, {}, output)
            self.assertFalse(output.exists())
        # The original packet remains usable for diagnosis; no science state is written.
        self.assertNotIn("result.json", w.packet_read(packet)[0])

    def test_legacy_or_self_consistent_forged_production_packet_is_not_admitted(self):
        packet = self.ready(self.production())
        members, request, source = w.packet_read(packet)
        members["result.json"] = w.encode({**w.binding(request, source),
            "owner_success": True, "operation": "production", "outputs": []})
        forged = self.out()
        w.archive_write(forged, members)  # deliberately recompute outer integrity
        with self.assertRaisesRegex(w.Blocked, "production_provenance_unsupported"):
            w.packet_read(forged)
        review = {"status": "PASS"}
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "production_provenance_unsupported"):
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
        self.assertEqual(w.collection_destination({"BUNDLE_ROOT": str(alias)}, alias / "new.zip"), alias / "new.zip")

    def test_no_production_execution_cli(self):
        self.assertNotIn("run-production", MODULE.read_text())
        self.assertNotIn("shell=True", MODULE.read_text())


if __name__ == "__main__":
    unittest.main()
