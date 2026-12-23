"""Workflow regression fixtures, not analysis or farm validation."""
import copy
from contextlib import ExitStack, contextmanager, nullcontext, redirect_stdout, redirect_stderr
from datetime import datetime, timezone
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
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
        self.base = Path(self.temp.name).resolve(strict=True)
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
            w.record(packet, gate, self.receipt(packet, gate), out, root=self.repo)
            packet = out
        return packet

    def remote(self):
        original = w.git
        def observed(root, *args, **kwargs):
            if args[:1] == ("ls-remote",):
                return (self.g("rev-parse", "HEAD").strip() + "\trefs/heads/test\n").encode()
            return original(root, *args, **kwargs)
        return patch.object(w, "git", side_effect=observed)

    def ready(self, req, environment=None):
        if environment is None:
            packet = self.prepare(req)
        else:
            packet = self.out()
            with patch.object(w, "execution_host", side_effect=self.fixture_host):
                w.prepare(self.repo, req, packet, environment)
        packet = self.reviewed(packet)
        out = self.out()
        with self.remote():
            w.synchronize(self.repo, packet, out)
        return out

    def production_environment(self):
        if getattr(self, "bound_fixture", False):
            volatile = self.base / "volatile"
            artifacts = volatile / "OUTPUT/Analysis/KaonLT"
            artifacts.mkdir(parents=True, exist_ok=True)
            bundle = volatile / "bundle with spaces"
            bundle.mkdir(exist_ok=True)
            return {"REPO_ROOT": str(self.repo), "ARTIFACT_ROOT": str(artifacts),
                    "BUNDLE_ROOT": str(bundle), "PYTHON": sys.executable}
        artifacts = self.base / "artifacts"
        artifacts.mkdir(exist_ok=True)
        return {"REPO_ROOT": str(self.repo), "ARTIFACT_ROOT": str(artifacts),
                "BUNDLE_ROOT": str(self.base)}

    def fixture_host(self, root, python, **kwargs):
        keys = ("python", "python3_entry", "python3_binary", "bootstrap_binary", "ltsep", "paths")
        return self.base / "volatile", {key: w.sha(key.encode()) for key in keys}, python

    def render(self, packet, environment):
        private = self.base / "private environment.json"
        private.write_bytes(w.encode(environment))
        with patch.object(w, "execution_host", side_effect=self.fixture_host):
            return w.command(self.repo, packet, environment, environment_path=private)

    def integrated_fixture(self):
        native = self.native_fixture(bound=True)
        environment = self.production_environment()
        packet = self.ready(native["request"], environment)
        private = self.base / "private environment.json"
        private.write_bytes(w.encode(environment))
        with self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host):
            command = w.command(self.repo, packet, environment, environment_path=private, with_return=True)
        tokens = shlex.split(command)
        self.assertEqual(tokens[:4], ["cd", self.repo.as_posix(), "&&", "/usr/bin/env"])
        self.assertEqual(tokens[4:7], [Path(sys.executable).as_posix(), "-B",
                                      (self.repo / "tools/kaonlt_workflow.py").as_posix()])
        return native, environment, packet, private, tokens[7:]

    def call_integrated_fixture(self, args, owner):
        run = subprocess.run
        with self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host), \
             patch.dict(os.environ, dict.fromkeys(w.EXECUTION_TRANSPORT, "stale")), \
             patch.object(subprocess, "run", side_effect=lambda argv, **kw:
                 owner(run, argv, kw) if len(argv) > 2 and str(self.repo / w.NATIVE_OWNER) == argv[2]
                 else run(argv, **kw)), redirect_stdout(io.StringIO()) as out, \
             redirect_stderr(io.StringIO()) as err:
            code = w.main(args)
        return code, json.loads(out.getvalue() or err.getvalue())

    def test_i1_rendered_success_delivers_one_ordinary_offline_result(self):
        native, env, packet, private, args = self.integrated_fixture()
        bundle = Path(env["BUNDLE_ROOT"])
        members, _, source = w.packet_read(packet)
        publication = w.decode(members["publication.json"])
        native["status"]["execution_binding"] = w.invocation_receipt(source, publication, child_verified=True)
        calls = []

        def owner(run, argv, options):
            calls.append(argv)
            self.assertEqual(argv[3:], w.resolved_invocation_args(native["request"], publication,
                (Path(sys.executable), self.repo, Path(env["ARTIFACT_ROOT"]), bundle / "returned.zip",
                 Path(env["ARTIFACT_ROOT"]) / "candidate")))
            self.assertEqual(options["cwd"], self.repo)
            transport = options["env"]
            self.assertEqual([transport[key] for key in w.EXECUTION_TRANSPORT],
                [packet.as_posix(), private.as_posix(),
                 w.packet_transport_digest(packet) + "." + w.sha(MODULE.read_bytes())])
            self.write_native(native, directory=bundle)
            return run([argv[0], "-B", "-c", "import os; os.write(1,b'fixture owner output')"], **options)

        code, record = self.call_integrated_fixture(args, owner)
        self.assertEqual(code, 0, record)
        self.assertEqual(len(calls), 1)
        self.assertEqual(record["return_type"], "production")
        outer = Path(record["transfer"]["path"])
        self.assertEqual(outer, bundle / "returned-return.zip")
        self.assertEqual(record["transfer"]["sha256"], w.sha(outer.read_bytes()))
        original = (bundle / "returned-gate-status.json").read_bytes()
        moved = outer.rename(self.base / "moved-production.zip")
        shutil.rmtree(bundle)
        checked, _, _ = w.packet_read(moved)
        self.assertEqual(checked["native/result/owner-status.json"], original)
        self.assertIs(w.decode(checked["result.json"])["owner_success"], True)
        with self.assertRaises(w.Blocked):
            w.replay_diagnosis(moved, packet=packet)

    def test_i1_rendered_failure_keeps_terminal_and_omits_foreign_partial_zip(self):
        native, env, packet, _, args = self.integrated_fixture()
        bundle, artifact = (Path(env[key]) for key in ("BUNDLE_ROOT", "ARTIFACT_ROOT"))
        members, _, source = w.packet_read(packet)
        publication = w.decode(members["publication.json"])
        original = artifact / "returned-gate-status.json"
        calls = []

        def owner(run, argv, options):
            calls.append(argv)
            code, blocked = self.call_integrated_fixture(args, lambda *_: self.fail("duplicate launch"))
            self.assertEqual(code, 2)
            self.assertEqual(blocked["first_failed_invariant"], "integrated_attempt_reserved")
            status = self.native_diagnostic_record(native, "launcher_write_preflight", status="failed",
                collector_source_preflight_completed=True,
                failure_reason="launcher_destination_invalid:main_simc_outputs:resolved_target_mismatch",
                execution_binding=w.invocation_receipt(source, publication),
                started_at_utc=datetime.now(timezone.utc).isoformat())
            original.write_bytes(w.encode(status))
            with zipfile.ZipFile(bundle / "returned.zip", "x") as foreign:
                foreign.writestr("manifest.json", b'{"complete":false}')
            return run([argv[0], "-B", "-c",
                        "import os; os.write(2,b'Canonical-five gate failed: launcher_destination_invalid\\n');"
                        "raise SystemExit(17)"], **options)

        code, record = self.call_integrated_fixture(args, owner)
        self.assertEqual(code, 17, record)
        self.assertEqual(len(calls), 1)
        self.assertEqual(record["return_type"], "diagnostic_only")
        self.assertEqual(record["omitted_evidence"]["bundle"], "original_identity_unavailable_or_conflicting")
        self.assertEqual(record["diagnosis"]["attribution"], "matched_expected_source_and_attempt")
        self.assertEqual(record["diagnosis"]["recorded_failure"]["role"], "main_simc_outputs")
        outer = Path(record["transfer"]["path"]).rename(self.base / "moved-diagnosis.zip")
        with zipfile.ZipFile(outer) as archive:
            self.assertNotIn("original/bundle", archive.namelist())
            self.assertEqual(archive.read("original/status"), original.read_bytes())
            self.assertEqual(archive.read("original/terminal"),
                             b"Canonical-five gate failed: launcher_destination_invalid\n")
        shutil.rmtree(artifact)
        shutil.rmtree(bundle)
        self.assertEqual(w.replay_diagnosis(outer, packet=packet)["diagnosis"], record["diagnosis"])
        with self.assertRaises(w.Blocked):
            w.packet_read(outer)

    def test_i1_refuses_environment_substitution_and_success_without_evidence(self):
        _, env, _, private, args = self.integrated_fixture()
        original = private.read_bytes()
        private.write_bytes(original + b" ")
        code, refused = self.call_integrated_fixture(args, lambda *_: self.fail("unbound launch"))
        self.assertEqual(code, 2)
        self.assertEqual(refused["first_failed_invariant"], "integrated_invocation_binding_mismatch")
        private.write_bytes(original)
        bundle = Path(env["BUNDLE_ROOT"])
        self.assertEqual(list(bundle.iterdir()), [])
        code, blocked = self.call_integrated_fixture(args, lambda run, argv, options:
            run([argv[0], "-B", "-c", "pass"], **options))
        self.assertEqual(code, 2)
        self.assertEqual(blocked["owner_exit"], 0)
        self.assertNotIn("transfer", blocked)
        self.assertFalse((bundle / "returned-return.zip").exists())

    def test_i1_late_status_collision_and_storage_failure_replay(self):
        for state in ("collision", "storage"):
            with self.subTest(state=state):
                other = WorkflowTests()
                other.setUp()
                self.addCleanup(other.doCleanups)
                native, env, packet, _, args = other.integrated_fixture()
                artifact = Path(env["ARTIFACT_ROOT"])
                members, _, source = w.packet_read(packet)
                publication = w.decode(members["publication.json"])

                def owner(run, argv, options):
                    record = other.native_diagnostic_record(native, "launcher_write_preflight",
                        collector_source_preflight_completed=True,
                        started_at_utc=datetime.now(timezone.utc).isoformat(),
                        execution_binding=w.invocation_receipt(source, publication))
                    original = artifact / "returned-gate-status.json"
                    original.write_bytes(w.encode(record))
                    extra = ("Initial owner status publication failed; child not started.\n"
                             if state == "collision" else "")
                    terminal = ("Canonical-five gate failed: launcher_destination_invalid:os_error:"
                                + "2" * 64 + "; stage=launcher_write_preflight; storage=owner_status_write_failed:"
                                + "os_error:" + "3" * 64 + "; durable update unconfirmed\n" + extra).encode()
                    return run([argv[0], "-B", "-c",
                                f"import os; os.write(2,{terminal!r}); raise SystemExit(1)"], **options)

                code, returned = other.call_integrated_fixture(args, owner)
                self.assertEqual(code, 1, returned)
                report = returned["diagnosis"]
                self.assertTrue(report["terminal_durable_update_unconfirmed"])
                self.assertIsNone(report["first_failed_check"])
                if state == "collision":
                    self.assertEqual(report["classification"], "terminal_failure_unbound")
                    self.assertEqual(report["missing_roles"], ["status"])
                else:
                    self.assertEqual(report["last_recorded_stage"], "launcher_write_preflight")
                    self.assertEqual(report["classification"], "incomplete")
                self.assertEqual(w.replay_diagnosis(returned["transfer"]["path"], packet=packet)["diagnosis"], report)

    def test_i1_e1_child_exit_keeps_first_failure_and_large_partial_collection_log(self):
        for outcome in ("child", "collection"):
            with self.subTest(outcome=outcome):
                other = WorkflowTests()
                other.setUp()
                self.addCleanup(other.doCleanups)
                native, env, packet, _, args = other.integrated_fixture()
                artifact = Path(env["ARTIFACT_ROOT"])
                bundle = Path(env["BUNDLE_ROOT"])
                summary_path = artifact / "Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"
                summary_path.write_bytes(b"prior shared summary")
                members, _, source = w.packet_read(packet)
                publication = w.decode(members["publication.json"])
                log = artifact / "returned.log"
                status_path = artifact / "returned-gate-status.json"
                size = 33 * 1024 * 1024 + 1

                def owner(run, argv, options):
                    if outcome == "child":
                        issue = {"kind": "value_error", "message_sha256": "3" * 64}
                        status = other.native_diagnostic_record(native, "ordinary_checkout_preservation",
                            status="failed", analysis_started=True, analysis_returncode=7,
                            collector_source_preflight_completed=True, failure_reason="analysis_failed",
                            child_boundary={"outcome": "exited", "checks": [
                                {"role": "ordinary_checkout", "error": "ordinary_checkout_changed:porcelain",
                                 "exception": issue}, {"role": "installed_ltsep"}]})
                    else:
                        status = other.native_diagnostic_record(native, "collection", status="failed",
                            failure_reason="collection_failed", collector_source_preflight_completed=True,
                            analysis_started=True, analysis_completed=True, artifact_verification_completed=True,
                            analysis_returncode=0, analysis_worktree={"owner_created": True, "head": other.head})
                        with log.open("wb") as stream:
                            stream.write(b"exact captured log\n")
                            stream.truncate(size)
                        with log.open("rb") as stream:
                            digest, _ = w.digest_stream(stream)
                        record = {"schema_version": "e8_4_fix5_canonical_five_run_summary/v1",
                                  "source_commit": other.head, "analysis_worktree": status["analysis_worktree"],
                                  "log_sha256": digest, "zip_identity": {"path": status["expected_zip_path"],
                                                                        "success_receipt": str(status_path)}}
                        pending = artifact / "replacement-summary.json"
                        pending.write_bytes(w.encode(record))
                        pending.replace(summary_path)
                        (bundle / "returned.zip").write_bytes(b"unbound partial collection")
                    status.update(started_at_utc=datetime.now(timezone.utc).isoformat(),
                                  execution_binding=w.invocation_receipt(source, publication, child_verified=True))
                    status_path.write_bytes(w.encode(status))
                    return run([argv[0], "-B", "-c",
                                "import os; os.write(2,b'failure\\n'); raise SystemExit(1)"], **options)

                code, returned = other.call_integrated_fixture(args, owner)
                self.assertEqual(code, 1, returned)
                report = returned["diagnosis"]
                self.assertEqual(report["attribution"], "matched_expected_source_and_attempt")
                self.assertNotIn("bundle", report["evidence"])
                if outcome == "child":
                    self.assertEqual(report["first_failed_check"], "analysis_failed")
                    self.assertEqual(report["child"]["exit"], 7)
                    self.assertEqual(report["preservation_errors"][0]["check"], "ordinary_checkout_changed")
                    self.assertEqual(summary_path.read_bytes(), b"prior shared summary")
                    self.assertNotIn("run-summary", report["evidence"])
                else:
                    self.assertEqual(report["first_failed_check"], "collection_failed")
                    self.assertEqual(report["evidence"]["log"]["bytes"], size)
                    self.assertIn("run-summary", report["evidence"])
                self.assertEqual(w.replay_diagnosis(returned["transfer"]["path"], packet=packet)["diagnosis"], report)

    def test_i1_both_outer_routes_refuse_late_competing_writer(self):
        for outcome in ("success", "failed"):
            with self.subTest(outcome=outcome):
                other = WorkflowTests()
                other.setUp()
                self.addCleanup(other.doCleanups)
                native, env, packet, _, args = other.integrated_fixture()
                bundle = Path(env["BUNDLE_ROOT"])
                outer = bundle / "returned-return.zip"
                members, _, source = w.packet_read(packet)
                publication = w.decode(members["publication.json"])
                observed = []
                operation = "rename" if os.name == "nt" else "link"
                publish = getattr(os, operation)

                def collide(temporary, destination, **options):
                    if Path(destination).name == outer.name:
                        with outer.open("xb") as stream:
                            stream.write(b"foreign outer")
                        observed.append(outer.stat())
                    return publish(temporary, destination, **options)

                def owner(run, argv, options):
                    if outcome == "success":
                        native["status"]["execution_binding"] = w.invocation_receipt(
                            source, publication, child_verified=True)
                        other.write_native(native, directory=bundle)
                        program = "pass"
                    else:
                        program = "import os; os.write(2,b'Canonical-five gate failed: wrong_branch\\n'); raise SystemExit(9)"
                    return run([argv[0], "-B", "-c", program], **options)

                with patch.object(os, operation, side_effect=collide):
                    code, blocked = other.call_integrated_fixture(args, owner)
                self.assertEqual(code, 2 if outcome == "success" else 9, blocked)
                self.assertEqual(blocked["packaging_or_capture_error"], "output_exists")
                self.assertNotIn("transfer", blocked)
                self.assertEqual(outer.read_bytes(), b"foreign outer")
                self.assertTrue(os.path.samestat(observed[0], outer.stat()))
                if outcome == "failed":
                    self.assertEqual(blocked["diagnosis"]["terminal_error"]["check"], "wrong_branch")

    def test_i1_final_receipt_refuses_archive_replacement_and_mutation(self):
        for outcome in ("production", "diagnostic_only"):
            for change in ("replacement", "mutation", "staged_mutation"):
                with self.subTest(outcome=outcome, change=change):
                    other = WorkflowTests()
                    other.setUp()
                    self.addCleanup(other.doCleanups)
                    native, env, packet, _, args = other.integrated_fixture()
                    bundle = Path(env["BUNDLE_ROOT"])
                    outer = bundle / "returned-return.zip"
                    members, _, source = w.packet_read(packet)
                    publication = w.decode(members["publication.json"])
                    archive_write = w.archive_write
                    validator_name = "packet_read" if outcome == "production" else "diagnostic_archive_records"
                    validator = getattr(w, validator_name)
                    changed = []

                    def mutate(path):
                        before = path.stat()
                        with path.open("r+b") as stream:
                            stream.write(b"foreign")
                        os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
                        self.assertTrue(os.path.samestat(before, path.stat()))
                        self.assertEqual(path.stat().st_size, before.st_size)
                        changed.append((path.stat(), path.read_bytes()))

                    def validate_then_mutate(path, *args, **kwargs):
                        result = validator(path, *args, **kwargs)
                        if not isinstance(path, bytes) and Path(path).name.startswith(".kaonlt-workflow-"):
                            mutate(Path(path))
                        return result

                    def substitute(output, members, **kwargs):
                        published = archive_write(output, members, **kwargs)
                        self.assertEqual(Path(output), outer)
                        self.assertTrue(zipfile.is_zipfile(outer))
                        if change == "replacement":
                            outer.rename(bundle / "verified-displaced.zip")
                            outer.write_bytes(b"foreign")
                            changed.append((outer.stat(), outer.read_bytes()))
                        else:
                            mutate(outer)
                        return published

                    def owner(run, argv, options):
                        if outcome == "production":
                            native["status"]["execution_binding"] = w.invocation_receipt(
                                source, publication, child_verified=True)
                            other.write_native(native, directory=bundle)
                            program = "pass"
                        else:
                            program = ("import os; os.write(2,b'Canonical-five gate failed: wrong_branch\\n');"
                                       "raise SystemExit(1)")
                        return run([argv[0], "-B", "-c", program], **options)

                    fault = (patch.object(w, validator_name, side_effect=validate_then_mutate)
                             if change == "staged_mutation" else patch.object(w, "archive_write", side_effect=substitute))
                    with fault:
                        code, receipt = other.call_integrated_fixture(args, owner)
                    self.assertEqual(code, 2 if outcome == "production" else 1, receipt)
                    self.assertEqual(receipt["owner_exit"], 0 if outcome == "production" else 1)
                    self.assertEqual(receipt["return_status"], "BLOCKED")
                    self.assertNotIn("transfer", receipt)
                    self.assertNotIn("return_type", receipt)
                    self.assertEqual(len(changed), 1)
                    if change == "staged_mutation":
                        self.assertEqual(receipt["packaging_or_capture_error"],
                                         "integrated_archive_changed_before_publish")
                        self.assertFalse(outer.exists())
                    else:
                        self.assertEqual(receipt["packaging_or_capture_error"],
                                         "integrated_published_archive_changed")
                        self.assertTrue(os.path.samestat(outer.stat(), changed[0][0]))
                        self.assertEqual(outer.read_bytes(), changed[0][1])
                    if outcome == "diagnostic_only":
                        self.assertEqual(receipt["diagnosis"]["terminal_error"]["check"], "wrong_branch")

    def test_i1_configured_root_aliases_render_execute_and_replay_both_routes(self):
        for outcome in ("production", "diagnostic_only", "retargeted-at-entry", "retargeted-after-owner"):
            with self.subTest(outcome=outcome):
                other = WorkflowTests()
                other.setUp()
                self.addCleanup(other.doCleanups)
                native = other.native_fixture(bound=True)
                native, env = other.nested_native_fixture(native, "BUNDLE_ROOT", "nested", "nested")
                bundle, artifact = (Path(env[key]) for key in ("BUNDLE_ROOT", "ARTIFACT_ROOT"))
                native_parent = bundle / "nested"
                alias, artifact_alias = bundle.with_name("bundle alias"), artifact.with_name("artifact alias")
                env.update(BUNDLE_ROOT=str(alias), ARTIFACT_ROOT=str(artifact_alias))
                alternate = bundle.with_name("unapproved root")
                (alternate / "nested").mkdir(parents=True)
                calls = []
                retarget = outcome == "retargeted-at-entry"

                with other.destination_alias(alias, bundle), other.destination_alias(artifact_alias, artifact), \
                        other.remote(), patch.object(w, "execution_host", side_effect=other.fixture_host):
                    packet = other.ready(native["request"], env)
                    self.assertIn(w.NATIVE_OWNER, other.render(packet, env))
                    config = other.base / "private environment.json"
                    command = w.command(other.repo, packet, env, environment_path=config, with_return=True)
                    args = shlex.split(command)[7:]
                    _, _, source = w.packet_read(packet)
                    publication = w.decode(w.packet_read(packet)[0]["publication.json"])
                    resolve = Path.resolve

                    def resolve_current(path, *args, **kwargs):
                        if retarget and path.is_relative_to(alias):
                            return resolve(alternate / path.relative_to(alias), *args, **kwargs)
                        return resolve(path, *args, **kwargs)

                    def owner(run, argv, options):
                        nonlocal retarget
                        calls.append(argv)
                        self.assertIn(native["original_path"], argv)
                        self.assertEqual(w.environment_read(config)["BUNDLE_ROOT"], str(alias))
                        if outcome == "production":
                            native["status"]["execution_binding"] = w.invocation_receipt(
                                source, publication, child_verified=True)
                            other.write_native(native, directory=native_parent)
                            program = "pass"
                        else:
                            status = other.native_diagnostic_record(native, "launcher_write_preflight", status="failed",
                                collector_source_preflight_completed=True,
                                execution_binding=w.invocation_receipt(source, publication),
                                failure_reason="launcher_destination_invalid:main_simc_outputs:resolved_target_mismatch",
                                started_at_utc=datetime.now(timezone.utc).isoformat())
                            (artifact / "returned-gate-status.json").write_bytes(w.encode(status))
                            retarget = outcome == "retargeted-after-owner"
                            program = ("import os; os.write(2,b'Canonical-five gate failed: launcher_destination_invalid\\n');"
                                       "raise SystemExit(1)")
                        return run([argv[0], "-B", "-c", program], **options)

                    with patch.object(Path, "resolve", resolve_current):
                        code, receipt = other.call_integrated_fixture(args, owner)

                outer = native_parent / "returned-return.zip"
                self.assertEqual(list((alternate / "nested").iterdir()), [])
                if outcome.startswith("retargeted"):
                    self.assertNotIn("transfer", receipt)
                    self.assertFalse(outer.exists())
                    if outcome == "retargeted-at-entry":
                        self.assertEqual(code, 2, receipt)
                        self.assertEqual(calls, [])
                        self.assertEqual(list(native_parent.iterdir()), [])
                    else:
                        self.assertEqual(code, 1, receipt)
                        self.assertEqual(len(calls), 1)
                        self.assertEqual(receipt["packaging_or_capture_error"],
                                         "integrated_configured_destination_changed")
                    continue
                self.assertEqual(len(calls), 1, receipt)
                self.assertEqual(Path(receipt["transfer"]["path"]), outer)
                self.assertEqual(receipt["transfer"]["sha256"], w.sha(outer.read_bytes()))
                if outcome == "production":
                    self.assertEqual(code, 0, receipt)
                    result = w.decode(w.packet_read(outer)[0]["result.json"])
                    self.assertIs(result["owner_success"], True)
                else:
                    self.assertEqual(code, 1, receipt)
                    report = w.replay_diagnosis(outer, packet=packet)["diagnosis"]
                    self.assertEqual(report, receipt["diagnosis"])
                    self.assertEqual(report["attribution"], "matched_expected_source_and_attempt")
                    self.assertEqual(report["evidence"]["status"]["role"], "ARTIFACT_ROOT")

    def test_i1_refuses_packet_source_and_parent_substitutions_before_writes(self):
        _, env, packet, _, args = self.integrated_fixture()
        bundle = Path(env["BUNDLE_ROOT"])
        verifier = self.repo / "tools/kaonlt_workflow.py"
        original_packet, original_verifier = packet.read_bytes(), verifier.read_bytes()

        def never(*_):
            self.fail("owner started from an invalid binding")

        try:
            with zipfile.ZipFile(packet, "a") as archive:
                archive.comment = b"substituted packet transport"
            code, blocked = self.call_integrated_fixture(args, never)
            self.assertEqual((code, blocked["first_failed_invariant"]), (2, "integrated_invocation_binding_mismatch"))
        finally:
            packet.write_bytes(original_packet)
        try:
            verifier.write_bytes(original_verifier + b"\n# changed local verifier")
            code, blocked = self.call_integrated_fixture(args, never)
            self.assertEqual(code, 2)
            self.assertIn("first_failed_invariant", blocked)
        finally:
            verifier.write_bytes(original_verifier)
        moved = bundle.rename(bundle.with_name("displaced"))
        bundle.mkdir()
        try:
            code, blocked = self.call_integrated_fixture(args, never)
            self.assertEqual((code, blocked["first_failed_invariant"]), (2, "integrated_invocation_binding_mismatch"))
            self.assertEqual(list(bundle.iterdir()), [])
        finally:
            bundle.rmdir()
            moved.rename(bundle)
        self.assertEqual(list(bundle.iterdir()), [])

    def test_i1_interruption_disk_failure_and_malformed_success_publish_nothing(self):
        for outcome in ("interrupt", "disk", "malformed"):
            with self.subTest(outcome=outcome):
                other = WorkflowTests()
                other.setUp()
                self.addCleanup(other.doCleanups)
                native, env, _, _, args = other.integrated_fixture()
                bundle = Path(env["BUNDLE_ROOT"])

                def owner(run, argv, options):
                    if outcome == "interrupt":
                        raise KeyboardInterrupt()
                    if outcome == "disk":
                        return run([argv[0], "-B", "-c",
                                    "import os; os.write(2,b'failure'); raise SystemExit(7)"], **options)
                    other.write_native(native, directory=bundle)
                    (bundle / "returned-gate-status.json").write_bytes(b'{"truncated":')
                    return run([argv[0], "-B", "-c", "pass"], **options)

                fault = patch.object(w.os, "fsync", side_effect=OSError("disk full")) if outcome == "disk" else nullcontext()
                with fault:
                    code, blocked = other.call_integrated_fixture(args, owner)
                self.assertEqual(code, 7 if outcome == "disk" else 2, blocked)
                self.assertEqual(blocked["return_status"], "BLOCKED")
                self.assertNotIn("transfer", blocked)
                self.assertFalse((bundle / "returned-return.zip").exists())

    def retrieval(self):
        req = copy.deepcopy(self.req)
        req["operation"] = "retrieval"
        req["inputs"] = [{"role": "RETAINED", "path": "run/native.json",
                          "sha256": None, "producer": "older-producer-source",
                          "cohort": "exact-requested-cohort"}]
        return req

    def assert_retrieval_renders_without_custody(self, packet, request_id):
        unavailable = self.base / "inaccessible custody fixture"
        environment = {role: str(unavailable / role) for role in
                       ("RETAINED", "ARTIFACT_ROOT", "BUNDLE_ROOT")}
        private = self.base / "workstation environment.json"
        private.write_bytes(w.encode(environment))

        def guard(method):
            def checked(path, *args, **kwargs):
                self.assertFalse(path.is_relative_to(unavailable), "workstation touched custody")
                return method(path, *args, **kwargs)
            return checked

        expected = ('cd "${KAONLT_REPO_ROOT}"\nif ( $status != 0 ) exit 1\n'
                    '"${KAONLT_PYTHON}" -B "tools/kaonlt_workflow.py" "--root" "${KAONLT_REPO_ROOT}" '
                    '"retrieve-bound" "--packet" "${KAONLT_PACKET}" "--packet-sha256" "'
                    + w.sha(packet.read_bytes()) + '" "--environment" "${KAONLT_ENVIRONMENT}" '
                    '"--output" "${KAONLT_BUNDLE_ROOT}/' + request_id + '.zip"\n')
        with self.remote(), ExitStack() as stack:
            for name in ("resolve", "stat", "open"):
                stack.enter_context(patch.object(Path, name, guard(getattr(Path, name))))
            for name in ("collect_files", "read_native_evidence", "collection_destination"):
                stack.enter_context(patch.object(w, name, side_effect=AssertionError(name)))
            for args, kwargs in (([], {}), (["--environment", str(private)],
                                           {"environment": environment, "environment_path": private})):
                with self.subTest(environment_supplied=bool(args)):
                    self.assertEqual(w.command(self.repo, packet, **kwargs), expected)
                    stdout, stderr = io.StringIO(), io.StringIO()
                    with redirect_stdout(stdout), redirect_stderr(stderr):
                        code = w.main(["--root", str(self.repo), "command", "--packet", str(packet), *args])
                    self.assertEqual(code, 0, stderr.getvalue())
                    self.assertEqual(stdout.getvalue(), expected)
        self.assertFalse(unavailable.exists())

    def rendered_retrieval_args(self, rendered, packet, environment):
        roles = {"REPO_ROOT": self.repo, "PACKET": packet, "ENVIRONMENT": environment,
                 "BUNDLE_ROOT": self.base}
        tcsh = shutil.which("tcsh")
        if tcsh:
            recorder = self.base / "record-arguments"
            recorder.write_bytes(b"#!/bin/sh\nprintf '%s\\n' \"$@\"\n")
            recorder.chmod(0o700)
            script = self.base / "rendered.tcsh"
            script.write_bytes(rendered.encode())
            env = {**os.environ, "KAONLT_PYTHON": str(recorder),
                   **{"KAONLT_" + role: str(path) for role, path in roles.items()}}
            result = subprocess.run([tcsh, "-f", str(script)], env=env, capture_output=True,
                                    text=True, check=True)
            argv = result.stdout.splitlines()
        else:
            argv = shlex.split(rendered.splitlines()[-1])[1:]
            for role, path in roles.items():
                argv = [arg.replace("${KAONLT_" + role + "}", str(path)) for arg in argv]
        self.assertEqual(argv[:2], ["-B", "tools/kaonlt_workflow.py"])
        return argv[2:]

    def assert_bound_cli_blocked(self, args, reason):
        with ExitStack() as stack:
            for name in ("environment_read", "collection_destination", "collect_files", "read_native_evidence"):
                stack.enter_context(patch.object(w, name, side_effect=AssertionError(name)))
            stdout = stack.enter_context(redirect_stdout(io.StringIO()))
            stderr = stack.enter_context(redirect_stderr(io.StringIO()))
            self.assertEqual(w.main(args), 2)
        self.assertEqual(json.loads(stderr.getvalue())["first_failed_invariant"], reason)
        self.assertEqual(stdout.getvalue(), "")
        self.assertFalse(Path(args[args.index("--output") + 1]).exists())

    def verify_retrieved_packet(self, output):
        result = subprocess.run([sys.executable, "-B", str(MODULE), "verify",
                                 "--packet", str(output)], capture_output=True, text=True, check=True)
        report = json.loads(result.stdout)
        self.assertEqual(report["archive_integrity"], "PASS")
        self.assertEqual(report["scientific_acceptance"], "NOT VERIFIED")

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

    def native_fixture(self, *, bound=False):
        """Real native receipt/profile layout; no producer or science is run.

        Frozen candidate bytes/pins are explicitly synthetic in this disposable
        reviewed-source repository. The installed scientific owner is unchanged.
        """
        root = MODULE.parents[1]
        owner = (root / w.NATIVE_OWNER).read_text(encoding="utf-8")
        self.bound_fixture = bound
        if not bound:
            owner = owner.replace('PACKET_EXECUTION_SCHEMA = "kaonlt_native_invocation/v1"\n', "")
        candidate_keys = ("comparison", "manifest", "f2", "f3", "f4") if bound else ("f2", "f3", "f4")
        pins = {k: w.sha(w.encode({"fixture_candidate": k})) for k in candidate_keys}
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
        for path in (w.NATIVE_COLLECTOR, w.NATIVE_HELPER):
            self.write(path, (root / path).read_text(encoding="utf-8"))
        if bound:
            for path in w.EXECUTION_DEPENDENCIES:
                self.write(path, (root / path).read_text(encoding="utf-8"))
        self.g("add", "."); self.g("commit", "-qm", "native receipt source fixture")
        self.head = self.g("rev-parse", "HEAD").strip()
        req = self.production()
        if bound:
            req["source_paths"].append("farm_env")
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
        bundle = Path(self.production_environment()["BUNDLE_ROOT"]) if bound else self.base
        path = w.collection_destination({"BUNDLE_ROOT": bundle}, bundle / "returned.zip").as_posix()
        p["native"] = {"configuration_sha256": {eps: c["sha256"] for eps, c in approved.items()},
                       "attempt_sha256": w.sha(path.encode())}
        checks = [{"name": n, "returncode": 0, "stdout": "", "stderr": ""} for n in sorted(w.NATIVE_CHECKS)]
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
        if bound:
            native["original_path"] = path
            candidate = Path(self.production_environment()["ARTIFACT_ROOT"]) / "candidate"
            candidate.mkdir(exist_ok=True)
            spec = w.native_execution_spec({"native/source/owner.py": owner.encode(),
                "native/source/profile.json": (self.repo / w.NATIVE_PROFILE).read_bytes()},
                w.snapshot(self.repo, req))
            for key, name in spec[0].items():
                (candidate / name).write_bytes(w.encode({"fixture_candidate": key}))
        return native

    def write_native(self, native, *, extra=(), omit=(), nonzip=False, directory=None):
        directory = self.base if directory is None else directory
        path = directory / "returned.zip"
        if nonzip:
            path.write_bytes(b"not a native zip")
        else:
            with zipfile.ZipFile(path, "w", zipfile.ZIP_STORED) as z:
                for member_dir in ["global", *(s["phi"] + "_" + s["epsilon"] for s in w.NATIVE_SETTINGS)]:
                    z.writestr(member_dir + "/", b"")
                for name, value in {**native["raw"], "manifest.json": w.encode(native["manifest"])}.items():
                    if name not in omit:
                        z.writestr(name, value)
                for name, value in extra:
                    z.writestr(name, value)
        status = native["status"]
        status["zip_identity"] = {"path": native.get("original_path", path.as_posix()),
                                  "sha256": w.sha(path.read_bytes()), "bytes": path.stat().st_size}
        (directory / "returned.log").write_bytes(native["log"])
        summary_raw = native["raw"]["global/Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"]
        (directory / "returned-run-summary.json").write_bytes(summary_raw)
        (directory / "returned-gate-status.json").write_bytes(w.encode(status))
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
        packet = self.prepare(self.native_fixture()["request"])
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
        req = self.native_fixture()["request"]
        owner = self.repo / w.NATIVE_OWNER
        self.write(w.NATIVE_OWNER, owner.read_text().replace("./run_Prod_Analysis.sh", "./other.sh"))
        with self.assertRaisesRegex(w.Blocked, "production_owner_launcher_not_declared"):
            self.prepare(req)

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

    def test_unsupported_owner_cannot_prepare_reviewable_packet(self):
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported:testing/owner.py"):
            w.prepare(self.repo, self.production(), output)
        self.assertFalse(output.exists())
        req = self.production()
        req["production"]["owner"] = req["production"]["chain"]["invocation"] = w.DIRECT_OWNER
        with self.assertRaisesRegex(w.Blocked, "production_packet_adapter_missing"):
            w.prepare(self.repo, req, output)
        self.assertFalse(output.exists())

    def test_production_capabilities_checked_independently_before_packet_write(self):
        req = self.native_fixture()["request"]
        replacements = (
            (w.NATIVE_OWNER, '"4p4", "2p74"]', '"4p4", "2p74", "-d"]',
             "production_mode_does_not_match_owner"),
            (w.NATIVE_OWNER, '"4p4", "2p74"]', '"5p5", "3p02"]',
             "production_launcher_command_unsupported"),
            (w.NATIVE_OWNER, "def verify_artifacts(", "def missing_verify_artifacts(",
             "production_checker_unavailable"),
            (w.NATIVE_COLLECTOR, "def collect_validation_bundle(", "def missing_collect_validation_bundle(",
             "production_support_entry_missing"),
            (w.NATIVE_HELPER, "def gate_status_path(", "def missing_gate_status_path(",
             "production_support_entry_missing"),
        )
        for path, original, replacement, reason in replacements:
            with self.subTest(path=path, reason=reason):
                before = (self.repo / path).read_text(encoding="utf-8")
                self.assertIn(original, before)
                self.write(path, before.replace(original, replacement, 1))
                try:
                    output = self.out()
                    with self.assertRaisesRegex(w.Blocked, reason):
                        w.prepare(self.repo, req, output)
                    self.assertFalse(output.exists())
                finally:
                    self.write(path, before)
        for reader, reason in (("read_native_evidence", "production_success_reader_missing"),
                               ("diagnose_result", "production_diagnostic_reader_missing")):
            with self.subTest(reader=reader), patch.object(w, reader, None):
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, reason):
                    w.prepare(self.repo, req, output)
                self.assertFalse(output.exists())

    def test_native_packet_rechecks_capability_source_and_inputs(self):
        req = self.native_fixture(bound=True)["request"]
        inputs = self.base / "inputs"
        inputs.mkdir()
        environment = {**self.production_environment(), "INPUT": str(inputs)}
        artifacts = Path(environment["ARTIFACT_ROOT"])
        data = inputs / "binding.json"
        data.write_bytes(b"original")
        req["inputs"] = [{"role": "INPUT", "path": data.name, "sha256": w.sha(data.read_bytes()),
                          "producer": "original-input-source", "cohort": "fixture"}]
        packet = self.ready(req, environment)
        with self.remote():
            rendered = self.render(packet, environment)
            self.assertIn('"' + (self.repo / w.NATIVE_OWNER).as_posix() + '"', rendered)
            self.assertIn('"--source-commit" "' + self.head + '"', rendered)
            self.assertNotIn("${KAONLT_", rendered)
            with self.assertRaisesRegex(w.Blocked, "native_delivery_collides_with_original_status"):
                self.render(packet, dict(environment, BUNDLE_ROOT=str(artifacts)))
            with self.assertRaisesRegex(w.Blocked, "native_destination_attempt_mismatch"):
                self.render(packet, dict(environment, BUNDLE_ROOT=str(inputs)))
            data.write_bytes(b"changed")
            with self.assertRaisesRegex(w.Blocked, "input_hash_mismatch"):
                self.render(packet, environment)
        members, _, source = w.packet_read(packet)
        members["native/source/collector.py"] = b"raise RuntimeError('must never run')\n"
        source["handoff_digest"] = w.handoff_digest(members, source)
        members["source.json"] = w.encode(source)
        forged = self.out()
        w.archive_write(forged, members)
        with self.assertRaisesRegex(w.Blocked, "native_reviewed_source_mismatch"):
            w.packet_read(forged)
        self.write(w.NATIVE_COLLECTOR, "# drift after review\n")
        with self.remote(), self.assertRaisesRegex(w.Blocked, "source_or_current_drift"):
            w.command(self.repo, packet, environment)

    def test_publication_advance_invalidates_command(self):
        packet = self.ready(self.native_fixture()["request"])
        self.write("unrelated.txt", "fixture\n")
        self.g("add", "unrelated.txt")
        self.g("commit", "-qm", "fixture publication advance")
        with self.remote(), self.assertRaisesRegex(w.Blocked, "publication_changed_since_review"):
            w.command(self.repo, packet, self.production_environment())

    def test_production_command_requires_destination_bindings_without_inputs(self):
        request = self.native_fixture(bound=True)["request"]
        self.assertEqual(request["inputs"], [])
        environment = self.production_environment()
        packet = self.ready(request, environment)
        with self.remote():
            with self.assertRaisesRegex(w.Blocked, "command_production_environment_missing"):
                w.command(self.repo, packet)
            for role in ("REPO_ROOT", "ARTIFACT_ROOT", "BUNDLE_ROOT"):
                with self.subTest(role=role), self.assertRaisesRegex(w.Blocked, "role_missing:" + role):
                    self.render(packet, {k: v for k, v in environment.items() if k != role})
            with self.assertRaisesRegex(w.Blocked, "production_repository_role_mismatch"):
                self.render(packet, dict(environment, REPO_ROOT=str(self.base)))
            with self.assertRaisesRegex(w.Blocked, "native_delivery_collides_with_original_status"):
                self.render(packet, dict(environment, BUNDLE_ROOT=environment["ARTIFACT_ROOT"]))
            alternative = self.base / "other-destination"
            alternative.mkdir()
            with self.assertRaisesRegex(w.Blocked, "native_destination_attempt_mismatch"):
                self.render(packet, dict(environment, BUNDLE_ROOT=str(alternative)))
            companion = Path(environment["BUNDLE_ROOT"]) / "returned.log"
            companion.write_bytes(b"pre-existing companion")
            with self.assertRaisesRegex(w.Blocked, "native_delivery_destination_exists"):
                self.render(packet, environment)
            companion.unlink()
            self.assertIn(w.NATIVE_OWNER, self.render(packet, environment))

    def test_native_original_and_delivered_destinations_are_exclusive(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        packet = self.ready(request, environment)
        for role, label, suffixes in (
                ("ARTIFACT_ROOT", "original", (".log", "-gate-status.json")),
                ("BUNDLE_ROOT", "delivery", (".log", "-run-summary.json", "-gate-status.json"))):
            for suffix in suffixes:
                with self.subTest(role=role, suffix=suffix):
                    occupied = Path(environment[role]) / ("returned" + suffix)
                    occupied.write_bytes(b"old owner bytes")
                    reason = "native_" + label + "_destination_exists:" + suffix
                    try:
                        with self.remote(), self.assertRaisesRegex(w.Blocked, reason):
                            self.render(packet, environment)
                        output = self.out()
                        with self.assertRaisesRegex(w.Blocked, reason):
                            w.prepare(self.repo, request, output, environment)
                        self.assertFalse(output.exists())
                        self.assertEqual(occupied.read_bytes(), b"old owner bytes")
                    finally:
                        occupied.unlink()
        with self.remote():
            self.assertIn(w.NATIVE_OWNER, self.render(packet, environment))

    def test_native_fixture_attempt_uses_resolved_destination_spelling(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        packet = self.ready(request, environment)
        root = Path(environment["BUNDLE_ROOT"])
        spelling = Path(str(root).lower()) if os.name == "nt" else root.parent / root.name / ".." / root.name
        resolved = w.collection_destination({"BUNDLE_ROOT": spelling}, spelling / "returned.zip")
        self.assertEqual(resolved.as_posix(), (root / "returned.zip").as_posix())
        self.assertEqual(w.sha(resolved.as_posix().encode()),
                         request["production"]["native"]["attempt_sha256"])
        with self.remote():
            self.assertIn(w.NATIVE_OWNER, self.render(packet, dict(environment, BUNDLE_ROOT=str(spelling))))

    @contextmanager
    def destination_alias(self, alias, target):
        try:
            alias.symlink_to(target, target_is_directory=True)
        except OSError:
            if os.name != "nt":
                raise
            # Restricted Windows hosts may deny directory symlink creation.
            # Simulate resolution only under this alias.
            alias.mkdir(exist_ok=True)
            resolve = Path.resolve

            def resolve_alias(path, *args, **kwargs):
                if path.is_relative_to(alias):
                    path = target / path.relative_to(alias)
                return resolve(path, *args, **kwargs)

            with patch.object(Path, "resolve", resolve_alias):
                yield
        else:
            try:
                yield
            finally:
                alias.unlink()

    def nested_native_fixture(self, fixture, role, declared_parent, real_parent):
        native = copy.deepcopy(fixture)
        environment = self.production_environment()
        root = Path(environment[role])
        parent = root / real_parent
        parent.mkdir(exist_ok=True)
        request = native["request"]
        relative_path = declared_parent + "/returned.zip"
        request["expected_outputs"] = [{"role": role, "path": relative_path}]
        argv = request["production"]["argv"]
        argv[argv.index("--output") + 1] = "{" + role + "}/" + relative_path
        destination = (parent.resolve(strict=True) / "returned.zip").as_posix()
        request["production"]["native"]["attempt_sha256"] = w.sha(destination.encode())
        original_log = (Path(environment["ARTIFACT_ROOT"]) / "returned.log").as_posix()
        self.original_attempt(native, destination, original_log=original_log)
        return native, environment

    def test_h3_rejects_nested_alias_before_preparation_render_and_owner_storage(self):
        fixture = self.native_fixture(bound=True)
        for role in ("BUNDLE_ROOT", "ARTIFACT_ROOT"):
            with self.subTest(role=role):
                native, environment = self.nested_native_fixture(fixture, role, "alias", "real")
                request = native["request"]
                root = Path(environment[role])
                output = self.out()
                reason = "^native_destination_relative_path_mismatch:" + role + "$"
                with self.destination_alias(root / "alias", root / "real"), self.remote(), \
                        patch.object(w, "execution_host", side_effect=self.fixture_host):
                    before = sorted((self.base / "volatile").rglob("*"))
                    with self.assertRaisesRegex(w.Blocked, reason):
                        w.prepare(self.repo, request, output, environment)
                    self.assertFalse(output.exists())
                    self.assertEqual(sorted((self.base / "volatile").rglob("*")), before)

                    # Emulate an H2 packet already bound to the canonical path.
                    # Only packet creation uses the old destination outcome.
                    paths = (Path(environment["ARTIFACT_ROOT"]), Path(native["original_path"]),
                             Path(environment["ARTIFACT_ROOT"]) / "candidate")
                    with patch.object(w, "check_production_destinations", return_value=paths):
                        packet = self.ready(request, environment)
                    members, _, _ = w.packet_read(packet)
                    argv = w.resolved_invocation_args(request, w.decode(members["publication.json"]),
                                                     (None, self.repo, *paths))
                    with self.assertRaisesRegex(w.Blocked, reason):
                        self.render(packet, environment)
                    with self.assertRaisesRegex(w.Blocked, reason):
                        w.verify_owner_invocation(self.repo, packet, self.base / "private environment.json",
                                                  w.packet_transport_digest(packet), argv,
                                                  self.repo / w.NATIVE_OWNER, sys.executable)
                    self.assertEqual(sorted((self.base / "volatile").rglob("*")), before)
                alternate = root / "alternate"
                alternate.mkdir()
                for target, rejection in ((alternate, "native_destination_attempt_mismatch:" + role),
                                          (self.base, "output_outside_bundle_role")):
                    with self.destination_alias(root / "alias", target), self.remote(), \
                            self.assertRaisesRegex(w.Blocked, "^" + rejection + "$"):
                        self.render(packet, environment)

    def test_h3_nested_destination_round_trips_with_ordinary_and_aliased_roots(self):
        fixture = self.native_fixture(bound=True)
        for role in ("BUNDLE_ROOT", "ARTIFACT_ROOT"):
            for use_alias in (False, True):
                with self.subTest(role=role, root_alias=use_alias):
                    self.nested_destination_round_trip(fixture, role, use_alias)

    def nested_destination_round_trip(self, fixture, role, use_alias):
        native, environment = self.nested_native_fixture(fixture, role, "nested", "nested")
        root = Path(environment[role])
        alias = root.parent / (root.name + " alias")
        context = self.destination_alias(alias, root) if use_alias else nullcontext()
        if use_alias:
            environment[role] = str(alias)
        request = native["request"]
        with context, self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host):
            packet = self.ready(request, environment)
            members, _, source = w.packet_read(packet)
            published = w.decode(members["publication.json"])
            spec = w.check_packet_execution(members, request, source)
            _, paths, _ = w.execution_configuration(self.repo, request, environment, spec)
            argv = w.resolved_invocation_args(request, published, paths)
            self.assertEqual(paths[3].as_posix(), native["original_path"])
            self.assertIn(w.private_tcsh_token(native["original_path"]), self.render(packet, environment))
            w.verify_owner_invocation(self.repo, packet, self.base / "private environment.json",
                                      w.packet_transport_digest(packet), argv, self.repo / w.NATIVE_OWNER,
                                      sys.executable)
        native["status"]["execution_binding"] = w.invocation_receipt(source, published, child_verified=True)
        custody = self.out().with_suffix("")
        retained = custody / "nested"
        retained.mkdir(parents=True)
        status = self.write_native(native, directory=retained)
        status_file = retained / "returned-gate-status.json"
        status_file.write_bytes(b" \n" + status_file.read_bytes())
        status_bytes = status_file.read_bytes()
        result = custody / "result.zip"
        w.ingest_result(packet, status, {"BUNDLE_ROOT": str(custody), role: str(custody)}, result, status_bytes)
        replay, _, _ = w.packet_read(result)
        self.assertEqual(replay["native/result/owner-status.json"], status_bytes)
        provenance = w.decode(replay["result.json"])["native_provenance"]
        self.assertEqual(provenance["original_output_path_sha256"],
                         request["production"]["native"]["attempt_sha256"])

    def test_h2_private_environment_is_bound_before_review_and_again_at_entry(self):
        native = self.native_fixture(bound=True)
        request = native["request"]
        environment = self.production_environment()
        inputs = self.base / "input files"
        inputs.mkdir()
        input_file = inputs / "data.json"
        input_file.write_bytes(b"original input")
        request["inputs"] = [{"role": "INPUT", "path": input_file.name, "sha256": None,
                              "producer": "fixture-input", "cohort": "fixture"}]
        environment["INPUT"] = str(inputs)
        with self.assertRaisesRegex(w.Blocked, "prepare_production_execution_environment_missing"):
            self.prepare(request)
        packet = self.ready(request, environment)
        members, _, source = w.packet_read(packet)
        published = w.decode(members["publication.json"])
        self.assertNotIn(self.base.as_posix().encode(), members["source.json"])
        self.assertNotIn(str(self.base).encode(), members["request.json"])
        with self.remote(), patch.dict(os.environ, {"KAONLT_PYTHON": "bad", "KAONLT_REPO_ROOT": "bad"}):
            stale = self.render(packet, environment)
        with self.remote(), patch.dict(os.environ, {"KAONLT_PYTHON": "different"}):
            self.assertEqual(stale, self.render(packet, environment))
        private = self.base / "private environment.json"
        anchor = w.packet_transport_digest(packet)
        with patch.object(w, "execution_host", side_effect=self.fixture_host):
            _, paths, _ = w.execution_configuration(self.repo, request, environment,
                                                      w.check_packet_execution(members, request, source))
        argv = w.resolved_invocation_args(request, published, paths)
        args = (self.repo, packet, private, anchor)
        caller = (self.repo / w.NATIVE_OWNER, sys.executable)
        with self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host):
            launcher_scope = {}
            receipt, _, _, _ = w.verify_owner_invocation(*args, argv, *caller, launcher_scope=launcher_scope)
            self.assertEqual(receipt, w.invocation_receipt(source, published))
            self.assertIn(("PACKET", packet), launcher_scope["protected"])
            self.assertIn(("ENVIRONMENT", private), launcher_scope["protected"])
            self.assertIn(input_file.resolve(), [path for _, path in launcher_scope["protected"]])
            self.assertIn(paths[3], launcher_scope["evidence"])
            for altered, reason in ((argv + argv[:2], "production_invocation_options_mismatch"),
                                    (argv[:-1] + [self.base.as_posix()], "production_invocation_argument_mismatch")):
                with self.subTest(reason=reason), self.assertRaisesRegex(w.Blocked, reason):
                    w.verify_owner_invocation(*args, altered, *caller)
            with self.assertRaisesRegex(w.Blocked, "production_invocation_packet_mismatch"):
                w.verify_owner_invocation(self.repo, packet, private, "0" * 64, argv, *caller)
            with self.assertRaisesRegex(w.Blocked, "production_executing_owner_mismatch"):
                w.verify_owner_invocation(*args, argv, self.repo / "testing/owner.py", sys.executable)
            input_file.write_bytes(b"changed input with no declared hash")
            with self.assertRaisesRegex(w.Blocked, "production_execution_binding_mismatch:inputs"):
                w.verify_owner_invocation(*args, argv, *caller)
            input_file.write_bytes(b"original input")
            private.write_bytes(w.encode(dict(environment, PYTHON=str(self.base / "missing"))))
            with self.assertRaisesRegex(w.Blocked, "production_python_unavailable"):
                w.verify_owner_invocation(*args, argv, *caller)
            private.write_bytes(w.encode(environment))
            candidate = paths[-1] / next(iter(w.native_execution_spec(members, source)[0].values()))
            candidate.write_bytes(b"changed candidate")
            with self.assertRaisesRegex(w.Blocked, "production_materialization_hash_mismatch"):
                w.verify_owner_invocation(*args, argv, *caller)
        self.assertEqual(list(paths[2].iterdir()), [paths[-1]])
        self.assertFalse(paths[3].exists())

    def test_h2_packet_and_environment_are_protected_from_original_summary(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        packet = self.ready(request, environment)
        members, _, source = w.packet_read(packet)
        published = w.decode(members["publication.json"])
        spec = w.check_packet_execution(members, request, source)
        private = self.base / "private environment.json"
        private.write_bytes(w.encode(environment))
        owner = self.repo / w.NATIVE_OWNER
        with self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host):
            _, paths, _ = w.execution_configuration(self.repo, request, environment, spec)
            summary = paths[2] / spec[2]
            argv = w.resolved_invocation_args(request, published, paths)
            for role, protected in (("PACKET", packet), ("ENVIRONMENT", private)):
                for alias in ("same-name", "hard-link", "symbolic-link"):
                    with self.subTest(role=role, alias=alias):
                        raw = protected.read_bytes()
                        invocation_packet, invocation_environment = packet, private
                        if alias == "same-name":
                            summary.write_bytes(raw)
                            if role == "PACKET":
                                invocation_packet = summary
                            else:
                                invocation_environment = summary
                        elif alias == "hard-link":
                            os.link(protected, summary)
                        else:
                            try:
                                summary.symlink_to(protected)
                            except OSError:
                                self.skipTest("OS does not permit fixture symlinks")
                        try:
                            reason = "production_input_aliases_writable_destination:" + role
                            with self.assertRaisesRegex(w.Blocked, reason):
                                w.command(self.repo, invocation_packet, environment,
                                          environment_path=invocation_environment)
                            with self.assertRaisesRegex(w.Blocked, reason):
                                w.verify_owner_invocation(self.repo, invocation_packet, invocation_environment,
                                    w.packet_transport_digest(invocation_packet), argv, owner, sys.executable)
                            self.assertEqual(summary.read_bytes(), raw)
                            self.assertEqual(protected.read_bytes(), raw)
                            self.assertFalse(paths[3].exists())
                            self.assertEqual(set(paths[2].iterdir()), {summary, paths[-1]})
                        finally:
                            summary.unlink()
            summary.write_bytes(b"an unrelated prior run summary")
            self.assertIn(w.NATIVE_OWNER, w.command(self.repo, packet, environment, environment_path=private))
            w.verify_owner_invocation(self.repo, packet, private, w.packet_transport_digest(packet),
                                      argv, owner, sys.executable)
            self.assertEqual(summary.read_bytes(), b"an unrelated prior run summary")

    def test_h2_protects_transport_at_adjacent_writable_destinations(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        packet = self.ready(request, environment)
        members, _, source = w.packet_read(packet)
        published = w.decode(members["publication.json"])
        spec = w.check_packet_execution(members, request, source)
        private = self.base / "private environment.json"
        raw = w.encode(environment)
        private.write_bytes(raw)
        with self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host):
            _, paths, _ = w.execution_configuration(self.repo, request, environment, spec)
            artifact, output = paths[2:4]
            argv = w.resolved_invocation_args(request, published, paths)
            for name in sorted(spec[3] - {spec[2]}):
                with self.subTest(artifact=name):
                    destination = artifact / name
                    os.link(private, destination)
                    try:
                        with self.assertRaisesRegex(w.Blocked, "production_input_aliases_writable_destination:ENVIRONMENT"):
                            w.command(self.repo, packet, environment, environment_path=private)
                    finally:
                        destination.unlink()
            for destination in [output, artifact / (output.stem + ".log"),
                                *(output.with_name(output.stem + suffix)
                                  for suffix in (".log", "-run-summary.json", "-gate-status.json"))]:
                with self.subTest(destination=destination.name):
                    os.link(private, destination)
                    try:
                        with self.assertRaisesRegex(w.Blocked, "output_exists|native_.*destination_exists"):
                            w.command(self.repo, packet, environment, environment_path=private)
                    finally:
                        destination.unlink()
            # The attempt's own original status is allowed at the child seam
            # but can't be a hard-link alias of an execution input there.
            original = artifact / (output.stem + "-gate-status.json")
            anchor = w.packet_transport_digest(packet)
            os.link(private, original)
            try:
                with self.assertRaisesRegex(w.Blocked, "production_input_aliases_writable_destination:ENVIRONMENT"):
                    w.verify_owner_invocation(self.repo, packet, private, anchor, argv,
                        self.repo / w.NATIVE_OWNER, sys.executable, original_status=original)
            finally:
                original.unlink()
            original.write_bytes(b"ordinary owned status")
            w.verify_owner_invocation(self.repo, packet, private, anchor, argv,
                self.repo / w.NATIVE_OWNER, sys.executable, original_status=original)
            self.assertEqual(original.read_bytes(), b"ordinary owned status")
            self.assertEqual(private.read_bytes(), raw)

    @unittest.skipUnless(os.name == "posix", "POSIX destination alias fixture")
    def test_h2_rejects_invalid_original_and_adjacent_destinations_at_both_entry_points(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        packet = self.ready(request, environment)
        members, _, source = w.packet_read(packet)
        published = w.decode(members["publication.json"])
        spec = w.check_packet_execution(members, request, source)
        private = self.base / "private environment.json"
        private.write_bytes(w.encode(environment))
        outside = self.base / "untouched outside file"
        outside.write_bytes(b"outside bytes")
        packet_before, private_before = packet.read_bytes(), private.read_bytes()
        with self.remote(), patch.object(w, "execution_host", side_effect=self.fixture_host):
            _, paths, _ = w.execution_configuration(self.repo, request, environment, spec)
            argv = w.resolved_invocation_args(request, published, paths)
            artifact = paths[2]
            summary = artifact / spec[2]
            candidate = artifact / spec[0]["f2"]
            product = next(artifact / name for name in sorted(spec[3]) if name.endswith(".pdf"))
            for destination, label in ((summary, "original_summary"), (candidate, "staged_candidate"),
                                       (product, "profile_artifact")):
                for form in ("directory", "escaping symlink", "dangling symlink", "fifo"):
                    with self.subTest(role=label, form=form):
                        if form == "directory":
                            destination.mkdir()
                        elif form == "fifo":
                            os.mkfifo(destination)
                        else:
                            destination.symlink_to(outside if form == "escaping symlink"
                                                    else artifact / "absent safe target")
                        expected = ("production_destination_outside_volatile:" if form == "escaping symlink"
                                    else "production_destination_not_regular:") + label
                        try:
                            with self.assertRaisesRegex(w.Blocked, expected):
                                w.command(self.repo, packet, environment, environment_path=private)
                            with self.assertRaisesRegex(w.Blocked, expected):
                                w.verify_owner_invocation(self.repo, packet, private,
                                    w.packet_transport_digest(packet), argv, self.repo / w.NATIVE_OWNER,
                                    sys.executable)
                            self.assertEqual(outside.read_bytes(), b"outside bytes")
                            self.assertEqual(packet.read_bytes(), packet_before)
                            self.assertEqual(private.read_bytes(), private_before)
                            self.assertFalse(paths[3].exists())
                            self.assertEqual(set(artifact.iterdir()), {paths[-1], destination})
                        finally:
                            if form == "directory":
                                destination.rmdir()
                            else:
                                destination.unlink()
            summary.write_bytes(b"unrelated prior summary")
            self.assertIn(w.NATIVE_OWNER, w.command(self.repo, packet, environment, environment_path=private))
            w.verify_owner_invocation(self.repo, packet, private, w.packet_transport_digest(packet),
                                      argv, self.repo / w.NATIVE_OWNER, sys.executable)
            self.assertEqual(summary.read_bytes(), b"unrelated prior summary")

    def test_h2_status_binding_required_for_ingestion_replay_and_diagnosis(self):
        native = self.native_fixture(bound=True)
        packet = self.ready(native["request"], self.production_environment())
        members, _, source = w.packet_read(packet)
        published = w.decode(members["publication.json"])
        native["status"]["execution_binding"] = w.invocation_receipt(source, published, child_verified=True)
        status = self.write_native(native)
        files = {"status": ("BUNDLE_ROOT", "returned-gate-status.json")}
        for change, reason in ((None, "owner_execution_binding_missing"),
                               (dict(status["execution_binding"], execution_digest="0" * 64),
                                "owner_execution_binding_mismatch"),
                               (dict(status["execution_binding"], child_environment_verified=False),
                                "owner_child_execution_binding_missing")):
            with self.subTest(reason=reason):
                altered = dict(status, execution_binding=change)
                if change is None:
                    del altered["execution_binding"]
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, reason):
                    w.ingest_result(packet, altered, native["environment"], output)
                self.assertFalse(output.exists())
                (self.base / "returned-gate-status.json").write_bytes(w.encode(altered))
                report = w.diagnose_result(native["environment"], files, packet=packet)
                self.assertIn(reason, report["uncertainty"])
                self.assertEqual(report["attribution"], "unestablished")
        self.write_native(native)
        output = self.out()
        w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        result, _, _ = w.packet_read(output)
        self.assertTrue(w.decode(result["result.json"])["owner_success"])
        returned = w.decode(result["native/result/owner-status.json"])
        del returned["execution_binding"]
        result["native/result/owner-status.json"] = w.encode(returned)
        forged = self.out()
        w.archive_write(forged, result)
        with self.assertRaisesRegex(w.Blocked, "owner_execution_binding_missing"):
            w.packet_read(forged)
        del source["execution"]
        source["handoff_digest"] = w.handoff_digest(members, source)
        members["source.json"] = w.encode(source)
        stripped = self.out()
        w.archive_write(stripped, members)
        with self.assertRaisesRegex(w.Blocked, "production_execution_binding_missing"):
            w.packet_read(stripped)

    def test_h2_python_environment_and_private_shell_grammar(self):
        baseline = {"executable": sys.executable, "prefix": sys.prefix, "base_prefix": sys.base_prefix,
                    "implementation": sys.implementation.name, "version": sys.version, "search": ["fixture"]}
        virtual = dict(baseline, prefix=str(self.base))
        self.assertNotEqual(w.runtime_identity(baseline)[1], w.runtime_identity(virtual)[1])
        self.assertEqual(w.private_tcsh_token("/fixture/path with spaces"), '"/fixture/path with spaces"')
        for unsafe in ("bad!history", "bad\ncommand", 'bad"quote', "bad${ambient}", "bad\\escape", "bad;command"):
            with self.subTest(value=unsafe), self.assertRaisesRegex(w.Blocked, "private_shell_token_unsafe"):
                w.private_tcsh_token(unsafe)
        for shell_environment in ({"BASH_ENV": "/fixture/startup"},
                                  {"BASH_FUNC_python3%%": "() { false; }"}):
            with self.assertRaisesRegex(w.Blocked, "production_launcher_shell_override"):
                w.launcher_python(shell_environment)

    def test_h2_reexported_root_change_blocks_render_and_owner(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        package = self.base / "fixture installed" / "ltsep"
        package.mkdir(parents=True)
        (package / "__init__.py").write_text("from .ltsep import Root\n", encoding="utf-8")
        (package / "pathing.py").write_text("# fixture pathing\n", encoding="utf-8")
        values = dict.fromkeys(w.EXECUTION_PATH_FIELDS, "")
        values.update(VOLATILEPATH=(self.base / "volatile").as_posix(),
                      LTANAPATH=self.repo.as_posix(), OUTPATH=environment["ARTIFACT_ROOT"],
                      ANATYPE="Kaon")
        resolver = package / "ltsep.py"
        definition = ("from pathlib import Path\nclass Root:\n"
                      "    def __init__(self, caller, *args):\n"
                      f"        self.__dict__.update({values!r})\n")
        resolver.write_text(definition, encoding="utf-8")
        python = w.python_entry(sys.executable)
        self.fixture_host = w.execution_host
        with patch.dict(os.environ, {"PYTHONPATH": str(package.parent)}), \
                patch.object(w, "launcher_python", return_value=python), self.remote():
            packet = self.ready(request, environment)
            members, _, source = w.packet_read(packet)
            spec = w.check_packet_execution(members, request, source)
            _, paths, _ = w.execution_configuration(self.repo, request, environment, spec)
            argv = w.resolved_invocation_args(request, w.decode(members["publication.json"]), paths)
            private = self.base / "private environment.json"
            self.assertIn(w.NATIVE_OWNER, self.render(packet, environment))
            anchor = w.packet_transport_digest(packet)
            w.verify_owner_invocation(self.repo, packet, private, anchor, argv,
                                      self.repo / w.NATIVE_OWNER, sys.executable)
            resolver.write_text(definition + "        if Path(caller).name == 'main.py':\n"
                                "            self.OUTPATH = str(Path(caller).parent / 'redirected')\n",
                                encoding="utf-8")
            with self.subTest(route="render"), self.assertRaisesRegex(w.Blocked, "host:ltsep"):
                self.render(packet, environment)
            with self.subTest(route="owner"), self.assertRaisesRegex(w.Blocked, "host:ltsep"):
                w.verify_owner_invocation(self.repo, packet, private, anchor, argv,
                                          self.repo / w.NATIVE_OWNER, sys.executable)
            self.assertFalse(paths[3].exists())
            self.assertEqual(list(Path(environment["BUNDLE_ROOT"]).iterdir()), [])

    @unittest.skipIf(os.name == "nt", "POSIX python3 launcher fixture")
    def test_h2_reads_real_resolver_and_detects_installed_path_map_and_import_drift(self):
        self.native_fixture(bound=True)
        self.production_environment()
        volatile = self.base / "volatile"
        package = self.base / "fixture installed" / "ltsep"
        package.mkdir(parents=True)
        config = self.base / "path-map.json"
        values = dict.fromkeys(w.EXECUTION_PATH_FIELDS, "")
        values.update(VOLATILEPATH=volatile.as_posix(), LTANAPATH=self.repo.as_posix(), ANATYPE="Kaon")
        config.write_bytes(w.encode(values))
        (package / "__init__.py").write_text(
            "import json\nfrom pathlib import Path\nclass Root:\n"
            f"    def __init__(self, *args):\n        self.__dict__.update(json.loads(Path({str(config)!r}).read_bytes()))\n",
            encoding="utf-8")
        pathing = package / "pathing.py"
        pathing.write_text("# synthetic installed pathing\n", encoding="utf-8")
        executable = w.python_entry(sys.executable)
        with patch.dict(os.environ, {"PATH": os.pathsep.join([str(executable.parent), "/usr/bin", "/bin"]),
                                     "PYTHONPATH": str(package.parent)}, clear=False):
            self.assertEqual(w.execution_host(self.repo, executable)[0], volatile)
            original = w.execution_host(self.repo, executable)[1]
            config.write_bytes(w.encode(dict(values, ANATYPE="fixture-drift")))
            self.assertNotEqual(original["paths"], w.execution_host(self.repo, executable)[1]["paths"])
            pathing.write_text("# changed installed pathing\n", encoding="utf-8")
            self.assertNotEqual(original["ltsep"], w.execution_host(self.repo, executable)[1]["ltsep"])
            config.write_bytes(w.encode(dict(values, VOLATILEPATH="/")))
            with self.assertRaisesRegex(w.Blocked, "production_volatile_root_invalid"):
                w.execution_host(self.repo, executable)

    def test_h2_retargeted_destination_parent_and_substituted_packet_fail_before_storage(self):
        request = self.native_fixture(bound=True)["request"]
        environment = self.production_environment()
        bundle = Path(environment["BUNDLE_ROOT"])
        link = bundle.parent / "bundle-alias"
        try:
            link.symlink_to(bundle, target_is_directory=True)
        except OSError:
            self.skipTest("OS does not permit fixture symlinks")
        environment["BUNDLE_ROOT"] = str(link)
        packet = self.ready(request, environment)
        replacement = self.ready(dict(request, id="different-approved-task"), environment)
        with self.remote():
            self.render(packet, environment)
        private = self.base / "private environment.json"
        anchor = w.packet_transport_digest(packet)
        with self.assertRaisesRegex(w.Blocked, "production_invocation_packet_mismatch"):
            w.verify_owner_invocation(self.repo, replacement, private, anchor, [],
                                      self.repo / w.NATIVE_OWNER, sys.executable)
        alternative = bundle.parent / "different parent"
        alternative.mkdir()
        link.unlink()
        link.symlink_to(alternative, target_is_directory=True)
        with self.remote(), self.assertRaisesRegex(w.Blocked, "native_destination_attempt_mismatch"):
            self.render(packet, environment)
        self.assertEqual(list(alternative.iterdir()), [])
        self.assertEqual(list(bundle.iterdir()), [])

    def test_h2_tcsh_private_tokens_use_no_ambient_values(self):
        import shutil
        tcsh = shutil.which("tcsh")
        if tcsh is None:
            self.skipTest("tcsh is unavailable")
        recorder = self.base / "argument recorder.py"
        recorder.write_text("import json,sys,os; "
                            "print(json.dumps([sys.argv[1:], os.environ['KAONLT_H2_EXPECTED']]))",
                            encoding="utf-8")
        values = ["/fixture/role one", "exact-value"]
        command = ("cd " + w.private_tcsh_token(self.base.as_posix()) + " && /usr/bin/env "
                   + " ".join(w.private_tcsh_token(v) for v in
                              ["KAONLT_H2_EXPECTED=approved", Path(sys.executable).as_posix(),
                               recorder.as_posix(), *values]))
        for ambient in ({}, {"KAONLT_H2_EXPECTED": "stale", "KAONLT_PYTHON": "stale"}):
            result = subprocess.run([tcsh, "-f", "-c", command], env=ambient,
                                    capture_output=True, text=True, check=True)
            self.assertEqual(json.loads(result.stdout), [values, "approved"])

    def test_command_rejects_shell_injection(self):
        for value in ("$(touch bad)", "x;exit", "!history", "{UNKNOWN}", "x\ny"):
            with self.subTest(value=value), self.assertRaises(w.Blocked):
                w.tcsh_token(value, self.head)

    def test_retrieval_returns_only_named_files_with_original_provenance(self):
        req = self.retrieval()
        original = b'{"signed":-1}\n'
        req["inputs"][0]["sha256"] = w.sha(original)
        packet = self.ready(req)
        self.assert_retrieval_renders_without_custody(packet, req["id"])
        retained = self.base / "synthetic custody" / "retained"
        (retained / "run").mkdir(parents=True)
        (retained / "run/native.json").write_bytes(original)
        (retained / "unrelated").write_bytes(b"do not collect")
        environment = self.base / "synthetic custody" / "environment.json"
        environment.write_bytes(w.encode({"RETAINED": str(retained), "BUNDLE_ROOT": str(self.base)}))
        output = self.out()
        with self.remote(), redirect_stdout(io.StringIO()) as stdout:
            self.assertEqual(w.main(["--root", str(self.repo), "retrieve", "--packet", str(packet),
                                     "--environment", str(environment), "--output", str(output)]), 0)
        self.assertEqual(json.loads(stdout.getvalue())["retrieval_integrity"], "PASS")
        self.verify_retrieved_packet(output)
        members = w.archive_read(output)
        with members["payload/RETAINED/run/native.json"].open() as f:
            self.assertEqual(f.read(), original)
        self.assertFalse(any("unrelated" in name for name in members))
        result = w.decode(members["result.json"])
        self.assertEqual(result["inputs"][0]["producer"], "older-producer-source")
        self.assertEqual(result["inputs"][0]["cohort"], "exact-requested-cohort")
        self.assertEqual(result["scientific_acceptance"], "NOT VERIFIED")
        self.assertEqual(result["inputs"][0]["historical_sha256"], w.sha(original))
        self.assertEqual(result["inputs"][0]["provenance_status"], "DECLARED / NOT VERIFIED")
        self.assertNotIn(str(retained), b"".join(v for v in members.values() if isinstance(v, bytes)).decode(errors="replace"))
        with self.remote(), self.assertRaisesRegex(w.Blocked, "result_already_collected"):
            w.command(self.repo, output)

    def test_retrieval_render_requires_approval_publication_and_reviewed_source(self):
        request = self.retrieval()
        prepared = self.prepare(request)
        approved = self.reviewed(prepared)
        packet = self.ready(request)
        with self.remote():
            for candidate, reason in ((prepared, "review_missing:user_approval"),
                                      (approved, "publication_review_missing")):
                with self.subTest(reason=reason), self.assertRaisesRegex(w.Blocked, reason):
                    w.command(self.repo, candidate)
            self.write("src/physics.py", "VALUE=2\n")
            with self.assertRaisesRegex(w.Blocked, "source_or_current_drift"):
                w.command(self.repo, packet)

    def test_rendered_retrieval_binds_exact_synchronized_packet(self):
        req = self.retrieval()
        a = self.ready(req)
        req["inputs"][0]["path"] = "run/other.json"
        b = self.ready(req)
        retained = self.base / "retained"
        (retained / "run").mkdir(parents=True)
        (retained / "run/native.json").write_bytes(b"A")
        (retained / "run/other.json").write_bytes(b"B")
        environment = self.base / "private environment.json"
        environment.write_bytes(w.encode({"RETAINED": str(retained), "BUNDLE_ROOT": str(self.base)}))
        relocated = self.base / "relocated packet.zip"
        relocated.write_bytes(a.read_bytes())
        with self.remote():
            rendered_a = w.command(self.repo, a)
            rendered_b = w.command(self.repo, b)
            self.assertNotEqual(rendered_a, rendered_b)
            args = self.rendered_retrieval_args(rendered_a, b, environment)
            self.assert_bound_cli_blocked(args, "retrieval_invocation_packet_mismatch")
            repackaged = self.base / "same members.zip"
            repackaged.write_bytes(a.read_bytes() + b"different transport bytes")
            self.assertEqual(w.packet_read(repackaged), w.packet_read(a))
            self.assert_bound_cli_blocked(self.rendered_retrieval_args(rendered_a, repackaged, environment),
                                          "retrieval_invocation_packet_mismatch")
            index = args.index("--packet-sha256")
            self.assert_bound_cli_blocked(args[:index] + args[index + 2:],
                                          "retrieval_invocation_packet_sha256_missing")
            self.assert_bound_cli_blocked(args[:index + 1] + ["bad"] + args[index + 2:],
                                          "retrieval_invocation_packet_sha256_invalid")
            output = self.base / "fixture.zip"
            with patch.object(w, "collection_destination", side_effect=AssertionError("custody touched")):
                for anchor, reason in ((None, "packet_sha256_missing"), ("bad", "packet_sha256_invalid"),
                                       (w.sha(a.read_bytes()), "packet_mismatch")):
                    with self.assertRaisesRegex(w.Blocked, "retrieval_invocation_" + reason):
                        w.retrieve(self.repo, b, environment, output, packet_sha256=anchor)
                    self.assertFalse(output.exists())
            for rendered, packet, member, expected in (
                    (rendered_a, relocated, "run/native.json", b"A"),
                    (rendered_b, b, "run/other.json", b"B")):
                with redirect_stdout(io.StringIO()):
                    self.assertEqual(w.main(self.rendered_retrieval_args(rendered, packet, environment)), 0)
                self.verify_retrieved_packet(output)
                with zipfile.ZipFile(output) as archive:
                    self.assertEqual(archive.read("payload/RETAINED/" + member), expected)
                output.unlink()

    def test_retrieval_packet_replacement_between_checks(self):
        req = self.retrieval()
        a = self.ready(req)
        req["inputs"][0]["path"] = "run/other.json"
        b = self.ready(req)
        a_raw, b_raw = a.read_bytes(), b.read_bytes()
        original_ready, original_read = w.farm_ready, w.packet_read
        with self.remote():
            def replace_after_admission(root, path):
                result = original_ready(root, path)
                a.write_bytes(b_raw)
                return result

            with patch.object(w, "farm_ready", side_effect=replace_after_admission):
                with self.assertRaisesRegex(w.Blocked, "retrieval_invocation_packet_changed"):
                    w.command(self.repo, a)
            a.write_bytes(a_raw)

            def replace_before_validation(packet):
                if isinstance(packet, bytes):
                    a.write_bytes(b_raw)
                    self.assertEqual(packet, a_raw)
                return original_read(packet)

            with patch.object(w, "packet_read", side_effect=replace_before_validation):
                rendered = w.command(self.repo, a)
                self.assertIn('"' + w.sha(a_raw) + '"', rendered)
                a.write_bytes(a_raw)
                retained = self.base / "run"
                retained.mkdir()
                (retained / "native.json").write_bytes(b"checked snapshot")
                output = self.out()
                w.retrieve(self.repo, a, {"RETAINED": str(self.base), "BUNDLE_ROOT": str(self.base)},
                           output, packet_sha256=w.sha(a_raw))
        self.assertEqual(a.read_bytes(), b_raw)
        self.verify_retrieved_packet(output)
        with zipfile.ZipFile(output) as archive:
            self.assertEqual(archive.read("payload/RETAINED/run/native.json"), b"checked snapshot")

    def test_retrieval_admission_rejects_unavailable_roles_and_changed_inputs(self):
        request = self.retrieval()
        request["inputs"][0]["sha256"] = w.sha(b"reviewed")
        packet = self.ready(request)
        root = self.base / "custody"
        root.mkdir()
        environment = {"BUNDLE_ROOT": str(self.base), "RETAINED": str(root)}
        output = self.out()
        with self.remote():
            self.assertIn('"retrieve-bound"', w.command(self.repo, packet))
            for binding, reason in (
                    (None, "retrieval_environment_missing"),
                    ({}, "environment_role_missing:BUNDLE_ROOT"),
                    ({"BUNDLE_ROOT": str(self.base)}, "environment_role_missing:RETAINED"),
                    (dict(environment, BUNDLE_ROOT=str(root / "missing")),
                     "retrieval_output_role_unavailable:BUNDLE_ROOT"),
                    (dict(environment, RETAINED=str(root / "missing")),
                     "retrieval_input_unavailable:RETAINED:run/native.json"),
                    (environment, "file_missing_or_outside_role:run/native.json")):
                with self.subTest(reason=reason), self.assertRaisesRegex(w.Blocked, reason):
                    w.retrieve(self.repo, packet, binding, output)
                self.assertFalse(output.exists())
            (root / "run").mkdir()
            (root / "run/native.json").write_bytes(b"changed")
            with self.assertRaisesRegex(w.Blocked, "input_hash_mismatch"):
                w.retrieve(self.repo, packet, environment, output)
            self.assertFalse(output.exists())
            output.write_bytes(b"occupied")
            with self.assertRaisesRegex(w.Blocked, "output_exists"):
                w.retrieve(self.repo, packet, environment, output)
            self.assertEqual(output.read_bytes(), b"occupied")

    def test_retrieval_reobserves_publication_after_render(self):
        packet = self.ready(self.retrieval())
        with self.remote():
            rendered = w.command(self.repo, packet)
            self.write("unrelated.txt", "fixture publication advance\n")
            self.g("add", "unrelated.txt")
            self.g("commit", "-qm", "fixture publication advance")
            output = self.out()
            with self.assertRaisesRegex(w.Blocked, "publication_changed_since_review"):
                w.retrieve(self.repo, packet, None, output)
            self.assertFalse(output.exists())
            args = self.rendered_retrieval_args(rendered, packet, self.base / "unused.json")
            self.assert_bound_cli_blocked(args, "publication_changed_since_review")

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
        packet, output = self.ready(self.retrieval()), self.out()
        with self.remote(), self.assertRaisesRegex(w.Blocked, "outside_role"):
            w.retrieve(self.repo, packet, {"RETAINED": str(alias), "BUNDLE_ROOT": str(self.base)}, output)
        self.assertFalse(output.exists())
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
        packet = self.ready(self.native_fixture()["request"])
        status = {"schema_version": w.NATIVE_STATUS_SCHEMA,
                  "status": "failed", "failure_reason": "checker", "analysis_returncode": 0,
                  "source_commit": self.head}
        with self.assertRaisesRegex(w.Blocked, "owner_not_successful"):
            w.ingest_result(packet, status, {}, self.out())

    def test_production_result_needs_complete_owner_flags_and_matching_source(self):
        packet = self.ready(self.native_fixture()["request"])
        status = {"schema_version": w.NATIVE_STATUS_SCHEMA,
                  "status": "success", "failure_reason": None, "analysis_returncode": 0,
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
        req = self.native_fixture()["request"]
        for mode in ("debug", "automated", "iteration"):
            req["production"]["mode"] = mode
            with self.subTest(mode=mode), self.assertRaisesRegex(w.Blocked, "production_mode_unsupported"):
                self.prepare(req)
        req["production"]["mode"] = "full"
        owner = self.repo / w.NATIVE_OWNER
        self.write(w.NATIVE_OWNER, owner.read_text().replace('add_argument("--outdir"', 'add_argument("--invented"'))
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
        native = self.native_fixture()
        packet = self.ready(native["request"])
        status = self.write_native(native)
        (self.base / "returned.zip").write_bytes(b"fixture owner output substitution")
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "input_hash_mismatch"):
            w.ingest_result(packet, status, native["environment"], output)
        self.assertFalse(output.exists())

    def test_production_ingestion_preserves_payload_permission_error(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        status = self.write_native(native)
        environment = self.base / "ingestion-environment.json"
        environment.write_bytes(w.encode(native["environment"]))
        status_path = self.base / "returned-gate-status.json"
        output = self.out()
        denied = PermissionError("fixture custody denied")
        with patch.object(w, "stable_payload", side_effect=denied):
            with self.assertRaises(PermissionError) as caught:
                w.ingest_result(packet, status, native["environment"], output)
            self.assertIs(caught.exception, denied)
            stdout, stderr = io.StringIO(), io.StringIO()
            with redirect_stdout(stdout), redirect_stderr(stderr):
                code = w.main(["--root", str(self.repo), "result", "--packet", str(packet),
                               "--owner-status", str(status_path), "--environment", str(environment),
                               "--output", str(output)])
            self.assertEqual(code, 2)
            self.assertEqual(stdout.getvalue(), "")
            self.assertEqual(json.loads(stderr.getvalue()), {
                "status": "BLOCKED", "first_failed_invariant": "invalid_or_unavailable:PermissionError"})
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

    def test_native_rejects_multiple_outputs_across_roots(self):
        req = self.native_fixture()["request"]
        req["expected_outputs"] = [{"role": "ARTIFACT_ROOT", "path": "status.json"},
                                   {"role": "BUNDLE_ROOT", "path": "returned.zip"}]
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_output_scope_unsupported"):
            w.prepare(self.repo, req, output)
        self.assertFalse(output.exists())

    def test_native_rejects_original_and_delivered_status_collision(self):
        req = self.native_fixture()["request"]
        req["expected_outputs"] = ["returned.zip"]
        argv = req["production"]["argv"]
        argv[argv.index("--output") + 1] = "{ARTIFACT_ROOT}/returned.zip"
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_delivery_collides_with_original_status"):
            w.prepare(self.repo, req, output)
        self.assertFalse(output.exists())

    def test_native_success_ingestion_verify_review_and_independent_replay(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        with self.remote(), self.assertRaisesRegex(w.Blocked, "production_reviewed_execution_binding_required"):
            w.command(self.repo, packet, self.production_environment())
        status = self.write_native(native)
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
    def test_native_child_boundary_is_enforced_across_success_routes(self):
        native = self.native_fixture(bound=True)
        production = self.ready(native["request"], self.production_environment())
        published, _, source = w.packet_read(production)
        native["status"]["execution_binding"] = w.invocation_receipt(
            source, w.decode(published["publication.json"]), child_verified=True)
        preservation = {
            "ordinary_checkout_preservation": {"passed": True, "snapshot": {"porcelain": ""}},
            "installed_ltsep_preservation": {"passed": True, "original_source_sha256": {}},
        }
        boundary = {"outcome": "exited", "checks": [{"role": "ordinary_checkout"}, {"role": "installed_ltsep"}]}
        native["summary"].update(preservation)
        native["status"].update(preservation, child_boundary=boundary)
        self.refresh_native_inventory(native)
        bundle_root = Path(native["environment"]["BUNDLE_ROOT"])
        status = self.write_native(native, directory=bundle_root)
        status_path = bundle_root / "returned-gate-status.json"
        request = copy.deepcopy(native["request"])
        del request["production"]
        request.update(operation="retrieval", expected_outputs=[], retrieval_evidence={
            "configuration_sha256": native["request"]["production"]["native"]["configuration_sha256"]},
            inputs=[{"role": "BUNDLE_ROOT", "path": "returned.zip", "sha256": None, "producer": self.head,
                     "cohort": w.sha(w.encode(status["zip_identity"]))}])
        retention = self.ready(request)
        outputs = None
        # Both an E1 success and an original v1 record must survive every route.
        for version in ("historical", "E1"):
            with self.subTest(control=version):
                original = dict(status)
                if version == "historical":
                    del original["child_boundary"]
                raw = w.encode(original)
                status_path.write_bytes(raw)
                outputs = (self.out(), self.out())
                w.ingest_result(production, original, native["environment"], outputs[0], raw)
                with self.remote():
                    w.retrieve(self.repo, retention, native["environment"], outputs[1])
                for output in outputs:
                    self.assertEqual(w.packet_read(output)[0]["native/result/owner-status.json"], raw)

        identity = {"kind": "os_error", "message_sha256": w.sha(b"synthetic preservation failure")}
        ordinary, installed = boundary["checks"]
        cases = {
            "malformed": {"child_boundary": None},
            "raised despite zero exit": {"child_boundary": dict(boundary, outcome="raised", exception=identity)},
            "interrupted despite zero exit": {"child_boundary": dict(boundary, outcome="interrupted")},
            "missing checks": {"child_boundary": dict(boundary, checks=[])},
            "reversed checks": {"child_boundary": dict(boundary, checks=[installed, ordinary])},
            "failed preservation": {"child_boundary": dict(boundary, checks=[
                ordinary, dict(installed, error="installed_ltsep_changed", exception=identity)])},
            "cleanup exception": {"child_boundary": dict(boundary, cleanup_exception=identity)},
            "failed mirror": {"ordinary_checkout_preservation": {"passed": False}},
            "non-boolean mirror": {"installed_ltsep_preservation": {"passed": 1}},
            "conflicting summary": {"installed_ltsep_preservation": {
                "passed": True, "original_source_sha256": {"synthetic": w.sha(b"substituted")}}},
            "preflight-only": {"mode": "lineage-preflight-only"},
        }
        for name, change in cases.items():
            with self.subTest(case=name):
                contradictory = dict(status, **change)
                raw = w.encode(contradictory)
                status_path.write_bytes(raw)
                rejected = self.out()
                with self.assertRaisesRegex(w.Blocked, "^owner_child_boundary_conflict$"):
                    w.ingest_result(production, contradictory, native["environment"], rejected, raw)
                self.assertFalse(rejected.exists())
                with self.remote(), self.assertRaisesRegex(w.Blocked, "^owner_child_boundary_conflict$"):
                    w.retrieve(self.repo, retention, native["environment"], rejected)
                self.assertFalse(rejected.exists())
                for output in outputs:
                    members = w.archive_read(output)
                    members["native/result/owner-status.json"] = raw
                    result = w.decode(members["result.json"])
                    if "execution_receipt_sha256" in result["native_provenance"]:
                        result["native_provenance"]["execution_receipt_sha256"] = w.sha(raw)
                    members["result.json"] = w.encode(result)
                    forged = self.out()
                    w.archive_write(forged, members)
                    with self.assertRaisesRegex(w.Blocked, "^owner_child_boundary_conflict$"):
                        w.packet_read(forged)

    def test_original_supported_v1_native_packet_can_replay(self):
        native = self.native_fixture()
        members, _, source = w.packet_read(self.prepare(native["request"]))
        for name, _, _ in w.PRODUCTION_SUPPORT_FILES:
            del members["native/source/" + name]
        source["handoff_digest"] = w.handoff_digest(members, source)
        members["source.json"] = w.encode(source)
        legacy = self.out()
        w.archive_write(legacy, members)
        packet, output = self.out(), self.out()
        with self.remote():
            w.synchronize(self.repo, self.reviewed(legacy), packet)
        status = self.write_native(native)
        with self.assertRaisesRegex(w.Blocked, "legacy_production_requires_reviewed_source"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        w.ingest_result(packet, status, native["environment"], output, w.encode(status), root=self.repo)
        self.assertTrue(w.decode(w.packet_read(output)[0]["result.json"])["owner_success"])

    def test_diagnose_native_artifact_root_failure_without_delivered_companions(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        private = self.base / "private"
        private.mkdir()
        status_path = private / "returned-gate-status.json"
        evidence = {"status": ["PRIVATE", status_path.name]}
        env = {"PRIVATE": str(private)}
        for stage, reason, started, code, failure_stage in (
                ("candidate_materialization_verification", "materialization_source_or_schema_mismatch",
                 False, None, "candidate_materialization_verification"),
                ("launcher_write_preflight", "launcher_destination_invalid:main_simc_outputs:/private/path",
                 False, None, "launcher_write_preflight"),
                ("launcher_write_recheck", "launcher_destination_changed:log_directory",
                 False, None, "launcher_write_recheck"),
                ("launcher_write_recheck", "launcher_destination_changed:simc_model",
                 False, None, "launcher_write_recheck"),
                ("launcher_write_preflight", "launcher_destination_invalid:skim_merge:input_deletion_authority_unbound",
                 False, None, "launcher_write_preflight"),
                ("completion_markers", "analysis_failed", True, 17, "completion_markers"),
                ("verify_artifacts", "unclassified: /private/path", True, 0, None)):
            with self.subTest(stage=stage):
                status = self.native_diagnostic_record(native, stage, status="failed", failure_reason=reason,
                    analysis_started=started, analysis_completed=stage == "verify_artifacts",
                    collector_source_preflight_completed=started or stage.startswith("launcher_write_"),
                    analysis_returncode=code)
                raw = w.encode(status)
                status_path.write_bytes(raw)
                report = w.diagnose_result(env, evidence, packet=packet)
                self.assertEqual(report["classification"], "failed")
                self.assertEqual(report["attribution"], "matched_expected_source_and_attempt")
                self.assertEqual(report["last_recorded_stage"], stage)
                self.assertEqual(report["first_failed_stage"], failure_stage)
                if stage.startswith("launcher_write_"):
                    self.assertEqual(report["recorded_failure"]["role"], reason.split(":")[1])
                    self.assertEqual(report["first_failed_check"], reason.split(":")[0])
                    self.assertEqual(report["child"]["state"], "not_started")
                self.assertEqual(report["child"]["exit"], code)
                self.assertEqual(report["evidence"]["status"]["sha256"], w.sha(raw))
                self.assertNotIn("/private/path", json.dumps(report))
                self.assertEqual(status_path.read_bytes(), raw)
                self.assertEqual(report["admission"], "diagnostic_only")
                result_output = self.out()
                with self.assertRaisesRegex(w.Blocked, "owner_not_successful"):
                    w.ingest_result(packet, status, env, result_output, raw)
                self.assertFalse(result_output.exists())
        with self.assertRaisesRegex(w.Blocked, "result_not_collected"):
            w.record(packet, "evidence_review", {}, self.out())

    def native_diagnostic_record(self, native, stage, **overrides):
        original = native["status"]
        fields = ("schema_version", "source_commit", "expected_zip_path", "kinematic", "settings")
        return {**{field: original[field] for field in fields},
                **dict.fromkeys(w.NATIVE_SUCCESS_FLAGS, False),
                "stage": stage, "status": "running", "failure_reason": None, **overrides}

    def test_diagnose_native_child_checkpoint_cli_and_inconsistent_evidence(self):
        native = self.native_fixture()
        status_path = self.base / "status.json"
        environment_path = self.base / "environment.json"
        environment = {"PRIVATE": str(self.base)}
        environment_path.write_bytes(w.encode(environment))
        evidence = {"status": ("PRIVATE", status_path.name)}
        original = self.native_diagnostic_record(native, "ordinary_checkout_preservation",
            status="failed", failure_reason="analysis_failed", analysis_started=True,
            collector_source_preflight_completed=True, analysis_returncode=7)
        identity = {"kind": "value_error", "message_sha256": w.sha(b"fixture")}
        ordinary = {"role": "ordinary_checkout", "error": "ordinary_checkout_changed:porcelain",
                    "exception": identity}
        installed = {"role": "installed_ltsep", "error": "installed_ltsep_changed", "exception": identity}
        boundary = {"outcome": "exited", "checks": [ordinary, installed]}
        record = dict(original, child_boundary=boundary)
        status_path.write_bytes(w.encode(record))
        attempt = w.sha(record["expected_zip_path"].encode())
        with redirect_stdout(io.StringIO()) as out:
            self.assertEqual(w.main(["--root", str(self.repo), "diagnose", "--owner", w.NATIVE_OWNER,
                "--environment", str(environment_path), "--status", "PRIVATE", status_path.name,
                "--source-commit", record["source_commit"], "--attempt-sha256", attempt]), 0)
        report = json.loads(out.getvalue())
        self.assertEqual(report["classification"], "failed")
        self.assertEqual(report["attribution"], "matched_expected_source_and_attempt")
        self.assertEqual(report["first_failed_stage"], "analysis")
        self.assertEqual(report["last_recorded_stage"], "ordinary_checkout_preservation")
        self.assertEqual([row["role"] for row in report["preservation_errors"]],
                         ["ordinary_checkout", "installed_ltsep"])
        self.assertEqual(report["admission"], "diagnostic_only")

        for override in (
                {"analysis_returncode": True},
                {"analysis_returncode": None},
                {"analysis_returncode": 0},
                {"analysis_started": False},
                {"analysis_completed": True},
                {"collection_completed": True},
                {"stage": "analysis"},
                {"stage": "completion_markers"},
                {"stage": []},
                {"status": "success"},
                {"mode": "lineage-preflight-only"},
                {"failure_reason": ordinary["error"]},
                {"child_boundary": None},
                {"child_boundary": dict(boundary, exception=identity)},
                {"child_boundary": dict(boundary, outcome="raised", exception=identity)},
                {"child_boundary": dict(boundary, checks=[installed, ordinary])},
                {"child_boundary": dict(boundary, checks=[ordinary, ordinary])},
                {"child_boundary": dict(boundary, checks=[ordinary])},
                {"child_boundary": dict(boundary, checks=[ordinary, dict(installed, error="private/path")])},
                {"child_boundary": dict(boundary, checks=[ordinary, dict(installed, exception={"kind": []})])}):
            with self.subTest(override=override):
                status_path.write_bytes(w.encode(dict(record, **override)))
                report = w.diagnose_result(environment, evidence, owner=w.NATIVE_OWNER)
                self.assertEqual(report["classification"], "conflicting")
                self.assertEqual(report["attribution"], "unestablished")
                self.assertIsNone(report["first_failed_stage"])
                self.assertIsNone(report["child"]["exit"])
        # A v1 preservation failure with no checkpoint still cannot establish
        # a child exit or an earliest cause.
        legacy = dict(original, failure_reason=ordinary["error"])
        del legacy["analysis_returncode"]
        status_path.write_bytes(w.encode(legacy))
        report = w.diagnose_result(environment, evidence, owner=w.NATIVE_OWNER)
        self.assertEqual(report["classification"], "failed")
        self.assertIsNone(report["first_failed_stage"])
        self.assertIsNone(report["child"]["exit"])

        # Interrupted while the child was running, or just after the exit checkpoint.
        for stage in ("analysis", "ordinary_checkout_preservation"):
            running = dict(legacy, stage=stage, status="running", failure_reason=None)
            if stage != "analysis":
                running.update(analysis_returncode=7, child_boundary=dict(boundary, checks=[]))
            status_path.write_bytes(w.encode(running))
            report = w.diagnose_result(environment, evidence, owner=w.NATIVE_OWNER)
            self.assertEqual(report["classification"], "incomplete")
            self.assertIsNone(report["first_failed_stage"])
            self.assertEqual(report["child"]["exit"], running.get("analysis_returncode"))

    def test_diagnose_owner_timeline_conflicts_cannot_assert_first_failure(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        evidence = {"status": ("RETURNED", "status.json")}
        env = {"RETURNED": str(self.base)}
        status_path = self.base / "status.json"
        launched = {"analysis_started": True, "collector_source_preflight_completed": True}
        completed = {**launched, "analysis_completed": True, "analysis_returncode": 0}
        for stage, fields, issue in (
                ("preflight", {"status": "failed", "failure_reason": "analysis_failed"},
                 "owner_failure_stage_conflict"),
                ("analysis", {**launched, "analysis_returncode": 0}, "owner_child_stage_conflict"),
                ("analysis", {**launched, "failure_reason": "analysis_failed"}, "owner_outcome_conflict"),
                ("completion_markers", {**launched, "status": "failed", "failure_reason": "analysis_failed",
                                        "analysis_returncode": 0}, "owner_failure_exit_conflict"),
                ("completion_markers", {**completed, "status": "failed",
                                        "failure_reason": "full_analysis_completion_missing"},
                 "owner_failure_completion_conflict"),
                ("verify_artifacts", {**completed, "analysis_returncode": 22}, "owner_completion_exit_conflict"),
                ("companion_delivery", {**completed, "artifact_verification_completed": True,
                                        "collection_completed": True, "zip_verification_completed": False},
                 "owner_flag_stage_conflict:zip_verification_completed"),
                ("collection", {**completed, "artifact_verification_completed": True, "status": "failed",
                                "failure_reason": "collection_failed", "collection_completed": True},
                 "owner_failure_completion_conflict"),
                ("verify_zip", {**completed, "artifact_verification_completed": True,
                                "collection_completed": True, "zip_verification_completed": True},
                 "owner_flag_stage_conflict:zip_verification_completed")):
            with self.subTest(stage=stage, issue=issue):
                status_path.write_bytes(w.encode(self.native_diagnostic_record(native, stage, **fields)))
                report = w.diagnose_result(env, evidence, packet=packet)
                self.assertEqual(report["classification"], "conflicting")
                self.assertIn(issue, report["uncertainty"])
                self.assertEqual(report["last_recorded_stage"], stage)
                self.assertEqual(report["attribution"], "unestablished")
                self.assertIsNone(report["first_failed_stage"])
                self.assertIsNone(report["first_failed_check"])
        # A completed ZIP and failed final delivery are consistent.
        delivery = dict(native["status"], status="failed", stage="complete", analysis_returncode=0,
                        failure_reason="OSError: /private/late-copy")
        status_path.write_bytes(w.encode(delivery))
        report = w.diagnose_result(env, evidence, packet=packet)
        self.assertEqual(report["classification"], "failed")
        self.assertIsNone(report["first_failed_stage"])
        # The direct owner records a zero exit before entering science checks.
        direct = {"schema": w.DIRECT_STATUS_SCHEMA, "source_commit": self.head, "complete": False}
        for stage, code, reason in (("inputs", 3, "analysis_failed"),
                                    ("ordinary_launcher", 3, "ordinary_launcher_command_drift"),
                                    ("ordinary_launcher", 0, "analysis_failed"),
                                    ("science_checks", 3, "selected_consumer_identity_invalid"),
                                    ("collector", 0, "analysis_failed")):
            with self.subTest(direct_stage=stage, reason=reason):
                status_path.write_bytes(w.encode(dict(direct, stage=stage, child_returncode=code,
                                                       error="RuntimeError: " + reason)))
                report = w.diagnose_result(env, evidence, owner=w.DIRECT_OWNER)
                self.assertEqual(report["classification"], "conflicting")
                self.assertIsNone(report["first_failed_check"])
                self.assertIsNone(report["first_failed_stage"])

    def test_diagnose_success_requires_original_zip_and_companion_identities(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        status = self.write_native(native)
        path = self.base / "returned-gate-status.json"
        env = {"RETURNED": str(self.base)}
        files = {kind: ("RETURNED", "returned" + suffix) for kind, suffix in
                 (("status", "-gate-status.json"), ("bundle", ".zip"), ("log", ".log"),
                  ("run-summary", "-run-summary.json"))}
        for identity in (None, {}, {"sha256": status["zip_identity"]["sha256"]},
                         dict(status["zip_identity"], bytes=True),
                         dict(status["zip_identity"], sha256="invalid"),
                         dict(status["zip_identity"], sha256=int("1" * 64)),
                         dict(status["zip_identity"], path=None)):
            with self.subTest(identity=identity):
                path.write_bytes(w.encode(dict(status, zip_identity=identity)))
                report = w.diagnose_result(env, files, packet=packet)
                self.assertEqual(report["classification"], "incomplete")
                self.assertEqual(report["attribution"], "unestablished")
                self.assertEqual(report["attempt_binding"], "matched")
                self.assertIn("original_zip_identity_missing_or_invalid", report["uncertainty"])
        path.write_bytes(w.encode(dict(status, companion_evidence={})))
        report = w.diagnose_result(env, files, packet=packet)
        self.assertEqual(report["classification"], "incomplete")
        self.assertEqual(report["attribution"], "unestablished")
        path.write_bytes(w.encode(status))
        report = w.diagnose_result(env, files, owner=w.NATIVE_OWNER)
        self.assertEqual(report["classification"], "success_unattributed")
        with self.subTest("complete identity but missing delivered ZIP"):
            report = w.diagnose_result(env, {k: v for k, v in files.items() if k != "bundle"}, packet=packet)
            self.assertEqual(report["classification"], "transfer_incomplete")
            self.assertEqual(report["missing_roles"], ["bundle"])
    def test_diagnose_contradictory_native_success_flags(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        status = self.write_native(native)
        status_path = self.base / "returned-gate-status.json"
        environment = {"RETURNED": str(self.base)}
        files = {"status": ["RETURNED", status_path.name],
                 "bundle": ["RETURNED", "returned.zip"],
                 "log": ["RETURNED", "returned.log"],
                 "run-summary": ["RETURNED", "returned-run-summary.json"]}
        control = w.diagnose_result(environment, files, packet=packet)
        self.assertEqual(control["classification"], "success_reported")
        self.assertEqual(control["attribution"], "matched_expected_source_and_attempt")
        for flag in ("analysis_started", "analysis_completed", "artifact_verification_completed",
                     "collector_source_preflight_completed", "collection_completed",
                     "zip_verification_completed", "worktree_cleanup_completed"):
            for variant in ("false", "missing", "integer"):
                with self.subTest(flag=flag, variant=variant):
                    contradictory = dict(status)
                    if variant == "missing":
                        del contradictory[flag]
                    else:
                        contradictory[flag] = False if variant == "false" else 1
                    raw = w.encode(contradictory)
                    status_path.write_bytes(raw)
                    report = w.diagnose_result(environment, files, packet=packet)
                    self.assertEqual(report["classification"], "conflicting")
                    self.assertEqual(report["attribution"], "unestablished")
                    self.assertEqual(report["evidence"]["status"]["binding"], "unestablished")
                    self.assertEqual(report["source_binding"], "matched")
                    self.assertEqual(report["attempt_binding"], "matched")
                    self.assertIn("owner_gate_incomplete:" + flag, report["uncertainty"])
                    self.assertIsNone(report["first_failed_check"])
                    output = self.out()
                    with self.assertRaisesRegex(w.Blocked, "owner_gate_incomplete:" + flag):
                        w.ingest_result(packet, contradictory, native["environment"], output, raw)
                    self.assertFalse(output.exists())

    def test_diagnose_direct_exit_preservation_and_separate_transfer(self):
        status_path = self.base / "status.json"
        bundle = self.base / "partial.zip"
        bundle.write_bytes(b"partial")
        attempt = "/original/private/returned.zip"
        env = {"DIRECT": str(self.base)}
        files = {"status": ["DIRECT", status_path.name], "bundle": ["DIRECT", bundle.name]}
        expected = {"owner": w.DIRECT_OWNER, "source_commit": self.head,
                    "attempt_sha256": w.sha(attempt.encode()), "request_id": "direct-fixture"}
        status = {"schema": w.DIRECT_STATUS_SCHEMA, "source_commit": self.head, "complete": False,
                  "stage": "ordinary_launcher", "child_returncode": 9,
                  "error": "RuntimeError: analysis_failed",
                  "preservation_error": "ordinary_index_bytes_changed: /private/file",
                  "inadmissible_partial_zip": "/must/not/be/opened.zip"}
        for code, stage, error in ((9, "ordinary_launcher", "analysis_failed"),
                                  (0, "science_checks", "selected_consumer_identity_invalid")):
            with self.subTest(exit=code):
                status.update(child_returncode=code, stage=stage, error="RuntimeError: " + error)
                status_path.write_bytes(w.encode(status))
                report = w.diagnose_result(env, files, **expected)
                self.assertEqual(report["classification"], "failed")
                self.assertEqual(report["first_failed_check"], error)
                self.assertEqual(report["first_failed_stage"], stage)
                self.assertEqual(report["child"]["exit"], code)
                self.assertEqual(report["preservation_errors"][0]["check"], "ordinary_index_bytes_changed")
                self.assertEqual(report["source_binding"], "matched")
                self.assertEqual(report["attempt_binding"], "unavailable")
                self.assertEqual(report["attribution"], "unestablished")
                self.assertNotIn("/private/", json.dumps(report))
        status = {"schema": w.DIRECT_STATUS_SCHEMA, "source_commit": self.head, "complete": True,
                  "stage": "verified", "child_returncode": 0, "zip_path": attempt,
                  "zip_sha256": w.sha(bundle.read_bytes()), "zip_bytes": bundle.stat().st_size}
        status_path.write_bytes(w.encode(status))
        self.assertEqual(w.diagnose_result(env, files, **expected)["classification"], "unsupported")
        without_identity = {key: value for key, value in status.items() if key != "zip_bytes"}
        status_path.write_bytes(w.encode(without_identity))
        incomplete = w.diagnose_result(env, files, **expected)
        self.assertEqual(incomplete["classification"], "incomplete")
        self.assertEqual(incomplete["attribution"], "unestablished")
        self.assertIn("original_zip_identity_missing_or_invalid", incomplete["uncertainty"])
        self.assertEqual(incomplete["packet_adapter_issue"], "production_packet_adapter_missing")
        status_path.write_bytes(w.encode(status))
        missing = w.diagnose_result(env, {"bundle": files["bundle"]}, **expected)
        self.assertEqual(missing["classification"], "transfer_incomplete")
        self.assertEqual(missing["missing_roles"], ["status"])
        self.assertEqual(missing["packet_adapter_issue"], "production_packet_adapter_missing")
        packet = self.ready(self.native_fixture()["request"])
        with self.assertRaisesRegex(w.Blocked, "production_packet_adapter_missing"):
            w.ingest_result(packet, status, env, self.out())
        self.assertEqual(w.diagnose_result(env, files, packet=packet)["classification"], "conflicting")

    def test_diagnose_incomplete_wrong_attempt_and_preflight_records(self):
        native = self.native_fixture()
        packet = self.ready(native["request"])
        path = self.base / "diagnosis.json"
        files = {"status": ["PRIVATE", path.name]}
        env = {"PRIVATE": str(self.base)}
        path.write_bytes(b'{"stage":')
        self.assertEqual(w.diagnose_result(env, files, packet=packet)["classification"], "incomplete")
        for changes, classification in (
                ({"schema_version": "unknown/v2"}, "unsupported"),
                (self.native_diagnostic_record(native, "analysis", analysis_started=True,
                                               collector_source_preflight_completed=True), "incomplete"),
                ({"source_commit": "0" * 40}, "conflicting"),
                ({"expected_zip_path": "/unapproved/returned.zip"}, "conflicting"),
                ({"mode": "lineage-preflight-only", "expected_zip_path": None, "zip_identity": None,
                  "analysis_started": False, "analysis_completed": False,
                  "analysis_returncode": None}, "unsupported")):
            with self.subTest(changes=changes):
                original = native["status"] if changes.get("status") != "running" else {}
                path.write_bytes(w.encode(dict(original, **changes)))
                report = w.diagnose_result(env, files, packet=packet)
                self.assertEqual(report["classification"], classification)
                self.assertIsNone(report["first_failed_check"])
        path.write_bytes(b'{"schema_version":"truncated"}')
        terminal = self.base / "terminal.txt"
        terminal.write_bytes(b"Canonical-five gate failed: output_directory_missing: /private/path\n")
        environment_path = self.base / "environment.json"
        environment_path.write_bytes(w.encode(env))
        with redirect_stdout(io.StringIO()) as out:
            self.assertEqual(w.main(["--root", str(self.repo), "diagnose", "--owner", w.NATIVE_OWNER,
                                     "--environment", str(environment_path),
                                     "--terminal", "PRIVATE", terminal.name]), 0)
        report = json.loads(out.getvalue())
        self.assertEqual(report["classification"], "terminal_failure_unbound")
        self.assertEqual(report["terminal_error"]["check"], "output_directory_missing")
        self.assertIsNone(report["last_recorded_stage"])
        self.assertIsNone(report["observed_attempt_sha256"])
        self.assertEqual(report["child"]["state"], "unknown")
        self.assertNotIn("/private/path", out.getvalue())

    def test_diagnose_pre_child_terminal_is_separate_from_every_durable_status(self):
        environment = {"PRIVATE": str(self.base)}
        environment_path = self.base / "pre-child-environment.json"
        environment_path.write_bytes(w.encode(environment))
        terminal = self.base / "pre-child-terminal.txt"
        status = self.base / "pre-child-status.json"
        primary = "1" * 64
        storage = "2" * 64
        cleanup = "3" * 64
        message = (f"Canonical-five gate failed: production_execution_binding_mismatch:value_error:{primary}"
                   f"; stage=f6_3_lineage_preflight; cleanup=pre_child_cleanup_failed:os_error:{cleanup}"
                   f"; storage=owner_status_write_failed:os_error:{storage}; durable update unconfirmed\n")
        terminal.write_text(message, encoding="utf-8")
        native = self.native_fixture()
        running = self.native_diagnostic_record(native, "external_symlink_preflight", status="running",
            failure_reason=None, analysis_started=False, analysis_completed=False, analysis_returncode=None,
            collector_source_preflight_completed=True)
        original = self.native_diagnostic_record(native, "preflight", status="failed",
            failure_reason="output_directory_missing", analysis_started=False, analysis_completed=False,
            analysis_returncode=None, collector_source_preflight_completed=False)
        command = ["--root", str(self.repo), "diagnose", "--owner", w.NATIVE_OWNER,
                   "--environment", str(environment_path), "--terminal", "PRIVATE", terminal.name]
        for raw, extra, classification, last_stage, first_failure in (
            (None, [], "terminal_failure_unbound", None, None),
            (b'{"bad":', [], "terminal_failure_unbound", None, None),
            (w.encode(running), [], "incomplete", "external_symlink_preflight", None),
            (w.encode(running), ["--source-commit", "0" * 40], "conflicting", "external_symlink_preflight", None),
            (w.encode(original), [], "failed", "preflight", "output_directory_missing"),
        ):
            with self.subTest(classification=classification):
                flags = list(extra)
                if raw is not None:
                    status.write_bytes(raw)
                    flags.extend(("--status", "PRIVATE", status.name))
                with redirect_stdout(io.StringIO()) as out:
                    self.assertEqual(w.main(command + flags), 0)
                report = json.loads(out.getvalue())
                self.assertEqual(report["classification"], classification)
                self.assertEqual(report["terminal_attribution"], "unestablished")
                self.assertEqual(report["terminal_stage"], "f6_3_lineage_preflight")
                self.assertTrue(report["terminal_durable_update_unconfirmed"])
                self.assertEqual(report["terminal_error"], {"check": "production_execution_binding_mismatch",
                    "kind": "value_error", "message_sha256": primary})
                self.assertEqual(report["terminal_storage_error"]["message_sha256"], storage)
                self.assertEqual(report["terminal_cleanup_error"]["message_sha256"], cleanup)
                self.assertEqual(report["last_recorded_stage"], last_stage)
                self.assertEqual(report["first_failed_check"], first_failure)
                self.assertEqual(report["admission"], "diagnostic_only")
                if raw is not None:
                    self.assertEqual(status.read_bytes(), raw)

        for unrelated in (
            "Joint D owner failed: production_execution_binding_mismatch\n" + message.split("; storage=")[1],
            message.replace(storage, "/private/untrusted-storage"),
            message.replace("f6_3_lineage_preflight", "unrelated_stage"),
            message.replace("; durable update unconfirmed", ""),
            "Canonical-five gate failed: analysis_failed: child exit=7; durable update unconfirmed\n",
        ):
            with self.subTest(unrelated=unrelated):
                terminal.write_text(unrelated, encoding="utf-8")
                with redirect_stdout(io.StringIO()) as out:
                    self.assertEqual(w.main(command), 0)
                report = json.loads(out.getvalue())
                self.assertNotIn("terminal_storage_error", report)
                self.assertNotIn("terminal_stage", report)
                self.assertIsNone(report["first_failed_check"])
                self.assertNotIn("/private/untrusted-storage", out.getvalue())

    def test_diagnose_streams_large_log_and_rejects_collision_traversal_and_mutation(self):
        path = self.base / "original.log"
        chunk = b"x" * (1024 * 1024)
        expected = hashlib.sha256()
        with path.open("wb") as stream:
            for _ in range(33):
                stream.write(chunk)
                expected.update(chunk)
        env = {"PRIVATE": str(self.base)}
        evidence = {"log": ["PRIVATE", path.name]}
        report = w.diagnose_result(env, evidence, owner=w.NATIVE_OWNER)
        self.assertEqual(report["evidence"]["log"]["bytes"], 33 * len(chunk))
        self.assertEqual(report["evidence"]["log"]["sha256"], expected.hexdigest())
        with self.assertRaisesRegex(w.Blocked, "diagnostic_evidence_role_collision"):
            w.diagnose_result(env, {**evidence, "bundle": evidence["log"]}, owner=w.NATIVE_OWNER)
        with self.assertRaisesRegex(w.Blocked, "relative_path_invalid"):
            w.diagnose_result(env, {"log": ["PRIVATE", "../outside"]}, owner=w.NATIVE_OWNER)
        stream_digest = w.digest_stream
        def mutate(stream, destination=None):
            result = stream_digest(stream, destination)
            with path.open("ab") as changed:
                changed.write(b"mutated")
            return result
        with patch.object(w, "digest_stream", side_effect=mutate), \
                self.assertRaisesRegex(w.Blocked, "input_changed_during_collection"):
            w.diagnose_result(env, evidence, owner=w.NATIVE_OWNER)

    def diagnostic_archive_fixture(self):
        native = self.native_fixture(bound=True)
        packet = self.ready(native["request"], self.production_environment())
        members, _, source = w.packet_read(packet)
        publication = w.decode(members["publication.json"])
        status = self.native_diagnostic_record(native, "launcher_write_preflight",
            status="failed", failure_reason="launcher_destination_invalid:main_simc_outputs:resolved_target_mismatch",
            collector_source_preflight_completed=True,
            execution_binding=w.invocation_receipt(source, publication))
        custody = self.base / "original-custody"
        custody.mkdir()
        environment = dict(native["environment"], PRIVATE=str(custody))
        return native, packet, environment, custody, status

    def test_r2_cli_exact_private_return_and_offline_replay(self):
        _, packet, env, custody, status = self.diagnostic_archive_fixture()
        status_bytes = (json.dumps(status, indent=1) + "\r\n").encode()
        terminal_bytes = b"Canonical-five gate failed: wrong_branch: /private/user/path\r\n"
        originals = {"status": status_bytes, "terminal": terminal_bytes,
                     "bundle": b"partial transfer\0", "run-summary": b'{"partial":true}\r\n'}
        environment = custody / "environment.json"
        environment.write_bytes(w.encode(env))
        command = [sys.executable, "-B", str(MODULE), "diagnose", "--packet", str(packet),
                   "--environment", str(environment)]
        for kind, raw in originals.items():
            name = "private-" + kind
            (custody / name).write_bytes(raw)
            command.extend(("--" + kind, "PRIVATE", name))
        bundle = Path(env["BUNDLE_ROOT"])
        first, second = bundle / "first.zip", bundle / "second.zip"
        reports = []
        for output in (first, second):
            result = subprocess.run(command + ["--output", str(output)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            reports.append(json.loads(result.stdout))
        self.assertEqual(reports[0], reports[1])
        self.assertEqual(first.read_bytes(), second.read_bytes())
        refused = bundle / "refused.zip"
        rejected = subprocess.run(command + ["--output", str(refused), "--log", "PRIVATE", "missing"],
                                  capture_output=True, text=True)
        self.assertEqual(rejected.returncode, 2)
        self.assertEqual(json.loads(rejected.stderr)["first_failed_invariant"],
                         "file_missing_or_outside_role:diagnostic_log")
        self.assertEqual(rejected.stdout, "")
        self.assertFalse(refused.exists())
        report = reports[0]["diagnosis"]
        self.assertEqual(report["classification"], "failed")
        self.assertEqual(report["attribution"], "matched_expected_source_and_attempt")
        self.assertEqual(report["first_failed_stage"], "launcher_write_preflight")
        self.assertEqual(report["recorded_failure"]["role"], "main_simc_outputs")
        self.assertEqual(report["missing_roles"], [])
        self.assertEqual(report["terminal_attribution"], "unestablished")
        self.assertEqual(report["evidence"]["bundle"]["binding"], "unestablished")
        with zipfile.ZipFile(first) as archive:
            self.assertEqual(archive.namelist(), sorted(archive.namelist()))
            for kind, raw in originals.items():
                self.assertEqual(archive.read(w.DIAGNOSTIC_MEMBERS[kind]), raw)
                self.assertEqual((custody / ("private-" + kind)).read_bytes(), raw)
            for name in ("diagnostic.json", "report.json", "manifest.json"):
                raw = archive.read(name)
                for private in (b"owner_success", b"private-user", b"/private/user/path",
                                str(custody).encode(), b"private-status", b"expected_zip_path"):
                    self.assertNotIn(private, raw)
        moved = first.rename(self.base / "moved.zip")
        shutil.rmtree(custody)
        self.repo.rename(self.base / "unavailable-repo")
        with patch.object(w, "git", side_effect=AssertionError("offline replay used Git")), \
             patch("socket.socket", side_effect=AssertionError("offline replay used network")):
            replay = w.replay_diagnosis(moved, packet=packet)
        self.assertEqual(replay["diagnosis"], report)
        result = subprocess.run([sys.executable, "-B", str(MODULE), "--root", str(self.repo),
                                 "replay-diagnosis", "--archive", str(moved), "--packet", str(packet)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout), replay)
        self.assertEqual(replay["admission"], "diagnostic_only")
        for use in (lambda: w.packet_read(moved, diagnostic_only=True),
                    lambda: w.record(moved, "evidence_review", {}, self.out()),
                    lambda: w.synchronize(self.repo, moved, self.out()),
                    lambda: w.command(self.repo, moved),
                    lambda: w.ingest_result(moved, status, env, self.out()),
                    lambda: w.retrieve(self.repo, moved, environment, self.out())):
            with self.assertRaisesRegex(w.Blocked, "archive_manifest_schema"):
                use()

    def test_r2_preserves_failure_timeline_and_complete_success_uses_result(self):
        native, packet, env, custody, failure = self.diagnostic_archive_fixture()
        terminal = custody / "terminal.txt"
        terminal.write_bytes(
            (f"Canonical-five gate failed: production_execution_binding_mismatch:value_error:{'1' * 64}"
             f"; stage=f6_3_lineage_preflight; storage=owner_status_write_failed:os_error:{'2' * 64}"
             "; durable update unconfirmed\n").encode())
        files = {"terminal": ("PRIVATE", terminal.name)}
        status = custody / "status.txt"
        running = dict(failure, status="running", failure_reason=None)
        identity = {"kind": "value_error", "message_sha256": "3" * 64}
        e1 = dict(failure, stage="ordinary_checkout_preservation", analysis_started=True,
                  analysis_returncode=7, failure_reason="analysis_failed",
                  execution_binding=dict(failure["execution_binding"], child_environment_verified=True),
                  child_boundary={
                      "outcome": "exited", "checks": [
                          {"role": "ordinary_checkout", "error": "ordinary_checkout_changed:porcelain",
                           "exception": identity},
                          {"role": "installed_ltsep", "error": "installed_ltsep_changed", "exception": identity}]})
        interrupted = dict(e1, failure_reason="analysis_child_interrupted", child_boundary={
            "outcome": "interrupted", "checks": [{"role": "ordinary_checkout"}, {"role": "installed_ltsep"}],
            "exception": {"kind": "interruption", "message_sha256": "4" * 64}})
        del interrupted["analysis_returncode"]
        for raw, classification, stage, first, missing, attribution in (
            (None, "terminal_failure_unbound", None, None, ["status"], "unestablished"),
            (b'{"bad":', "terminal_failure_unbound", None, None, [], "unestablished"),
            (w.encode(running), "incomplete", "launcher_write_preflight", None, [],
             "matched_expected_source_and_attempt"),
            (w.encode(e1), "failed", "ordinary_checkout_preservation", "analysis", ["log"],
             "matched_expected_source_and_attempt"),
            (w.encode(interrupted), "failed", "ordinary_checkout_preservation", "analysis", ["log"],
             "matched_expected_source_and_attempt"),
            (w.encode(dict(e1, analysis_returncode=0)), "conflicting", "ordinary_checkout_preservation",
             None, ["log"], "unestablished"),
            (w.encode(dict(failure, expected_zip_path="/private/wrong.zip")), "conflicting",
             "launcher_write_preflight", None, [], "unestablished"),
        ):
            with self.subTest(classification=classification, stage=stage):
                named = dict(files)
                if raw is not None:
                    status.write_bytes(raw)
                    named["status"] = ("PRIVATE", status.name)
                output = Path(env["BUNDLE_ROOT"]) / self.out().name
                result = w.package_diagnosis(env, named, packet=packet, output=output)
                report = result["diagnosis"]
                self.assertEqual(w.replay_diagnosis(output, packet=packet)["diagnosis"], report)
                self.assertEqual(report["classification"], classification)
                self.assertEqual(report["last_recorded_stage"], stage)
                self.assertEqual(report["first_failed_stage"], first)
                self.assertEqual(report["missing_roles"], missing)
                self.assertEqual(report["attribution"], attribution)
                self.assertTrue(report["terminal_durable_update_unconfirmed"])
                self.assertEqual(report["terminal_attribution"], "unestablished")
                if raw == w.encode(e1):
                    self.assertEqual(report["child"]["exit"], 7)
                    self.assertEqual([item["role"] for item in report["preservation_errors"]],
                                     ["ordinary_checkout", "installed_ltsep"])
                if raw == w.encode(interrupted):
                    self.assertEqual(report["child"]["state"], "interrupted")
                    self.assertIsNone(report["child"]["exit"])
        with self.assertRaisesRegex(w.Blocked, "owner_not_successful"):
            w.ingest_result(packet, failure, env, self.out())
        members, _, source = w.packet_read(packet)
        native["status"]["execution_binding"] = w.invocation_receipt(
            source, w.decode(members["publication.json"]), child_verified=True)
        status_record = self.write_native(native, directory=custody)
        names = {"bundle": "returned.zip", "log": "returned.log",
                 "run-summary": "returned-run-summary.json", "status": "returned-gate-status.json"}
        success = {kind: ("PRIVATE", name) for kind, name in names.items()}
        output = Path(env["BUNDLE_ROOT"]) / "diagnostic.zip"
        incomplete = w.package_diagnosis(env, {"status": success["status"]}, packet=packet, output=output)
        self.assertEqual(incomplete["diagnosis"]["classification"], "transfer_incomplete")
        self.assertEqual(incomplete["diagnosis"]["missing_roles"], ["bundle", "log", "run-summary"])
        output.unlink()
        with self.assertRaisesRegex(w.Blocked, "diagnostic_complete_return_use_result"):
            w.package_diagnosis(env, success, packet=packet, output=output)
        self.assertFalse(output.exists())
        for name in names.values():
            shutil.copyfile(custody / name, Path(env["BUNDLE_ROOT"]) / name)
        w.ingest_result(packet, status_record, env, output, (custody / names["status"]).read_bytes())
        self.assertTrue(w.decode(w.packet_read(output)[0]["result.json"])["owner_success"])
        (custody / names["run-summary"]).write_bytes(b'{"forged":true}')
        partial = Path(env["BUNDLE_ROOT"]) / "conflict.zip"
        report = w.package_diagnosis(env, success, packet=packet, output=partial)["diagnosis"]
        self.assertEqual(report["classification"], "conflicting")
        self.assertEqual(report["evidence"]["run-summary"]["binding"], "conflict")
        self.assertEqual(w.replay_diagnosis(partial, packet=packet)["diagnosis"], report)
        forged = (custody / names["run-summary"]).read_bytes()
        status_record["companion_evidence"]["run_summary"].update(w.member_identity(forged))
        (custody / names["status"]).write_bytes(w.encode(status_record))
        report = w.package_diagnosis(env, success, packet=packet,
            output=Path(env["BUNDLE_ROOT"]) / "coherent-outer-hashes.zip")["diagnosis"]
        self.assertEqual(report["classification"], "conflicting")
        self.assertIn("original_success_claim_fails_native_validation", report["uncertainty"])

    def test_r2_bounded_large_original_and_closed_archive_validation(self):
        _, packet, env, custody, _ = self.diagnostic_archive_fixture()
        log = custody / "large.log"
        with log.open("wb") as stream:
            stream.write(b"private original log\r\n")
            stream.truncate(33 * 1024 * 1024 + 1)
        output = Path(env["BUNDLE_ROOT"]) / "diagnostic.zip"
        original_open, original_read = Path.open, zipfile.ZipExtFile.read
        original_name = w.DIAGNOSTIC_MEMBERS["log"]
        observations = set()

        @contextmanager
        def guarded_open(path, *args, **kwargs):
            with original_open(path, *args, **kwargs) as stream:
                if path == log:
                    read = stream.read
                    def bounded(count=-1):
                        self.assertTrue(0 < count <= 1024 * 1024)
                        observations.add("file")
                        return read(count)
                    stream.read = bounded
                yield stream

        def guarded_read(stream, count=-1):
            if stream.name == original_name:
                self.assertTrue(0 < count <= 1024 * 1024)
                observations.add("zip")
            return original_read(stream, count)

        with patch.object(Path, "open", guarded_open), patch.object(zipfile.ZipExtFile, "read", guarded_read):
            w.package_diagnosis(env, {"log": ("PRIVATE", log.name)}, packet=packet, output=output)
            replay = w.replay_diagnosis(output, packet=packet)
            with zipfile.ZipFile(output) as archive, archive.open(original_name) as member, log.open("rb") as raw:
                for chunk in iter(lambda: raw.read(1024 * 1024), b""):
                    self.assertEqual(member.read(len(chunk)), chunk)
                self.assertEqual(member.read(1), b"")
        self.assertEqual(observations, {"file", "zip"})
        self.assertEqual(replay["diagnosis"]["missing_roles"], ["status"])
        self.assertEqual(replay["diagnosis"]["evidence"]["log"]["bytes"], log.stat().st_size)
        terminal = custody / "terminal"
        terminal.write_bytes(b"Canonical-five gate failed: wrong_branch\n")
        small = Path(env["BUNDLE_ROOT"]) / "small.zip"
        w.package_diagnosis(env, {"terminal": ("PRIVATE", terminal.name)}, packet=packet, output=small)
        with zipfile.ZipFile(small) as archive:
            members = {name: archive.read(name) for name in archive.namelist()}
        manifest = w.decode(members["manifest.json"])
        terminal_name = w.DIAGNOSTIC_MEMBERS["terminal"]

        def forged(changes, *, rehash=False, duplicate=False):
            changed = dict(members, **changes)
            if rehash:
                changed["manifest.json"] = w.encode({"schema": w.DIAGNOSTIC_ARCHIVE_SCHEMA,
                    "files": {name: w.member_identity(raw) for name, raw in changed.items()
                              if name != "manifest.json"}})
            target = self.out()
            with zipfile.ZipFile(target, "w") as archive:
                for name, raw in sorted(changed.items()):
                    archive.writestr(name, raw)
                if duplicate:
                    with self.assertWarns(UserWarning):
                        archive.writestr(terminal_name, changed[terminal_name])
            return target

        for override, error, options in (
            ({terminal_name: b"z" * len(members[terminal_name])}, "archive_checksum_mismatch", {}),
            ({terminal_name: b"short"}, "archive_checksum_mismatch", {}),
            ({"report.json": w.encode({"classification": "success", "owner_success": True})},
             "diagnostic_archive_report_mismatch", {"rehash": True}),
            ({"result.json": w.encode({"owner_success": True})}, "diagnostic_archive_inventory_invalid",
             {"rehash": True}),
            ({"../escape": b"x"}, "relative_path_invalid", {"rehash": True}),
            ({}, "archive_duplicate_member", {"duplicate": True}),
        ):
            with self.subTest(error=error):
                with self.assertRaisesRegex(w.Blocked, error):
                    w.replay_diagnosis(forged(override, **options), packet=packet)
        self.assertEqual(manifest["schema"], w.DIAGNOSTIC_ARCHIVE_SCHEMA)
        other = self.out()
        other.write_bytes(packet.read_bytes())
        with zipfile.ZipFile(other, "a") as archive:
            archive.comment = b"different transport bytes"
        with self.assertRaisesRegex(w.Blocked, "diagnostic_reviewed_packet_mismatch"):
            w.replay_diagnosis(small, packet=other)
        with self.assertRaisesRegex(w.Blocked, "diagnostic_archive_requires_canonical_five_production"):
            w.replay_diagnosis(small, packet=self.prepare())
        with self.assertRaisesRegex(w.Blocked, "diagnostic_archive_inventory_invalid"):
            w.replay_diagnosis(packet, packet=packet)

    def test_r2_refusal_preserves_originals_and_does_not_publish(self):
        _, packet, env, custody, _ = self.diagnostic_archive_fixture()
        log = custody / "log"
        log.write_bytes(b"original")
        files = {"log": ("PRIVATE", log.name)}
        bundle = Path(env["BUNDLE_ROOT"])
        output = bundle / "diagnosis.zip"
        alias = custody / "hardlink"
        os.link(log, alias)
        with self.assertRaisesRegex(w.Blocked, "diagnostic_evidence_alias"):
            w.package_diagnosis(env, files, packet=packet, output=output)
        alias.unlink()
        if os.name != "nt":
            alias.symlink_to(log)
            with self.assertRaisesRegex(w.Blocked, "diagnostic_evidence_alias"):
                w.package_diagnosis(env, {"log": ("PRIVATE", alias.name)}, packet=packet, output=output)
            output_alias = bundle / "alias"
            output_alias.symlink_to(bundle, target_is_directory=True)
            with self.assertRaisesRegex(w.Blocked, "diagnostic_output_alias"):
                w.package_diagnosis(env, files, packet=packet, output=output_alias / output.name)
            output_alias.unlink()
        for named, error in (
                ({}, "diagnostic_evidence_required"),
                ({**files, "terminal": ("PRIVATE", "missing")}, "file_missing_or_outside_role:diagnostic_terminal"),
                ({"log": ("PRIVATE", "../escape")}, "relative_path_invalid"),
                ({"terminal": ("MISSING", "missing")}, "diagnostic_role_missing:terminal"),
                ({**files, "bundle": files["log"]}, "diagnostic_evidence_role_collision")):
            with self.subTest(error=error), self.assertRaisesRegex(w.Blocked, error):
                w.package_diagnosis(env, named, packet=packet, output=output)
            self.assertFalse(output.exists())
        original_open = Path.open
        def deny(path, *args, **kwargs):
            if path == log:
                raise PermissionError("private exception")
            return original_open(path, *args, **kwargs)
        with patch.object(Path, "open", deny), self.assertRaisesRegex(
                w.Blocked, "^diagnostic_evidence_unreadable:log$"):
            w.package_diagnosis(env, files, packet=packet, output=output)
        output.write_bytes(b"occupied")
        with self.assertRaisesRegex(w.Blocked, "output_exists"):
            w.package_diagnosis(env, files, packet=packet, output=output)
        self.assertEqual(output.read_bytes(), b"occupied")
        output.unlink()
        before = set(bundle.iterdir())
        original_digest = w.digest_stream
        def mutate(stream, destination=None):
            if destination is not None and Path(stream.name) == log:
                with log.open("ab") as changed:
                    changed.write(b" changed by test")
            return original_digest(stream, destination)
        with patch.object(w, "digest_stream", side_effect=mutate), self.assertRaisesRegex(
                w.Blocked, "input_changed_during_packaging|payload_changed_during_packaging"):
            w.package_diagnosis(env, files, packet=packet, output=output)
        self.assertEqual(log.read_bytes(), b"original changed by test")
        self.assertEqual(set(bundle.iterdir()), before)
        verify = w.diagnostic_archive_records
        def occupy(path, reviewed):
            result = verify(path, reviewed)
            output.write_bytes(b"another writer")
            return result
        with patch.object(w, "diagnostic_archive_records", side_effect=occupy), \
                self.assertRaisesRegex(w.Blocked, "output_exists"):
            w.package_diagnosis(env, files, packet=packet, output=output)
        self.assertEqual(output.read_bytes(), b"another writer")
        self.assertEqual(set(bundle.iterdir()), before | {output})

    def test_r2_private_environment_is_never_diagnostic_evidence(self):
        _, packet, env, custody, _ = self.diagnostic_archive_fixture()
        private = custody / "environment.json"
        raw = w.encode(env)
        private.write_bytes(raw)
        alias = custody / "private-environment-link"
        os.link(private, alias)
        copied = custody / "private-environment-copy"
        copied.write_bytes(raw)
        bundle = Path(env["BUNDLE_ROOT"])
        output = bundle / "refused.zip"
        cases = [(private, private, "log"), (private, alias, "status"),
                 (alias, private, "terminal"), (private, copied, "bundle")]
        symbolic = custody / "private-environment-symlink"
        try:
            symbolic.symlink_to(private)
        except OSError:
            if os.name != "nt":
                raise
        else:
            cases.append((private, symbolic, "run-summary"))
        for config, supplied, kind in cases:
            with self.subTest(config=config.name, evidence=supplied.name, role=kind):
                environment = w.environment_read(config)
                files = {kind: ("PRIVATE", supplied.name)}
                error = "diagnostic_private_environment:diagnostic_" + kind
                with self.assertRaisesRegex(w.Blocked, "^" + error + "$"):
                    w.package_diagnosis(environment, files, packet=packet, output=output)
                with self.assertRaisesRegex(w.Blocked, "^" + error + "$"):
                    w.diagnose_result(environment, files, packet=packet)
                command = [sys.executable, "-B", str(MODULE), "diagnose", "--packet", str(packet),
                           "--environment", str(config), "--" + kind, "PRIVATE", supplied.name]
                run = subprocess.run(command + ["--output", str(output)], capture_output=True, text=True)
                self.assertEqual(run.returncode, 2)
                self.assertEqual(json.loads(run.stderr)["first_failed_invariant"], error)
                self.assertNotIn(str(custody), run.stderr)
                self.assertEqual(run.stdout, "")
                self.assertFalse(output.exists())
                self.assertEqual(supplied.read_bytes(), raw)
        terminal = custody / "actual-terminal.txt"
        terminal.write_bytes(b"Canonical-five gate failed: wrong_branch\n")
        before = set(bundle.iterdir())
        with self.assertRaisesRegex(w.Blocked, "diagnostic_private_environment:diagnostic_log"):
            w.package_diagnosis(w.environment_read(private),
                {"terminal": ("PRIVATE", terminal.name), "log": ("PRIVATE", private.name)},
                packet=packet, output=output)
        self.assertEqual(set(bundle.iterdir()), before)
        self.assertEqual(private.read_bytes(), raw)
        environment = w.environment_read(private)
        replacement = custody / "new-environment.json"
        replacement_raw = w.encode({**env, "ALTERNATE": str(bundle)})
        replacement.write_bytes(replacement_raw)
        replacement.replace(private)
        with self.assertRaisesRegex(w.Blocked, "diagnostic_private_environment:diagnostic_log"):
            w.package_diagnosis(environment, {"log": ("PRIVATE", private.name)}, packet=packet, output=output)
        self.assertEqual(private.read_bytes(), replacement_raw)
        self.assertEqual(set(bundle.iterdir()), before)

    def test_r2_diagnostic_metadata_boundaries_preserve_attribution(self):
        _, packet, env, custody, failure = self.diagnostic_archive_fixture()
        status, terminal = custody / "status", custody / "terminal"
        bundle = Path(env["BUNDLE_ROOT"])
        expected = w.encode(failure)
        terminal_line = b"Canonical-five gate failed: wrong_branch\r\n"
        metadata_limit = w.DIAGNOSTIC_METADATA_LIMIT
        kinds = {"status": status, "terminal": terminal}
        files = {kind: ("PRIVATE", path.name) for kind, path in kinds.items()}
        observations = set()
        original_open, original_read = Path.open, zipfile.ZipExtFile.read

        @contextmanager
        def guarded_open(path, *args, **kwargs):
            with original_open(path, *args, **kwargs) as stream:
                if path in kinds.values() and args == ("rb",):
                    read = stream.read
                    def bounded(count=-1):
                        self.assertTrue(0 < count <= 1024 * 1024)
                        observations.add(path.name)
                        return read(count)
                    stream.read = bounded
                yield stream

        def guarded_read(stream, count=-1):
            if stream.name in {w.DIAGNOSTIC_MEMBERS[kind] for kind in files}:
                self.assertTrue(0 < count <= 1024 * 1024)
                observations.add(stream.name)
            return original_read(stream, count)

        for size in (1024 * 1024 - 1, 1024 * 1024, 1024 * 1024 + 1, metadata_limit):
            with self.subTest(size=size):
                status.write_bytes(b" " * (size - len(expected)) + expected)
                terminal.write_bytes(b"x" * (size - len(terminal_line) - 1) + b"\n" + terminal_line)
                output = bundle / f"boundary-{size}.zip"
                with patch.object(Path, "open", guarded_open), patch.object(zipfile.ZipExtFile, "read", guarded_read):
                    before = w.diagnose_result(env, files, packet=packet)
                    report = w.package_diagnosis(env, files, packet=packet, output=output)["diagnosis"]
                    replay = w.replay_diagnosis(output, packet=packet)["diagnosis"]
                self.assertEqual(replay, report)
                for row in (before, report, replay):
                    self.assertEqual(row["classification"], "failed")
                    self.assertEqual(row["attribution"], "matched_expected_source_and_attempt")
                    self.assertEqual(row["first_failed_check"], "launcher_destination_invalid")
                    self.assertEqual(row["recorded_failure"]["role"], "main_simc_outputs")
                    self.assertEqual(row["terminal_error"]["check"], "wrong_branch")
                    self.assertEqual(row["missing_roles"], [])
                with zipfile.ZipFile(output) as archive:
                    for kind, path in kinds.items():
                        self.assertEqual(archive.read(w.DIAGNOSTIC_MEMBERS[kind]), path.read_bytes())
        self.assertEqual(observations, {"status", "terminal", "original/status", "original/terminal"})
        for kind in w.DIAGNOSTIC_METADATA_KINDS:
            oversized = custody / "oversized"
            with oversized.open("wb") as stream:
                stream.truncate(metadata_limit + 1)
            output = bundle / "oversized.zip"
            with self.subTest(kind=kind), self.assertRaisesRegex(w.Blocked, "diagnostic_metadata_too_large"):
                w.package_diagnosis(env, {kind: ("PRIVATE", oversized.name)}, packet=packet, output=output)
            self.assertFalse(output.exists())
        # The replay reader independently rejects over-limit evidence in a rehashed ZIP.
        with zipfile.ZipFile(bundle / f"boundary-{metadata_limit}.zip") as archive:
            members = {name: archive.read(name) for name in archive.namelist()}
        manifest = w.decode(members["manifest.json"])
        members["original/status"] += b" "
        manifest["files"]["original/status"] = w.member_identity(members["original/status"])
        members["manifest.json"] = w.encode(manifest)
        with zipfile.ZipFile(output, "x", zipfile.ZIP_DEFLATED) as archive:
            for name, raw in members.items():
                archive.writestr(name, raw)
        with self.assertRaisesRegex(w.Blocked, "diagnostic_metadata_too_large"):
            w.replay_diagnosis(output, packet=packet)

    def test_r2_large_complete_success_routes_through_result(self):
        native, packet, env, custody, _ = self.diagnostic_archive_fixture()
        members, _, source = w.packet_read(packet)
        native["status"]["execution_binding"] = w.invocation_receipt(
            source, w.decode(members["publication.json"]), child_verified=True)
        bundle = Path(env["BUNDLE_ROOT"])
        status = self.write_native(native, directory=bundle)
        names = {"status": "returned-gate-status.json", "log": "returned.log",
                 "run-summary": "returned-run-summary.json", "bundle": "returned.zip"}
        files = {kind: ("BUNDLE_ROOT", name) for kind, name in names.items()}
        environment = custody / "environment.json"
        environment.write_bytes(w.encode(env))
        command = [sys.executable, "-B", str(MODULE), "diagnose", "--packet", str(packet),
                   "--environment", str(environment)]
        for kind, (role, name) in files.items():
            command.extend(("--" + kind, role, name))
        for size in (1024 * 1024 + 1, w.DIAGNOSTIC_METADATA_LIMIT):
            with self.subTest(size=size):
                encoded = w.encode(status)
                raw = b" " * (size - len(encoded)) + encoded
                status_path = bundle / names["status"]
                status_path.write_bytes(raw)
                rejected = bundle / "refused.zip"
                run = subprocess.run(command + ["--output", str(rejected)], capture_output=True, text=True)
                self.assertEqual(run.returncode, 2)
                self.assertEqual(json.loads(run.stderr)["first_failed_invariant"],
                                 "diagnostic_complete_return_use_result")
                self.assertFalse(rejected.exists())
                admitted = bundle / f"result-{size}.zip"
                w.ingest_result(packet, status, env, admitted, raw)
                result, _, _ = w.packet_read(admitted)
                self.assertTrue(w.decode(result["result.json"])["owner_success"])
                self.assertEqual(result["native/result/owner-status.json"], raw)
                self.assertEqual(status_path.read_bytes(), raw)

    def test_diagnose_rejects_alias_escape(self):
        private = self.base / "private"
        private.mkdir()
        outside = self.base / "outside.log"
        outside.write_bytes(b"outside role")
        try:
            (private / "alias.log").symlink_to(outside)
        except OSError:
            self.skipTest("OS does not permit fixture symlinks")
        with self.assertRaisesRegex(w.Blocked, "file_missing_or_outside_role"):
            w.diagnose_result({"PRIVATE": str(private)}, {"log": ["PRIVATE", "alias.log"]},
                              owner=w.NATIVE_OWNER)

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
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, reason):
                    if change == "configuration":
                        packet = self.ready(req)
                        w.ingest_result(packet, status, native["environment"], output, w.encode(status))
                    else:
                        w.prepare(self.repo, req, output)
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
        with patch.object(w, "collect_files", side_effect=AssertionError("prepare or sync read custody")), \
             patch.object(w, "read_native_evidence", side_effect=AssertionError("prepare or sync read companions")):
            packet = self.ready(req)
        self.assert_retrieval_renders_without_custody(packet, req["id"])
        custody = self.base / "separate native custody"
        custody.mkdir()
        originals = {}
        for suffix in (".zip", ".log", "-run-summary.json", "-gate-status.json"):
            name = "returned" + suffix
            originals[name] = (self.base / name).read_bytes()
            (custody / name).write_bytes(originals[name])
        environment = dict(native["environment"], BUNDLE_ROOT=str(custody))
        output = custody / "retrieved.zip"
        with self.remote():
            w.retrieve(self.repo, packet, environment, output)
        self.verify_retrieved_packet(output)
        members, _, _ = w.packet_read(output)
        with members["payload/BUNDLE_ROOT/returned.zip"].open() as stream:
            self.assertEqual(stream.read(), originals["returned.zip"])
        for member, original in (("owner-status.json", "returned-gate-status.json"),
                                 ("run-summary.json", "returned-run-summary.json"),
                                 ("analysis.log", "returned.log")):
            raw = members["native/result/" + member]
            self.assertEqual(w.member_identity(raw), w.member_identity(originals[original]))
        result = w.decode(members["result.json"])
        self.assertEqual(result["collector_commit"], self.head)
        self.assertEqual(result["native_provenance"]["producer_commit"], producer)
        self.assertNotEqual(producer, self.head)
        self.assertEqual(result["inputs"][0]["historical_sha256"], status["zip_identity"]["sha256"])
        self.assertEqual(result["scientific_acceptance"], "NOT VERIFIED")
        companion = custody / "returned.log"
        companion.unlink()
        with self.remote():
            rejected = custody / "rejected.zip"
            with self.assertRaisesRegex(w.Blocked, "file_missing_or_outside_role:returned.log"):
                w.retrieve(self.repo, packet, environment, rejected)
            self.assertFalse(rejected.exists())
            companion.write_bytes(originals["returned.log"] + b"changed")
            with self.assertRaisesRegex(w.Blocked, "native_identity_mismatch:companion_log"):
                w.retrieve(self.repo, packet, environment, rejected)
            self.assertFalse(rejected.exists())
        self.write(w.NATIVE_OWNER, (self.repo / w.NATIVE_OWNER).read_text() + "\n# changed owner fixture\n")
        with self.assertRaisesRegex(w.Blocked, "native_original_owner_source_incompatible"):
            self.prepare(req)

    def test_h2_exact_native_retrieval_retains_bound_status_and_rejects_downgrade(self):
        native = self.native_fixture(bound=True)
        production = self.ready(native["request"], self.production_environment())
        members, _, source = w.packet_read(production)
        native["status"]["execution_binding"] = w.invocation_receipt(
            source, w.decode(members["publication.json"]), child_verified=True)
        status = self.write_native(native)
        status_path = self.base / "returned-gate-status.json"
        original = (json.dumps(status, indent=2) + "\n").encode()
        status_path.write_bytes(original)
        ingested = self.out()
        w.ingest_result(production, status, native["environment"], ingested, original)
        self.assertEqual(w.packet_read(ingested)[0]["native/result/owner-status.json"], original)
        request = copy.deepcopy(native["request"])
        del request["production"]
        request.update(operation="retrieval", expected_outputs=[], retrieval_evidence={
            "configuration_sha256": native["request"]["production"]["native"]["configuration_sha256"]},
            inputs=[{"role": "BUNDLE_ROOT", "path": "returned.zip", "sha256": None, "producer": self.head,
                     "cohort": w.sha(w.encode(status["zip_identity"]))}])
        packet = self.ready(request)
        with self.remote():
            with self.subTest(case="original bytes"):
                rendered = w.command(self.repo, packet, native["environment"])
                private = self.base / "native environment.json"
                private.write_bytes(w.encode(native["environment"]))
                other_request = copy.deepcopy(request)
                other_request["inputs"][0]["sha256"] = status["zip_identity"]["sha256"]
                other_packet = self.ready(other_request)
                self.assert_bound_cli_blocked(self.rendered_retrieval_args(rendered, other_packet, private),
                                              "retrieval_invocation_packet_mismatch")
                relocated = self.base / "relocated native packet.zip"
                relocated.write_bytes(packet.read_bytes())
                args = self.rendered_retrieval_args(rendered, relocated, private)
                with redirect_stdout(io.StringIO()):
                    self.assertEqual(w.main(args), 0)
                output = Path(args[args.index("--output") + 1])
                self.verify_retrieved_packet(output)
                with zipfile.ZipFile(output) as archive:
                    self.assertEqual(archive.read("payload/BUNDLE_ROOT/returned.zip"),
                                     (Path(native["environment"]["BUNDLE_ROOT"]) / "returned.zip").read_bytes())
                retrieved, _, _ = w.packet_read(output)
                self.assertEqual(retrieved["native/result/owner-status.json"], original)
                result = w.decode(retrieved["result.json"])
                self.assertEqual(result["native_provenance"]["execution_receipt_sha256"], w.sha(original))
                self.assertEqual(result["native_provenance"]["execution_binding_status"],
                                 "RECORDED / PRODUCTION APPROVAL NOT REVERIFIED")
                self.assertEqual(result["scientific_acceptance"], "NOT VERIFIED")
                reserialized = self.out()
                w.archive_write(reserialized, dict(retrieved, **{
                    "native/result/owner-status.json": w.encode(status)}))
                with self.assertRaisesRegex(w.Blocked, "native_result_claims_mismatch"):
                    w.packet_read(reserialized)
                del result["native_provenance"]["execution_receipt_sha256"]
                stripped = dict(status)
                del stripped["execution_binding"]
                retrieved["native/result/owner-status.json"] = w.encode(stripped)
                retrieved["result.json"] = w.encode(result)
                forged = self.out()
                w.archive_write(forged, retrieved)
                with self.assertRaisesRegex(w.Blocked, "owner_execution_binding_missing"):
                    w.packet_read(forged)
                output.unlink()
                other_rendered = w.command(self.repo, other_packet)
                with redirect_stdout(io.StringIO()):
                    self.assertEqual(w.main(self.rendered_retrieval_args(other_rendered, other_packet, private)), 0)
                self.verify_retrieved_packet(output)
                with zipfile.ZipFile(output) as archive:
                    self.assertEqual(archive.read("native/result/owner-status.json"), original)
            stripped = dict(status)
            del stripped["execution_binding"]
            status_path.write_bytes(w.encode(stripped))
            with self.subTest(case="stripped binding"), self.assertRaisesRegex(w.Blocked, "owner_execution_binding_missing"):
                w.retrieve(self.repo, packet, native["environment"], self.out())
            for change, reason in (({"commit": "0" * 40}, "owner_execution_binding_mismatch"),
                                   ({"execution_digest": "bad"}, "owner_execution_binding_mismatch"),
                                   ({"child_environment_verified": False}, "owner_child_execution_binding_missing")):
                with self.subTest(change=change):
                    binding = dict(status["execution_binding"], **change)
                    status_path.write_bytes(w.encode(dict(status, execution_binding=binding)))
                    rejected = self.out()
                    with self.assertRaisesRegex(w.Blocked, reason):
                        w.retrieve(self.repo, packet, native["environment"], rejected)
                    self.assertFalse(rejected.exists())

    def native_log_round_trip(self, sizes):
        native = self.native_fixture(bound=True)
        packet = self.ready(native["request"], self.production_environment())
        members, _, source = w.packet_read(packet)
        native["status"]["execution_binding"] = w.invocation_receipt(
            source, w.decode(members["publication.json"]), child_verified=True)
        status = self.write_native(native)
        private = self.base / "environment.json"
        private.write_bytes(w.encode(native["environment"]))
        status_path = self.base / "returned-gate-status.json"
        log_path = self.base / "returned.log"
        member = w.NATIVE_LOG_MEMBER
        open_path, read_member, read_zip_stream = (
            Path.open, zipfile.ZipFile.read, zipfile.ZipExtFile.read)
        observed = {"file": 0, "archive": 0}

        def check_size(kind, size):
            self.assertGreater(size, 0, "unbounded native log read")
            self.assertLessEqual(size, 1024 * 1024)
            observed[kind] = max(size, observed[kind])

        @contextmanager
        def bounded_path(path, *args, **kwargs):
            with open_path(path, *args, **kwargs) as stream:
                if path == log_path and args == ("rb",):
                    read = stream.read

                    def bounded(size=-1):
                        check_size("file", size)
                        return read(size)

                    stream.read = bounded
                yield stream

        def no_whole_member(archive, name, *args, **kwargs):
            self.assertNotEqual(getattr(name, "filename", name), member)
            return read_member(archive, name, *args, **kwargs)

        def bounded_zip_stream(stream, size=-1):
            if stream.name == member:
                check_size("archive", size)
            return read_zip_stream(stream, size)

        checks = []
        for size in sizes:
            with self.subTest(size=size):
                # Generate the completed log separately from the small native ZIP.
                markers = b"Low Epsilon Completed!\nHigh Epsilon Completed!\n"
                with log_path.open("wb") as stream:
                    stream.write(markers)
                    stream.truncate(size)
                with log_path.open("rb") as stream:
                    digest, count = w.digest_stream(stream)
                expected = {"sha256": digest, "bytes": size}
                self.assertEqual(count, size)
                native["summary"]["log_sha256"] = digest
                native["status"]["companion_evidence"]["log"].update(expected)
                self.refresh_native_inventory(native)
                status = self.write_native(native)
                with log_path.open("wb") as stream:
                    stream.write(markers)
                    stream.truncate(size)
                raw_status = (json.dumps(status, indent=2) + "\n").encode()
                status_path.write_bytes(raw_status)
                request = copy.deepcopy(native["request"])
                del request["production"]
                request.update(operation="retrieval", expected_outputs=[], retrieval_evidence={
                    "configuration_sha256": native["request"]["production"]["native"]["configuration_sha256"]},
                    inputs=[{"role": "BUNDLE_ROOT", "path": "returned.zip", "sha256": None,
                             "producer": self.head, "cohort": w.sha(w.encode(status["zip_identity"]))}])
                retrieval = self.ready(request)
                ingested, retrieved = self.out(), self.out()
                with patch.object(Path, "open", bounded_path), \
                     patch.object(zipfile.ZipFile, "read", no_whole_member), \
                     patch.object(zipfile.ZipExtFile, "read", bounded_zip_stream), \
                     self.remote(), redirect_stdout(io.StringIO()):
                    self.assertEqual(w.main(["--root", str(self.repo), "result", "--packet", str(packet),
                        "--owner-status", str(status_path), "--environment", str(private),
                        "--output", str(ingested)]), 0)
                    self.assertEqual(w.main(["--root", str(self.repo), "retrieve-bound",
                        "--packet", str(retrieval), "--packet-sha256", w.packet_transport_digest(retrieval),
                        "--environment", str(private), "--output", str(retrieved)]), 0)
                    for returned in (ingested, retrieved):
                        self.assertEqual(w.main(["verify", "--packet", str(returned)]), 0)
                        reviewed = self.out()
                        w.record(returned, "evidence_review", self.receipt(returned, "evidence_review"), reviewed)
                        for path in (returned, reviewed):
                            replay, _, _ = w.packet_read(path)
                            self.assertTrue(w.decode(replay["result.json"])["owner_success"])
                            self.assertEqual(replay["native/result/owner-status.json"], raw_status)
                            self.assertEqual(w.member_identity(replay[member]), expected)
                checks.append(expected)
                self.assertEqual(status_path.read_bytes(), raw_status)
        self.assertEqual(observed, {"file": 1024 * 1024, "archive": 1024 * 1024})
        return {"identities": checks, "maximum_read_request": observed}

    def test_r1_native_log_ingest_retrieve_verify_and_review(self):
        self.native_log_round_trip((128, 32 * 1024 * 1024, 32 * 1024 * 1024 + 1))

    def test_r1_only_exact_native_log_streams(self):
        log = self.base / "large"
        with log.open("wb") as stream:
            stream.truncate(32 * 1024 * 1024 + 1)
        payload = w.stable_payload(self.base, log.name)
        for name in ("native/result/analysis.log.bak", "native/result/analysis.log/extra",
                     "native/result/owner-status.json", "native/result/run-summary.json",
                     "evidence/evidence_review/analysis.log", "native/source/analysis.log"):
            with self.subTest(name=name):
                output = self.out()
                with self.assertRaisesRegex(w.Blocked, "metadata_member_too_large"):
                    w.archive_write(output, {name: payload})
                self.assertFalse(output.exists())
        packet = self.prepare()
        members, _, _ = w.packet_read(packet)
        output = self.out()
        w.archive_write(output, {**members, w.NATIVE_LOG_MEMBER: payload})
        with self.assertRaisesRegex(w.Blocked, "packet_member_set_mismatch"):
            w.packet_read(output)
        self.assertFalse(list(self.base.glob(".kaonlt-workflow-*")))

    def test_r1_native_log_failure_never_publishes(self):
        native = self.native_fixture(bound=True)
        packet = self.ready(native["request"], self.production_environment())
        members, _, source = w.packet_read(packet)
        native["status"]["execution_binding"] = w.invocation_receipt(
            source, w.decode(members["publication.json"]), child_verified=True)
        log = self.base / "returned.log"
        original_open, pack, digest_stream = Path.open, w.archive_write, w.digest_stream
        for case, reason in (("length", "native_identity_mismatch:companion_log"),
                             ("digest", "native_identity_mismatch:companion_log"),
                             ("summary", "native_summary_log_mismatch"),
                             ("status", "native_delivered_status_conflict"),
                             ("replacement", "input_changed_before_packaging"),
                             ("mutation", "input_changed_during_packaging"),
                             ("permission", "denied log"),
                             ("occupied", "output_exists")):
            with self.subTest(case=case), ExitStack() as stack:
                fixture = copy.deepcopy(native)
                output = self.out()
                if case == "length":
                    fixture["status"]["companion_evidence"]["log"]["bytes"] += 1
                elif case == "digest":
                    fixture["status"]["companion_evidence"]["log"]["sha256"] = "0" * 64
                elif case == "summary":
                    fixture["summary"]["log_sha256"] = "0" * 64
                    self.refresh_native_inventory(fixture)
                status = self.write_native(fixture)
                bundle_digest = w.sha((self.base / "returned.zip").read_bytes())
                if case == "status":
                    original = w.encode(status)
                    (self.base / "returned-gate-status.json").write_bytes(b" " + original)
                if case == "occupied":
                    output.write_bytes(b"existing output")

                def replace(destination, selected):
                    replacement = self.base / "replacement.log"
                    replacement.write_bytes(fixture["log"])
                    replacement.replace(log)
                    return pack(destination, selected)

                def mutate(stream, destination=None):
                    value = digest_stream(stream, destination)
                    if destination is not None and stream.name == str(log):
                        with original_open(log, "ab") as changed:
                            changed.write(b"changed during copy")
                    return value

                def denied(path, *args, **kwargs):
                    if path == log:
                        raise PermissionError("denied log")
                    return original_open(path, *args, **kwargs)

                if case == "replacement":
                    stack.enter_context(patch.object(w, "archive_write", replace))
                if case == "mutation":
                    stack.enter_context(patch.object(w, "digest_stream", mutate))
                if case == "permission":
                    stack.enter_context(patch.object(Path, "open", denied))
                with self.assertRaisesRegex(PermissionError if case == "permission" else w.Blocked, reason):
                    w.ingest_result(packet, status, fixture["environment"], output, w.encode(status))
                self.assertFalse(list(self.base.glob(".kaonlt-workflow-*")))
                if case == "occupied":
                    self.assertEqual(output.read_bytes(), b"existing output")
                else:
                    self.assertFalse(output.exists())
                self.assertEqual(w.sha((self.base / "returned.zip").read_bytes()), bundle_digest)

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
        output = self.out()
        with self.assertRaisesRegex(w.Blocked, "native_identity_missing:e8_2_owner_status.zip_identity"):
            w.prepare(self.repo, req, output)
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
            if destination is not None and stream.name == str(self.base / "returned.zip"):
                with (self.base / "returned.zip").open("ab") as file:
                    file.write(b"mutation during payload copy")
            return result
        output = self.out()
        with patch.object(w, "digest_stream", side_effect=changed), self.assertRaisesRegex(
                w.Blocked, "input_changed_during_packaging|input_replaced_during_packaging"):
            w.ingest_result(packet, status, native["environment"], output, w.encode(status))
        self.assertFalse(output.exists())

    def original_attempt(self, native, path, *, original_log="/farm/ARTIFACT_ROOT/returned.log"):
        native["original_path"] = path
        native["status"]["expected_zip_path"] = path
        native["status"]["analysis_log_path"] = original_log
        native["status"]["delivered_gate_status_path"] = path[:-4] + "-gate-status.json"
        native["status"]["companion_evidence"]["log"]["path"] = path[:-4] + ".log"
        native["status"]["companion_evidence"]["run_summary"]["path"] = path[:-4] + "-run-summary.json"
        native["summary"]["zip_identity"] = {"path": path,
            "success_receipt": original_log[:-4] + "-gate-status.json"}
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
        members, _, source = w.packet_read(self.prepare())
        request = self.production()
        members["request.json"] = w.encode(request)
        source["handoff_digest"] = w.handoff_digest(members, source)
        members["source.json"] = w.encode(source)
        legacy = self.out()
        w.archive_write(legacy, members)
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported"):
            w.record(legacy, "work_review", {}, self.out())
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported"):
            w.synchronize(self.repo, legacy, self.out())
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported"):
            w.command(self.repo, legacy)
        with self.assertRaisesRegex(w.Blocked, "native_owner_unsupported"):
            w.ingest_result(legacy, {}, {}, self.out())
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
