"""Synthetic isolated-runtime gate checks: no farm, ROOT or real launcher."""
from contextlib import contextmanager, ExitStack, redirect_stdout, redirect_stderr
from copy import deepcopy
import hashlib
import io
import json
import os
import stat
from pathlib import Path
import subprocess
import shutil
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch, Mock
import zipfile

from testing import run_e8_4_fix5_canonical_five_plot_gate as owner
from tools import kaonlt_workflow as workflow

ROOT = Path(__file__).resolve().parents[1]
SHA = "a" * 40


def pages(phi="Left", epsilon="lowe"):
    # Keep the real renderer fixture for product tests without making its
    # scientific dependencies a collection-time requirement for all tests.
    from testing.test_run_e8_4_fix5_left_lowe_plot_gate import pages as accepted_pages
    payload = accepted_pages()
    payload["setting"].update(phi_setting=phi, epsilon_filename_token=epsilon,
                              epsilon_setting={"lowe": "low", "highe": "high"}[epsilon])
    payload["pdf_basename"] = owner.pdf_name(phi, epsilon)
    return payload


def launcher_fixture_pages(phi, epsilon):
    """Minimal manifest for the writer-safety fixture, without renderer imports."""
    manifest = [{"page_id": page_id, "scope": scope}
                for page_id, scope in owner.accepted.CRITICAL_PAGES]
    for page_id in owner.accepted.NEW_PAGE_IDS:
        if page_id == owner.accepted.NEW_PAGE_IDS[-1]:
            manifest.append({"page_id": page_id, "scope": "setting"})
        else:
            manifest.append({"page_id": page_id, "scope": page_id[-2:], "t_index": int(page_id[-1]) - 1,
                             "represented_phi_inventory": [{"phi_index": i} for i in range(9)]})
    return {"schema_version": "full_background_subtraction_page_manifest/v1",
            "setting": {"kinematic_token": owner.KINEMATIC,
                        "phi_setting": phi, "epsilon_filename_token": epsilon,
                        "epsilon_setting": {"lowe": "low", "highe": "high"}[epsilon],
                        "particle_type": "kaon"},
            "pdf_basename": owner.pdf_name(phi, epsilon), "renderer_failures": [], "pages": manifest}


class CleanupSafety(unittest.TestCase):
    """Real disposable filesystem; only Git worktree operations are mocked."""

    @contextmanager
    def fixture(self, leaf, failure=None):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve(); repo = root / "ordinary"; repo.mkdir()
            calls = []
            def git(tree, *args):
                calls.append((tree, args))
                if args[:2] == ("worktree", "add"):
                    if failure == "add": raise ValueError("injected_add")
                    work = Path(args[3]); work.mkdir(); (work / "code").write_bytes(b"code")
                    if failure == "partial_add": raise ValueError("injected_partial_add")
                if args[:2] == ("worktree", "remove"):
                    if failure == "remove": raise ValueError("injected_remove")
                    shutil.rmtree(args[3])
                return SHA if args == ("rev-parse", "HEAD") else ""
            with patch.object(owner, "git", side_effect=git):
                yield repo, calls

    def test_success_body_and_cleanup_failure_both_roles(self):
        for leaf in ("analysis", "source"):
            for failure in (None, "body", "remove"):
                with self.subTest(leaf=leaf, failure=failure), self.fixture(leaf, failure) as (repo, calls):
                    def run():
                        with owner.owned_worktree(repo, SHA, leaf) as work:
                            self.assertEqual(work.parent.parent, repo.parent)
                            if failure == "body": raise ValueError("injected_body")
                        return work
                    if failure:
                        with self.assertRaisesRegex(ValueError, "injected_" + failure): run()
                    else:
                        work = run(); self.assertFalse(work.parent.exists())
                    parent = Path(calls[0][1][3]).parent
                    self.assertEqual(parent.exists(), failure == "remove")
                    self.assertEqual(sum(args[:2] == ("worktree", "remove") for _, args in calls), 1)

    def test_parent_symlink_and_directory_replacement_never_removed(self):
        for leaf in ("analysis", "source"):
            for kind in ("symlink", "directory"):
                with self.subTest(leaf=leaf, kind=kind), self.fixture(leaf) as (repo, calls):
                    unrelated = repo.parent / "unrelated"; (unrelated / leaf).mkdir(parents=True)
                    sentinel = unrelated / leaf / "KEEP"; sentinel.write_bytes(b"unrelated")
                    with self.assertRaisesRegex(ValueError, "cleanup_path_invalid|parent_identity_changed"):
                        with owner.owned_worktree(repo, SHA, leaf) as work:
                            parent = work.parent; saved = parent.with_name(parent.name + "-saved")
                            parent.rename(saved)
                            if kind == "symlink": parent.symlink_to(unrelated)
                            else:
                                parent.mkdir(mode=0o700); (parent / "KEEP").write_bytes(b"replacement")
                            # The context must remain harmless after a guard rejects it.
                            with self.assertRaises(ValueError):
                                owner.cleanup_path(repo, parent, work, leaf) if kind == "symlink" else owner.require(False, "guard_rejected")
                            raise ValueError("guard_rejected")
                    self.assertEqual(sentinel.read_bytes(), b"unrelated")
                    self.assertEqual((saved / leaf / "code").read_bytes(), b"code")
                    if kind == "directory": self.assertEqual((parent / "KEEP").read_bytes(), b"replacement")
                    self.assertFalse(any(args[:2] == ("worktree", "remove") for _, args in calls))

    def test_child_replacement_never_removed(self):
        for leaf in ("analysis", "source"):
            for kind in ("symlink", "directory"):
                with self.subTest(leaf=leaf, kind=kind), self.fixture(leaf) as (repo, calls):
                    unrelated = repo.parent / "unrelated"; unrelated.mkdir(); (unrelated / "KEEP").write_bytes(b"keep")
                    with self.assertRaisesRegex(ValueError, "cleanup_path_invalid|worktree_identity_changed"):
                        with owner.owned_worktree(repo, SHA, leaf) as work:
                            work.rename(work.with_name("saved"))
                            if kind == "symlink": work.symlink_to(unrelated)
                            else: work.mkdir(); (work / "KEEP").write_bytes(b"replacement")
                    self.assertEqual((unrelated / "KEEP").read_bytes(), b"keep")
                    if kind == "directory": self.assertEqual((work / "KEEP").read_bytes(), b"replacement")
                    self.assertFalse(any(args[:2] == ("worktree", "remove") for _, args in calls))

    def test_first_check_and_add_failure_remove_only_empty_parent(self):
        for leaf in ("analysis", "source"):
            for failure in ("first", "add", "partial_add", "nonempty"):
                with self.subTest(leaf=leaf, failure=failure), self.fixture(leaf, failure) as (repo, calls):
                    check = owner.cleanup_path
                    def first(*args):
                        if first.pending:
                            first.pending = False
                            if failure == "nonempty": (args[1] / "KEEP").write_bytes(b"keep")
                            raise ValueError("injected_first")
                        return check(*args)
                    first.pending = True
                    with ExitStack() as stack:
                        if failure in ("first", "nonempty"): stack.enter_context(patch.object(owner, "cleanup_path", side_effect=first))
                        with self.assertRaises((ValueError, OSError)):
                            with owner.owned_worktree(repo, SHA, leaf): self.fail("unvalidated worktree yielded")
                    parents = list(repo.parent.glob("kaonlt-e8-4-canonical-five-*"))
                    self.assertEqual(len(parents), int(failure in ("partial_add", "nonempty")))
                    if failure == "nonempty": self.assertEqual((parents[0] / "KEEP").read_bytes(), b"keep")
                    self.assertFalse(any(args[:2] == ("worktree", "remove") for _, args in calls))

    def test_setgid_and_changed_mode_owner_are_identity_checked(self):
        for leaf in ("analysis", "source"):
            for mode in (0o700, 0o2700):
                with self.subTest(leaf=leaf, mode=oct(mode)), self.fixture(leaf) as (repo, calls):
                    repo.parent.chmod(mode)
                    with owner.owned_worktree(repo, SHA, leaf) as work:
                        self.assertEqual(stat.S_IMODE(work.parent.stat().st_mode), mode)
                    self.assertFalse(work.parent.exists())
            for defect in ("mode", "owner"):
                with self.subTest(leaf=leaf, defect=defect), self.fixture(leaf) as (repo, calls), ExitStack() as stack:
                    with self.assertRaisesRegex(ValueError, "parent_identity_changed|owner_or_mode"):
                        with owner.owned_worktree(repo, SHA, leaf) as work:
                            if defect == "mode": work.parent.chmod(0o2700)
                            else: stack.enter_context(patch.object(owner.os, "geteuid", return_value=os.geteuid()+1))
                    self.assertTrue((work / "code").is_file())
                    self.assertFalse(any(args[:2] == ("worktree", "remove") for _, args in calls))


class OwnerTests(unittest.TestCase):
    @unittest.skipUnless(os.name == "posix" and shutil.which("bash"), "requires Bash for normalization parity")
    def test_launcher_skim_normalization_matches_fixed_bash_function(self):
        # Run just the source's pure function and never the launcher body.
        source = (ROOT / "run_Prod_Analysis.sh").read_text(encoding="utf-8")
        body = source.split("normalize_ltsep_dir() {", 1)[1].split("\n}", 1)[0]
        command = 'normalize_ltsep_dir() {' + body + '\n}\nANATYPE=Kaon; normalize_ltsep_dir "$1"'
        for path in ("/fixture/Analysis/KaonLT", "/fixture/KaonLT", "/fixture/Analysis/None/subdir",
                     "/fixture/None/None", "/fixture/Analysis", "/fixture/Skim_ROOTfiles",
                     "/fixture/Skim_ROOTfiles/", "/fixture/skims"):
            with self.subTest(path=path):
                result = subprocess.run(["bash", "-c", command, "skim-normalization", path],
                                        check=True, text=True, capture_output=True)
                self.assertEqual(owner.launcher_skim_directory(path, "Kaon"), result.stdout.rstrip("\n"))

    def runtime_fixture(self, directory):
        root = Path(directory).resolve()
        repo = root / "ordinary"; repo.mkdir()
        parent = root / "kaonlt-owner"; parent.mkdir(mode=0o700)
        worktree = parent / "analysis"; worktree.mkdir()
        for tree in (repo, worktree):
            (tree / "farm_env").mkdir()
            for name in ("ltsep_paths.py", "print_ltsep_path_fields.py"):
                (tree / "farm_env" / name).write_bytes((ROOT / "farm_env" / name).read_bytes())
        package = root / "installed/ltsep"; package.mkdir(parents=True)
        (package / "PATH_TO_DIR").mkdir()
        (package / "__init__.py").write_text(
            'from .pathing import SetPath\n'
            'class Root:\n'
            ' def __init__(self, caller, *args):\n'
            '  p=SetPath(caller)\n'
            '  for k in p.values: setattr(self,k,p.getPath(k))\n'
            '  self.OUTPATH = str(__import__("pathlib").Path(self.LTANAPATH)/"OUTPUT/Analysis"/(self.ANATYPE+"LT"))\n', encoding="utf-8")
        (package / "pathing.py").write_text(
            'from pathlib import Path\n'
            'class SetPath:\n'
            ' def __init__(self, caller):\n'
            '  self.values={}\n'
            '  for f in (Path(__file__).parent/"PATH_TO_DIR").glob("*.path"):\n'
            '   d=dict(l.split("=",1) for l in f.read_text().splitlines())\n'
            '   if Path(caller).resolve().is_relative_to(Path(d["ANALYSISPATH"])):\n'
            '    self.values=d\n'
            '  if not self.values: raise ValueError("no matching caller")\n'
            ' def getPath(self,key):\n'
            '  return self.values[key].replace("${USER}",self.values["USER"])\n', encoding="utf-8")
        fields = {k: str(root / (k.lower() + "-fixture")) for k in owner.PATH_FIELDS}
        fields.update(LTANAPATH=str(repo), ANALYSISPATH=str(root), USER="resolved-user",
                      HOST="synthetic-host", ANATYPE="Kaon")
        config = package / "PATH_TO_DIR/user.path"
        config.write_text("".join(k + "=" + v + "\n" for k, v in fields.items()), encoding="utf-8")
        return repo, worktree, package, config

    def local_python(self, command, **kwargs):
        # Execute the actual probes with the workstation interpreter; change
        # only the farm executable name, never their imports or returned fields.
        command = list(command)
        if command[0] == "python3": command[0] = sys.executable
        return self.real_subprocess_run(command, **kwargs)

    def test_real_fixed_config_overlay_imports_and_three_callers(self):
        with tempfile.TemporaryDirectory() as directory:
            repo, worktree, package, config = self.runtime_fixture(directory)
            before = {str(p): p.read_bytes() for p in package.rglob("*") if p.is_file()}
            ambient = {**os.environ, "PYTHONPATH": str(package.parent),
                "LT_ANALYSIS_DEBUG_LEFT_LOW": "1", "LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE": "bad.npz",
                "LT_ANALYSIS_ALLOW_UNPAIRED_CANONICAL_BINNING": "1", "LT_BG_SIGMA0_LEFT_LOW_ROOT": "external.root"}
            self.real_subprocess_run = subprocess.run
            with patch.dict(os.environ, ambient, clear=True), patch.object(owner.subprocess, "run", side_effect=self.local_python):
                baseline = owner.path_fields(repo, repo)
                self.assertEqual(Path(baseline["OUTPATH"]), repo / "OUTPUT/Analysis/KaonLT")
                # A changed caller alone still reads the ordinary fixed config.
                self.assertEqual(owner.path_fields(worktree, worktree)["LTANAPATH"], str(repo))
                env, record = owner.prepare_runtime_overlay(repo, worktree)
                for key in ("LT_ANALYSIS_DEBUG_LEFT_LOW", "LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE",
                            "LT_ANALYSIS_ALLOW_UNPAIRED_CANONICAL_BINNING"):
                    self.assertNotIn(key, env)
                self.assertEqual(env["LT_BG_SIGMA0_LEFT_LOW_ROOT"], "external.root")
                probes = owner.probe_paths(worktree, env, baseline)
                self.assertEqual(len(probes), 3)
                self.assertTrue(all(p["paths"]["LTANAPATH"] == str(worktree) for p in probes))
                self.assertTrue(all(p["paths"] == probes[0]["paths"] for p in probes))
                self.assertEqual(Path(probes[0]["paths"]["OUTPATH"]), worktree / "OUTPUT/Analysis/KaonLT")
                self.assertNotEqual(probes[0]["paths"]["OUTPATH"], baseline["OUTPATH"])
                for key in set(owner.PATH_FIELDS) - {"OUTPATH", "LTANAPATH"}:
                    self.assertEqual(probes[0]["paths"][key], baseline[key])
                child = owner.import_identity(worktree, env)
                self.assertEqual(Path(child["package_file"]),
                    Path(record["overlay_parent"]) / "ltsep/__init__.py")
                patched = Path(record["selected_copied_config"]).read_bytes()
                original = before[str(config)]
                self.assertEqual(patched, original.replace(b"LTANAPATH=" + str(repo).encode(),
                                                          b"LTANAPATH=" + str(worktree).encode()))
                self.assertNotEqual(record["original_copied_file_sha256"], record["patched_copied_file_sha256"])
                self.assertTrue(owner.verify_ltsep_preservation(record)["passed"])
                self.assertEqual({str(p): p.read_bytes() for p in package.rglob("*") if p.is_file()}, before)
                # Exercise the unchanged run function's environment propagation.
                process = Mock(stdout=io.BytesIO(b"synthetic\n")); process.wait.return_value = 0
                with patch.object(owner.subprocess, "Popen", return_value=process) as child_run, redirect_stderr(io.StringIO()):
                    owner.run_analysis(worktree, Path(directory) / "child.log", env)
                self.assertEqual(child_run.call_args.kwargs["env"], env)
                config.write_bytes(original + b"unexpected")
                with self.assertRaisesRegex(ValueError, "installed_ltsep_changed"):
                    owner.verify_ltsep_preservation(record)
                self.assertEqual(config.read_bytes(), original + b"unexpected")  # Never restored.

    def test_packet_child_checks_real_producer_with_unchanged_three_caller_map(self):
        with tempfile.TemporaryDirectory() as directory:
            repo, worktree, package, _ = self.runtime_fixture(directory)
            for tree in (repo, worktree):
                (tree / "src").mkdir()
            init = package / "__init__.py"
            implementation = init.read_text(encoding="utf-8") + (
                '  if __import__("os").environ.get("FIXTURE_REDIRECT") and '
                '__import__("pathlib").Path(caller).name == "main.py":\n'
                '   self.OUTPATH = str(__import__("pathlib").Path(caller).parent / "redirected")\n')
            (package / "ltsep.py").write_text(implementation, encoding="utf-8")
            init.write_text("from .ltsep import Root\n", encoding="utf-8")
            self.real_subprocess_run = subprocess.run
            python = workflow.python_entry(sys.executable)
            with patch.dict(os.environ, {"PYTHONPATH": str(package.parent), "FIXTURE_REDIRECT": ""}), \
                    patch.object(owner.subprocess, "run", side_effect=self.local_python):
                env, overlay = owner.prepare_runtime_overlay(repo, worktree)
                Path(overlay["baseline_paths"]["VOLATILEPATH"]).mkdir()
                _, digest = workflow.producer_resolver(python, repo)
                observed = {"host": {"python3_entry": workflow.sha(python.as_posix().encode()),
                    "python3_binary": workflow.executable_digest(python), "python": "fixture-runtime",
                    "ltsep": digest, "paths": workflow.execution_path_map_digest(overlay["baseline_paths"])}}
                invocation = {"verifier": workflow, "repo": repo, "transport": ("packet", "private", SHA),
                              "argv": []}
                with patch.object(workflow, "verify_owner_invocation",
                                  return_value=({"child_environment_verified": False}, observed, (),
                                                Path(overlay["baseline_paths"]["VOLATILEPATH"]))), \
                        patch.object(workflow, "launcher_python", return_value=python), \
                        patch.object(workflow, "python_runtime", return_value=(python, "fixture-runtime")):
                    def verify_child(child_env):
                        return owner.verify_packet_execution(invocation, worktree=worktree, env=child_env,
                                                             overlay=overlay)[0]

                    self.assertTrue(verify_child(env)["child_environment_verified"])
                    redirected = dict(env, FIXTURE_REDIRECT="1")
                    self.assertEqual(len(owner.probe_paths(worktree, redirected, overlay["baseline_paths"])), 3)
                    with self.assertRaisesRegex(ValueError, "production_child_producer_paths_changed"):
                        verify_child(redirected)
                    copy = Path(overlay["overlay_parent"]) / "ltsep/ltsep.py"
                    copy.write_text(implementation + "\n# changed resolver bytes\n", encoding="utf-8")
                    self.assertEqual(len(owner.probe_paths(worktree, env, overlay["baseline_paths"])), 3)
                    with self.assertRaisesRegex(ValueError, "production_child_resolver_changed"):
                        verify_child(env)

    def test_real_overlay_rejects_ambiguous_configuration(self):
        with tempfile.TemporaryDirectory() as directory:
            repo, worktree, package, config = self.runtime_fixture(directory)
            config.with_name("duplicate.path").write_bytes(config.read_bytes())
            self.real_subprocess_run = subprocess.run
            with patch.dict(os.environ, {"PYTHONPATH": str(package.parent)}), patch.object(owner.subprocess, "run", side_effect=self.local_python):
                with self.assertRaisesRegex(ValueError, "matching_config_not_unique"):
                    owner.prepare_runtime_overlay(repo, worktree)

    def test_plot_ltsep_gate_rejects_stable_field_drift_and_wrong_outpath(self):
        with tempfile.TemporaryDirectory() as directory:
            repo, worktree, package, config = self.runtime_fixture(directory)
            self.real_subprocess_run = subprocess.run
            with patch.dict(os.environ, {"PYTHONPATH": str(package.parent)}), patch.object(owner.subprocess, "run", side_effect=self.local_python):
                env, record = owner.prepare_runtime_overlay(repo, worktree)
                baseline = record["baseline_paths"]
                actual = owner.probe_paths(worktree, env, baseline)[0]["paths"]
            for key in set(owner.PATH_FIELDS) - {"LTANAPATH", "OUTPATH"}:
                with self.subTest(key=key), patch.object(owner, "path_fields", return_value={**actual, key: "wrong"}):
                    with self.assertRaisesRegex(ValueError, "ltsep_stable_fields_changed"):
                        owner.probe_paths(worktree, env, baseline)
            for wrong in (baseline["OUTPATH"], "relative/output"):
                with self.subTest(outpath=wrong), patch.object(owner, "path_fields", return_value={**actual, "OUTPATH": wrong}):
                    with self.assertRaisesRegex(ValueError, "ltsep_plot_ltsep_outpath_invalid"):
                        owner.probe_paths(worktree, env, baseline)

    def test_background_resolution_sources_config_with_ltsep_user(self):
        with tempfile.TemporaryDirectory() as directory:
            tree = Path(directory).resolve()
            (tree / "background_samples").mkdir()
            (tree / "background_samples/background_samples.conf").write_text(
                f'BACKGROUND_SIMC_PATH="{tree.as_posix()}/nonexistent/${{USER}}/background-test"\n', encoding="utf-8")
            simc = tree / "simc"
            paths = {"SIMCPATH": str(simc), "VOLATILEPATH": str(tree), "USER": "ltsep-user"}
            real_run = subprocess.run
            def shell(command, **kwargs):
                self.assertEqual(kwargs["env"]["USER"], "ltsep-user")
                command = list(command)
                if os.name == "nt":
                    command[0] = str(Path(shutil.which("git")).resolve().parents[1] / "bin/bash.exe")
                    command[-1] = Path(command[-1]).as_posix()
                return real_run(command, **kwargs)
            with patch.dict(os.environ, {"USER": "unrelated-user"}), patch.object(owner.subprocess, "run", side_effect=shell), patch.object(Path, "is_dir", lambda p: p == simc), patch.object(Path, "is_symlink", return_value=True), patch.object(Path, "exists", return_value=True), patch.object(owner.os, "readlink", return_value="existing-target"):
                result = owner.external_symlink_preflight(tree, paths)
            self.assertEqual(result["background_simc_path"], f"{tree.as_posix()}/nonexistent/ltsep-user/background-test")

    def test_first_atomic_status_publication_is_canonical(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            original_link = os.link
            first = []
            def publish(source, destination):
                first.append(json.loads(Path(source).read_text()))
                original_link(source, destination)
            with patch.object(owner.accepted.os, "link", side_effect=publish):
                status = owner.GateStatus(root, root / "fresh.zip", SHA)
            self.assertEqual(len(first), 1)
            self.assertEqual(first[0]["schema_version"], "e8_4_fix5_canonical_five_owner_gate_status/v1")
            self.assertEqual(first[0]["settings"], list(owner.CANONICAL_SETTINGS))
            self.assertNotIn("phi", first[0]); self.assertNotIn("epsilon", first[0])
            self.assertEqual(json.loads(status.path.read_text()), first[0])

    def test_launcher_command_and_detached_cwd(self):
        with tempfile.TemporaryDirectory() as directory:
            worktree = Path(directory) / "analysis"
            process = Mock(stdout=io.BytesIO(b"synthetic\n"))
            process.wait.return_value = 0
            with patch.object(owner.subprocess, "Popen", return_value=process) as launch, redirect_stderr(io.StringIO()):
                self.assertEqual(owner.run_analysis(worktree, Path(directory) / "analysis.log"), 0)
            self.assertEqual(launch.call_args.args[0], ["./run_Prod_Analysis.sh", "4p4", "2p74"])
            self.assertEqual(launch.call_args.kwargs["cwd"], worktree)

    def test_path_probes_require_exact_analysis_root_in_all_caller_contexts(self):
        worktree = Path(tempfile.gettempdir()).resolve() / "isolated-analysis"
        callers = (worktree, worktree / "src/setup/set_sig_fortran.py", worktree / "set_SymLinks.sh")
        for wrong in (None, 0, 1, 2):
            calls = []
            def run(command, **kwargs):
                index = len(calls); calls.append(command)
                fields = {name: "value" for name in owner.PATH_FIELDS}
                fields["LTANAPATH"] = str(ROOT if index == wrong else worktree)
                return SimpleNamespace(returncode=0, stdout=",".join(fields[name] for name in owner.PATH_FIELDS), stderr="")
            with self.subTest(wrong=wrong), patch.object(owner.subprocess, "run", side_effect=run):
                if wrong is None:
                    self.assertEqual(len(owner.probe_paths(worktree)), 3)
                else:
                    with self.assertRaisesRegex(ValueError, "ltanapath_not_isolated"):
                        owner.probe_paths(worktree)
            self.assertEqual([c[-1] for c in calls], [str(c) for c in callers[:len(calls)]])

    def test_external_links_fail_closed_without_repairs(self):
        base = Path(tempfile.gettempdir()).resolve()
        simc, background, volatile = base / "simc-fixture", base / "background-fixture", base / "volatile-fixture"
        paths = {"SIMCPATH": str(simc), "VOLATILEPATH": str(volatile), "USER": "resolved-user"}
        links = {simc / leaf: "existing-target" for leaf in ("OUTPUTS", "input", "worksim")}
        links[background / "worksim"] = str(volatile) + "/worksim/"
        for defect in (None, "OUTPUTS", "input", "worksim", "broken", "background"):
            def is_link(path):
                return path in links and path != simc / str(defect)
            def exists(path):
                return not (defect == "broken" and path == simc / "input")
            def readlink(path):
                return "wrong" if defect == "background" and Path(path) == background / "worksim" else links[Path(path)]
            with self.subTest(defect=defect), patch.object(Path, "is_symlink", is_link), patch.object(Path, "exists", exists), patch.object(Path, "is_dir", return_value=True), patch.object(owner.os, "readlink", side_effect=readlink), patch.object(owner.subprocess, "run", return_value=SimpleNamespace(returncode=0, stdout=str(background), stderr="")), patch.object(owner.os, "symlink") as repair, patch.object(Path, "unlink") as remove:
                if defect is None:
                    self.assertTrue(owner.external_symlink_preflight(ROOT, paths)["passed"])
                else:
                    with self.assertRaisesRegex(ValueError, "external_simc_link|background_simc_worksim"):
                        owner.external_symlink_preflight(ROOT, paths)
                repair.assert_not_called(); remove.assert_not_called()

    def test_worktree_identity_and_cleanup_bounds(self):
        # Synthetic ordinary repository; owned sibling directories never use
        # the real workstation checkout's parent.
        fixture = tempfile.TemporaryDirectory()
        self.addCleanup(fixture.cleanup)
        ordinary = Path(fixture.name) / "ordinary"
        ordinary.mkdir()
        for defect in (None, "head", "branch", "status"):
            calls = []
            def git(repo, *args):
                calls.append((repo, args))
                if args[:2] == ("worktree", "add"): Path(args[3]).mkdir()
                if args[:2] == ("worktree", "remove"): shutil.rmtree(args[3])
                if args[0] == "rev-parse": return "b" * 40 if defect == "head" else SHA
                if args[0] == "branch": return "test" if defect == "branch" else ""
                if args[0] == "status": return " M src/main.py" if defect == "status" else ""
                return ""
            with self.subTest(defect=defect), patch.object(owner, "git", side_effect=git):
                if defect is None:
                    with owner.owned_worktree(ordinary, SHA, "analysis") as worktree:
                        self.assertEqual(worktree.name, "analysis")
                        self.assertEqual(worktree.parent.parent, ordinary.parent)
                else:
                    with self.assertRaisesRegex(ValueError, "worktree_"), owner.owned_worktree(ordinary, SHA, "analysis"):
                        self.fail("invalid worktree yielded")
            self.assertEqual(calls[0][1][:3], ("worktree", "add", "--detach"))
            self.assertEqual(calls[-1], (ordinary, ("worktree", "remove", "--force", calls[0][1][-2])))
        for parent, tree in ((ROOT, ROOT / "analysis"), (ROOT / "nested", ROOT / "nested/analysis"),
                             (ROOT.parent, ROOT)):
            with self.assertRaisesRegex(ValueError, "cleanup_path_invalid"):
                owner.cleanup_path(ROOT, parent, tree, "analysis")

    def test_page_gates_all_five_and_negative_cases(self):
        for setting in owner.CANONICAL_SETTINGS:
            payload = pages(**setting)
            original = deepcopy(payload)
            self.assertEqual(owner.verify_pages(payload, **setting), len(payload["pages"]))
            self.assertEqual(payload, original)
        for change, reason in (
            (lambda p: p["setting"].update(phi_setting="Right"), "setting_invalid"),
            (lambda p: p.update(renderer_failures=["failure"]), "renderer_failures"),
            (lambda p: p["pages"].pop(), "new_page_missing"),
            (lambda p: p["pages"][-2].update(represented_phi_inventory=[]), "child_inventory"),
            (lambda p: p["pages"][-2].update(t_index=8), "t_identity"),
            (lambda p: p["pages"].pop(0), "critical_page")):
            payload = pages(); change(payload)
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                owner.verify_pages(payload, "Left", "lowe")
        with self.assertRaisesRegex(ValueError, "not_canonical"):
            owner.verify_pages(pages(), "Right", "lowe")

    def exercise(self, directory, defect=None, cli=False, lineage_override=None, preflight_only=False,
                 packet_edge=None, *, child_exit=None, child_error=None, resolver_changed=False,
                 boundary_observations=None, fail_status_at=None, fail_cleanup=False,
                 pre_child_canary=None, real_placement=False, launcher_case=None):
        root = Path(directory).resolve()
        if real_placement:
            repo, _, package, config = self.runtime_fixture(directory)
        else:
            repo = root / "ordinary"; repo.mkdir()
        outdir = root / "volatile/OUTPUT/Analysis/KaonLT"; outdir.mkdir(parents=True)
        output_root = root / "volatile" if packet_edge is not None else root
        output = output_root / "fresh.zip"
        companions = {"log": output_root / "fresh.log", "run_summary": output_root / "fresh-run-summary.json",
                      "gate_status": output_root / "fresh-gate-status.json"}
        if defect and defect.startswith("existing_"):
            companions[defect.removeprefix("existing_")].write_bytes(b"earlier attempt")
        (repo / "testing").mkdir()
        (repo / owner.PROFILE).write_bytes((ROOT / owner.PROFILE).read_bytes())
        for name in owner.FARM_OUTPUTS:
            path = repo / name; path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"accepted farm-local bytes")
        primary_bytes = {name: (repo / name).read_bytes() for name in owner.FARM_OUTPUTS}
        dirty = " M src/models/xmodel_kaon_pl.f\n?? src/kaon/functions/Q4p4W2p74.model"
        real_git = owner.git
        source_commit, base = SHA, owner.BASE_HEAD
        if real_placement:
            real_git(repo, "init", "-q", "-b", "test")
            real_git(repo, "config", "user.name", "Fixture")
            real_git(repo, "config", "user.email", "fixture@example.invalid")
            real_git(repo, "commit", "--allow-empty", "-qm", "fixture base")
            base = real_git(repo, "rev-parse", "HEAD")
            profile_path = repo / owner.PROFILE
            raw_profile = profile_path.read_text(encoding="utf-8")
            profile_path.write_text(raw_profile.replace(owner.BASE_HEAD, base), encoding="utf-8")
            fields = owner.read_path_config(config.read_bytes())
            fields["VOLATILEPATH"] = str(root / "volatile")
            if launcher_case is not None:
                volatile = root / "volatile"
                for path in (volatile / "log", volatile / "worksim", volatile / "other-log",
                             root / "simc", root / "background-simc", root / "input",
                             root / "skim/Analysis/KaonLT", root / "volatile-lookalike",
                             repo / "background_samples", repo / "src/plotting", repo / "src/setup"):
                    path.mkdir(parents=True, exist_ok=True)
                (root / "outside").mkdir()
                canary = root / "outside/protected"
                canary.write_bytes(b"outside canary")
                (root / "outside/readonly").mkdir()
                fields.update(SKIMPATH=str(root / "skim/Analysis/None"), SIMCPATH=str(root / "simc"))
                alias = root / "volatile-alias"
                alias.symlink_to(volatile, target_is_directory=True)
                if launcher_case == "root_alias":
                    fields["VOLATILEPATH"] = str(alias)
                if launcher_case in {"missing_skim", "skim_escape", "prefix"}:
                    skim_base = volatile / "new-skim"
                    if launcher_case == "skim_escape":
                        skim_base.symlink_to(root / "outside", target_is_directory=True)
                    elif launcher_case == "prefix":
                        skim_base = root / "volatile-lookalike"
                    fields["SKIMPATH"] = str(skim_base)
                if launcher_case == "background_escape":
                    (volatile / "worksim").rmdir()
                    (volatile / "worksim").symlink_to(root / "outside", target_is_directory=True)
                log_route = volatile / "log"
                if launcher_case == "retarget":
                    log_route.rmdir()
                    log_route.symlink_to(volatile / "other-log", target_is_directory=True)
                if launcher_case == "log_escape":
                    log_route.rmdir()
                    log_route.symlink_to(root / "outside", target_is_directory=True)
                (root / "simc/input").symlink_to(root / "input", target_is_directory=True)
                for leaf, target in (("OUTPUTS", outdir), ("worksim", volatile / "worksim")):
                    if launcher_case == "missing_simc" and leaf == "OUTPUTS":
                        continue
                    if launcher_case == "broken_simc" and leaf == "OUTPUTS":
                        target = root / "outside/missing"
                    if launcher_case in {"main_escape", "storage"} and leaf == "OUTPUTS":
                        target = root / "outside"
                    (root / "simc" / leaf).symlink_to(target, target_is_directory=True)
                background_worksim = (root / "background-simc/worksim")
                if launcher_case != "background_missing":
                    text = fields["VOLATILEPATH"] + ("/worksim" if launcher_case == "background_literal" else "/worksim/")
                    background_worksim.symlink_to(text, target_is_directory=True)
                if launcher_case == "background_output_escape":
                    (outdir / "background_samples").symlink_to(root / "outside", target_is_directory=True)
                (repo / "background_samples/background_samples.conf").write_text(
                    'BACKGROUND_SIMC_PATH="' + str(background_worksim.parent) + '"\n', encoding="utf-8")
                for name in ("src/check_ratios.py", "src/plotting/plot_xsects.py", "src/models/lt_2D_fit.py",
                             "src/setup/set_sig_fortran.py", "src/setup/findEffectiveCharge.py"):
                    (repo / name).touch()
                output_leaf = outdir / "table_kaon_Q4p4W2p74_lowe.csv"
                if launcher_case == "leaf_alias":
                    output_leaf.symlink_to(canary)
                if launcher_case == "hardlink":
                    os.link(canary, output_leaf)
                if launcher_case == "protected_file":
                    output_leaf.write_bytes(b"declared input")
                if launcher_case.startswith("model_"):
                    extension = "hist" if launcher_case == "model_hist_alias" else "root"
                    model_leaf = outdir / f"Left_kaon_Simc_Q4p4W2p74_lowe.{extension}"
                    archive_leaf = outdir / f"Prod_Coin_Q4p4W2p74left_lowe.{extension}"
                    if launcher_case in {"model_root_alias", "model_hist_alias"}:
                        model_leaf.symlink_to(canary)
                    elif launcher_case == "model_hardlink":
                        os.link(canary, model_leaf)
                    else:
                        model_leaf.write_bytes(b"original model")
                        if launcher_case == "model_archive_overlap":
                            archive_leaf.symlink_to(model_leaf)
                        elif launcher_case == "model_readonly_archive":
                            archive_leaf.symlink_to(canary)
                        elif launcher_case == "model_combined_overlap":
                            (outdir / "Left_kaon_Analysed_Data_Q4p4W2p74_lowe.root").symlink_to(model_leaf)
                if launcher_case == "support_alias":
                    (outdir / "kaon_xsect_support_Q4p4W2p74_lowe.npz").symlink_to(canary)
                if launcher_case in {"merge_external_skim", "merge_volatile_skim", "joint_readonly_skim"}:
                    if launcher_case == "merge_volatile_skim":
                        skim_dir = volatile / "skims/Analysis/KaonLT"
                        skim_dir.mkdir(parents=True)
                        fields["SKIMPATH"] = str(skim_dir)
                    else:
                        skim_dir = root / "skim/Analysis/KaonLT"
                    skim_file = skim_dir / "kaon_1_-1_Raw_Data.root"
                    skim_file.write_bytes(b"protected skim")
            config.write_text("".join(f"{key}={value}\n" for key, value in fields.items()), encoding="utf-8")
            (repo / "src/main.py").touch()
            real_git(repo, "add", ".")
            real_git(repo, "commit", "-qm", "fixture source")
            source_commit = real_git(repo, "rev-parse", "HEAD")
            real_git(repo, "update-ref", "refs/remotes/origin/test", source_commit)
            real_git(repo, "worktree", "add", "--detach", str(root / "existing-worktree"), base)
        with patch.object(owner, "BASE_HEAD", base):
            profile = owner.resolved_profile(repo, source_commit)
        candidates = {}
        for name in owner.CANDIDATES:
            (outdir / name).write_text('{"synthetic": true}')
            candidates[name] = owner.sha256(outdir / name)
        events, calls = [], []
        installed = root / "installed-resolver.py"
        installed_before = {}
        if resolver_changed:
            installed.write_bytes(b"installed resolver fixture")
            installed_before[str(installed)] = owner.sha256(installed)
        original_status = owner.accepted.gate_status_path(outdir, output)
        placements = []
        ran = False
        def inspect_workspace(tree):
            common = Path(real_git(tree, "rev-parse", "--path-format=absolute", "--git-common-dir"))
            workspace = common.parent.parent
            self.assertEqual(workspace.parent, root / "volatile")
            self.assertEqual(common, workspace / "git/.git")
            self.assertTrue(tree.is_relative_to(workspace))
            self.assertTrue(tree.as_posix() in real_git(tree, "worktree", "list", "--porcelain"))
            self.assertEqual(real_git(repo, "worktree", "list", "--porcelain"), ordinary_registry)
            self.assertEqual(Path(tempfile.gettempdir()), workspace / "scratch")
            self.assertEqual(os.environ["GIT_OPTIONAL_LOCKS"], "0")
            self.assertNotIn("GIT_DIR", os.environ)
            self.assertNotIn("GIT_INDEX_FILE", os.environ)
            placements.append((tree.name, workspace))
            return workspace

        if real_placement:
            ordinary_registry = real_git(repo, "worktree", "list", "--porcelain")
            ambient = root / "ambient"
            ambient.mkdir()
            (ambient / "canary").write_bytes(b"ambient scratch canary")
            def protected_inventory():
                return {p: owner.sha256(p) for target in (repo, package, root / "existing-worktree", ambient)
                        for p in target.rglob("*") if p.is_file()}
            protected_bytes = protected_inventory()
        def materialization(directory):
            if defect == "materialization":
                raise ValueError("materialization_hash_mismatch:" + pre_child_canary if pre_child_canary
                                 else "synthetic_materialization_failure")
            events.append("materialization_verify")
            return {"passed": True, "files": {}}
        def staging(*args, **kwargs):
            if defect == "staging": raise ValueError("synthetic_staging_failure")
            events.append("candidate_staging")
            return {"passed": True, "files": []}
        def lineage(*args):
            events.append("lineage_preflight")
            if launcher_case == "retarget":
                replacement = root / "volatile/replacement-log"
                replacement.mkdir()
                log_route.unlink()
                log_route.symlink_to(replacement, target_is_directory=True)
            if launcher_case == "model_retarget":
                replacement = model_leaf.with_suffix(".replacement")
                replacement.write_bytes(b"replacement model")
                replacement.replace(model_leaf)
            if launcher_case == "model_retarget_alias":
                model_leaf.unlink()
                model_leaf.symlink_to(canary)
            if lineage_override is not None: return lineage_override(*args)
            if defect and defect.startswith("lineage_"): raise ValueError("synthetic_" + defect)
            return {"passed": True, "f4_shared_reproduction_passed": True,
                    "settings": [{"setting_id": k} for k in owner.F1_SHA256]}
        def git(cwd, *args):
            calls.append((cwd, args))
            if real_placement:
                if args[0] == "clone" and defect == "clone":
                    (Path(args[-1]) / "partial").write_bytes(b"synthetic partial clone")
                    raise ValueError("synthetic_clone_failure")
                if args[:2] == ("worktree", "add") and defect == "setup":
                    raise ValueError("synthetic_setup_failure")
                result = real_git(cwd, *args)
                if args[:2] == ("worktree", "remove") and fail_cleanup and ran:
                    raise ValueError("synthetic_cleanup_failure")
                return result
            if args[:2] == ("worktree", "add"):
                worktree = Path(args[-2]); worktree.mkdir()
                (worktree / "testing").mkdir()
                (worktree / owner.PROFILE).write_bytes((ROOT / owner.PROFILE).read_bytes())
                path = worktree / "src/models/xmodel_kaon_pl.f"
                path.parent.mkdir(parents=True); path.write_bytes(b"committed model")
            if args[:2] == ("worktree", "remove"):
                shutil.rmtree(args[-1])
                if fail_cleanup and ran:
                    raise ValueError("synthetic_cleanup_failure")
                if defect == "path" and pre_child_canary:
                    events.append("attempted_cleanup")
                    raise OSError(pre_child_canary)
            if args[0] == "branch": return "other" if defect == "branch" and cwd == repo else "test" if cwd == repo else ""
            if args[0] == "rev-parse":
                if args[1] == "--is-shallow-repository": return "false"
                if cwd == repo and ((defect == "head" and args[1] == "HEAD") or
                                    (defect == "origin" and args[1] != "HEAD")): return "b" * 40
                return SHA
            if args[0] == "status":
                if cwd != repo: return ""
                if defect == "dirty": return dirty + "\n?? testing/unreviewed.py"
                return dirty + ("\n M src/main.py" if defect == "status_changed" and ran else "")
            return ""
        def probes(worktree, env=None, baseline=None):
            if defect == "path": raise ValueError("ltanapath_not_isolated")
            return [{"caller": str(worktree), "paths": {"VOLATILEPATH": str(root / "volatile")}, "isolation_passed": True}]
        def external(*args):
            if defect == "external": raise ValueError("background_simc_worksim_would_mutate")
            return {"passed": True}
        def run(worktree, log, env=None):
            nonlocal ran
            ran = True; events.append("isolated_analysis")
            self.assertNotEqual(worktree, repo)
            self.assertEqual(worktree.name, "analysis")
            if real_placement:
                workspace = inspect_workspace(worktree)
                self.assertEqual(Path(env["PYTHONPATH"].split(os.pathsep)[0]), worktree.parent / "runtime-python")
                for name in ("TMPDIR", "TEMP", "TMP", "XDG_CACHE_HOME", "MPLCONFIGDIR", "PYTHONPYCACHEPREFIX"):
                    self.assertEqual(Path(env[name]), workspace / "scratch")
                subprocess.run([sys.executable, "-B", "-c",
                    "import os,tempfile; from pathlib import Path; from ltsep import Root; "
                    "p=Root(str(Path.cwd()/'src/main.py')); assert Path(p.LTANAPATH)==Path.cwd(); "
                    "assert tempfile.gettempdir()==os.environ['TMPDIR']; tempfile.mkdtemp(prefix='child-')"],
                    cwd=worktree, env=env, check=True)
                (workspace / "scratch/profile.json").write_bytes(b"child-owned profile")
                if defect == "replacement":
                    workspace.rename(workspace.with_name(workspace.name + "-moved"))
                    workspace.mkdir()
                    (workspace / "foreign").write_bytes(b"do not delete")
                    raise ValueError("synthetic_child_failure")
            (worktree / "src/models/xmodel_kaon_pl.f").write_bytes(b"runtime rewritten")
            self.assertEqual((repo / "src/models/xmodel_kaon_pl.f").read_bytes(), primary_bytes["src/models/xmodel_kaon_pl.f"])
            if defect == "hash_changed": (repo / "src/models/xmodel_kaon_pl.f").write_bytes(b"unexpected primary mutation")
            text = "Low Epsilon Completed!\nHigh Epsilon Completed!\n"
            if defect == "markers": text = "Left / lowe debug analysis completed.\n"
            log.write_text(text)
            if resolver_changed:
                installed.write_bytes(b"modified installed resolver fixture")
            if child_error is not None:
                raise child_error
            for name in owner.artifact_names(profile) - {owner.SUMMARY} - set(candidates):
                if name.endswith("-manifest.json"):
                    setting = next(s for s in owner.CANONICAL_SETTINGS if owner.pdf_name(**s).replace('.pdf', '-manifest.json') == name)
                    content = json.dumps(pages(**setting)).encode()
                elif name.endswith(".pdf"): content = b"%PDF-fixture"
                else:
                    epsilon = "lowe" if "lowe" in name else "highe"
                    phis = [s["phi"] for s in owner.CANONICAL_SETTINGS if s["epsilon"] == epsilon]
                    if "ledger" not in name:
                        content = json.dumps({"histlist": [{"phi_setting": phi} for phi in phis],
                            "inpDict": {"ParticleType": "kaon", "EPSSET": "low" if epsilon == "lowe" else "high",
                                "Q2": "4p4", "W": "2p74", "OutFilename": f"FullAnalysis_{owner.KINEMATIC}_{epsilon}"}}).encode()
                    elif name.endswith(".json"):
                        content = json.dumps({"active_profile": "no_empirical_residual", "particle_type": "kaon",
                            "epsset": "low" if epsilon == "lowe" else "high", "q2": "4p4", "w": "2p74",
                            "settings": [{"phi_setting": phi} for phi in phis]}).encode()
                    else:
                        content = ("row_kind,phi_setting\n" + "".join("setting_total," + phi + "\n" for phi in phis)).encode()
                (outdir / name).write_bytes(content)
                # Synthetic freshness is test-owned; avoid filesystem clock skew.
                fresh_ns = time.time_ns() + 1_000_000_000
                os.utime(outdir / name, ns=(fresh_ns, fresh_ns))
            target = outdir / owner.pdf_name("Center", "highe")
            if defect == "stale": os.utime(target, (1, 1))
            if defect == "missing": target.unlink()
            if defect == "candidate": (outdir / next(iter(candidates))).write_bytes(b"wrong candidate")
            return 7 if defect == "analysis" else 0 if child_exit is None else child_exit
        real_preserve, real_verify, real_zip = owner.verify_preservation, owner.verify_artifacts, owner.verify_zip
        def observe(role):
            if boundary_observations is not None and ran:
                boundary_observations.append((role, json.loads(original_status.read_bytes())))
        def preserve(*args):
            events.append("preservation_check")
            observe("ordinary_checkout")
            if defect == "final_preservation": raise ValueError("synthetic_final_preservation_failure")
            return real_preserve(*args)
        def verify(*args):
            events.append("five_setting_verify")
            return real_verify(*args)
        checks = [{"name": "required_analysis_commit_ancestor", "returncode": 0, "stdout": "", "stderr": ""},
                  {"name": "committed_files_after_required_analysis_commit", "returncode": 0, "stdout": "", "stderr": ""}]
        def source_checks(*args, **kwargs):
            events.append("source_recheck" if ran else "source_preflight")
            if defect == "source_preflight":
                raise ValueError("collector_source_check_failed:" + pre_child_canary if pre_child_canary
                                 else "synthetic_source_failure")
            return checks
        real_collect = owner.collector.collect_validation_bundle
        def collect(**kwargs):
            events.append("collection")
            self.assertNotEqual(kwargs["repo_root"], repo)
            self.assertNotIn("phi", kwargs); self.assertNotIn("epsilon", kwargs)
            if real_placement:
                workspace = inspect_workspace(kwargs["repo_root"])
                self.assertEqual(kwargs["profile_path"].parent.parent, workspace)
                self.assertNotEqual(kwargs["profile_path"].parent, workspace / "scratch")
                self.assertTrue(kwargs["profile_path"].is_file())
                self.assertEqual((workspace / "scratch/profile.json").read_bytes(), b"child-owned profile")
                self.assertEqual(list((workspace / "scratch").glob("child-*"))[0].parent, workspace / "scratch")
            if defect == "collector": return {"returncode": 1}
            def command_runner(command, cwd=None):
                stdout = source_commit + "\n" if command[:3] == ["git", "rev-parse", "HEAD"] else ""
                if real_placement and command[0] == "git":
                    stdout = real_git(cwd, *command[1:]) + "\n"
                return {"command": command, "returncode": 0, "stdout": stdout, "stderr": ""}
            return real_collect(**kwargs, command_runner=command_runner)
        @contextmanager
        def module(worktree):
            def collect_source_checks(tree, **options):
                inspect_workspace(tree)
                self.assertEqual(real_git(tree, "rev-parse", "HEAD"), source_commit)
                real_git(tree, "merge-base", "--is-ancestor", base, source_commit)
                events.append("source_recheck" if ran else "source_preflight")
                return "", checks
            yield SimpleNamespace(collect_validation_bundle=collect, collect_source_checks=collect_source_checks,
                                  _committed_identity=owner.collector._committed_identity)
        def verify_zip(*args):
            events.append("zip_verify")
            if defect == "zip": raise ValueError("synthetic_zip_failure")
            return real_zip(*args)
        real_copy = owner.copy_companion
        def copy(source, destination):
            name = next(k for k, p in companions.items() if p == destination)
            events.append("deliver_" + name)
            self.assertEqual(sum(args[:2] == ("worktree", "add") for _, args in calls),
                             sum(args[:2] == ("worktree", "remove") for _, args in calls))
            self.assertIn("zip_verify", events)
            self.assertEqual(events[events.index("zip_verify") + 1], "preservation_check")
            zip_hash = owner.sha256(output)
            if defect == "copy_" + name:
                destination.write_bytes(b"partial failed copy")
                raise OSError("synthetic_companion_copy_failure:" + name)
            real_copy(source, destination)
            self.assertEqual(owner.sha256(output), zip_hash)
        real_ltsep_preserve = owner.verify_ltsep_preservation
        def ltsep_preserve(*args):
            if preflight_only: events.append("ltsep_preservation_check")
            observe("installed_ltsep")
            if defect == "final_ltsep": raise ValueError("synthetic_final_ltsep_failure")
            return real_ltsep_preserve(*args)
        real_persist = owner.GateStatus._persist
        def persist(status, *, initial=False):
            if launcher_case == "storage" and status.record["status"] == "failed":
                raise OSError("synthetic private storage failure")
            if fail_status_at in (status.record["stage"], status.record["status"]) and (
                    status.record["stage"] in {"ordinary_checkout_preservation", "completion_markers"}):
                raise OSError("synthetic private storage failure")
            return real_persist(status, initial=initial)
        with ExitStack() as stack:
            stack.enter_context(patch.object(owner, "BASE_HEAD", base))
            if launcher_case is None:
                # Older tests exercise ordering, E1–E3 evidence and cleanup
                # independently of the launcher topology fixtures below.
                stack.enter_context(patch.object(owner, "packet_launcher_destinations",
                                                  return_value=({}, {"passed": True})))
            else:
                stack.enter_context(patch(__name__ + ".pages", launcher_fixture_pages))
                joint_d = launcher_case in {"merge_external_skim", "merge_volatile_skim", "joint_readonly_skim"}
                stack.enter_context(patch.dict(os.environ, {
                    "LT_ANALYSIS_ESTIMATOR": "joint_d" if joint_d else "legacy",
                    "LT_JOINT_D_ISOLATED_MERGE": "1" if launcher_case.startswith("merge_") else "0",
                }))
            if real_placement:
                pythonpath = os.pathsep.join(filter(None, (str(package.parent), os.environ.get("PYTHONPATH"))))
                hostile = {"PYTHONPATH": pythonpath, "GIT_DIR": str(ambient / "hostile-git"),
                           "GIT_INDEX_FILE": str(ambient / "hostile-index"),
                           "GIT_TRACE": str(ambient / "hostile-trace"), "GIT_OPTIONAL_LOCKS": "1",
                           "TMPDIR": str(ambient), "TEMP": str(ambient), "TMP": str(ambient)}
                stack.enter_context(patch.dict(os.environ, hostile))
                protected_targets = [repo, root, *repo.rglob("*")]
                for path in protected_targets:
                    mode = stat.S_IMODE(path.stat().st_mode)
                    path.chmod(mode & ~0o222)
                    stack.callback(path.chmod, mode)
                self.assertFalse(os.access(repo, os.W_OK))
                self.assertFalse(os.access(root, os.W_OK))
            for name, replacement in {"git": git, "CANDIDATES": candidates, "probe_paths": probes,
                    "verify_candidate_materialization": materialization, "stage_candidates": staging,
                    "lineage_preflight": lineage,
                    "prepare_runtime_overlay": lambda *args: ({}, {"baseline_paths": {}, "original_source_sha256": {}}),
                    "external_symlink_preflight": external, "run_analysis": run,
                    "verify_preservation": preserve, "verify_artifacts": verify,
                    "collector_source_preflight": source_checks, "collection_module": module,
                    "verify_zip": verify_zip, "copy_companion": copy,
                    "verify_ltsep_preservation": ltsep_preserve}.items():
                if not real_placement or name not in {"collector_source_preflight", "prepare_runtime_overlay", "probe_paths"}:
                    stack.enter_context(patch.object(owner, name, replacement))
            if fail_status_at is not None or launcher_case == "storage":
                stack.enter_context(patch.object(owner.GateStatus, "_persist", persist))
            if packet_edge is not None:
                class FixtureBlocked(Exception):
                    pass

                executable = Path(sys.executable).resolve()
                overlay = root / "overlay"
                imported = {"package_file": str(overlay / "ltsep/__init__.py"),
                            "pathing_file": str(overlay / "ltsep/pathing.py")}
                observed = {"host": {"python3_entry": owner.hashlib.sha256(executable.as_posix().encode()).hexdigest(),
                                    "python3_binary": "fixture-binary", "python": "fixture-runtime",
                                    "paths": "fixture-paths", "ltsep": "fixture-resolver"}}

                def verify_invocation(*args, original_status=None, **kwargs):
                    child_boundary = original_status is not None
                    events.append("packet_child_check" if child_boundary else "packet_entry_check")
                    if child_boundary:
                        record = json.loads(original_status.read_bytes())
                        self.assertFalse(record["analysis_started"])
                        self.assertFalse(record["execution_binding"]["child_environment_verified"])
                    else:
                        self.assertFalse(owner.accepted.gate_status_path(outdir, output).exists())
                        self.assertNotIn("candidate_staging", events)
                        self.assertFalse(any(args[0] == "worktree" for _, args in calls))
                    if packet_edge == ("child" if child_boundary else "entry"):
                        raise FixtureBlocked("production_execution_binding_mismatch:fixture")
                    if launcher_case == "protected_file":
                        kwargs["launcher_scope"]["protected"] = (("INPUT", output_leaf),)
                    if real_placement and not child_boundary:
                        entry = workflow.launcher_python()
                        _, runtime = workflow.python_runtime(entry, repo)
                        _, resolver = workflow.producer_resolver(entry, repo)
                        observed["host"] = {"python3_entry": workflow.sha(entry.as_posix().encode()),
                            "python3_binary": workflow.executable_digest(entry), "python": runtime,
                            "paths": workflow.execution_path_map_digest(owner.path_fields(repo, repo)),
                            "ltsep": resolver}
                    return ({"schema": owner.PACKET_EXECUTION_SCHEMA, "commit": source_commit,
                             "handoff_digest": "1" * 64, "execution_digest": "2" * 64,
                             "child_environment_verified": False}, observed,
                            (executable, repo, outdir, output, root / "materialization"), root / "volatile")

                def preserve_summary(protected, destinations):
                    events.append("packet_summary_preservation_check")
                    if packet_edge == "summary":
                        raise FixtureBlocked("production_input_aliases_writable_destination:ENVIRONMENT")

                verifier = SimpleNamespace(verify_owner_invocation=verify_invocation, Blocked=FixtureBlocked,
                    launcher_python=lambda e: executable, executable_digest=lambda p: "fixture-binary",
                    python_runtime=lambda *a, **k: (executable, "fixture-runtime"),
                    producer_resolver=lambda *a, **k: (
                        {"VOLATILEPATH": "redirected"} if packet_edge == "producer" else
                        {"VOLATILEPATH": str(root / "volatile")}, "fixture-resolver"),
                    execution_path_map_digest=lambda p: p.get("VOLATILEPATH", "fixture-paths"),
                    production_transport_inputs=lambda packet, environment: (packet, environment),
                    validate_writable_destinations=workflow.validate_writable_destinations,
                    require_protected_files_disjoint=preserve_summary,
                    sha=lambda data: owner.hashlib.sha256(data).hexdigest())
                invocation = {"verifier": verifier, "repo": repo, "transport": ("packet", "private", SHA),
                              "argv": [], "admitted": False}
                stack.enter_context(patch.object(owner, "packet_execution", return_value=invocation))
                if real_placement:
                    for name in ("launcher_python", "executable_digest", "python_runtime",
                                 "producer_resolver", "execution_path_map_digest"):
                        setattr(verifier, name, getattr(workflow, name))
                else:
                    stack.enter_context(patch.object(owner.shutil, "which", return_value=str(executable)))
                    stack.enter_context(patch.object(owner, "import_identity", return_value=imported))
                    stack.enter_context(patch.object(owner, "path_fields",
                        return_value={"VOLATILEPATH": str(root / "volatile")}))
                    stack.enter_context(patch.object(owner, "prepare_runtime_overlay", return_value=(
                        {}, {"baseline_paths": {}, "original_source_sha256": installed_before if resolver_changed else {},
                             "overlay_parent": str(overlay), "child_import_identity": imported,
                             "original_package_identity": imported})))
                if not shutil.rmtree.avoids_symlink_attacks:
                    # These tests own the disposable directories and exercise
                    # packet ordering. POSIX cleanup safety has separate fixtures.
                    @contextmanager
                    def fixture_worktree(repository, source, leaf, **kwargs):
                        path = root / ("h2-fixture-" + leaf) / leaf
                        path.parent.mkdir()
                        git(repository, "worktree", "add", "--detach", str(path), source)
                        with owner.preserve_failure_during_cleanup(
                                lambda: git(repository, "worktree", "remove", "--force", str(path))):
                            yield path
                    stack.enter_context(patch.object(owner, "owned_worktree", fixture_worktree))
                    @contextmanager
                    def fixture_workspace(repository, source, invocation):
                        with tempfile.TemporaryDirectory(dir=invocation["volatile"]) as workspace:
                            yield Path(workspace), Path(workspace), lambda: None
                    stack.enter_context(patch.object(owner, "packet_workspace", fixture_workspace))
                    @contextmanager
                    def fixture_profile(workspace, guard, profile):
                        with tempfile.TemporaryDirectory() as directory:
                            path = Path(directory) / "profile.json"
                            path.write_text(json.dumps(profile), encoding="utf-8")
                            yield path, lambda: None
                    stack.enter_context(patch.object(owner, "packet_collector_profile", fixture_profile))
            if preflight_only:
                # Explicit tripwires: even an ignored return value is forbidden.
                for name in ("run_analysis", "verify_completion", "verify_artifacts",
                             "collector_source_preflight", "collection_module",
                             "verify_zip", "deliver_evidence", "copy_companion", "artifact_names"):
                    stack.enter_context(patch.object(owner, name,
                        Mock(side_effect=AssertionError("preflight-only called " + name))))
            result = None
            try:
                if cli:
                    rc = owner.main(["--source-commit", source_commit, "--repo", str(repo),
                                     "--outdir", str(outdir), "--output", str(output),
                                     "--candidate-materialization-dir", str(root / "materialization")] +
                                    (["--lineage-preflight-only"] if preflight_only else []))
                    result = (owner.accepted.gate_status_path(outdir, output) if preflight_only else output) if rc == 0 else None
                else:
                    result = owner.execute_gate(repo, outdir, output, source_commit, root / "materialization",
                                                lineage_preflight_only=preflight_only)
            finally:
                if launcher_case is not None:
                    self.assertEqual(canary.read_bytes(), b"outside canary")
                    self.assertEqual(sorted(p.name for p in canary.parent.iterdir()), ["protected", "readonly"])
                    self.assertFalse((root / "volatile/new-skim").is_dir() and launcher_case == "missing_skim")
                    if launcher_case == "protected_file":
                        self.assertEqual(output_leaf.read_bytes(), b"declared input")
                    if launcher_case in {"merge_external_skim", "merge_volatile_skim", "joint_readonly_skim"}:
                        self.assertEqual(skim_file.read_bytes(), b"protected skim")
                if real_placement:
                    self.assertEqual(protected_inventory(), protected_bytes)
                    self.assertEqual(list(ambient.iterdir()), [ambient / "canary"])
                    self.assertEqual({k: os.environ[k] for k in hostile}, hostile)
                    workspaces = set((root / "volatile").glob("kaonlt-canonical-five-*"))
                    if defect == "replacement":
                        self.assertEqual(len(workspaces), 2)
                        foreign = next(iter(workspaces - {p for p in workspaces if p.name.endswith("-moved")}))
                        self.assertEqual((foreign / "foreign").read_bytes(), b"do not delete")
                    elif not fail_cleanup:
                        self.assertFalse(workspaces)
                    if result is not None:
                        self.assertEqual([role for role, _ in placements], ["source", "analysis", "source", "source"])
                        self.assertEqual(len({workspace for _, workspace in placements}), 1)
                if preflight_only:
                    self.assertFalse(ran)
                    self.assertFalse(output.exists())
                    adds = [args for _, args in calls if args[:2] == ("worktree", "add")]
                    removes = [args for _, args in calls if args[:2] == ("worktree", "remove")]
                    self.assertEqual(len(adds), len(removes))
                    self.assertTrue(all(not Path(args[-2]).exists() for args in adds))
                for cwd, args in calls:
                    self.assertNotIn(args[0], {"clean", "reset", "stash", "checkout"})
                    if args[:2] == ("worktree", "remove"):
                        self.assertEqual(args[2], "--force")
                        self.assertFalse(Path(args[-1]).is_relative_to(repo))
                if defect not in {"hash_changed"}:
                    self.assertEqual({name: (repo / name).read_bytes() for name in primary_bytes}, primary_bytes)
                if defect in {"branch", "head", "origin", "dirty"}:
                    self.assertFalse(any(args[0] == "worktree" for _, args in calls))
                    self.assertFalse(ran)
                if defect in {"analysis", "markers", "hash_changed", "status_changed", "stale", "missing", "candidate", "source_preflight", "path", "external"}:
                    self.assertNotIn("collection", events)
                if defect in {"path", "external"}: self.assertFalse(ran)
                if defect in {"materialization", "staging"} or (defect and defect.startswith("lineage_")):
                    self.assertFalse(ran)
                    self.assertNotIn("collection", events)
        return result, events, outdir

    @unittest.skipUnless(os.name == "posix" and shutil.rmtree.avoids_symlink_attacks and
                         os.geteuid() != 0, "requires unprivileged POSIX Git worktrees")
    def test_packet_launcher_destinations_real_posix_owner(self):
        cases = {
            "ordinary": None, "root_alias": None, "missing_skim": None,
            "skim_escape": "launcher_destination_invalid:skim_creation:outside_role_root",
            "prefix": "launcher_destination_invalid:skim_creation:outside_role_root",
            "main_escape": "launcher_destination_invalid:main_simc_outputs:resolved_target_mismatch",
            "log_escape": "launcher_destination_invalid:log_directory:outside_role_root",
            "missing_simc": "launcher_destination_invalid:main_simc_outputs:external_link_repair",
            "broken_simc": "launcher_destination_invalid:main_simc_outputs:unresolvable",
            "background_escape": "launcher_destination_invalid:worksim_directory:outside_role_root",
            "background_literal": "launcher_destination_invalid:background_simc_worksim:external_link_repair",
            "background_missing": "launcher_destination_invalid:background_simc_worksim:external_link_repair",
            "background_output_escape": "launcher_destination_invalid:background_output:outside_role_root",
            "leaf_alias": "launcher_destination_invalid:analysis_file:symlink_leaf",
            "hardlink": "launcher_destination_invalid:analysis_file:hardlink_leaf",
            "protected_file": "launcher_destination_invalid:analysis_file:protected_file",
            "retarget": "launcher_destination_changed:log_directory",
            "storage": "launcher_destination_invalid:main_simc_outputs:resolved_target_mismatch",
            "model_root_alias": "launcher_destination_invalid:simc_model:symlink_leaf",
            "model_hist_alias": "launcher_destination_invalid:simc_model:symlink_leaf",
            "hist_parent_rewrite": "launcher_destination_invalid:simc_model:hist_extension_rewrites_parent",
            "plot_parent_rewrite": "launcher_destination_invalid:analysis_file:plot_name_rewrites_parent",
            "model_hardlink": "launcher_destination_invalid:simc_model:hardlink_leaf",
            "model_archive_overlap": "launcher_destination_invalid:simc_model:protected_file",
            "model_combined_overlap": "launcher_destination_invalid:simc_model:protected_file",
            "model_readonly_archive": None,
            "model_retarget": "launcher_destination_changed:simc_model",
            "model_retarget_alias": "launcher_destination_invalid:simc_model:symlink_leaf",
            "support_alias": "launcher_destination_invalid:analysis_file:symlink_leaf",
            "merge_external_skim": "launcher_destination_invalid:skim_merge:input_deletion_authority_unbound",
            "merge_volatile_skim": "launcher_destination_invalid:skim_merge:input_deletion_authority_unbound",
            "joint_readonly_skim": None,
        }
        for case, reason in cases.items():
            with self.subTest(case=case), tempfile.TemporaryDirectory() as directory, \
                    redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as stderr:
                if case in {"hist_parent_rewrite", "plot_parent_rewrite"}:
                    parent = Path(directory) / ("fixture.root" if case == "hist_parent_rewrite" else "kaon_fixture")
                    parent.mkdir()
                    directory = str(parent)
                result, events, outdir = self.exercise(directory, cli=True, packet_edge="pass",
                    real_placement=True, launcher_case=case)
                record = json.loads((outdir / "fresh-gate-status.json").read_bytes())
                if reason is None:
                    self.assertIsNotNone(result, stderr.getvalue())
                    self.assertEqual(record["status"], "success")
                    self.assertIn("isolated_analysis", events)
                    self.assertIn("collection", events)
                else:
                    self.assertIsNone(result)
                    self.assertNotIn("isolated_analysis", events)
                    self.assertNotIn("collection", events)
                    self.assertFalse(record["analysis_started"])
                    expected_stage = ("launcher_write_recheck" if case in {"retarget", "model_retarget",
                                                                            "model_retarget_alias"}
                                      else "launcher_write_preflight")
                    self.assertEqual(record["stage"], expected_stage)
                    self.assertIn("; stage=" + expected_stage, stderr.getvalue())
                    self.assertIn(reason.split(":")[0] + ":value_error:", stderr.getvalue())
                    self.assertNotIn(directory, stderr.getvalue())
                    if case == "storage":
                        self.assertIn("owner_status_write_failed", stderr.getvalue())
                        self.assertIn("durable update unconfirmed", stderr.getvalue())
                        self.assertIsNone(record["failure_reason"])
                    else:
                        self.assertEqual(record["status"], "failed")
                        self.assertEqual(record["failure_reason"], reason)

    @unittest.skipUnless(os.name == "posix" and shutil.rmtree.avoids_symlink_attacks and
                         os.geteuid() != 0, "requires unprivileged POSIX Git worktrees")
    def test_real_packet_workspace_with_readonly_checkout(self):
        cases = (
            (None, "pass", None, False, None),
            (None, "entry", None, False, "production_execution_binding_mismatch"),
            (None, "child", None, False, "production_execution_binding_mismatch"),
            ("clone", "pass", None, False, "synthetic_clone_failure"),
            ("setup", "pass", None, False, "synthetic_setup_failure"),
            ("analysis", "pass", None, False, "analysis_failed"),
            ("collector", "pass", None, False, "collection_failed"),
            (None, "pass", ValueError("synthetic child failure"), True, "analysis_child_exception"),
            ("replacement", "pass", None, False, "analysis_child_exception"),
        )
        for defect, edge, child_error, fail_cleanup, expected in cases:
            with self.subTest(defect=defect, edge=edge, fail_cleanup=fail_cleanup), \
                    tempfile.TemporaryDirectory() as directory, redirect_stdout(io.StringIO()), \
                    redirect_stderr(io.StringIO()) as stderr:
                result, _, outdir = self.exercise(directory, defect, cli=True, packet_edge=edge,
                    child_error=child_error, fail_cleanup=fail_cleanup, real_placement=True)
                status = outdir / "fresh-gate-status.json"
                if expected is None:
                    self.assertTrue(result.is_file(), stderr.getvalue())
                    self.assertEqual(json.loads(status.read_bytes())["status"], "success")
                else:
                    self.assertIsNone(result)
                    self.assertFalse((outdir.parents[1] / "fresh-gate-status.json").exists())
                    if edge == "entry":
                        self.assertFalse(status.exists())
                        self.assertIn(expected, stderr.getvalue())
                    else:
                        record = json.loads(status.read_bytes())
                        self.assertEqual(record["status"], "failed")
                        self.assertEqual(record["failure_reason"].partition(":")[0], expected)
                        if fail_cleanup or defect == "replacement":
                            self.assertIn("cleanup_exception", record["child_boundary"])

    @unittest.skipUnless(shutil.rmtree.avoids_symlink_attacks, "POSIX workspace identity guards")
    def test_packet_workspace_revalidates_volatile_before_each_distinct_attempt(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            repo = root / "ordinary"
            repo.mkdir()
            volatile = root / "volatile"
            volatile.mkdir()
            alias = root / "alias"
            alias.symlink_to(volatile, target_is_directory=True)
            owner.git(repo, "init", "-q")
            owner.git(repo, "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid",
                      "commit", "--allow-empty", "-qm", "fixture")
            source = owner.git(repo, "rev-parse", "HEAD")
            invocation = {"volatile": volatile, "volatile_identity": owner.directory_identity(volatile)}
            with patch.object(owner, "BASE_HEAD", source), patch.object(owner, "path_fields",
                    return_value={"VOLATILEPATH": str(alias)}):
                attempts = []
                for _ in range(2):
                    with owner.packet_workspace(repo, source, invocation) as (private, scratch, _):
                        attempts.append(private.parent)
                        self.assertEqual(scratch.parent, private.parent)
                    self.assertFalse(attempts[-1].exists())
                self.assertNotEqual(*attempts)
                unrelated = root / "unrelated"
                unrelated.mkdir()
                alias.unlink()
                alias.symlink_to(unrelated, target_is_directory=True)
                for removed in (False, True):
                    if removed:
                        volatile.rmdir()
                    with patch.object(owner.tempfile, "mkdtemp") as create, \
                            self.assertRaisesRegex(ValueError, "production_approved_volatile_root_changed"), \
                            owner.packet_workspace(repo, source, invocation):
                        self.fail("invalid volatile yielded a workspace")
                    create.assert_not_called()
                self.assertEqual(list(unrelated.iterdir()), [])

    def test_packet_git_preflight_preserves_writable_stale_index(self):
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)
            owner.git(repo, "init", "-q")
            source = repo / "fixture"
            source.write_bytes(b"fixture\n")
            owner.git(repo, "add", "fixture")
            owner.git(repo, "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid",
                      "commit", "-qm", "fixture")
            index = repo / ".git/index"
            before = index.read_bytes()
            later = time.time_ns() + 10_000_000_000
            os.utime(source, ns=(later, later))

            @owner.packet_git_environment
            def read_only_checks(*, packet_invocation):
                self.assertEqual(owner.git(repo, "diff", "--check", "HEAD"), "")
                self.assertEqual(owner.git(repo, "status", "--porcelain=v1"), "")

            read_only_checks(packet_invocation={})
            self.assertEqual(index.read_bytes(), before)

    @unittest.skipUnless(os.name == "posix", "POSIX exclusive profile and directory identity")
    def test_packet_profile_refuses_occupied_entries(self):
        for kind in ("file", "symlink", "hardlink"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as directory:
                workspace = Path(directory).resolve()
                canary = workspace / "canary"
                canary.write_bytes(b"foreign bytes")
                real_mkdtemp = tempfile.mkdtemp

                def occupied(**options):
                    created = Path(real_mkdtemp(**options))
                    entry = created / "profile.json"
                    if kind == "file":
                        entry.write_bytes(b"foreign bytes")
                    elif kind == "symlink":
                        entry.symlink_to(canary)
                    else:
                        os.link(canary, entry)
                    return str(created)

                with patch.object(owner.tempfile, "mkdtemp", side_effect=occupied), \
                        self.assertRaises(owner.CleanupFailure) as failed, \
                        owner.packet_collector_profile(workspace, lambda: None, {}):
                    self.fail("occupied profile was yielded")
                self.assertIsInstance(failed.exception.primary, FileExistsError)
                entry, = workspace.glob("collector-profile-*/profile.json")
                self.assertEqual(entry.read_bytes(), b"foreign bytes")
                self.assertEqual(canary.read_bytes(), b"foreign bytes")
                self.assertEqual(entry.is_symlink(), kind == "symlink")
                if kind == "hardlink":
                    self.assertTrue(entry.samefile(canary))

    @unittest.skipUnless(os.name == "posix", "POSIX profile identity and retargeting")
    def test_packet_profile_preserves_retargeted_paths(self):
        for target in ("directory", "file"):
            with self.subTest(target=target), tempfile.TemporaryDirectory() as directory:
                workspace = Path(directory).resolve()
                with self.assertRaises(owner.CleanupFailure) as failed:
                    with owner.packet_collector_profile(workspace, lambda: None, {"live": True}) as (path, verify):
                        foreign = path.parent if target == "directory" else path
                        moved = foreign.with_name(foreign.name + "-moved")
                        foreign.rename(moved)
                        if target == "directory":
                            foreign.mkdir()
                        path.write_bytes(b"replacement")
                        verify()
                self.assertIn("collector_profile_" + target + "_changed", str(failed.exception.primary))
                self.assertEqual(path.read_bytes(), b"replacement")
                original = moved / path.name if target == "directory" else moved
                self.assertEqual(json.loads(original.read_bytes()), {"live": True})

    def test_pre_child_failure_publication_preserves_primary_and_actual_saved_bytes(self):
        cases = (
            ("materialization", "pass", False, "candidate_materialization_verification", "materialization_hash_mismatch"),
            ("materialization", "pass", True, "candidate_materialization_verification", "materialization_hash_mismatch"),
            ("source_preflight", "pass", True, "collector_source_preflight", "collector_source_check_failed"),
            (None, "child", True, "f6_3_lineage_preflight", "production_execution_binding_mismatch"),
            ("path", "pass", False, "path_isolation", "ltanapath_not_isolated"),
            ("path", "pass", True, "path_isolation", "ltanapath_not_isolated"),
            (None, "progress", False, "analysis", "owner_status_write_failed"),
        )
        for defect, edge, fail_final, stage, check in cases:
            with self.subTest(defect=defect, edge=edge, fail_final=fail_final), tempfile.TemporaryDirectory() as directory:
                root = Path(directory).resolve()
                canary = str(root / "private-dataset-canary")
                storage_canary = str(root / "private-storage-canary")
                actual_replace = os.replace
                last_bytes = []
                attempted = []

                def replace(source, target):
                    if not Path(source).name.startswith(".gate-status-"):
                        return actual_replace(source, target)
                    next_record = json.loads(Path(source).read_bytes())
                    attempted.append((next_record["stage"], next_record["status"]))
                    if (fail_final and next_record["status"] == "failed") or (
                            edge == "progress" and next_record["stage"] == "analysis"):
                        last_bytes.append(Path(target).read_bytes())
                        raise OSError(storage_canary)
                    return actual_replace(source, target)

                with patch.object(owner.os, "replace", side_effect=replace), \
                        patch.object(owner, "main", wraps=owner.main) as call, \
                        redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as stderr:
                    result, events, outdir = self.exercise(root, defect, cli=True,
                        packet_edge="pass" if edge == "progress" else edge, pre_child_canary=canary)
                self.assertEqual(call.call_count, 1)
                self.assertIsNone(result)
                self.assertEqual(stdout.getvalue(), "")
                status = outdir / "fresh-gate-status.json"
                raw = status.read_bytes()
                saved = json.loads(raw)
                self.assertNotIn("isolated_analysis", events)
                self.assertNotIn("collection", events)
                self.assertFalse(saved["analysis_started"])
                self.assertFalse(saved["analysis_completed"])
                self.assertFalse(saved["artifact_verification_completed"])
                self.assertFalse(saved["collection_completed"])
                self.assertFalse(saved["zip_verification_completed"])
                self.assertIsNone(saved.get("child_boundary"))
                self.assertFalse((root / "volatile/fresh.log").exists())
                self.assertFalse((root / "volatile/fresh.zip").exists())
                self.assertEqual(set(p.name for p in outdir.iterdir()), set(owner.CANDIDATES) | {status.name})
                self.assertEqual("attempted_cleanup" in events, defect == "path")
                terminal = stderr.getvalue()
                self.assertNotIn(str(root), terminal)
                self.assertNotIn("private-", terminal)
                lines = terminal.splitlines()
                self.assertTrue(lines[0].startswith("Canonical-five gate failed: " + check + ":"))
                self.assertEqual(lines[1:], ["Owner gate status: original artifact-root gate status"])
                self.assertIn("; stage=" + stage, lines[0])
                if defect == "path":
                    self.assertIn("; cleanup=pre_child_cleanup_failed:os_error:", lines[0])
                self.assertEqual("; storage=owner_status_write_failed:os_error:" in lines[0], fail_final)
                self.assertEqual("; durable update unconfirmed" in lines[0], fail_final or edge == "progress")
                if fail_final or edge == "progress":
                    self.assertEqual(last_bytes, [raw])
                    self.assertEqual(saved["status"], "running")
                    self.assertIsNone(saved["failure_reason"])
                    self.assertEqual(saved["stage"], "launcher_write_recheck" if edge == "progress" else stage)
                    self.assertEqual(attempted[-1], (stage, "running" if edge == "progress" else "failed"))
                else:
                    self.assertFalse(last_bytes)
                    self.assertEqual(saved["status"], "failed")
                    expected = check + (":" + canary if defect == "materialization" else "")
                    self.assertEqual(saved["failure_reason"], expected)
                terminal_path = root / "terminal.txt"
                terminal_path.write_text(terminal, encoding="utf-8")
                evidence = {"terminal": ["PRIVATE", terminal_path.name]}
                for include_status in (False, True):
                    if include_status:
                        evidence["status"] = ["PRIVATE", status.relative_to(root).as_posix()]
                    report = workflow.diagnose_result({"PRIVATE": str(root)}, evidence, owner=workflow.NATIVE_OWNER)
                    self.assertEqual(report["terminal_error"]["check"], check)
                    self.assertEqual(report["terminal_stage"], stage)
                    self.assertEqual(report["terminal_attribution"], "unestablished")
                    self.assertEqual(report["last_recorded_stage"], saved["stage"] if include_status else None)
                    if fail_final:
                        error = report["terminal_storage_error"]
                        self.assertEqual(error["check"], "owner_status_write_failed")
                        self.assertEqual(error["message_sha256"], workflow.sha(storage_canary.encode()))
                    if fail_final or edge == "progress":
                        self.assertIsNone(report["recorded_failure"])
                        self.assertIsNone(report["first_failed_check"])

    def test_pre_child_rejection_and_initial_exclusive_write_have_distinct_terminal_evidence(self):
        for defect, edge, initial, check in (
            ("dirty", "pass", None, "dirty_gate_source"),
            ("branch", "pass", None, "wrong_branch"),
            ("head", "pass", None, "wrong_head"),
            ("origin", "pass", None, "source_not_observed_pushed"),
            (None, "entry", None, "production_execution_binding_mismatch"),
            (None, "pass", "fresh", "initial_status_write_failed"),
            (None, "pass", "collision", "initial_status_collision"),
        ):
            with self.subTest(check=check), tempfile.TemporaryDirectory() as directory:
                root = Path(directory).resolve()
                actual_link = os.link
                sentinel = b"previous status is byte-exact"
                private = str(root / "private-initial-write")

                def link(source, target):
                    self.assertEqual(json.loads(Path(source).read_bytes())["stage"], "preflight")
                    if initial == "fresh":
                        raise OSError(private)
                    Path(target).write_bytes(sentinel)
                    return actual_link(source, target)

                with patch.object(owner.os, "link", side_effect=link) as publish, \
                        redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as stderr:
                    result, events, outdir = self.exercise(root, defect, cli=True, packet_edge=edge)
                self.assertIsNone(result)
                self.assertEqual(stdout.getvalue(), "")
                self.assertEqual(publish.call_count, int(initial is not None))
                self.assertEqual(events, ["packet_entry_check"])
                status = outdir / "fresh-gate-status.json"
                if initial == "collision":
                    self.assertEqual(status.read_bytes(), sentinel)
                else:
                    self.assertFalse(status.exists())
                self.assertFalse(any(outdir.glob(".gate-status-*")))
                terminal = stderr.getvalue()
                self.assertIn("Canonical-five gate failed: " + check + ":", terminal)
                self.assertNotIn(str(root), terminal)
                self.assertNotIn("testing/unreviewed.py", terminal)
                self.assertNotIn("Owner gate status:", terminal)
                self.assertIn("child not started", terminal)
                self.assertIn("Initial owner status publication failed" if initial else
                              "Packet invocation rejected before storage admission", terminal)
                detail = workflow.native_terminal_failure(terminal.splitlines()[0].split(": ", 1)[1])
                self.assertEqual(detail["terminal_error"]["check"], check)
                self.assertEqual(detail["terminal_stage"], "initial_status" if initial else "admission")

    def test_child_boundary_retains_first_failure_and_checks_both_preservations(self):
        for child in (0, 7, "raised", "interrupted"):
            for checkout, resolver in ((False, False), (True, False), (False, True), (True, True)):
                with self.subTest(child=child, checkout=checkout, resolver=resolver), \
                        tempfile.TemporaryDirectory() as root, redirect_stdout(io.StringIO()) as stdout, \
                        redirect_stderr(io.StringIO()) as stderr:
                    observations = []
                    error = (OSError("synthetic private child message") if child == "raised" else
                             KeyboardInterrupt() if child == "interrupted" else None)
                    result, events, outdir = self.exercise(
                        root, defect="status_changed" if checkout else None, cli=True, packet_edge="pass",
                        child_exit=child if error is None else None, child_error=error,
                        resolver_changed=resolver, boundary_observations=observations)
                    first = ({7: "analysis_failed", "raised": "analysis_child_exception",
                              "interrupted": "analysis_child_interrupted"}.get(child)
                             or ("ordinary_checkout_changed:porcelain" if checkout else
                                 "installed_ltsep_changed" if resolver else None))
                    roles = ["ordinary_checkout", "installed_ltsep"]
                    self.assertEqual([role for role, _ in observations[:2]], roles)
                    self.assertEqual(observations[0][1], observations[1][1])
                    checkpoint = observations[0][1]
                    status_path = outdir / "fresh-gate-status.json"
                    status = json.loads(status_path.read_bytes())
                    self.assertEqual(checkpoint["status"], "running")
                    self.assertEqual(checkpoint["stage"], "ordinary_checkout_preservation")
                    self.assertTrue(checkpoint["analysis_started"])
                    self.assertFalse(checkpoint["analysis_completed"])
                    self.assertEqual(checkpoint["child_boundary"]["checks"], [])
                    self.assertEqual(checkpoint["child_boundary"]["outcome"], "exited" if error is None else child)
                    self.assertEqual(checkpoint.get("analysis_returncode"), child if error is None else None)
                    self.assertEqual("analysis_returncode" in checkpoint, error is None)
                    for field in ("execution_binding", "source_commit", "expected_zip_path", "analysis_log_path"):
                        self.assertEqual(checkpoint[field], status[field])
                    self.assertEqual(status["failure_reason"], first)
                    if first is None:
                        self.assertIsNotNone(result)
                        self.assertTrue(status["analysis_completed"])
                        continue
                    self.assertIsNone(result)
                    self.assertEqual(stdout.getvalue(), "")
                    self.assertIn("Canonical-five gate failed: " + first, stderr.getvalue())
                    self.assertNotIn("synthetic private child message", stderr.getvalue())
                    self.assertEqual(len(observations), 2)
                    self.assertNotIn("five_setting_verify", events)
                    self.assertNotIn("collection", events)
                    self.assertFalse(status["analysis_completed"])
                    self.assertFalse((outdir / owner.SUMMARY).exists())
                    self.assertFalse(Path(status["expected_zip_path"]).exists())
                    report = workflow.diagnose_result({"PRIVATE": str(outdir)},
                        {"status": ("PRIVATE", status_path.name)}, owner=workflow.NATIVE_OWNER)
                    self.assertEqual(report["classification"], "failed")
                    self.assertEqual(report["child"]["outcome"], checkpoint["child_boundary"]["outcome"])
                    self.assertEqual(report["first_failed_stage"], "analysis" if child != 0 else
                                     "ordinary_checkout_preservation")
                    self.assertEqual(report["first_failed_check"], first.partition(":")[0])
                    self.assertEqual([row["role"] for row in report["preservation_errors"]],
                                     [role for role, failed in zip(roles, (checkout, resolver)) if failed])

    def test_child_boundary_storage_failure_and_cleanup_keep_earlier_outcome(self):
        for fail_at, child, cleanup in (("running", 0, False), ("running", 7, True),
                                        ("failed", 7, False), (None, 7, True)):
            with self.subTest(write=fail_at, child=child, cleanup=cleanup), \
                    tempfile.TemporaryDirectory() as root, redirect_stdout(io.StringIO()), \
                    redirect_stderr(io.StringIO()) as stderr:
                observations = []
                result, events, outdir = self.exercise(root, "status_changed", cli=True, packet_edge="pass",
                    child_exit=child, resolver_changed=True, boundary_observations=observations,
                    fail_status_at=fail_at, fail_cleanup=cleanup)
                self.assertIsNone(result)
                self.assertEqual([role for role, _ in observations], ["ordinary_checkout", "installed_ltsep"])
                self.assertNotIn("collection", events)
                status = json.loads((outdir / "fresh-gate-status.json").read_bytes())
                terminal = stderr.getvalue()
                self.assertIn("Canonical-five gate failed: " +
                              ("analysis_failed" if child == 7 else "owner_status_write_failed"), terminal)
                if fail_at:
                    self.assertIn("durable update unconfirmed", terminal)
                    self.assertIn("owner_status_write_failed:os_error:", terminal)
                    self.assertIn("ordinary_checkout_changed:porcelain, installed_ltsep_changed", terminal)
                    self.assertNotIn("synthetic private storage failure", terminal)
                    self.assertEqual(status["status"], "running")
                    self.assertIsNone(status["failure_reason"])
                    self.assertEqual(status.get("analysis_returncode"), 7 if fail_at == "failed" else None)
                else:
                    self.assertEqual(status["status"], "failed")
                    self.assertEqual(status["failure_reason"], "analysis_failed")
                    self.assertIn("cleanup_exception", status["child_boundary"])

    def test_child_zero_still_requires_markers_and_durable_preservation(self):
        for fail_at in (None, "completion_markers"):
            with self.subTest(write=fail_at), tempfile.TemporaryDirectory() as root, \
                    redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as stderr:
                result, events, outdir = self.exercise(root, "markers", cli=True, packet_edge="pass",
                                                        fail_status_at=fail_at)
                self.assertIsNone(result)
                self.assertNotIn("five_setting_verify", events)
                status_path = outdir / "fresh-gate-status.json"
                status = json.loads(status_path.read_bytes())
                self.assertEqual(status["analysis_returncode"], 0)
                self.assertFalse(status["analysis_completed"])
                if fail_at:
                    self.assertIn("durable update unconfirmed", stderr.getvalue())
                    self.assertEqual(status["stage"], "ordinary_checkout_preservation")
                    self.assertEqual(status["status"], "running")
                else:
                    report = workflow.diagnose_result({"PRIVATE": str(outdir)},
                        {"status": ("PRIVATE", status_path.name)}, owner=workflow.NATIVE_OWNER)
                    self.assertEqual(report["classification"], "failed")
                    self.assertEqual(report["first_failed_check"], "full_analysis_completion_missing")
                    self.assertEqual(report["first_failed_stage"], "completion_markers")
    def test_packet_bound_owner_checks_before_storage_and_again_before_stubbed_child(self):
        for edge in ("entry", "child", "producer", "summary", "pass"):
            with self.subTest(edge=edge), tempfile.TemporaryDirectory() as root, \
                    redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as stderr:
                result, events, outdir = self.exercise(root, cli=True, packet_edge=edge)
                status = outdir / "fresh-gate-status.json"
                self.assertEqual(events[0], "packet_entry_check")
                if edge == "entry":
                    self.assertIsNone(result)
                    self.assertFalse(status.exists())
                    self.assertNotIn("Owner gate status:", stderr.getvalue())
                    self.assertIn("child not started", stderr.getvalue())
                    self.assertNotIn("candidate_staging", events)
                else:
                    self.assertLess(events.index("lineage_preflight"), events.index("packet_child_check"))
                    record = json.loads(status.read_bytes())
                    blocked_child = edge in {"child", "producer"}
                    self.assertEqual(record["execution_binding"]["child_environment_verified"], not blocked_child)
                    self.assertEqual(record["analysis_started"], not blocked_child)
                    if blocked_child:
                        self.assertIsNone(result)
                        self.assertEqual(record["status"], "failed")
                        self.assertNotIn("isolated_analysis", events)
                        if edge == "producer":
                            self.assertEqual(record["failure_reason"], "production_child_producer_paths_changed")
                    elif edge == "summary":
                        self.assertIsNone(result)
                        self.assertEqual(record["status"], "failed")
                        self.assertIn("production_input_aliases_writable_destination:ENVIRONMENT", record["failure_reason"])
                        self.assertFalse((outdir / owner.SUMMARY).exists())
                        self.assertNotIn("collection", events)
                        self.assertLess(events.index("isolated_analysis"),
                                        events.index("packet_summary_preservation_check"))
                    else:
                        self.assertEqual(record["status"], "success")
                        self.assertLess(events.index("packet_child_check"), events.index("isolated_analysis"))

    @unittest.skipUnless(os.name == "posix", "POSIX destination alias fixture")
    def test_packet_summary_write_preserves_unrelated_hardlink_and_refuses_retargeting(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            volatile = root / "volatile"
            volatile.mkdir()
            packet, environment = root / "packet.zip", root / "environment.json"
            packet.write_bytes(b"packet")
            environment.write_bytes(b"environment")
            outside = root / "outside"
            outside.write_bytes(b"outside bytes")
            other = volatile / "other prior file"
            other.write_bytes(b"prior bytes")
            summary = volatile / owner.SUMMARY
            invocation = {"verifier": workflow, "volatile": volatile,
                          "transport": (packet, environment, "fixture")}
            os.link(other, summary)
            owner.write_packet_summary(summary, "new summary\n", invocation)
            self.assertEqual(summary.read_bytes(), b"new summary\n")
            self.assertEqual(other.read_bytes(), b"prior bytes")
            self.assertFalse(os.path.samefile(summary, other))
            summary.unlink()
            summary.symlink_to(other)
            original_check = workflow.require_protected_files_disjoint
            def retarget_after_first_check(protected, destinations):
                original_check(protected, destinations)
                summary.unlink()
                summary.symlink_to(outside)
            with patch.object(workflow, "require_protected_files_disjoint",
                              side_effect=retarget_after_first_check), \
                    self.assertRaisesRegex(workflow.Blocked, "production_destination_outside_volatile"):
                owner.write_packet_summary(summary, "must not escape", invocation)
            self.assertEqual(summary.resolve(), outside)
            self.assertEqual(outside.read_bytes(), b"outside bytes")
            self.assertEqual(other.read_bytes(), b"prior bytes")
            self.assertEqual(packet.read_bytes(), b"packet")
            self.assertEqual(environment.read_bytes(), b"environment")
            self.assertFalse(list(volatile.glob(".gate-summary-*")))
            summary.unlink()
            summary.mkdir()
            with self.assertRaisesRegex(workflow.Blocked, "production_destination_not_regular"):
                owner.write_packet_summary(summary, "must not replace a directory", invocation)
            self.assertEqual(list(summary.iterdir()), [])
            self.assertEqual(set(volatile.iterdir()), {other, summary})

    @unittest.skipUnless(os.name == "posix", "POSIX destination parent retargeting fixture")
    def test_packet_summary_refuses_retargeted_parent_before_creating_tempfile(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            volatile = root / "volatile"
            artifact = volatile / "artifact"
            artifact.mkdir(parents=True)
            outside = root / "outside"
            outside.mkdir()
            outside_summary = outside / owner.SUMMARY
            outside_summary.write_bytes(b"outside prior summary")
            packet, environment = root / "packet.zip", root / "environment.json"
            packet.write_bytes(b"packet")
            environment.write_bytes(b"environment")
            summary = artifact / owner.SUMMARY
            summary.write_bytes(b"original prior summary")
            invocation = {"verifier": workflow, "volatile": volatile,
                          "transport": (packet, environment, "fixture")}
            original_check = workflow.require_protected_files_disjoint
            moved = volatile / "moved"
            def retarget_after_first_check(protected, destinations):
                original_check(protected, destinations)
                artifact.rename(moved)
                artifact.symlink_to(outside, target_is_directory=True)
            with patch.object(workflow, "require_protected_files_disjoint",
                              side_effect=retarget_after_first_check), \
                    patch.object(owner.tempfile, "NamedTemporaryFile") as temporary, \
                    self.assertRaisesRegex(ValueError, "production_summary_parent_changed"):
                owner.write_packet_summary(summary, "must not escape", invocation)
            temporary.assert_not_called()
            self.assertEqual(outside_summary.read_bytes(), b"outside prior summary")
            self.assertEqual((moved / owner.SUMMARY).read_bytes(), b"original prior summary")
            self.assertEqual(set(outside.iterdir()), {outside_summary})
            self.assertEqual(set(moved.iterdir()), {moved / owner.SUMMARY})

    @unittest.skipUnless(os.name == "posix", "POSIX destination parent retargeting fixture")
    def test_packet_status_refuses_parent_retarget_before_creating_tempfile(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            volatile = root / "volatile"
            artifact = volatile / "artifact"
            outside = root / "outside"
            artifact.mkdir(parents=True)
            outside.mkdir()
            invocation = {"verifier": workflow, "volatile": volatile}
            status = owner.GateStatus(artifact, volatile / "fresh.zip", SHA,
                                      packet_invocation=invocation)
            prior = status.path.read_bytes()
            sentinel = outside / status.path.name
            sentinel.write_bytes(b"unrelated status")
            saved = artifact.with_name("saved")
            artifact.rename(saved)
            artifact.symlink_to(outside, target_is_directory=True)
            with patch.object(owner.accepted.tempfile, "NamedTemporaryFile") as temporary:
                with self.assertRaisesRegex(workflow.Blocked, "production_destination_outside_volatile:original_status"):
                    status.update("candidate_staging")
            temporary.assert_not_called()
            self.assertEqual((saved / status.path.name).read_bytes(), prior)
            self.assertEqual(sentinel.read_bytes(), b"unrelated status")
            self.assertEqual(list(outside.iterdir()), [sentinel])

    def test_partial_packet_transport_rejects_before_owner_storage(self):
        with tempfile.TemporaryDirectory() as root, patch.dict(os.environ, {"KAONLT_H2_PACKET": "fixture"},
                clear=True), patch.object(owner, "GateStatus") as status, redirect_stderr(io.StringIO()) as stderr:
            rc = owner.main(["--source-commit", SHA, "--repo", root, "--outdir", root,
                             "--output", str(Path(root) / "out.zip"),
                             "--candidate-materialization-dir", root])
            self.assertEqual(rc, 1)
            self.assertIn("production_invocation_transport_incomplete", stderr.getvalue())
            self.assertNotIn("Owner gate status:", stderr.getvalue())
            status.assert_not_called()
            self.assertEqual(list(Path(root).iterdir()), [])

    def test_packet_entry_cli_reports_real_digest_rejection_without_writing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            packet = root / "private-packet-canary"
            original = b"wrong packet transport digest fixture"
            packet.write_bytes(original)
            executable = [sys.executable, "-B", str(Path(owner.__file__).resolve())]
            argv = ["--source-commit", SHA, "--outdir", str(root), "--output", str(root / "fresh.zip"),
                    "--candidate-materialization-dir", str(root)]
            verifier = workflow.sha((ROOT / "tools/kaonlt_workflow.py").read_bytes())
            transport = dict(os.environ, KAONLT_H2_PACKET=str(packet),
                             KAONLT_H2_ENVIRONMENT=str(root / "private-environment-canary"),
                             KAONLT_H2_EXPECTED="0" * 64 + "." + verifier)
            for options, environment, check in (
                (argv, transport, "production_invocation_packet_mismatch"),
                (argv + [str(root / "private-argument-canary")], transport,
                 "production_invocation_arguments_invalid"),
                (argv, {k: v for k, v in transport.items() if k != "KAONLT_H2_EXPECTED"},
                 "production_invocation_transport_incomplete"),
            ):
                with self.subTest(check=check):
                    result = subprocess.run(executable + options, env=environment, capture_output=True,
                                            text=True, timeout=30)
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stdout, "")
                    lines = result.stderr.splitlines()
                    self.assertEqual(lines[1:], ["Packet invocation rejected before storage admission; child not started."])
                    self.assertTrue(lines[0].startswith("Canonical-five gate failed: " + check + ":"))
                    self.assertNotIn("private-", result.stderr)
                    self.assertNotIn(str(root), result.stderr)
                    self.assertEqual(list(root.iterdir()), [packet])
                    self.assertEqual(packet.read_bytes(), original)

    def test_packet_loader_checks_local_verifier_bytes_before_import(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "tools/kaonlt_workflow.py"
            source.parent.mkdir()
            raw = b"marker = 'verified local module'\n"
            source.write_bytes(raw)
            transport = {"KAONLT_H2_PACKET": "fixture-packet", "KAONLT_H2_ENVIRONMENT": "fixture-env",
                         "KAONLT_H2_EXPECTED": "a" * 64 + "." + owner.hashlib.sha256(raw).hexdigest()}
            with patch.object(owner, "__file__", str(root / "testing/owner.py")), \
                    patch.dict(os.environ, transport, clear=True):
                self.assertEqual(owner.packet_execution([])["verifier"].marker, "verified local module")
                source.write_bytes(b"raise AssertionError('unexpected verifier import')\n")
                with self.assertRaisesRegex(ValueError, "production_local_verifier_changed"):
                    owner.packet_execution([])

    def materialization_fixture(self, root):
        directory = root / "materialization"; directory.mkdir()
        f1 = [{"alias": k, "setting_id": k, "source_file_sha256": v,
               "setting": {"kinematic_token": owner.KINEMATIC}} for k,v in owner.F1_SHA256.items()]
        comparison = {"schema_version": "method_a_current_baseline_authority_comparison/v1",
            "non_authoritative": True, "accepted_file_sha256": owner.HISTORICAL_INPUT_SHA256,
            "candidate_serialized_sha256": {}, "diagnostic_f3_authority_override": deepcopy(owner.F3_RECONSTRUCTION),
            "f1_inputs": f1, "summary": dict(owner.SCIENTIFIC_GATE)}
        payloads, pins, outputs = {}, {}, {}
        for stage, body_name, fpkey in (("f2","representation","representation_fingerprint"),
                ("f3","acceptance_map","map_fingerprint"),("f4","correction","correction_fingerprint")):
            fp = owner.CANDIDATE_FINGERPRINTS[stage]
            body = {"fingerprint": fp[fpkey]}
            if stage == "f3": body["algorithm_fingerprint"] = fp["algorithm_fingerprint"]
            if stage == "f4":
                body.update({"f3_source_file_sha256": "pending", **{"f3_"+k:v for k,v in owner.CANDIDATE_FINGERPRINTS["f3"].items()}})
            payloads[stage] = {"non_authoritative": True, "artifact_fingerprint": fp["artifact_fingerprint"], body_name: body}
            if stage == "f4": body["f3_source_file_sha256"] = pins["f3"]
            path = directory / owner.MATERIALIZATION_NAMES[stage]
            path.write_text(json.dumps(payloads[stage]),encoding="utf-8"); pins[stage] = owner.sha256(path)
            outputs[stage] = {"basename": path.name, "raw_sha256": pins[stage], "non_authoritative": True, **fp}
            if stage == "f4": outputs[stage].update({k:v for k,v in body.items() if k.startswith("f3_")})
        comparison["candidate_serialized_sha256"] = {k:pins[k] for k in ("f2","f3")}
        comparison["diagnostic_f3_authority_override"][owner.KINEMATIC]["source_file_sha256"] = pins["f3"]
        path = directory / owner.MATERIALIZATION_NAMES["comparison"]
        path.write_text(json.dumps(comparison),encoding="utf-8"); pins["comparison"] = owner.sha256(path)
        manifest = {"schema_version": "method_a_current_baseline_authority_materialization/v1",
            "source_head": owner.MATERIALIZATION_HEAD, "kinematic_token": owner.KINEMATIC,
            "complete": True, "errors": [], "non_authoritative": True,
            "accepted_authority_mutated": False, "production_objects_mutated": False,
            "production_application_performed": False, "method_a_promoted": False,
            "accepted_inputs": {k:{"raw_sha256":v} for k,v in owner.HISTORICAL_INPUT_SHA256.items()},
            "comparison_input": {"raw_sha256": pins["comparison"],"copied_output_raw_sha256": pins["comparison"],
                "copied_output_basename": path.name,"schema_version": comparison["schema_version"]},
            "current_f1_inputs": deepcopy(f1), "scientific_gate": dict(owner.SCIENTIFIC_GATE),
            "candidate_outputs": outputs, "diagnostic_f3_authority_override": {"accepted_authority": False,
                "purpose": "diagnostic_candidate_construction_only", "record": comparison["diagnostic_f3_authority_override"]}}
        path = directory / owner.MATERIALIZATION_NAMES["manifest"]
        path.write_text(json.dumps(manifest),encoding="utf-8"); pins["manifest"] = owner.sha256(path)
        return directory, pins, manifest, comparison

    def materialization_patches(self, pins):
        stack = ExitStack()
        stack.enter_context(patch.object(owner,"MATERIALIZATION_SHA256",pins))
        stack.enter_context(patch.object(owner,"CANDIDATES",{owner.MATERIALIZATION_NAMES[k]:pins[k] for k in ("f2","f3","f4")}))
        authority = deepcopy(owner.F3_RECONSTRUCTION)
        authority[owner.KINEMATIC]["source_file_sha256"] = pins["f3"]
        stack.enter_context(patch.object(owner,"F3_RECONSTRUCTION",authority))
        return stack

    def test_fresh_candidate_mapping_is_independent_of_historical_owner(self):
        self.assertEqual(owner.CANDIDATES, {
            owner.MATERIALIZATION_NAMES["f2"]: owner.MATERIALIZATION_SHA256["f2"],
            owner.MATERIALIZATION_PREFIX+"acceptance-map-current-baseline-candidate.json": "c5b86452b790ecbaf5b8f0df05da67efa2fa92aab157b12b153ed7e491a38228",
            owner.MATERIALIZATION_PREFIX+"parent-preserving-correction-current-baseline-candidate.json": "79e7ceda7221cbeeead4ed5bc306b0e0e670741a27beaa980e22349c555e96d7"})
        self.assertEqual(owner.accepted.CANDIDATES, {
            owner.MATERIALIZATION_NAMES["f3"]: "eeb480d9b7ddffab1e97c7f9f27c3099d0780c2bbb4d42a0ee68c077a5752b3d",
            owner.MATERIALIZATION_NAMES["f4"]: "1d545924eba89c7f9ffa28028e307aca9b434a89beec06863cf2893887b6b902"})
        self.assertIsNot(owner.CANDIDATES, owner.accepted.CANDIDATES)

    def test_reviewed_materialization_verifies_and_stages_exact_f2_f3_f4(self):
        for previous in ("absent","old","fresh","unknown"):
            with self.subTest(previous=previous), tempfile.TemporaryDirectory() as d:
                root=Path(d); directory,pins,manifest,comparison=self.materialization_fixture(root)
                outdir=root/"output";outdir.mkdir()
                original={p.name:p.read_bytes() for p in directory.iterdir()}
                old={}
                for k in ("f2","f3","f4"):
                    name=owner.MATERIALIZATION_NAMES[k]; target=outdir/name
                    if previous in {"old","unknown"}: target.write_bytes(b"known-old" if previous=="old" else b"unknown")
                    if previous=="fresh" or (previous=="old" and k=="f2"): target.write_bytes((directory/name).read_bytes())
                    if k != "f2": old[name]=__import__("hashlib").sha256(b"known-old").hexdigest()
                with self.materialization_patches(pins), patch.object(owner.accepted,"CANDIDATES",old):
                    verification=owner.verify_candidate_materialization(directory)
                    self.assertTrue(verification["passed"])
                    if previous=="unknown":
                        with self.assertRaisesRegex(ValueError,"unknown_candidate_target"):
                            owner.stage_candidates(directory,outdir,verification)
                        self.assertTrue(all(p.read_bytes()==b"unknown" for p in outdir.iterdir()))
                    else:
                        with patch.object(owner.os,"replace", wraps=os.replace) as replace:
                            installed=owner.stage_candidates(directory,outdir,verification)
                        self.assertEqual(replace.call_count,0 if previous=="fresh" else 2 if previous=="old" else 3)
                        self.assertEqual({p.name for p in outdir.iterdir()},set(owner.CANDIDATES))
                        for row in installed["files"]:
                            target=Path(row["path"])
                            self.assertEqual(target.read_bytes(),original[target.name])
                            self.assertEqual(row["action"], "no-op" if previous=="old" and target.name==owner.MATERIALIZATION_NAMES["f2"] else {"absent":"installed","old":"replaced","fresh":"no-op"}[previous])
                self.assertEqual({p.name:p.read_bytes() for p in directory.iterdir()},original)

    def test_materialization_rejects_bad_hashes_and_semantics(self):
        mutations=(
            ("source",lambda m:m.update(source_head="b"*40)),
            ("gate",lambda m:m["scientific_gate"].update(f3_scientific_payload_match=False)),
            ("f1",lambda m:m["current_f1_inputs"][0].update(source_file_sha256="b"*64)),
            ("f3",lambda m:m["candidate_outputs"]["f3"].update(map_fingerprint="b"*64)),
            ("f4",lambda m:m["candidate_outputs"]["f4"].update(artifact_fingerprint="b"*64)),
            ("history",lambda m:m["accepted_inputs"]["f2"].update(raw_sha256="b"*64)),
            ("sentinel",lambda m:m["diagnostic_f3_authority_override"]["record"][owner.KINEMATIC].update(farm_source_head="b"*40)))
        for key in owner.MATERIALIZATION_NAMES:
            with self.subTest(hash=key), tempfile.TemporaryDirectory() as d:
                directory,pins,manifest,comparison=self.materialization_fixture(Path(d))
                (directory/owner.MATERIALIZATION_NAMES[key]).write_bytes(b"wrong")
                with self.materialization_patches(pins), self.assertRaisesRegex(ValueError,"hash_mismatch"):
                    owner.verify_candidate_materialization(directory)
        for label,change in mutations:
            with self.subTest(semantic=label), tempfile.TemporaryDirectory() as d:
                directory,pins,manifest,comparison=self.materialization_fixture(Path(d))
                change(manifest);path=directory/owner.MATERIALIZATION_NAMES["manifest"]
                path.write_text(json.dumps(manifest),encoding="utf-8");pins["manifest"]=owner.sha256(path)
                with self.materialization_patches(pins), self.assertRaises(ValueError):
                    owner.verify_candidate_materialization(directory)

    def test_f2_predecessor_policy_is_one_exact_staging_only_identity(self):
        predecessor = "182433ccd2d13d3f7af80b963e69190ad8f2eb4e295c8216b36585e8ee7409b2"
        name = owner.MATERIALIZATION_NAMES["f2"]
        self.assertEqual(owner.RECOGNIZED_STAGING_PREDECESSORS, {name: predecessor})
        self.assertEqual(owner.CANDIDATES[name],
                         "2fa715b2b5c2d5077e38416fb9eceb814e013e72f308c43526fddff36ddd962e")
        self.assertNotIn(predecessor, owner.MATERIALIZATION_SHA256.values())
        self.assertNotIn(predecessor, owner.CANDIDATES.values())
        self.assertNotIn(predecessor, owner.HISTORICAL_INPUT_SHA256.values())
        self.assertNotIn(predecessor, owner.accepted.CANDIDATES.values())

    def test_observed_f2_predecessor_replaced_with_real_copy_and_final_hash(self):
        # Observed farm bytes are not local. Mock only the pre-existing target's
        # planning/recheck hashes; synthetic reviewed sources, temporary copies
        # and final destinations use the real hash reader and fixture pins.
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            directory, pins, _, _ = self.materialization_fixture(root)
            outdir = root / "output"; outdir.mkdir()
            name = owner.MATERIALIZATION_NAMES["f2"]
            target = outdir / name
            marker = b"synthetic predecessor; not the observed farm bytes"
            target.write_bytes(marker)
            predecessor = owner.RECOGNIZED_STAGING_PREDECESSORS[name]
            real_sha = owner.sha256
            predecessor_reads = []
            original = {p.name: p.read_bytes() for p in directory.iterdir()}
            def observed_hash(path):
                if Path(path) == target and target.read_bytes() == marker:
                    predecessor_reads.append(str(path))
                    return predecessor
                return real_sha(path)
            status = Mock()
            with self.materialization_patches(pins), patch.object(owner, "sha256", side_effect=observed_hash), \
                    patch.object(owner.os, "replace", wraps=os.replace) as replace:
                verification = owner.verify_candidate_materialization(directory)
                result = owner.stage_candidates(directory, outdir, verification, status=status)
            self.assertTrue(result["passed"])
            self.assertEqual(len(predecessor_reads), 2)
            self.assertEqual(replace.call_count, 3)
            self.assertEqual(result["files"][0], {"path": str(target),
                "before_sha256": predecessor, "after_sha256": pins["f2"], "action": "replaced"})
            self.assertEqual([r["action"] for r in result["files"]], ["replaced", "installed", "installed"])
            self.assertEqual(status.update.call_args.kwargs["candidate_installation"]["files"], result["files"])
            for stage in ("f2", "f3", "f4"):
                destination = outdir / owner.MATERIALIZATION_NAMES[stage]
                self.assertEqual(destination.read_bytes(), original[destination.name])
                self.assertEqual(real_sha(destination), pins[stage])
            self.assertEqual({p.name: p.read_bytes() for p in directory.iterdir()}, original)

    def test_other_f2_hashes_still_fail_before_any_replacement(self):
        predecessor = owner.RECOGNIZED_STAGING_PREDECESSORS[owner.MATERIALIZATION_NAMES["f2"]]
        for unknown in (predecessor[:-1] + "3", "0" * 64,
                        owner.HISTORICAL_INPUT_SHA256["f2"],
                        owner.accepted.CANDIDATES[owner.MATERIALIZATION_NAMES["f3"]]):
            with self.subTest(hash=unknown), tempfile.TemporaryDirectory() as d:
                root = Path(d)
                directory, pins, _, _ = self.materialization_fixture(root)
                outdir = root / "output"; outdir.mkdir()
                target = outdir / owner.MATERIALIZATION_NAMES["f2"]
                target.write_bytes(b"unknown synthetic target")
                real_sha = owner.sha256
                def unknown_hash(path):
                    return unknown if Path(path) == target else real_sha(path)
                with self.materialization_patches(pins), patch.object(owner, "sha256", side_effect=unknown_hash), \
                        patch.object(owner.os, "replace") as replace:
                    verification = owner.verify_candidate_materialization(directory)
                    with self.assertRaisesRegex(ValueError, "unknown_candidate_target:" + target.name):
                        owner.stage_candidates(directory, outdir, verification)
                replace.assert_not_called()
                self.assertEqual(list(outdir.iterdir()), [target])
                self.assertEqual(target.read_bytes(), b"unknown synthetic target")

    def test_staging_rejects_changed_source_without_replacement(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            directory, pins, _, _ = self.materialization_fixture(root)
            outdir = root / "output"; outdir.mkdir()
            with self.materialization_patches(pins), patch.object(owner.os, "replace") as replace:
                verification = owner.verify_candidate_materialization(directory)
                source = directory / owner.MATERIALIZATION_NAMES["f2"]
                source.write_bytes(source.read_bytes() + b"changed")
                with self.assertRaisesRegex(ValueError, "materialization_source_changed:" + source.name):
                    owner.stage_candidates(directory, outdir, verification)
            replace.assert_not_called()
            self.assertEqual(list(outdir.iterdir()), [])

    def test_predecessor_target_change_during_copy_prevents_replacement(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            directory, pins, _, _ = self.materialization_fixture(root)
            outdir = root / "output"; outdir.mkdir()
            target = outdir / owner.MATERIALIZATION_NAMES["f2"]
            target.write_bytes(b"synthetic predecessor")
            real_sha = owner.sha256
            reads = []
            def observed_then_changed(path):
                if Path(path) == target:
                    reads.append(str(path))
                    if len(reads) == 1:
                        return owner.RECOGNIZED_STAGING_PREDECESSORS[target.name]
                    target.write_bytes(b"concurrent change")
                return real_sha(path)
            with self.materialization_patches(pins), patch.object(owner, "sha256", side_effect=observed_then_changed), \
                    patch.object(owner.os, "replace") as replace:
                verification = owner.verify_candidate_materialization(directory)
                with self.assertRaisesRegex(ValueError, "candidate_target_changed_during_staging"):
                    owner.stage_candidates(directory, outdir, verification)
            replace.assert_not_called()
            self.assertEqual(len(reads), 2)
            self.assertEqual(list(outdir.iterdir()), [target])
            self.assertEqual(target.read_bytes(), b"concurrent change")

    def test_staging_rejects_symlink_nonfile_and_source_target_alias(self):
        for defect in ("symlink", "nonfile", "alias"):
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as d:
                root = Path(d)
                directory, pins, _, _ = self.materialization_fixture(root)
                original = {p.name: p.read_bytes() for p in directory.iterdir()}
                outdir = root / "output"; outdir.mkdir()
                target = outdir / owner.MATERIALIZATION_NAMES["f2"]
                if defect == "symlink": target.symlink_to(directory / target.name)
                if defect == "nonfile": target.mkdir()
                if defect == "alias": outdir = directory
                reason = {"symlink": "candidate_source_target_alias", "nonfile": "candidate_target_not_file",
                          "alias": "candidate_destination_inside_materialization"}[defect]
                with self.materialization_patches(pins), patch.object(owner.os, "replace") as replace:
                    verification = owner.verify_candidate_materialization(directory)
                    with self.assertRaisesRegex(ValueError, reason):
                        owner.stage_candidates(directory, outdir, verification)
                replace.assert_not_called()
                self.assertEqual({p.name: p.read_bytes() for p in directory.iterdir()}, original)

    def test_real_five_setting_lineage_preflight_loads_files_and_reconstructs_f4(self):
        from testing import test_f6_3_parallel_full_procedure_method_a as scientific
        fixture=type("LocalLineageFixture",(scientific.CandidateLineageTests,),{})
        fixture.setUpClass()
        module=scientific.f63
        with tempfile.TemporaryDirectory() as d:
            outdir=Path(d); paths=module.accepted_f6_3_artifact_paths(outdir,owner.KINEMATIC)
            hashes={}
            for artifact in fixture.artifacts:
                setting=artifact["setting"]
                sid=setting["phi_setting"]+"-"+setting["epsilon_filename_token"]
                path=Path(paths["f1"][sid]);path.write_text(json.dumps(artifact,sort_keys=True),encoding="utf-8")
                hashes[sid]=owner.sha256(path)
            f2=scientific.f2.build_pion_hgcer_method_a_acceptance_representation_artifact(fixture.artifacts,input_file_hashes=hashes,input_paths={})
            Path(paths["f2"]).write_bytes(module._writer_bytes(f2))
            f2sha=owner.sha256(Path(paths["f2"]))
            f2authority={"source_file_sha256":f2sha,"representation_fingerprint":f2["representation"]["fingerprint"],"artifact_fingerprint":f2["artifact_fingerprint"]}
            f3=scientific.f3_builder.build_pion_hgcer_method_a_acceptance_map_artifact(fixture.artifacts,f2,f1_input_file_hashes=hashes,f2_input_file_sha256=f2sha,input_paths={})
            Path(paths["f3"]).write_text(json.dumps(f3,sort_keys=True),encoding="utf-8")
            f3sha=owner.sha256(Path(paths["f3"]))
            f3authority=scientific.f5_fixtures.f4_fixtures._authority(f3,f3sha)
            f3authority[owner.KINEMATIC]["farm_source_head"]="0"*40
            f4=scientific.f4.build_pion_hgcer_method_a_parent_preserving_correction_artifact(
                fixture.artifacts,f3,f1_input_file_hashes=hashes,f3_input_file_sha256=f3sha,
                accepted_f3_runtime_authority_by_kinematic=f3authority,input_paths={})
            Path(paths["f4"]).write_text(json.dumps(f4,sort_keys=True),encoding="utf-8")
            f4sha=owner.sha256(Path(paths["f4"]))
            f4authority={owner.KINEMATIC:{"source_file_sha256":f4sha,
                "correction_fingerprint":f4["correction"]["fingerprint"],
                "artifact_fingerprint":f4["artifact_fingerprint"],"farm_source_head":owner.MATERIALIZATION_HEAD,
                "f1_source_file_sha256":hashes,**{k:f4["correction"][k] for k in
                    ("f3_source_file_sha256","f3_map_fingerprint","f3_algorithm_fingerprint","f3_artifact_fingerprint")}}}
            before={p.name:p.read_bytes() for p in outdir.iterdir()}
            def real_lineage(*args):
                # The outer orchestration fixture owns different synthetic
                # candidate bytes; restore this calculator fixture's identities.
                with patch.object(owner,"CANDIDATES",{
                        Path(paths["f2"]).name:f2sha,Path(paths["f3"]).name:f3sha,Path(paths["f4"]).name:f4sha}):
                    return owner.validate_candidate_lineage(outdir,module)
            with patch.object(owner,"F1_SHA256",hashes), patch.object(owner,"CANDIDATES",{
                    Path(paths["f2"]).name:f2sha,Path(paths["f3"]).name:f3sha,Path(paths["f4"]).name:f4sha}), \
                 patch.object(module,"F6_3_CANDIDATE_F1_SOURCE_FILE_SHA256",hashes), \
                 patch.object(module,"F6_3_CANDIDATE_F2_AUTHORITY",f2authority), \
                 patch.object(module,"F6_3_CANDIDATE_F3_RECONSTRUCTION_AUTHORITY_BY_KINEMATIC",f3authority), \
                 patch.object(module,"F6_3_CANDIDATE_F4_VALIDATION_AUTHORITY_BY_KINEMATIC",f4authority), \
                 patch.object(module,"reconstruct_transient_factor_map",wraps=module.reconstruct_transient_factor_map) as reconstruct:
                result=owner.validate_candidate_lineage(outdir,module)
                self.assertTrue(result["passed"]);self.assertEqual(reconstruct.call_count,5)
                self.assertEqual([r["setting_id"] for r in result["settings"]],list(hashes))
                self.assertTrue(all(r["factor_count"]>0 and r["f4_shared_reproduction_passed"] for r in result["settings"]))
                self.assertEqual(result["observed_sha256"],{**hashes,"f2":f2sha,"f3":f3sha,"f4":f4sha})
                with tempfile.TemporaryDirectory() as flow:
                    receipt, events, _ = self.exercise(flow, lineage_override=real_lineage,
                                                       preflight_only=True)
                    transferred = json.loads(receipt.read_text())
                    self.assertEqual(reconstruct.call_count, 10)
                    self.assertEqual(transferred["f6_3_lineage_preflight"], result)
                    self.assertFalse(transferred["analysis_started"])
                    self.assertEqual(transferred["status"], "success")
                    self.assertEqual(events, ["materialization_verify", "candidate_staging",
                        "lineage_preflight", "preservation_check", "ltsep_preservation_check"])
                self.assertTrue(all(r["scientific_equivalence_mode"] == "exact-lineage"
                                    for r in result["settings"]))
                original_f1 = {sid: Path(path).read_bytes() for sid, path in paths["f1"].items()}
                first_sid = next(iter(paths["f1"]))
                Path(paths["f1"][first_sid]).write_bytes(original_f1[first_sid] + b" ")
                mixed = owner.validate_candidate_lineage(outdir, module)
                self.assertTrue(all(r["scientific_equivalence_mode"] == "equivalent-new-lineage"
                                    for r in mixed["settings"]))
                self.assertEqual({sid for sid in hashes if
                    mixed["observed_f1_source_file_sha256"][sid] != hashes[sid]}, {first_sid})
                # Serialization alone changes every raw hash without changing
                # any scientific object; the real bridge rebuilds all stages.
                for sid, path in paths["f1"].items():
                    Path(path).write_bytes(original_f1[sid] + b"\n ")
                observed = {sid: owner.sha256(Path(path)) for sid, path in paths["f1"].items()}
                regenerated = owner.validate_candidate_lineage(outdir, module)
                self.assertTrue(all(observed[sid] != hashes[sid] for sid in hashes))
                self.assertEqual(regenerated["reviewed_f1_source_file_sha256"], hashes)
                self.assertEqual(regenerated["observed_f1_source_file_sha256"], observed)
                for record in regenerated["settings"]:
                    self.assertEqual(record["scientific_equivalence_mode"], "equivalent-new-lineage")
                    provenance = record["provenance"]
                    self.assertEqual(provenance["accepted_f1_source_file_sha256"], observed)
                    self.assertEqual(provenance["current_runtime_lineage"]["f1_source_file_sha256"], observed)
                    self.assertEqual(provenance["reviewed_candidate"]["f1_source_file_sha256"], hashes)
                    self.assertTrue(all(provenance["scientific_equivalence"][stage] ==
                        {"passed": True, "first_mismatch_path": None} for stage in ("f2", "f3", "f4")))
                for preflight_only in (False, True):
                    with tempfile.TemporaryDirectory() as flow:
                        receipt, _, flow_outdir = self.exercise(flow, lineage_override=real_lineage,
                                                               preflight_only=preflight_only)
                        status_path = receipt if preflight_only else flow_outdir / "fresh-gate-status.json"
                        self.assertEqual(json.loads(status_path.read_text())["f6_3_lineage_preflight"], regenerated)
                real = module.reconstruct_transient_factor_map
                def reject_in_both_modes(reason):
                    with self.assertRaisesRegex(Exception, reason):
                        owner.validate_candidate_lineage(outdir, module)
                    for preflight_only in (False, True):
                        with tempfile.TemporaryDirectory() as flow:
                            with self.assertRaisesRegex(Exception, reason):
                                self.exercise(flow, lineage_override=real_lineage, preflight_only=preflight_only)
                            status = json.loads((Path(flow) / "volatile/OUTPUT/Analysis/KaonLT/fresh-gate-status.json").read_text())
                            self.assertFalse(status["analysis_started"])
                # Tamper only with returned evidence after real reconstruction;
                # never patch scientific acceptance or builder results.
                def altered(decision):
                    def reconstruct_result(*args, **kwargs):
                        factors, provenance, rows = real(*args, **kwargs)
                        decision(factors, provenance, rows)
                        return factors, provenance, rows
                    return reconstruct_result
                manipulations = (
                    ("factor_parent_inventory_invalid", lambda f,p,r: r[next(iter(r))].update(t_index=99)),
                    ("setting_provenance_invalid", lambda f,p,r: p.update(transient_factor_identity_fingerprint="a"*64)),
                    ("setting_provenance_invalid", lambda f,p,r: p.update(accepted_f1_source_file_sha256=hashes)),
                    ("roles_provenance_invalid", lambda f,p,r: p["reviewed_candidate"].update(f1_source_file_sha256=observed)),
                    ("roles_provenance_invalid", lambda f,p,r: p["current_runtime_lineage"].update(f1_source_file_sha256=hashes)),
                    ("roles_provenance_invalid", lambda f,p,r: p["current_runtime_lineage"].pop("f3")),
                    ("scientific_equivalence_invalid", lambda f,p,r: p["scientific_equivalence"].update(mode="exact-lineage")),
                    ("scientific_equivalence_invalid", lambda f,p,r: p["scientific_equivalence"].update(schema_version="stale")),
                    ("scientific_equivalence_invalid", lambda f,p,r: p["scientific_equivalence"].update(provenance_exclusions={})),
                    ("scientific_equivalence_invalid", lambda f,p,r: p["scientific_equivalence"]["f2"].update(first_mismatch_path="science")),
                    ("scientific_equivalence_invalid", lambda f,p,r: p["scientific_equivalence"]["f4"].update(passed=False)),
                    ("scientific_equivalence_invalid", lambda f,p,r: p["scientific_equivalence"]["f3"].update(passed=1)),
                )
                for reason, manipulation in manipulations:
                    with self.subTest(reason=reason), patch.object(module, "reconstruct_transient_factor_map",
                            side_effect=altered(manipulation)):
                        reject_in_both_modes(reason)
                for sid, path in paths["f1"].items():
                    Path(path).write_bytes(original_f1[sid])
                first_sid = next(iter(paths["f1"]))
                first_path = Path(paths["f1"][first_sid])
                # A fully resealed scientific change is distinct from a raw
                # serialization change and must fail the first exact stage.
                changed = json.loads(original_f1[first_sid])
                changed["contract"]["method_a_training_records"][0]["SHMS_delta"] += 0.5
                scientific.f5_fixtures.f1_fixtures._seal_f1_artifact(changed)
                scientific.f3_builder._validate_f1_artifacts([changed] + fixture.artifacts[1:])
                first_path.write_bytes(module._writer_bytes(changed))
                reject_in_both_modes("f6_3_scientific_equivalence_mismatch:f2:")
                for malformed in (b'{"x":1,"x":2}', b'{"x":NaN}', b'{}'):
                    first_path.write_bytes(malformed)
                    reject_in_both_modes("f6_3_")
                first_path.unlink()
                reject_in_both_modes("accepted_artifact_load_failed")
                first_path.write_bytes(original_f1[first_sid])
                duplicate_sid = list(paths["f1"])[1]
                first_path.write_bytes(original_f1[duplicate_sid])
                reject_in_both_modes("f1_setting_duplicate")
                first_path.write_bytes(original_f1[first_sid])
                for inventory in (dict(list(paths["f1"].items())[1:]),
                                  {**paths["f1"], "Right-lowe": str(first_path)}):
                    with patch.object(module, "accepted_f6_3_artifact_paths",
                                      return_value={**paths, "f1": inventory}):
                        reject_in_both_modes("f1_path_inventory_invalid")
                loader = module.load_accepted_f6_3_authority
                for bad in ("", "g"*64, None):
                    def bad_hashes(*args, **kwargs):
                        loaded = loader(*args, **kwargs)
                        return (*loaded[:-1], {**loaded[-1], first_sid: bad})
                    with patch.object(module, "load_accepted_f6_3_authority", side_effect=bad_hashes):
                        reject_in_both_modes("lineage_f1_hash_inventory_invalid")
                for key in ("f2","f3","f4"):
                    path=Path(paths[key] if key in {"f2","f3","f4"} else paths["f1"][key])
                    original=path.read_bytes();path.write_bytes(original+b" ")
                    with self.subTest(hash=key),self.assertRaisesRegex(ValueError,"lineage_.*identity_mismatch"):
                        owner.validate_candidate_lineage(outdir,module)
                    for preflight_only in (False, True):
                        with tempfile.TemporaryDirectory() as flow, self.assertRaisesRegex(ValueError,"lineage_.*identity_mismatch"):
                            self.exercise(flow,"lineage_"+key, lineage_override=real_lineage, preflight_only=preflight_only)
                    path.write_bytes(original)
                invalid=deepcopy(f4authority);invalid[owner.KINEMATIC]["correction_fingerprint"]="b"*64
                with patch.object(module,"F6_3_CANDIDATE_F4_VALIDATION_AUTHORITY_BY_KINEMATIC",invalid),self.assertRaises(Exception):
                    owner.validate_candidate_lineage(outdir,module)
                for preflight_only in (False, True):
                    with patch.object(module,"F6_3_CANDIDATE_F4_VALIDATION_AUTHORITY_BY_KINEMATIC",invalid), tempfile.TemporaryDirectory() as flow, self.assertRaises(Exception):
                        self.exercise(flow,"lineage_authority",lineage_override=real_lineage, preflight_only=preflight_only)
                for preflight_only in (False, True):
                    with patch.object(scientific.f4,"build_pion_hgcer_method_a_parent_preserving_correction_with_review_data",side_effect=ValueError("synthetic_reconstruction_failure")), tempfile.TemporaryDirectory() as flow, self.assertRaisesRegex(Exception,"synthetic_reconstruction_failure"):
                        self.exercise(flow,"lineage_reconstruction",lineage_override=real_lineage, preflight_only=preflight_only)
                real=module.reconstruct_transient_factor_map
                def wrong_setting(*args,**kwargs):
                    factors,provenance,rows=real(*args,**kwargs)
                    provenance["selected_setting_id"]="Right-lowe"
                    return factors,provenance,rows
                with patch.object(module,"reconstruct_transient_factor_map",side_effect=wrong_setting), \
                        self.assertRaisesRegex(ValueError,"setting_provenance_invalid"):
                    owner.validate_candidate_lineage(outdir,module)
                for preflight_only in (False, True):
                    with patch.object(module,"reconstruct_transient_factor_map",side_effect=wrong_setting), tempfile.TemporaryDirectory() as flow, self.assertRaisesRegex(ValueError,"setting_provenance_invalid"):
                        self.exercise(flow,"lineage_setting",lineage_override=real_lineage, preflight_only=preflight_only)
                for value in (None, 0.0, -1.0, float("nan")):
                    def invalid_factors(*args, **kwargs):
                        factors, provenance, rows = real(*args, **kwargs)
                        if value is None: factors = {}
                        else: factors[next(iter(factors))] = value
                        return factors, provenance, rows
                    for preflight_only in (False, True):
                        with self.subTest(factor=value), patch.object(module,"reconstruct_transient_factor_map",side_effect=invalid_factors), tempfile.TemporaryDirectory() as flow, self.assertRaisesRegex(ValueError,"factor_population_invalid"):
                            self.exercise(flow,"lineage_setting",lineage_override=real_lineage, preflight_only=preflight_only)
                for key in ("accepted_f4_correction_fingerprint", "accepted_f4_artifact_fingerprint"):
                    def incomplete_provenance(*args, **kwargs):
                        factors, provenance, rows = real(*args, **kwargs)
                        provenance.pop(key)
                        return factors, provenance, rows
                    for preflight_only in (False, True):
                        with self.subTest(missing=key), patch.object(module,"reconstruct_transient_factor_map",side_effect=incomplete_provenance), tempfile.TemporaryDirectory() as flow, self.assertRaisesRegex(ValueError,"setting_provenance_invalid"):
                            self.exercise(flow,"lineage_setting",lineage_override=real_lineage, preflight_only=preflight_only)
            self.assertEqual({p.name:p.read_bytes() for p in outdir.iterdir()},before)


    def test_materialization_staging_and_all_lineage_failures_prevent_analysis(self):
        for defect in ("materialization","staging","lineage_f1","lineage_f3","lineage_f4",
                       "lineage_reconstruction","lineage_authority","lineage_setting"):
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as d:
                with self.assertRaisesRegex(ValueError,"synthetic_"):
                    self.exercise(d,defect)
                status=json.loads((Path(d)/"volatile/OUTPUT/Analysis/KaonLT/fresh-gate-status.json").read_text())
                self.assertEqual(status["status"],"failed")
                self.assertFalse(status["analysis_started"])

    def test_preflight_only_cli_returns_final_receipt_without_full_run_operations(self):
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(io.StringIO()) as stdout:
            receipt, events, outdir = self.exercise(directory, cli=True, preflight_only=True)
            self.assertEqual(stdout.getvalue(), receipt.as_posix() + "\n")
            status = json.loads(receipt.read_text())
            self.assertEqual(status["source_commit"], SHA)
            self.assertEqual(status["mode"], "lineage-preflight-only")
            self.assertIn("not canonical-five runtime validation", status["role"])
            self.assertFalse(status["canonical_five_runtime_validation"])
            self.assertFalse(status["analysis_started"])
            self.assertTrue(status["candidate_materialization"]["passed"])
            self.assertTrue(status["candidate_installation"]["passed"])
            self.assertTrue(status["f6_3_lineage_preflight"]["f4_shared_reproduction_passed"])
            self.assertTrue(status["worktree_cleanup_completed"])
            self.assertTrue(status["final_ordinary_checkout_preservation"]["passed"])
            self.assertTrue(status["final_installed_ltsep_preservation"]["passed"])
            self.assertEqual(events, ["materialization_verify", "candidate_staging",
                "lineage_preflight", "preservation_check", "ltsep_preservation_check"])
            self.assertEqual({p.name for p in outdir.iterdir()},
                             set(owner.CANDIDATES) | {receipt.name})
            for flag in ("analysis_completed", "artifact_verification_completed",
                         "collection_completed", "zip_verification_completed"):
                self.assertFalse(status[flag])

    def test_preflight_only_fails_closed_including_final_preservation(self):
        for defect in ("materialization", "staging", "path", "external", "lineage_f1",
                       "lineage_f3", "lineage_f4", "lineage_reconstruction",
                       "lineage_authority", "lineage_setting",
                       "final_preservation", "final_ltsep"):
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as directory:
                with self.assertRaises(ValueError):
                    self.exercise(directory, defect, preflight_only=True)
                status = json.loads((Path(directory) /
                    "volatile/OUTPUT/Analysis/KaonLT/fresh-gate-status.json").read_text())
                self.assertEqual(status["status"], "failed")
                self.assertFalse(status["analysis_started"])
                self.assertEqual(status["mode"], "lineage-preflight-only")

    def test_success_real_generic_collection_order_and_zip(self):
        with tempfile.TemporaryDirectory() as directory:
            output, events, outdir = self.exercise(directory)
            self.assertEqual(events, ["materialization_verify", "source_preflight", "candidate_staging",
                "lineage_preflight", "isolated_analysis", "preservation_check",
                "five_setting_verify", "collection", "source_recheck", "preservation_check",
                "zip_verify", "preservation_check", "deliver_log", "deliver_run_summary", "deliver_gate_status"])
            with zipfile.ZipFile(output) as archive:
                manifest = json.loads(archive.read("manifest.json"))
                self.assertTrue(manifest["complete"])
                self.assertEqual(len(manifest["settings"]), 5)
                self.assertEqual(manifest["requested_settings"], list(owner.CANONICAL_SETTINGS))
                self.assertEqual(set(manifest["global_artifacts"]),
                                 {"candidate_f2", "candidate_f3", "candidate_f4", "run_summary"})
            status = json.loads((outdir / "fresh-gate-status.json").read_text())
            self.assertEqual(status["status"], "success")
            self.assertEqual(status["zip_identity"]["sha256"], owner.sha256(output))
            self.assertTrue(status["worktree_cleanup_completed"])
            self.assertTrue(status["final_ordinary_checkout_preservation"]["passed"])
            self.assertTrue(status["final_installed_ltsep_preservation"]["passed"])
            summary = json.loads((outdir / owner.SUMMARY).read_text())
            self.assertEqual(len(summary["ordinary_checkout_before"]["farm_local_sha256"]), 2)
            self.assertTrue(summary["ordinary_checkout_before"]["porcelain"])
            self.assertTrue(summary["ordinary_checkout_preservation"]["passed"])
            self.assertTrue(summary["candidate_materialization"]["passed"])
            self.assertTrue(summary["candidate_installation"]["passed"])
            self.assertEqual(set(summary["candidate_sha256"]), set(owner.CANDIDATES))
            self.assertIn(owner.MATERIALIZATION_NAMES["f2"], summary["candidate_sha256"])
            self.assertTrue(summary["f6_3_lineage_preflight"]["passed"])
            self.assertEqual((output.parent / "fresh-gate-status.json").read_bytes(),
                             (outdir / "fresh-gate-status.json").read_bytes())
            for name, source in (("log", outdir / "fresh.log"), ("run_summary", outdir / owner.SUMMARY)):
                identity = status["companion_evidence"][name]
                delivered = Path(identity["path"])
                self.assertEqual(delivered.parent, output.parent)
                self.assertEqual(delivered.read_bytes(), source.read_bytes())
                self.assertEqual(identity["sha256"], owner.sha256(delivered))
                self.assertEqual(identity["bytes"], delivered.stat().st_size)
            self.assertEqual(status["delivered_gate_status_path"], str(output.parent / "fresh-gate-status.json"))

    def test_one_command_delivers_complete_evidence_without_followup(self):
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(io.StringIO()) as stdout:
            output, events, outdir = self.exercise(directory, cli=True)
            self.assertEqual(stdout.getvalue(), output.as_posix() + "\n")
            self.assertEqual({p.name for p in output.parent.iterdir() if p.is_file()},
                             {"fresh.zip", "fresh.log", "fresh-run-summary.json", "fresh-gate-status.json"})
            status = json.loads((output.parent / "fresh-gate-status.json").read_text())
            self.assertEqual(status["status"], "success")
            self.assertEqual(status["zip_identity"]["sha256"], owner.sha256(output))
            self.assertEqual(events[-1], "deliver_gate_status")

    def test_existing_companions_fail_closed(self):
        for name in ("log", "run_summary", "gate_status"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory:
                with self.assertRaisesRegex(ValueError, "companion_destination_exists"):
                    self.exercise(directory, "existing_" + name)
                root = Path(directory)
                status = json.loads((root / "volatile/OUTPUT/Analysis/KaonLT/fresh-gate-status.json").read_text())
                self.assertEqual(status["status"], "failed")
                existing = {"log": "fresh.log", "run_summary": "fresh-run-summary.json",
                            "gate_status": "fresh-gate-status.json"}[name]
                self.assertEqual((root / existing).read_bytes(), b"earlier attempt")

    def test_companion_copy_failures_return_failure_with_failed_source_status(self):
        for name in ("log", "run_summary", "gate_status"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory, \
                    redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()):
                result, events, outdir = self.exercise(directory, "copy_" + name, cli=True)
                self.assertIsNone(result)
                self.assertEqual(stdout.getvalue(), "")
                status = json.loads((outdir / "fresh-gate-status.json").read_text())
                self.assertEqual(status["status"], "failed")
                self.assertIn("synthetic_companion_copy_failure", status["failure_reason"])

    def test_companion_copy_exclusively_refuses_existing_destination(self):
        with tempfile.TemporaryDirectory() as directory:
            source, destination = Path(directory) / "source", Path(directory) / "destination"
            source.write_bytes(b"new attempt"); destination.write_bytes(b"old attempt")
            with self.assertRaises(FileExistsError): owner.copy_companion(source, destination)
            self.assertEqual(destination.read_bytes(), b"old attempt")

    def test_failure_gates_stop_and_persist(self):
        for defect, reason in (("branch", "wrong_branch"), ("head", "wrong_head"), ("origin", "not_observed_pushed"),
            ("dirty", "dirty_gate_source"), ("analysis", "analysis_failed"), ("markers", "completion_missing"),
            ("hash_changed", "ordinary_checkout_changed:farm_local_sha256"),
            ("status_changed", "ordinary_checkout_changed:porcelain"), ("stale", "artifact_stale"),
            ("missing", "artifact_missing"), ("candidate", "candidate_identity_mismatch"),
            ("source_preflight", "synthetic_source_failure"), ("collector", "collection_failed"), ("zip", "synthetic_zip_failure")):
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as directory:
                with self.assertRaisesRegex(ValueError, reason): self.exercise(directory, defect)
                status = json.loads((Path(directory) / "volatile/OUTPUT/Analysis/KaonLT/fresh-gate-status.json").read_text())
                self.assertEqual(status["status"], "failed")
                self.assertIn(reason.split(":")[0], status["failure_reason"])

    def test_isolation_and_external_failures_block_before_analysis(self):
        for defect, reason in (("path", "ltanapath_not_isolated"),
                              ("external", "background_simc_worksim_would_mutate")):
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as directory:
                with self.assertRaisesRegex(ValueError, reason): self.exercise(directory, defect)

    def test_completion_requires_both_markers_and_zero(self):
        with tempfile.TemporaryDirectory() as directory:
            log = Path(directory) / "analysis.log"
            for text, code in (("Low Epsilon Completed!", 0), ("High Epsilon Completed!", 0),
                               ("Low Epsilon Completed!\nHigh Epsilon Completed!", 1)):
                log.write_text(text)
                with self.assertRaises(ValueError): owner.verify_completion(log, code)

    def test_r1_completion_and_delivery_use_bounded_binary_reads(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            log, summary, output = (root / name for name in ("analysis.log", "summary.json", "return.zip"))
            delivered = root / "return.log"
            summary.write_bytes(b"{}\n")
            low, high, debug = owner.COMPLETION_MARKERS
            chunk = 1024 * 1024
            raw = b"\xff" * (chunk - 4) + low
            raw += b"\x80" * (2 * chunk - len(raw) - 2) + high
            log.write_bytes(raw)
            open_path, hash_file = Path.open, owner.sha256
            requests = []

            @contextmanager
            def bounded_path(path, *args, **kwargs):
                with open_path(path, *args, **kwargs) as stream:
                    if path in (log, delivered) and args and "r" in args[0]:
                        self.assertEqual(args[0], "rb")
                        read = stream.read

                        def bounded(size=-1):
                            self.assertTrue(0 < size <= chunk)
                            requests.append(size)
                            return read(size)

                        stream.read = bounded
                    yield stream

            def non_log_hash(path):
                self.assertNotIn(path, (log, delivered))
                return hash_file(path)

            status = Mock(path=root / "status.json")
            status.path.write_bytes(b"original status\n")
            with patch.object(Path, "open", bounded_path), patch.object(owner, "sha256", non_log_hash):
                completed = owner.verify_completion(log, 0)
                self.assertEqual(completed[0], {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)})
                owner.deliver_evidence(status, log, summary, output, completed)
                raw += b"A" * (3 * chunk - len(raw) - 1) + debug
                log.write_bytes(raw)
                with self.assertRaisesRegex(ValueError, "debug_analysis_not_canonical_five"):
                    owner.verify_completion(log, 0)
                log.unlink()
                with self.assertRaisesRegex(ValueError, "analysis_failed"):
                    owner.verify_completion(log, 17)
            self.assertEqual(max(requests), chunk)
            self.assertEqual(delivered.stat().st_size, completed[0]["bytes"])

    def test_r1_delivery_rejects_replacement_and_mutation_without_success_status(self):
        for defect in ("replacement", "mutation"):
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                log, summary, output = (root / name for name in ("analysis.log", "summary.json", "return.zip"))
                raw = b"\n".join(owner.COMPLETION_MARKERS[:2])
                log.write_bytes(raw)
                summary.write_bytes(b"{}\n")
                completed = owner.verify_completion(log, 0)
                status = Mock(path=root / "status.json")
                copy = owner.copy_companion
                if defect == "replacement":
                    replacement = root / "replacement"
                    replacement.write_bytes(raw)
                    replacement.replace(log)

                def mutate(source, destination):
                    copy(source, destination)
                    if source == log:
                        source.write_bytes(raw + b"modified")

                with patch.object(owner, "copy_companion", mutate), \
                     self.assertRaisesRegex(ValueError, "analysis_log_changed"):
                    owner.deliver_evidence(status, log, summary, output, completed)
                self.assertFalse((root / "return-gate-status.json").exists())
                self.assertFalse(any(call.args == ("complete",) for call in status.update.call_args_list))

    def test_main_stdout_is_only_zip_on_success(self):
        for failure in (False, True):
            stdout, stderr = io.StringIO(), io.StringIO()
            with patch.object(owner, "execute_gate", side_effect=ValueError("failed") if failure else None,
                              return_value=Path("/fresh.zip")), redirect_stdout(stdout), redirect_stderr(stderr):
                rc = owner.main(["--source-commit", SHA, "--outdir", "artifacts", "--output", "fresh.zip",
                                 "--candidate-materialization-dir", "materialization"])
            self.assertEqual(rc, 1 if failure else 0)
            self.assertEqual(stdout.getvalue(), "" if failure else "/fresh.zip\n")


if __name__ == "__main__":
    unittest.main()
