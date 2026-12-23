#!/usr/bin/env python3
"""Portable handoffs, exact retained-file collection, and reviewed owner invocation.

Standard library only. Reviews are supplied attestations, not authenticated
identities. Integrity/readiness checks do not confer scientific admission.
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import importlib.util
from io import BytesIO
import json
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import shutil
import stat
import subprocess
import sys
import tempfile
import zipfile
import zlib


SCHEMA = "kaonlt_workflow/v1"
DIAGNOSTIC_ARCHIVE_SCHEMA = "kaonlt_workflow_diagnostic_archive/v1"
DIAGNOSTIC_FILES = ("status", "terminal", "log", "bundle", "run-summary")
DIAGNOSTIC_MEMBERS = {kind: "original/" + kind for kind in DIAGNOSTIC_FILES}
DIAGNOSTIC_RECORDS = {"diagnostic.json", "report.json"}
DIAGNOSTIC_PRIVACY = "Private diagnostic evidence. Keep outside public repository storage."
DIAGNOSTIC_METADATA_LIMIT = 32 * 1024 * 1024
DIAGNOSTIC_METADATA_KINDS = {"status", "terminal", "run-summary"}
CORE = ("AGENTS.md", "docs/memory/CURRENT.md", "docs/memory/MEMORY.md",
        "docs/memory/handoffs/CURRENT_HANDOFF.md", "docs/memory/USER.md")
CONTROLS = ("tools/kaonlt_workflow.py", "tools/check_memory_health.py",
            "tools/update_memory_manifest.py", "docs/memory/manifest.json", ".gitattributes")
REVIEW_CHECKS = {
    "work_review": {"inputs", "procedure", "result_limits"},
    "user_approval": {"requested_operation", "scope"},
    "diff_review": {"actual_diff", "complete_additions", "source_chain", "local_checks"},
    "evidence_review": {"owner_success", "provenance", "payload", "presentation"},
}
ROLES = re.compile(r"[A-Z][A-Z0-9_]*\Z")
HEX40 = re.compile(r"[0-9a-f]{40}\Z")
HEX64 = re.compile(r"[0-9a-f]{64}\Z")

NATIVE_OWNER = "testing/run_e8_4_fix5_canonical_five_plot_gate.py"
NATIVE_HELPER = "testing/run_e8_4_fix5_left_lowe_plot_gate.py"
NATIVE_COLLECTOR = "testing/collect_pion_hgcer_validation_bundle.py"
NATIVE_STATUS_SCHEMA = "e8_4_fix5_canonical_five_owner_gate_status/v1"
DIRECT_OWNER = "testing/run_joint_d_production_gate.py"
DIRECT_STATUS_SCHEMA = "joint_d_production_owner/v1"
E82_OWNER = "testing/run_e8_2_canonical_five_baseline_yield_gate.py"
NATIVE_COMMAND = ["./run_Prod_Analysis.sh", "4p4", "2p74"]
EXECUTION_SCHEMA = "kaonlt_native_invocation/v1"
EXECUTION_TRANSPORT = ("KAONLT_H2_PACKET", "KAONLT_H2_ENVIRONMENT", "KAONLT_H2_EXPECTED")
EXECUTION_DEPENDENCIES = ("farm_env/print_ltsep_path_fields.py", "farm_env/ltsep_paths.py")
EXECUTION_PATH_FIELDS = ("VOLATILEPATH", "ANALYSISPATH", "HCANAPATH", "REPLAYPATH",
    "UTILPATH", "PACKAGEPATH", "OUTPATH", "ROOTPATH", "SKIMPATH", "REPORTPATH", "CUTPATH",
    "PARAMPATH", "SCRIPTPATH", "ANATYPE", "USER", "HOST", "SIMCPATH", "LTANAPATH")
PYTHON_PROBE = (
    "import json,sys,os; print(json.dumps({'executable':sys.executable,"
    "'prefix':sys.prefix,'base_prefix':sys.base_prefix,'version':sys.version,"
    "'implementation':sys.implementation.name,'search':sys.path[1:]}))"
)
PRODUCER_RESOLVER_PROBE = """
import inspect
import json
import os
import sys

# Supply the script directory that Python would normally put first.
sys.path[0] = sys.argv[1]
if sys.argv[2]:
    sys.path.append("utility")
import ltsep
import ltsep.pathing
from ltsep import Root

files = {"package": ltsep.__file__, "pathing": ltsep.pathing.__file__,
         "root": inspect.getfile(Root)}
if hasattr(ltsep.pathing, "SetPath"):
    files["set_path"] = inspect.getfile(ltsep.pathing.SetPath)
result = {"files": files}
if sys.argv[2]:
    paths = Root(os.path.realpath(sys.argv[2]), "Plot_LTSep")
    result["paths"] = {key: str(getattr(paths, key, "")) for key in json.loads(sys.argv[3])}
print(json.dumps(result))
"""
NATIVE_PROFILE = "testing/pion_hgcer_validation_bundle_profile_e8_4_canonical_five.json"
NATIVE_AUTHORITY = "src/utility/background_config.py"
NATIVE_SOURCE_FILES = (("owner.py", NATIVE_OWNER), ("profile.json", NATIVE_PROFILE),
                       ("background_config.py", NATIVE_AUTHORITY))
PRODUCTION_SUPPORT_FILES = (("diagnostic-owner.py", NATIVE_HELPER, "gate_status_path"),
                            ("collector.py", NATIVE_COLLECTOR, "collect_validation_bundle"))
# Closed schema of resolve_analysis_runtime_config(), background_config.py:245.
NATIVE_RUNTIME_KEYS = frozenset({"Q2", "W", "source", "config_hash", "mm_min", "mm_max",
    "ratio_threshold_spread_percent", "auto_rebin_phi", "min_phi_bins", "t_phi_support_policy",
    "t_phi_support_min_events", "pion_subtraction_scope", "emit_setting_wide_pion_diagnostic",
    "pion_parent_diagnostic_strict", "require_shared_canonical_preflight", "num_t_bins",
    "num_phi_bins", "tmin", "tmax"})
# main.py:168-203 persists these unchanged policy/cut mirrors. NumtBins,
# NumPhiBins and actual edges are data-dependent outputs of apply_bin_proposal
# (find_bins.py:393); requested counts remain in analysis_runtime_config.
NATIVE_POLICY_MIRRORS = ("tmin", "tmax", "mm_min", "mm_max", "auto_rebin_phi", "min_phi_bins",
    "t_phi_support_policy", "t_phi_support_min_events", "pion_subtraction_scope",
    "emit_setting_wide_pion_diagnostic", "pion_parent_diagnostic_strict", "require_shared_canonical_preflight")
NATIVE_SUBTRACTION_DEFAULTS = {
    "particle_subtraction_mode": "PARTICLE_SUBTRACTION_MODE_DEFAULT",
    "particle_subtraction_fallback_mode": "PARTICLE_SUBTRACTION_FALLBACK_MODE_DEFAULT",
    "particle_subtraction_weight_denom_floor": "PARTICLE_SUBTRACTION_WEIGHT_DENOM_FLOOR_DEFAULT",
    "particle_subtraction_weight_clip_min": "PARTICLE_SUBTRACTION_WEIGHT_CLIP_MIN_DEFAULT",
    "particle_subtraction_weight_clip_max": "PARTICLE_SUBTRACTION_WEIGHT_CLIP_MAX_DEFAULT",
    "simc_tree_name": "SIMC_TREE_NAME_DEFAULT"}
NATIVE_OPTIMIZER_KEYS = frozenset({"name", "selection_mode", "metric_weights", "force_bg_stat_scale1",
    "force_bg_stat_scale2", "common_epsilon_scale_behavior", "constraints", "raw_profile",
    "use_common_epsilon_scales"})
# Pre-existing cohort/normalization inputs from main.py:205-238, not run outputs
# or custody filenames. Missing approved inputs cannot be manufactured from a run.
NATIVE_SCIENTIFIC_INPUTS = ("kinematics", "EPSVAL", "POL", "runNumRight", "runNumLeft", "runNumCenter",
    *(kind + "_" + side for kind in ("data_charge", "dummy_charge", "data_charge_err", "dummy_charge_err",
      "InData_efficiency", "InData_error_efficiency") for side in ("right", "left", "center")),
    *(kind + side for kind in ("pThetaVal", "EbeamVal") for side in ("Right", "Left", "Center")))
NATIVE_SETTINGS = [{"phi": p, "epsilon": e} for p, e in (
    ("Left", "lowe"), ("Left", "highe"), ("Center", "lowe"),
    ("Center", "highe"), ("Right", "highe"))]
NATIVE_CHECKS = {"required_analysis_commit_ancestor", "committed_files_after_required_analysis_commit",
                 "py_compile", "full_background_subtraction_plots_unittest",
                 "method_a_acceptance_contract_unittest", "phase_f_runtime_contract_unittest",
                 "validation_bundle_collector_unittest", "git_diff_check",
                 "git_diff_check_required_analysis_commit_range"}
NATIVE_SUCCESS_FLAGS = ("analysis_started", "analysis_completed", "artifact_verification_completed",
                        "collector_source_preflight_completed", "collection_completed",
                        "zip_verification_completed", "worktree_cleanup_completed")
NATIVE_LOG_MEMBER = "native/result/analysis.log"


def file_signature(info):
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns


def digest_stream(stream, destination=None):
    digest, size = hashlib.sha256(), 0
    while True:
        chunk = stream.read(1024 * 1024)
        if not chunk:
            break
        digest.update(chunk)
        size += len(chunk)
        if destination is not None:
            destination.write(chunk)
    return digest.hexdigest(), size


class FilePayload:
    def __init__(self, path, digest, size, signature, *, log_location=None):
        self.path, self.digest, self.size, self.signature = path, digest, size, signature
        self.log_location = log_location

    def observe_path(self):
        if self.log_location is None:
            return file_signature(self.path.stat())
        root, name, resolved = self.log_location
        require(contained(root, name).resolve(strict=True) == resolved,
                "input_replaced_during_packaging")
        return native_log_signature(resolved.stat())

    def stream_signature(self, stream):
        info = os.fstat(stream.fileno())
        return native_log_signature(info) if self.log_location else file_signature(info)

    @contextmanager
    def open(self):
        require(self.observe_path() == self.signature, "input_changed_before_packaging")
        with self.path.open("rb") as stream:
            before = self.stream_signature(stream)
            if self.log_location is not None:
                require(self.observe_path() == self.signature
                        and (os.name == "nt" or before == self.signature),
                        "input_changed_before_packaging")
            yield stream
            require(self.stream_signature(stream) == before, "input_changed_during_packaging")
        require(self.observe_path() == self.signature, "input_replaced_during_packaging")


def native_log_signature(info):
    return (*file_signature(info), info.st_ctime_ns)


class ArchivePayload:
    def __init__(self, archive, name, digest, size):
        self.archive, self.name, self.digest, self.size = archive, name, digest, size
        self.signature = (None if archive is None or isinstance(archive, bytes)
                          else self.observe_archive())

    def observe_archive(self):
        info = Path(self.archive).stat()
        if self.name == NATIVE_LOG_MEMBER or self.name in DIAGNOSTIC_MEMBERS.values():
            return native_log_signature(info)
        return file_signature(info)

    @contextmanager
    def open(self):
        if isinstance(self.archive, bytes):
            with zipfile.ZipFile(BytesIO(self.archive)) as archive, archive.open(self.name) as stream:
                yield stream
            return
        require(self.observe_archive() == self.signature, "packet_changed_before_copy")
        with zipfile.ZipFile(self.archive) as archive, archive.open(self.name) as stream:
            yield stream
        require(self.observe_archive() == self.signature, "packet_changed_during_copy")


def member_identity(value):
    return ({"sha256": sha(value), "bytes": len(value)} if isinstance(value, bytes)
            else {"sha256": value.digest, "bytes": value.size})


class Blocked(ValueError):
    pass


def require(condition, reason):
    if not condition:
        raise Blocked(reason)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def encode(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=True,
                       allow_nan=False, separators=(",", ":")) + "\n").encode()


def decode(raw):
    def pairs(items):
        result = {}
        for key, value in items:
            require(key not in result, "json_duplicate_key:" + key)
            result[key] = value
        return result
    def bad_constant(value):
        raise Blocked("json_nonfinite:" + value)
    try:
        return json.loads(raw, object_pairs_hook=pairs, parse_constant=bad_constant)
    except (UnicodeError, json.JSONDecodeError) as exc:
        raise Blocked("json_invalid") from exc


def relative(value):
    require(isinstance(value, str) and value and "\\" not in value
            and not any(ord(c) < 32 for c in value), "relative_path_invalid")
    path = PurePosixPath(value)
    require(not path.is_absolute() and path.as_posix() == value
            and all(p not in {"", ".", ".."} for p in value.split("/"))
            and ":" not in value and ".git" not in path.parts,
            "relative_path_invalid")
    return value


def contained(root, name):
    name = relative(name)
    root = Path(root).resolve(strict=True)
    path = root / name
    try:
        path.resolve(strict=True).relative_to(root)
    except (ValueError, OSError) as exc:
        raise Blocked("file_missing_or_outside_role:" + name) from exc
    require(path.is_file(), "not_regular_file:" + name)
    return path


def git(root, *args, input_data=None):
    result = subprocess.run(["git", "--literal-pathspecs", *args], cwd=root,
                            input=input_data, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, env={**os.environ,
                            "GIT_OPTIONAL_LOCKS": "0"})
    require(result.returncode == 0, "git_read_failed:" + args[0])
    return result.stdout


def output_declarations(request):
    result, seen = [], set()
    require(isinstance(request.get("expected_outputs", []), list), "expected_outputs_invalid")
    for item in request.get("expected_outputs", []):
        item = {"role": "ARTIFACT_ROOT", "path": item} if isinstance(item, str) else item
        require(isinstance(item, dict) and set(item) == {"role", "path"}
                and isinstance(item["role"], str) and ROLES.fullmatch(item["role"]),
                "expected_output_fields")
        relative(item["path"])
        key = item["role"], item["path"]
        require(key not in seen, "expected_output_duplicate")
        seen.add(key)
        result.append(item)
    return result


def collection_destination(environment, output):
    """Constrain a new collection to BUNDLE_ROOT without publishing root values."""
    require("BUNDLE_ROOT" in environment, "environment_role_missing:BUNDLE_ROOT")
    lexical_root = Path(environment["BUNDLE_ROOT"]).absolute()
    root = lexical_root.resolve(strict=True)
    require(root.is_dir(), "output_role_not_directory")
    destination = Path(output).absolute()
    require(not os.path.lexists(destination), "output_exists")
    try:
        destination.relative_to(lexical_root)
        resolved_parent = destination.parent.resolve(strict=True)
        resolved_parent.relative_to(root)
    except (ValueError, OSError) as exc:
        raise Blocked("output_outside_bundle_role") from exc
    return resolved_parent / destination.name


def validate_request(request):
    require(isinstance(request, dict), "request_not_object")
    allowed = {"schema", "id", "operation", "objective", "source_paths", "new_files",
               "contract", "inputs", "expected_outputs", "model", "science_gate",
               "production", "retrieval_evidence"}
    require(set(request) <= allowed, "request_unknown_fields")
    require(request.get("schema") == SCHEMA, "request_schema")
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", request.get("id", ""))
            is not None, "request_id")
    require(request.get("operation") in {"analysis", "production", "retrieval"},
            "operation_invalid")
    for field in ("objective", "science_gate"):
        require(isinstance(request.get(field), str) and request[field].strip(),
                "request_missing:" + field)
    model = request.get("model")
    require(isinstance(model, dict) and set(model) == {"name", "reasoning"}
            and all(isinstance(v, str) and v.strip() for v in model.values()),
            "model_recommendation_missing")
    for field in ("source_paths", "new_files"):
        values = request.get(field, [])
        require(isinstance(values, list) and len(values) == len(set(values)),
                "request_list_invalid:" + field)
        for value in values:
            relative(value)
    require(request.get("source_paths"), "source_scope_missing")
    outputs = output_declarations(request)
    if request.get("contract") is not None:
        relative(request["contract"])
    inputs = request.get("inputs", [])
    require(isinstance(inputs, list), "inputs_invalid")
    seen = set()
    for item in inputs:
        require(isinstance(item, dict) and set(item) == {
            "role", "path", "sha256", "producer", "cohort"}, "input_fields")
        require(isinstance(item["role"], str) and ROLES.fullmatch(item["role"]),
                "input_role")
        relative(item["path"])
        key = (item["role"], item["path"])
        require(key not in seen, "input_duplicate")
        seen.add(key)
        require(item["sha256"] is None or HEX64.fullmatch(str(item["sha256"])),
                "input_hash_invalid")
        require(all(isinstance(item[k], str) and item[k].strip()
                    for k in ("producer", "cohort")), "input_provenance_missing")
    if request["operation"] == "retrieval":
        require(inputs, "retrieval_files_missing")
        require("production" not in request, "retrieval_cannot_run_production")
    if "retrieval_evidence" in request:
        require(request["operation"] == "retrieval" and len(inputs) == 1
                and inputs[0]["path"].endswith(".zip")
                and isinstance(request["retrieval_evidence"], dict)
                and set(request["retrieval_evidence"]) == {"configuration_sha256"}
                and isinstance(request["retrieval_evidence"]["configuration_sha256"], dict)
                and set(request["retrieval_evidence"]["configuration_sha256"]) == {"lowe", "highe"}
                and all(HEX64.fullmatch(str(v)) for v in
                        request["retrieval_evidence"]["configuration_sha256"].values()),
                "retrieval_native_evidence_scope_invalid")
    if request["operation"] == "production":
        require(outputs, "expected_outputs_missing")
        p = request.get("production")
        require(isinstance(p, dict) and {"owner", "argv", "mode", "chain"} <= set(p)
                and set(p) <= {"owner", "argv", "mode", "chain", "native"},
                "production_fields")
        if "native" in p:
            require(isinstance(p["native"], dict) and set(p["native"]) == {"configuration_sha256", "attempt_sha256"}
                    and HEX64.fullmatch(str(p["native"]["attempt_sha256"]))
                    and isinstance(p["native"]["configuration_sha256"], dict)
                    and set(p["native"]["configuration_sha256"]) == {"lowe", "highe"}
                    and all(HEX64.fullmatch(str(v)) for v in p["native"]["configuration_sha256"].values()),
                    "native_configuration_expectations_invalid")
        relative(p["owner"])
        require(p["owner"].startswith("testing/") and p["owner"].endswith(".py"),
                "production_requires_tracked_owner")
        require(p["mode"] in {"full", "debug", "iteration", "automated"},
                "production_mode")
        require(isinstance(p["argv"], list) and all(isinstance(a, str) for a in p["argv"]),
                "production_argv")
        chain_fields = {"launcher", "producer", "checker", "collector", "invocation"}
        require(isinstance(p["chain"], dict), "production_chain_incomplete")
        missing = sorted(chain_fields - set(p["chain"]))
        require(not missing, "production_chain_incomplete:missing=" + ",".join(missing))
        require(set(p["chain"]) == chain_fields, "production_chain_incomplete:unexpected_fields")
        require(p["chain"]["launcher"] == "run_Prod_Analysis.sh"
                and p["chain"]["invocation"] == p["owner"], "production_chain_wrong_owner")
        for value in p["chain"].values():
            relative(value)
    else:
        require("production" not in request, "nonproduction_cannot_declare_production")
    return request


def selected_paths(root, request):
    scopes = list(dict.fromkeys([*CORE, *CONTROLS,
                                 *request["source_paths"]]))
    if request.get("contract"):
        scopes.append(request["contract"])
    tracked = git(root, "ls-files", "--stage", "-z", "--", *scopes)
    others = {name.decode("utf-8") for name in git(root, "ls-files", "--others",
              "--exclude-standard", "-z", "--", *scopes).split(b"\0") if name}
    unexpected = sorted(others - set(request.get("new_files", [])))
    require(not unexpected, "unreviewed_file_in_source_scope:" + (unexpected[0] if unexpected else ""))
    entries = {}
    for row in tracked.split(b"\0"):
        if not row:
            continue
        metadata, name = row.split(b"\t", 1)
        mode, _, stage = metadata.decode().split()
        require(stage == "0" and mode in {"100644", "100755", "120000"},
                "source_unmerged_or_submodule")
        entries[name.decode("utf-8")] = mode
    for name in request.get("new_files", []):
        path = root / name
        require(path.exists() or path.is_symlink(), "new_source_missing:" + name)
        entries.setdefault(name, "120000" if path.is_symlink() else
                           "100755" if os.name != "nt" and path.stat().st_mode & 0o111
                           else "100644")
    require(all(name in entries for name in CORE), "startup_core_not_tracked")
    for scope in scopes:
        require(any(n == scope or n.startswith(scope + "/") for n in entries),
                "source_scope_empty:" + scope)
    return entries


def snapshot(root, request):
    root = Path(root).resolve(strict=True)
    modes = selected_paths(root, request)
    regular = []
    entries = {}
    for name, mode in sorted(modes.items()):
        path = root / name
        if not path.exists() and not path.is_symlink():
            entries[name] = None
        elif path.is_symlink():
            raw = os.readlink(path).encode("utf-8")
            blob = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
            entries[name] = {"mode": "120000", "blob": blob}
        else:
            contained(root, name)
            regular.append(name)
            entries[name] = {"mode": mode}
    if regular:
        hashes = git(root, "hash-object", "--stdin-paths",
                     input_data=("\n".join(regular) + "\n").encode()).decode().splitlines()
        require(len(hashes) == len(regular), "source_hash_count")
        for name, blob in zip(regular, hashes):
            require(HEX40.fullmatch(blob), "source_blob_invalid")
            entries[name]["blob"] = blob
    return {"observed_head": git(root, "rev-parse", "HEAD").decode().strip(),
            "branch": git(root, "branch", "--show-current").decode().strip(),
            "entries": entries, "digest": sha(encode(entries))}


def memory_health(root):
    result = subprocess.run([sys.executable, "-B", "tools/check_memory_health.py", "--root", "."],
                            cwd=root, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    require(result.returncode == 0, "memory_health_failed")
    return sha(result.stdout + result.stderr)


def archive_write(output, members, *, diagnostic_validate=None, publication_guard=None):
    output = Path(output)
    require(not os.path.lexists(output), "output_exists")
    require(output.parent.is_dir(), "output_parent_missing")
    parent = output.parent.resolve(strict=True)
    parent_identity = parent.stat().st_dev, parent.stat().st_ino
    require("manifest.json" not in members, "reserved_manifest_name")
    manifest = {"schema": SCHEMA if diagnostic_validate is None else DIAGNOSTIC_ARCHIVE_SCHEMA, "files": {
        name: member_identity(raw) for name, raw in sorted(members.items())}}
    members = {**members, "manifest.json": encode(manifest)}
    for name in members:
        relative(name)
    # Private temporary file and exclusive destination creation; never replace.
    directory = None
    temporary_identity = None
    guarded = diagnostic_validate is not None or publication_guard is not None
    temporary = None
    try:
        if publication_guard is not None and os.name != "nt":
            directory = os.open(parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
            info = os.fstat(directory)
            require((info.st_dev, info.st_ino) == parent_identity, "output_parent_changed_before_publish")
            temporary = parent / (".kaonlt-workflow-" + secrets.token_hex(16))
            fd = os.open(temporary.name, os.O_RDWR | os.O_CREAT | os.O_EXCL, 0o600, dir_fd=directory)
        else:
            fd, name = tempfile.mkstemp(prefix=".kaonlt-workflow-", dir=output.parent)
            temporary = Path(name)
        with os.fdopen(fd, "w+b") as stream:
            if guarded:
                temporary_info = temporary.lstat()
                require(stat.S_ISREG(temporary_info.st_mode) and temporary_info.st_nlink == 1
                        and (os.name == "nt" or os.path.samestat(temporary_info, os.fstat(stream.fileno()))),
                        "diagnostic_archive_temporary_replaced")
                temporary_identity = temporary_info
            with zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as z:
                for name, raw in sorted(members.items()):
                    info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
                    info.compress_type = zipfile.ZIP_DEFLATED
                    info.external_attr = 0o100600 << 16
                    if isinstance(raw, bytes):
                        z.writestr(info, raw)
                    else:
                        with raw.open() as src, z.open(info, "w", force_zip64=True) as dst:
                            digest, size = digest_stream(src, dst)
                        require(digest == raw.digest and size == raw.size, "payload_changed_during_packaging")
            stream.flush()
            os.fsync(stream.fileno())
        if guarded:
            temporary_info = temporary.lstat()
            require(os.path.samestat(temporary_info, temporary_identity) and temporary_info.st_nlink == 1,
                    "diagnostic_archive_temporary_replaced")
            identity = native_log_signature(temporary_info)
        if publication_guard is not None:
            prepared = stable_payload(temporary.parent, temporary.name, native_log=True)
            require(prepared.signature == identity, "integrated_archive_changed_before_publish")
        if diagnostic_validate is None:
            if publication_guard is None:
                archive_read(temporary)
            else:
                packet_read(temporary)
        else:
            diagnostic_validate(temporary)
        if publication_guard is not None:
            checked = stable_payload(temporary.parent, temporary.name, native_log=True)
            require(checked.signature == prepared.signature and member_identity(checked) == member_identity(prepared),
                    "integrated_archive_changed_before_publish")
            publication_guard()
        if guarded:
            require(native_log_signature(temporary.lstat()) == identity,
                    "diagnostic_archive_changed_before_publish")
        require(output.parent.resolve(strict=True) == parent
                and (parent.stat().st_dev, parent.stat().st_ino) == parent_identity,
                "output_parent_changed_before_publish")
        # Same-directory hard link publishes atomically and refuses overwrite.
        # Unsupported output filesystems fail without a partial accepted ZIP.
        try:
            if os.name == "nt":
                os.rename(temporary, output)
            elif directory is not None:
                descriptor = os.open(temporary.name, os.O_RDONLY | os.O_NOFOLLOW, dir_fd=directory)
                try:
                    require(native_log_signature(os.fstat(descriptor)) == identity,
                            "integrated_archive_changed_before_publish")
                    os.link("/proc/self/fd/" + str(descriptor), output.name,
                            dst_dir_fd=directory, follow_symlinks=True)
                finally:
                    os.close(descriptor)
            else:
                os.link(temporary, output)
        except FileExistsError:
            raise Blocked("output_exists") from None
        if publication_guard is not None:
            require(os.path.samestat(output.lstat(), temporary_identity),
                    "integrated_published_archive_changed")
        if not guarded:
            try:
                os.chmod(output, 0o600)
            except OSError:
                pass
    finally:
        if directory is not None:
            try:
                if temporary_identity is not None:
                    info = os.stat(temporary.name, dir_fd=directory, follow_symlinks=False)
                    if os.path.samestat(info, temporary_identity):
                        os.unlink(temporary.name, dir_fd=directory)
            except FileNotFoundError:
                pass
            finally:
                os.close(directory)
        elif not guarded and temporary is not None:
            temporary.unlink(missing_ok=True)
        elif temporary_identity is not None:
            try:
                if os.path.samestat(temporary.lstat(), temporary_identity):
                    temporary.unlink()
            except FileNotFoundError:
                pass
    if publication_guard is not None:
        final = output.lstat()
        # Linking and unlinking the stage changes ctime on POSIX. Bind the
        # final inode to the verified stage and retain its prepublication hash.
        require(stat.S_ISREG(final.st_mode) and final.st_nlink == 1
                and file_signature(final) == prepared.signature[:4]
                and output.resolve(strict=True) == output,
                "integrated_published_archive_changed")
        return FilePayload(output, prepared.digest, prepared.size, native_log_signature(final),
                           log_location=(parent, output.name, output))
    return output


def archive_read(path, *, diagnostic=False):
    try:
        in_memory = isinstance(path, bytes)
        archive = BytesIO(path) if in_memory else Path(path)
        before = None if in_memory else native_log_signature(archive.stat())
        with zipfile.ZipFile(archive) as z:
            names = z.namelist()
            require(len(names) == len(set(names)), "archive_duplicate_member")
            for info in z.infolist():
                relative(info.filename)
                require(not info.is_dir() and not stat.S_ISLNK(info.external_attr >> 16),
                        "archive_member_type")
                require(stat.S_IFMT(info.external_attr >> 16) in {0, stat.S_IFREG}, "archive_member_type")
            require("manifest.json" in names, "archive_manifest_missing")
            schema = DIAGNOSTIC_ARCHIVE_SCHEMA if diagnostic else SCHEMA
            if diagnostic:
                records = DIAGNOSTIC_RECORDS | {"manifest.json"}
                require(records < set(names) <= records | set(DIAGNOSTIC_MEMBERS.values()),
                        "diagnostic_archive_inventory_invalid")
                require(z.getinfo("manifest.json").file_size <= 1024 * 1024,
                        "diagnostic_archive_manifest_too_large")
            try:
                manifest = decode(z.read("manifest.json"))
            except ValueError as exc:
                if not diagnostic:
                    raise
                raise Blocked("diagnostic_archive_manifest_invalid") from exc
            require(isinstance(manifest, dict) and set(manifest) == {"schema", "files"}
                    and manifest["schema"] == schema
                    and isinstance(manifest["files"], dict), "archive_manifest_schema")
            require(set(names) == set(manifest["files"]) | {"manifest.json"},
                    "archive_inventory_mismatch")
            members = {}
            for name, identity in manifest["files"].items():
                require(isinstance(identity, dict) and set(identity) == {"sha256", "bytes"},
                        "archive_identity_schema")
                require(type(identity["bytes"]) is int and identity["bytes"] >= 0
                        and HEX64.fullmatch(str(identity["sha256"])), "archive_identity_types")
                if diagnostic and name in DIAGNOSTIC_MEMBERS.values():
                    require(z.getinfo(name).file_size == identity["bytes"],
                            "archive_checksum_mismatch:" + name)
                    require(name in {DIAGNOSTIC_MEMBERS["log"], DIAGNOSTIC_MEMBERS["bundle"]}
                            or identity["bytes"] <= DIAGNOSTIC_METADATA_LIMIT,
                            "diagnostic_metadata_too_large:" + name)
                if name.startswith("payload/") or name == NATIVE_LOG_MEMBER or (
                        diagnostic and name in DIAGNOSTIC_MEMBERS.values()):
                    with z.open(name) as stream:
                        digest, size = digest_stream(stream)
                    members[name] = ArchivePayload(path if isinstance(path, bytes) else Path(path),
                                                   name, digest, size)
                else:
                    require(z.getinfo(name).file_size <= 32 * 1024 * 1024,
                            "metadata_member_too_large:" + name)
                    raw = z.read(name)
                    digest, size = sha(raw), len(raw)
                    members[name] = raw
                require(size == identity["bytes"] and digest == identity["sha256"],
                        "archive_checksum_mismatch:" + name)
            if NATIVE_LOG_MEMBER in members and not in_memory:
                log = members[NATIVE_LOG_MEMBER]
                require(log.signature == before == log.observe_archive(), "packet_changed_during_read")
            if diagnostic and not in_memory:
                require(before == native_log_signature(archive.stat()), "diagnostic_archive_changed")
            return members
    except (OSError, zipfile.BadZipFile, KeyError, RuntimeError, EOFError, zlib.error) as exc:
        raise Blocked("archive_unreadable") from exc


def binding(request, source):
    return {"request_digest": sha(encode(request)), "source_digest": source["digest"],
            "handoff_digest": source["handoff_digest"]}


def handoff_digest(members, source):
    immutable = {name: member_identity(raw) for name, raw in members.items()
                 if name in {"request.json", "contract.md", "handoff.txt", "review/tracked.diff", "inputs.json"}
                 or name in source.get("input_members", [])
                 or name.startswith(("context/", "review/additions/", "native/source/"))}
    immutable["source"] = sha(encode({k: v for k, v in source.items() if k != "handoff_digest"}))
    return sha(encode(immutable))


def review_binding(request, source, gate, members):
    result = binding(request, source)
    if gate == "evidence_review":
        result["result_digest"] = sha(encode({name: member_identity(raw)
            for name, raw in members.items() if name == "result.json"
            or name.startswith(("payload/", "native/result/"))}))
    return result


def reviewed_native_bytes(members, source, name, path):
    raw = members.get("native/source/" + name)
    require(isinstance(raw, bytes), "native_reviewed_source_missing:" + path)
    canonical = raw.replace(b"\r\n", b"\n")
    blob = hashlib.sha1(b"blob " + str(len(canonical)).encode() + b"\0" + canonical).hexdigest()
    identity = source["entries"].get(path)
    require(isinstance(identity, dict) and identity.get("mode") in {"100644", "100755"}
            and identity.get("blob") == blob, "native_reviewed_source_mismatch:" + path)
    return raw, blob


def check_native_producer_source(source, commit):
    require(isinstance(source.get("native_producer_source"), dict)
            and source["native_producer_source"].get("commit") == commit,
            "native_original_owner_source_missing")


def native_sources(members, source):
    """Read declarations from the reviewed source bytes, never import an owner."""
    declarations = {}
    for name, path in NATIVE_SOURCE_FILES:
        raw, blob = reviewed_native_bytes(members, source, name, path)
        if "native_producer_source" in source:
            original = source["native_producer_source"]
            require(isinstance(original, dict) and isinstance(original.get("blobs"), dict)
                    and original["blobs"].get(path) == blob,
                    "native_original_owner_source_incompatible:" + path)
        if name == "profile.json":
            profile = decode(raw)
        elif name == "owner.py":
            for node in ast.parse(raw).body:
                if isinstance(node, ast.Assign):
                    for target in node.targets:
                        if isinstance(target, ast.Name):
                            try:
                                declarations[target.id] = ast.literal_eval(node.value)
                            except (ValueError, TypeError):
                                pass
    require(declarations.get("PROFILE") == NATIVE_PROFILE
            and profile.get("validation_profile") == declarations.get("PROFILE_ID")
            and profile.get("collection_mode") == "generic_artifacts"
            and profile.get("settings") == NATIVE_SETTINGS, "native_profile_source_mismatch")
    return profile, declarations


def native_subtraction_defaults(authority_raw):
    """Read only the named scalar defaults/aliases; never execute packet code."""
    require(isinstance(authority_raw, bytes), "native_scientific_authority_missing")
    assignments = {target.id: node.value for node in ast.parse(authority_raw).body
        if isinstance(node, ast.Assign) for target in node.targets if isinstance(target, ast.Name)}
    def scalar(name, seen=()):
        require(name not in seen and name in assignments, "native_authority_default_unsupported:" + name)
        node = assignments[name]
        if isinstance(node, ast.Name):
            return scalar(node.id, (*seen, name))
        require(isinstance(node, ast.Constant) and isinstance(node.value, (str, int, float, type(None))),
                "native_authority_default_unsupported:" + name)
        return node.value
    return {field: scalar(name) for field, name in NATIVE_SUBTRACTION_DEFAULTS.items()}


def native_scientific_configuration(inp, optimizer, authority_raw):
    """Closed, pre-execution science projection, shared with original replay.

    Runtime observations are deliberately not configuration: they remain intact
    in the fully hashed original FullAnalysis JSON/summary/ZIP. All fields in
    this projection have source-defined pre-run meaning; no suffix/path blacklist
    is used. Unknown runtime-policy/optimizer schemas fail closed.
    """
    require(isinstance(inp, dict) and isinstance(optimizer, dict), "native_scientific_configuration_missing")
    runtime = inp.get("analysis_runtime_config")
    require(isinstance(runtime, dict) and set(runtime) == NATIVE_RUNTIME_KEYS,
            "native_runtime_configuration_schema_unsupported")
    runtime_body = {k: v for k, v in runtime.items() if k != "config_hash"}
    runtime_hash = sha(json.dumps(runtime_body, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())
    require(runtime.get("config_hash") == runtime_hash
            and inp.get("analysis_runtime_config_hash") == runtime_hash, "native_runtime_configuration_hash_mismatch")
    require(all(key in inp for key in NATIVE_POLICY_MIRRORS), "native_scientific_policy_missing")
    require(set(optimizer) == NATIVE_OPTIMIZER_KEYS and inp.get("bg_resolved_profile") == optimizer,
            "native_optimizer_configuration_conflict")
    require(inp.get("bg_active_profile") == optimizer.get("name"), "native_optimizer_profile_conflict")
    defaults = native_subtraction_defaults(authority_raw)
    # Whole recognized override mappings remain scientific configuration. These
    # are explicit inp_dict options used by background_config's resolvers.
    alignment = inp.get("pion_component_dynamic_alignment", {})
    require(isinstance(alignment, dict), "native_alignment_configuration_invalid")
    return {"schema": "kaonlt_native_scientific_configuration/v1",
        "configuration_authority_sha256": sha(authority_raw.replace(b"\r\n", b"\n")),
        "identity": {k: inp[k] for k in ("Q2", "W", "ParticleType", "EPSSET")},
        "analysis_runtime_config": runtime,
        "effective_cuts_and_policies": {k: inp[k] for k in NATIVE_POLICY_MIRRORS},
        "allow_unpaired_canonical_binning": inp.get("allow_unpaired_canonical_binning", False),
        "subtraction": {k: inp.get(k, value) for k, value in defaults.items()},
        "pion_component_dynamic_alignment": alignment,
        "active_profile": inp["bg_active_profile"], "resolved_optimizer_settings": optimizer,
        "optimizer_policy_mirrors": {
            "bg_use_common_epsilon_scales": inp.get("bg_use_common_epsilon_scales", optimizer["use_common_epsilon_scales"]),
            "bg_common_epsilon_scale_behavior": inp.get("bg_common_epsilon_scale_behavior", optimizer["common_epsilon_scale_behavior"])},
        "scientific_inputs": {k: inp[k] for k in NATIVE_SCIENTIFIC_INPUTS if k in inp}}


def native_expected_configuration(root, epsilon, planned_inputs=None):
    """Build approved inputs/digest BEFORE invocation, from trusted LOCAL source.

    No returned artifact is read, no owner/analyzer is imported. Packet replay
    never calls this loader: it uses the data-only projection above. Cohort and
    normalization inputs must be supplied from the independently approved plan.
    """
    require(epsilon in {"lowe", "highe"}, "native_epsilon_unsupported")
    require(not os.environ.get("LT_BG_PROFILE_SNAPSHOT_JSON", "").strip(),
            "native_external_authority_snapshot_unsupported")
    path = contained(root, NATIVE_AUTHORITY)
    raw = path.read_bytes()
    spec = importlib.util.spec_from_file_location("_kaonlt_local_scientific_authority", path)
    authority = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(authority)
    runtime = authority.resolve_analysis_runtime_config("4p4", "2p74", allow_test_setting=False)
    optimizer = authority.get_resolved_bg_profile_settings()
    inp = {"Q2": "4p4", "W": "2p74", "ParticleType": "kaon", "EPSSET": epsilon[:-1],
        "analysis_runtime_config": runtime, "analysis_runtime_config_hash": runtime["config_hash"],
        **{k: runtime[k] for k in NATIVE_POLICY_MIRRORS},
        "bg_active_profile": authority.get_active_bg_profile_name(), "bg_resolved_profile": optimizer,
        **native_subtraction_defaults(raw), "allow_unpaired_canonical_binning": False}
    planned_inputs = {} if planned_inputs is None else planned_inputs
    allowed = {*NATIVE_POLICY_MIRRORS, *NATIVE_SUBTRACTION_DEFAULTS, *NATIVE_SCIENTIFIC_INPUTS,
               "pion_component_dynamic_alignment", "allow_unpaired_canonical_binning"}
    require(isinstance(planned_inputs, dict) and set(planned_inputs) <= allowed,
            "native_planned_scientific_inputs_invalid")
    inp.update(planned_inputs)
    projection = native_scientific_configuration(inp, optimizer, raw)
    require(path.read_bytes() == raw, "native_authority_changed_during_resolution")
    return {"inpDict": inp, "resolved_optimizer_settings": optimizer, "projection": projection,
            "sha256": sha(encode(projection))}


@contextmanager
def native_archive(payload):
    # ZipFile needs seekable input. Spill large archives to a private temporary
    # file; do not materialize scientific ZIPs in memory or extract any member.
    with tempfile.SpooledTemporaryFile(max_size=8 * 1024 * 1024) as stream:
        if isinstance(payload, bytes):
            stream.write(payload)
        else:
            with payload.open() as src:
                digest, size = digest_stream(src, stream)
            require({"sha256": digest, "bytes": size} == member_identity(payload),
                    "native_archive_changed")
        stream.seek(0)
        try:
            with zipfile.ZipFile(stream) as archive:
                yield archive
        except (zipfile.BadZipFile, KeyError, RuntimeError, EOFError) as exc:
            raise Blocked("native_archive_unreadable") from exc


def native_json(archive, name):
    require(archive.getinfo(name).file_size <= 32 * 1024 * 1024,
            "native_metadata_too_large:" + name)
    value = decode(archive.read(name))
    require(isinstance(value, dict), "native_record_not_object:" + name)
    return value


def native_identity(payload, record, label, size_key="bytes"):
    require(isinstance(record, dict) and type(record.get(size_key)) is int
            and record[size_key] >= 0 and HEX64.fullmatch(str(record.get("sha256", ""))),
            "native_identity_missing:" + label)
    require(member_identity(payload) == {"sha256": record["sha256"], "bytes": record[size_key]},
            "native_identity_mismatch:" + label)


def native_invocation(request):
    p = request["production"]
    for field, expected in {"launcher": "run_Prod_Analysis.sh", "producer": "src/main.py",
                            "checker": NATIVE_OWNER, "collector": NATIVE_COLLECTOR,
                            "invocation": NATIVE_OWNER}.items():
        observed = p["chain"][field]
        require(observed == expected,
                f"native_execution_chain_mismatch:{field}:expected={expected}:observed={observed}")
    outputs = output_declarations(request)
    require(len(outputs) == 1 and outputs[0]["path"].endswith(".zip")
            and outputs[0]["role"] in {"ARTIFACT_ROOT", "BUNDLE_ROOT"}
            and PurePosixPath(outputs[0]["path"]).stem,
            "native_output_scope_unsupported:one_native_zip_required")
    require(outputs[0]["role"] != "ARTIFACT_ROOT" or "/" in outputs[0]["path"],
            "native_delivery_collides_with_original_status:ARTIFACT_ROOT")
    argv = p["argv"]
    required = {"--source-commit", "--repo", "--outdir", "--output", "--candidate-materialization-dir"}
    require(len(argv) == 2 * len(required) and set(argv[::2]) == required,
            "native_invocation_mismatch")
    args = dict(zip(argv[::2], argv[1::2]))
    for option, expected in {"--source-commit": "{SOURCE_COMMIT}", "--repo": "{REPO_ROOT}",
                             "--outdir": "{ARTIFACT_ROOT}",
                             "--output": "{" + outputs[0]["role"] + "}/" + outputs[0]["path"]}.items():
        require(args[option] == expected, "native_invocation_mismatch:" + option)
    materialization = args["--candidate-materialization-dir"]
    require(materialization.startswith("{ARTIFACT_ROOT}/"),
            "native_invocation_mismatch:--candidate-materialization-dir")
    relative(materialization.removeprefix("{ARTIFACT_ROOT}/"))
    for token in argv:
        tcsh_token(token, "0" * 40)
    return outputs


def production_route(request, source, members, *, root=None):
    """Check one supported packet route using the same reviewed bytes at every gate."""
    p = request["production"]
    owner = p["owner"]
    if owner == E82_OWNER:
        raise Blocked("native_identity_missing:e8_2_owner_status.zip_identity.sha256_and_bytes")
    if owner == DIRECT_OWNER:
        raise Blocked("production_packet_adapter_missing:" + owner)
    require(owner == NATIVE_OWNER, "native_owner_unsupported:" + owner)
    require(p["mode"] == "full",
            f"production_mode_unsupported:{owner}:expected=full:observed={p['mode']}")
    outputs = native_invocation(request)
    for role, path in p["chain"].items():
        identity = source["entries"].get(path)
        require(isinstance(identity, dict) and identity.get("mode") in {"100644", "100755"}
                and HEX40.fullmatch(str(identity.get("blob", "")))
                and path not in request.get("new_files", []),
                f"production_source_missing:{role}:{path}")
    _, declarations = native_sources(members, source)
    module = ast.parse(members["native/source/owner.py"])
    launcher = declarations.get("COMMAND")
    require(isinstance(launcher, (list, tuple)) and launcher
            and launcher[0] == NATIVE_COMMAND[0], "production_owner_launcher_not_declared:" + owner)
    mode = ("debug" if "-d" in launcher else "automated" if "-a" in launcher else
            "iteration" if any(isinstance(a, str) and a.startswith("-i") for a in launcher[1:])
            else "full")
    require(mode == p["mode"],
            f"production_mode_does_not_match_owner:{owner}:expected={p['mode']}:observed={mode}")
    require(list(launcher) == NATIVE_COMMAND,
            f"production_launcher_command_unsupported:{owner}:expected={NATIVE_COMMAND!r}")
    declared_options = {a.value for node in ast.walk(module)
                        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                        and node.func.attr == "add_argument" for a in node.args
                        if isinstance(a, ast.Constant) and isinstance(a.value, str)}
    for option in p["argv"][::2]:
        require(option in declared_options, "production_owner_option_not_declared:" + option)
    functions = {node.name for node in module.body if isinstance(node, ast.FunctionDef)}
    execute = next((node for node in module.body if isinstance(node, ast.FunctionDef)
                    and node.name == "execute_gate"), None)
    calls = {node.func.attr if isinstance(node.func, ast.Attribute) else node.func.id
             for node in ast.walk(execute) if isinstance(node, ast.Call)
             and isinstance(node.func, (ast.Attribute, ast.Name))} if execute else set()
    gate_class = next((node for node in module.body if isinstance(node, ast.ClassDef)
                       and node.name == "GateStatus"), None)
    status_calls = {node.func.attr for node in ast.walk(gate_class) if isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)} if gate_class else set()
    schemas = {value.value for node in ast.walk(gate_class) if isinstance(node, ast.Dict)
               for key, value in zip(node.keys, node.values) if isinstance(key, ast.Constant)
               and key.value == "schema_version" and isinstance(value, ast.Constant)} if gate_class else set()
    require({"verify_artifacts", "verify_completion", "verify_zip"} <= functions
            and {"verify_artifacts", "verify_completion", "verify_zip"} <= calls,
            "production_checker_unavailable:" + owner)
    require("collect_validation_bundle" in calls, "production_collector_unavailable:" + NATIVE_COLLECTOR)
    require(callable(validate_native) and callable(read_native_evidence)
            and schemas == {NATIVE_STATUS_SCHEMA} and "deliver_evidence" in calls,
            "production_success_reader_missing:" + owner)
    require(callable(diagnose_result) and callable(native_diagnostic) and "gate_status_path" in status_calls,
            "production_diagnostic_reader_missing:" + owner)
    require("native" in p, "native_configuration_expectations_missing")
    # Original v1 packets embedded only the owner/profile/authority. Replay
    # their original evidence with those bindings. A live gate can additionally
    # read the reviewed dependency bytes from the live source, as prepare does.
    if root is not None or production_support_embedded(members):
        support = dict(members)
        for name, path, function in PRODUCTION_SUPPORT_FILES:
            locator = "native/source/" + name
            if root is not None:
                require(source["entries"].get(path) and path not in request.get("new_files", []),
                        "production_support_source_missing:" + path)
                support[locator] = contained(root, path).read_bytes()
            raw, _ = reviewed_native_bytes(support, source, name, path)
            require(any(isinstance(node, ast.FunctionDef) and node.name == function
                        for node in ast.parse(raw).body),
                    f"production_support_entry_missing:{path}:{function}")
    return outputs


def production_support_embedded(members):
    return any("native/source/" + name in members for name, _, _ in PRODUCTION_SUPPORT_FILES)


def require_legacy_production_source(root, members, request, source):
    if request["operation"] == "production" and not production_support_embedded(members):
        require(root is not None, "legacy_production_requires_reviewed_source")
        production_route(request, source, members, root=root)
        paths = {*request["production"]["chain"].values(), *(p for _, p in NATIVE_SOURCE_FILES)}
        for path in sorted(paths):
            require(git(root, "hash-object", "--", path).decode().strip()
                    == source["entries"][path]["blob"], "legacy_production_source_mismatch:" + path)


def native_status_schema(status):
    require(isinstance(status, dict), "native_owner_record_invalid")
    require(not ("schema" in status and "schema_version" in status), "native_owner_schema_conflict")
    require(status.get("schema") != DIRECT_STATUS_SCHEMA,
            "production_packet_adapter_missing:" + DIRECT_OWNER)
    require(status.get("schema_version") == NATIVE_STATUS_SCHEMA and "schema" not in status,
            "native_owner_schema_unsupported:expected=" + NATIVE_STATUS_SCHEMA)


def check_production_destinations(root, request, environment, *, original_status=None):
    item = output_declarations(request)[0]
    require("REPO_ROOT" in environment, "production_repository_role_missing:REPO_ROOT")
    repository = Path(environment["REPO_ROOT"])
    require(repository.is_absolute() and repository.is_dir()
            and repository.resolve(strict=True) == Path(root).resolve(strict=True),
            "production_repository_role_mismatch:REPO_ROOT")
    for role in sorted({"ARTIFACT_ROOT", item["role"]}):
        require(role in environment and Path(environment[role]).is_absolute()
                and Path(environment[role]).is_dir(),
                "production_destination_role_missing:" + role)
    artifact = Path(environment["ARTIFACT_ROOT"]).resolve(strict=True)
    role_root = Path(environment[item["role"]])
    output = collection_destination({"BUNDLE_ROOT": role_root}, role_root / item["path"])
    require(output.parent != artifact, "native_delivery_collides_with_original_status:" + item["role"])
    require(sha(output.as_posix().encode("utf-8")) == request["production"]["native"]["attempt_sha256"],
            "native_destination_attempt_mismatch:" + item["role"])
    # Ingestion and replay require the original path to retain the declared suffix.
    require(output.as_posix().endswith("/" + item["path"]),
            "native_destination_relative_path_mismatch:" + item["role"])
    # The owner opens the original status and log under --outdir. The copies
    # near --output have their own independent freshness requirements.
    for suffix in (".log", "-gate-status.json"):
        original = artifact / (output.stem + suffix)
        require(original == original_status or not os.path.lexists(original),
                "native_original_destination_exists:" + suffix)
    for suffix in (".log", "-run-summary.json", "-gate-status.json"):
        require(not os.path.lexists(output.with_name(output.stem + suffix)),
                "native_delivery_destination_exists:" + suffix)
    argv = request["production"]["argv"]
    candidate = dict(zip(argv[::2], argv[1::2]))["--candidate-materialization-dir"]
    candidate = (artifact / candidate.removeprefix("{ARTIFACT_ROOT}/")).resolve()
    require(candidate.is_relative_to(artifact), "native_materialization_outside_artifact_role")
    return artifact, output, candidate


def native_execution_spec(members, source):
    """Derive the execution interface from reviewed bytes without executing them."""
    raw, _ = reviewed_native_bytes(members, source, "owner.py", NATIVE_OWNER)
    module = ast.parse(raw)
    assignments = {node.targets[0].id: node.value for node in module.body
                   if isinstance(node, ast.Assign) and len(node.targets) == 1
                   and isinstance(node.targets[0], ast.Name)}
    if "PACKET_EXECUTION_SCHEMA" not in assignments:
        return None
    require(ast.literal_eval(assignments["PACKET_EXECUTION_SCHEMA"]) == EXECUTION_SCHEMA,
            "production_execution_schema_unsupported")
    functions = {node.name: node for node in module.body if isinstance(node, ast.FunctionDef)}
    for caller, callee in (("main", "packet_execution"), ("execute_gate", "verify_packet_execution"),
                           ("verify_packet_execution", "verify_owner_invocation")):
        require(caller in functions and any(
            (isinstance(node.func, ast.Name) and node.func.id == callee or
             isinstance(node.func, ast.Attribute) and node.func.attr == callee)
            for node in ast.walk(functions[caller]) if isinstance(node, ast.Call)),
            "production_execution_enforcement_missing:" + caller)
    for path in EXECUTION_DEPENDENCIES:
        row = source["entries"].get(path)
        require(isinstance(row, dict) and row.get("mode") in {"100644", "100755"}
                and HEX40.fullmatch(str(row.get("blob", ""))),
                "production_execution_source_missing:" + path)
    names = assignments["MATERIALIZATION_NAMES"]
    def kinematic_name(node):
        require(isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add)
                and isinstance(node.left, ast.Name) and node.left.id == "KINEMATIC",
                "production_materialization_declaration_invalid")
        return "Q4p4W2p74" + ast.literal_eval(node.right)

    require(isinstance(names, ast.Dict), "production_materialization_declaration_invalid")
    prefix_text = kinematic_name(assignments["MATERIALIZATION_PREFIX"])
    results = {}
    for key, value in zip(names.keys, names.values):
        require(isinstance(value, ast.BinOp) and isinstance(value.op, ast.Add)
                and isinstance(value.left, ast.Name) and value.left.id == "MATERIALIZATION_PREFIX",
                "production_materialization_declaration_invalid")
        results[ast.literal_eval(key)] = relative(prefix_text + ast.literal_eval(value.right))
    pins = ast.literal_eval(assignments["MATERIALIZATION_SHA256"])
    require(set(results) == set(pins) == {"comparison", "manifest", "f2", "f3", "f4"},
            "production_materialization_declaration_invalid")
    summary = ast.literal_eval(assignments["SUMMARY"])
    profile_raw, _ = reviewed_native_bytes(members, source, "profile.json", NATIVE_PROFILE)
    profile = decode(profile_raw)
    # Match the fixed owner's artifact_names() projection without importing
    # or executing reviewed owner code.
    artifacts = {relative(entry["basename_template"].format(kinematic="Q4p4W2p74", **setting))
                 for scope in ("global", "settings")
                 for entry in profile["artifacts"][scope] for setting in NATIVE_SETTINGS}
    return results, pins, relative(summary), artifacts


def python_entry(path):
    """Keep the executable entry in its environment, even if it is a symlink."""
    path = Path(path)
    require(path.is_absolute() and path.is_file() and os.access(path, os.X_OK),
            "production_python_unavailable:PYTHON")
    return path.parent.resolve(strict=True) / path.name


def execution_probe(executable, root, arguments, check, *, env=None):
    try:
        result = subprocess.run([str(executable), "-B", *arguments], cwd=root, env=env,
                                capture_output=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        raise Blocked(check) from None
    require(result.returncode == 0, check)
    return result.stdout


def runtime_identity(state, *, overlay=None):
    state = dict(state)
    observed = python_entry(state.pop("executable"))
    binary = observed.resolve(strict=True)
    state["binary"] = stable_payload(binary.parent, binary.name).digest
    for key in ("prefix", "base_prefix"):
        state[key] = Path(state[key]).resolve(strict=True).as_posix()
    if overlay is not None:
        search = list(state["search"])
        require(search and Path(search.pop(0)).resolve() == overlay,
                "production_child_overlay_search_mismatch")
        state["search"] = search
    return observed, sha(encode(state))


def python_runtime(executable, root, *, env=None, overlay=None):
    state = decode(execution_probe(executable, root, ["-c", PYTHON_PROBE],
                                   "production_python_probe_failed", env=env))
    require(isinstance(state, dict) and state.get("executable"), "production_python_probe_invalid")
    return runtime_identity(state, overlay=overlay)


def executable_digest(path):
    binary = Path(path).resolve(strict=True)
    return stable_payload(binary.parent, binary.name).digest


def launcher_python(env=None):
    env = os.environ if env is None else env
    require(not env.get("BASH_ENV") and not any(key.startswith("BASH_FUNC_") for key in env),
            "production_launcher_shell_override")
    search = env.get("PATH", "")
    require(search and all(Path(entry).is_absolute() for entry in search.split(os.pathsep)),
            "production_launcher_search_path_invalid")
    executable = shutil.which("python3", path=search)
    require(executable is not None, "production_launcher_python_missing")
    return python_entry(executable)


def execution_path_map_digest(paths):
    canonical = []
    for key in EXECUTION_PATH_FIELDS:
        value = paths[key]
        canonical.append(Path(value).resolve().as_posix() if Path(value).is_absolute() else value)
    return sha(encode(canonical))


def producer_resolver(python, root, *, env=None, package_rebase=None):
    """Probe the producer's resolver without importing or executing main.py."""
    caller = root / "src/main.py"
    observed = decode(execution_probe(python, caller.parent,
        ["-c", PRODUCER_RESOLVER_PROBE, str(caller.parent), str(caller), encode(EXECUTION_PATH_FIELDS).decode()],
        "production_producer_ltsep_probe_failed", env=env))
    helper = decode(execution_probe(python, root,
        ["-c", PRODUCER_RESOLVER_PROBE, str((root / EXECUTION_DEPENDENCIES[0]).parent), ""],
        "production_helper_ltsep_import_failed", env=env))
    files = {key: Path(name).resolve(strict=True) for key, name in observed["files"].items()}
    require(files == {key: Path(name).resolve(strict=True) for key, name in helper["files"].items()},
            "production_producer_ltsep_import_disagrees")
    origins = {}
    for key, file in files.items():
        origin = file
        if package_rebase is not None:
            overlay, installed = package_rebase
            require(file.is_relative_to(overlay), "production_child_resolver_outside_overlay")
            origin = installed / file.relative_to(overlay)
        origins[key] = [origin.as_posix(), stable_payload(file.parent, file.name).digest]
    return observed["paths"], sha(encode(origins))


def execution_host(root, python, *, path_fields=None, expected=None):
    # Use PATH exactly as the owner probes and launcher will. The outer
    # executable is bound separately and its environment must agree with python3.
    launcher_entry = launcher_python()
    executable_identity = {"bootstrap_binary": executable_digest(python),
                           "python3_binary": executable_digest(launcher_entry),
                           "python3_entry": sha(launcher_entry.as_posix().encode())}
    if expected is not None:
        for key, value in executable_identity.items():
            require(expected[key] == value, "production_execution_binding_mismatch:host:" + key)
    outer_entry, outer = python_runtime(python, root)
    child_entry, child = python_runtime(launcher_entry, root)
    require(outer_entry == python and child_entry == launcher_entry and child == outer,
            "production_launcher_python_mismatch")
    producer_paths, resolver = producer_resolver(launcher_entry, root)
    if expected is not None:
        require(expected["ltsep"] == resolver, "production_execution_binding_mismatch:host:ltsep")
    if path_fields is None:
        raw = execution_probe(launcher_entry, root, [str(root / EXECUTION_DEPENDENCIES[0]), str(root)],
                              "production_ltsep_path_probe_failed")
        fields = raw.decode().strip().split(",")
        require(len(fields) == len(EXECUTION_PATH_FIELDS), "production_ltsep_path_probe_invalid")
        paths = dict(zip(EXECUTION_PATH_FIELDS, fields))
    else:
        try:
            paths = path_fields(root, root)
        except (OSError, ValueError, RuntimeError):
            raise Blocked("production_ltsep_path_probe_failed") from None
    ordinary, volatile = paths["LTANAPATH"], paths["VOLATILEPATH"]
    require(Path(ordinary).is_absolute() and Path(ordinary).resolve(strict=True) == root,
            "production_installed_repo_mismatch:LTANAPATH")
    require(Path(volatile).is_absolute() and Path(volatile).is_dir(),
            "production_volatile_root_invalid:VOLATILEPATH")
    volatile = Path(volatile).resolve(strict=True)
    require(volatile != Path(volatile.anchor) and volatile != Path.home().resolve()
            and not root.is_relative_to(volatile) and not volatile.is_relative_to(root),
            "production_volatile_root_invalid:VOLATILEPATH")
    path_digest = execution_path_map_digest(paths)
    require(execution_path_map_digest(producer_paths) == path_digest, "production_producer_ltsep_paths_disagree")
    return volatile, {**executable_identity, "python": outer,
                      "ltsep": resolver, "paths": path_digest}, launcher_entry


def production_transport_inputs(packet, environment_path):
    return [("PACKET", Path(packet)), ("ENVIRONMENT", Path(environment_path))]


def validate_writable_destinations(volatile, destinations):
    """Require regular-file destinations confined to the approved volatile root."""
    require(volatile.is_dir() and volatile.resolve() == volatile,
            "production_approved_volatile_root_changed")
    for destination, role in destinations.items():
        try:
            parent = destination.parent.resolve(strict=True)
            target = destination.resolve()
        except (OSError, RuntimeError):
            raise Blocked("production_destination_unresolvable:" + role) from None
        require(parent.is_dir() and parent.is_relative_to(volatile)
                and target.is_relative_to(volatile),
                "production_destination_outside_volatile:" + role)
        try:
            mode = destination.stat().st_mode
        except FileNotFoundError:
            require(not os.path.lexists(destination), "production_destination_not_regular:" + role)
        else:
            require(stat.S_ISREG(mode), "production_destination_not_regular:" + role)


def require_protected_files_disjoint(protected, destinations):
    """Reject both resolved-name and existing-file identity collisions."""
    targets, identities = set(), set()
    for destination, role in destinations.items():
        try:
            targets.add(destination.resolve())
            status = destination.stat()
        except FileNotFoundError:
            continue
        except (OSError, RuntimeError):
            raise Blocked("production_destination_unresolvable:" + role) from None
        identities.add((status.st_dev, status.st_ino))
    for role, file in protected:
        path = file.resolve(strict=True)
        status = path.stat()
        require(path not in targets and (status.st_dev, status.st_ino) not in identities,
                "production_input_aliases_writable_destination:" + role)


def execution_inputs(request, environment):
    payload, records = collect_files(request, environment)
    identities, protected = [], []
    for row in records:
        path = payload[row["member"]].path.resolve(strict=True)
        protected.append((row["role"], path))
        identities.append({key: row[key] for key in ("role", "path", "sha256", "bytes")})
        identities[-1]["resolved_sha256"] = sha(path.as_posix().encode())
    return sha(encode(identities)), protected


def execution_configuration(root, request, environment, spec, *, original_status=None,
                            path_fields=None, expected=None, transport_inputs=(), launcher_scope=None):
    root = Path(root).resolve(strict=True)
    artifact, output, candidate = check_production_destinations(
        root, request, environment, original_status=original_status)
    require("PYTHON" in environment, "production_python_role_missing:PYTHON")
    python = python_entry(environment["PYTHON"])
    roles = {"REPO_ROOT", "ARTIFACT_ROOT", output_declarations(request)[0]["role"],
             *(item["role"] for item in request.get("inputs", []))}
    roots = {}
    for role in sorted(roles):
        path = Path(environment[role])
        require(path.is_absolute() and path.is_dir(), "production_directory_role_invalid:" + role)
        roots[role] = sha(path.resolve(strict=True).as_posix().encode())
    roots["PYTHON"] = sha(python.as_posix().encode())
    if expected is not None:
        for role, digest in roots.items():
            require(expected["roles"][role] == digest, "production_execution_binding_mismatch:roles:" + role)
    volatile, host, launcher = execution_host(root, python, path_fields=path_fields,
                                              expected=expected["host"] if expected is not None else None)
    require(artifact == (volatile / "OUTPUT/Analysis/KaonLT").resolve()
            and artifact.is_relative_to(volatile), "production_artifact_root_mismatch:ARTIFACT_ROOT")
    require(output.parent.is_relative_to(volatile), "production_output_outside_volatile")
    require(candidate.is_dir() and candidate.is_relative_to(artifact), "production_materialization_directory_missing")
    names, pins, summary, artifacts = spec
    materialization = {}
    protected = [*transport_inputs, ("PYTHON", python), ("PYTHON3", launcher),
                 ("OWNER", root / NATIVE_OWNER), ("VERIFIER", root / "tools/kaonlt_workflow.py"),
                 *(("RESOLVER", root / path) for path in EXECUTION_DEPENDENCIES)]
    for key, name in sorted(names.items()):
        file = stable_payload(candidate, name)
        require(file.digest == pins[key], "production_materialization_hash_mismatch:" + key)
        materialization[key] = [file.digest, file.size, file.path.resolve(strict=True).as_posix()]
        protected.append(("MATERIALIZATION", file.path))
    reserved = {artifact / name: "profile_artifact" for name in sorted(artifacts)}
    reserved.update({artifact / names[key]: "staged_candidate" for key in ("f2", "f3", "f4")})
    reserved.update({
        artifact / summary: "original_summary",
        artifact / (output.stem + ".log"): "original_log",
        artifact / (output.stem + "-gate-status.json"): "original_status",
        output: "bundle",
        output.with_name(output.stem + ".log"): "delivered_log",
        output.with_name(output.stem + "-run-summary.json"): "delivered_summary",
        output.with_name(output.stem + "-gate-status.json"): "delivered_status",
    })
    inputs_digest, declared = execution_inputs(request, environment)
    require_protected_files_disjoint([*protected, *declared], reserved)
    validate_writable_destinations(volatile, reserved)
    if launcher_scope is not None:
        launcher_scope.update(protected=(*protected, *declared),
                              evidence=tuple(path for path, role in reserved.items()
                                             if role != "profile_artifact"))
    observed = {"schema": EXECUTION_SCHEMA, "roles": roots, "host": host,
                "inputs": inputs_digest,
                "materialization": sha(encode([candidate.as_posix(), materialization]))}
    return observed, (python, root, artifact, output, candidate), volatile


def check_execution_configuration(expected, observed):
    require(isinstance(expected, dict) and expected.get("schema") == EXECUTION_SCHEMA
            and set(expected) == set(observed), "production_execution_binding_missing")
    for group in ("roles", "host"):
        require(isinstance(expected[group], dict) and set(expected[group]) == set(observed[group]),
                "production_execution_inventory_mismatch:" + group)
        for key in sorted(observed[group]):
            require(expected[group][key] == observed[group][key],
                    "production_execution_binding_mismatch:" + group + ":" + key)
    for key in ("inputs", "materialization"):
        require(expected[key] == observed[key], "production_execution_binding_mismatch:" + key)


def invocation_receipt(source, published, *, child_verified=False):
    return {"schema": EXECUTION_SCHEMA, "handoff_digest": source["handoff_digest"],
            "commit": published["commit"], "execution_digest": sha(encode(source["execution"])),
            "child_environment_verified": child_verified}


def check_packet_execution(members, request, source):
    spec = native_execution_spec(members, source) if (
        request.get("production", {}).get("owner") == NATIVE_OWNER) else None
    record = source.get("execution")
    if spec is None:
        require(record is None, "unexpected_production_execution_binding")
    else:
        require(isinstance(record, dict) and set(record) == {"schema", "roles", "host", "inputs", "materialization"}
                and record["schema"] == EXECUTION_SCHEMA, "production_execution_binding_missing")
        roles = {"REPO_ROOT", "ARTIFACT_ROOT", "PYTHON", output_declarations(request)[0]["role"],
                 *(item["role"] for item in request.get("inputs", []))}
        for field, keys in (("roles", roles), ("host", {"python", "python3_entry", "python3_binary",
                                                        "bootstrap_binary", "ltsep", "paths"})):
            require(isinstance(record[field], dict) and set(record[field]) == keys
                    and all(isinstance(v, str) and HEX64.fullmatch(v) for v in record[field].values()),
                    "production_execution_inventory_invalid:" + field)
        require(all(isinstance(record[key], str) and HEX64.fullmatch(record[key])
                    for key in ("inputs", "materialization")), "production_execution_identity_invalid")
    return spec


def validate_execution_receipt(status, source, published, *, success):
    if "execution" not in source:
        require("execution_binding" not in status, "unexpected_production_execution_binding")
        return
    actual = status.get("execution_binding")
    require(isinstance(actual, dict), "owner_execution_binding_missing")
    child = actual.get("child_environment_verified")
    require(type(child) is bool and actual == invocation_receipt(source, published, child_verified=child),
            "owner_execution_binding_mismatch")
    require(child or not (success or status.get("analysis_started") is True),
            "owner_child_execution_binding_missing")


def validate_retrieved_execution_receipt(status, owner, commit):
    """Check the original recorded binding using the reviewed producer source."""
    if "PACKET_EXECUTION_SCHEMA" not in owner:
        require("execution_binding" not in status, "unexpected_production_execution_binding")
        return
    actual = status.get("execution_binding")
    require(isinstance(actual, dict), "owner_execution_binding_missing")
    require(owner["PACKET_EXECUTION_SCHEMA"] == EXECUTION_SCHEMA
            and set(actual) == {"schema", "commit", "handoff_digest", "execution_digest",
                                "child_environment_verified"}
            and actual["schema"] == EXECUTION_SCHEMA and actual["commit"] == commit
            and all(isinstance(actual[key], str) and HEX64.fullmatch(actual[key])
                    for key in ("handoff_digest", "execution_digest")),
            "owner_execution_binding_mismatch")
    require(actual["child_environment_verified"] is True, "owner_child_execution_binding_missing")


def validate_native(members, request, source):
    """One cross-record admission path for ingestion, verify and evidence review.

    This checks original recorded execution evidence, not scientific truth or
    authenticated receipt authorship. Unsupported schemas stay unsupported.
    """
    retrieval = request["operation"] == "retrieval"
    p = ({"owner": NATIVE_OWNER, "native": request["retrieval_evidence"], "mode": "full"}
         if retrieval else request["production"])
    outputs = request["inputs"] if retrieval else production_route(request, source, members)
    require("native" in p, "native_configuration_expectations_missing")
    require("publication.json" in members, "publication_review_missing")
    reviews_pass(members, request, source)
    commit = (request["inputs"][0]["producer"] if retrieval else
              decode(members["publication.json"])["commit"])
    require(HEX40.fullmatch(str(commit)), "native_original_producer_identity_missing")
    if retrieval:
        check_native_producer_source(source, commit)
    status_raw = members.get("native/result/owner-status.json")
    require(isinstance(status_raw, bytes), "native_original_owner_status_missing")
    status = decode(status_raw)
    native_status_schema(status)
    require(status.get("status") == "success" and status.get("stage") == "complete"
            and status.get("failure_reason") is None, "owner_not_successful")
    require(status.get("source_commit") == commit, "owner_source_mismatch")
    profile, owner = native_sources(members, source)
    if retrieval:
        validate_retrieved_execution_receipt(status, owner, commit)
    else:
        validate_execution_receipt(status, source, decode(members["publication.json"]), success=True)
    require(type(status.get("analysis_returncode")) is int and status["analysis_returncode"] == 0,
            "analysis_not_successful")
    for flag in NATIVE_SUCCESS_FLAGS:
        require(status.get(flag) is True, "owner_gate_incomplete:" + flag)
    has_child_boundary = "child_boundary" in status
    if has_child_boundary:
        require(native_child_boundary(status, native_diagnostic(status), status["stage"]) is not None,
                "owner_child_boundary_conflict")
    require(status.get("kinematic") == "Q4p4W2p74" and status.get("settings") == NATIVE_SETTINGS,
            "native_owner_setting_mismatch")
    require(len(outputs) == 1 and outputs[0]["path"].endswith(".zip"),
            "native_output_scope_unsupported:one_native_zip_required")
    output = outputs[0]
    name = "payload/" + output["role"] + "/" + output["path"]
    require(name in members, "native_bundle_missing")
    zip_identity = status.get("zip_identity")
    native_identity(members[name], zip_identity, "owner_zip")
    original_path = zip_identity.get("path")
    require(isinstance(original_path, str) and status.get("expected_zip_path") == original_path
            and original_path.replace("\\", "/").endswith("/" + output["path"]),
            "native_attempt_mismatch")
    if not retrieval:
        require(sha(original_path.encode("utf-8")) == p["native"]["attempt_sha256"],
                "native_attempt_expectation_mismatch")
    else:
        require(request["inputs"][0]["cohort"] == sha(encode(zip_identity)),
                "native_retrieval_expectations_mismatch")
    companion = status.get("companion_evidence", {})
    require(isinstance(companion, dict) and set(companion) == {"log", "run_summary"},
            "native_identity_missing:companion_inventory")
    for key, filename in (("log", "analysis.log"), ("run_summary", "run-summary.json")):
        raw = members.get("native/result/" + filename)
        require(isinstance(raw, (FilePayload, ArchivePayload) if key == "log" else bytes),
                "native_companion_missing:" + key)
        native_identity(raw, companion.get(key), "companion_" + key)
        suffix = ".log" if key == "log" else "-run-summary.json"
        require(companion[key].get("path") == original_path[:-4] + suffix,
                "native_companion_attempt_mismatch:" + key)
    require(status.get("delivered_gate_status_path") == original_path[:-4] + "-gate-status.json",
            "native_status_delivery_mismatch")
    summary_raw = members["native/result/run-summary.json"]
    summary = decode(summary_raw)
    require(isinstance(summary, dict), "native_summary_record_invalid")
    require(summary.get("schema_version") == "e8_4_fix5_canonical_five_run_summary/v1"
            and summary.get("source_commit") == commit and summary.get("settings") == NATIVE_SETTINGS,
            "native_summary_identity_mismatch")
    require(summary.get("analysis_command") == owner.get("COMMAND") ==
            ["./run_Prod_Analysis.sh", "4p4", "2p74"] and p["mode"] == "full",
            "native_analysis_invocation_mismatch")
    require(type(summary.get("analysis_returncode")) is int and summary["analysis_returncode"] == 0
            and summary.get("log_sha256") == member_identity(members[NATIVE_LOG_MEMBER])["sha256"],
            "native_summary_log_mismatch")
    if has_child_boundary:
        for field in ("ordinary_checkout_preservation", "installed_ltsep_preservation"):
            require(encode(summary.get(field)) == encode(status[field]), "owner_child_boundary_conflict")
    require(isinstance(summary.get("analysis_worktree"), dict)
            and summary.get("analysis_worktree") == status.get("analysis_worktree")
            and summary.get("analysis_worktree", {}).get("head") == commit
            and summary["analysis_worktree"].get("detached") is True
            and summary["analysis_worktree"].get("owner_created") is True,
            "native_execution_source_mismatch")
    require(summary.get("zip_identity", {}).get("path") == original_path,
            "native_summary_attempt_mismatch")
    original_log = status.get("analysis_log_path")
    require(isinstance(original_log, str) and original_log.endswith(".log")
            and PurePosixPath(original_log).name == PurePosixPath(original_path).stem + ".log"
            and summary.get("zip_identity", {}).get("success_receipt") ==
                original_log[:-4] + "-gate-status.json", "native_original_status_link_missing")
    checker = summary.get("setting_verification")
    require(isinstance(checker, list) and all(isinstance(r, dict) for r in checker)
            and [{k: r.get(k) for k in ("phi", "epsilon")}
            for r in checker] == NATIVE_SETTINGS and all(
                r.get("renderer_failures") == [] and type(r.get("page_count")) is int
                and r["page_count"] > 0 and r.get("producer_e8_4_authority_and_parent_gates_passed") is True
                for r in checker), "native_checker_coverage_invalid")
    for checks in (status.get("collector_source_checks"), summary.get("collector_source_checks")):
        require(isinstance(checks, list) and len(checks) == len(NATIVE_CHECKS)
                and all(isinstance(c, dict) for c in checks)
                and {c.get("name") for c in checks} == NATIVE_CHECKS
                and all(type(c.get("returncode")) is int
                and c["returncode"] == 0 for c in checks), "native_source_checks_incomplete")
    require(status["collector_source_checks"] == summary["collector_source_checks"],
            "native_source_checks_conflict")
    with native_archive(members[name]) as archive:
        names = archive.namelist()
        require(len(names) == len(set(names)), "native_duplicate_member")
        for info in archive.infolist():
            relative(info.filename.rstrip("/") if info.is_dir() else info.filename)
            require(stat.S_IFMT(info.external_attr >> 16) in {
                0, stat.S_IFDIR if info.is_dir() else stat.S_IFREG}, "native_member_type_invalid")
        require(archive.testzip() is None, "native_crc_failed")
        manifest = native_json(archive, "manifest.json")
        require(manifest.get("schema_version") == "pion_hgcer_validation_bundle/v4"
                and manifest.get("complete") is True and manifest.get("errors") == [],
                "native_manifest_incomplete")
        require(manifest.get("git_head") == commit and manifest.get("required_analysis_commit") == commit
                and manifest.get("validation_profile") == profile["validation_profile"]
                and manifest.get("requested_kinematic") == "Q4p4W2p74"
                and manifest.get("requested_settings") == NATIVE_SETTINGS,
                "native_manifest_identity_mismatch")
        # Collection re-runs source checks in another detached worktree. Timings,
        # paths and test stdout need not equal the owner's earlier preflight.
        collection_checks = manifest.get("source_checks")
        require(isinstance(collection_checks, list) and len(collection_checks) == len(NATIVE_CHECKS)
                and all(isinstance(c, dict) for c in collection_checks)
                and {c.get("name") for c in collection_checks} == NATIVE_CHECKS
                and all(type(c.get("returncode")) is int and c["returncode"] == 0 for c in collection_checks)
                and manifest.get("required_analysis_commit_is_ancestor") is True
                and manifest.get("unexpected_committed_files_after_required_analysis_commit") == [],
                "native_manifest_source_checks_mismatch")
        rows = manifest.get("settings", [])
        require(isinstance(rows, list) and all(isinstance(r, dict) for r in rows)
                and [{k: r.get(k) for k in ("phi", "epsilon")} for r in rows] == NATIVE_SETTINGS,
                "native_manifest_setting_mismatch")
        expected = {"manifest.json", "source_state.txt", "source_checks.txt", "global/"}
        artifact_records, entries = summary.get("artifacts"), {}
        require(isinstance(artifact_records, dict), "native_owner_inventory_missing")
        for row, scope, prefix in [(manifest, "global", "global")] + [
                (r, "settings", r["phi"] + "_" + r["epsilon"]) for r in rows]:
            inventory = row.get("global_artifacts" if scope == "global" else "artifacts", {})
            require(isinstance(inventory, dict)
                    and set(inventory) == {d["key"] for d in profile["artifacts"][scope]},
                    "native_inventory_keys_mismatch")
            expected.add(prefix + "/")
            for declaration in profile["artifacts"][scope]:
                basename = declaration["basename_template"].format(kinematic="Q4p4W2p74", **(
                    {} if scope == "global" else {k: row[k] for k in ("phi", "epsilon")}))
                entry = inventory[declaration["key"]]
                path = prefix + "/" + basename
                require(isinstance(entry, dict) and entry.get("archive_path") == path
                        and entry.get("status") == "exists",
                        "native_artifact_path_mismatch:" + path)
                if declaration["kind"] == "json":
                    require(entry.get("json_status") == "valid", "native_json_check_missing:" + path)
                    native_json(archive, path)
                elif declaration["key"] == "procedure_pdf":
                    with archive.open(path) as stream:
                        require(stream.read(5) == b"%PDF-", "native_pdf_header_invalid:" + path)
                expected.add(path)
                with archive.open(path) as stream:
                    digest, size = digest_stream(stream)
                identity = {"sha256": digest, "bytes": size}
                native_identity(ArchivePayload(None, path, digest, size),
                                entry, path, "byte_size")
                if declaration["key"].startswith("candidate_"):
                    require(digest == owner.get("MATERIALIZATION_SHA256", {}).get(declaration["key"][-2:]),
                            "native_frozen_candidate_mismatch:" + path)
                if declaration["key"] == "run_summary":
                    require(archive.read(path) == summary_raw, "native_summary_copy_mismatch")
                else:
                    native_identity(ArchivePayload(None, path, digest, size),
                                    artifact_records.get(basename), "owner_artifact:" + basename)
                entries[path] = entry
        require(set(names) == expected, "native_archive_inventory_mismatch")
        summary_basename = owner["SUMMARY"]
        require(set(artifact_records) == {PurePosixPath(n).name for n in entries
                if PurePosixPath(n).name != summary_basename}, "native_owner_inventory_mismatch")
        for eps in ("lowe", "highe"):
            prefix = "Left_" + eps + "/kaon_FullAnalysis_Q4p4W2p74_" + eps
            full = native_json(archive, prefix + ".json")
            ledger = native_json(archive, prefix + "_correction_ledger_no_empirical_residual.json")
            inp = full.get("inpDict")
            require(isinstance(inp, dict) and inp and isinstance(ledger.get("resolved_optimizer_settings"), dict)
                    and ledger["resolved_optimizer_settings"], "native_effective_configuration_missing:" + eps)
            histlist = full.get("histlist")
            require(isinstance(histlist, list) and all(isinstance(h, dict) for h in histlist)
                    and all(inp.get(k) == v for k, v in {"Q2": "4p4", "W": "2p74",
                    "ParticleType": "kaon", "EPSSET": eps[:-1],
                    "OutFilename": "FullAnalysis_Q4p4W2p74_" + eps}.items())
                    and ledger.get("active_profile") == "no_empirical_residual"
                    and inp.get("bg_active_profile") == "no_empirical_residual"
                    and Counter(h.get("phi_setting") for h in histlist)
                    == Counter(s["phi"] for s in NATIVE_SETTINGS if s["epsilon"] == eps),
                    "native_configuration_identity_mismatch:" + eps)
            require(sha(encode(native_scientific_configuration(
                    inp, ledger["resolved_optimizer_settings"], members["native/source/background_config.py"])))
                    == p["native"]["configuration_sha256"][eps], "native_configuration_mismatch:" + eps)
    execution = {}
    if retrieval and "execution_binding" in status:
        execution = {"execution_receipt_sha256": sha(status_raw),
                     "execution_binding_status": "RECORDED / PRODUCTION APPROVAL NOT REVERIFIED"}
    return {"producer_commit": summary["source_commit"], "execution_owner": p["owner"],
            "collector_commit": manifest["git_head"], "cohort": sha(encode(zip_identity)),
            "original_output_path_sha256": sha(original_path.encode("utf-8")),
            "historical_sha256": zip_identity["sha256"], "observed_sha256": zip_identity["sha256"],
            "configuration_sha256": p["native"]["configuration_sha256"],
            "provenance_status": "ORIGINAL RECORDS CHECKED / SCIENTIFIC ACCEPTANCE NOT VERIFIED", **execution}


def packet_read(path, *, diagnostic_only=False):
    members = archive_read(path)
    require({"request.json", "source.json"} <= set(members), "packet_missing_records")
    request = validate_request(decode(members["request.json"]))
    source = decode(members["source.json"])
    require(source.get("digest") == sha(encode(source.get("entries"))), "source_digest_mismatch")
    require(source.get("handoff_digest") == handoff_digest(members, source), "handoff_content_changed")
    if request["operation"] == "production" and not diagnostic_only:
        production_route(request, source, members)
        check_packet_execution(members, request, source)
    expected_inputs = {"payload/" + i["role"] + "/" + i["path"] for i in request.get("inputs", [])}
    if request["operation"] == "analysis":
        require(set(source.get("input_members", [])) == expected_inputs, "analysis_input_inventory_mismatch")
        if expected_inputs:
            records = decode(members.get("inputs.json", b"null"))
            require(isinstance(records, list) and len(records) == len(expected_inputs)
                    and {r.get("member") for r in records} == expected_inputs,
                    "analysis_input_records_missing")
            declared = {(i["role"], i["path"]): i for i in request["inputs"]}
            for r in records:
                original = declared.get((r.get("role"), r.get("path")))
                require(original is not None and r["member"] in members
                        and member_identity(members[r["member"]]) == {"sha256": r.get("sha256"), "bytes": r.get("bytes")}
                        and all(r.get(k) == original[k] for k in ("producer", "cohort"))
                        and r.get("historical_sha256") == original["sha256"]
                        and r.get("observed_sha256") == r["sha256"]
                        and (original["sha256"] is None or original["sha256"] == r["sha256"])
                        and r.get("provenance_status") == "DECLARED / NOT VERIFIED",
                        "analysis_input_identity_mismatch")
    for name, raw in members.items():
        if name.startswith("reviews/"):
            gate = name.removeprefix("reviews/").removesuffix(".json")
            require(gate in REVIEW_CHECKS, "review_gate_invalid")
            receipt = decode(raw)
            check_receipt(receipt, gate, review_binding(request, source, gate, members))
            for item in receipt["evidence"]:
                evidence_name = "evidence/" + gate + "/" + relative(item["reference"])
                require(evidence_name in members and isinstance(members[evidence_name], bytes)
                        and sha(members[evidence_name]) == item["sha256"], "review_evidence_bytes_mismatch")
    gates = required_gates(request["operation"])
    for index, gate in enumerate(gates):
        if "reviews/" + gate + ".json" in members:
            require(all("reviews/" + prior + ".json" in members for prior in gates[:index]),
                    "review_order_invalid")
    if "result.json" in members:
        result = decode(members["result.json"])
        if request["operation"] == "production" or "retrieval_evidence" in request:
            native = validate_native(members, request, source)
            require(result.get("native_provenance") == native, "native_result_claims_mismatch")
        require(all(result.get(k) == v for k, v in binding(request, source).items()),
                "result_binding_mismatch")
        records = result.get("inputs") if request["operation"] == "retrieval" else result.get("outputs")
        require(isinstance(records, list), "result_file_records_missing")
        declared = {(item["role"], item["path"]): item for item in request.get("inputs", [])}
        if request["operation"] == "production":
            declared = {(item["role"], item["path"]): None for item in output_declarations(request)}
        require(len(records) == len(declared) and {(r["role"], r["path"]) for r in records} == set(declared),
                "result_file_set_mismatch")
        for record in records:
            name = "payload/" + record["role"] + "/" + relative(record["path"])
            require(record.get("member") == name and name in members
                    and member_identity(members[name]) == {"sha256": record["sha256"], "bytes": record["bytes"]},
                    "result_file_identity_mismatch")
            prior = declared[(record["role"], record["path"])]
            if prior is not None and "retrieval_evidence" not in request:
                require(all(record.get(k) == prior[k] for k in ("producer", "cohort"))
                        and (prior["sha256"] is None or prior["sha256"] == record["sha256"]),
                        "result_producer_or_cohort_mismatch")
                require(record.get("historical_sha256") == prior["sha256"]
                        and record.get("observed_sha256") == record["sha256"]
                        and record.get("provenance_status") == "DECLARED / NOT VERIFIED"
                        and record.get("prior_hash_verified") is (prior["sha256"] is not None),
                        "result_provenance_labels_invalid")
            elif request["operation"] == "production" or "retrieval_evidence" in request:
                require(record.get("producer") == native["producer_commit"]
                        and record.get("cohort") == native["cohort"]
                        and record.get("historical_sha256") == native["historical_sha256"]
                        and record.get("observed_sha256") == native["observed_sha256"]
                        and record.get("provenance_status") == native["provenance_status"]
                        and record.get("prior_hash_verified") is True, "native_output_claims_mismatch")
                if prior is not None:
                    require(record["producer"] == prior["producer"] and record["cohort"] == prior["cohort"]
                            and (prior["sha256"] is None or record["sha256"] == prior["sha256"]),
                            "native_retrieval_expectations_mismatch")
        require(result.get("operation") == request["operation"] and result.get("owner_success") is True
                and result.get("scientific_acceptance") == "NOT VERIFIED", "result_claims_invalid")
        if request["operation"] == "retrieval":
            require(result.get("collector_commit") == decode(members["publication.json"])["commit"],
                    "retrieval_collector_identity_mismatch")
    if "reviews/evidence_review.json" in members:
        require("result.json" in members and decode(members["result.json"]).get("owner_success") is True,
                "owner_not_successful")
    permitted = {"request.json", "source.json", "handoff.txt", "review/tracked.diff",
                 *("context/" + name for name in CORE),
                 *("review/additions/" + name for name in request.get("new_files", []))}
    if request.get("contract"):
        permitted.add("contract.md")
    if source.get("input_members"):
        permitted.update(source["input_members"])
        permitted.add("inputs.json")
    for gate in [*gates, "evidence_review"]:
        name = "reviews/" + gate + ".json"
        if name in members:
            permitted.add(name)
            permitted.update("evidence/" + gate + "/" + item["reference"]
                             for item in decode(members[name])["evidence"])
    if "publication.json" in members:
        require(request["operation"] != "analysis", "analysis_has_no_farm_publication_gate")
        published = decode(members["publication.json"])
        require(all(published.get(k) == v for k, v in binding(request, source).items())
                and HEX40.fullmatch(str(published.get("commit", ""))), "publication_binding_mismatch")
        permitted.add("publication.json")
    if "result.json" in members:
        permitted.add("result.json")
        result = decode(members["result.json"])
        permitted.update(item["member"] for item in result.get("inputs", result.get("outputs", [])))
        if request["operation"] == "production" or "retrieval_evidence" in request:
            permitted.update("native/result/" + n for n in (
                "owner-status.json", "analysis.log", "run-summary.json"))
    if request.get("production", {}).get("owner") == NATIVE_OWNER or "retrieval_evidence" in request:
        permitted.update("native/source/" + n for n, _ in NATIVE_SOURCE_FILES)
    if request["operation"] == "production":
        permitted.update("native/source/" + n for n, _, _ in PRODUCTION_SUPPORT_FILES
                         if "native/source/" + n in members)
    require(set(members) == permitted, "packet_member_set_mismatch")
    return members, request, source


def prepare(root, request, output, environment=None):
    request = validate_request(request)
    health_digest = memory_health(root)
    source = snapshot(root, request)
    source["memory_health_receipt_sha256"] = health_digest
    if "retrieval_evidence" in request:
        producer = request["inputs"][0]["producer"]
        require(HEX40.fullmatch(str(producer)), "native_original_producer_identity_missing")
        try:
            tree = git(root, "ls-tree", "-r", "-z", producer, "--", *(path for _, path in NATIVE_SOURCE_FILES))
        except Blocked as exc:
            raise Blocked("native_original_owner_source_unavailable:" + producer) from exc
        blobs = {}
        for row in tree.split(b"\0"):
            if row:
                metadata, name = row.split(b"\t", 1)
                mode, kind, blob = metadata.decode().split()
                require(mode in {"100644", "100755"} and kind == "blob", "native_original_source_type")
                blobs[name.decode()] = blob
        for _, path in NATIVE_SOURCE_FILES:
            require(blobs.get(path) == (source["entries"].get(path) or {}).get("blob")
                    and path in blobs, "native_original_owner_source_incompatible:" + path)
        source["native_producer_source"] = {"commit": producer, "blobs": blobs}
    members = {"request.json": encode(request), "source.json": encode(source)}
    if request.get("production", {}).get("owner") == NATIVE_OWNER or "retrieval_evidence" in request:
        for name, path in NATIVE_SOURCE_FILES:
            require(source["entries"].get(path), "native_source_not_reviewed:" + path)
            members["native/source/" + name] = contained(root, path).read_bytes()
    if request["operation"] == "production":
        production_route(request, source, members, root=root)
        for name, path, _ in PRODUCTION_SUPPORT_FILES:
            members["native/source/" + name] = contained(root, path).read_bytes()
        production_route(request, source, members)
        spec = native_execution_spec(members, source)
        if spec is not None:
            require(environment is not None, "prepare_production_execution_environment_missing")
            source["execution"], _, _ = execution_configuration(root, request, environment, spec)
        elif environment is not None:
            collect_files(request, environment)
            check_production_destinations(root, request, environment)
    source["input_members"] = []
    if request["operation"] == "analysis" and request.get("inputs"):
        require(environment is not None, "analysis_inputs_environment_missing")
        payload, records = collect_files(request, environment)
        members.update(payload)
        source["input_members"] = sorted(payload)
        members["inputs.json"] = encode(records)
    for name in CORE:
        members["context/" + name] = contained(root, name).read_bytes().replace(b"\r\n", b"\n")
    if request.get("contract"):
        members["contract.md"] = contained(root, request["contract"]).read_bytes()
    names = sorted(source["entries"])
    members["review/tracked.diff"] = git(root, "diff", "--binary", "HEAD", "--", *names)
    for name in request.get("new_files", []):
        require(not (root / name).is_symlink(), "new_review_symlink_unsupported")
        members["review/additions/" + name] = contained(root, name).read_bytes()
    members["handoff.txt"] = ("Read context in the required startup order, then request.json.\n"
        "Check this packet with tools/kaonlt_workflow.py. Reviews are external attestations.\n"
        "No scientific admission, production execution, commit or push is granted by a packet.\n").encode()
    check_source(root, request, source)
    source["handoff_digest"] = handoff_digest(members, source)
    members["source.json"] = encode(source)
    archive_write(output, members)
    return binding(request, source)


def check_source(root, request, source):
    current = snapshot(root, request)
    require(current["digest"] == source["digest"], "source_or_current_drift")


def required_gates(operation):
    return ["work_review", "user_approval", "diff_review"] if operation == "production" else [
        "user_approval", "diff_review"] if operation == "retrieval" else ["work_review"]


def check_receipt(receipt, gate, expected):
    require(isinstance(receipt, dict) and set(receipt) == set(expected) | {
        "actor", "status", "checks", "evidence"},
        "review_fields")
    require(all(receipt[k] == v for k, v in expected.items()), "stale_review_binding")
    require(isinstance(receipt["actor"], str) and receipt["actor"].strip(), "review_actor_missing")
    require(receipt["status"] == "PASS", "review_failed:" + gate)
    require(isinstance(receipt["checks"], dict)
            and set(receipt["checks"]) == REVIEW_CHECKS[gate]
            and all(v == "PASS" for v in receipt["checks"].values()), "review_checks_failed:" + gate)
    require(isinstance(receipt["evidence"], list) and receipt["evidence"], "review_evidence_missing")
    for item in receipt["evidence"]:
        require(isinstance(item, dict) and set(item) == {"reference", "sha256"}
                and isinstance(item["reference"], str) and item["reference"].strip()
                and HEX64.fullmatch(str(item["sha256"])), "review_evidence_identity")
        relative(item["reference"])


def record(packet, gate, receipt, output, evidence_root=None, *, root=None):
    members, request, source = packet_read(packet)
    require_legacy_production_source(root, members, request, source)
    require(gate in REVIEW_CHECKS, "review_gate_invalid")
    gates = required_gates(request["operation"])
    if gate == "evidence_review":
        require("result.json" in members, "result_not_collected")
        require(decode(members["result.json"]).get("owner_success") is True,
                "owner_not_successful")
    else:
        require(gate in gates, "review_gate_not_applicable")
        for prior in gates[:gates.index(gate)]:
            require("reviews/" + prior + ".json" in members, "review_prerequisite:" + prior)
    name = "reviews/" + gate + ".json"
    require(name not in members, "review_already_recorded")
    check_receipt(receipt, gate, review_binding(request, source, gate, members))
    evidence_root = Path(evidence_root) if evidence_root is not None else Path(packet).parent
    for item in receipt["evidence"]:
        path = contained(evidence_root, item["reference"])
        require(path.stat().st_size <= 32 * 1024 * 1024, "review_evidence_too_large")
        raw = path.read_bytes()
        require(raw and sha(raw) == item["sha256"], "review_evidence_bytes_mismatch")
        evidence_name = "evidence/" + gate + "/" + item["reference"]
        require(evidence_name not in members, "review_evidence_duplicate")
        members[evidence_name] = raw
    members[name] = encode(receipt)
    archive_write(output, members)


def reviews_pass(members, request, source):
    for gate in required_gates(request["operation"]):
        name = "reviews/" + gate + ".json"
        require(name in members, "review_missing:" + gate)
        check_receipt(decode(members[name]), gate, binding(request, source))


def publication(root, request, source, remote="origin"):
    require(remote == "origin", "publication_remote_must_be_origin")
    url = git(root, "remote", "get-url", remote).decode().strip()
    require(url in {"https://github.com/trottar/lt_analysis.git",
                    "https://github.com/trottar/lt_analysis",
                    "git@github.com:trottar/lt_analysis.git"}, "wrong_publication_repository")
    rows = git(root, "ls-remote", remote, "refs/heads/test").decode().splitlines()
    require(len(rows) == 1, "publication_ref_missing")
    commit = rows[0].split()[0]
    require(HEX40.fullmatch(commit), "publication_sha_invalid")
    # Read only: no fetch, index change or ref update. The user's checkout must
    # already have the observed publication object before synchronization.
    tree = git(root, "ls-tree", "-r", "-z", commit)
    published = {}
    for row in tree.split(b"\0"):
        if row:
            metadata, name = row.split(b"\t", 1)
            mode, kind, blob = metadata.decode().split()
            if kind == "blob":
                published[name.decode()] = {"mode": mode, "blob": blob}
    for name, identity in source["entries"].items():
        require(published.get(name) == identity, "published_source_mismatch:" + name)
    return {"commit": commit, **binding(request, source), "ref": "refs/heads/test"}


def synchronize(root, packet, output):
    members, request, source = packet_read(packet)
    reviews_pass(members, request, source)
    check_source(root, request, source)
    if request["operation"] == "production":
        production_route(request, source, members, root=root)
    require(request["operation"] != "analysis", "analysis_has_no_farm_publication_gate")
    require("publication.json" not in members, "publication_already_recorded")
    members["publication.json"] = encode(publication(root, request, source))
    archive_write(output, members)


def farm_ready(root, packet):
    members, request, source = packet_read(packet)
    require(request["operation"] in {"production", "retrieval"}, "analysis_cannot_run_farm")
    reviews_pass(members, request, source)
    check_source(root, request, source)
    if request["operation"] == "production":
        production_route(request, source, members, root=root)
    memory_health(root)
    require("publication.json" in members, "publication_review_missing")
    observed = publication(root, request, source)
    require(decode(members["publication.json"]) == observed, "publication_changed_since_review")
    return members, request, source, observed


def tcsh_token(value, commit):
    # Deliberately small token grammar, with externally configured path roles.
    # No eval, shell snippets, substitutions, embedded quotes or history syntax.
    value = value.replace("{SOURCE_COMMIT}", commit)
    roles = re.findall(r"\{([A-Z][A-Z0-9_]*)\}", value)
    require(all(r in {"REPO_ROOT", "ARTIFACT_ROOT", "BUNDLE_ROOT", "PACKET", "ENVIRONMENT"}
                for r in roles), "command_unknown_role")
    residue = re.sub(r"\{[A-Z][A-Z0-9_]*\}", "ROLE", value)
    require(re.fullmatch(r"[A-Za-z0-9_./=:+-]+", residue) is not None, "command_token_unsafe")
    for role in roles:
        value = value.replace("{" + role + "}", "${KAONLT_" + role + "}")
    return '"' + value + '"'


def private_tcsh_token(value):
    # tcsh expands history even inside quotes. Keep the private grammar closed,
    # including rejecting substitution, escapes, newlines and glob characters.
    require(re.fullmatch(r"[A-Za-z0-9_./:+,=@% -]+", value) is not None,
            "production_private_shell_token_unsafe")
    return '"' + value + '"'


def resolved_invocation_args(request, published, paths):
    _, root, artifact, output, candidate = paths
    values = {"--source-commit": published["commit"], "--repo": root.as_posix(),
              "--outdir": artifact.as_posix(), "--output": output.as_posix(),
              "--candidate-materialization-dir": candidate.as_posix()}
    return [token for option in request["production"]["argv"][::2] for token in (option, values[option])]


def packet_transport_digest(packet):
    packet = Path(packet).resolve(strict=True)
    return stable_payload(packet.parent, packet.name).digest


def verify_owner_invocation(root, packet, environment_path, expected, argv, owner_file,
                            actual_python, *, original_status=None, path_fields=None,
                            actual_runtime=None, launcher_scope=None):
    require(HEX64.fullmatch(expected) and packet_transport_digest(packet) == expected,
            "production_invocation_packet_mismatch")
    members, request, source, published = farm_ready(root, packet)
    require(request["operation"] == "production" and "execution" in source,
            "production_reviewed_execution_binding_required")
    root = Path(root).resolve(strict=True)
    require(git(root, "rev-parse", "HEAD").decode().strip() == published["commit"],
            "production_checkout_commit_mismatch")
    require(Path(owner_file).resolve(strict=True) == (root / NATIVE_OWNER).resolve(strict=True)
            and not (root / NATIVE_OWNER).is_symlink(), "production_executing_owner_mismatch")
    options = request["production"]["argv"][::2]
    require(len(argv) == 2 * len(options) and list(argv[::2]) == options,
            "production_invocation_options_mismatch")
    environment = environment_read(environment_path)
    spec = check_packet_execution(members, request, source)
    observed, paths, volatile = execution_configuration(root, request, environment, spec,
        original_status=original_status, path_fields=path_fields,
        expected=source["execution"], transport_inputs=production_transport_inputs(packet, environment_path),
        launcher_scope=launcher_scope)
    check_execution_configuration(source["execution"], observed)
    require(python_entry(actual_python) == paths[0], "production_executing_python_mismatch")
    if actual_runtime is not None:
        require(runtime_identity(actual_runtime)[1] == observed["host"]["python"],
                "production_executing_python_environment_mismatch")
    approved = resolved_invocation_args(request, published, paths)
    for option, actual, wanted in zip(approved[::2], argv[1::2], approved[1::2]):
        require(actual == wanted if option == "--source-commit" else
                Path(actual).is_absolute() and Path(actual).resolve() == Path(wanted),
                "production_invocation_argument_mismatch:" + option)
    require(packet_transport_digest(packet) == expected, "production_invocation_packet_changed")
    return invocation_receipt(source, published), observed, paths, volatile


def command(root, packet, environment=None, *, environment_path=None, with_return=False):
    if with_return:
        with integrated_git_scope():
            plan = integrated_plan(root, packet, environment_path, environment)
        python, repo, _, _, _ = plan["paths"]
        argv = [python.as_posix(), "-B", (repo / "tools/kaonlt_workflow.py").as_posix(),
                "--root", repo.as_posix(), "run-with-return", "--packet", plan["packet"].as_posix(),
                "--environment", plan["environment_path"].as_posix(), "--binding", plan["binding"]]
        return ("cd " + private_tcsh_token(repo.as_posix()) + " && /usr/bin/env "
                + " ".join(private_tcsh_token(arg) for arg in argv) + "\n")
    members, request, source, observed = farm_ready(root, packet)
    commit = observed["commit"]
    if request["operation"] == "production":
        require(environment is not None, "command_production_environment_missing")
        if request.get("inputs"):
            collect_files(request, environment)
        require("execution" in source, "production_reviewed_execution_binding_required")
        require(environment_path is not None, "production_environment_file_required")
        packet = Path(packet).resolve(strict=True)
        environment_path = Path(environment_path).resolve(strict=True)
        require(environment_read(environment_path) == environment, "production_environment_file_mismatch")
        spec = check_packet_execution(members, request, source)
        observed_binding, paths, _ = execution_configuration(root, request, environment, spec,
            expected=source["execution"], transport_inputs=production_transport_inputs(packet, environment_path))
        check_execution_configuration(source["execution"], observed_binding)
        python, repo, _, _, _ = paths
        owner = repo / NATIVE_OWNER
        require(not owner.is_symlink(), "production_executing_owner_mismatch")
        # Bind the digest of the same synchronized packet checked by farm_ready.
        digest = packet_transport_digest(packet)
        rebound, _, _, _ = farm_ready(root, packet)
        require(rebound.keys() == members.keys() and all(
            member_identity(rebound[name]) == member_identity(raw) for name, raw in members.items())
            and packet_transport_digest(packet) == digest, "production_invocation_packet_changed")
        verifier_name = "tools/kaonlt_workflow.py"
        verifier_bytes = contained(repo, verifier_name).read_bytes()
        verifier_blob = verifier_bytes.replace(b"\r\n", b"\n")
        require(hashlib.sha1(b"blob " + str(len(verifier_blob)).encode() + b"\0" + verifier_blob).hexdigest()
                == source["entries"][verifier_name]["blob"], "production_local_verifier_changed")
        anchor = digest + "." + sha(verifier_bytes)
        private_values = [key + "=" + value for key, value in zip(EXECUTION_TRANSPORT,
                            (packet.as_posix(), environment_path.as_posix(), anchor))]
        argv = [*private_values, python.as_posix(), "-B", owner.as_posix(),
                *resolved_invocation_args(request, observed, paths)]
        return ("cd " + private_tcsh_token(repo.as_posix()) + " && /usr/bin/env "
                + " ".join(private_tcsh_token(arg) for arg in argv) + "\n")
    require("result.json" not in members, "result_already_collected")
    if "retrieval_evidence" in request:
        check_native_producer_source(source, request["inputs"][0]["producer"])
        native_sources(members, source)
    # Validate the snapshot that supplies the anchor against every admitted
    # member, including reviews and publication. A path can be replaced after
    # farm_ready returns.
    snapshot = Path(packet).read_bytes()
    digest = sha(snapshot)
    rebound, _, _ = packet_read(snapshot)
    require({name: member_identity(raw) for name, raw in rebound.items()}
            == {name: member_identity(raw) for name, raw in members.items()},
            "retrieval_invocation_packet_changed")
    # The private role roots, named bytes and output are admitted by retrieve.
    argv = ["tools/kaonlt_workflow.py", "--root", "{REPO_ROOT}", "retrieve-bound",
            "--packet", "{PACKET}", "--packet-sha256", digest, "--environment", "{ENVIRONMENT}",
            "--output", "{BUNDLE_ROOT}/" + request["id"] + ".zip"]
    return ('cd "${KAONLT_REPO_ROOT}"\nif ( $status != 0 ) exit 1\n'
            '"${KAONLT_PYTHON}" -B ' + " ".join(tcsh_token(a, commit) for a in argv) + "\n")


class PrivateEnvironment(dict):
    def __init__(self, roles, source_path, resolved_source, source_stat, source_digest):
        super().__init__(roles)
        self.source_path = source_path
        self.resolved_source = resolved_source
        self.source_stat = source_stat
        self.source_digest = source_digest


def environment_read(path):
    path = Path(path).absolute()
    resolved_source = path.resolve(strict=True)
    source_stat = path.stat()
    raw = path.read_bytes()
    require(path.resolve(strict=True) == resolved_source
            and native_log_signature(path.stat()) == native_log_signature(source_stat),
            "environment_changed_during_read")
    env = decode(raw)
    require(isinstance(env, dict) and env, "environment_roles_missing")
    for role, value in env.items():
        require(ROLES.fullmatch(role) and isinstance(value, str)
                and Path(value).is_absolute(), "environment_role_invalid")
    return PrivateEnvironment(env, path, resolved_source, source_stat, sha(raw))


def stable_payload(root, name, *, native_log=False):
    root = Path(root).resolve(strict=True)
    path = contained(root, name)
    resolved = path.resolve(strict=True)
    require(resolved.is_relative_to(root), "file_missing_or_outside_role:" + name)
    signature = native_log_signature if native_log else file_signature
    path_before = signature(resolved.stat())
    with resolved.open("rb") as stream:
        before = os.fstat(stream.fileno())
        digest, size = digest_stream(stream)
        after = os.fstat(stream.fileno())
    # Windows fstat and stat may expose different inode representations.
    require(signature(before) == signature(after)
            and (not native_log or os.name == "nt" or signature(before) == path_before)
            and path_before == signature(resolved.stat()) and size == before.st_size
            and contained(root, name).resolve(strict=True) == resolved,
            "input_changed_during_collection:" + name)
    return FilePayload(resolved if native_log else path, digest, size, path_before,
                       log_location=(root, name, resolved) if native_log else None)


def collect_files(request, environment):
    """Read only exact requested files. No subprocess, scan, staging or analysis."""
    payload, records = {}, []
    for item in request.get("inputs", []):
        role, name = item["role"], item["path"]
        require(role in environment, "environment_role_missing:" + role)
        try:
            file = stable_payload(environment[role], name)
        except OSError as exc:
            if request.get("operation") != "retrieval":
                raise
            raise Blocked("retrieval_input_unavailable:" + role + ":" + name) from exc
        digest, size = file.digest, file.size
        require(item["sha256"] is None or digest == item["sha256"], "input_hash_mismatch:" + name)
        member = "payload/" + role + "/" + name
        payload[member] = file
        records.append({**item, "sha256": digest, "observed_sha256": digest,
                        "historical_sha256": item["sha256"],
                        "provenance_status": "DECLARED / NOT VERIFIED",
                        "bytes": size, "member": member,
                        "prior_hash_verified": item["sha256"] is not None})
    return payload, records


UNBOUND_RETRIEVAL = object()


def retrieve(root, packet, environment, output, *, packet_sha256=UNBOUND_RETRIEVAL):
    """Bind rendered execution to checked bytes, even if the path is replaced.

    The literal anchor protects an unchanged invocation. It does not
    authenticate an operator who rewrites the command. Direct retrieval makes
    no claim of continuity with a rendered command.
    """
    if packet_sha256 is not UNBOUND_RETRIEVAL:
        require(packet_sha256 is not None, "retrieval_invocation_packet_sha256_missing")
        require(isinstance(packet_sha256, str) and HEX64.fullmatch(packet_sha256),
                "retrieval_invocation_packet_sha256_invalid")
        packet = Path(packet).read_bytes()
        require(sha(packet) == packet_sha256, "retrieval_invocation_packet_mismatch")
    members, request, source, observed = farm_ready(root, packet)
    require(request["operation"] == "retrieval", "production_cannot_use_retrieval")
    require("result.json" not in members, "result_already_collected")
    if isinstance(environment, Path):
        environment = environment_read(environment)
    require(environment is not None, "retrieval_environment_missing")
    try:
        output = collection_destination(environment, output)
    except OSError as exc:
        raise Blocked("retrieval_output_role_unavailable:BUNDLE_ROOT") from exc
    payload, records = collect_files(request, environment)
    require(not (set(payload) & set(members)), "payload_collision")
    members.update(payload)
    native_result = {}
    if "retrieval_evidence" in request:
        item = request["inputs"][0]
        role, name = item["role"], item["path"]
        try:
            original = contained(environment[role], name)
            members.update(read_native_evidence(original, environment[role]))
        except OSError as exc:
            raise Blocked("retrieval_native_evidence_unavailable:" + role + ":" + name) from exc
        native = validate_native(members, request, source)
        require(item["producer"] == native["producer_commit"] and item["cohort"] == native["cohort"],
                "native_retrieval_expectations_mismatch")
        for r in records:
            r.update(historical_sha256=native["historical_sha256"], prior_hash_verified=True,
                     provenance_status=native["provenance_status"])
        native_result["native_provenance"] = native
    members["result.json"] = encode({"operation": "retrieval", **binding(request, source),
        "collector_commit": observed["commit"], "inputs": records, **native_result,
        "scientific_acceptance": "NOT VERIFIED", "owner_success": True})
    archive_write(output, members)


def read_native_evidence(original, role_root, raw_status=None):
    """Only the existing owner's three exact companion names, no search."""
    root = Path(role_root).resolve(strict=True)
    result = {}
    for suffix, name in ((".log", "analysis.log"), ("-run-summary.json", "run-summary.json"),
                         ("-gate-status.json", "owner-status.json")):
        candidate = original.with_name(original.stem + suffix)
        relative_name = candidate.relative_to(root).as_posix()
        if name == "analysis.log":
            result[NATIVE_LOG_MEMBER] = stable_payload(root, relative_name, native_log=True)
            continue
        path = contained(root, relative_name)
        require(path.stat().st_size <= 32 * 1024 * 1024, "native_companion_too_large:" + name)
        with path.open("rb") as stream:
            raw = stream.read(32 * 1024 * 1024 + 1)
        require(len(raw) <= 32 * 1024 * 1024, "native_companion_too_large:" + name)
        result["native/result/" + name] = raw
    if raw_status is not None:
        require(result["native/result/owner-status.json"] == raw_status, "native_delivered_status_conflict")
    return result


NATIVE_DIAGNOSTIC_STAGES = (
    "preflight", "candidate_materialization_verification", "collector_source_preflight",
    "candidate_staging", "path_isolation", "external_symlink_preflight", "launcher_write_preflight",
    "f6_3_lineage_preflight", "launcher_write_recheck",
    "analysis", "ordinary_checkout_preservation", "completion_markers", "verify_artifacts",
    "collection", "source_recheck", "verify_zip", "worktree_cleanup", "companion_delivery",
    "complete",
)
DIRECT_DIAGNOSTIC_STAGES = ("inputs", "overlay", "ordinary_launcher", "science_checks",
                            "collector", "verified")
# Each flag changes at a particular persisted stage, or during that stage
# before the next stage is written. Lineage-only bypasses this full-run path.
NATIVE_FLAG_STAGES = {
    "collector_source_preflight_completed": ("collector_source_preflight", "candidate_staging"),
    "analysis_started": ("analysis", "analysis"),
    "analysis_completed": ("completion_markers", "verify_artifacts"),
    "artifact_verification_completed": ("verify_artifacts", "collection"),
    "collection_completed": ("source_recheck", "source_recheck"),
    "zip_verification_completed": ("worktree_cleanup", "worktree_cleanup"),
    "worktree_cleanup_completed": ("worktree_cleanup", "companion_delivery"),
}
COMPLETION_FAILURES = {"analysis_failed", "full_analysis_completion_missing",
                       "debug_analysis_not_canonical_five"}
FAILURE_STAGES = {
    NATIVE_OWNER: {**dict.fromkeys(COMPLETION_FAILURES, "completion_markers"),
                   "collection_failed": "collection",
                   "companion_copy_identity_mismatch": "companion_delivery",
                   "canonical_five_lineage_preflight_failed": "f6_3_lineage_preflight",
                   "materialization_source_or_schema_mismatch": "candidate_materialization_verification",
                   "output_zip_already_exists": "preflight",
                   "output_directory_missing": "preflight",
                   "run_log_already_exists": "candidate_materialization_verification"},
    DIRECT_OWNER: {**dict.fromkeys(COMPLETION_FAILURES, "ordinary_launcher"),
                   "ordinary_launcher_command_drift": "ordinary_launcher",
                   "collector_returned_incomplete": "collector",
                   "collector_zip_integrity_failed": "collector",
                   "selected_consumer_identity_invalid": "science_checks"},
}
# Only source-owned codes may be printed. Original error text can include paths,
# private inputs and child diagnostics. Keep its identity even for unknown codes.
DIAGNOSTIC_CHECKS = {
    "launcher_destination_invalid", "launcher_destination_changed",
    "analysis_failed", "ordinary_launcher_command_drift", "ordinary_index_bytes_changed",
    "canonical_five_lineage_preflight_failed", "collector_source_check_failed",
    "collector_returned_incomplete", "collector_zip_integrity_failed",
    "collector_member_missing_or_duplicate", "collector_member_hash_mismatch",
    "collection_failed", "collector_incomplete", "output_zip_already_exists",
    "output_directory_missing", "run_log_already_exists", "worktree_cleanup_incomplete",
    "worktree_parent_cleanup_incomplete", "worktree_cleanup_path_invalid",
    "missing_absolute_volatile_path", "invalid_volatile_root",
    "output_must_be_under_ltsep_volatile", "reviewed_pushed_source_mismatch",
    "reviewed_implementation_commit_required", "output_must_be_fresh_and_external",
    "analysis_artifact_root_mismatch", "volatile_path_changed", "volatile_link_escape",
    "simc_writable_link_outside_volatile", "selected_consumer_identity_invalid",
    "materialization_source_or_schema_mismatch", "ltsep_probe_failed",
    "ordinary_checkout_changed", "installed_ltsep_changed",
    "original_input_hash_mismatch", "original_input_bindings_missing",
    "private_environment_controls_invalid", "selected_setting_identity_invalid",
    "selected_payload_identity_invalid", "consumer_source_payload_mismatch",
    "companion_destination_exists", "companion_copy_identity_mismatch",
    "analysis_child_exception", "analysis_child_interrupted", "owner_status_write_failed",
    "ordinary_checkout_preservation_failed", "installed_ltsep_preservation_failed",
    "pre_child_failure", "pre_child_cleanup_failed",
    "initial_status_write_failed", "initial_status_collision",
    "production_invocation_arguments_invalid",
    "production_invocation_transport_incomplete", "production_invocation_anchor_invalid",
    "production_local_verifier_missing", "production_local_verifier_unavailable",
    "production_local_verifier_changed", "production_invocation_packet_mismatch",
    "production_invocation_packet_changed", "production_execution_binding_mismatch",
    "production_invocation_full_mode_required", "production_invocation_effective_arguments_mismatch",
    "production_invocation_options_mismatch", "production_invocation_argument_mismatch",
    "production_checkout_commit_mismatch", "production_executing_owner_mismatch",
    "production_executing_python_mismatch", "production_executing_python_environment_mismatch",
    "production_invocation_unavailable", "production_original_status_changed",
    "production_child_interpreter_changed", "production_child_python_environment_mismatch",
    "production_child_import_probe_failed", "production_child_import_changed",
    "production_child_baseline_paths_changed", "production_child_caller_paths_changed",
    "production_child_resolver_changed", "production_child_producer_paths_changed",
    "production_approved_volatile_root_changed", "production_input_aliases_writable_destination",
    "production_destination_unresolvable", "production_destination_outside_volatile",
    "production_destination_not_regular", "production_output_outside_volatile",
    "native_original_destination_exists", "native_delivery_destination_exists",
    "native_destination_attempt_mismatch", "native_destination_relative_path_mismatch",
    "production_materialization_hash_mismatch", "production_materialization_directory_missing",
    "publication_review_missing", "publication_changed_since_review", "publication_binding_mismatch",
    "source_commit_requires_full_sha", "wrong_branch", "wrong_head", "source_not_observed_pushed",
    "owner_source_not_committed", "dirty_gate_source",
    "candidate_materialization_directory_missing", "materialization_hash_mismatch",
    "materialization_source_changed", "collector_profile_mismatch", "collector_source_identity_invalid",
    "ltanapath_not_isolated", "background_simc_worksim_would_mutate",
} | COMPLETION_FAILURES
TERMINAL_PREFIX = {NATIVE_OWNER: "Canonical-five gate failed: ",
                   DIRECT_OWNER: "Joint D owner failed: "}
LAUNCHER_DESTINATION_CHECKS = {"launcher_destination_invalid", "launcher_destination_changed"}
LAUNCHER_DESTINATION_STAGES = {"launcher_write_preflight", "launcher_write_recheck"}
LAUNCHER_DESTINATION_ROLES = {
    "worktree", "shell_fields", "volatile", "output_directory", "artifact_directory",
    "log_directory", "background_output", "skim_directory", "skim_creation",
    "outpath_before_setup", "outpath_after_setup", "worktree_output", "worktree_log",
    "worktree_data", "worktree_background_output", "effective_charge", "fortran_model",
    "cross_section_fit", "cross_section_plot", "ratio_check", "main_simc",
    "worksim_directory", "main_simc_outputs", "main_simc_input", "main_simc_worksim",
    "background_config", "worktree_simc", "worktree_background_simc", "background_simc",
    "background_simc_worksim", "evidence", "merge_log", "analysis_file", "analysis_cache",
    "worktree_file", "skim_merge", "simc_archive", "simc_model", "combined_input", "main_analysis",
}


def diagnostic_error(message):
    if not isinstance(message, str) or not message.strip():
        return None
    code = message.split(":", 1)[0].strip()
    if code in {"RuntimeError", "ValueError", "OSError", "FileNotFoundError", "Blocked"}:
        code = message.partition(":")[2].split(":", 1)[0].strip()
    record = {"check": code if code in DIAGNOSTIC_CHECKS else None,
              "message_sha256": sha(message.encode("utf-8", errors="surrogatepass"))}
    if code in LAUNCHER_DESTINATION_CHECKS:
        role = message.partition(":")[2].partition(":")[0]
        if role in LAUNCHER_DESTINATION_ROLES:
            record["role"] = role
    return record


TERMINAL_EXCEPTION = r"(?:os_error|value_error|runtime_error|exception|interruption):[0-9a-f]{64}"
PRE_CHILD_TERMINAL = re.compile(
    r"(?P<primary>[a-z][a-z_0-9]{0,79}:" + TERMINAL_EXCEPTION
    + r"); stage=(?P<stage>[a-z_0-9]{1,40})"
    + r"(?:; cleanup=(?P<cleanup>pre_child_cleanup_failed:" + TERMINAL_EXCEPTION + r"))?"
    + r"(?:; storage=(?P<storage>owner_status_write_failed:" + TERMINAL_EXCEPTION + r"))?"
    + r"(?P<unconfirmed>; durable update unconfirmed)?"
)
PRE_CHILD_TERMINAL_STAGES = (*NATIVE_DIAGNOSTIC_STAGES[:NATIVE_DIAGNOSTIC_STAGES.index("analysis") + 1],
                             "worktree_cleanup", "success",
                             "admission", "initial_status")


def native_terminal_failure(message):
    """Read one self-contained terminal report without attributing it to a status."""
    match = PRE_CHILD_TERMINAL.fullmatch(message)
    if match is None or match["stage"] not in PRE_CHILD_TERMINAL_STAGES:
        return None

    def identity(value):
        if value is None:
            return None
        check, kind, digest = value.split(":")
        return {"check": check if check in DIAGNOSTIC_CHECKS else None,
                "kind": kind, "message_sha256": digest}

    primary = identity(match["primary"])
    unconfirmed = match["storage"] is not None or primary["check"] in {
        "initial_status_write_failed", "owner_status_write_failed"}
    if unconfirmed != bool(match["unconfirmed"]):
        return None
    return {"terminal_error": primary, "terminal_stage": match["stage"],
            "terminal_cleanup_error": identity(match["cleanup"]),
            "terminal_storage_error": identity(match["storage"]),
            "terminal_durable_update_unconfirmed": unconfirmed,
            "terminal_attribution": "unestablished"}


def native_diagnostic(status):
    if status.get("mode") == "lineage-preflight-only" or status.get("canonical_five_runtime_validation") is False:
        scope = "lineage_preflight_only"
    else:
        scope = "full"
    identity = status.get("zip_identity")
    return {"scope": scope, "outcome": status.get("status"),
            "stage": status.get("stage"), "error": diagnostic_error(status.get("failure_reason")),
            "preservation_error": None, "exit": status.get("analysis_returncode"),
            "started": status.get("analysis_started"), "completed": status.get("analysis_completed"),
            "attempt": status.get("expected_zip_path"),
            "bundle": identity if isinstance(identity, dict) else {},
            "companions": status.get("companion_evidence"),
            "stages": (*NATIVE_DIAGNOSTIC_STAGES, "success") if scope != "full" else NATIVE_DIAGNOSTIC_STAGES}


def direct_diagnostic(status):
    error = diagnostic_error(status.get("error"))
    preservation = diagnostic_error(status.get("preservation_error"))
    outcome = ("success" if status.get("complete") is True else
               "failed" if status.get("complete") is False and (error or preservation) else None)
    # The producer does not persist an original output path on early failures.
    return {"scope": "full", "outcome": outcome, "stage": status.get("stage"),
            "error": error, "preservation_error": preservation,
            "exit": status.get("child_returncode"), "completed": None,
            "started": False if status.get("stage") in ("inputs", "overlay") else None,
            "attempt": status.get("zip_path"),
            "bundle": {"sha256": status.get("zip_sha256"), "bytes": status.get("zip_bytes")},
            "companions": None,
            "stages": DIRECT_DIAGNOSTIC_STAGES}


def diagnostic_identity(identity):
    if not isinstance(identity, dict):
        return False
    digest, size = identity.get("sha256"), identity.get("bytes")
    return isinstance(digest, str) and HEX64.fullmatch(digest) is not None and type(size) is int and size >= 0


def boundary_exception_identity(value):
    return (isinstance(value, dict) and set(value) == {"kind", "message_sha256"}
            and value["kind"] in ("interruption", "os_error", "value_error", "runtime_error", "exception")
            and isinstance(value["message_sha256"], str) and HEX64.fullmatch(value["message_sha256"]) is not None)


def native_child_boundary(status, data, stage):
    """Validate the ordered child-boundary record for attribution and admission."""
    checkpoint_stage = "ordinary_checkout_preservation"
    boundary = status["child_boundary"]
    if (not isinstance(boundary, dict) or not {"outcome", "checks"} <= set(boundary)
            or set(boundary) - {"outcome", "checks", "exception", "cleanup_exception"}
            or data["scope"] != "full" or data["started"] is not True
            or stage not in NATIVE_DIAGNOSTIC_STAGES or data["outcome"] not in ("running", "failed", "success")):
        return None
    position = NATIVE_DIAGNOSTIC_STAGES.index(stage)
    checkpoint = NATIVE_DIAGNOSTIC_STAGES.index(checkpoint_stage)
    if position < checkpoint:
        return None
    child = boundary["outcome"]
    failure, exception = None, None
    if child == "exited":
        if type(data["exit"]) is not int or "exception" in boundary:
            return None
        if data["exit"] != 0:
            failure = ("analysis", "analysis_failed")
    elif child in ("raised", "interrupted"):
        exception = boundary.get("exception")
        if ("analysis_returncode" in status or not boundary_exception_identity(exception)
                or (exception["kind"] == "interruption") != (child == "interrupted")):
            return None
        failure = ("analysis", "analysis_child_exception" if child == "raised" else "analysis_child_interrupted")
    else:
        return None
    checks = boundary["checks"]
    roles = ("ordinary_checkout", "installed_ltsep")
    check_errors = (
        ("ordinary_checkout_preservation_failed", *(
            "ordinary_checkout_changed:" + field for field in
            ("branch", "head", "origin_test", "porcelain", "farm_local_sha256"))),
        ("installed_ltsep_preservation_failed", "installed_ltsep_changed"),
    )
    if not isinstance(checks, list) or len(checks) not in (0, 2):
        return None
    preservation_errors = []
    for role, allowed, row in zip(roles, check_errors, checks):
        if not isinstance(row, dict) or row.get("role") != role:
            return None
        if set(row) == {"role"}:
            continue
        if (set(row) != {"role", "error", "exception"} or row["error"] not in allowed
                or not boundary_exception_identity(row["exception"])):
            return None
        preservation_errors.append({"role": role, "check": row["error"].partition(":")[0],
                                    "code": row["error"], **row["exception"]})
        if failure is None:
            failure = (checkpoint_stage, row["error"])
    cleanup = boundary.get("cleanup_exception")
    if "cleanup_exception" in boundary and (
            not boundary_exception_identity(cleanup) or data["outcome"] != "failed" or stage != checkpoint_stage):
        return None
    if stage == checkpoint_stage:
        if (data["completed"] is not False or data["outcome"] == "success"
                or any(field in status for field in ("ordinary_checkout_preservation", "installed_ltsep_preservation"))):
            return None
        if data["outcome"] == "failed":
            if len(checks) != 2 or failure is None or status.get("failure_reason") != failure[1]:
                return None
        elif checks:
            return None
    else:
        if len(checks) != 2 or failure is not None:
            return None
        for field in ("ordinary_checkout_preservation", "installed_ltsep_preservation"):
            if not isinstance(status.get(field), dict) or status[field].get("passed") is not True:
                return None
    return {"outcome": child, "exception": exception, "failure": failure,
            "preservation_errors": preservation_errors, "cleanup_exception": cleanup}


def diagnostic_timeline(owner, status, data, stage, boundary=None):
    """Check persisted owner transitions without inferring a cause from an exit."""
    conflicts = []
    exit_code = data["exit"]
    observed_exit = type(exit_code) is int
    if exit_code is not None and not observed_exit:
        conflicts.append("owner_child_exit_invalid")
    recorded_check = data["error"]["check"] if data["error"] else None
    failure_stage = FAILURE_STAGES[owner].get(recorded_check)
    if owner == NATIVE_OWNER and recorded_check in LAUNCHER_DESTINATION_CHECKS:
        if stage in LAUNCHER_DESTINATION_STAGES and (
                recorded_check != "launcher_destination_changed" or stage == "launcher_write_recheck"):
            failure_stage = stage
        else:
            conflicts.append("owner_failure_stage_conflict")
    early_boundary = boundary is not None and stage == "ordinary_checkout_preservation"
    if failure_stage is not None and stage is not None and failure_stage != stage and not early_boundary:
        conflicts.append("owner_failure_stage_conflict")
    if recorded_check in COMPLETION_FAILURES and (
            not observed_exit or (exit_code != 0) != (recorded_check == "analysis_failed")):
        conflicts.append("owner_failure_exit_conflict")
    if owner == DIRECT_OWNER:
        if stage in {"inputs", "overlay"} and observed_exit:
            conflicts.append("owner_child_state_conflict")
        if stage in {"science_checks", "collector", "verified"} and (
                not observed_exit or exit_code != 0):
            conflicts.append("owner_child_state_conflict")
        if recorded_check == "ordinary_launcher_command_drift" and observed_exit:
            conflicts.append("owner_failure_exit_conflict")
        if status.get("complete") is not None and type(status["complete"]) is not bool:
            conflicts.append("owner_outcome_conflict")
        return conflicts, failure_stage

    outcome = data["outcome"]
    if (outcome == "running" and status.get("failure_reason") is not None
            or outcome == "running" and stage in {"complete", "success"}
            or status.get("failure_reason") is not None and not isinstance(status["failure_reason"], str)):
        conflicts.append("owner_outcome_conflict")
    if data["started"] is False and (observed_exit or data["completed"] is True):
        conflicts.append("owner_child_state_conflict")
    if data["scope"] != "full":
        if observed_exit or data["started"] is True or data["completed"] is True:
            conflicts.append("owner_preflight_child_conflict")
        return conflicts, failure_stage
    if data["completed"] is True and (not observed_exit or exit_code != 0):
        conflicts.append("owner_completion_exit_conflict")
    if recorded_check in COMPLETION_FAILURES and data["completed"] is not False:
        conflicts.append("owner_failure_completion_conflict")
    if recorded_check in COMPLETION_FAILURES and data["started"] is not True:
        conflicts.append("owner_failure_child_conflict")
    if recorded_check == "collection_failed" and status.get("collection_completed") is True:
        conflicts.append("owner_failure_completion_conflict")
    if stage in NATIVE_DIAGNOSTIC_STAGES:
        position = NATIVE_DIAGNOSTIC_STAGES.index(stage)
        exit_stage = NATIVE_DIAGNOSTIC_STAGES.index("completion_markers")
        if not early_boundary and (position >= exit_stage) != observed_exit:
            conflicts.append("owner_child_stage_conflict")
        if position > exit_stage and observed_exit and exit_code != 0:
            conflicts.append("owner_completion_exit_conflict")
        if data["bundle"] and position < NATIVE_DIAGNOSTIC_STAGES.index("worktree_cleanup"):
            conflicts.append("owner_zip_stage_conflict")
        if data["companions"] and stage != "complete":
            conflicts.append("owner_companions_stage_conflict")
        for flag, (possible, required) in NATIVE_FLAG_STAGES.items():
            value = status.get(flag)
            if flag in status and type(value) is not bool:
                conflicts.append("owner_flag_invalid:" + flag)
            elif (value is True and position < NATIVE_DIAGNOSTIC_STAGES.index(possible)
                  or value is not True and position >= NATIVE_DIAGNOSTIC_STAGES.index(required)):
                conflicts.append("owner_flag_stage_conflict:" + flag)
    return conflicts, failure_stage


def diagnostic_bytes(item, kind):
    if item.size > DIAGNOSTIC_METADATA_LIMIT:
        return None
    with item.open() as stream:
        remaining = item.size
        chunks = []
        while remaining:
            chunk = stream.read(min(remaining, 1024 * 1024))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        require(not stream.read(1), "diagnostic_evidence_changed:" + kind)
        raw = b"".join(chunks)
    require(member_identity(raw) == member_identity(item), "diagnostic_evidence_changed:" + kind)
    return raw


def diagnostic_file(environment, spec, kind, *, archive=False):
    role, name = spec
    if archive:
        require(isinstance(role, str) and ROLES.fullmatch(role), "diagnostic_role_invalid:" + kind)
    require(role in environment, "diagnostic_role_missing:" + (kind if archive else role))
    private = environment if isinstance(environment, PrivateEnvironment) else None
    try:
        if archive or private is not None:
            root = Path(environment[role]).absolute()
            if archive:
                require(root.resolve(strict=True) == root, "diagnostic_evidence_alias")
            path = contained(root, name)
            info = path.stat()
            resolved = path.resolve(strict=True)
            if private is not None:
                require(path != private.source_path and resolved != private.resolved_source
                        and not os.path.samestat(info, private.source_stat), "diagnostic_private_environment")
            if archive:
                require(resolved == path and info.st_nlink == 1, "diagnostic_evidence_alias")
                require(kind not in DIAGNOSTIC_METADATA_KINDS or info.st_size <= DIAGNOSTIC_METADATA_LIMIT,
                        "diagnostic_metadata_too_large")
        item = stable_payload(environment[role], name, native_log=archive)
        if private is not None:
            require(item.digest != private.source_digest
                    and not os.path.samestat(item.path.stat(), private.source_stat),
                    "diagnostic_private_environment")
        if archive:
            require(item.path == path and path.stat().st_nlink == 1, "diagnostic_evidence_alias")
            require(kind not in DIAGNOSTIC_METADATA_KINDS or item.size <= DIAGNOSTIC_METADATA_LIMIT,
                    "diagnostic_metadata_too_large")
    except Blocked as exc:
        raise Blocked(str(exc).partition(":")[0] + ":diagnostic_" + kind) from exc
    except OSError as exc:
        if not archive:
            raise
        raise Blocked("diagnostic_evidence_unreadable:" + kind) from exc
    return item


def diagnostic_evidence(roles, items):
    evidence = {kind: {"role": role, **member_identity(items[kind]), "binding": "unestablished"}
                for kind, role in roles.items()}
    captured = {kind: diagnostic_bytes(items[kind], kind)
                for kind in ("status", "terminal") if kind in items}
    return evidence, captured, diagnostic_json(captured.get("status"))


def diagnostic_json(raw):
    try:
        return decode(raw) if raw is not None else None
    except ValueError:
        return None


def diagnostic_inputs(environment, files, *, archive=False):
    require(files and set(files) <= set(DIAGNOSTIC_FILES), "diagnostic_evidence_required")
    roles, items = {}, {}
    for kind, spec in sorted(files.items()):
        item = diagnostic_file(environment, spec, kind, archive=archive)
        require(not any(os.path.samefile(item.path, prior.path) for prior in items.values()),
                "diagnostic_evidence_role_collision:" + kind)
        items[kind], roles[kind] = item, spec[0]
    for item in items.values():
        require(item.observe_path() == item.signature, "diagnostic_evidence_changed")
    return roles, items


def diagnose_result(environment, files, *, packet=None, owner=None, source_commit=None,
                    attempt_sha256=None, request_id=None):
    """Report explicitly named original evidence. This path cannot write a result."""
    require(files and set(files) <= set(DIAGNOSTIC_FILES),
            "diagnostic_evidence_required")
    context = None
    if packet is not None:
        require(all(value is None for value in (owner, source_commit, attempt_sha256, request_id)),
                "diagnostic_packet_expectations_cannot_be_overridden")
        context = packet_read(packet, diagnostic_only=True)
    roles, items = diagnostic_inputs(environment, files)
    return interpret_diagnosis(*diagnostic_evidence(roles, items), context=context, owner=owner,
                               source_commit=source_commit, attempt_sha256=attempt_sha256,
                               request_id=request_id)


def interpret_diagnosis(evidence, captured, status, *, context=None, owner=None, source_commit=None,
                        attempt_sha256=None, request_id=None):
    adapter = None
    packet_source = None
    published = None
    if context is not None:
        members, request, source = context
        packet_source = source
        require(request["operation"] == "production", "diagnostic_requires_production_request")
        owner, request_id = request["production"]["owner"], request["id"]
        attempt_sha256 = request["production"].get("native", {}).get("attempt_sha256")
        # Only an externally reviewed and synchronized packet supplies expected
        # source. An earlier packet identifies a request, but cannot bind a run.
        if "publication.json" in members:
            reviews_pass(members, request, source)
            published = decode(members["publication.json"])
            source_commit = published["commit"]
        try:
            production_route(request, source, members)
        except Blocked as exc:
            adapter = str(exc).split(":", 1)[0]
    else:
        require(owner in {NATIVE_OWNER, DIRECT_OWNER}, "diagnostic_owner_unsupported")
        require(source_commit is None or HEX40.fullmatch(source_commit), "diagnostic_source_invalid")
        require(attempt_sha256 is None or HEX64.fullmatch(attempt_sha256), "diagnostic_attempt_invalid")
        require(request_id is None or re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,79}", request_id),
                "diagnostic_request_id_invalid")
    if owner == DIRECT_OWNER:
        adapter = "production_packet_adapter_missing"

    report = {"schema": "kaonlt_workflow_diagnosis/v1", "request_id": request_id, "owner": owner,
              "expected_source_commit": source_commit, "expected_attempt_sha256": attempt_sha256,
              "observed_source_commit": None, "observed_attempt_sha256": None,
              "owner_schema": None, "schema_field_sha256": {},
              "packet_adapter_issue": adapter, "evidence": evidence,
              "missing_roles": [] if "status" in evidence else ["status"],
              "source_binding": "unavailable", "attempt_binding": "unavailable",
              "attribution": "unestablished", "first_failed_check": None, "first_failed_stage": None,
              "recorded_failure": None, "last_recorded_stage": None, "preservation_errors": [],
              "child": {"state": "unknown", "exit": None, "completion_verified": None},
              "terminal_error": None, "uncertainty": [], "admission": "diagnostic_only"}
    terminal = captured.get("terminal")
    if terminal is not None and owner in TERMINAL_PREFIX:
        prefix = TERMINAL_PREFIX[owner]
        for line in terminal.decode("utf-8", errors="replace").splitlines():
            if line.startswith(prefix):
                message = line[len(prefix):]
                parsed = native_terminal_failure(message) if owner == NATIVE_OWNER else None
                report.update(parsed if parsed is not None else {"terminal_error": diagnostic_error(message)})
                break
    if not isinstance(status, dict):
        report["classification"] = "transfer_incomplete" if (
            "status" not in evidence and "bundle" in evidence) else "incomplete"
        report["uncertainty"].append("owner_status_unavailable_or_unreadable")
        if report["terminal_error"] is not None:
            report["classification"] = "terminal_failure_unbound"
        return report

    schemas = {"schema_version": NATIVE_STATUS_SCHEMA, "schema": DIRECT_STATUS_SCHEMA}
    report["schema_field_sha256"] = {field: sha(encode(status[field]))
                                     for field in schemas if field in status}
    observed = [value for field, value in schemas.items() if status.get(field) == value]
    if len(observed) == 1:
        report["owner_schema"] = observed[0]
    readers = {NATIVE_OWNER: ("schema_version", native_diagnostic),
               DIRECT_OWNER: ("schema", direct_diagnostic)}
    route = readers.get(owner)
    if route is None or not observed:
        report.update(classification="unsupported", uncertainty=["owner_schema_unsupported"])
        return report
    field, reader = route
    if set(status) & set(schemas) != {field} or observed != [schemas[field]]:
        report.update(classification="conflicting", uncertainty=["owner_schema_conflict"])
        return report

    data = reader(status)
    report["scope"] = data["scope"]
    commit = status.get("source_commit")
    attempt = data["attempt"]
    stage = data["stage"]
    if isinstance(commit, str) and HEX40.fullmatch(commit):
        report["observed_source_commit"] = commit
    if isinstance(attempt, str) and attempt and not any(0xD800 <= ord(c) <= 0xDFFF for c in attempt):
        report["observed_attempt_sha256"] = sha(attempt.encode("utf-8"))
    for field, expected in (("source", source_commit), ("attempt", attempt_sha256)):
        actual = report["observed_" + field + ("_commit" if field == "source" else "_sha256")]
        if actual is not None and expected is not None:
            report[field + "_binding"] = "matched" if actual == expected else "conflict"
        else:
            report["uncertainty"].append(field + "_binding_unavailable")
    bindings = {report["source_binding"], report["attempt_binding"]}
    if bindings == {"matched"} and data["scope"] == "full":
        report["attribution"] = "matched_expected_source_and_attempt"
    report["last_recorded_stage"] = stage if isinstance(stage, str) and stage in data["stages"] else None
    if report["last_recorded_stage"] is None:
        report["uncertainty"].append("owner_stage_unknown")
    if type(data["exit"]) is int:
        report["child"].update(state="exit_recorded", exit=data["exit"])
    elif type(data["started"]) is bool:
        report["child"]["state"] = "start_recorded" if data["started"] else "not_started"
    if type(data["completed"]) is bool:
        report["child"]["completion_verified"] = data["completed"]
    if data["error"]:
        report["recorded_failure"] = data["error"]
    if data["preservation_error"]:
        report["preservation_errors"].append(data["preservation_error"])
    boundary = None
    if owner == NATIVE_OWNER and "child_boundary" in status:
        boundary = native_child_boundary(status, data, report["last_recorded_stage"])
    conflicts, failure_stage = diagnostic_timeline(
        owner, status, data, report["last_recorded_stage"], boundary)
    if owner == NATIVE_OWNER and "child_boundary" in status and boundary is None:
        conflicts.append("owner_child_boundary_conflict")
    companions = data["companions"] if isinstance(data["companions"], dict) else {}
    bundle = data["bundle"]
    complete_identity = diagnostic_identity(bundle) and report["observed_attempt_sha256"] is not None
    if owner == NATIVE_OWNER:
        complete_identity = complete_identity and bundle.get("path") == attempt
        worktree = status.get("analysis_worktree")
        if isinstance(worktree, dict) and worktree.get("head") not in (None, commit):
            conflicts.append("owner_worktree_source_conflict")
        if data["bundle"].get("path") not in (None, attempt):
            conflicts.append("owner_attempt_identity_conflict")
    else:
        opening = status.get("opening")
        if isinstance(opening, dict) and any(opening.get(field) not in (None, commit)
                                            for field in ("head", "origin_test")):
            conflicts.append("owner_opening_source_conflict")
    for kind, identity in (("bundle", bundle), ("log", companions.get("log")),
                           ("run-summary", companions.get("run_summary"))):
        if kind not in evidence:
            continue
        if diagnostic_identity(identity):
            if any(evidence[kind][key] != identity[key] for key in ("bytes", "sha256")):
                conflicts.append(kind + "_identity_conflict")
                evidence[kind]["binding"] = "conflict"
            else:
                evidence[kind]["binding"] = "matched_owner_record"
        else:
            report["uncertainty"].append(kind + "_identity_unbound")
    if data["started"] is True or report["child"]["state"] in {"exit_recorded", "start_recorded"}:
        if "log" not in evidence:
            report["missing_roles"].append("log")
    missing_identities = []
    if owner == NATIVE_OWNER:
        execution_issue = None
        if published is not None:
            try:
                check_packet_execution(members, request, packet_source)
                validate_execution_receipt(status, packet_source, published,
                                           success=data["outcome"] == "success" and data["scope"] == "full")
            except Blocked as exc:
                execution_issue = str(exc)
        elif "execution_binding" in status or (packet_source and "execution" in packet_source):
            execution_issue = "owner_execution_binding_unverified"
        if execution_issue is not None:
            report["attribution"] = "unestablished"
            if execution_issue in {"owner_execution_binding_missing", "owner_execution_binding_unverified"}:
                missing_identities.append(execution_issue)
            else:
                conflicts.append(execution_issue)
    if data["outcome"] == "success" and data["scope"] == "full":
        required = {"bundle", "log", "run-summary"} if owner == NATIVE_OWNER else {"bundle"}
        report["missing_roles"] = sorted(required - set(evidence))
        if data["error"] or data["preservation_error"] or stage != (
                "complete" if owner == NATIVE_OWNER else "verified") or (
                type(data["exit"]) is not int or data["exit"] != 0):
            conflicts.append("owner_outcome_conflict")
        if owner == NATIVE_OWNER:
            conflicts.extend("owner_gate_incomplete:" + flag for flag in NATIVE_SUCCESS_FLAGS
                             if status.get(flag) is not True)
            if status.get("failure_reason") is not None and not data["error"]:
                conflicts.append("owner_outcome_conflict")
            for role in ("log", "run_summary"):
                if not diagnostic_identity(companions.get(role)):
                    missing_identities.append("original_companion_identity_missing_or_invalid:" + role)
        if not complete_identity:
            missing_identities.append("original_zip_identity_missing_or_invalid")
    if missing_identities:
        report["attribution"] = "unestablished"
        report["uncertainty"].extend(missing_identities)
    if "conflict" in bindings or conflicts:
        report["classification"] = "conflicting"
        report["uncertainty"].extend(conflicts)
        report["attribution"] = "unestablished"
    elif data["scope"] != "full":
        report["classification"] = "unsupported"
        report["uncertainty"].append("preflight_only_receipt")
    elif data["outcome"] == "failed" and (data["error"] or data["preservation_error"]):
        report["classification"] = "failed"
        # The producer can retain a final reason after earlier exceptions.
        # Only source-defined checks at a consistent recorded stage can locate it.
        if boundary is not None and boundary["failure"] is not None:
            first_stage, first_code = boundary["failure"]
            report["first_failed_stage"] = first_stage
            report["first_failed_check"] = first_code.partition(":")[0]
        elif failure_stage is not None and failure_stage == report["last_recorded_stage"]:
            report["first_failed_check"] = data["error"]["check"]
            report["first_failed_stage"] = failure_stage
        else:
            report["uncertainty"].append("first_failed_stage_unproven")
    elif data["outcome"] == "success":
        report["classification"] = ("incomplete" if missing_identities else
                                    "transfer_incomplete" if report["missing_roles"] else
                                    "unsupported" if adapter else
                                    "success_reported" if bindings == {"matched"} else "success_unattributed")
    else:
        report["classification"] = "incomplete"
        report["uncertainty"].append("terminal_owner_outcome_unproven")
    if owner == NATIVE_OWNER and "child_boundary" in status:
        if boundary is None or report["classification"] == "conflicting":
            report["child"] = {"state": "unknown", "exit": None, "completion_verified": None}
        else:
            outcome = boundary["outcome"]
            report["child"]["outcome"] = outcome
            if outcome != "exited":
                report["child"]["state"] = "exception_recorded" if outcome == "raised" else "interrupted"
                report["child"]["exception"] = boundary["exception"]
            report["preservation_errors"] = boundary["preservation_errors"]
            if boundary["cleanup_exception"] is not None:
                report["cleanup_error"] = {"check": "worktree_cleanup_failed", **boundary["cleanup_exception"]}
    evidence["status"]["binding"] = report["attribution"]
    return report


def diagnostic_reviewed_packet(packet):
    """Use the held synchronized packet without consulting publication or runtime."""
    require(packet is not None, "diagnostic_synchronized_packet_required")
    packet = Path(packet).absolute()
    snapshot = stable_payload(packet.parent, packet.name, native_log=True)
    members, request, source = packet_read(snapshot.path, diagnostic_only=True)
    require(request["operation"] == "production" and request["production"]["owner"] == NATIVE_OWNER,
            "diagnostic_archive_requires_canonical_five_production")
    require("publication.json" in members and "result.json" not in members,
            "diagnostic_synchronized_packet_required")
    reviews_pass(members, request, source)
    published = decode(members["publication.json"])
    require(published.get("ref") == "refs/heads/test", "diagnostic_publication_ref_mismatch")
    outputs = production_route(request, source, members)
    require(check_packet_execution(members, request, source) is not None,
            "diagnostic_execution_binding_required")
    require(snapshot.observe_path() == snapshot.signature, "diagnostic_packet_changed")
    identity = {**binding(request, source), **member_identity(snapshot),
                "request_id": request["id"], "owner": NATIVE_OWNER,
                "expected_source_commit": published["commit"],
                "expected_attempt_sha256": request["production"]["native"]["attempt_sha256"]}
    return (members, request, source), outputs[0], identity, snapshot


def diagnostic_archive_report(roles, items, context, output):
    evidence, captured, status = diagnostic_evidence(roles, items)
    report = interpret_diagnosis(evidence, captured, status, context=context)
    if "terminal" in items:
        report["terminal_attribution"] = "unestablished"
    raw_summary = None
    if "run-summary" in items:
        raw_summary = diagnostic_bytes(items["run-summary"], "run-summary")
        summary = diagnostic_json(raw_summary)
        if isinstance(summary, dict) and summary.get("schema_version") == "e8_4_fix5_canonical_five_run_summary/v1":
            source = summary.get("source_commit")
            identity = summary.get("zip_identity")
            attempt = identity.get("path") if isinstance(identity, dict) else None
            report["observed_run_summary"] = {
                "source_commit": source if isinstance(source, str) and HEX40.fullmatch(source) else None,
                "attempt_sha256": sha(attempt.encode("utf-8", errors="surrogatepass"))
                if isinstance(attempt, str) and attempt else None}
        else:
            report["uncertainty"].append("run_summary_schema_unavailable_or_unsupported")

    # A complete claim requires the original native checks. Use only the four
    # explicitly supplied originals, never sibling discovery or live custody.
    if isinstance(status, dict) and status.get("status") == "success" and {
            "bundle", "log", "run-summary"} <= items.keys():
        members, request, source = context
        candidate = {**members, "native/result/owner-status.json": captured["status"],
                     "native/result/run-summary.json": raw_summary, NATIVE_LOG_MEMBER: items["log"],
                     "payload/" + output["role"] + "/" + output["path"]: items["bundle"]}
        try:
            validate_native(candidate, request, source)
        except (Blocked, ValueError, TypeError, KeyError, AttributeError):
            if report["classification"] == "success_reported":
                report.update(classification="conflicting", attribution="unestablished")
                report["uncertainty"].append("original_success_claim_fails_native_validation")
                evidence["status"]["binding"] = "unestablished"
        else:
            raise Blocked("diagnostic_complete_return_use_result")

    # Once a durable record identifies a companion, omission is observable even
    # when collection or delivery failed. An unstarted child's log is optional.
    if report["owner_schema"] == NATIVE_STATUS_SCHEMA and report.get("scope") == "full":
        data = native_diagnostic(status)
        companions = data["companions"] if isinstance(data["companions"], dict) else {}
        for kind, identity in (("bundle", data["bundle"]), ("run-summary", companions.get("run_summary"))):
            if kind not in items and diagnostic_identity(identity) and kind not in report["missing_roles"]:
                report["missing_roles"].append(kind)
        report["missing_roles"].sort()
    return report


def diagnostic_archive_records(path, reviewed):
    context, output, identity, snapshot = reviewed
    members = archive_read(path, diagnostic=True)
    try:
        metadata = decode(members["diagnostic.json"])
    except ValueError as exc:
        raise Blocked("diagnostic_archive_metadata_invalid") from exc
    require(isinstance(metadata, dict), "diagnostic_archive_metadata_invalid")
    require(metadata.get("packet") == identity, "diagnostic_reviewed_packet_mismatch")
    items = {kind: members[name] for kind, name in DIAGNOSTIC_MEMBERS.items() if name in members}
    require(any(item.size for item in items.values()), "diagnostic_evidence_required")
    roles = metadata.get("roles")
    require(isinstance(roles, dict) and set(roles) == set(items)
            and all(isinstance(role, str) and ROLES.fullmatch(role) for role in roles.values()),
            "diagnostic_archive_roles_invalid")
    expected = diagnostic_archive_metadata(identity, roles)
    require(members["diagnostic.json"] == encode(expected), "diagnostic_archive_metadata_invalid")
    report = diagnostic_archive_report(roles, items, context, output)
    require(members["report.json"] == encode(report), "diagnostic_archive_report_mismatch")
    require(snapshot.observe_path() == snapshot.signature, "diagnostic_packet_changed")
    require(all(item.observe_archive() == item.signature for item in items.values()),
            "diagnostic_archive_changed")
    return {"archive_integrity": "PASS", "admission": "diagnostic_only",
            "privacy": DIAGNOSTIC_PRIVACY, "diagnosis": report}


def diagnostic_archive_metadata(identity, roles):
    return {"packet": identity, "roles": roles, "privacy": DIAGNOSTIC_PRIVACY,
            "admission": "diagnostic_only", "historical_authenticity": "NOT VERIFIED"}


def package_diagnosis(environment, files, *, packet, output, publication_guard=None):
    """Publish a private ZIP of exact originals only after offline replay passes."""
    reviewed = diagnostic_reviewed_packet(packet)
    context, declaration, identity, snapshot = reviewed
    destination = collection_destination(environment, output)
    lexical_root = Path(environment["BUNDLE_ROOT"]).absolute()
    lexical_output = Path(output).absolute()
    require(lexical_root == lexical_root.resolve(strict=True) and destination == lexical_output
            and ".." not in lexical_output.parts, "diagnostic_output_alias")
    relative(lexical_output.relative_to(lexical_root).as_posix())
    roles, items = diagnostic_inputs(environment, files, archive=True)
    require(any(item.size for item in items.values()), "diagnostic_evidence_required")
    for kind, item in items.items():
        require(not os.path.samefile(item.path, snapshot.path), "diagnostic_packet_evidence_collision:" + kind)
    report = diagnostic_archive_report(roles, items, context, declaration)
    members = {DIAGNOSTIC_MEMBERS[kind]: item for kind, item in items.items()}
    members.update({"diagnostic.json": encode(diagnostic_archive_metadata(identity, roles)),
                    "report.json": encode(report)})

    def verify_candidate(path):
        require(diagnostic_archive_records(path, reviewed)["diagnosis"] == report,
                "diagnostic_archive_evidence_changed")
        require(collection_destination(environment, output) == destination,
                "diagnostic_output_changed")
        for kind, item in items.items():
            require(item.observe_path() == item.signature, "diagnostic_evidence_changed:" + kind)

    result = {"diagnostic_archive_created": True, "archive_integrity": "PASS",
              "admission": "diagnostic_only", "privacy": DIAGNOSTIC_PRIVACY, "diagnosis": report}
    if publication_guard is None:
        archive_write(destination, members, diagnostic_validate=verify_candidate)
        return result
    published = archive_write(destination, members, diagnostic_validate=verify_candidate,
                              publication_guard=publication_guard)
    return result, published


def replay_diagnosis(archive, *, packet):
    """Reinterpret a transferred diagnostic ZIP with the independently held packet."""
    return diagnostic_archive_records(archive, diagnostic_reviewed_packet(packet))


def ingest_result(packet, owner_status, environment, output, owner_status_bytes=None, *, root=None,
                  publication_guard=None):
    """Package supplied production results; never start or repeat a run."""
    members, request, source = packet_read(packet)
    require(request["operation"] == "production", "result_requires_production_request")
    require_legacy_production_source(root, members, request, source)
    reviews_pass(members, request, source)
    require("publication.json" in members, "publication_review_missing")
    published = decode(members["publication.json"])
    require(all(published.get(k) == v for k, v in binding(request, source).items()),
            "publication_binding_mismatch")
    require("result.json" not in members, "result_already_collected")
    native_status_schema(owner_status)
    require(owner_status.get("status") == "success" and owner_status.get("failure_reason") is None,
            "owner_not_successful")
    require(owner_status.get("source_commit") == published["commit"], "owner_source_mismatch")
    validate_execution_receipt(owner_status, source, published, success=True)
    require(owner_status.get("analysis_returncode") == 0
            and not isinstance(owner_status.get("analysis_returncode"), bool), "analysis_not_successful")
    for flag in NATIVE_SUCCESS_FLAGS:
        require(owner_status.get(flag) is True, "owner_gate_incomplete:" + flag)
    output = collection_destination(environment, output)
    declarations = output_declarations(request)
    item = declarations[0]
    require(item["role"] in environment, "environment_role_missing:" + item["role"])
    original = contained(environment[item["role"]], item["path"])
    # A retained transfer may have moved roots. Original-attempt identity is
    # checked against the approved path digest, never this custody location.
    require(isinstance(owner_status.get("expected_zip_path"), str)
            and owner_status["expected_zip_path"].replace("\\", "/").endswith("/" + item["path"]),
            "native_attempt_mismatch")
    raw_status = encode(owner_status) if owner_status_bytes is None else owner_status_bytes
    require(decode(raw_status) == owner_status, "native_status_bytes_conflict")
    evidence = read_native_evidence(original, environment[item["role"]], raw_status)
    identity = owner_status.get("zip_identity")
    require(isinstance(identity, dict) and type(identity.get("bytes")) is int
            and identity["bytes"] >= 0 and HEX64.fullmatch(str(identity.get("sha256", ""))),
            "native_identity_missing:owner_zip")
    outputs = {"inputs": [{**item, "sha256": identity.get("sha256"),
                            "producer": owner_status["source_commit"], "cohort": "pending-native-validation"}]}
    payload, records = collect_files(outputs, environment)
    require(not (set(payload) & set(members)), "payload_collision")
    members.update(evidence)
    members.update(payload)
    native = validate_native(members, request, source)
    for record in records:
        record.update(producer=native["producer_commit"], cohort=native["cohort"],
                      provenance_status=native["provenance_status"])
    members["result.json"] = encode({"operation": "production", **binding(request, source),
        "native_provenance": native, "outputs": records, "owner_success": True,
        "scientific_acceptance": "NOT VERIFIED"})
    # Validate the exact candidate members before any accepted destination exists.
    if publication_guard is None:
        archive_write(output, members)
    else:
        return archive_write(output, members, publication_guard=publication_guard)


@contextmanager
def integrated_git_scope():
    previous = {key: value for key, value in os.environ.items() if key.upper().startswith("GIT_")}
    controls = {"GIT_OPTIONAL_LOCKS": "0", "GIT_NO_LAZY_FETCH": "1", "GIT_CONFIG_COUNT": "3",
                "GIT_CONFIG_KEY_0": "core.fsmonitor", "GIT_CONFIG_VALUE_0": "false",
                "GIT_CONFIG_KEY_1": "core.hooksPath", "GIT_CONFIG_VALUE_1": os.devnull,
                "GIT_CONFIG_KEY_2": "diff.autoRefreshIndex", "GIT_CONFIG_VALUE_2": "false"}
    try:
        for key in previous:
            del os.environ[key]
        os.environ.update(controls)
        yield
    finally:
        for key in controls:
            os.environ.pop(key, None)
        os.environ.update(previous)


def integrated_directory(path):
    info = path.lstat()
    require(path.resolve(strict=True) == path and stat.S_ISDIR(info.st_mode),
            "integrated_directory_changed")
    return info.st_dev, info.st_ino, info.st_mode


def integrated_configured_directory(path, expected):
    info = path.lstat()
    require(path.resolve(strict=True) == expected, "integrated_configured_destination_changed")
    return info.st_dev, info.st_ino, info.st_mode


def integrated_plan(root, packet, environment_path, environment=None):
    require(environment_path is not None, "production_environment_file_required")
    packet = Path(packet).resolve(strict=True)
    environment_path = Path(environment_path).resolve(strict=True)
    private = environment_read(environment_path)
    require(environment is None or private == environment, "production_environment_file_mismatch")
    packet_digest = packet_transport_digest(packet)
    members, request, source, published = farm_ready(root, packet)
    require(request["operation"] == "production" and request["production"]["owner"] == NATIVE_OWNER
            and "execution" in source and "result.json" not in members, "integrated_bound_production_required")
    declaration = output_declarations(request)[0]
    require(declaration["role"] == "BUNDLE_ROOT", "integrated_bundle_role_required")
    spec = check_packet_execution(members, request, source)
    scope = {}
    observed, paths, volatile = execution_configuration(root, request, private, spec,
        expected=source["execution"], transport_inputs=production_transport_inputs(packet, environment_path),
        launcher_scope=scope)
    check_execution_configuration(source["execution"], observed)
    python, repo, artifact, native, _ = paths
    require(git(repo, "rev-parse", "HEAD").decode().strip() == published["commit"],
            "production_checkout_commit_mismatch")
    verifier = repo / "tools/kaonlt_workflow.py"
    require(verifier.resolve(strict=True) == verifier and (repo / NATIVE_OWNER).resolve(strict=True) == repo / NATIVE_OWNER,
            "integrated_executable_alias")
    verifier_bytes = verifier.read_bytes()
    normalized = verifier_bytes.replace(b"\r\n", b"\n")
    require(hashlib.sha1(b"blob " + str(len(normalized)).encode() + b"\0" + normalized).hexdigest()
            == source["entries"]["tools/kaonlt_workflow.py"]["blob"], "production_local_verifier_changed")
    require(packet_transport_digest(packet) == packet_digest, "production_invocation_packet_changed")
    outer = native.with_name(native.stem + "-return.zip")
    reservation = native.with_name("." + native.stem + "-return-private")
    bundle_role = Path(private["BUNDLE_ROOT"])
    bundle_root = bundle_role.resolve(strict=True)
    require(sha(bundle_root.as_posix().encode()) == observed["roles"]["BUNDLE_ROOT"],
            "integrated_configured_destination_changed")
    lexical_parent = (bundle_role / declaration["path"]).parent
    require(collection_destination(private, lexical_parent / outer.name) == outer,
            "integrated_return_destination_changed")
    require(not os.path.lexists(outer), "output_exists")
    configured = {bundle_role: bundle_root, Path(private["ARTIFACT_ROOT"]): artifact}
    configured = [(path, target, integrated_configured_directory(path, target))
                  for path, target in configured.items()]
    # Packaging operates on the bound canonical custody. The original
    # environment file and its role spellings still go to the owner.
    custody_environment = PrivateEnvironment(
        {**private, "BUNDLE_ROOT": str(bundle_root), "ARTIFACT_ROOT": str(artifact)},
        private.source_path, private.resolved_source, private.source_stat, private.source_digest)
    require(not os.path.lexists(reservation), "integrated_attempt_reserved")
    summary = artifact / spec[2]
    evidence = {"status": artifact / (native.stem + "-gate-status.json"),
                "log": artifact / (native.stem + ".log"), "run-summary": summary, "bundle": native}
    delivered = {kind: native.with_name(native.stem + suffix) for kind, suffix in
                 (("status", "-gate-status.json"), ("log", ".log"), ("run-summary", "-run-summary.json"))}
    destinations = {p: "owner_evidence" for p in (*scope["evidence"], *evidence.values(), *delivered.values())}
    require(outer not in destinations and reservation not in destinations, "integrated_return_collision")
    destinations.update({outer: "outer_return", reservation: "terminal_storage"})
    validate_writable_destinations(volatile, destinations)
    require_protected_files_disjoint(scope["protected"], destinations)
    before_summary = None
    if os.path.lexists(summary):
        info = summary.lstat()
        require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, "integrated_original_summary_alias")
        before_summary = (info.st_dev, info.st_ino)
    directories = {p: integrated_directory(p) for p in (native.parent, artifact, volatile)}
    binding_id = sha(encode([packet_digest, sha(verifier_bytes), private.source_digest,
                             outer.as_posix(), [(p.as_posix(), i) for p, i in directories.items()],
                             [(p.as_posix(), t.as_posix(), i) for p, t, i in configured]]))
    protected = {path.resolve(strict=True): native_log_signature(path.stat())
                 for _, path in scope["protected"]}
    return {"paths": paths, "environment": custody_environment, "environment_path": environment_path,
            "packet": packet, "binding": binding_id, "directories": directories,
            "configured": configured, "lexical_parent": lexical_parent,
            "protected": protected, "outer": outer, "reservation": reservation, "evidence": evidence,
            "delivered": delivered, "before_summary": before_summary,
            "owner_args": resolved_invocation_args(request, published, paths),
            "verifier_sha256": sha(verifier_bytes),
            "transport": dict(zip(EXECUTION_TRANSPORT, (packet.as_posix(), environment_path.as_posix(),
                                                       packet_digest + "." + sha(verifier_bytes)))),
            "source": source, "published": published}


def integrated_original(path):
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1 and path.resolve(strict=True) == path,
            "integrated_evidence_alias")
    return stable_payload(path.parent, path.name, native_log=True)


@contextmanager
def integrated_capture_directory(reservation, parent_identity):
    parent = reservation.parent
    require(integrated_directory(parent) == parent_identity, "integrated_destination_parent_changed")
    fd = None
    try:
        if os.name != "nt":
            fd = os.open(parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
            info = os.fstat(fd)
            require((info.st_dev, info.st_ino, info.st_mode) == parent_identity,
                    "integrated_destination_parent_changed")
            os.mkdir(reservation.name, mode=0o700, dir_fd=fd)
            captured = os.open(reservation.name, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW, dir_fd=fd)
            try:
                require(os.path.samestat(os.fstat(captured), reservation.lstat()),
                        "integrated_terminal_parent_changed")
                descriptor = os.open("terminal.log", os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600,
                                     dir_fd=captured)
                with os.fdopen(descriptor, "wb") as stream:
                    yield stream
            finally:
                os.close(captured)
        else:
            reservation.mkdir(mode=0o700)
            require(integrated_directory(parent) == parent_identity, "integrated_destination_parent_changed")
            with (reservation / "terminal.log").open("xb") as stream:
                yield stream
    except FileExistsError:
        raise Blocked("integrated_attempt_reserved") from None
    finally:
        if fd is not None:
            os.close(fd)


def integrated_failure_evidence(plan, terminal, started, finished):
    originals = plan["evidence"]
    items = {"terminal": integrated_original(terminal)}
    omitted = {}
    terminal_bytes = diagnostic_bytes(items["terminal"], "terminal")
    require(terminal_bytes is not None, "integrated_terminal_too_large")
    # An exclusive initial checkpoint collision can leave someone else's valid
    # status in the ordinary artifact root. Do not read it as this attempt.
    boundary = (b"Initial owner status publication failed; child not started.",
                b"Packet invocation rejected before storage admission; child not started.")
    status = None
    if not any(line.strip() in boundary for line in terminal_bytes.splitlines()):
        try:
            candidate = integrated_original(originals["status"])
            value = diagnostic_json(diagnostic_bytes(candidate, "status"))
            timestamp = datetime.fromisoformat(value["started_at_utc"])
            require(started <= timestamp <= finished
                    and value.get("expected_zip_path") == plan["paths"][3].as_posix()
                    and value.get("source_commit") == plan["published"]["commit"],
                    "integrated_status_unattributed")
            validate_execution_receipt(value, plan["source"], plan["published"], success=False)
            native_status_schema(value)
            items["status"], status = candidate, value
        except (Blocked, OSError, ValueError, TypeError, KeyError):
            pass
    if status is None:
        omitted["status"] = "no_current_owner_checkpoint"
    companions = (status or {}).get("companion_evidence")
    companions = companions if isinstance(companions, dict) else {}
    identities = {"bundle": (status or {}).get("zip_identity"),
                  "log": companions.get("log"), "run-summary": companions.get("run_summary")}
    # A summary published before collection identifies the same owner-created
    # worktree and records the completed log hash, even before delivery.
    if status is not None and status.get("analysis_completed") is True:
        try:
            candidate = integrated_original(originals["run-summary"])
            info = candidate.path.lstat()
            record = diagnostic_json(diagnostic_bytes(candidate, "run-summary"))
            require((info.st_dev, info.st_ino) != plan["before_summary"]
                    and record.get("schema_version") == "e8_4_fix5_canonical_five_run_summary/v1"
                    and record["source_commit"] == status["source_commit"]
                    and record["analysis_worktree"] == status["analysis_worktree"]
                    and record["analysis_worktree"]["owner_created"] is True
                    and record["zip_identity"]["path"] == status["expected_zip_path"]
                    and record["zip_identity"]["success_receipt"] == str(originals["status"]),
                    "integrated_summary_unattributed")
            require(not diagnostic_identity(identities["run-summary"])
                    or all(member_identity(candidate)[key] == identities["run-summary"][key]
                           for key in ("bytes", "sha256")), "integrated_summary_identity_conflict")
            items["run-summary"] = candidate
            if not diagnostic_identity(identities["log"]):
                identities["log"] = {"sha256": record.get("log_sha256")}
        except (Blocked, OSError, ValueError, TypeError, KeyError, AttributeError):
            pass
    for kind in ("log", "bundle"):
        identity = identities[kind]
        if isinstance(identity, dict) and HEX64.fullmatch(str(identity.get("sha256", ""))):
            try:
                candidate = integrated_original(originals[kind])
                if (candidate.digest == identity["sha256"]
                        and candidate.size == identity.get("bytes", candidate.size)):
                    items[kind] = candidate
            except (Blocked, OSError):
                pass
    for kind in ("bundle", "run-summary", "log"):
        if kind not in items and (kind != "log" or status is None or status.get("analysis_started") is True):
            omitted[kind] = "original_identity_unavailable_or_conflicting"
    return items, omitted


def run_with_return(root, packet, environment_path, expected, *, actual_python=None):
    with integrated_git_scope():
        return integrated_owner_return(root, packet, environment_path, expected,
                                       actual_python=actual_python or sys.executable)


def integrated_owner_return(root, packet, environment_path, expected, *, actual_python):
    plan = integrated_plan(root, packet, environment_path)
    require(HEX64.fullmatch(expected) and expected == plan["binding"], "integrated_invocation_binding_mismatch")
    python, repo, artifact, native, _ = plan["paths"]
    require(python_entry(actual_python) == python, "production_executing_python_mismatch")
    require(sha(Path(__file__).read_bytes()) == plan["verifier_sha256"], "production_executing_verifier_mismatch")
    environment, outer, reservation = plan["environment"], plan["outer"], plan["reservation"]
    terminal = reservation / "terminal.log"
    retained = {}

    def custody():
        require(all(integrated_configured_directory(path, target) == ident
                    for path, target, ident in plan["configured"])
                and plan["lexical_parent"].resolve(strict=True) == native.parent,
                "integrated_configured_destination_changed")
        require(all(integrated_directory(path) == ident for path, ident in plan["directories"].items()),
                "integrated_destination_parent_changed")
        require(integrated_directory(reservation) == reservation_identity, "integrated_terminal_parent_changed")
        require(all(native_log_signature(path.stat()) == ident for path, ident in plan["protected"].items()),
                "integrated_protected_input_changed")
        for value in retained.values():
            require(value.observe_path() == value.signature, "integrated_original_changed")

    def guard():
        custody()
        require(not os.path.lexists(outer), "output_exists")

    receipt = {"return_status": "BLOCKED", "owner_exit": None}
    try:
        with integrated_capture_directory(reservation, plan["directories"][reservation.parent]) as stream:
            reservation_identity = integrated_directory(reservation)
            guard()
            require(not any(os.path.lexists(p) for p in (native, plan["evidence"]["status"],
                        plan["evidence"]["log"], *plan["delivered"].values())),
                    "integrated_owner_output_occupied")
            terminal_identity = terminal.lstat()
            require(stat.S_ISREG(terminal_identity.st_mode) and terminal_identity.st_nlink == 1
                    and (os.name == "nt" or os.path.samestat(os.fstat(stream.fileno()), terminal_identity)),
                    "integrated_terminal_changed")
            started = datetime.now(timezone.utc)
            process = subprocess.run([str(python), "-B", str(repo / NATIVE_OWNER), *plan["owner_args"]],
                cwd=repo, env={**os.environ, **plan["transport"]}, stdout=stream, stderr=subprocess.STDOUT)
            receipt["owner_exit"] = process.returncode
            finished = datetime.now(timezone.utc)
            stream.flush()
            os.fsync(stream.fileno())
        require(os.path.samestat(terminal.lstat(), terminal_identity), "integrated_terminal_changed")
        custody()
        retained["terminal"] = integrated_original(terminal)
        if process.returncode < 0:
            raise Blocked("integrated_owner_interrupted")
        if process.returncode == 0:
            for kind, path in {"bundle": native, **plan["delivered"]}.items():
                retained[kind] = integrated_original(path)
            raw = diagnostic_bytes(retained["status"], "status")
            require(raw is not None, "integrated_success_status_too_large")
            status = diagnostic_json(raw)
            require(isinstance(status, dict), "integrated_success_status_invalid")
            guard()
            published_archive = ingest_result(plan["packet"], status, environment, outer, raw, root=repo,
                                              publication_guard=guard)
            receipt["return_type"] = "production"
        else:
            items, omitted = integrated_failure_evidence(plan, terminal, started, finished)
            retained.update(items)
            files = {}
            for kind, item in items.items():
                role = "BUNDLE_ROOT" if kind in {"terminal", "bundle"} else "ARTIFACT_ROOT"
                files[kind] = (role, item.path.relative_to(Path(environment[role]).resolve()).as_posix())
            receipt["omitted_evidence"] = omitted
            receipt["diagnosis"] = diagnose_result(environment, files, packet=plan["packet"])
            guard()
            archived, published_archive = package_diagnosis(
                environment, files, packet=plan["packet"], output=outer, publication_guard=guard)
            receipt["diagnosis"] = archived["diagnosis"]
            receipt["return_type"] = "diagnostic_only"
        custody()
        require(native_log_signature(outer.lstat()) == published_archive.signature,
                "integrated_published_archive_changed")
        payload = integrated_original(outer)
        require(payload.signature == published_archive.signature
                and member_identity(payload) == member_identity(published_archive),
                "integrated_published_archive_changed")
        custody()
        require(payload.observe_path() == published_archive.signature, "integrated_published_archive_changed")
        receipt.update(return_status="READY",
                       transfer={"path": outer.as_posix(), **member_identity(published_archive)})
        return process.returncode, receipt
    except (Blocked, OSError, ValueError, TypeError, KeyError, KeyboardInterrupt) as exc:
        receipt.pop("return_type", None)
        receipt["packaging_or_capture_error"] = str(exc).split(":", 1)[0] if isinstance(exc, Blocked) else type(exc).__name__
        receipt["available_originals"] = sorted(retained)
        receipt["missing_evidence"] = sorted(set(DIAGNOSTIC_FILES) - set(retained))
        return receipt["owner_exit"] or 2, receipt


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    commands = parser.add_subparsers(dest="action", required=True)
    p = commands.add_parser("prepare")
    p.add_argument("--request", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--environment", type=Path)
    p = commands.add_parser("verify")
    p.add_argument("--packet", required=True, type=Path)
    p = commands.add_parser("check")
    p.add_argument("--packet", required=True, type=Path)
    p = commands.add_parser("record")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--gate", choices=sorted(REVIEW_CHECKS), required=True)
    p.add_argument("--receipt", required=True, type=Path)
    p.add_argument("--evidence-root", type=Path)
    p.add_argument("--output", required=True, type=Path)
    p = commands.add_parser("sync")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p = commands.add_parser("command")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--environment", type=Path)
    p.add_argument("--with-return", action="store_true")
    p = commands.add_parser("run-with-return")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--environment", required=True, type=Path)
    p.add_argument("--binding", required=True)
    for action in ("retrieve", "retrieve-bound"):
        p = commands.add_parser(action, allow_abbrev=action == "retrieve")
        p.add_argument("--packet", required=True, type=Path)
        p.add_argument("--environment", required=True, type=Path)
        p.add_argument("--output", required=True, type=Path)
        if action == "retrieve-bound":
            p.add_argument("--packet-sha256")
    p = commands.add_parser("result")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--owner-status", required=True, type=Path)
    p.add_argument("--environment", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p = commands.add_parser("diagnose", help="Report named original evidence without admission")
    p.add_argument("--environment", required=True, type=Path)
    p.add_argument("--packet", type=Path)
    p.add_argument("--owner", choices=(NATIVE_OWNER, DIRECT_OWNER))
    p.add_argument("--source-commit")
    p.add_argument("--attempt-sha256")
    p.add_argument("--request-id")
    p.add_argument("--output", type=Path, help="Write one private diagnostic ZIP under BUNDLE_ROOT")
    for kind in DIAGNOSTIC_FILES:
        p.add_argument("--" + kind, nargs=2, metavar=("ROLE", "RELATIVE_PATH"))
    p = commands.add_parser("replay-diagnosis", help="Verify and interpret a private diagnostic ZIP offline")
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--packet", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        root = args.root.resolve(strict=True) if args.action != "replay-diagnosis" else None
        if args.action == "prepare":
            result = prepare(root, decode(args.request.read_bytes()), args.output,
                             environment_read(args.environment) if args.environment else None)
        elif args.action == "verify":
            _, request, source = packet_read(args.packet)
            result = {"archive_integrity": "PASS", **binding(request, source),
                      "scientific_acceptance": "NOT VERIFIED"}
        elif args.action == "check":
            _, request, source = packet_read(args.packet)
            check_source(root, request, source)
            result = {"source_binding": "PASS", **binding(request, source)}
        elif args.action == "record":
            record(args.packet, args.gate, decode(args.receipt.read_bytes()), args.output,
                   args.evidence_root or args.receipt.parent, root=root)
            result = {"recorded_attestation": args.gate, "identity_authenticated": False}
        elif args.action == "sync":
            synchronize(root, args.packet, args.output)
            result = {"publication_binding": "PASS", "runtime_verified": False}
        elif args.action == "command":
            print(command(root, args.packet,
                          environment_read(args.environment) if args.environment else None,
                          environment_path=args.environment, with_return=args.with_return), end="")
            return 0
        elif args.action == "run-with-return":
            code, returned = run_with_return(root, args.packet, args.environment, args.binding)
            print(json.dumps(returned, sort_keys=True))
            return code if code > 0 else (130 if code < 0 else 0)
        elif args.action in ("retrieve", "retrieve-bound"):
            anchor = getattr(args, "packet_sha256", UNBOUND_RETRIEVAL)
            retrieve(root, args.packet, args.environment, args.output, packet_sha256=anchor)
            result = {"retrieval_integrity": "PASS", "scientific_acceptance": "NOT VERIFIED"}
        elif args.action == "diagnose":
            files = {kind: getattr(args, kind.replace("-", "_")) for kind in DIAGNOSTIC_FILES
                     if getattr(args, kind.replace("-", "_")) is not None}
            environment = environment_read(args.environment)
            if args.output is None:
                result = diagnose_result(environment, files, packet=args.packet, owner=args.owner,
                                         source_commit=args.source_commit, attempt_sha256=args.attempt_sha256,
                                         request_id=args.request_id)
            else:
                require(all(value is None for value in (args.owner, args.source_commit, args.attempt_sha256,
                                                        args.request_id)),
                        "diagnostic_packet_expectations_cannot_be_overridden")
                result = package_diagnosis(environment, files, packet=args.packet, output=args.output)
        elif args.action == "replay-diagnosis":
            result = replay_diagnosis(args.archive, packet=args.packet)
        else:
            raw_status = args.owner_status.read_bytes()
            ingest_result(args.packet, decode(raw_status),
                          environment_read(args.environment), args.output, raw_status, root=root)
            result = {"production_result_packaged": True, "scientific_acceptance": "NOT VERIFIED"}
        print(json.dumps(result, sort_keys=True))
        return 0
    except (Blocked, OSError, TypeError, KeyError, SyntaxError) as exc:
        reason = str(exc) if isinstance(exc, Blocked) else "invalid_or_unavailable:" + type(exc).__name__
        print(json.dumps({"status": "BLOCKED", "first_failed_invariant": reason}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
