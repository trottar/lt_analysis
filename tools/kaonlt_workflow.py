#!/usr/bin/env python3
"""Portable handoffs and exact retained-file collection; never runs analysis.

Standard library only. Reviews are supplied attestations, not authenticated
identities. Integrity/readiness checks do not confer scientific admission.
"""
from __future__ import annotations

import argparse
import ast
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import sys
import tempfile
import zipfile


SCHEMA = "kaonlt_workflow/v1"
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
    def __init__(self, path, digest, size, signature):
        self.path, self.digest, self.size, self.signature = path, digest, size, signature

    @contextmanager
    def open(self):
        require(file_signature(self.path.stat()) == self.signature, "input_changed_before_packaging")
        with self.path.open("rb") as stream:
            before = file_signature(os.fstat(stream.fileno()))
            yield stream
            require(file_signature(os.fstat(stream.fileno())) == before,
                    "input_changed_during_packaging")
        require(file_signature(self.path.stat()) == self.signature, "input_replaced_during_packaging")


class ArchivePayload:
    def __init__(self, archive, name, digest, size):
        self.archive, self.name, self.digest, self.size = archive, name, digest, size

    @contextmanager
    def open(self):
        with zipfile.ZipFile(self.archive) as archive, archive.open(self.name) as stream:
            yield stream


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


def production_provenance_unavailable():
    """Never substitute outer integrity for an original execution evidence binding.

    The current interface supplies only status flags and paths. There is no
    supported original owner/summary/config/native-manifest adapter yet. Do not
    silently invent that evidence, including when consuming legacy packets.
    This blocks this utility's admission only, not existing scientific owners.
    """
    raise Blocked("production_provenance_unsupported:original_owner_attempt_config_inventory_binding_missing")


def collection_destination(environment, output):
    """Constrain a new collection to BUNDLE_ROOT without publishing root values."""
    require("BUNDLE_ROOT" in environment, "environment_role_missing:BUNDLE_ROOT")
    root = Path(environment["BUNDLE_ROOT"]).resolve(strict=True)
    require(root.is_dir(), "output_role_not_directory")
    destination = Path(output).absolute()
    require(not os.path.lexists(destination), "output_exists")
    try:
        destination.parent.resolve(strict=True).relative_to(root)
    except (ValueError, OSError) as exc:
        raise Blocked("output_outside_bundle_role") from exc
    return destination


def validate_request(request):
    require(isinstance(request, dict), "request_not_object")
    allowed = {"schema", "id", "operation", "objective", "source_paths", "new_files",
               "contract", "inputs", "expected_outputs", "model", "science_gate",
               "production"}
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
    if request["operation"] == "production":
        require(outputs, "expected_outputs_missing")
        p = request.get("production")
        require(isinstance(p, dict) and set(p) == {"owner", "argv", "mode", "chain"},
                "production_fields")
        relative(p["owner"])
        require(p["owner"].startswith("testing/") and p["owner"].endswith(".py"),
                "production_requires_tracked_owner")
        require(p["mode"] in {"full", "debug", "iteration", "automated"},
                "production_mode")
        require(isinstance(p["argv"], list) and all(isinstance(a, str) for a in p["argv"]),
                "production_argv")
        require(isinstance(p["chain"], dict) and set(p["chain"]) == {
            "launcher", "producer", "checker", "collector", "invocation"},
                "production_chain_incomplete")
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


def archive_write(output, members):
    output = Path(output)
    require(not output.exists(), "output_exists")
    require(output.parent.is_dir(), "output_parent_missing")
    require("manifest.json" not in members, "reserved_manifest_name")
    manifest = {"schema": SCHEMA, "files": {
        name: member_identity(raw) for name, raw in sorted(members.items())}}
    members = {**members, "manifest.json": encode(manifest)}
    for name in members:
        relative(name)
    # Private temporary file and exclusive destination creation; never replace.
    fd, temp = tempfile.mkstemp(prefix=".kaonlt-workflow-", dir=output.parent)
    try:
        with os.fdopen(fd, "w+b") as stream:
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
        archive_read(temp)
        # Same-directory hard link publishes atomically and refuses overwrite.
        # Unsupported output filesystems fail without a partial accepted ZIP.
        if os.name == "nt":
            # Windows rename is atomic and fails when the destination exists.
            os.rename(temp, output)
        else:
            os.link(temp, output)
        try:
            os.chmod(output, 0o600)
        except OSError:
            pass
    finally:
        Path(temp).unlink(missing_ok=True)
    return output


def archive_read(path):
    try:
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
            require(len(names) == len(set(names)), "archive_duplicate_member")
            for info in z.infolist():
                relative(info.filename)
                require(not info.is_dir() and not stat.S_ISLNK(info.external_attr >> 16),
                        "archive_member_type")
            require("manifest.json" in names, "archive_manifest_missing")
            manifest = decode(z.read("manifest.json"))
            require(set(manifest) == {"schema", "files"} and manifest["schema"] == SCHEMA
                    and isinstance(manifest["files"], dict), "archive_manifest_schema")
            require(set(names) == set(manifest["files"]) | {"manifest.json"},
                    "archive_inventory_mismatch")
            members = {}
            for name, identity in manifest["files"].items():
                require(isinstance(identity, dict) and set(identity) == {"sha256", "bytes"},
                        "archive_identity_schema")
                if name.startswith("payload/"):
                    with z.open(name) as stream:
                        digest, size = digest_stream(stream)
                    members[name] = ArchivePayload(Path(path), name, digest, size)
                else:
                    require(z.getinfo(name).file_size <= 32 * 1024 * 1024,
                            "metadata_member_too_large:" + name)
                    raw = z.read(name)
                    digest, size = sha(raw), len(raw)
                    members[name] = raw
                require(size == identity["bytes"] and digest == identity["sha256"],
                        "archive_checksum_mismatch:" + name)
            return members
    except (OSError, zipfile.BadZipFile, KeyError, RuntimeError) as exc:
        raise Blocked("archive_unreadable") from exc


def binding(request, source):
    return {"request_digest": sha(encode(request)), "source_digest": source["digest"],
            "handoff_digest": source["handoff_digest"]}


def handoff_digest(members, source):
    immutable = {name: member_identity(raw) for name, raw in members.items()
                 if name in {"request.json", "contract.md", "handoff.txt", "review/tracked.diff", "inputs.json"}
                 or name in source.get("input_members", [])
                 or name.startswith(("context/", "review/additions/"))}
    immutable["source"] = sha(encode({k: v for k, v in source.items() if k != "handoff_digest"}))
    return sha(encode(immutable))


def review_binding(request, source, gate, members):
    result = binding(request, source)
    if gate == "evidence_review":
        result["result_digest"] = sha(encode({name: member_identity(raw)
            for name, raw in members.items() if name == "result.json" or name.startswith("payload/")}))
    return result


def packet_read(path):
    members = archive_read(path)
    require({"request.json", "source.json"} <= set(members), "packet_missing_records")
    request = validate_request(decode(members["request.json"]))
    source = decode(members["source.json"])
    require(source.get("digest") == sha(encode(source.get("entries"))), "source_digest_mismatch")
    require(source.get("handoff_digest") == handoff_digest(members, source), "handoff_content_changed")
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
        if request["operation"] == "production":
            production_provenance_unavailable()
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
            if prior is not None:
                require(all(record.get(k) == prior[k] for k in ("producer", "cohort"))
                        and (prior["sha256"] is None or prior["sha256"] == record["sha256"]),
                        "result_producer_or_cohort_mismatch")
                require(record.get("historical_sha256") == prior["sha256"]
                        and record.get("observed_sha256") == record["sha256"]
                        and record.get("provenance_status") == "DECLARED / NOT VERIFIED"
                        and record.get("prior_hash_verified") is (prior["sha256"] is not None),
                        "result_provenance_labels_invalid")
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
    require(set(members) == permitted, "packet_member_set_mismatch")
    return members, request, source


def prepare(root, request, output, environment=None):
    request = validate_request(request)
    health_digest = memory_health(root)
    source = snapshot(root, request)
    source["memory_health_receipt_sha256"] = health_digest
    if request["operation"] == "production":
        p = request["production"]
        require(all(source["entries"].get(n) for n in p["chain"].values()),
                "production_chain_not_in_source_scope")
        # Existing owners declare their production launcher command explicitly.
        module = ast.parse(contained(root, p["owner"]).read_text(encoding="utf-8"))
        commands = []
        for node in module.body:
            if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "COMMAND"
                                                   for t in node.targets):
                try:
                    commands.append(ast.literal_eval(node.value))
                except (ValueError, TypeError):
                    pass
        launcher_commands = [c for c in commands if isinstance(c, (list, tuple)) and c
                             and c[0] == "./run_Prod_Analysis.sh"]
        require(len(launcher_commands) == 1, "production_owner_launcher_not_declared")
        launcher = launcher_commands[0]
        require(all(isinstance(a, str) for a in launcher), "production_launcher_argv_invalid")
        mode = ("debug" if "-d" in launcher else "automated" if "-a" in launcher else
                "iteration" if any(a.startswith("-i") for a in launcher[1:]) else "full")
        require(mode == p["mode"], "production_mode_does_not_match_owner")
        declared_options = {a.value for node in ast.walk(module)
                            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                            and node.func.attr == "add_argument" for a in node.args
                            if isinstance(a, ast.Constant) and isinstance(a.value, str)}
        require(all(a in declared_options for a in p["argv"] if a.startswith("--")),
                "production_owner_option_not_declared")
    members = {"request.json": encode(request), "source.json": encode(source)}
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


def record(packet, gate, receipt, output, evidence_root=None):
    members, request, source = packet_read(packet)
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
    require(request["operation"] != "analysis", "analysis_has_no_farm_publication_gate")
    require("publication.json" not in members, "publication_already_recorded")
    members["publication.json"] = encode(publication(root, request, source))
    archive_write(output, members)


def farm_ready(root, packet):
    members, request, source = packet_read(packet)
    require(request["operation"] in {"production", "retrieval"}, "analysis_cannot_run_farm")
    reviews_pass(members, request, source)
    check_source(root, request, source)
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


def command(root, packet, environment=None):
    _, request, _, observed = farm_ready(root, packet)
    commit = observed["commit"]
    if request.get("inputs"):
        require(environment is not None, "command_inputs_environment_missing")
        collect_files(request, environment)
    if request["operation"] == "production":
        p = request["production"]
        argv = [p["owner"], *p["argv"]]
        require("{SOURCE_COMMIT}" in p["argv"], "production_source_argument_missing")
    else:
        argv = ["tools/kaonlt_workflow.py", "--root", "{REPO_ROOT}", "retrieve",
                "--packet", "{PACKET}", "--environment", "{ENVIRONMENT}",
                "--output", "{BUNDLE_ROOT}/" + request["id"] + ".zip"]
    return ('cd "${KAONLT_REPO_ROOT}"\nif ( $status != 0 ) exit 1\n'
            '"${KAONLT_PYTHON}" -B ' + " ".join(tcsh_token(a, commit) for a in argv) + "\n")


def environment_read(path):
    env = decode(Path(path).read_bytes())
    require(isinstance(env, dict) and env, "environment_roles_missing")
    for role, value in env.items():
        require(ROLES.fullmatch(role) and isinstance(value, str)
                and Path(value).is_absolute(), "environment_role_invalid")
    return env


def collect_files(request, environment):
    """Read only exact requested files. No subprocess, scan, staging or analysis."""
    payload, records = {}, []
    for item in request.get("inputs", []):
        role, name = item["role"], item["path"]
        require(role in environment, "environment_role_missing:" + role)
        path = contained(environment[role], name)
        path_before = file_signature(path.stat())
        with path.open("rb") as stream:
            before = os.fstat(stream.fileno())
            digest, size = digest_stream(stream)
            after = os.fstat(stream.fileno())
        # Windows fstat and stat may expose different inode representations;
        # compare each observation with its own earlier observation.
        require(file_signature(before) == file_signature(after)
                and path_before == file_signature(path.stat()) and size == before.st_size,
                "input_changed_during_collection:" + name)
        require(item["sha256"] is None or digest == item["sha256"], "input_hash_mismatch:" + name)
        member = "payload/" + role + "/" + name
        payload[member] = FilePayload(path, digest, size, path_before)
        records.append({**item, "sha256": digest, "observed_sha256": digest,
                        "historical_sha256": item["sha256"],
                        "provenance_status": "DECLARED / NOT VERIFIED",
                        "bytes": size, "member": member,
                        "prior_hash_verified": item["sha256"] is not None})
    return payload, records


def retrieve(root, packet, environment, output):
    members, request, source, observed = farm_ready(root, packet)
    require(request["operation"] == "retrieval", "production_cannot_use_retrieval")
    require("result.json" not in members, "result_already_collected")
    output = collection_destination(environment, output)
    payload, records = collect_files(request, environment)
    require(not (set(payload) & set(members)), "payload_collision")
    members.update(payload)
    members["result.json"] = encode({"operation": "retrieval", **binding(request, source),
        "collector_commit": observed["commit"], "inputs": records,
        "scientific_acceptance": "NOT VERIFIED", "owner_success": True})
    archive_write(output, members)


def ingest_result(packet, owner_status, environment, output, owner_status_bytes=None):
    """Package supplied production results; never start or repeat a run."""
    members, request, source = packet_read(packet)
    require(request["operation"] == "production", "result_requires_production_request")
    reviews_pass(members, request, source)
    require("publication.json" in members, "publication_review_missing")
    published = decode(members["publication.json"])
    require(all(published.get(k) == v for k, v in binding(request, source).items()),
            "publication_binding_mismatch")
    require("result.json" not in members, "result_already_collected")
    require(owner_status.get("status") == "success" and owner_status.get("failure_reason") is None,
            "owner_not_successful")
    require(owner_status.get("source_commit") == published["commit"], "owner_source_mismatch")
    require(owner_status.get("analysis_returncode") == 0
            and not isinstance(owner_status.get("analysis_returncode"), bool), "analysis_not_successful")
    for flag in ("artifact_verification_completed", "collection_completed", "zip_verification_completed"):
        require(owner_status.get(flag) is True, "owner_gate_incomplete:" + flag)
    require(request.get("expected_outputs"), "expected_outputs_missing")
    production_provenance_unavailable()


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
    p = commands.add_parser("retrieve")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--environment", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p = commands.add_parser("result")
    p.add_argument("--packet", required=True, type=Path)
    p.add_argument("--owner-status", required=True, type=Path)
    p.add_argument("--environment", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    try:
        root = args.root.resolve(strict=True)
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
                   args.evidence_root or args.receipt.parent)
            result = {"recorded_attestation": args.gate, "identity_authenticated": False}
        elif args.action == "sync":
            synchronize(root, args.packet, args.output)
            result = {"publication_binding": "PASS", "runtime_verified": False}
        elif args.action == "command":
            print(command(root, args.packet,
                          environment_read(args.environment) if args.environment else None), end="")
            return 0
        elif args.action == "retrieve":
            retrieve(root, args.packet, environment_read(args.environment), args.output)
            result = {"retrieval_integrity": "PASS", "scientific_acceptance": "NOT VERIFIED"}
        else:
            raw_status = args.owner_status.read_bytes()
            ingest_result(args.packet, decode(raw_status),
                          environment_read(args.environment), args.output, raw_status)
            result = {"production_result_packaged": True, "scientific_acceptance": "NOT VERIFIED"}
        print(json.dumps(result, sort_keys=True))
        return 0
    except (Blocked, OSError, TypeError, KeyError, SyntaxError) as exc:
        reason = str(exc) if isinstance(exc, Blocked) else "invalid_or_unavailable:" + type(exc).__name__
        print(json.dumps({"status": "BLOCKED", "first_failed_invariant": reason}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
