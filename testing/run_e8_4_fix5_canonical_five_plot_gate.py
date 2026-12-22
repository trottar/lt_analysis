#!/usr/bin/env python3
"""Own isolated Q4p4W2p74 full analysis, five-setting verification and collection.

Farm execution requires independent review, push, synchronization and readiness
approval. --source-commit is the exact reviewed/pushed execution identity.
Success stdout is one ZIP path; the per-attempt status owns final ZIP identity.
"""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack, contextmanager, redirect_stdout
from datetime import datetime, timezone
import csv
from functools import wraps
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
import zipfile

try:
    from . import run_e8_4_fix5_left_lowe_plot_gate as accepted
except ImportError:
    import run_e8_4_fix5_left_lowe_plot_gate as accepted

collector = accepted.collector
require = accepted.require
sha256 = accepted.sha256
git = accepted.git
collection_module = accepted.collection_module
KINEMATIC = accepted.KINEMATIC
BASE_HEAD = "ed378e0f30a357c6293da64f8f8f3bfbe187d1fe"
PROFILE = "testing/pion_hgcer_validation_bundle_profile_e8_4_canonical_five.json"
PROFILE_ID = "phase_e8_4_fix5_canonical_five_isolated_runtime/v1"
SUMMARY = "Q4p4W2p74_e8_4_fix5_canonical_five_run-summary.json"
MATERIALIZATION_HEAD = "463d2657f696ecee33113edc3393ac51083a8944"
MATERIALIZATION_PREFIX = KINEMATIC + "_kaon_pion-background_hgcer-method-a-"
MATERIALIZATION_NAMES = {
    "comparison": MATERIALIZATION_PREFIX + "current-baseline-authority-comparison-input.json",
    "manifest": MATERIALIZATION_PREFIX + "current-baseline-authority-materialization-manifest.json",
    "f2": MATERIALIZATION_PREFIX + "acceptance-representation-current-baseline-candidate.json",
    "f3": MATERIALIZATION_PREFIX + "acceptance-map-current-baseline-candidate.json",
    "f4": MATERIALIZATION_PREFIX + "parent-preserving-correction-current-baseline-candidate.json"}
MATERIALIZATION_SHA256 = {
    "comparison": "4c3fdab5d05965a1b3f1dc835c9d8c529896e6eaf2da8eb5c8ac8fc26e95257a",
    "manifest": "e7c37f55b24739e8be0fb778a6c3491e17df746263e6d9d71a4f31ec65cd7908",
    "f2": "2fa715b2b5c2d5077e38416fb9eceb814e013e72f308c43526fddff36ddd962e",
    "f3": "c5b86452b790ecbaf5b8f0df05da67efa2fa92aab157b12b153ed7e491a38228",
    "f4": "79e7ceda7221cbeeead4ed5bc306b0e0e670741a27beaa980e22349c555e96d7"}
CANDIDATES = {MATERIALIZATION_NAMES[k]: MATERIALIZATION_SHA256[k] for k in ("f2", "f3", "f4")}
# Observed target state only: replace with reviewed bytes, never use as authority.
RECOGNIZED_STAGING_PREDECESSORS = {
    MATERIALIZATION_NAMES["f2"]: "182433ccd2d13d3f7af80b963e69190ad8f2eb4e295c8216b36585e8ee7409b2"}
F1_SHA256 = {
    "Left-lowe": "eb6f659da0511f0f6ea867420fda0ee6feb77e6698509ccd31f80a92cc541c07",
    "Left-highe": "544ea08f71e74b6b59bc33d05458d4acc051e96fb0327f54ec092a331245c01e",
    "Center-lowe": "2b193dec46b10aebc74dfb51634d19a7fef29362fd0a252d940f2894d18a0a16",
    "Center-highe": "c857911396bed03f9e418ca45a609509ebf1eadf8084d4c0ff2f9cc3a9980941",
    "Right-highe": "e03245494d54a6f812c426d189b220417fdc0888ba1f58a961fbe250ff097652"}
HISTORICAL_INPUT_SHA256 = {
    "f2": "87e0a16870ea34a6611702e1bd4fc02c4dc6a8daa132e75b725a1b782a9a31da",
    "f3": "04a9a576767ba3f81c8c03daab2461998894c655f0d875bd532ad30cb46c0d95",
    "f4": "adcc01900b8adc211e296aaedaa314fdb86207d51483ebfd4b3edf69f558f188"}
CANDIDATE_FINGERPRINTS = {
    "f2": {"representation_fingerprint": "e9df6e09c31dda4d7d724792ce3c40125e27530c4c76e0dbe7f5b9861d0e6216",
           "artifact_fingerprint": "87d9a8780cb2de9f2830afd9e388064151f796654ddb5c4a8e1938443806a0c6"},
    "f3": {"map_fingerprint": "6042e9485827d9884d2a841d5c6cb5e23401e1026c8e2d4bd2022ede15843548",
           "algorithm_fingerprint": "ba29630b2f40a87cbadbe751504ce48f23e2b17a08378a2c8a219f93131cb912",
           "artifact_fingerprint": "e1cf0dd14644034f5d21df27d29f48355cde7c8e85c6123b709a6975c152a302"},
    "f4": {"correction_fingerprint": "71527eecd5828766ebcb3b9ef5e4e1931eb242fabfc1059f04e4eec104f6cc98",
           "artifact_fingerprint": "0b3899e5a3f24a34e04aa550ef162414c1d95af9a786e748612cbcb018dbcad4"}}
F3_RECONSTRUCTION = {KINEMATIC: {"source_file_sha256": MATERIALIZATION_SHA256["f3"],
    **CANDIDATE_FINGERPRINTS["f3"], "farm_source_head": "0" * 40}}
SCIENTIFIC_GATE = {"f2_scientific_payload_match": True, "f3_scientific_payload_match": True,
                   "f4_scientific_payload_match": False, "first_changed_stage": "F4"}
FARM_OUTPUTS = accepted.FARM_OUTPUTS
GATE_PATHS = ("src", "testing", "tools", "farm_env", "background_samples",
              "run_Prod_Analysis.sh", "set_SymLinks.sh")
# The unchanged collector's schema fixes serialization order. The scientific
# inventory is exactly these five pairs, with no Right/lowe.
CANONICAL_SETTINGS = accepted.CANONICAL_SETTINGS
COMMAND = ["./run_Prod_Analysis.sh", "4p4", "2p74"]
PACKET_EXECUTION_SCHEMA = "kaonlt_native_invocation/v1"
PACKET_TRANSPORT = ("KAONLT_H2_PACKET", "KAONLT_H2_ENVIRONMENT", "KAONLT_H2_EXPECTED")
PRE_CHILD_CHECKS = {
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
    "output_must_be_fresh_and_external", "production_materialization_hash_mismatch",
    "production_materialization_directory_missing", "publication_review_missing",
    "publication_changed_since_review", "publication_binding_mismatch",
    "source_commit_requires_full_sha", "wrong_branch", "wrong_head", "source_not_observed_pushed",
    "owner_source_not_committed", "dirty_gate_source",
    "output_zip_already_exists", "output_directory_missing", "run_log_already_exists",
    "candidate_materialization_directory_missing", "materialization_hash_mismatch",
    "materialization_source_or_schema_mismatch", "materialization_source_changed",
    "collector_profile_mismatch", "collector_source_check_failed", "collector_source_identity_invalid",
    "canonical_five_lineage_preflight_failed", "analysis_artifact_root_mismatch", "ltsep_probe_failed",
    "ltanapath_not_isolated", "background_simc_worksim_would_mutate",
    "launcher_destination_invalid", "launcher_destination_changed",
    "ordinary_checkout_changed", "installed_ltsep_changed",
    "worktree_cleanup_path_invalid", "worktree_cleanup_incomplete", "worktree_parent_cleanup_incomplete",
}
PATH_FIELDS = ("VOLATILEPATH", "ANALYSISPATH", "HCANAPATH", "REPLAYPATH",
               "UTILPATH", "PACKAGEPATH", "OUTPATH", "ROOTPATH", "SKIMPATH",
               "REPORTPATH", "CUTPATH", "PARAMPATH", "SCRIPTPATH", "ANATYPE",
               "USER", "HOST", "SIMCPATH", "LTANAPATH")


def validate_settings(settings):
    require(settings == list(CANONICAL_SETTINGS), "canonical_five_inventory_invalid")


class CleanupFailure(ValueError):
    def __init__(self, primary, cleanup):
        super().__init__(str(cleanup))
        self.primary = primary
        self.cleanup = cleanup


@contextmanager
def preserve_failure_during_cleanup(cleanup, *, keep_first_cleanup=False):
    """Run the existing cleanup while retaining a failure from its body."""
    try:
        yield
    except BaseException as primary:
        try:
            cleanup()
        except BaseException as secondary:
            if keep_first_cleanup and isinstance(primary, CleanupFailure):
                raise primary from secondary
            raise CleanupFailure(primary, secondary) from secondary
        raise
    else:
        cleanup()


def verify_candidate_materialization(directory):
    directory = Path(directory).resolve()
    require(directory.is_dir(), "candidate_materialization_directory_missing")
    payloads, identities = {}, {}
    for key, name in MATERIALIZATION_NAMES.items():
        path = directory / name
        require(path.is_file() and sha256(path) == MATERIALIZATION_SHA256[key],
                "materialization_hash_mismatch:" + key)
        payloads[key] = collector._strict_json_payload(path)
        require(isinstance(payloads[key], dict), "materialization_payload_invalid:" + key)
        identities[key] = {"path": str(path), "sha256": MATERIALIZATION_SHA256[key], "bytes": path.stat().st_size}
    manifest, comparison = payloads["manifest"], payloads["comparison"]
    require(manifest.get("schema_version") == "method_a_current_baseline_authority_materialization/v1" and
            manifest.get("source_head") == MATERIALIZATION_HEAD and manifest.get("kinematic_token") == KINEMATIC,
            "materialization_source_or_schema_mismatch")
    for key, expected in {"complete": True, "non_authoritative": True, "accepted_authority_mutated": False,
                          "production_objects_mutated": False, "production_application_performed": False,
                          "method_a_promoted": False}.items():
        require(manifest.get(key) is expected, "materialization_flag_mismatch:" + key)
    require(manifest.get("errors") == [], "materialization_errors_present")
    require(comparison.get("schema_version") == "method_a_current_baseline_authority_comparison/v1" and
            comparison.get("non_authoritative") is True, "comparison_schema_invalid")
    require(comparison.get("accepted_file_sha256") == HISTORICAL_INPUT_SHA256,
            "materialization_historical_inputs_mismatch")
    accepted_inputs = manifest.get("accepted_inputs", {})
    require(set(accepted_inputs) == set(HISTORICAL_INPUT_SHA256) and
            all(accepted_inputs[k].get("raw_sha256") == v for k, v in HISTORICAL_INPUT_SHA256.items()),
            "materialization_historical_inputs_mismatch")
    row = manifest.get("comparison_input", {})
    require(row.get("raw_sha256") == MATERIALIZATION_SHA256["comparison"] and
            row.get("copied_output_raw_sha256") == MATERIALIZATION_SHA256["comparison"] and
            row.get("copied_output_basename") == MATERIALIZATION_NAMES["comparison"] and
            row.get("schema_version") == comparison["schema_version"], "materialization_comparison_mismatch")
    f1 = manifest.get("current_f1_inputs")
    require(isinstance(f1, list) and len(f1) == 5 and f1 == comparison.get("f1_inputs") and
            {r.get("setting_id"): r.get("source_file_sha256") for r in f1} == F1_SHA256,
            "materialization_f1_inventory_mismatch")
    require(all(r.get("alias") == r.get("setting_id") and
                r.get("setting", {}).get("kinematic_token") == KINEMATIC for r in f1),
            "materialization_f1_setting_mismatch")
    for key, value in SCIENTIFIC_GATE.items():
        for gate in (manifest.get("scientific_gate", {}), comparison.get("summary", {})):
            require((gate.get(key) is value) if isinstance(value, bool) else gate.get(key) == value,
                    "materialization_scientific_gate_mismatch")
    require(comparison.get("candidate_serialized_sha256") ==
            {k: MATERIALIZATION_SHA256[k] for k in ("f2", "f3")}, "comparison_candidate_identity_mismatch")
    require(comparison.get("diagnostic_f3_authority_override") == F3_RECONSTRUCTION and
            manifest.get("diagnostic_f3_authority_override") == {
                "accepted_authority": False, "purpose": "diagnostic_candidate_construction_only",
                "record": F3_RECONSTRUCTION}, "materialization_f3_reconstruction_mismatch")
    outputs = manifest.get("candidate_outputs", {})
    require(set(outputs) == {"f2", "f3", "f4"}, "materialization_candidate_inventory_mismatch")
    for stage, body_name, fingerprint in (("f2", "representation", "representation_fingerprint"),
            ("f3", "acceptance_map", "map_fingerprint"), ("f4", "correction", "correction_fingerprint")):
        artifact, row = payloads[stage], outputs[stage]
        body = artifact.get(body_name, {})
        expected = {"basename": MATERIALIZATION_NAMES[stage], "raw_sha256": MATERIALIZATION_SHA256[stage],
                    "non_authoritative": True, **CANDIDATE_FINGERPRINTS[stage]}
        require(all(row.get(k) == v for k, v in expected.items()) and artifact.get("non_authoritative") is True and
                artifact.get("artifact_fingerprint") == expected["artifact_fingerprint"] and
                body.get("fingerprint") == expected[fingerprint], "materialization_candidate_identity_mismatch:" + stage)
        if stage == "f3":
            require(body.get("algorithm_fingerprint") == expected["algorithm_fingerprint"],
                    "materialization_candidate_identity_mismatch:f3")
        if stage == "f4":
            inherited = {"f3_source_file_sha256": MATERIALIZATION_SHA256["f3"],
                         **{"f3_" + k: v for k, v in CANDIDATE_FINGERPRINTS["f3"].items()}}
            require(all(row.get(k) == v and body.get(k) == v for k, v in inherited.items()),
                    "materialization_f4_inherited_identity_mismatch")
    return {"passed": True, "source_head": MATERIALIZATION_HEAD, "files": identities,
            "f1_sha256": dict(F1_SHA256), "scientific_gate": dict(SCIENTIFIC_GATE)}


def stage_candidates(directory, outdir, verification, status=None):
    require(verification.get("passed") is True, "candidate_materialization_not_verified")
    require(not outdir.resolve().is_relative_to(Path(directory).resolve()), "candidate_destination_inside_materialization")
    plans = []
    for name, digest in CANDIDATES.items():
        source, target = Path(directory).resolve() / name, outdir / name
        require(source.resolve() != target.resolve() and not target.is_symlink(), "candidate_source_target_alias")
        before = sha256(target) if target.is_file() else None
        require(not target.exists() or target.is_file(), "candidate_target_not_file")
        require(before in (None, accepted.CANDIDATES.get(name), digest,
                           RECOGNIZED_STAGING_PREDECESSORS.get(name)), "unknown_candidate_target:" + name)
        require(sha256(source) == digest, "materialization_source_changed:" + name)
        plans.append((source, target, before, digest))
    records = []
    for source, target, before, digest in plans:
        action = "no-op" if before == digest else "installed" if before is None else "replaced"
        if before != digest:
            temporary = None
            def remove_temporary():
                if temporary is not None and temporary.exists():
                    temporary.unlink()

            with preserve_failure_during_cleanup(remove_temporary):
                with tempfile.NamedTemporaryFile(prefix=".candidate-stage-", dir=outdir, delete=False) as handle:
                    temporary = Path(handle.name)
                    with source.open("rb") as stream: shutil.copyfileobj(stream, handle)
                    handle.flush(); os.fsync(handle.fileno())
                require(sha256(temporary) == digest, "candidate_staging_hash_mismatch")
                require(not target.is_symlink() and (sha256(target) if target.is_file() else None) == before,
                        "candidate_target_changed_during_staging")
                os.replace(temporary, target)
        require(sha256(target) == digest, "candidate_installation_hash_mismatch")
        records.append({"path": str(target), "before_sha256": before, "after_sha256": digest, "action": action})
        if status is not None: status.update(candidate_installation={"passed": False, "files": list(records)})
    return {"passed": True, "files": records}


def validate_candidate_lineage(outdir, module):
    """Read JSON and run the existing calculators; retain aggregate evidence only."""
    paths = module.accepted_f6_3_artifact_paths(outdir, KINEMATIC)
    f1, f2, f3, f4, hashes = module.load_accepted_f6_3_authority(paths, include_f2=True)
    expected_f1 = module.F6_3_CANDIDATE_F1_SOURCE_FILE_SHA256
    require(expected_f1 == F1_SHA256, "lineage_f1_identity_mismatch")
    require(set(hashes) == set(expected_f1) | {"f2", "f3", "f4"} and
            all(isinstance(hashes[k], str) and re.fullmatch(r"[0-9a-f]{64}", hashes[k])
                for k in expected_f1), "lineage_f1_hash_inventory_invalid")
    observed_f1 = {k: hashes[k] for k in expected_f1}
    mode = "exact-lineage" if observed_f1 == expected_f1 else "equivalent-new-lineage"
    require(hashes.get("f2") == CANDIDATES[Path(paths["f2"]).name] and
            hashes.get("f3") == CANDIDATES[Path(paths["f3"]).name] and
            hashes.get("f4") == CANDIDATES[Path(paths["f4"]).name], "lineage_f2_f3_f4_identity_mismatch")
    settings = []
    for setting_id in F1_SHA256:
        factors, provenance, rows = module.reconstruct_transient_factor_map(f1, f3, f4,
            f2_artifact=f2, f2_input_file_sha256=hashes["f2"],
            f1_input_file_hashes=observed_f1, f3_input_file_sha256=hashes["f3"],
            f4_input_file_sha256=hashes["f4"], setting_id=setting_id)
        require(factors and set(factors) == set(rows) and
                all(math.isfinite(float(v)) and float(v) > 0 for v in factors.values()),
                "lineage_factor_population_invalid:" + setting_id)
        application = [row for artifact in f1
            if artifact["setting"]["phi_setting"] + "-" +
               artifact["setting"]["epsilon_filename_token"] == setting_id
            for row in artifact["contract"]["application_records"]]
        require(set(factors) == {(str(row["source_label"]), int(row["entry_index"]))
                                for row in application} and
                {row["t_index"] for row in rows.values()} == {0, 1, 2} and
                all(rows[(str(row["source_label"]), int(row["entry_index"]))]["t_index"] ==
                    row["t_index"] for row in application),
                "lineage_factor_parent_inventory_invalid:" + setting_id)
        require(provenance.get("selected_setting_id") == setting_id and
                provenance.get("schema_version") == module.F6_3_PARALLEL_SCHEMA_VERSION and
                provenance.get("candidate_validation_source_head") == MATERIALIZATION_HEAD and
                provenance.get("accepted_f1_source_file_sha256") == observed_f1 and
                provenance.get("candidate_f3_source_file_sha256") == hashes["f3"] and
                provenance.get("candidate_f2_source_file_sha256") == hashes["f2"] and
                provenance.get("candidate_f4_source_file_sha256") == hashes["f4"] and
                provenance.get("transient_factor_population_count") == len(factors) and
                provenance.get("current_baseline_candidate_lineage") is True and
                provenance.get("branch_role") == "parallel_nonproduction_method_a_full_analysis" and
                provenance.get("candidate_f3_reconstruction_role") == "candidate_construction_sentinel_only" and
                provenance.get("transient_factor_identity_fingerprint") ==
                    module._sha256_json(sorted((source, entry) for source, entry in factors)) and
                provenance.get("accepted_f4_runtime_authority", {}).get("accepted_authority_match") is True and
                provenance.get("accepted_f3_source_file_sha256") == hashes["f3"] and
                provenance.get("accepted_f4_source_file_sha256") == hashes["f4"] and
                all(provenance.get("accepted_f4_" + k) ==
                    module.F6_3_CANDIDATE_F4_VALIDATION_AUTHORITY_BY_KINEMATIC[KINEMATIC][k]
                    for k in ("correction_fingerprint", "artifact_fingerprint")) and
                all(provenance.get("accepted_f3_" + k) == v for k, v in
                    module.F6_3_CANDIDATE_F3_RECONSTRUCTION_AUTHORITY_BY_KINEMATIC[KINEMATIC].items()
                    if k in {"map_fingerprint", "algorithm_fingerprint", "artifact_fingerprint"}) and
                provenance.get("production_promotion_performed") is False and
                provenance.get("event_correction_persisted") is False,
                "lineage_setting_provenance_invalid:" + setting_id)
        equivalence = provenance.get("scientific_equivalence", {})
        require(equivalence.get("schema_version") == module.SCIENTIFIC_EQUIVALENCE_SCHEMA and
                equivalence.get("mode") == mode and equivalence.get("all_stages_passed") is True and
                equivalence.get("provenance_exclusions") == {
                    stage: sorted(fields) for stage, fields in module.SCIENTIFIC_PROVENANCE_EXCLUSIONS.items()} and
                all(set(equivalence.get(stage, {})) == {"passed", "first_mismatch_path"} and
                    equivalence[stage].get("passed") is True and
                    equivalence[stage].get("first_mismatch_path") is None
                    for stage in ("f2", "f3", "f4")),
                "lineage_scientific_equivalence_invalid:" + setting_id)
        reviewed = provenance.get("reviewed_candidate", {})
        current = provenance.get("current_runtime_lineage", {})
        require(reviewed == {
                    "validation_materialization_source_head": MATERIALIZATION_HEAD,
                    "f1_source_file_sha256": expected_f1,
                    "f2": module.F6_3_CANDIDATE_F2_AUTHORITY,
                    "f3": module.F6_3_CANDIDATE_F3_RECONSTRUCTION_AUTHORITY_BY_KINEMATIC[KINEMATIC],
                    "f4": module.F6_3_CANDIDATE_F4_VALIDATION_AUTHORITY_BY_KINEMATIC[KINEMATIC]} and
                current.get("reconstruction_role") == "transient_current_lineage_no_farm_authority" and
                current.get("f1_source_file_sha256") == observed_f1 and
                set(current.get("f1_stable_content_fingerprints", {})) == set(expected_f1) and
                all(re.fullmatch(r"[0-9a-f]{64}", str(value)) is not None
                    for value in current.get("f1_stable_content_fingerprints", {}).values()) and
                all(set(current.get(stage, {})) == {
                        "source_file_sha256", "scientific_fingerprint", "artifact_fingerprint"} and
                    all(re.fullmatch(r"[0-9a-f]{64}", str(value)) is not None
                        for value in current[stage].values()) for stage in ("f2", "f3", "f4")),
                "lineage_roles_provenance_invalid:" + setting_id)
        settings.append({"setting_id": setting_id, "factor_count": len(factors),
                         "scientific_equivalence_mode": mode,
                         "f4_shared_reproduction_passed": True, "provenance": provenance})
    return {"passed": True, "observed_sha256": hashes, "settings": settings,
            "reviewed_f1_source_file_sha256": dict(expected_f1),
            "observed_f1_source_file_sha256": observed_f1,
            "f4_shared_reproduction_passed": True}


def lineage_preflight(worktree, outdir, env):
    return python_json(worktree,
        'import json,sys; from pathlib import Path; '
        'sys.path[:0]=[str(Path.cwd()/"src/cuts"),str(Path.cwd()/"src/utility")]; '
        'import pion_hgcer_method_a_parallel_full_procedure as f63; '
        'from testing import run_e8_4_fix5_canonical_five_plot_gate as owner; '
        'print(json.dumps(owner.validate_candidate_lineage(Path(sys.argv[1]),f63),allow_nan=False))',
        (str(outdir),), env=env)


def snapshot(repo):
    return {
        "branch": git(repo, "branch", "--show-current"),
        "head": git(repo, "rev-parse", "HEAD"),
        "origin_test": git(repo, "rev-parse", "refs/remotes/origin/test"),
        "porcelain": git(repo, "status", "--porcelain=v1", "--untracked-files=all"),
        "farm_local_sha256": {name: sha256(repo / name) for name in sorted(FARM_OUTPUTS)
                              if (repo / name).is_file()},
    }


def preflight(repo, source_commit):
    require(re.fullmatch(r"[0-9a-f]{40}", source_commit) is not None,
            "source_commit_requires_full_sha")
    state = snapshot(repo)
    require(state["branch"] == "test", "wrong_branch")
    require(state["head"] == source_commit, "wrong_head")
    require(state["origin_test"] == source_commit, "source_not_observed_pushed")
    require(source_commit != BASE_HEAD, "owner_source_not_committed")
    git(repo, "merge-base", "--is-ancestor", BASE_HEAD, source_commit)
    for line in state["porcelain"].splitlines():
        path = line[3:]
        require(path in FARM_OUTPUTS or path.startswith("OUTPUT/") or
                (line[:2] == "??" and re.fullmatch(r"kaonlt_review(?:\([^/]+\))?\.diff", path)),
                "dirty_gate_source:" + line)
    git(repo, "diff", "--check", "HEAD", "--", *GATE_PATHS,
        *(":(exclude)" + name for name in sorted(FARM_OUTPUTS)))
    return state


def verify_preservation(repo, before):
    after = snapshot(repo)
    for key in before:
        require(after[key] == before[key], "ordinary_checkout_changed:" + key)
    return {"passed": True, "snapshot": after}


def resolved_profile(repo, source_commit):
    profile = collector.load_validation_profile(repo / PROFILE)
    validate_settings(profile["settings"])
    require(profile["validation_profile"] == PROFILE_ID and
            profile["collection_mode"] == "generic_artifacts", "profile_mode_invalid")
    require(profile["source_identity"] == {
        "required_analysis_commit": BASE_HEAD, "allowed_committed_files": [],
        "allowed_non_analysis_path_prefixes": ["docs/memory/"]}, "profile_source_identity_invalid")
    profile["source_identity"]["required_analysis_commit"] = source_commit
    return profile


def cleanup_path(repo, parent, worktree, leaf):
    parent, worktree = Path(parent), Path(worktree)
    root = Path(repo).resolve(strict=True)
    require(leaf in {"analysis", "source"} and parent.is_absolute() and
            all(not p.is_symlink() for p in (parent, *parent.parents)) and
            not worktree.is_symlink() and parent.is_dir() and parent == parent.resolve(strict=True) and
            parent.parent == root.parent and parent != root and
            worktree == parent / leaf,
            "worktree_cleanup_path_invalid")
    info = parent.lstat()
    require(stat.S_ISDIR(info.st_mode) and info.st_uid == os.geteuid() and
            stat.S_IMODE(info.st_mode) in (0o700, 0o2700) and
            info.st_dev == root.stat().st_dev, "worktree_parent_owner_or_mode")
    if os.path.lexists(worktree):
        info = worktree.lstat()
        require(worktree.resolve(strict=True) == worktree and stat.S_ISDIR(info.st_mode) and
                info.st_uid == os.geteuid() and info.st_dev == parent.stat().st_dev,
                "worktree_cleanup_path_invalid")


def directory_identity(path):
    info = path.lstat()
    return (info.st_dev, info.st_ino, info.st_uid, info.st_mode)


@contextmanager
def scoped_environment(values, *, remove=()):
    previous = {key: os.environ.get(key) for key in (*values, *remove)}
    try:
        for key in remove:
            os.environ.pop(key, None)
        os.environ.update(values)
        yield
    finally:
        for key, value in previous.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def verify_volatile(invocation):
    root = invocation["volatile"]
    require(root.is_dir() and root.resolve(strict=True) == root and
            directory_identity(root) == invocation["volatile_identity"],
            "production_approved_volatile_root_changed")
    return root


@contextmanager
def packet_workspace(repo, source_commit, invocation):
    root = verify_volatile(invocation)
    configured = Path(path_fields(repo, repo)["VOLATILEPATH"])
    require(configured.is_absolute() and configured.resolve(strict=True) == root,
            "production_approved_volatile_root_changed")
    require(shutil.rmtree.avoids_symlink_attacks, "worktree_cleanup_not_symlink_safe")
    verify_volatile(invocation)
    workspace = Path(tempfile.mkdtemp(prefix="kaonlt-canonical-five-", dir=root))
    created = directory_identity(workspace)
    local, scratch = workspace / "git", workspace / "scratch"
    children = {}

    def verify_workspace():
        verify_volatile(invocation)
        require(workspace.resolve(strict=True) == workspace and
                directory_identity(workspace) == created and created[0] == root.stat().st_dev and
                created[2] == os.geteuid() and stat.S_IMODE(created[3]) in (0o700, 0o2700),
                "packet_workspace_identity_changed")
        for path, identity in children.items():
            require(path.resolve(strict=True) == path and directory_identity(path) == identity,
                    "packet_workspace_child_identity_changed")

    def cleanup():
        verify_workspace()
        # A retained worktree parent means its own removal guard failed.
        require(set(workspace.iterdir()) == set(children), "packet_workspace_unvalidated_child_retained")
        shutil.rmtree(workspace)
        require(not os.path.lexists(workspace), "packet_workspace_cleanup_incomplete")

    with preserve_failure_during_cleanup(cleanup, keep_first_cleanup=True):
        verify_workspace()
        for path in (local, scratch):
            path.mkdir(mode=0o700)
            children[path] = directory_identity(path)
        controls = {name: str(scratch) for name in (
            "TMPDIR", "TEMP", "TMP", "XDG_CACHE_HOME", "MPLCONFIGDIR", "PYTHONPYCACHEPREFIX")}
        controls["PYTHONDONTWRITEBYTECODE"] = "1"
        old_tempdir = tempfile.tempdir
        with scoped_environment(controls):
            tempfile.tempdir = str(scratch)
            try:
                # Copy objects via upload-pack, without sharing writable Git
                # administration, hardlinks, or relying on an alternate store.
                git(workspace, "clone", "--no-local", "--no-checkout", "--quiet",
                    "--", str(repo), str(local))
                require(git(local, "rev-parse", "HEAD") == source_commit, "packet_workspace_head_changed")
                require(git(local, "rev-parse", "--is-shallow-repository") == "false",
                        "packet_workspace_incomplete_ancestry")
                git(local, "merge-base", "--is-ancestor", BASE_HEAD, source_commit)
                verify_workspace()
                yield local, scratch, verify_workspace
            finally:
                tempfile.tempdir = old_tempdir


@contextmanager
def packet_collector_profile(workspace, guard, profile):
    """Publish the collector's profile in a separate, short-lived directory."""
    guard()
    directory = Path(tempfile.mkdtemp(prefix="collector-profile-", dir=workspace))
    created = directory_identity(directory)
    effective = directory / "profile.json"
    payload = json.dumps(profile).encode("utf-8")
    file_identity = None

    def verify_directory():
        guard()
        require(directory.resolve(strict=True) == directory and directory_identity(directory) == created
                and created[0] == workspace.stat().st_dev and created[2] == os.geteuid()
                and stat.S_IMODE(created[3]) in (0o700, 0o2700),
                "collector_profile_directory_changed")

    with ExitStack() as descriptors:
        verify_directory()
        parent = os.open(directory, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        descriptors.callback(os.close, parent)

        def verify_file():
            verify_directory()
            info = os.stat(effective.name, dir_fd=parent, follow_symlinks=False)
            require((info.st_dev, info.st_ino) == file_identity and stat.S_ISREG(info.st_mode)
                    and info.st_uid == os.geteuid() and stat.S_IMODE(info.st_mode) == 0o600
                    and info.st_nlink == 1, "collector_profile_file_changed")

        def verify_profile():
            verify_file()
            with os.fdopen(os.dup(descriptor), "rb") as stream:
                stream.seek(0)
                require(stream.read(len(payload) + 1) == payload, "collector_profile_content_changed")
            verify_file()

        def cleanup():
            verify_directory()
            if file_identity is not None:
                verify_file()
                os.unlink(effective.name, dir_fd=parent)
            verify_directory()
            directory.rmdir()

        opened = os.fstat(parent)
        require((opened.st_dev, opened.st_ino, opened.st_uid, opened.st_mode) == created,
                "collector_profile_directory_changed")
        with preserve_failure_during_cleanup(cleanup, keep_first_cleanup=True):
            flags = os.O_RDWR | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW
            descriptor = os.open(effective.name, flags, 0o600, dir_fd=parent)
            with os.fdopen(descriptor, "wb", closefd=False) as stream:
                descriptors.callback(os.close, descriptor)
                info = os.fstat(stream.fileno())
                file_identity = (info.st_dev, info.st_ino)
                verify_file()
                stream.write(payload)
            verify_profile()
            yield effective, verify_profile
            verify_profile()


@contextmanager
def owned_worktree(repo, source_commit, leaf, *, guard=None):
    require(leaf in {"analysis", "source"}, "worktree_role_invalid")
    require(shutil.rmtree.avoids_symlink_attacks, "worktree_cleanup_not_symlink_safe")
    if guard is not None:
        guard()
    root = Path(repo).resolve(strict=True)
    identity = directory_identity
    root_identity = identity(root)
    # Explicit lifetime: no TemporaryDirectory fallback may delete a replacement
    # after a guard has refused cleanup of the original identity.
    parent = Path(tempfile.mkdtemp(prefix="kaonlt-e8-4-canonical-five-" + leaf + "-", dir=root.parent))
    worktree = parent / leaf
    created = parent_identity = worktree_identity = None

    def cleanup():
        if guard is not None:
            guard()
        require(identity(root) == root_identity, "worktree_repository_identity_changed")
        cleanup_path(repo, parent, worktree, leaf)
        require(created is not None and identity(parent) == created,
                "worktree_parent_identity_changed")
        if parent_identity is None or worktree_identity is None:
            # An add/first-check failure has no validated worktree to recurse into.
            require(not os.path.lexists(worktree), "worktree_unvalidated_retained:" + str(parent))
            parent.rmdir()  # Empty, newly owned parent only; nonempty stays put.
        else:
            require(identity(worktree) == worktree_identity, "worktree_identity_changed")
            git(repo, "worktree", "remove", "--force", str(worktree))
            require(not os.path.lexists(worktree), "worktree_cleanup_incomplete")
            if guard is not None:
                guard()
            cleanup_path(repo, parent, worktree, leaf)
            require(identity(parent) == parent_identity, "worktree_parent_identity_changed")
            require(shutil.rmtree.avoids_symlink_attacks, "worktree_cleanup_not_symlink_safe")
            shutil.rmtree(parent)
        require(not os.path.lexists(parent), "worktree_parent_cleanup_incomplete")

    with preserve_failure_during_cleanup(cleanup):
        created = identity(parent)
        cleanup_path(repo, parent, worktree, leaf)
        parent_identity = created
        require(identity(parent) == parent_identity, "worktree_parent_identity_changed")
        git(repo, "worktree", "add", "--detach", str(worktree), source_commit)
        cleanup_path(repo, parent, worktree, leaf)
        worktree_identity = identity(worktree)
        require(git(worktree, "rev-parse", "HEAD") == source_commit, "worktree_head_mismatch")
        require(git(worktree, "branch", "--show-current") == "", "worktree_not_detached")
        require(git(worktree, "status", "--porcelain=v1", "--untracked-files=all") == "", "worktree_dirty")
        yield worktree


def collector_source_preflight(repo, source_commit, profile, **workspace_options):
    with owned_worktree(repo, source_commit, "source", **workspace_options) as worktree:
        with collection_module(worktree) as module, redirect_stdout(sys.stderr):
            require(resolved_profile(worktree, source_commit) == profile, "collector_profile_mismatch")
            _, checks = module.collect_source_checks(worktree,
                required_analysis_commit=source_commit, allowed_committed_files=[])
            for check in checks:
                require(check["returncode"] == 0, "collector_source_check_failed:" +
                        check["name"] + ":" + check["stderr"])
            ancestor, _, unexpected = module._committed_identity(checks, [], ["docs/memory/"])
            require(ancestor and not unexpected, "collector_source_identity_invalid")
    return checks


def python_json(cwd, code, arguments=(), env=None):
    result = subprocess.run(["python3", "-B", "-c", code, *arguments], cwd=cwd,
                            env=env, capture_output=True, text=True)
    require(result.returncode == 0, "ltsep_python_probe_failed:" + result.stderr)
    return json.loads(result.stdout)


def import_identity(cwd, env=None):
    return python_json(cwd, 'import json,ltsep,ltsep.pathing; '
        'print(json.dumps({"package_file":ltsep.__file__,"pathing_file":ltsep.pathing.__file__}))', env=env)


def path_fields(tree, caller, env=None):
    result = subprocess.run(["python3", "-B", str(tree / "farm_env/print_ltsep_path_fields.py"),
                             str(caller)], cwd=tree, env=env, capture_output=True, text=True)
    require(result.returncode == 0, "ltsep_probe_failed:" + str(caller) + ":" + result.stderr)
    fields = result.stdout.strip().split(",")
    require(len(fields) == len(PATH_FIELDS), "ltsep_probe_fields_invalid")
    return dict(zip(PATH_FIELDS, fields))


def analysis_environment(overlay_parent, ambient=None):
    env = dict(os.environ if ambient is None else ambient)
    for key in ("LT_ANALYSIS_DEBUG_LEFT_LOW", "LT_ANALYSIS_CANONICAL_PREPASS_CAPTURE",
                "LT_ANALYSIS_ALLOW_UNPAIRED_CANONICAL_BINNING"):
        env.pop(key, None)
    previous = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = str(overlay_parent) + (os.pathsep + previous if previous else "")
    return env


def read_path_config(raw):
    """Parse ltsep's plain KEY=value .path format without changing its bytes."""
    values = {}
    for line in raw.decode("utf-8").splitlines():
        if not line.strip():
            continue
        key, separator, value = line.partition("=")
        require(separator and key.strip() and key.strip() not in values, "ltsep_config_invalid")
        values[key.strip()] = value.strip()
    return values


def prepare_runtime_overlay(repo, worktree, *, workspace_repo=None):
    identity = import_identity(repo)
    package_file = Path(identity["package_file"]).resolve()
    package = package_file.parent
    pathing = Path(identity["pathing_file"]).resolve()
    require(package_file.name == "__init__.py" and pathing.is_relative_to(package),
            "ltsep_package_layout_invalid")
    baseline = path_fields(repo, repo)
    require(baseline["LTANAPATH"] and Path(baseline["LTANAPATH"]).is_absolute() and
            Path(baseline["LTANAPATH"]).resolve() == repo.resolve(), "baseline_ltanapath_not_ordinary_repo")
    parent = worktree.parent.resolve()
    cleanup_path(workspace_repo if workspace_repo is not None else repo, parent, worktree, "analysis")
    overlay = parent / "runtime-python"
    require(not overlay.exists(), "ltsep_overlay_already_exists")
    overlay.mkdir()
    copied = overlay / "ltsep"
    shutil.copytree(package, copied, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    configs = []
    for file in sorted((copied / "PATH_TO_DIR").glob("*.path")):
        values = read_path_config(file.read_bytes())
        if "LTANAPATH" not in values:
            continue
        # Use the installed package's own raw SetPath lookup to account for
        # Root's derived OUTPATH/CUTPATH, without guessing those transformations.
        observed = python_json(repo,
            'import json,sys; from ltsep.pathing import SetPath; '
            'p=SetPath(sys.argv[1]); '
            'print(json.dumps({k:p.getPath(k) for k in json.loads(sys.argv[2])}))',
            (str(repo), json.dumps(list(values))))
        expanded = {key: value.replace("${USER}", baseline["USER"]) for key, value in values.items()}
        if expanded == observed:
            configs.append(file)
    require(len(configs) == 1, "ltsep_matching_config_not_unique")
    selected = configs[0]
    original_config = package / selected.relative_to(copied)
    original_bytes = selected.read_bytes()
    require(original_config.read_bytes() == original_bytes, "ltsep_copy_identity_mismatch")
    # Replace the value span only; keep all other fields, whitespace and line
    # endings byte-for-byte. Never patch installed files or Python code.
    matches = list(re.finditer(rb"(?m)^(LTANAPATH[ \t]*=[ \t]*)([^\r\n]*?)([ \t]*)(\r?$)", original_bytes))
    require(len(matches) == 1, "ltsep_ltanapath_assignment_not_unique")
    match = matches[0]
    target = str(worktree)
    if workspace_repo is not None:
        # SetPath matches the canonical caller prefix against raw .path text
        # before expanding ${USER}. VOLATILEPATH can be a different alias.
        target = target.replace("/" + baseline["USER"] + "/", "/${USER}/", 1)
    patched = original_bytes[:match.start(2)] + target.encode("utf-8") + original_bytes[match.end(2):]
    selected.write_bytes(patched)
    protected = {str(file): sha256(file) for file in (package_file, pathing, original_config)}
    env = analysis_environment(overlay)
    imported = import_identity(worktree, env)
    require(Path(imported["package_file"]).resolve() == (copied / "__init__.py").resolve() and
            Path(imported["pathing_file"]).resolve().is_relative_to(copied.resolve()),
            "ltsep_overlay_import_identity_invalid")
    record = {"original_package_identity": identity, "baseline_paths": baseline,
        "overlay_parent": str(overlay), "selected_copied_config": str(selected),
        "original_config_path": str(original_config), "original_copied_file_sha256": hashlib.sha256(original_bytes).hexdigest(),
        "patched_copied_file_sha256": sha256(selected), "original_source_sha256": protected,
        "child_import_identity": imported, "import_isolation_passed": True}
    verify_ltsep_preservation(record)
    return env, record


def verify_ltsep_preservation(record):
    for name, digest in record["original_source_sha256"].items():
        require(Path(name).is_file() and sha256(name) == digest, "installed_ltsep_changed:" + name)
    return {"passed": True, "original_source_sha256": record["original_source_sha256"]}


def probe_paths(worktree, env=None, baseline=None):
    probes = []
    for caller in (worktree, worktree / "src/setup/set_sig_fortran.py",
                   worktree / "set_SymLinks.sh"):
        paths = path_fields(worktree, caller, env)
        require(paths["LTANAPATH"] and Path(paths["LTANAPATH"]).is_absolute() and
                Path(paths["LTANAPATH"]).resolve() == worktree.resolve(),
                "ltanapath_not_isolated:" + str(caller))
        require(all(paths[key] for key in ("SIMCPATH", "VOLATILEPATH", "ANATYPE")),
                "ltsep_external_paths_missing")
        probes.append({"caller": str(caller), "paths": paths, "isolation_passed": True})
    require(all(item["paths"] == probes[0]["paths"] for item in probes), "ltsep_probe_paths_disagree")
    if baseline is not None:
        stable = set(PATH_FIELDS) - {"LTANAPATH", "OUTPATH"}
        require(all(item["paths"][key] == baseline[key] for item in probes for key in stable),
                "ltsep_stable_fields_changed")
        expected_out = worktree / "OUTPUT/Analysis" / (baseline["ANATYPE"] + "LT")
        require(all(Path(item["paths"]["OUTPATH"]).is_absolute() and
                    Path(item["paths"]["OUTPATH"]).resolve() == expected_out.resolve()
                    for item in probes), "ltsep_plot_ltsep_outpath_invalid")
    return probes


def external_symlink_preflight(worktree, paths):
    """Read external links only; never invoke the mutation-bearing setup script."""
    simc = Path(paths["SIMCPATH"])
    require(simc.is_absolute() and simc.is_dir(), "simc_path_invalid")
    records = []
    for leaf in ("OUTPUTS", "input", "worksim"):
        link = simc / leaf
        require(link.is_symlink() and link.exists(), "external_simc_link_missing_or_broken:" + leaf)
        records.append({"path": str(link), "literal_target": os.readlink(link),
                        "resolved_target": str(link.resolve()), "mutation_required": False})
    # Source the exact tracked Bash configuration, as set_SymLinks does. The
    # current configuration contains assignments only; do not invent path values.
    result = subprocess.run(["bash", "-c",
        'source "$1" || exit; printf "%s" "${BACKGROUND_SIMC_PATH:-}"',
        "kaonlt-background-path", str(worktree / "background_samples/background_samples.conf")],
        cwd=worktree, env={**os.environ, "USER": paths["USER"]}, capture_output=True, text=True)
    require(result.returncode == 0, "background_config_resolution_failed:" + result.stderr)
    configured = result.stdout
    background = Path(configured) if configured else None
    if background is not None:
        require(background.is_absolute(), "background_simc_path_not_absolute")
        if background.is_dir():
            link = background / "worksim"
            expected = paths["VOLATILEPATH"] + "/worksim/"
            require(link.is_symlink() and link.exists() and os.readlink(link) == expected,
                    "background_simc_worksim_would_mutate")
            records.append({"path": str(link), "literal_target": os.readlink(link),
                            "resolved_target": str(link.resolve()), "mutation_required": False})
    return {"passed": True, "background_simc_path": configured, "links": records}


def launcher_skim_directory(value, anatype):
    """Match run_Prod_Analysis.sh's normalize_ltsep_dir, including replacement order."""
    leaf = anatype + "LT"
    if value.endswith("/" + leaf):
        return value
    if "/Analysis/None" in value:
        return value.replace("Analysis/None", "Analysis/" + leaf, 1)
    if "None" in value:
        return value.replace("None", "Analysis/" + leaf, 1)
    if value.endswith("/Analysis"):
        return value + "/" + leaf
    return value + "/Analysis/" + leaf


def packet_launcher_destinations(invocation, worktree, guard, outdir, profile, paths, env, previous=None):
    """Observe the fixed launcher's setup paths and identified file writes without
    running setup. The observations are private and compared before starting it.
    """
    guard()
    volatile = verify_volatile(invocation)
    workspace = worktree.parent.parent
    repo = invocation["repo"]
    observed = {}

    def check(condition, role, reason):
        require(condition, f"launcher_destination_invalid:{role}:{reason}")

    def overlap(left, right):
        return left.is_relative_to(right) or right.is_relative_to(left)

    def inspect(path, role, *, directory=True, existing=False, leaf_alias=True, read_only=False):
        """Resolve existing prefixes strictly, and keep missing suffixes lexical."""
        path = Path(path)
        check(path.is_absolute() and ".." not in path.parts, role, "absolute_clean_path_required")
        current = Path(path.anchor)
        chain = []
        for index, part in enumerate(path.parts[1:], 1):
            current /= part
            last = index == len(path.parts) - 1
            try:
                entry = current.lstat()
            except FileNotFoundError:
                check(not existing, role, "missing")
                chain.extend(path.parts[index:])
                current = current.joinpath(*path.parts[index + 1:])
                break
            except OSError:
                raise ValueError(f"launcher_destination_invalid:{role}:unobservable") from None
            literal = None
            try:
                if stat.S_ISLNK(entry.st_mode):
                    check(not last or leaf_alias, role, "symlink_leaf")
                    literal = os.readlink(current)
                    current = current.resolve(strict=True)
                target = current.stat()
            except (OSError, RuntimeError):
                raise ValueError(f"launcher_destination_invalid:{role}:unresolvable") from None
            if directory or not last:
                check(stat.S_ISDIR(target.st_mode), role, "not_directory")
            else:
                check(stat.S_ISREG(target.st_mode), role, "not_regular")
                if not read_only:
                    check(target.st_nlink == 1, role, "hardlink_leaf")
            chain.append((entry.st_dev, entry.st_ino, literal, target.st_dev, target.st_ino))
        observed.setdefault(role, []).append((path, current, tuple(chain)))
        return current

    def external_dir(path, role, *, existing=False):
        target = inspect(path, role, existing=existing)
        check(target != volatile and target.is_relative_to(volatile)
              and not overlap(target, workspace) and not overlap(target, repo), role, "outside_role_root")
        return target

    check(worktree.is_relative_to(volatile) and worktree.resolve(strict=True) == worktree
          and worktree.name == "analysis", "worktree", "identity")
    inspect(worktree, "worktree", existing=True)
    # Both shell callers consume the same CSV from the worktree root. Their
    # unquoted echo would reinterpret whitespace, glob patterns and escapes.
    for field in PATH_FIELDS:
        value = paths.get(field)
        check(isinstance(value, str) and not re.search(r"[\s,\\*?\[\]\x00-\x1f]", value),
              "shell_fields", "ambiguous_" + field.lower())
    check(paths["ANATYPE"] == "Kaon" and inspect(paths["LTANAPATH"], "worktree", existing=True) == worktree,
          "shell_fields", "canonical_launcher_mapping")
    check(inspect(paths["VOLATILEPATH"], "volatile", existing=True) == volatile,
          "volatile", "identity")
    check(not any(env.get(key) == "true" for key in ("a_flag", "c_flag", "d_flag", "i_flag", "p_flag"))
          and not env.get("LT_ANALYSIS_PION_HIGH_EPSILON_COMPARISON"),
          "shell_fields", "launcher_mode_override")
    check(not env.get("BASH_ENV") and not any(key.startswith("BASH_FUNC_") for key in env),
          "shell_fields", "shell_override")

    volatile_path = Path(paths["VOLATILEPATH"])
    output = external_dir(volatile_path / "OUTPUT", "output_directory", existing=True)
    analysis = external_dir(volatile_path / "OUTPUT/Analysis/KaonLT", "artifact_directory", existing=True)
    check(analysis == outdir and analysis.is_relative_to(output) and analysis != output,
          "artifact_directory", "approved_destination_mismatch")
    log = external_dir(volatile_path / "log", "log_directory")
    check(not overlap(log, output), "log_directory", "output_overlap")
    background_output = external_dir(volatile_path / "OUTPUT/Analysis/KaonLT/background_samples",
                                     "background_output")
    check(background_output == analysis / "background_samples",
          "background_output", "artifact_subdirectory_mismatch")
    input_path = Path(paths["SKIMPATH"])
    check(input_path.is_absolute(), "skim_directory", "absolute_clean_path_required")
    skim = inspect(launcher_skim_directory(paths["SKIMPATH"], paths["ANATYPE"]), "skim_directory")
    if not skim.is_dir():
        external_dir(skim, "skim_creation")
    check(not any(overlap(skim, target) for target in (analysis, log, workspace)),
          "skim_directory", "write_or_protected_overlap")
    joint_d = env.get("LT_ANALYSIS_ESTIMATOR") == "joint_d"
    # The frozen merger maps its input root to cache if applicable and can
    # unlink corrupt kaon or pion skims. Neither a path under volatile nor a
    # packet input digest grants deletion authority over that population.
    check(not (joint_d and env.get("LT_JOINT_D_ISOLATED_MERGE") == "1"),
          "skim_merge", "input_deletion_authority_unbound")

    pre_setup = inspect(paths["OUTPATH"], "outpath_before_setup")
    worktree_out = worktree / "OUTPUT"
    relative = Path("Analysis/KaonLT")
    check(pre_setup in (worktree_out / relative, analysis), "outpath_before_setup", "outside_role_root")
    # The initial mkdir may create OUTPUT in the worktree. git clean removes
    # that untracked tree and setup installs OUTPUT, log and src/data links.
    links = ((worktree_out, output, "worktree_output"),
             (worktree / "log", log, "worktree_log"),
             (worktree / "src/data", analysis, "worktree_data"),
             (worktree / "background_samples/OUTPUTS", background_output, "worktree_background_output"))
    for link, expected, role in links:
        parent = inspect(link.parent, role, existing=True)
        check(parent == link.parent, role, "worktree_parent_alias")
        if os.path.lexists(link):
            check(link.is_symlink() and inspect(link, role, existing=True) == expected,
                  role, "worktree_link_conflict")
    projected = analysis if pre_setup == worktree_out / relative else pre_setup
    check(projected == analysis, "outpath_after_setup", "approved_destination_mismatch")
    # The charge caller is no-mode and derives its writable table location
    # from LTANAPATH. The other consumers independently resolve Plot_LTSep.
    caller_env = {**env, "USER": paths["USER"]} if "USER" in env else env
    for caller, role, mode in (
        ("src/main.py", "main_analysis", "Plot_LTSep"),
        ("src/setup/findEffectiveCharge.py", "effective_charge", ""),
        ("src/setup/set_sig_fortran.py", "fortran_model", "Plot_LTSep"),
        ("src/models/lt_2D_fit.py", "cross_section_fit", "Plot_LTSep"),
        ("src/plotting/plot_xsects.py", "cross_section_plot", "Plot_LTSep"),
        ("src/check_ratios.py", "ratio_check", "Plot_LTSep"),
    ):
        try:
            caller_path = worktree / caller
            mapped = python_json(caller_path.parent,
                'import json,sys; sys.path.append(sys.argv[1]); '
                'from farm_env.ltsep_paths import create_ltsep_root; '
                'p=create_ltsep_root(sys.argv[2], *filter(None, sys.argv[3:])); '
                'print(json.dumps({k:str(getattr(p,k,"")) for k in '
                '("LTANAPATH","ANATYPE","OUTPATH")}))',
                (str(worktree), str(caller_path), mode), env=caller_env)
        except (OSError, ValueError, RuntimeError):
            raise ValueError(f"launcher_destination_invalid:{role}:resolver_unavailable") from None
        check(mapped["ANATYPE"] == "Kaon" and
              inspect(mapped["LTANAPATH"], role, existing=True) == worktree, role, "resolver_worktree_mismatch")
        if mode:
            destination = inspect(mapped["OUTPATH"], role)
            check(destination in (worktree_out / relative, analysis), role, "resolver_output_mismatch")
        if role == "main_analysis":
            # The producer replaces substrings on the entire pathname, so a
            # matching resolved OUTPATH alone cannot model these write routes.
            actual = invocation.get("child_producer_outpath", mapped["OUTPATH"])
            check(actual == mapped["OUTPATH"], role, "producer_output_spelling_mismatch")
            check(".root" not in actual, "simc_model", "hist_extension_rewrites_parent")
            check("kaon_" not in actual, "analysis_file", "plot_name_rewrites_parent")

    simc = inspect(paths["SIMCPATH"], "main_simc", existing=True)
    check(not overlap(simc, workspace), "main_simc", "workspace_overlap")
    linked = []
    def simc_link(base, name, role, expected=None, literal=None):
        path = base / name
        check(path.is_symlink(), role, "external_link_repair")
        target = inspect(path, role, existing=True)
        raw = observed[role][-1][2][-1][2]
        check(literal is None or raw.rstrip("\n") == literal, role, "external_link_repair")
        check(expected is None or target == expected, role, "resolved_target_mismatch")
        linked.append({"path": str(path), "literal_target": raw, "resolved_target": str(target),
                       "mutation_required": False})
        return target

    worksim = external_dir(volatile_path / "worksim", "worksim_directory", existing=True)
    check(not any(overlap(worksim, p) for p in (output, log, skim)), "worksim_directory", "role_overlap")
    simc_link(simc, "OUTPUTS", "main_simc_outputs", expected=analysis)
    main_input = simc_link(simc, "input", "main_simc_input")
    check(not any(overlap(main_input, p) for p in (analysis, log, worksim, workspace)),
          "main_simc_input", "write_or_protected_overlap")
    simc_link(simc, "worksim", "main_simc_worksim", expected=worksim)

    config = worktree / "background_samples/background_samples.conf"
    # This tracked file is sourced after USER is assigned from the shell fields.
    # Use only the observed assignment bytes, even if the file entry changes
    # between inspection and this probe. Reject unsupported executable syntax.
    try:
        check(inspect(config, "background_config", directory=False, existing=True, leaf_alias=False) == config,
              "background_config", "worktree_parent_alias")
        raw = config.read_bytes()
        setting = rb'(?:BACKGROUND_SIMC_PATH|BACKGROUND_REACTION|RUN_(?:NEUTRON|DELTA|SIDIS|SIGMA0)|KSIGMA0_(?:ARCHIVE|BASE|SOURCE))'
        assignment = setting + rb'=(?:[A-Za-z0-9_./-]*|"(?:[A-Za-z0-9_./-]|\$\{USER\})*")'
        check(all(not line.strip() or line.lstrip().startswith(b"#") or re.fullmatch(assignment, line)
                  for line in raw.splitlines(keepends=False)),
              "background_config", "unsupported_syntax")
        observed["background_config"].append(hashlib.sha256(raw).hexdigest())
        shell_env = {**env, "KAONLT_SETUP_USER": paths["USER"]}
        result = subprocess.run(["bash", "-c",
            'USER="$KAONLT_SETUP_USER"; source /dev/stdin || exit; printf "%s" "${BACKGROUND_SIMC_PATH:-}"'],
            cwd=worktree, input=raw, env=shell_env, capture_output=True)
    except OSError:
        raise ValueError("launcher_destination_invalid:background_config:unobservable") from None
    check(result.returncode == 0 and not result.stderr, "background_config", "resolution_failed")
    background = os.fsdecode(result.stdout)
    for link, configured, role in ((worktree / "simc_gfortran", paths["SIMCPATH"], "worktree_simc"),
                                   (config.parent / "simc_gfortran", background, "worktree_background_simc")):
        if os.path.lexists(link):
            check(bool(configured) and link.is_symlink()
                  and inspect(link, role, existing=True) == inspect(configured, role, existing=True),
                  role, "worktree_link_conflict")
    if background:
        verify_background = inspect(background, "background_simc", existing=True)
        check(not overlap(verify_background, workspace), "background_simc", "workspace_overlap")
        simc_link(verify_background, "worksim", "background_simc_worksim",
                  expected=worksim, literal=paths["VOLATILEPATH"] + "/worksim/")

    protected = invocation.get("launcher_scope", {}).get("protected", ())
    try:
        protected_paths = {path.resolve(strict=True) for _, path in protected}
    except (OSError, RuntimeError):
        raise ValueError("launcher_destination_invalid:evidence:unobservable") from None
    protected_paths.update(invocation.get("launcher_scope", {}).get("evidence", ()))

    # Both SIMC preparation branches in main.py copy these archived inputs
    # to the same fixed model names. The iteration-zero ROOT update follows
    # the copy. Track archive targets too, including inverse symlink aliases.
    model_names = []
    for setting in CANONICAL_SETTINGS:
        phi, epsilon = setting["phi"], setting["epsilon"]
        for species in (("kaon", "pion") if joint_d else ("kaon",)):
            for kind in ("Data", "Dummy"):
                combined = analysis / f"{phi}_{species}_Analysed_{kind}_{KINEMATIC}_{epsilon}.root"
                protected_paths.add(inspect(combined, "combined_input", directory=False, read_only=True))
        for extension in ("root", "hist"):
            archive = analysis / f"Prod_Coin_{KINEMATIC}{phi.lower()}_{epsilon}.{extension}"
            protected_paths.add(inspect(archive, "simc_archive", directory=False, read_only=True))
            model_names.append(f"{phi}_kaon_Simc_{KINEMATIC}_{epsilon}.{extension}")

    def analysis_write(name, role):
        target = inspect(analysis / name, role, directory=False, leaf_alias=False)
        check(target == analysis / name, role, "artifact_parent_alias")
        check(target not in protected_paths, role, "protected_file")

    for name in model_names:
        analysis_write(name, "simc_model")
    names = set(artifact_names(profile)) - set(CANDIDATES) - {SUMMARY}
    names.update({"KaonLT_Q4p4W2p74.csv", "kaon_lt_fit_Q4p4W2p74.pdf", "kaon_xsects_Q4p4W2p74.pdf"})
    names.update(f"kaon_{KINEMATIC}_{kind}_no_empirical_residual.{extension}"
                 for kind, extension in (("0th_iteration_input_bundle", "json"), ("frozen_manifest", "json"),
                                         ("epsilon_empirical_compare", "json"), ("epsilon_empirical_compare", "csv"),
                                         ("final_analysis_summary", "json"), ("final_analysis_summary", "csv"),
                                         ("final_analysis_summary", "md")))
    for epsilon in ("lowe", "highe"):
        settings = [s["phi"] for s in CANONICAL_SETTINGS if s["epsilon"] == epsilon]
        names.add(f"table_kaon_Q4p4W2p74_{epsilon}.csv")
        prefix = f"kaon_FullAnalysis_Q4p4W2p74_{epsilon}"
        names.update(prefix + suffix for suffix in (".root", ".txt", ".json", ".pdf",
                     "_bg_opt_low.json", "_bg_opt_high.json", "_bg_opt_low.csv", "_bg_opt_high.csv",
                     "_bg_opt_low.pdf", "_bg_opt_high.pdf", "_canonical_t_prepass_low.json",
                     "_canonical_t_prepass_high.json"))
        if joint_d:
            names.add(f"joint_d_support_{KINEMATIC}_{epsilon[:-1]}_iter0.json")
            names.update(f"joint_d_{phi}_{KINEMATIC}_{epsilon[:-1]}_FullAnalysis_{KINEMATIC}_{epsilon}.npz"
                         for phi in settings)
        else:
            names.add(f"kaon_xsect_support_{KINEMATIC}_{epsilon}.npz")
        for phi in settings:
            names.add(f"{phi}_kaon_diamond_{KINEMATIC}.pdf")
            names.update(f"{phi}_kaon_{plot}_{KINEMATIC}_{epsilon}.pdf"
                         for plot in ("rand_sub", "simc", "averages_data", "yield_data", "yield_simc"))
        names.add(f"kaon_binned_FullAnalysis_{KINEMATIC}_{epsilon}.pdf")
    for name in sorted(names):
        analysis_write(name, "analysis_file")
    for leaf in ("cache_transfer", "cache_transfer/kaon", "cache_transfer/kaon/Q4p4W2p74"):
        target = inspect(analysis / leaf, "analysis_cache")
        check(target == analysis / leaf and not any(overlap(target, p) for p in protected_paths),
              "analysis_cache", "protected_or_aliased_directory")
    for leaf in ("src/kaon/kindata", "src/kaon/yields", "src/kaon/averages", "src/kaon/xsects"):
        check(inspect(worktree / leaf, "worktree_file") == worktree / leaf,
              "worktree_file", "worktree_parent_alias")
    worktree_files = [
        "src/models/xmodel_kaon_pl.f", "src/models/xmodel_active.f",
        "src/models/param_active.py", "src/models/lt_active.py",
        "src/kaon/parameters/par.pl_Q44W274.dat", "src/kaon/functions/Q4p4W2p74.model",
        "src/kaon/beam/Eb_KLT.dat", "src/kaon/list.settings", "kaon_Q4p4W2p74_iter.dat",
        "src/kaon/averages/avek.Q44W274.dat", "src/kaon/xsects/x_sep.pl_Q44W274.dat",
        "src/kaon/xsects/unsep_Q44W274.csv", "src/calc_xsect",
    ]
    for axis in ("t", "phi"):
        interval = f"src/kaon/{axis}_bin_interval_Q44W274"
        worktree_files.extend((interval, interval + ".metadata.json"))
    for epsilon in (48, 71):
        worktree_files.extend((f"src/kaon/averages/aver.pl_Q44W274_{epsilon}.dat",
                               f"src/kaon/xsects/x_unsep.pl_Q44W274_{epsilon}.dat"))
    if joint_d:
        worktree_files.extend("src/kaon/" + name for name in (
            "joint_d_combined_ratios.npz", "joint_d_average_kinematics.json",
            "joint_d_unseparated.npz", "joint_d_separated.npz"))
        worktree_files.extend(f"src/kaon/joint_d_setting_{KINEMATIC}_{s['phi']}_{s['epsilon']}.json"
                              for s in CANONICAL_SETTINGS)
    else:
        worktree_files.extend(("src/average_kinematics", "src/average_ratios"))
    for leaf in worktree_files:
        target = inspect(worktree / leaf, "worktree_file", directory=False, leaf_alias=False)
        check(target == worktree / leaf, "worktree_file", "worktree_parent_alias")
    if previous is not None:
        for role in sorted(observed.keys() | previous.keys()):
            require(observed.get(role) == previous.get(role), "launcher_destination_changed:" + role)
    return observed, {"passed": True, "background_simc_path": background, "links": linked}


def run_analysis(worktree, log_path, env=None):
    with log_path.open("xb") as log:
        process = subprocess.Popen(COMMAND, cwd=worktree, env=env,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        for line in iter(process.stdout.readline, b""):
            log.write(line)
            log.flush()
            sys.stderr.write(line.decode("utf-8", errors="replace"))
            sys.stderr.flush()
        return process.wait()


COMPLETION_MARKERS = (b"Low Epsilon Completed!", b"High Epsilon Completed!",
                      b"Left / lowe debug analysis completed.")


def analysis_log_signature(info):
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def analysis_log_state(path):
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode), "analysis_log_not_regular")
    return analysis_log_signature(info)


def inspect_analysis_log(path, markers=()):
    """Hash the original bytes and optionally search for ASCII completion markers."""
    signature = analysis_log_state(path)
    digest, size = hashlib.sha256(), 0
    overlap = max(map(len, markers), default=1) - 1
    tail, found = b"", set()
    with path.open("rb") as stream:
        opened = analysis_log_signature(os.fstat(stream.fileno()))
        require(analysis_log_state(path) == signature
                and (os.name == "nt" or opened == signature), "analysis_log_changed")
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
            size += len(chunk)
            if overlap:
                window = tail + chunk
                found.update(marker for marker in markers if marker in window)
                tail = window[-overlap:]
        require(analysis_log_signature(os.fstat(stream.fileno())) == opened, "analysis_log_changed")
    require(analysis_log_state(path) == signature and size == signature[2], "analysis_log_changed")
    return {"sha256": digest.hexdigest(), "bytes": size}, signature, found


def verify_completion(log_path, returncode):
    require(returncode == 0, "analysis_failed")
    identity, signature, found = inspect_analysis_log(log_path, COMPLETION_MARKERS)
    low, high, debug = COMPLETION_MARKERS
    require(low in found and high in found,
            "full_analysis_completion_missing")
    require(debug not in found, "debug_analysis_not_canonical_five")
    return identity, signature


def pdf_name(phi, epsilon):
    return f"{phi}_kaon_rand_sub_{KINEMATIC}_{epsilon}_full-background-subtraction.pdf"


def verify_pages(payload, phi, epsilon):
    require({"phi": phi, "epsilon": epsilon} in CANONICAL_SETTINGS, "setting_not_canonical")
    require(payload.get("schema_version") == "full_background_subtraction_page_manifest/v1",
            "page_manifest_schema_invalid")
    expected = {"kinematic_token": KINEMATIC, "phi_setting": phi,
                "epsilon_filename_token": epsilon, "particle_type": "kaon",
                "epsilon_setting": {"lowe": "low", "highe": "high"}[epsilon]}
    setting = payload.get("setting")
    require(isinstance(setting, dict) and all(setting.get(k) == v for k, v in expected.items()),
            "page_manifest_setting_invalid")
    require(payload.get("pdf_basename") == pdf_name(phi, epsilon), "page_manifest_pdf_invalid")
    require(payload.get("renderer_failures") == [], "renderer_failures_nonempty")
    pages = payload.get("pages")
    require(isinstance(pages, list) and all(isinstance(page, dict) for page in pages),
            "page_inventory_invalid")
    ids = Counter(page.get("page_id") for page in pages)
    scopes = Counter((page.get("page_id"), page.get("scope")) for page in pages)
    require(all(ids[key] == 1 for key in accepted.NEW_PAGE_IDS), "new_page_missing_or_duplicate")
    require(all(scopes[key] == 1 for key in accepted.CRITICAL_PAGES), "critical_page_missing_or_duplicate")
    for page in pages:
        if page.get("page_id") == accepted.NEW_PAGE_IDS[-1]:
            require(page.get("scope") == "setting", "parent_closure_scope_invalid")
        elif page.get("page_id") in accepted.NEW_PAGE_IDS:
            index = int(page["page_id"][-1]) - 1
            require(page.get("scope") == "t" + str(index + 1), "new_page_scope_invalid")
            require(page.get("t_index") == index, "new_page_t_identity_invalid")
            require([child.get("phi_index") for child in page.get("represented_phi_inventory", [])]
                    == list(range(9)), "new_page_child_inventory_invalid")
    # These pages are emitted only after the unchanged producer has validated
    # live parity, nonproduction/Method-B flags and candidate parent closure.
    return len(pages)


def artifact_names(profile):
    names = set()
    for scope in ("global", "settings"):
        for entry in profile["artifacts"][scope]:
            for setting in CANONICAL_SETTINGS:
                names.add(entry["basename_template"].format(kinematic=KINEMATIC, **setting))
    return names


def verify_artifacts(outdir, profile, started_ns, before):
    records = {}
    for name in sorted(artifact_names(profile) - {SUMMARY}):
        path = outdir / name
        require(path.is_file() and path.stat().st_size > 0, "artifact_missing:" + name)
        digest = sha256(path)
        if name in CANDIDATES:
            require(digest == CANDIDATES[name], "candidate_identity_mismatch:" + name)
        else:
            require(path.stat().st_mtime_ns >= started_ns and
                    (path.stat().st_mtime_ns, path.stat().st_size, digest) != before.get(name),
                    "artifact_stale:" + name)
        if path.suffix == ".json":
            collector._strict_json_payload(path)
        records[name] = {"sha256": digest, "bytes": path.stat().st_size}
    settings = []
    for setting in CANONICAL_SETTINGS:
        phi, epsilon = setting["phi"], setting["epsilon"]
        pdf = outdir / pdf_name(phi, epsilon)
        require(pdf.read_bytes().startswith(b"%PDF-"), "procedure_pdf_invalid:" + pdf.name)
        pages = collector._strict_json_payload(pdf.with_name(pdf.stem + "-manifest.json"))
        count = verify_pages(pages, phi, epsilon)
        full = collector._strict_json_payload(outdir / f"kaon_FullAnalysis_{KINEMATIC}_{epsilon}.json")
        inp = full.get("inpDict", {})
        epsset = {"lowe": "low", "highe": "high"}[epsilon]
        require(all(inp.get(key) == value for key, value in {
            "ParticleType": "kaon", "EPSSET": epsset, "Q2": "4p4", "W": "2p74",
            "OutFilename": f"FullAnalysis_{KINEMATIC}_{epsilon}"}.items()),
            "full_analysis_identity_invalid")
        histlist = full.get("histlist")
        require(isinstance(histlist, list) and
                Counter(hist.get("phi_setting") for hist in histlist) ==
                Counter(s["phi"] for s in CANONICAL_SETTINGS if s["epsilon"] == epsilon),
                "full_analysis_setting_inventory_invalid")
        ledger = collector._strict_json_payload(outdir /
            f"kaon_FullAnalysis_{KINEMATIC}_{epsilon}_correction_ledger_no_empirical_residual.json")
        require(ledger.get("active_profile") == "no_empirical_residual" and
                ledger.get("particle_type") == "kaon" and
                ledger.get("epsset") == epsset and ledger.get("q2") == "4p4" and
                ledger.get("w") == "2p74" and
                Counter(row.get("phi_setting") for row in ledger.get("settings", [])) ==
                Counter(s["phi"] for s in CANONICAL_SETTINGS if s["epsilon"] == epsilon),
                "ledger_setting_inventory_invalid")
        csv_path = outdir / f"kaon_FullAnalysis_{KINEMATIC}_{epsilon}_correction_ledger_no_empirical_residual.csv"
        with csv_path.open(encoding="utf-8", newline="") as handle:
            totals = [row["phi_setting"] for row in csv.DictReader(handle) if row.get("row_kind") == "setting_total"]
        require(Counter(totals) == Counter(s["phi"] for s in CANONICAL_SETTINGS if s["epsilon"] == epsilon),
                "ledger_csv_setting_inventory_invalid")
        settings.append({**setting, "page_count": count, "renderer_failures": [],
                         "producer_e8_4_authority_and_parent_gates_passed": True})
    return records, settings


def verify_zip(path, source_commit, records):
    with zipfile.ZipFile(path) as archive:
        require(archive.testzip() is None, "zip_integrity_failed")
        manifest = json.loads(archive.read("manifest.json"))
        require(manifest.get("complete") is True and manifest.get("errors") == [], "bundle_incomplete")
        require(manifest.get("git_head") == source_commit and
                manifest.get("required_analysis_commit") == source_commit, "bundle_source_identity_mismatch")
        validate_settings(manifest.get("requested_settings"))
        require(manifest.get("validation_profile") == PROFILE_ID, "bundle_profile_mismatch")
        settings = manifest.get("settings", [])
        validate_settings([{key: row.get(key) for key in ("phi", "epsilon")} for row in settings])
        require(set(manifest.get("global_artifacts", {})) == {"candidate_f2", "candidate_f3", "candidate_f4", "run_summary"},
                "bundle_global_inventory_invalid")
        entries = list(manifest["global_artifacts"].values())
        for row in settings:
            require(set(row.get("artifacts", {})) == {"procedure_pdf", "page_manifest", "full_analysis",
                    "correction_ledger_json", "correction_ledger_csv"}, "bundle_setting_inventory_invalid")
            entries.extend(row["artifacts"].values())
        seen = set()
        for entry in entries:
            name = Path(entry["archive_path"]).name
            require(name in records, "bundle_artifact_inventory_invalid")
            raw = archive.read(entry["archive_path"])
            require(hashlib.sha256(raw).hexdigest() == entry["sha256"] == records[name]["sha256"]
                    and len(raw) == entry["byte_size"] == records[name]["bytes"], "bundle_artifact_hash_mismatch:" + name)
            seen.add(name)  # Epsilon-wide files intentionally occur in each phi directory.
        require(seen == set(records), "bundle_artifact_missing")


class GateStatus(accepted.GateStatus):
    def __init__(self, outdir, output, source_commit, *, execution_binding=None, packet_invocation=None):
        self.path = accepted.gate_status_path(outdir, output)
        self.packet_invocation = packet_invocation
        self.before_child = True
        self.progress_failure = None
        now = datetime.now(timezone.utc).isoformat()
        self.record = {
            "schema_version": "e8_4_fix5_canonical_five_owner_gate_status/v1",
            "source_commit": source_commit, "kinematic": KINEMATIC,
            "settings": list(CANONICAL_SETTINGS), "expected_zip_path": output.as_posix(),
            "analysis_log_path": (outdir / (output.stem + ".log")).as_posix(),
            "started_at_utc": now, "updated_at_utc": now, "status": "running",
            "stage": "preflight", "failure_reason": None,
            "analysis_started": False, "analysis_completed": False,
            "artifact_verification_completed": False, "collector_source_preflight_completed": False,
            "collection_completed": False, "zip_verification_completed": False}
        if execution_binding is not None:
            self.record["execution_binding"] = execution_binding
        self._persist(initial=True)

    def _persist(self, *, initial=False):
        try:
            validate_packet_destinations(self.packet_invocation, {self.path: "original_status"})
        except Exception as exc:
            if initial:
                raise PreChildFailure(exc, "admission") from exc
            raise
        super()._persist(initial=initial)

    def update(self, stage=None, **fields):
        try:
            super().update(stage, **fields)
        except BaseException as exc:
            if self.before_child:
                # This is the attempted stage. Only the on-disk receipt can
                # establish which checkpoint survived the write failure.
                self.progress_failure = (exc, self.record["stage"])
            raise


def boundary_exception(exc):
    """Keep an exception identity without publishing an arbitrary message or path."""
    kind = ("interruption" if not isinstance(exc, Exception) else
            "os_error" if isinstance(exc, OSError) else
            "value_error" if isinstance(exc, ValueError) else
            "runtime_error" if isinstance(exc, RuntimeError) else "exception")
    return {"kind": kind, "message_sha256": hashlib.sha256(
        str(exc).encode("utf-8", errors="surrogatepass")).hexdigest()}


def terminal_identity(code, exc):
    identity = boundary_exception(exc)
    return f"{code}:{identity['kind']}:{identity['message_sha256']}"


class PreChildFailure(ValueError):
    """Keep the private original for the owner and render bounded terminal evidence."""

    def __init__(self, cause, stage, *, code=None, cleanup=None, storage=None):
        super().__init__(str(cause))
        self.cause = cause
        self.stage = stage
        candidate = str(cause).partition(":")[0]
        self.code = code or (candidate if candidate in PRE_CHILD_CHECKS else "pre_child_failure")
        self.cleanup = cleanup
        self.storage = storage

    def terminal_message(self):
        message = terminal_identity(self.code, self.cause) + "; stage=" + self.stage
        if self.cleanup is not None:
            message += "; cleanup=" + terminal_identity("pre_child_cleanup_failed", self.cleanup)
        if self.storage is not None:
            message += "; storage=" + terminal_identity("owner_status_write_failed", self.storage)
        if self.storage is not None or self.code in {"owner_status_write_failed", "initial_status_write_failed"}:
            message += "; durable update unconfirmed"
        return message


class ChildBoundary:
    """Record the child outcome and run both preservation checks before accepting artifacts."""

    def __init__(self, status):
        self.status = status
        self.evidence = {"outcome": "exited", "checks": []}
        self.returncode = None
        self.failure = None
        self.cause = None
        self.storage_error = None
        self.failure_at_storage = None
        self.storage_after_checks = None
        self.raised = None

    def checkpoint(self, stage=None, **fields):
        try:
            # Publish a snapshot. Later check attempts must not mutate this record.
            evidence = {**self.evidence, "checks": list(self.evidence["checks"])}
            self.status.update(stage, child_boundary=evidence, **fields)
        except BaseException as exc:
            self.storage_error = exc
            self.failure_at_storage = self.failure
            self.storage_after_checks = len(self.evidence["checks"])

    def preserve(self, role, check, *args):
        result = {"role": role}
        try:
            preservation = check(*args)
        except BaseException as exc:
            message = str(exc)
            if role == "ordinary_checkout":
                code = (message if message in {
                    "ordinary_checkout_changed:" + field for field in
                    ("branch", "head", "origin_test", "porcelain", "farm_local_sha256")
                } else "ordinary_checkout_preservation_failed")
            else:
                code = ("installed_ltsep_changed" if message.startswith("installed_ltsep_changed:")
                        else "installed_ltsep_preservation_failed")
            result.update(error=code, exception=boundary_exception(exc))
            if self.failure is None:
                self.failure, self.cause = code, exc
            preservation = None
        self.evidence["checks"].append(result)
        return preservation

    def run(self, worktree, log_path, env, repo, provenance, overlay_record):
        fields = {}
        try:
            returncode = run_analysis(worktree, log_path, env)
            require(type(returncode) is int, "child_returncode_not_integer")
        except BaseException as exc:
            identity = boundary_exception(exc)
            interrupted = identity["kind"] == "interruption"
            self.evidence.update(outcome="interrupted" if interrupted else "raised", exception=identity)
            self.failure = "analysis_child_interrupted" if interrupted else "analysis_child_exception"
            self.cause = exc
        else:
            self.returncode = returncode
            fields["analysis_returncode"] = returncode
            if returncode != 0:
                self.failure = "analysis_failed"
        self.checkpoint("ordinary_checkout_preservation", **fields)

        preservation = self.preserve("ordinary_checkout", verify_preservation, repo, provenance)
        ltsep_preservation = self.preserve("installed_ltsep", verify_ltsep_preservation, overlay_record)
        if self.storage_error is None and self.failure is None:
            self.checkpoint("completion_markers", ordinary_checkout_preservation=preservation,
                            installed_ltsep_preservation=ltsep_preservation)
        if self.storage_error is not None:
            self.raised = self.storage_failure()
            raise self.raised from self.storage_error
        if self.failure is not None:
            self.raised = ValueError(self.failure)
            raise self.raised from self.cause
        return returncode, preservation, ltsep_preservation

    def storage_failure(self):
        child = f"exit={self.returncode}"
        if self.returncode is None:
            exception = self.evidence["exception"]
            child = f"{self.evidence['outcome']}:{exception['kind']}:{exception['message_sha256']}"
        identity = boundary_exception(self.storage_error)
        storage = f"owner_status_write_failed:{identity['kind']}:{identity['message_sha256']}"
        checks = self.evidence["checks"]
        earlier = [row["error"] for row in checks[:self.storage_after_checks] if "error" in row]
        later = [row["error"] for row in checks[self.storage_after_checks:] if "error" in row]
        if "cleanup_exception" in self.evidence:
            if self.failure_at_storage and self.storage_after_checks == len(checks):
                earlier.append("worktree_cleanup_failed")
            else:
                later.append("worktree_cleanup_failed")
        problems = [*earlier, storage, *later]
        return ValueError(f"{self.failure_at_storage or 'owner_status_write_failed'}: child {child}; "
                          f"{', '.join(problems)}; durable update unconfirmed")


def copy_companion(source, destination):
    """Exclusive delivery; a partial copy belongs to this failed attempt only."""
    with source.open("rb") as src, destination.open("xb") as dst:
        shutil.copyfileobj(src, dst)
        dst.flush()
        os.fsync(dst.fileno())


def deliver_evidence(status, log_path, summary_path, output, completed_log):
    destinations = {
        "log": output.with_name(output.stem + ".log"),
        "run_summary": output.with_name(output.stem + "-run-summary.json"),
        "gate_status": output.with_name(output.stem + "-gate-status.json")}
    for destination in destinations.values():
        require(not os.path.lexists(destination), "companion_destination_exists:" + str(destination))
    status.update("companion_delivery")
    identities = {}
    log_identity, log_signature = completed_log
    for name, source in (("log", log_path), ("run_summary", summary_path)):
        destination = destinations[name]
        if name == "log":
            require(analysis_log_state(source) == log_signature, "analysis_log_changed")
            expected = log_identity
        else:
            expected = {"sha256": sha256(source), "bytes": source.stat().st_size}
        copy_companion(source, destination)
        if name == "log":
            observed, delivered_signature, _ = inspect_analysis_log(destination)
        else:
            observed = {"sha256": sha256(destination), "bytes": destination.stat().st_size}
        require(observed == expected, "companion_copy_identity_mismatch:" + name)
        identities[name] = {"path": str(destination), **expected}
    require(analysis_log_state(log_path) == log_signature
            and analysis_log_state(destinations["log"]) == delivered_signature, "analysis_log_changed")
    status.update("complete", status="success", companion_evidence=identities,
                  delivered_gate_status_path=str(destinations["gate_status"]))
    # Final acceptance operation: transfer the already-published success receipt.
    # Any copy failure propagates to execute_gate's failed source-status handler.
    copy_companion(status.path, destinations["gate_status"])


def packet_execution(argv):
    """Load the local reviewed verifier, never code supplied in a packet."""
    keys = PACKET_TRANSPORT
    if not any(key in os.environ for key in keys):
        return None
    require(all(os.environ.get(key) for key in keys), "production_invocation_transport_incomplete")
    expected, separator, verifier_digest = os.environ[keys[2]].partition(".")
    require(separator and re.fullmatch(r"[0-9a-f]{64}", expected)
            and re.fullmatch(r"[0-9a-f]{64}", verifier_digest), "production_invocation_anchor_invalid")
    repo = Path(__file__).resolve().parents[1]
    verifier_path = repo / "tools/kaonlt_workflow.py"
    require(verifier_path.is_file() and not verifier_path.is_symlink()
            and verifier_path.resolve().is_relative_to(repo), "production_local_verifier_missing")
    try:
        raw = verifier_path.read_bytes()
    except OSError:
        raise ValueError("production_local_verifier_unavailable") from None
    require(hashlib.sha256(raw).hexdigest() == verifier_digest, "production_local_verifier_changed")
    spec = importlib.util.spec_from_file_location("kaonlt_native_local_verifier", verifier_path)
    verifier = importlib.util.module_from_spec(spec)
    exec(compile(raw, str(verifier_path), "exec"), verifier.__dict__)
    return {"verifier": verifier, "repo": repo, "transport": (os.environ[keys[0]], os.environ[keys[1]], expected),
            "argv": argv, "admitted": False}


def verify_packet_execution(invocation, *, original_status=None, worktree=None, env=None, overlay=None):
    verifier = invocation["verifier"]
    packet, environment, expected = invocation["transport"]
    try:
        launcher_scope = {}
        receipt, observed, paths, volatile = verifier.verify_owner_invocation(
            invocation["repo"], packet, environment, expected, invocation["argv"], __file__,
            sys.executable, original_status=original_status, path_fields=path_fields,
            launcher_scope=launcher_scope,
            actual_runtime={"executable": sys.executable, "prefix": sys.prefix,
                            "base_prefix": sys.base_prefix, "version": sys.version,
                            "implementation": sys.implementation.name, "search": sys.path[1:]})
        require(invocation.setdefault("volatile", volatile) == volatile,
                "production_approved_volatile_root_changed")
        require(invocation.setdefault("volatile_identity", directory_identity(volatile)) ==
                directory_identity(volatile), "production_approved_volatile_root_changed")
        invocation["launcher_scope"] = launcher_scope
        if worktree is not None:
            entry = verifier.launcher_python(env)
            require(verifier.sha(entry.as_posix().encode()) == observed["host"]["python3_entry"]
                    and verifier.executable_digest(entry) == observed["host"]["python3_binary"],
                    "production_child_interpreter_changed")
            _, identity = verifier.python_runtime(entry, worktree, env=env,
                                                   overlay=Path(overlay["overlay_parent"]).resolve())
            require(identity == observed["host"]["python"], "production_child_python_environment_mismatch")
            try:
                imported = import_identity(worktree, env)
            except (OSError, ValueError, RuntimeError):
                raise ValueError("production_child_import_probe_failed") from None
            require(imported == overlay["child_import_identity"], "production_child_import_changed")
            require(verifier.execution_path_map_digest(overlay["baseline_paths"]) == observed["host"]["paths"],
                    "production_child_baseline_paths_changed")
            try:
                probes = probe_paths(worktree, env, overlay["baseline_paths"])
            except (OSError, ValueError, RuntimeError):
                raise ValueError("production_child_caller_paths_changed") from None
            overlay_package = Path(overlay["overlay_parent"]).resolve() / "ltsep"
            installed_package = Path(overlay["original_package_identity"]["package_file"]).resolve().parent
            producer_paths, resolver = verifier.producer_resolver(entry, worktree, env=env,
                package_rebase=(overlay_package, installed_package))
            require(resolver == observed["host"]["ltsep"], "production_child_resolver_changed")
            require(verifier.execution_path_map_digest(producer_paths) ==
                    verifier.execution_path_map_digest(probes[0]["paths"]), "production_child_producer_paths_changed")
            require(Path(producer_paths["VOLATILEPATH"]).resolve(strict=True) == verify_volatile(invocation),
                    "production_approved_volatile_root_changed")
            invocation["child_launcher_paths"] = probes[0]["paths"]
            if "OUTPATH" in producer_paths:
                invocation["child_producer_outpath"] = producer_paths["OUTPATH"]
            receipt["child_environment_verified"] = True
        return receipt, paths
    except verifier.Blocked as exc:
        raise ValueError(str(exc)) from None
    except (OSError, TypeError, KeyError, SyntaxError) as exc:
        raise ValueError("production_invocation_unavailable:" + type(exc).__name__) from None


def validate_packet_destinations(invocation, destinations):
    if invocation is not None:
        invocation["verifier"].validate_writable_destinations(invocation["volatile"], destinations)


def write_packet_summary(path, text, invocation):
    """Replace the attempt summary without writing through a link to another file."""
    verifier = invocation["verifier"]
    packet, environment, _ = invocation["transport"]
    protected = verifier.production_transport_inputs(packet, environment)
    destinations = {path: "original_summary"}
    parent = path.parent.resolve(strict=True)
    validate_packet_destinations(invocation, destinations)
    verifier.require_protected_files_disjoint(protected, destinations)
    require(path.parent.resolve(strict=True) == parent, "production_summary_parent_changed")
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=parent,
                                         prefix=".gate-summary-", delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        validate_packet_destinations(invocation, destinations)
        verifier.require_protected_files_disjoint(protected, destinations)
        require(path.parent.resolve(strict=True) == parent, "production_summary_parent_changed")
        os.replace(temporary, parent / path.name)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def packet_git_environment(execute):
    @wraps(execute)
    def scoped_execution(*args, packet_invocation=None, **kwargs):
        if packet_invocation is None:
            return execute(*args, **kwargs)
        # Bind Git to the explicit checkout from the first owner observation.
        overrides = tuple(key for key in os.environ if key.upper().startswith("GIT_"))
        controls = {"GIT_OPTIONAL_LOCKS": "0", "GIT_NO_LAZY_FETCH": "1", "GIT_CONFIG_COUNT": "3",
                    "GIT_CONFIG_KEY_0": "core.fsmonitor", "GIT_CONFIG_VALUE_0": "false",
                    "GIT_CONFIG_KEY_1": "core.hooksPath", "GIT_CONFIG_VALUE_1": os.devnull,
                    # git diff can refresh cached stat data even with optional locks disabled.
                    "GIT_CONFIG_KEY_2": "diff.autoRefreshIndex", "GIT_CONFIG_VALUE_2": "false"}
        with scoped_environment(controls, remove=overrides):
            return execute(*args, packet_invocation=packet_invocation, **kwargs)
    return scoped_execution


@packet_git_environment
def execute_gate(repo, outdir, output, source_commit, candidate_materialization_dir,
                 lineage_preflight_only=False, *, packet_invocation=None):
    repo, outdir, output = Path(repo).resolve(), Path(outdir).resolve(), Path(output).resolve()
    provenance = None
    boundary = None
    status_options = {}
    if packet_invocation is not None:
        require(not lineage_preflight_only, "production_invocation_full_mode_required")
        receipt, paths = verify_packet_execution(packet_invocation)
        require((repo, outdir, output, Path(candidate_materialization_dir).resolve()) == paths[1:]
                and source_commit == receipt["commit"], "production_invocation_effective_arguments_mismatch")
        provenance = preflight(repo, source_commit)
        status_options = {"execution_binding": receipt, "packet_invocation": packet_invocation}
    try:
        status = GateStatus(outdir, output, source_commit, **status_options)
    except PreChildFailure:
        raise
    except BaseException as exc:
        code = "initial_status_collision" if isinstance(exc, FileExistsError) else "initial_status_write_failed"
        raise PreChildFailure(exc, "initial_status", code=code) from exc
    if packet_invocation is not None:
        packet_invocation["admitted"] = True
    try:
        with ExitStack() as storage:
            if lineage_preflight_only:
                status.update(mode="lineage-preflight-only",
                              role="separate lineage gate; not canonical-five runtime validation",
                              canonical_five_runtime_validation=False, analysis_started=False,
                              expected_zip_path=None, analysis_log_path=None,
                              receipt_path=str(status.path))
            require(not output.exists(), "output_zip_already_exists")
            require(output.parent.is_dir(), "output_directory_missing")
            if provenance is None:
                provenance = preflight(repo, source_commit)
            if lineage_preflight_only:
                status.update(ordinary_checkout_before=provenance)
            profile = resolved_profile(repo, source_commit)
            status.update("candidate_materialization_verification")
            materialization = verify_candidate_materialization(candidate_materialization_dir)
            status.update(candidate_materialization=materialization)
            workspace_repo, scratch, workspace_options = repo, None, {}
            if not lineage_preflight_only:
                before = {name: (path.stat().st_mtime_ns, path.stat().st_size, sha256(path))
                          for name in artifact_names(profile) if (path := outdir / name).is_file()}
                log_path = outdir / (output.stem + ".log")
                require(not log_path.exists(), "run_log_already_exists")
                status.update("collector_source_preflight")
                if packet_invocation is not None:
                    volatile = verify_volatile(packet_invocation)
                    # An artifact-role alias back to the volatile root would
                    # place both artifact and candidate trees over the workspace.
                    require(outdir != volatile, "packet_workspace_overlaps_artifact_root")
                    workspace_repo, scratch, guard = storage.enter_context(
                        packet_workspace(repo, source_commit, packet_invocation))
                    workspace_options = {"guard": guard}
                checks = collector_source_preflight(workspace_repo, source_commit, profile, **workspace_options)
                status.update(collector_source_preflight_completed=True, collector_source_checks=checks)
            status.update("candidate_staging")
            validate_packet_destinations(packet_invocation,
                                         {outdir / name: "staged_candidate" for name in CANDIDATES})
            installation = stage_candidates(candidate_materialization_dir, outdir, materialization, status=status)
            status.update(candidate_installation=installation)
            worktree = storage.enter_context(
                owned_worktree(workspace_repo, source_commit, "analysis", **workspace_options))
            status.update("path_isolation")
            env, overlay_record = prepare_runtime_overlay(repo, worktree, **(
                {"workspace_repo": workspace_repo} if packet_invocation is not None else {}))
            status.update(ltsep_runtime_overlay=overlay_record)
            probes = probe_paths(worktree, env, overlay_record["baseline_paths"])
            if packet_invocation is not None:
                require(Path(probes[0]["paths"]["VOLATILEPATH"]).resolve(strict=True) ==
                        verify_volatile(packet_invocation), "production_approved_volatile_root_changed")
            require(outdir == (Path(probes[0]["paths"]["VOLATILEPATH"]) /
                              "OUTPUT/Analysis/KaonLT").resolve(), "analysis_artifact_root_mismatch")
            if packet_invocation is None:
                status.update("external_symlink_preflight")
                external = external_symlink_preflight(worktree, probes[0]["paths"])
            else:
                status.update("launcher_write_preflight")
                launcher_before, external = packet_launcher_destinations(packet_invocation, worktree,
                    guard, outdir, profile, probes[0]["paths"], env)
            identity = {"path": str(worktree), "head": source_commit, "detached": True,
                        "clean_before_execution": True, "owner_created": True}
            status.update("f6_3_lineage_preflight")
            lineage = lineage_preflight(worktree, outdir, env)
            require(lineage.get("passed") is True and lineage.get("f4_shared_reproduction_passed") is True and
                    [row.get("setting_id") for row in lineage.get("settings", [])] == list(F1_SHA256),
                    "canonical_five_lineage_preflight_failed")
            status.update(f6_3_lineage_preflight=lineage)
            if lineage_preflight_only:
                status.update("worktree_cleanup", analysis_worktree=identity,
                              isolation_probes=probes, external_symlink_preflight=external)
            else:
                if packet_invocation is not None:
                    guard()
                    require(status.path.is_file() and not status.path.is_symlink()
                            and json.loads(status.path.read_bytes()) == json.loads(json.dumps(status.record)),
                            "production_original_status_changed")
                    receipt, _ = verify_packet_execution(packet_invocation, original_status=status.path,
                        worktree=worktree, env=env, overlay=overlay_record)
                    status.update("launcher_write_recheck", execution_binding=receipt)
                    _, external = packet_launcher_destinations(packet_invocation, worktree,
                        guard, outdir, profile, packet_invocation["child_launcher_paths"], env, launcher_before)
                started_ns = time.time_ns()
                status.update("analysis", analysis_started=True, analysis_worktree=identity,
                              isolation_probes=probes, external_symlink_preflight=external)
                status.before_child = False
                boundary = ChildBoundary(status)
                returncode, preservation, ltsep_preservation = boundary.run(
                    worktree, log_path, env, repo, provenance, overlay_record)
                completed_log = verify_completion(log_path, returncode)
                status.update(analysis_completed=True)
                status.update("verify_artifacts")
                records, setting_checks = verify_artifacts(outdir, profile, started_ns, before)
                status.update(artifact_verification_completed=True)
                summary = {"schema_version": "e8_4_fix5_canonical_five_run_summary/v1",
                    "source_commit": source_commit, "settings": list(CANONICAL_SETTINGS),
                    "analysis_command": COMMAND, "analysis_worktree": identity,
                    "isolation_probes": probes, "external_symlink_preflight": external,
                    "candidate_materialization": materialization, "candidate_installation": installation,
                    "f6_3_lineage_preflight": lineage,
                    "ltsep_runtime_overlay": overlay_record, "installed_ltsep_preservation": ltsep_preservation,
                    "ordinary_checkout_before": provenance, "ordinary_checkout_preservation": preservation,
                    "analysis_returncode": returncode, "log_sha256": completed_log[0]["sha256"],
                    "setting_verification": setting_checks, "candidate_sha256": dict(CANDIDATES),
                    "collector_source_checks": checks, "artifacts": records,
                    # A packaged summary cannot contain its enclosing ZIP's own hash.
                    # The atomic success status supplies that final identity, without
                    # rewriting the immutable summary after collector hashing.
                    "zip_identity": {"path": str(output), "success_receipt": str(status.path)},
                    "boundaries": {"method_a": "detached/non-production", "method_b_numerically_excluded": True,
                        "production_promotion": False, "absolute_pion_misid_claim": False,
                        "absolute_simc_amplitude_claim": False}}
                summary_path = outdir / SUMMARY
                summary_text = json.dumps(summary, indent=2, sort_keys=True) + "\n"
                if packet_invocation is None:
                    summary_path.write_text(summary_text, encoding="utf-8")
                else:
                    write_packet_summary(summary_path, summary_text, packet_invocation)
                records[SUMMARY] = {"sha256": sha256(summary_path), "bytes": summary_path.stat().st_size}
                status.update("collection")
                if packet_invocation is not None:
                    guard()
                with ExitStack() as profile_storage:
                    if scratch is not None:
                        effective, verify_profile = profile_storage.enter_context(
                            packet_collector_profile(scratch.parent, guard, profile))
                    else:
                        directory = profile_storage.enter_context(
                            tempfile.TemporaryDirectory(prefix="kaonlt-canonical-five-profile-"))
                        effective = Path(directory) / "profile.json"
                        effective.write_text(json.dumps(profile), encoding="utf-8")
                    with owned_worktree(workspace_repo, source_commit, "source", **workspace_options) as source:
                        with collection_module(source) as module, redirect_stdout(sys.stderr):
                            validate_packet_destinations(packet_invocation, {output: "bundle"})
                            if scratch is not None:
                                verify_profile()
                            result = module.collect_validation_bundle(outdir=outdir, kinematic=KINEMATIC,
                                output=output, profile_path=effective, repo_root=source)
                        require(result["returncode"] == 0, "collection_failed")
                        status.update("source_recheck", collection_completed=True)
                        final_checks = collector_source_preflight(workspace_repo, source_commit, profile,
                                                                  **workspace_options)
                        status.update(final_collector_source_checks=final_checks)
                        verify_preservation(repo, provenance)
                        verify_ltsep_preservation(overlay_record)
                        status.update("verify_zip")
                        verify_zip(output, source_commit, records)
                        status.update("worktree_cleanup", zip_verification_completed=True,
                                      zip_identity={"path": str(output), "sha256": sha256(output),
                                                    "bytes": output.stat().st_size})
        def preserve_installed():
            nonlocal final_ltsep_preservation
            final_ltsep_preservation = verify_ltsep_preservation(overlay_record)

        final_ltsep_preservation = None
        with preserve_failure_during_cleanup(preserve_installed):
            final_preservation = verify_preservation(repo, provenance)
        status.update(final_ordinary_checkout_preservation=final_preservation,
                      final_installed_ltsep_preservation=final_ltsep_preservation,
                      worktree_cleanup_completed=True)
        if lineage_preflight_only:
            # This atomic status is the directly returnable preflight receipt.
            # All cleanup and acceptance checks precede success publication.
            status.update("success", status="success", failure_reason=None)
            return status.path
        validate_packet_destinations(packet_invocation, {
            output.with_name(output.stem + ".log"): "delivered_log",
            output.with_name(output.stem + "-run-summary.json"): "delivered_summary",
            output.with_name(output.stem + "-gate-status.json"): "delivered_status",
        })
        deliver_evidence(status, log_path, summary_path, output, completed_log)
        return output
    except BaseException as exc:
        cleanup = exc.cleanup if isinstance(exc, CleanupFailure) else None
        primary = exc.primary if cleanup is not None else exc
        if boundary is not None and boundary.raised is not None:
            # The worktree context can raise during cleanup. Keep the earlier
            # child/check failure as the reason even when cleanup also failed.
            if exc is not boundary.raised:
                boundary.evidence["cleanup_exception"] = boundary_exception(cleanup or exc)
            if boundary.storage_error is not None:
                raise boundary.storage_failure() from exc
            boundary.checkpoint(status="failed", failure_reason=boundary.failure)
            if boundary.storage_error is not None:
                raise boundary.storage_failure() from exc
            raise ValueError(boundary.failure) from exc
        if status.before_child:
            if status.progress_failure is not None and primary is status.progress_failure[0]:
                raise PreChildFailure(primary, status.progress_failure[1], code="owner_status_write_failed",
                                      cleanup=cleanup) from exc
            storage = None
            stage = status.record["stage"]
            try:
                status.update(status="failed", failure_reason=str(primary))
            except BaseException as failed:
                storage = failed
            raise PreChildFailure(primary, stage, cleanup=cleanup, storage=storage) from exc
        if cleanup is not None:
            exc = cleanup
        if not isinstance(exc, Exception):
            raise exc
        status.update(status="failed", failure_reason=str(exc))
        raise exc


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--outdir", type=Path, required=True, help="active external analysis artifact root")
    parser.add_argument("--output", type=Path, required=True, help="fresh attempt output name; preflight-only returns its status receipt without creating a ZIP")
    parser.add_argument("--candidate-materialization-dir", type=Path, required=True,
                        help="reviewed detached fresh-F1 candidate materialization directory")
    parser.add_argument("--lineage-preflight-only", action="store_true",
                        help="run the separate five-setting lineage gate and return its receipt; no analysis")
    argv = list(sys.argv[1:] if argv is None else argv)
    packet_requested = any(key in os.environ for key in PACKET_TRANSPORT)
    args = None
    invocation = None
    try:
        if packet_requested:
            def packet_argument_error(message):
                raise PreChildFailure(ValueError(message), "admission",
                                      code="production_invocation_arguments_invalid")
            parser.error = packet_argument_error
        args = parser.parse_args(argv)
        invocation = packet_execution(argv)
        result = execute_gate(args.repo, args.outdir, args.output, args.source_commit, args.candidate_materialization_dir,
                              lineage_preflight_only=args.lineage_preflight_only,
                              **({"packet_invocation": invocation} if invocation is not None else {}))
    except Exception as exc:
        packet_rejected = (invocation is not None or packet_requested) and not (
            invocation is not None and invocation["admitted"])
        if packet_rejected and not isinstance(exc, PreChildFailure):
            exc = PreChildFailure(exc, "admission")
        message = exc.terminal_message() if isinstance(exc, PreChildFailure) else str(exc)
        print("Canonical-five gate failed: " + message, file=sys.stderr)
        if isinstance(exc, PreChildFailure) and exc.stage == "initial_status":
            print("Initial owner status publication failed; child not started.", file=sys.stderr)
        elif packet_rejected or isinstance(exc, PreChildFailure) and exc.stage == "admission":
            print("Packet invocation rejected before storage admission; child not started.", file=sys.stderr)
        elif (invocation is not None and invocation["admitted"]) or isinstance(exc, PreChildFailure):
            print("Owner gate status: original artifact-root gate status", file=sys.stderr)
        elif args is not None and accepted.gate_status_path(args.outdir, args.output).is_file():
            print("Owner gate status: " + str(accepted.gate_status_path(args.outdir, args.output)), file=sys.stderr)
        return 1
    print(result.as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
