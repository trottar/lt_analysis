"""Collect a narrow, read-only profile-declared farm-review bundle.

This utility never imports the analysis runtime.  It only locates frozen
artifacts, optionally applies the original F.1 checkpoint/PDF review, hashes
the source bytes, and writes a new ZIP archive.
"""

from __future__ import annotations

import argparse
from contextlib import ExitStack, contextmanager
import datetime as _datetime
import hashlib
import importlib
import io
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import secrets
import shutil
import stat
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from typing import Any, Callable, Iterable, Mapping, Optional, Sequence, Union
import zipfile


COLLECTOR_SCHEMA_VERSION = "pion_hgcer_validation_bundle/v4"
PROFILE_SCHEMA_VERSION = "pion_hgcer_validation_bundle_profile/v4"
_F1_SPECIALIZED_COLLECTION_MODE = "f1_specialized"
_GENERIC_COLLECTION_MODE = "generic_artifacts"
GLOBUS_TRANSFER_DIRECTORY = "/volatile/hallc/c-kaonlt/trottar/globus"
DEFAULT_PROFILE_PATH = Path(__file__).with_name(
    "pion_hgcer_validation_bundle_profile.json"
)
_REQUIRED_SETTINGS = (
    ("Left", "lowe"), ("Left", "highe"), ("Center", "lowe"),
    ("Center", "highe"), ("Right", "highe"),
)


class PdfPageSelectionError(ValueError):
    """A source PDF cannot contain a manifest-selected review page."""

    def __init__(self, page_count: int):
        self.page_count = int(page_count)
        super().__init__("pdf_page_count_too_short_for_requested_summary")


@dataclass(frozen=True)
class PdfBackend:
    """One optional, non-raster PDF page-copy backend."""

    name: str
    identity: str
    kind: str
    module: Any = None
    executable: Optional[str] = None


CommandRunner = Callable[[Sequence[str], Optional[Path]], Mapping[str, Any]]


def _safe_token(value: object, field: str) -> str:
    if not isinstance(value, str):
        raise ValueError("{}_invalid".format(field))
    token = value.strip()
    if not token or token in {".", ".."} or any(character in token for character in "\\/:"):
        raise ValueError("{}_invalid".format(field))
    return token


def _profile_basename_template_valid(value: object) -> bool:
    if not isinstance(value, str):
        return False
    try:
        basename = value.format(phi="Left", kinematic="Q4p4W2p74", epsilon="lowe")
    except (KeyError, ValueError):
        return False
    return bool(basename) and Path(basename).name == basename


def _validate_generic_artifacts(value: object) -> bool:
    if not isinstance(value, Mapping):
        return False
    seen_keys: set[str] = set()
    for scope in ("global", "settings"):
        declarations = value.get(scope)
        if not isinstance(declarations, list):
            return False
        if scope == "global" and not declarations:
            return False
        for declaration in declarations:
            if not isinstance(declaration, Mapping):
                return False
            try:
                key = _safe_token(declaration.get("key"), "profile_artifact_key")
            except ValueError:
                return False
            if key in seen_keys:
                return False
            seen_keys.add(key)
            if (
                not _profile_basename_template_valid(declaration.get("basename_template"))
                or declaration.get("kind") not in {"json", "file"}
                or not isinstance(declaration.get("required"), bool)
            ):
                return False
    return True


def load_validation_profile(
    profile_path: Optional[Union[Path, str]] = None,
) -> dict[str, Any]:
    """Read the declarative bundle profile without importing analysis code."""
    path = DEFAULT_PROFILE_PATH if profile_path is None else Path(profile_path)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError("validation_bundle_profile_invalid: {}".format(exc)) from exc
    if not isinstance(payload, dict) or payload.get("schema_version") != PROFILE_SCHEMA_VERSION:
        raise ValueError("validation_bundle_profile_invalid")
    if not isinstance(payload.get("validation_profile"), str):
        raise ValueError("validation_bundle_profile_invalid")
    collection_mode = payload.get("collection_mode")
    if collection_mode not in {_F1_SPECIALIZED_COLLECTION_MODE, _GENERIC_COLLECTION_MODE}:
        raise ValueError("validation_bundle_profile_invalid")
    settings = payload.get("settings")
    if not isinstance(settings, list) or not settings:
        raise ValueError("validation_bundle_profile_invalid")
    for setting in settings:
        if not isinstance(setting, dict):
            raise ValueError("validation_bundle_profile_invalid")
        _safe_token(setting.get("phi"), "profile_phi")
        _safe_token(setting.get("epsilon"), "profile_epsilon")
    if tuple((setting["phi"], setting["epsilon"]) for setting in settings) != _REQUIRED_SETTINGS:
        raise ValueError("validation_bundle_profile_invalid")
    artifacts = payload.get("artifacts")
    if not isinstance(artifacts, dict):
        raise ValueError("validation_bundle_profile_invalid")
    if collection_mode == _F1_SPECIALIZED_COLLECTION_MODE:
        checkpoint = artifacts.get("phase_c_checkpoint")
        phase_d = artifacts.get("phase_d_checkpoint")
        correction = artifacts.get("parent_preserving_correction")
        acceptance = artifacts.get("method_a_acceptance_contract")
        procedure = artifacts.get("procedure_pdf")
        if (
            not isinstance(checkpoint, dict)
            or not isinstance(phase_d, dict)
            or not isinstance(correction, dict)
            or not isinstance(acceptance, dict)
            or not isinstance(procedure, dict)
        ):
            raise ValueError("validation_bundle_profile_invalid")
        for artifact, field in (
            (checkpoint, "basename_template"),
            (phase_d, "basename_template"),
            (correction, "basename_template"),
            (acceptance, "basename_template"),
            (procedure, "source_basename_template"),
            (procedure, "page_manifest_basename_template"),
        ):
            if not isinstance(artifact.get(field), str):
                raise ValueError("validation_bundle_profile_invalid")
        for summary_name, expected_count in (("e72_summary", 4), ("f1_summary", 5)):
            summary = procedure.get(summary_name)
            page_ids = summary.get("page_ids") if isinstance(summary, dict) else None
            if (
                not isinstance(summary, dict)
                or not isinstance(summary.get("slim_basename_template"), str)
                or not isinstance(page_ids, list)
                or len(page_ids) != expected_count
                or not all(isinstance(page_id, str) and page_id for page_id in page_ids)
                or len(set(page_ids)) != len(page_ids)
            ):
                raise ValueError("validation_bundle_profile_invalid")
    elif not _validate_generic_artifacts(artifacts):
        raise ValueError("validation_bundle_profile_invalid")
    source_identity = payload.get("source_identity")
    if not isinstance(source_identity, dict):
        raise ValueError("validation_bundle_profile_invalid")
    required_commit = source_identity.get("required_analysis_commit")
    allowed_files = source_identity.get("allowed_committed_files")
    allowed_non_analysis_prefixes = source_identity.get("allowed_non_analysis_path_prefixes")
    if (
        not isinstance(required_commit, str)
        or re.fullmatch(r"[0-9a-f]{40}", required_commit) is None
        or not isinstance(allowed_files, list)
        or not all(isinstance(path, str) and path for path in allowed_files)
        or len(set(allowed_files)) != len(allowed_files)
        or not isinstance(allowed_non_analysis_prefixes, list)
        or not all(prefix == "docs/memory/" for prefix in allowed_non_analysis_prefixes)
        or len(set(allowed_non_analysis_prefixes)) != len(allowed_non_analysis_prefixes)
    ):
        raise ValueError("validation_bundle_profile_invalid")
    return json.loads(json.dumps(payload, ensure_ascii=True, allow_nan=False))


_DEFAULT_PROFILE = load_validation_profile()
VALIDATION_PROFILE = _DEFAULT_PROFILE["validation_profile"]
REQUIRED_ANALYSIS_COMMIT = _DEFAULT_PROFILE["source_identity"]["required_analysis_commit"]
AUTHORIZED_SETTINGS = tuple(
    (setting["phi"], setting["epsilon"])
    for setting in _DEFAULT_PROFILE["settings"]
)
ALLOWED_COMMITTED_FILES = frozenset(
    _DEFAULT_PROFILE["source_identity"]["allowed_committed_files"]
)
COMMITTED_RANGE_WHITESPACE_CHECK_FILES = tuple(
    _DEFAULT_PROFILE["source_identity"]["allowed_committed_files"]
)
ALLOWED_NON_ANALYSIS_PATH_PREFIXES = tuple(
    _DEFAULT_PROFILE["source_identity"]["allowed_non_analysis_path_prefixes"]
)


def _format_profile_basename(
    template: str, phi: str, kinematic: str, epsilon: str,
) -> str:
    """Format one profile-owned basename and reject path traversal."""
    try:
        basename = template.format(phi=phi, kinematic=kinematic, epsilon=epsilon)
    except (KeyError, ValueError) as exc:
        raise ValueError("validation_bundle_profile_invalid") from exc
    if Path(basename).name != basename or not basename:
        raise ValueError("validation_bundle_profile_invalid")
    return basename


def resolve_settings(
    phi: Optional[str] = None,
    epsilon: Optional[str] = None,
    profile: Optional[Mapping[str, Any]] = None,
) -> tuple[tuple[str, str], ...]:
    """Return the settings declared by the active bundle profile."""
    active = _DEFAULT_PROFILE if profile is None else profile
    authorized = tuple(
        (str(setting["phi"]), str(setting["epsilon"]))
        for setting in active["settings"]
    )
    if (phi is None) != (epsilon is None):
        raise ValueError("phi_and_epsilon_must_be_supplied_together")
    if phi is None:
        return authorized
    normalized_phi = _safe_token(phi, "phi")
    normalized_epsilon = _safe_token(epsilon, "epsilon").lower()
    if (normalized_phi, normalized_epsilon) not in authorized:
        raise ValueError("validation_bundle_profile_setting_not_authorized")
    return ((normalized_phi, normalized_epsilon),)


def checkpoint_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the existing deterministic Phase-C checkpoint basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    kinematic = _safe_token(kinematic, "kinematic")
    return _format_profile_basename(
        active["artifacts"]["phase_c_checkpoint"]["basename_template"],
        phi, kinematic, epsilon,
    )


def full_background_subtraction_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the deterministic full-background procedure-PDF basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    kinematic = _safe_token(kinematic, "kinematic")
    return _format_profile_basename(
        active["artifacts"]["procedure_pdf"]["source_basename_template"],
        phi, kinematic, epsilon,
    )


def phase_d_checkpoint_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the deterministic Phase-D checkpoint basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    return _format_profile_basename(
        active["artifacts"]["phase_d_checkpoint"]["basename_template"],
        phi, _safe_token(kinematic, "kinematic"), epsilon,
    )


def parent_preserving_correction_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the deterministic E.7.1 correction-artifact basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    return _format_profile_basename(
        active["artifacts"]["parent_preserving_correction"]["basename_template"],
        phi, _safe_token(kinematic, "kinematic"), epsilon,
    )


def method_a_acceptance_contract_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the deterministic F.1 acceptance-contract basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    return _format_profile_basename(
        active["artifacts"]["method_a_acceptance_contract"]["basename_template"],
        phi, _safe_token(kinematic, "kinematic"), epsilon,
    )


def full_background_page_manifest_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the renderer-owned full-background page-manifest basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    return _format_profile_basename(
        active["artifacts"]["procedure_pdf"]["page_manifest_basename_template"],
        phi, _safe_token(kinematic, "kinematic"), epsilon,
    )


def meeting_summary_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the deterministic E.7.2 meeting-summary PDF basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    kinematic = _safe_token(kinematic, "kinematic")
    return _format_profile_basename(
        active["artifacts"]["procedure_pdf"]["e72_summary"]["slim_basename_template"],
        phi, kinematic, epsilon,
    )


def f1_acceptance_summary_basename(
    phi: str, kinematic: str, epsilon: str,
    profile: Optional[Mapping[str, Any]] = None,
) -> str:
    """Return the deterministic F.1 five-page acceptance-summary basename."""
    active = _DEFAULT_PROFILE if profile is None else profile
    phi, epsilon = resolve_settings(phi, epsilon, active)[0]
    return _format_profile_basename(
        active["artifacts"]["procedure_pdf"]["f1_summary"]["slim_basename_template"],
        phi, _safe_token(kinematic, "kinematic"), epsilon,
    )


def select_validation_pages(
    page_count: int,
    page_selection: Optional[Mapping[str, Any]] = None,
) -> list[int]:
    """Resolve either final or explicit 1-based source-PDF page selection."""
    if isinstance(page_count, bool) or not isinstance(page_count, int) or page_count < 1:
        raise ValueError("pdf_page_count_invalid")
    if page_selection is None:
        page_selection = {"kind": "final_pages", "count": 4}
    if not isinstance(page_selection, Mapping):
        raise ValueError("pdf_page_selection_invalid")
    if page_selection.get("kind") == "final_pages":
        count = page_selection.get("count")
        if isinstance(count, bool) or not isinstance(count, int) or count < 1:
            raise ValueError("pdf_page_selection_invalid")
        if page_count < count:
            raise PdfPageSelectionError(page_count)
        return list(range(page_count - count + 1, page_count + 1))
    if page_selection.get("kind") == "explicit_pages":
        pages = page_selection.get("pages")
        if (
            not isinstance(pages, Sequence)
            or isinstance(pages, (str, bytes))
            or not pages
            or any(isinstance(page, bool) or not isinstance(page, int) for page in pages)
            or list(pages) != sorted(set(pages))
            or pages[0] < 1
            or pages[-1] > page_count
        ):
            raise ValueError("pdf_page_selection_invalid")
        return list(pages)
    raise ValueError("pdf_page_selection_invalid")


def sha256_file(path: Path) -> str:
    """Return the SHA-256 of file bytes without loading a large PDF at once."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _command_text(command: Sequence[str]) -> str:
    return " ".join(str(item) for item in command)


def run_command(
    command: Sequence[str], cwd: Optional[Path] = None
) -> dict[str, Any]:
    """Run a read-only helper command and retain complete diagnostic output."""
    try:
        completed = subprocess.run(
            [str(item) for item in command],
            cwd=None if cwd is None else os.fspath(cwd),
            capture_output=True,
            text=True,
            errors="replace",
            check=False,
        )
    except OSError as exc:
        return {
            "command": [str(item) for item in command],
            "returncode": 127,
            "stdout": "",
            "stderr": "{}: {}".format(type(exc).__name__, exc),
        }
    return {
        "command": [str(item) for item in command],
        "returncode": int(completed.returncode),
        "stdout": completed.stdout or "",
        "stderr": completed.stderr or "",
    }


def _normalized_command_result(result: Mapping[str, Any], command: Sequence[str]) -> dict[str, Any]:
    return {
        "command": [str(item) for item in result.get("command", command)],
        "returncode": int(result.get("returncode", 127)),
        "stdout": str(result.get("stdout", "") or ""),
        "stderr": str(result.get("stderr", "") or ""),
    }


def _run(
    command_runner: CommandRunner, command: Sequence[str], cwd: Optional[Path]
) -> dict[str, Any]:
    return _normalized_command_result(command_runner(command, cwd), command)


def _module_identity(module_name: str, module: Any) -> str:
    version = getattr(module, "__version__", None)
    return "{}{}".format(module_name, " {}".format(version) if version else "")


def discover_pdf_backends(
    *,
    importer: Callable[[str], Any] = importlib.import_module,
    which: Callable[[str], Optional[str]] = shutil.which,
) -> list[PdfBackend]:
    """Discover only supported non-raster PDF page-copy tools in priority order."""
    backends: list[PdfBackend] = []
    for module_name in ("pypdf", "PyPDF2"):
        try:
            module = importer(module_name)
        except Exception:
            continue
        if hasattr(module, "PdfReader") and hasattr(module, "PdfWriter"):
            backends.append(PdfBackend(
                name=module_name,
                identity=_module_identity(module_name, module),
                kind="python",
                module=module,
            ))
    qpdf = which("qpdf")
    if qpdf:
        backends.append(PdfBackend("qpdf", str(qpdf), "qpdf", executable=str(qpdf)))
    pdfseparate = which("pdfseparate")
    pdfunite = which("pdfunite")
    if pdfseparate and pdfunite:
        backends.append(PdfBackend(
            "pdfseparate_pdfunite",
            "pdfseparate={} pdfunite={}".format(pdfseparate, pdfunite),
            "pdfseparate_pdfunite",
            executable="{}\n{}".format(pdfseparate, pdfunite),
        ))
    mutool = which("mutool")
    if mutool:
        backends.append(PdfBackend("mutool", str(mutool), "mutool", executable=str(mutool)))
    return backends


def _page_range_spec(pages: Iterable[int]) -> str:
    ordered = list(pages)
    if not ordered:
        raise ValueError("pdf_pages_empty")
    ranges: list[str] = []
    start = end = ordered[0]
    for page in ordered[1:]:
        if page == end + 1:
            end = page
            continue
        ranges.append(str(start) if start == end else "{}-{}".format(start, end))
        start = end = page
    ranges.append(str(start) if start == end else "{}-{}".format(start, end))
    return ",".join(ranges)


def _successful_command(
    command_runner: CommandRunner, command: Sequence[str], cwd: Optional[Path]
) -> dict[str, Any]:
    result = _run(command_runner, command, cwd)
    if result["returncode"] != 0:
        raise RuntimeError(
            "{} returned {}: {}".format(
                _command_text(command), result["returncode"], result["stderr"].strip(),
            )
        )
    return result


def _extract_with_python(
    source: Path, pages: Sequence[int], backend: PdfBackend,
) -> tuple[int, bytes]:
    reader = backend.module.PdfReader(os.fspath(source))
    page_count = len(reader.pages)
    if any(page < 1 or page > page_count for page in pages):
        raise ValueError("pdf_page_selection_invalid")
    writer = backend.module.PdfWriter()
    for page_number in pages:
        writer.add_page(reader.pages[page_number - 1])
    output = io.BytesIO()
    writer.write(output)
    return page_count, output.getvalue()


def _extract_with_qpdf(
    source: Path, backend: PdfBackend, command_runner: CommandRunner, temporary: Path,
    page_selection: Mapping[str, Any],
) -> tuple[int, list[int], bytes]:
    count_result = _successful_command(
        command_runner, [backend.executable, "--show-npages", os.fspath(source)], None,
    )
    try:
        page_count = int(count_result["stdout"].strip())
    except ValueError as exc:
        raise RuntimeError("qpdf_page_count_invalid") from exc
    pages = select_validation_pages(page_count, page_selection)
    destination = temporary / "slim-qpdf.pdf"
    _successful_command(
        command_runner,
        [backend.executable, "--empty", "--pages", os.fspath(source), _page_range_spec(pages), "--", os.fspath(destination)],
        None,
    )
    return page_count, pages, destination.read_bytes()


def _extract_with_pdfseparate_pdfunite(
    source: Path, backend: PdfBackend, command_runner: CommandRunner, temporary: Path,
    page_selection: Mapping[str, Any],
) -> tuple[int, list[int], bytes]:
    separator, unite = backend.executable.split("\n", 1)
    pattern = temporary / "page-%d.pdf"
    _successful_command(command_runner, [separator, os.fspath(source), os.fspath(pattern)], None)
    extracted = sorted(
        temporary.glob("page-*.pdf"),
        key=lambda path: int(re.search(r"(\d+)(?=\.pdf$)", path.name).group(1)),
    )
    page_count = len(extracted)
    pages = select_validation_pages(page_count, page_selection)
    destination = temporary / "slim-pdfunite.pdf"
    _successful_command(
        command_runner,
        [unite] + [os.fspath(extracted[index - 1]) for index in pages] + [os.fspath(destination)],
        None,
    )
    return page_count, pages, destination.read_bytes()


def _extract_with_mutool(
    source: Path, backend: PdfBackend, command_runner: CommandRunner, temporary: Path,
    page_selection: Mapping[str, Any],
) -> tuple[int, list[int], bytes]:
    info_result = _successful_command(
        command_runner, [backend.executable, "info", os.fspath(source)], None,
    )
    match = re.search(r"^Pages:\s*(\d+)\s*$", info_result["stdout"], re.MULTILINE | re.IGNORECASE)
    if match is None:
        raise RuntimeError("mutool_page_count_invalid")
    page_count = int(match.group(1))
    pages = select_validation_pages(page_count, page_selection)
    destination = temporary / "slim-mutool.pdf"
    _successful_command(
        command_runner,
        [backend.executable, "merge", "-o", os.fspath(destination), os.fspath(source), _page_range_spec(pages)],
        None,
    )
    return page_count, pages, destination.read_bytes()


def extract_pdf_pages(
    source: Path,
    *,
    backends: Sequence[PdfBackend],
    command_runner: CommandRunner = run_command,
    page_selection: Optional[Mapping[str, Any]] = None,
) -> dict[str, Any]:
    """Copy selected PDF pages with one non-raster backend."""
    if not backends:
        return {
            "available": False,
            "error_code": "pdf_extraction_dependency_unavailable",
            "attempts": [],
        }
    active_selection = (
        {"kind": "final_pages", "count": 4}
        if page_selection is None else page_selection
    )
    attempts: list[dict[str, str]] = []
    for backend in backends:
        try:
            if backend.kind == "python":
                reader = backend.module.PdfReader(os.fspath(source))
                page_count = len(reader.pages)
                pages = select_validation_pages(page_count, active_selection)
                writer = backend.module.PdfWriter()
                for page_number in pages:
                    writer.add_page(reader.pages[page_number - 1])
                output = io.BytesIO()
                writer.write(output)
                payload = output.getvalue()
            else:
                with tempfile.TemporaryDirectory(prefix="kaonlt-validation-bundle-") as temporary_name:
                    temporary = Path(temporary_name)
                    if backend.kind == "qpdf":
                        page_count, pages, payload = _extract_with_qpdf(
                            source, backend, command_runner, temporary, active_selection
                        )
                    elif backend.kind == "pdfseparate_pdfunite":
                        page_count, pages, payload = _extract_with_pdfseparate_pdfunite(
                            source, backend, command_runner, temporary, active_selection
                        )
                    elif backend.kind == "mutool":
                        page_count, pages, payload = _extract_with_mutool(
                            source, backend, command_runner, temporary, active_selection
                        )
                    else:
                        raise RuntimeError("pdf_backend_kind_invalid")
            return {
                "available": True,
                "backend": backend.name,
                "backend_identity": backend.identity,
                "page_count": page_count,
                "pages": pages,
                "payload": payload,
                "attempts": attempts,
            }
        except PdfPageSelectionError as exc:
            attempts.append({
                "backend": backend.name,
                "backend_identity": backend.identity,
                "error": "{}: {}".format(type(exc).__name__, exc),
            })
            return {
                "available": False,
                "error_code": str(exc),
                "page_count": exc.page_count,
                "pages": [],
                "attempts": attempts,
            }
        except Exception as exc:
            attempts.append({
                "backend": backend.name,
                "backend_identity": backend.identity,
                "error": "{}: {}".format(type(exc).__name__, exc),
            })
    return {
        "available": False,
        "error_code": "pdf_extraction_failed",
        "attempts": attempts,
    }


def _issue(
    issues: list[dict[str, Any]],
    code: str,
    *,
    setting: Optional[Mapping[str, str]] = None,
    artifact: Optional[str] = None,
    detail: Optional[str] = None,
) -> None:
    entry: dict[str, Any] = {"code": code}
    if setting is not None:
        entry["setting"] = dict(setting)
    if artifact is not None:
        entry["artifact"] = artifact
    if detail:
        entry["detail"] = detail
    issues.append(entry)


def _source_artifact(
    path: Path, archive_path: Optional[str], artifact: str,
) -> dict[str, Any]:
    result: dict[str, Any] = {
        "artifact": artifact,
        "source_path": os.fspath(path.resolve()),
        "archive_path": archive_path,
        "status": "missing",
        "byte_size": None,
        "sha256": None,
    }
    if path.is_file():
        try:
            result.update({
                "status": "exists",
                "byte_size": path.stat().st_size,
                "sha256": sha256_file(path),
            })
        except OSError as exc:
            result.update({
                "status": "unreadable",
                "error": "{}: {}".format(type(exc).__name__, exc),
            })
    return result


def _strict_json_payload(path: Path) -> Mapping[str, Any]:
    """Load a JSON artifact while rejecting nonstandard numeric constants."""
    payload = json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=lambda constant: (_ for _ in ()).throw(
            ValueError("nonstandard JSON constant: {}".format(constant))
        ),
    )
    if not isinstance(payload, Mapping):
        raise ValueError("artifact root is not an object")
    return payload


def _setting_mismatches(
    artifact_setting: object, setting: Mapping[str, str],
) -> dict[str, dict[str, object]]:
    if not isinstance(artifact_setting, Mapping):
        return {"setting": {"expected": "mapping", "actual": artifact_setting}}
    expected = {
        "phi_setting": setting["phi"],
        "epsilon_filename_token": setting["epsilon"],
        "kinematic_token": setting["kinematic"],
        "particle_type": "kaon",
    }
    return {
        field: {"expected": expected_value, "actual": artifact_setting.get(field)}
        for field, expected_value in expected.items()
        if artifact_setting.get(field) != expected_value
    }


def _checkpoint_metadata(path: Path, setting: Mapping[str, str]) -> tuple[dict[str, Any], list[dict[str, str]]]:
    metadata: dict[str, Any] = {
        "schema_version": None,
        "setting": None,
        "non_authoritative": None,
        "production_objects_mutated": None,
        "refinement_applied": None,
        "metadata_status": "invalid",
    }
    errors: list[dict[str, str]] = []
    try:
        payload = _strict_json_payload(path)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        errors.append({"code": "checkpoint_json_invalid", "detail": "{}: {}".format(type(exc).__name__, exc)})
        return metadata, errors
    if not isinstance(payload.get("setting"), Mapping):
        errors.append({"code": "checkpoint_json_invalid", "detail": "checkpoint setting metadata is absent"})
        return metadata, errors
    checkpoint_setting = payload["setting"]
    metadata.update({
        "schema_version": payload.get("schema_version"),
        "setting": checkpoint_setting,
        "non_authoritative": payload.get("non_authoritative"),
        "production_objects_mutated": payload.get("production_objects_mutated"),
        "refinement_applied": payload.get("refinement_applied"),
        "metadata_status": "match",
    })
    mismatches = _setting_mismatches(checkpoint_setting, setting)
    if mismatches:
        metadata["metadata_status"] = "mismatch"
        metadata["mismatches"] = mismatches
        errors.append({"code": "checkpoint_metadata_mismatch", "detail": json.dumps(mismatches, sort_keys=True)})
    return metadata, errors


def _phase_d_metadata(
    path: Path, setting: Mapping[str, str],
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    """Validate the detached Phase-D authority and setting contract."""
    metadata: dict[str, Any] = {"metadata_status": "invalid"}
    errors: list[dict[str, str]] = []
    try:
        payload = _strict_json_payload(path)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return metadata, [{"code": "checkpoint_json_invalid", "detail": "{}: {}".format(type(exc).__name__, exc)}]
    metadata.update({"schema_version": payload.get("schema_version"), "setting": payload.get("setting")})
    mismatches = _setting_mismatches(payload.get("setting"), setting)
    flags_valid = (
        payload.get("schema_version") == "pion_hgcer_phase_d_checkpoint/v1"
        and payload.get("non_authoritative") is True
        and payload.get("decision_performed") is False
        and payload.get("statistical_compatibility_claimed") is False
        and payload.get("production_objects_mutated") is False
        and payload.get("refinement_applied") is False
    )
    if mismatches or not flags_valid:
        metadata["metadata_status"] = "mismatch"
        if mismatches:
            metadata["mismatches"] = mismatches
        errors.append({
            "code": "checkpoint_metadata_mismatch",
            "detail": "phase_d_contract_invalid" if not mismatches else json.dumps(mismatches, sort_keys=True),
        })
    else:
        metadata["metadata_status"] = "match"
    return metadata, errors


def _parent_preserving_metadata(
    path: Path, setting: Mapping[str, str],
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    """Validate E.7.1's frozen wrapper, correction, lattice, and closures."""
    metadata: dict[str, Any] = {"metadata_status": "invalid"}
    try:
        payload = _strict_json_payload(path)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return metadata, [{"code": "checkpoint_json_invalid", "detail": "{}: {}".format(type(exc).__name__, exc)}]
    correction = payload.get("correction")
    mismatches = _setting_mismatches(payload.get("setting"), setting)
    wrapper_flags = all(payload.get(key) is expected for key, expected in (
        ("non_authoritative", True),
        ("production_objects_mutated", False),
        ("refinement_applied", False),
        ("production_application_performed", False),
        ("event_application_performed", False),
    ))
    correction_flags = isinstance(correction, Mapping) and all(correction.get(key) is expected for key, expected in (
        ("available", True),
        ("non_authoritative", True),
        ("production_objects_mutated", False),
        ("refinement_applied", False),
        ("production_application_performed", False),
        ("event_application_performed", False),
    ))
    parents = correction.get("parents") if isinstance(correction, Mapping) else None
    cells = correction.get("cells") if isinstance(correction, Mapping) else None
    t_edges = correction.get("t_edges") if isinstance(correction, Mapping) else None
    delta_edges = correction.get("delta_edges") if isinstance(correction, Mapping) else None
    geometry_valid = all(
        isinstance(edges, list)
        and len(edges) >= 2
        and all(
            isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(float(value))
            for value in edges
        )
        and all(float(edges[index]) < float(edges[index + 1]) for index in range(len(edges) - 1))
        for edges in (t_edges, delta_edges)
    )
    expected_parent_indices = set(range(len(t_edges) - 1)) if geometry_valid else set()
    observed_parent_indices: set[int] = set()
    parents_valid = isinstance(parents, list) and bool(parents) and geometry_valid
    if parents_valid:
        for parent in parents:
            if not isinstance(parent, Mapping):
                parents_valid = False
                break
            t_index = parent.get("t_index")
            refinable_cell_count = parent.get("refinable_cell_count")
            if (
                isinstance(t_index, bool) or not isinstance(t_index, int)
                or t_index not in expected_parent_indices
                or t_index in observed_parent_indices
                or isinstance(parent.get("t_low"), bool)
                or not isinstance(parent.get("t_low"), (int, float))
                or not math.isfinite(float(parent.get("t_low")))
                or isinstance(parent.get("t_high"), bool)
                or not isinstance(parent.get("t_high"), (int, float))
                or not math.isfinite(float(parent.get("t_high")))
                or parent.get("t_low") != t_edges[t_index]
                or parent.get("t_high") != t_edges[t_index + 1]
                or not isinstance(parent.get("parent_status"), str)
                or not parent.get("parent_status")
                or parent.get("closure_passed") is not True
                or isinstance(refinable_cell_count, bool)
                or not isinstance(refinable_cell_count, int)
                or refinable_cell_count < 0
            ):
                parents_valid = False
                break
            observed_parent_indices.add(t_index)
        parents_valid = parents_valid and observed_parent_indices == expected_parent_indices
    expected_keys = {
        (t_index, delta_index)
        for t_index in range(len(t_edges) - 1)
        for delta_index in range(len(delta_edges) - 1)
    } if geometry_valid else set()
    observed_keys: set[tuple[int, int]] = set()
    cells_valid = isinstance(cells, list) and bool(cells) and geometry_valid
    if cells_valid:
        for cell in cells:
            if not isinstance(cell, Mapping):
                cells_valid = False
                break
            t_index = cell.get("t_index")
            delta_index = cell.get("delta_index")
            if (
                isinstance(t_index, bool) or not isinstance(t_index, int)
                or isinstance(delta_index, bool) or not isinstance(delta_index, int)
                or (t_index, delta_index) in observed_keys
            ):
                cells_valid = False
                break
            observed_keys.add((t_index, delta_index))
        cells_valid = cells_valid and observed_keys == expected_keys
    correction_valid = (
        correction_flags
        and correction.get("schema_version") == "pion_hgcer_parent_preserving_correction/v1"
        and correction.get("status") == "available"
        and isinstance(correction.get("fingerprint"), str)
        and bool(correction["fingerprint"])
        and parents_valid
        and cells_valid
    )
    metadata.update({
        "schema_version": payload.get("schema_version"),
        "setting": payload.get("setting"),
        "correction_fingerprint": correction.get("fingerprint") if isinstance(correction, Mapping) else None,
        "parent_statuses": [parent.get("parent_status") for parent in parents] if isinstance(parents, list) else [],
        "parent_closure_passed": [parent.get("closure_passed") for parent in parents] if isinstance(parents, list) else [],
        "refinable_cell_counts": [parent.get("refinable_cell_count") for parent in parents] if isinstance(parents, list) else [],
    })
    if (
        payload.get("schema_version") != "pion_hgcer_parent_preserving_correction_artifact/v1"
        or not wrapper_flags
        or mismatches
        or not correction_valid
    ):
        metadata["metadata_status"] = "mismatch"
        if mismatches:
            metadata["mismatches"] = mismatches
        return metadata, [{"code": "checkpoint_metadata_mismatch", "detail": "parent_preserving_correction_contract_invalid"}]
    metadata["metadata_status"] = "match"
    return metadata, []


_F1_FEATURE_METADATA = {
    "primary_acceptance_features": [
        "SHMS_delta", "SHMS_xptar", "SHMS_yptar",
        "P_hgcer_xAtCer", "P_hgcer_yAtCer",
    ],
    "training_population": "prompt_noRF_nommcuts_P_hgcer_npeSum_gt_0",
    "training_low_definition": "0_lt_P_hgcer_npeSum_le_2",
    "training_control_definition": "P_hgcer_npeSum_gt_2",
    "application_population": "authoritative_physical_pion_control_P_hgcer_npeSum_gt_2",
    "parent_coordinate": "canonical_t",
    "downstream_yield_coordinates": ["canonical_t", "canonical_phi"],
    "phi_is_training_feature": False,
    "method_b_numerical_dependency": False,
    "probability_map_constructed": False,
    "weight_adjustment_constructed": False,
    "future_normalization_policy": "future_parent_t_only_no_tphi_child_renormalization",
    "absolute_leakage_probability_claimed": False,
}


def _canonical_sha256(value: object) -> str:
    return hashlib.sha256(json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
        allow_nan=False,
    ).encode("utf-8")).hexdigest()


def _finite_scalar(value: object) -> bool:
    return (
        isinstance(value, (int, float)) and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _integer_index(value: object, limit: int) -> bool:
    return (
        isinstance(value, int) and not isinstance(value, bool)
        and 0 <= value < limit
    )


def _strict_edges(value: object) -> bool:
    return (
        isinstance(value, list)
        and len(value) >= 2
        and all(_finite_scalar(item) for item in value)
        and all(value[index] < value[index + 1] for index in range(len(value) - 1))
    )


def _f1_training_summary(
    records: Sequence[Mapping[str, Any]], t_edges: Sequence[object],
    delta_edges: Sequence[object], audit: Mapping[str, Any],
) -> dict[str, Any]:
    """Mirror the producer's serialized Method-A training summary."""
    closure_cells = []
    for t_index in range(len(t_edges) - 1):
        for delta_index in range(len(delta_edges) - 1):
            local = [
                record for record in records
                if (record["t_index"], record["delta_index"]) == (t_index, delta_index)
            ]
            positive = len(local)
            low = sum(record["response_class"] == "low" for record in local)
            control = sum(record["response_class"] == "control" for record in local)
            closure_cells.append({
                "t_index": t_index, "t_low": t_edges[t_index],
                "t_high": t_edges[t_index + 1], "delta_index": delta_index,
                "delta_low": delta_edges[delta_index],
                "delta_high": delta_edges[delta_index + 1],
                "positive_count": positive, "low_count": low,
                "control_count": control,
                "method_a_partition_closure_passed": True,
                "method_a_closure_passed": True,
            })
    positive = sum(entry["positive_count"] for entry in closure_cells)
    low = sum(entry["low_count"] for entry in closure_cells)
    control = sum(entry["control_count"] for entry in closure_cells)
    return {
        "training_record_count": len(records),
        "prompt_positive_count": positive,
        "prompt_low_count": low,
        "prompt_control_count": control,
        "partition_closure_passed": True,
        "method_a_closure_passed": True,
        "by_t_delta": closure_cells,
        "response_threshold_audit": dict(audit),
    }


def _f1_application_summary(
    records: Sequence[Mapping[str, Any]], t_count: int, phi_count: int,
    unmatched_parent: Sequence[object], unmatched_child: Sequence[object],
) -> dict[str, Any]:
    """Mirror the producer's serialized physical-control summary."""
    per_t = [{
        "t_index": index, "record_count": 0, "inside_phi_count": 0,
        "outside_phi_count": 0, "prompt_record_count": 0,
        "non_prompt_record_count": 0,
    } for index in range(t_count)]
    per_t_phi = [{
        "t_index": t_index, "phi_index": phi_index, "record_count": 0,
        "prompt_record_count": 0, "non_prompt_record_count": 0,
    } for t_index in range(t_count) for phi_index in range(phi_count)]
    grouped = {(entry["t_index"], entry["phi_index"]): entry for entry in per_t_phi}
    for record in records:
        t_entry = per_t[record["t_index"]]
        t_entry["record_count"] += 1
        t_entry["{}_count".format(record["phi_status"])] += 1
        source_kind = "prompt" if record["source_label"] == "prompt" else "non_prompt"
        t_entry["{}_record_count".format(source_kind)] += 1
        if record["phi_index"] is not None:
            phi_entry = grouped[(record["t_index"], record["phi_index"])]
            phi_entry["record_count"] += 1
            phi_entry["{}_record_count".format(source_kind)] += 1
    return {
        "phase_a_record_count": len(records),
        "matched_parent_record_count": len(records),
        "unmatched_parent_cache_record_count": len(unmatched_parent),
        "unmatched_child_cache_record_count": len(unmatched_child),
        "inside_phi_count": sum(entry["inside_phi_count"] for entry in per_t),
        "outside_phi_count": sum(entry["outside_phi_count"] for entry in per_t),
        "prompt_record_count": sum(entry["prompt_record_count"] for entry in per_t),
        "non_prompt_record_count": sum(entry["non_prompt_record_count"] for entry in per_t),
        "by_t": per_t,
        "by_t_phi": per_t_phi,
    }


def _f1_identity_list(value: object) -> bool:
    return (
        isinstance(value, list)
        and all(
            isinstance(entry, list) and len(entry) == 2
            and isinstance(entry[0], str) and entry[0]
            and isinstance(entry[1], int) and not isinstance(entry[1], bool)
            and entry[1] >= 0
            for entry in value
        )
    )


def _f1_text(value: object) -> bool:
    return isinstance(value, str) and bool(value)


def _f1_required_finite(record: Mapping[str, Any], fields: Iterable[str]) -> bool:
    return all(_finite_scalar(record.get(field)) for field in fields)


def _f1_optional_finite(record: Mapping[str, Any], fields: Iterable[str]) -> bool:
    return all(
        record.get(field) is None or _finite_scalar(record.get(field))
        for field in fields
    )


def _f1_record_identity(
    record: Mapping[str, Any], observed: set[tuple[str, int]],
) -> Optional[str]:
    source_label, entry_index = record.get("source_label"), record.get("entry_index")
    identity = (source_label, entry_index)
    if (
        not _f1_text(source_label)
        or not isinstance(entry_index, int) or isinstance(entry_index, bool)
        or entry_index < 0 or identity in observed
    ):
        return "record_identity_invalid"
    observed.add(identity)
    return None


def _f1_t_delta_geometry(
    record: Mapping[str, Any], contract: Mapping[str, Any],
    t_edges: Sequence[object], delta_edges: Sequence[object], *,
    allow_outside_delta: bool = False,
) -> Optional[str]:
    if record.get("coordinate_fingerprint") != contract.get("coordinate_fingerprint"):
        return "record_coordinate_fingerprint_mismatch"
    t_index = record.get("t_index")
    if not _integer_index(t_index, len(t_edges) - 1) or (
        record.get("t_low") != t_edges[t_index]
        or record.get("t_high") != t_edges[t_index + 1]
    ):
        return "record_t_geometry_invalid"
    delta_index = record.get("delta_index")
    if delta_index is None:
        if (
            allow_outside_delta
            and record.get("delta_low") is None
            and record.get("delta_high") is None
        ):
            return None
        return "record_delta_geometry_invalid"
    if not _integer_index(delta_index, len(delta_edges) - 1) or (
        record.get("delta_low") != delta_edges[delta_index]
        or record.get("delta_high") != delta_edges[delta_index + 1]
    ):
        return "record_delta_geometry_invalid"
    return None


def _f1_phi_geometry(
    record: Mapping[str, Any], phi_edges: Sequence[object],
) -> Optional[str]:
    phi_index, phi_status, phi_degrees = (
        record.get("phi_index"), record.get("phi_status"), record.get("phi_degrees")
    )
    if not _finite_scalar(phi_degrees):
        return "record_phi_coordinate_invalid"
    if phi_index is None:
        if (
            phi_status != "outside_phi" or record.get("phi_low") is not None
            or record.get("phi_high") is not None
        ):
            return "record_phi_geometry_invalid"
        return None
    if not _integer_index(phi_index, len(phi_edges) - 1) or (
        phi_status != "inside_phi"
        or record.get("phi_low") != phi_edges[phi_index]
        or record.get("phi_high") != phi_edges[phi_index + 1]
        or not (
            phi_edges[phi_index] <= phi_degrees < phi_edges[phi_index + 1]
            or (
                phi_index == len(phi_edges) - 2
                and phi_degrees == phi_edges[phi_index + 1]
            )
        )
    ):
        return "record_phi_geometry_invalid"
    return None


def _f1_training_records_valid(
    records: object, contract: Mapping[str, Any], t_edges: Sequence[object],
    delta_edges: Sequence[object],
) -> tuple[bool, Optional[str]]:
    if not isinstance(records, list):
        return False, "training_records_not_list"
    observed: set[tuple[str, int]] = set()
    for record in records:
        if not isinstance(record, Mapping):
            return False, "training_record_not_mapping"
        error = _f1_record_identity(record, observed) or _f1_t_delta_geometry(
            record, contract, t_edges, delta_edges,
        )
        if error:
            return False, error
        if record.get("source_label") != "prompt" or record.get("nommcuts") is not True:
            return False, "training_population_ownership_invalid"
        npe = record.get("P_hgcer_npeSum")
        if not _finite_scalar(npe) or float(npe) <= 0.0:
            return False, "training_npe_not_positive"
        expected_class = "low" if float(npe) <= 2.0 else "control"
        if record.get("response_class") != expected_class:
            return False, "training_response_class_invalid"
        if not isinstance(record.get("allcuts"), bool):
            return False, "training_cut_flags_invalid"
        if not _f1_required_finite(record, (
            "SHMS_delta", "P_hgcer_xAtCer", "P_hgcer_yAtCer",
            "SHMS_xptar", "SHMS_yptar", "analysis_t", "analysis_MM",
            "diagnostic_weight",
        )) or not _f1_optional_finite(record, ("Q2", "W", "epsilon", "phi")):
            return False, "training_feature_invalid"
    return True, None


def _f1_application_records_valid(
    records: object, contract: Mapping[str, Any], t_edges: Sequence[object],
    delta_edges: Sequence[object], phi_edges: Sequence[object],
) -> tuple[bool, Optional[str]]:
    if not isinstance(records, list):
        return False, "application_records_not_list"
    observed: set[tuple[str, int]] = set()
    for record in records:
        if not isinstance(record, Mapping):
            return False, "application_record_not_mapping"
        error = _f1_record_identity(record, observed) or _f1_t_delta_geometry(
            record, contract, t_edges, delta_edges, allow_outside_delta=True,
        ) or _f1_phi_geometry(record, phi_edges)
        if error:
            return False, error
        npe = record.get("P_hgcer_npeSum")
        if not _finite_scalar(npe) or float(npe) <= 2.0:
            return False, "application_npe_not_physical_control"
        if not isinstance(record.get("allcuts"), bool) or not isinstance(record.get("nommcuts"), bool):
            return False, "application_cut_flags_invalid"
        if not _f1_required_finite(record, (
            "SHMS_delta", "P_hgcer_xAtCer", "P_hgcer_yAtCer",
            "SHMS_xptar", "SHMS_yptar", "signed_source_coefficient",
            "baseline_pion_weight_w0", "signed_baseline_event_contribution",
            "analysis_t", "analysis_MM",
        )) or not _f1_optional_finite(record, (
            "HMS_xptar", "HMS_yptar", "Q2", "W", "epsilon", "theta_cm_deg",
        )):
            return False, "application_feature_invalid"
    return True, None


def _f1_training_audit_valid(value: object) -> bool:
    if not isinstance(value, Mapping) or set(value) != {
        "observed_nonpositive_response_record_count",
        "observed_prompt_nommcuts_nonpositive_response_count",
        "zero_or_nonpositive_included_in_training",
        "absolute_leakage_probability_claimed",
    }:
        return False
    return (
        all(
            isinstance(value.get(name), int) and not isinstance(value.get(name), bool)
            and value[name] >= 0
            for name in (
                "observed_nonpositive_response_record_count",
                "observed_prompt_nommcuts_nonpositive_response_count",
            )
        )
        and value.get("zero_or_nonpositive_included_in_training") is False
        and value.get("absolute_leakage_probability_claimed") is False
    )


def _f1_artifact_setting_valid(value: object) -> bool:
    """Match the producer's resolved v2 artifact-setting surface."""
    if not isinstance(value, Mapping) or any(field not in value for field in (
        "kinematic_token", "Q2", "W", "epsilon_setting",
        "epsilon_filename_token", "phi_setting", "particle_type",
    )):
        return False
    try:
        epsilon_filename = _safe_token(
            value["epsilon_filename_token"], "artifact_epsilon"
        ).lower()
        particle_type = _safe_token(value["particle_type"], "artifact_particle").lower()
        _safe_token(value["kinematic_token"], "artifact_kinematic")
        _safe_token(value["epsilon_setting"], "artifact_epsilon_setting")
        _safe_token(value["phi_setting"], "artifact_phi")
    except ValueError:
        return False
    return particle_type == "kaon" and epsilon_filename in {"lowe", "highe"}


def _method_a_acceptance_contract_metadata(
    path: Path, setting: Mapping[str, str],
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    """Validate the frozen F.1.Fix.5 v2 artifact without importing its builder."""
    metadata: dict[str, Any] = {"metadata_status": "invalid"}
    try:
        payload = _strict_json_payload(path)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return metadata, [{"code": "checkpoint_json_invalid", "detail": "{}: {}".format(type(exc).__name__, exc)}]
    contract = payload.get("contract")
    mismatches = _setting_mismatches(payload.get("setting"), setting)
    artifact_setting_valid = _f1_artifact_setting_valid(payload.get("setting"))
    wrapper_flags = all(payload.get(key) is expected for key, expected in (
        ("non_authoritative", True), ("production_objects_mutated", False),
        ("refinement_applied", False), ("production_application_performed", False),
        ("event_application_performed", False),
    ))
    valid = isinstance(contract, Mapping)
    training_records = contract.get("method_a_training_records") if valid else None
    application_records = contract.get("application_records") if valid else None
    training_summary = contract.get("method_a_training_summary") if valid else None
    application_summary = contract.get("application_summary") if valid else None
    t_edges = contract.get("t_edges") if valid else None
    delta_edges = contract.get("delta_edges") if valid else None
    phi_edges = contract.get("phi_edges") if valid else None
    geometry_valid = all(_strict_edges(edges) for edges in (t_edges, delta_edges, phi_edges))
    required_contract_flags = all(contract.get(key) is expected for key, expected in (
        ("available", True), ("non_authoritative", True),
        ("production_objects_mutated", False), ("refinement_applied", False),
        ("production_application_performed", False),
        ("event_application_performed", False),
        ("method_b_numerical_dependency", False),
        ("future_weight_adjustment_constructed", False),
    )) if isinstance(contract, Mapping) else False
    training_records_valid, training_error = (
        _f1_training_records_valid(training_records, contract, t_edges, delta_edges)
        if geometry_valid and isinstance(contract, Mapping) else (False, "training_geometry_invalid")
    )
    application_records_valid, application_error = (
        _f1_application_records_valid(
            application_records, contract, t_edges, delta_edges, phi_edges,
        ) if geometry_valid and isinstance(contract, Mapping)
        else (False, "application_geometry_invalid")
    )
    unmatched_parent = contract.get("unmatched_parent_cache_identities") if isinstance(contract, Mapping) else None
    unmatched_child = contract.get("unmatched_child_cache_identities") if isinstance(contract, Mapping) else None
    audits_valid = _f1_identity_list(unmatched_parent) and _f1_identity_list(unmatched_child)
    response_audit = training_summary.get("response_threshold_audit") if isinstance(training_summary, Mapping) else None
    training_summary_valid = (
        training_records_valid and _f1_training_audit_valid(response_audit)
        and isinstance(training_summary, Mapping)
        and training_summary == _f1_training_summary(
            training_records, t_edges, delta_edges, response_audit,
        )
    )
    application_summary_valid = (
        application_records_valid and audits_valid and isinstance(application_summary, Mapping)
        and application_summary == _f1_application_summary(
            application_records, len(t_edges) - 1, len(phi_edges) - 1,
            unmatched_parent, unmatched_child,
        )
    )
    fingerprints_valid = False
    if training_records_valid and application_records_valid and isinstance(contract, Mapping):
        child_projection = [{
            "source_label": record["source_label"], "entry_index": record["entry_index"],
            "t_index": record["t_index"], "phi_index": record["phi_index"],
            "phi_low": record["phi_low"], "phi_high": record["phi_high"],
            "phi_status": record["phi_status"],
        } for record in application_records]
        reconstructed_inputs = {
            "schema_version": "pion_hgcer_method_a_acceptance_event_contract/v2",
            "fingerprint_schema_version": "pion_hgcer_method_a_acceptance_event_contract_fingerprint/v2",
            "phase_a_contract_fingerprint": contract.get("phase_a_contract_fingerprint"),
            "phase_a_pion_event_population_fingerprint": contract.get("phase_a_pion_event_population_fingerprint"),
            "method_a_fingerprint": contract.get("method_a_fingerprint"),
            "method_a_event_population_fingerprint": contract.get("method_a_event_population_fingerprint"),
            "part1_config_fingerprint": contract.get("part1_config_fingerprint"),
            "coordinate_fingerprint": contract.get("coordinate_fingerprint"),
            "host_state": contract.get("host_state"),
            "source_target_state": contract.get("source_target_state"),
            "t_edges": t_edges, "delta_edges": delta_edges, "phi_edges": phi_edges,
            "method_a_training_population_fingerprint": _canonical_sha256(training_records),
            "application_population_fingerprint": _canonical_sha256(application_records),
            "acceptance_feature_metadata_fingerprint": _canonical_sha256(_F1_FEATURE_METADATA),
            "application_child_assignment_projection_fingerprint": _canonical_sha256(child_projection),
            "method_a_closure": training_summary.get("by_t_delta") if isinstance(training_summary, Mapping) else None,
            "feature_metadata": _F1_FEATURE_METADATA,
        }
        fingerprints_valid = (
            contract.get("method_a_training_population_fingerprint") == reconstructed_inputs["method_a_training_population_fingerprint"]
            and contract.get("application_population_fingerprint") == reconstructed_inputs["application_population_fingerprint"]
            and contract.get("acceptance_feature_metadata_fingerprint") == reconstructed_inputs["acceptance_feature_metadata_fingerprint"]
            and contract.get("application_child_assignment_projection_fingerprint") == reconstructed_inputs["application_child_assignment_projection_fingerprint"]
            and contract.get("fingerprint_inputs") == reconstructed_inputs
            and contract.get("fingerprint") == _canonical_sha256(reconstructed_inputs)
        )
    provenance_valid = (
        isinstance(contract, Mapping)
        and all(_f1_text(contract.get(field)) for field in (
            "phase_a_contract_fingerprint", "phase_a_pion_event_population_fingerprint",
            "method_a_fingerprint", "method_a_event_population_fingerprint",
            "part1_config_fingerprint", "coordinate_fingerprint", "host_state",
        ))
        and contract.get("source_target_state") == "post_proton_noRF"
    )
    contract_valid = (
        isinstance(contract, Mapping)
        and contract.get("schema_version") == "pion_hgcer_method_a_acceptance_event_contract/v2"
        and contract.get("fingerprint_schema_version") == "pion_hgcer_method_a_acceptance_event_contract_fingerprint/v2"
        and contract.get("status") == "available"
        and contract.get("diagnostic_stage") == "complete"
        and contract.get("reason") is None
        and required_contract_flags
        and contract.get("feature_metadata") == _F1_FEATURE_METADATA
        and provenance_valid and training_records_valid and application_records_valid
        and audits_valid and training_summary_valid and application_summary_valid
        and fingerprints_valid
    )
    metadata.update({
        "schema_version": payload.get("schema_version"),
        "setting": payload.get("setting"),
        "contract_fingerprint": contract.get("fingerprint") if isinstance(contract, Mapping) else None,
        "method_a_training_population_fingerprint": contract.get("method_a_training_population_fingerprint") if isinstance(contract, Mapping) else None,
        "application_population_fingerprint": contract.get("application_population_fingerprint") if isinstance(contract, Mapping) else None,
        "acceptance_feature_metadata_fingerprint": contract.get("acceptance_feature_metadata_fingerprint") if isinstance(contract, Mapping) else None,
        "application_child_assignment_projection_fingerprint": contract.get("application_child_assignment_projection_fingerprint") if isinstance(contract, Mapping) else None,
        "training_summary": training_summary if isinstance(training_summary, Mapping) else None,
        "application_summary": application_summary if isinstance(application_summary, Mapping) else None,
    })
    if (
        payload.get("schema_version") != "pion_hgcer_method_a_acceptance_event_contract_artifact/v2"
        or not wrapper_flags or mismatches or not artifact_setting_valid or not contract_valid
    ):
        metadata["metadata_status"] = "mismatch"
        if mismatches:
            metadata["mismatches"] = mismatches
        detail = training_error or application_error or "method_a_acceptance_contract_invalid"
        return metadata, [{"code": "checkpoint_metadata_mismatch", "detail": detail}]
    metadata["metadata_status"] = "match"
    return metadata, []


_E72_PAGE_IDS = (
    "full_background.e72.meeting_overview",
    "full_background.e72.ab_evidence_summary",
    "full_background.e72.parent_preserving_map_summary",
    "full_background.e72.parent_closure_summary",
)

_F1_PAGE_IDS = (
    "full_background.f1.acceptance_delta_xptar",
    "full_background.f1.acceptance_delta_yptar",
    "full_background.f1.acceptance_xptar_yptar",
    "full_background.f1.acceptance_hgcer_xy",
    "full_background.f1.yield_child_mapping",
)


def _page_manifest_metadata(
    path: Path, setting: Mapping[str, str], pdf_basename: str,
) -> tuple[dict[str, Any], list[dict[str, str]]]:
    """Validate the renderer-owned sidecar before accepting final-page extraction."""
    metadata: dict[str, Any] = {"metadata_status": "invalid"}
    try:
        payload = _strict_json_payload(path)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
        return metadata, [{"code": "checkpoint_json_invalid", "detail": "{}: {}".format(type(exc).__name__, exc)}]
    pages = payload.get("pages")
    failures = payload.get("renderer_failures")
    mismatches = _setting_mismatches(payload.get("setting"), setting)
    terminal = pages[-4:] if isinstance(pages, list) else []
    terminal_valid = len(terminal) == 4 and all(
        isinstance(entry, Mapping)
        and entry.get("page_id") == page_id
        and entry.get("scope") == "setting"
        and entry.get("authoritative") is False
        for entry, page_id in zip(terminal, _E72_PAGE_IDS)
    )
    e72_failure = isinstance(failures, list) and any(
        str(failure).startswith("E.7.2:") for failure in failures
    )
    f1_positions: list[int] = []
    f1_valid = isinstance(pages, list)
    if f1_valid:
        for page_id in _F1_PAGE_IDS:
            positions = [
                index + 1 for index, entry in enumerate(pages)
                if isinstance(entry, Mapping) and entry.get("page_id") == page_id
            ]
            if len(positions) != 1:
                f1_valid = False
                break
            entry = pages[positions[0] - 1]
            if entry.get("scope") != "setting" or entry.get("authoritative") is not False:
                f1_valid = False
                break
            f1_positions.append(positions[0])
        f1_valid = f1_valid and f1_positions == sorted(f1_positions)
    valid = (
        payload.get("schema_version") == "full_background_subtraction_page_manifest/v1"
        and not mismatches
        and payload.get("pdf_basename") == pdf_basename
        and isinstance(pages, list)
        and isinstance(failures, list)
        and terminal_valid
        and f1_valid
        and not e72_failure
    )
    metadata.update({
        "schema_version": payload.get("schema_version"),
        "setting": payload.get("setting"),
        "pdf_basename": payload.get("pdf_basename"),
        "page_count": len(pages) if isinstance(pages, list) else None,
        "f1_page_positions": f1_positions,
        "renderer_failures": failures if isinstance(failures, list) else None,
        "metadata_status": "match" if valid else "mismatch",
    })
    if not valid:
        return metadata, [{"code": "checkpoint_metadata_mismatch", "detail": "full_background_page_manifest_contract_invalid"}]
    return metadata, []


def _format_command_records(records: Sequence[Mapping[str, Any]]) -> str:
    blocks: list[str] = []
    for record in records:
        blocks.extend((
            "$ {}".format(_command_text(record["command"])),
            "returncode: {}".format(record["returncode"]),
            "stdout:",
            record["stdout"].rstrip(),
            "stderr:",
            record["stderr"].rstrip(),
            "",
        ))
    return "\n".join(blocks).rstrip() + "\n"


def collect_source_state(
    repo_root: Path, command_runner: CommandRunner = run_command
) -> tuple[str, Optional[str]]:
    """Capture source identity without changing the repository."""
    records = [
        _run(command_runner, ["git", "rev-parse", "HEAD"], repo_root),
        _run(command_runner, ["git", "rev-parse", "HEAD^"], repo_root),
        _run(command_runner, ["git", "status", "--short"], repo_root),
        _run(command_runner, [sys.executable, "--version"], repo_root),
    ]
    head = records[0]["stdout"].strip() if records[0]["returncode"] == 0 else None
    return _format_command_records(records), head or None


def collect_source_checks(
    repo_root: Path,
    command_runner: CommandRunner = run_command,
    *,
    required_analysis_commit: str = REQUIRED_ANALYSIS_COMMIT,
    allowed_committed_files: Iterable[str] = COMMITTED_RANGE_WHITESPACE_CHECK_FILES,
) -> tuple[str, list[dict[str, Any]]]:
    """Run detached source checks with a narrow committed-range whitespace scope."""
    range_diff_check_command = [
        "git", "diff", "--check", "{}..HEAD".format(required_analysis_commit),
        "--", *tuple(allowed_committed_files),
    ]
    checks = (
        (
            "required_analysis_commit_ancestor",
            [
                "git", "merge-base", "--is-ancestor",
                required_analysis_commit, "HEAD",
            ],
        ),
        (
            "committed_files_after_required_analysis_commit",
            [
                "git", "diff", "--name-only",
                "{}..HEAD".format(required_analysis_commit),
            ],
        ),
        (
            "py_compile",
            [
                sys.executable, "-m", "py_compile",
                "src/cuts/full_background_subtraction_plots.py",
                "src/cuts/rand_sub.py",
                "src/cuts/pion_hgcer_method_a_acceptance_contract.py",
                "testing/test_full_background_subtraction_plots.py",
                "testing/test_pion_hgcer_method_a_acceptance_contract.py",
                "testing/test_pion_hgcer_phase_f_runtime_contract.py",
                "testing/collect_pion_hgcer_validation_bundle.py",
                "testing/test_collect_pion_hgcer_validation_bundle.py",
            ],
        ),
        (
            "full_background_subtraction_plots_unittest",
            [sys.executable, "-m", "unittest", "testing.test_full_background_subtraction_plots"],
        ),
        (
            "method_a_acceptance_contract_unittest",
            [sys.executable, "-m", "unittest", "testing.test_pion_hgcer_method_a_acceptance_contract"],
        ),
        (
            "phase_f_runtime_contract_unittest",
            [sys.executable, "-m", "unittest", "testing.test_pion_hgcer_phase_f_runtime_contract"],
        ),
        (
            "validation_bundle_collector_unittest",
            [
                sys.executable, "-m", "unittest",
                "testing.test_collect_pion_hgcer_validation_bundle",
            ],
        ),
        ("git_diff_check", ["git", "diff", "--check"]),
        (
            "git_diff_check_required_analysis_commit_range",
            range_diff_check_command,
        ),
    )
    records: list[dict[str, Any]] = []
    for name, command in checks:
        record = _run(command_runner, command, repo_root)
        record["name"] = name
        records.append(record)
    return _format_command_records(records), records


def _committed_identity(
    source_checks: Sequence[Mapping[str, Any]],
    allowed_committed_files: Iterable[str] = ALLOWED_COMMITTED_FILES,
    allowed_non_analysis_path_prefixes: Iterable[str] = ALLOWED_NON_ANALYSIS_PATH_PREFIXES,
) -> tuple[bool, list[str], list[str]]:
    """Return frozen-base ancestry plus paths outside the narrow review rule."""
    by_name = {str(record.get("name")): record for record in source_checks}
    ancestry = by_name.get("required_analysis_commit_ancestor", {})
    diff = by_name.get("committed_files_after_required_analysis_commit", {})
    is_ancestor = int(ancestry.get("returncode", 127)) == 0
    if int(diff.get("returncode", 127)) != 0:
        return is_ancestor, [], []
    committed_files = sorted({
        line.strip() for line in str(diff.get("stdout", "")).splitlines()
        if line.strip()
    })
    allowed = frozenset(allowed_committed_files)
    allowed_prefixes = tuple(allowed_non_analysis_path_prefixes)
    unexpected = [
        path for path in committed_files
        if (
            path not in allowed
            and not any(path.startswith(prefix) for prefix in allowed_prefixes)
        )
    ]
    return is_ancestor, committed_files, unexpected


def _archive_json(archive: zipfile.ZipFile, archive_path: str, payload: Mapping[str, Any]) -> None:
    archive.writestr(
        archive_path,
        json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False) + "\n",
    )


def _validate_output_path(output_path: Path, source_paths: Sequence[Path]) -> None:
    if output_path.exists():
        raise ValueError("output_path_already_exists")
    if not output_path.parent.is_dir():
        raise ValueError("output_parent_missing")
    resolved_output = output_path.resolve()
    if resolved_output in {source.resolve() for source in source_paths}:
        raise ValueError("output_path_is_source_artifact")


def resolve_cli_output_path(output: Union[Path, str]) -> str:
    """Resolve a collector CLI ZIP into the fixed Globus transfer directory."""
    raw = os.fspath(output)
    if not isinstance(raw, str) or not raw or raw != raw.strip():
        raise ValueError("cli_output_path_invalid")
    candidate = PurePosixPath(raw)
    transfer = PurePosixPath(GLOBUS_TRANSFER_DIRECTORY)
    if candidate.is_absolute():
        if candidate.parent != transfer:
            raise ValueError("cli_output_path_not_in_globus_transfer_directory")
    elif raw != candidate.name or "/" in raw or "\\" in raw:
        raise ValueError("cli_output_path_must_be_basename_or_globus_absolute")
    if candidate.name in {"", ".", ".."} or candidate.suffix != ".zip":
        raise ValueError("cli_output_path_must_be_zip")
    return str(transfer / candidate.name)


def _generic_artifact_path(
    source_root: Path, declaration: Mapping[str, Any], *, phi: str,
    kinematic: str, epsilon: str,
) -> Path:
    return source_root / _format_profile_basename(
        str(declaration["basename_template"]), phi, kinematic, epsilon,
    )


@contextmanager
def _generic_zip_stage(output_path: Path, parent_state=None):
    """Publish an owned, closed stage by an exclusive same-directory link."""
    parent, parent_stat = (parent_state if parent_state is not None else
                           (output_path.parent.resolve(strict=True), output_path.parent.stat()))
    leaf = output_path.name
    temporary = ".kaonlt-validation-review-" + secrets.token_hex(16) + ".zip"
    directory = None
    with ExitStack() as stack:
        if os.name != "nt":
            directory = os.open(parent, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
            stack.callback(os.close, directory)
            if not os.path.samestat(os.fstat(directory), parent_stat):
                raise ValueError("generic_zip_parent_changed")
        stage = parent / temporary if directory is None else temporary
        final = parent / leaf if directory is None else leaf
        options = {} if directory is None else {"dir_fd": directory}

        def observe(path):
            return os.stat(path, follow_symlinks=False, **options)

        def guard_parent():
            if (output_path.parent.resolve(strict=True) != parent
                    or not os.path.samestat(parent.stat(), parent_stat)):
                raise ValueError("generic_zip_parent_changed")

        guard_parent()
        fd = os.open(stage, os.O_RDWR | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0), 0o600, **options)
        writer = stack.enter_context(os.fdopen(fd, "w+b"))
        original = observe(stage)
        published = False
        try:
            if not stat.S_ISREG(original.st_mode) or (
                    os.name != "nt" and not os.path.samestat(original, os.fstat(fd))):
                raise ValueError("generic_zip_staging_changed")
            yield writer
            writer.flush()
            os.fsync(fd)
            written = observe(stage)
            if (not os.path.samestat(written, original) or written.st_nlink != 1
                    or written.st_size != os.fstat(fd).st_size):
                raise ValueError("generic_zip_staging_changed")
            if directory is not None:
                original_fd = os.dup(fd)
                stack.callback(os.close, original_fd)
            writer.close()
            guard_parent()
            if observe(stage) != written:
                raise ValueError("generic_zip_staging_changed")
            try:
                if directory is None:
                    os.link(stage, final)
                else:
                    # Linux linkat follows this descriptor alias to the exact
                    # open inode even if someone replaces the staging name.
                    os.link("/proc/self/fd/" + str(original_fd), final,
                            dst_dir_fd=directory, follow_symlinks=True)
            except FileExistsError:
                raise ValueError("output_path_already_exists") from None
            except (OSError, NotImplementedError):
                raise ValueError("generic_zip_exclusive_publication_failed") from None
            published = True
            try:
                guard_parent()
                if not os.path.samestat(observe(final), original):
                    raise ValueError("generic_zip_published_identity_changed")
            except OSError:
                raise ValueError("generic_zip_published_identity_unavailable") from None
        finally:
            writer.close()
            try:
                if directory is None:
                    guard_parent()
                if os.path.samestat(observe(stage), original):
                    os.unlink(stage, **options)
                elif published:
                    raise ValueError("generic_zip_published_staging_cleanup_failed")
            except (OSError, ValueError):
                if published:
                    raise ValueError("generic_zip_published_staging_cleanup_failed") from None


def _collect_generic_validation_bundle(
    *, profile: Mapping[str, Any], profile_path: Optional[Union[Path, str]],
    outdir: Union[Path, str], kinematic: str, output: Union[Path, str],
    selected: Sequence[tuple[str, str]], repo_root: Optional[Union[Path, str]],
    command_runner: CommandRunner,
) -> dict[str, Any]:
    """Collect profile-declared evidence without phase-specific validation."""
    source_root = Path(outdir).expanduser()
    output_path = Path(output).expanduser()
    if not output_path.is_absolute():
        output_path = Path.cwd() / output_path
    # Resolve the parent for custody checks while retaining the final lexical leaf.
    if os.path.lexists(output_path):
        raise ValueError("output_path_already_exists")
    parent = output_path.parent.resolve(strict=True)
    parent_state = (parent, parent.stat())
    artifacts = profile["artifacts"]
    global_declarations = artifacts["global"]
    setting_declarations = artifacts["settings"]
    source_paths = [
        _generic_artifact_path(
            source_root, declaration, phi="global", kinematic=kinematic, epsilon="global",
        )
        for declaration in global_declarations
    ]
    for phi, epsilon in selected:
        source_paths.extend(
            _generic_artifact_path(
                source_root, declaration, phi=phi, kinematic=kinematic, epsilon=epsilon,
            )
            for declaration in setting_declarations
        )
    _validate_output_path(output_path, source_paths)
    repository = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[1]
    repository = repository.resolve()
    source_state_text, git_head = collect_source_state(repository, command_runner)
    source_identity = profile["source_identity"]
    required_analysis_commit = source_identity["required_analysis_commit"]
    allowed_committed_files = source_identity["allowed_committed_files"]
    allowed_non_analysis_path_prefixes = source_identity["allowed_non_analysis_path_prefixes"]
    source_checks_text, source_checks = collect_source_checks(
        repository,
        command_runner,
        required_analysis_commit=required_analysis_commit,
        allowed_committed_files=allowed_committed_files,
    )
    issues: list[dict[str, Any]] = []
    for check in source_checks:
        if check["returncode"] != 0:
            _issue(issues, "source_check_failed", artifact=check["name"], detail="returncode={}".format(check["returncode"]))
    required_analysis_commit_is_ancestor, committed_files, unexpected_committed_files = (
        _committed_identity(
            source_checks, allowed_committed_files, allowed_non_analysis_path_prefixes,
        )
    )
    if not required_analysis_commit_is_ancestor:
        _issue(
            issues, "required_analysis_commit_not_present",
            artifact="required_analysis_commit_ancestor", detail=required_analysis_commit,
        )
    if unexpected_committed_files:
        _issue(
            issues, "unexpected_committed_files_after_required_analysis_commit",
            artifact="committed_files_after_required_analysis_commit",
            detail=json.dumps(unexpected_committed_files, sort_keys=True),
        )
    manifest: dict[str, Any] = {
        "schema_version": COLLECTOR_SCHEMA_VERSION,
        "validation_profile": profile["validation_profile"],
        "validation_profile_source": os.fspath(
            (DEFAULT_PROFILE_PATH if profile_path is None else Path(profile_path)).resolve()
        ),
        "generated_at_utc": _datetime.datetime.now(_datetime.timezone.utc).isoformat().replace("+00:00", "Z"),
        "git_head": git_head,
        "required_analysis_commit": required_analysis_commit,
        "required_analysis_commit_is_ancestor": required_analysis_commit_is_ancestor,
        "allowed_committed_files": sorted(allowed_committed_files),
        "allowed_non_analysis_path_prefixes": sorted(allowed_non_analysis_path_prefixes),
        "committed_files_after_required_analysis_commit": committed_files,
        "unexpected_committed_files_after_required_analysis_commit": unexpected_committed_files,
        "requested_kinematic": kinematic,
        "requested_settings": [{"phi": phi, "epsilon": epsilon} for phi, epsilon in selected],
        "global_artifacts": {},
        "settings": [],
        "source_checks": source_checks,
        "errors": issues,
        "complete": False,
    }

    with ExitStack() as cleanup:
        staged = cleanup.enter_context(_generic_zip_stage(output_path, parent_state))
        archive = zipfile.ZipFile(staged, "w", compression=zipfile.ZIP_DEFLATED)
        cleanup.callback(archive.close)

        def record_artifact(
            container: dict[str, Any], declaration: Mapping[str, Any], path: Path,
            archive_path: str, setting: Optional[Mapping[str, str]],
        ) -> None:
            key = str(declaration["key"])
            record = _source_artifact(path, archive_path, key)
            container[key] = record
            required = bool(declaration["required"])
            if record["status"] != "exists":
                if required:
                    code = "missing_source_artifact" if record["status"] == "missing" else "source_artifact_unreadable"
                    _issue(issues, code, setting=setting, artifact=key, detail=record.get("error"))
                return
            try:
                source_bytes = path.read_bytes()
            except OSError as exc:
                record.update({"status": "unreadable", "error": "{}: {}".format(type(exc).__name__, exc)})
                if required:
                    _issue(issues, "source_artifact_unreadable", setting=setting, artifact=key, detail=record["error"])
                return
            archive.writestr(archive_path, source_bytes)
            if declaration["kind"] == "json":
                try:
                    _strict_json_payload(path)
                except (OSError, UnicodeDecodeError, json.JSONDecodeError, ValueError) as exc:
                    record.update({
                        "status": "invalid",
                        "json_status": "invalid",
                        "error": "{}: {}".format(type(exc).__name__, exc),
                    })
                    if required:
                        _issue(issues, "source_artifact_json_invalid", setting=setting, artifact=key, detail=record["error"])
                else:
                    record["json_status"] = "valid"

        archive.writestr("global/", b"")
        for declaration in global_declarations:
            path = _generic_artifact_path(
                source_root, declaration, phi="global", kinematic=kinematic, epsilon="global",
            )
            record_artifact(
                manifest["global_artifacts"], declaration, path, "global/{}".format(path.name), None,
            )
        for phi, epsilon in selected:
            setting = {"phi": phi, "epsilon": epsilon, "kinematic": kinematic}
            directory = "{}_{}".format(phi, epsilon)
            archive.writestr(directory + "/", b"")
            setting_manifest: dict[str, Any] = {
                "phi": phi, "epsilon": epsilon, "kinematic": kinematic, "artifacts": {},
            }
            for declaration in setting_declarations:
                path = _generic_artifact_path(
                    source_root, declaration, phi=phi, kinematic=kinematic, epsilon=epsilon,
                )
                record_artifact(
                    setting_manifest["artifacts"], declaration, path,
                    "{}/{}".format(directory, path.name), setting,
                )
            manifest["settings"].append(setting_manifest)

        manifest["complete"] = not issues
        _archive_json(archive, "manifest.json", manifest)
        archive.writestr("source_state.txt", source_state_text)
        archive.writestr("source_checks.txt", source_checks_text)
        archive.close()
    return {
        "output_path": os.fspath(output_path),
        "returncode": 0 if manifest["complete"] else 1,
        "manifest": manifest,
    }


def collect_validation_bundle(
    *,
    outdir: Union[Path, str],
    kinematic: str,
    output: Union[Path, str],
    phi: Optional[str] = None,
    epsilon: Optional[str] = None,
    profile_path: Optional[Union[Path, str]] = None,
    repo_root: Optional[Union[Path, str]] = None,
    pdf_backends: Optional[Sequence[PdfBackend]] = None,
    command_runner: CommandRunner = run_command,
) -> dict[str, Any]:
    """Create a best-effort bundle and return its manifest/result status."""
    profile = load_validation_profile(profile_path)
    selected = resolve_settings(phi, epsilon, profile)
    kinematic = _safe_token(kinematic, "kinematic")
    if profile["collection_mode"] == _GENERIC_COLLECTION_MODE:
        return _collect_generic_validation_bundle(
            profile=profile, profile_path=profile_path, outdir=outdir,
            kinematic=kinematic, output=output, selected=selected,
            repo_root=repo_root, command_runner=command_runner,
        )
    source_root = Path(outdir).expanduser()
    output_path = Path(output).expanduser()
    if not output_path.is_absolute():
        output_path = Path.cwd() / output_path
    output_path = output_path.resolve()
    source_paths = []
    for selected_phi, selected_epsilon in selected:
        source_paths.extend((
            source_root / checkpoint_basename(
                selected_phi, kinematic, selected_epsilon, profile
            ),
            source_root / phase_d_checkpoint_basename(
                selected_phi, kinematic, selected_epsilon, profile
            ),
            source_root / parent_preserving_correction_basename(
                selected_phi, kinematic, selected_epsilon, profile
            ),
            source_root / method_a_acceptance_contract_basename(
                selected_phi, kinematic, selected_epsilon, profile
            ),
            source_root / full_background_subtraction_basename(
                selected_phi, kinematic, selected_epsilon, profile
            ),
            source_root / full_background_page_manifest_basename(
                selected_phi, kinematic, selected_epsilon, profile
            ),
        ))
    _validate_output_path(output_path, source_paths)
    repository = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[1]
    repository = repository.resolve()
    backends = list(discover_pdf_backends() if pdf_backends is None else pdf_backends)
    source_state_text, git_head = collect_source_state(repository, command_runner)
    source_identity = profile["source_identity"]
    required_analysis_commit = source_identity["required_analysis_commit"]
    allowed_committed_files = source_identity["allowed_committed_files"]
    allowed_non_analysis_path_prefixes = source_identity["allowed_non_analysis_path_prefixes"]
    source_checks_text, source_checks = collect_source_checks(
        repository,
        command_runner,
        required_analysis_commit=required_analysis_commit,
        allowed_committed_files=allowed_committed_files,
    )
    issues: list[dict[str, Any]] = []
    for check in source_checks:
        if check["returncode"] != 0:
            _issue(issues, "source_check_failed", artifact=check["name"], detail="returncode={}".format(check["returncode"]))
    required_analysis_commit_is_ancestor, committed_files, unexpected_committed_files = (
        _committed_identity(
            source_checks,
            allowed_committed_files,
            allowed_non_analysis_path_prefixes,
        )
    )
    if not required_analysis_commit_is_ancestor:
        _issue(
            issues,
            "required_analysis_commit_not_present",
            artifact="required_analysis_commit_ancestor",
            detail=required_analysis_commit,
        )
    if unexpected_committed_files:
        _issue(
            issues,
            "unexpected_committed_files_after_required_analysis_commit",
            artifact="committed_files_after_required_analysis_commit",
            detail=json.dumps(unexpected_committed_files, sort_keys=True),
        )

    manifest: dict[str, Any] = {
        "schema_version": COLLECTOR_SCHEMA_VERSION,
        "validation_profile": profile["validation_profile"],
        "validation_profile_source": os.fspath(
            (DEFAULT_PROFILE_PATH if profile_path is None else Path(profile_path)).resolve()
        ),
        "generated_at_utc": _datetime.datetime.now(_datetime.timezone.utc).isoformat().replace("+00:00", "Z"),
        "git_head": git_head,
        "required_analysis_commit": required_analysis_commit,
        "required_analysis_commit_is_ancestor": required_analysis_commit_is_ancestor,
        "allowed_committed_files": sorted(allowed_committed_files),
        "allowed_non_analysis_path_prefixes": sorted(allowed_non_analysis_path_prefixes),
        "committed_files_after_required_analysis_commit": committed_files,
        "unexpected_committed_files_after_required_analysis_commit": unexpected_committed_files,
        "requested_kinematic": kinematic,
        "requested_settings": [
            {"phi": selected_phi, "epsilon": selected_epsilon}
            for selected_phi, selected_epsilon in selected
        ],
        "settings": [],
        "f1_aggregate_summary": [],
        "source_checks": source_checks,
        "errors": issues,
        "complete": False,
    }

    staging_descriptor, staging_name = tempfile.mkstemp(
        prefix=".kaonlt-e7-review-", suffix=".zip", dir=output_path.parent
    )
    os.close(staging_descriptor)
    staging_path = Path(staging_name)
    with ExitStack() as cleanup:
        cleanup.callback(staging_path.unlink, missing_ok=True)
        archive = zipfile.ZipFile(staging_path, "w", compression=zipfile.ZIP_DEFLATED)
        cleanup.callback(archive.close)
        def record_json_artifact(
            setting_manifest: dict[str, Any], setting: Mapping[str, str],
            key: str, path: Path, validator: Callable[[Path, Mapping[str, str]], tuple[dict[str, Any], list[dict[str, str]]]],
            directory: str,
        ) -> bool:
            archive_path = "{}/{}".format(directory, path.name)
            record = _source_artifact(path, archive_path, key)
            setting_manifest["artifacts"][key] = record
            if record["status"] != "exists":
                code = "missing_source_artifact" if record["status"] == "missing" else "source_artifact_unreadable"
                _issue(issues, code, setting=setting, artifact=key, detail=record.get("error"))
                setting_manifest["errors"].append(code)
                return False
            archive.writestr(archive_path, path.read_bytes())
            metadata, metadata_errors = validator(path, setting)
            record["metadata"] = metadata
            for error in metadata_errors:
                _issue(issues, error["code"], setting=setting, artifact=key, detail=error["detail"])
                setting_manifest["errors"].append(error["code"])
            return not metadata_errors

        for selected_phi, selected_epsilon in selected:
            setting = {"phi": selected_phi, "epsilon": selected_epsilon, "kinematic": kinematic}
            directory = "{}_{}".format(selected_phi, selected_epsilon)
            archive.writestr(directory + "/", b"")
            checkpoint_path = source_root / checkpoint_basename(
                selected_phi, kinematic, selected_epsilon, profile
            )
            phase_d_path = source_root / phase_d_checkpoint_basename(
                selected_phi, kinematic, selected_epsilon, profile
            )
            correction_path = source_root / parent_preserving_correction_basename(
                selected_phi, kinematic, selected_epsilon, profile
            )
            acceptance_path = source_root / method_a_acceptance_contract_basename(
                selected_phi, kinematic, selected_epsilon, profile
            )
            full_background_path = source_root / full_background_subtraction_basename(
                selected_phi, kinematic, selected_epsilon, profile
            )
            page_manifest_path = source_root / full_background_page_manifest_basename(
                selected_phi, kinematic, selected_epsilon, profile
            )
            slim_archive = "{}/{}".format(
                directory, meeting_summary_basename(
                    selected_phi, kinematic, selected_epsilon, profile
                )
            )
            f1_slim_archive = "{}/{}".format(
                directory, f1_acceptance_summary_basename(
                    selected_phi, kinematic, selected_epsilon, profile
                )
            )
            setting_manifest: dict[str, Any] = {
                "phi": selected_phi,
                "epsilon": selected_epsilon,
                "kinematic": kinematic,
                "artifacts": {},
                "errors": [],
            }

            record_json_artifact(
                setting_manifest, setting, "phase_c_checkpoint", checkpoint_path,
                _checkpoint_metadata, directory,
            )
            record_json_artifact(
                setting_manifest, setting, "phase_d_checkpoint", phase_d_path,
                _phase_d_metadata, directory,
            )
            record_json_artifact(
                setting_manifest, setting, "parent_preserving_correction", correction_path,
                _parent_preserving_metadata, directory,
            )
            record_json_artifact(
                setting_manifest, setting, "method_a_acceptance_contract", acceptance_path,
                _method_a_acceptance_contract_metadata, directory,
            )
            f1_metadata = setting_manifest["artifacts"]["method_a_acceptance_contract"].get("metadata", {})
            if (
                isinstance(f1_metadata.get("training_summary"), Mapping)
                and isinstance(f1_metadata.get("application_summary"), Mapping)
            ):
                manifest["f1_aggregate_summary"].append({
                    "phi": selected_phi,
                    "epsilon": selected_epsilon,
                    "training_summary": f1_metadata["training_summary"],
                    "application_summary": f1_metadata["application_summary"],
                })
            page_manifest_valid = record_json_artifact(
                setting_manifest, setting, "full_background_page_manifest", page_manifest_path,
                lambda path, selected_setting: _page_manifest_metadata(
                    path, selected_setting, full_background_path.name,
                ), directory,
            )

            full_background = _source_artifact(
                full_background_path, None, "full_background_subtraction_pdf"
            )
            setting_manifest["artifacts"]["full_background_subtraction_pdf"] = full_background
            meeting_summary: dict[str, Any] = {
                "artifact": "meeting_summary_pdf",
                "archive_path": slim_archive,
                "status": "unavailable",
                "byte_size": None,
                "sha256": None,
            }
            setting_manifest["artifacts"]["meeting_summary_pdf"] = meeting_summary
            f1_summary: dict[str, Any] = {
                "artifact": "f1_acceptance_summary_pdf",
                "archive_path": f1_slim_archive,
                "status": "unavailable",
                "byte_size": None,
                "sha256": None,
            }
            setting_manifest["artifacts"]["f1_acceptance_summary_pdf"] = f1_summary
            if full_background["status"] != "exists":
                code = (
                    "missing_source_artifact"
                    if full_background["status"] == "missing"
                    else "source_artifact_unreadable"
                )
                _issue(
                    issues, code, setting=setting,
                    artifact="full_background_subtraction_pdf",
                    detail=full_background.get("error"),
                )
                setting_manifest["errors"].append(code)
            elif not page_manifest_valid:
                meeting_summary["error"] = "full_background_page_manifest_invalid"
                f1_summary["error"] = "full_background_page_manifest_invalid"
            else:
                page_manifest_record = setting_manifest["artifacts"]["full_background_page_manifest"]
                expected_page_count = page_manifest_record["metadata"]["page_count"]
                e72_pages = list(range(expected_page_count - len(_E72_PAGE_IDS) + 1, expected_page_count + 1))
                f1_pages = page_manifest_record["metadata"]["f1_page_positions"]
                selections = (
                    ("meeting_summary_pdf", meeting_summary, slim_archive, e72_pages),
                    ("f1_acceptance_summary_pdf", f1_summary, f1_slim_archive, f1_pages),
                )
                extractions: dict[str, Mapping[str, Any]] = {}
                page_count_mismatch = False
                for artifact_key, summary_record, archive_path, pages in selections:
                    extraction = extract_pdf_pages(
                        full_background_path,
                        backends=backends,
                        command_runner=command_runner,
                        page_selection={"kind": "explicit_pages", "pages": pages},
                    )
                    extractions[artifact_key] = extraction
                    if extraction.get("page_count") is not None:
                        full_background["original_page_count"] = extraction["page_count"]
                    if extraction.get("available") and extraction["page_count"] != expected_page_count:
                        page_count_mismatch = True
                        summary_record["error"] = "full_background_page_count_mismatch"
                        extraction = dict(extraction)
                        extraction["available"] = False
                        extraction["error_code"] = "checkpoint_metadata_mismatch"
                        extraction.pop("payload", None)
                        extractions[artifact_key] = extraction
                    if extraction.get("available"):
                        slim_payload = extraction["payload"]
                        archive.writestr(archive_path, slim_payload)
                        summary_record.update({
                            "status": "exists",
                            "byte_size": len(slim_payload),
                            "sha256": sha256_bytes(slim_payload),
                            "backend": extraction["backend"],
                            "backend_identity": extraction["backend_identity"],
                            "source_pages": extraction["pages"],
                        })
                    else:
                        summary_record["error"] = extraction.get("error_code")
                        error_code = extraction.get("error_code")
                        if error_code and error_code != "checkpoint_metadata_mismatch":
                            _issue(issues, error_code, setting=setting, artifact=artifact_key)
                            setting_manifest["errors"].append(error_code)
                full_background["extraction_attempts"] = {
                    key: extraction.get("attempts", []) for key, extraction in extractions.items()
                }
                full_background["extracted_pages"] = {
                    key: extraction.get("pages", []) for key, extraction in extractions.items()
                }
                if page_count_mismatch:
                    full_background["extraction_error"] = "checkpoint_metadata_mismatch"
                    _issue(
                        issues, "checkpoint_metadata_mismatch", setting=setting,
                        artifact="full_background_subtraction_pdf",
                        detail="source PDF page count does not match renderer page manifest",
                    )
                    setting_manifest["errors"].append("checkpoint_metadata_mismatch")
            manifest["settings"].append(setting_manifest)

        manifest["complete"] = not issues
        _archive_json(archive, "manifest.json", manifest)
        archive.writestr("source_state.txt", source_state_text)
        archive.writestr("source_checks.txt", source_checks_text)
        archive.close()
        if output_path.exists():
            raise ValueError("output_path_already_exists")
        os.replace(staging_path, output_path)
        cleanup.pop_all()

    return {
        "output_path": os.fspath(output_path),
        "returncode": 0 if manifest["complete"] else 1,
        "manifest": manifest,
    }


def build_argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, help="directory containing existing analysis artifacts")
    parser.add_argument("--kinematic", required=True, help="kinematic filename token, for example Q4p4W2p74")
    parser.add_argument("--output", required=True, help="new ZIP basename or absolute path in the Globus transfer directory")
    parser.add_argument("--phi", help="optional profile setting override")
    parser.add_argument("--epsilon", help="optional profile epsilon override")
    parser.add_argument(
        "--profile",
        help="optional JSON bundle profile; defaults to the shipped profile",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    arguments = build_argument_parser().parse_args(argv)
    try:
        output = resolve_cli_output_path(arguments.output)
        result = collect_validation_bundle(
            outdir=arguments.outdir,
            kinematic=arguments.kinematic,
            output=output,
            phi=arguments.phi,
            epsilon=arguments.epsilon,
            profile_path=arguments.profile,
        )
    except ValueError as exc:
        print("collector configuration error: {}".format(exc), file=sys.stderr)
        return 2
    print("wrote {}".format(result["output_path"]))
    summaries = result["manifest"].get("f1_aggregate_summary", [])
    if summaries:
        total_records = sum(
            int(entry["application_summary"].get("phase_a_record_count", 0))
            for entry in summaries if isinstance(entry.get("application_summary"), Mapping)
        )
        print(
            "F.1 acceptance review: {} setting(s), {} frozen pion records".format(
                len(summaries), total_records,
            )
        )
    if result["returncode"]:
        codes = sorted({entry["code"] for entry in result["manifest"]["errors"]})
        print(
            "bundle completed with validation/collection issues: {}; see manifest.json".format(
                ", ".join(codes)
            ),
            file=sys.stderr,
        )
    return int(result["returncode"])


if __name__ == "__main__":
    raise SystemExit(main())
