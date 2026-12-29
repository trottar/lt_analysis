#!/usr/bin/env python3
"""Own one private Q4p4W2p74 Left/low combined-input reader comparison.

The private JSON specifies schema, published_commit, combined_dir, skim_dir,
charge_skim_dir, volatile_dir, strace, runtime_roots, python_paths,
library_paths and limits. Directories and the tracer are absolute paths.
Installations and approved runtime roots are read-only. Limits are
memory_bytes, max_file_bytes, max_entries, max_row_bytes and timeout_seconds.
The selected run lists, PID logs and calibration filenames come from the
reviewed callers. This owner requires a Linux kernel with Landlock ABI 3 or
later and an existing unprivileged strace. It never installs either facility.
"""

import argparse
import ctypes
import errno
import hashlib
import os
from pathlib import Path
import re
import shutil
import signal
import stat
import subprocess
import sys
import uuid
import zipfile

from check_combined_root_equivalence import (
    FORMAT, MAX_EVIDENCE_BYTES, PINS, ROLES, check_observations, check_zip, decode,
)
from combined_root_equivalence import (
    charge_records, digest, encode, file_identity, observe, read_cohort, require, timing_records,
)


REPO = Path(__file__).resolve().parents[1]
OWNER = Path(__file__).resolve()
KINEMATICS = "Q4p4W2p74_lowe"
ANATYPE = "Kaon"
ANALYSIS_LEAF = f"{ANATYPE}LT"
EFFICIENCY = "coin_production_coin_efficiency_data_2026_04_23.csv"
PROFILE = "input/kaon/joint_d_q4p4_colleague_profile.json"
MERGER = "src/setup/mergeRootFiles.py"
MERGER_BLOB = "3d5b3deea918cc96819df584ee8d378f05a2b43b"
SOURCE_PATHS = (
    "testing/run_combined_root_equivalence.py", "testing/combined_root_equivalence.py",
    "testing/check_combined_root_equivalence.py", "testing/test_combined_root_equivalence.py",
    "run_Prod_Analysis.sh", PROFILE, "src", "farm_env",
)
LIMIT_FIELDS = {"memory_bytes", "max_file_bytes", "max_entries", "max_row_bytes", "timeout_seconds"}
GIT_ENV = {"GIT_OPTIONAL_LOCKS": "0", "GIT_TERMINAL_PROMPT": "0",
           "GIT_SSH_COMMAND": "ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -o UpdateHostKeys=no"}


def below(path, directory):
    return path == directory or directory in path.parents


def git(*arguments):
    result = subprocess.run(["git", "-c", "diff.autoRefreshIndex=false", *arguments], cwd=REPO,
                            env={**os.environ, **GIT_ENV}, capture_output=True, timeout=20, check=False)
    require(result.returncode == 0, f"checkout Git observation failed: {arguments[0]}")
    return result.stdout


def checkout():
    index = Path(os.fsdecode(git("rev-parse", "--git-path", "index").strip()))
    changes = git("status", "--porcelain=v1", "--untracked-files=all", "-z", "--no-renames")
    pending = {}
    for item in changes.split(b"\0"):
        if item:
            name = os.fsdecode(item[3:])
            path = REPO / name
            if path.is_symlink():
                pending[name] = {"link": os.readlink(path)}
            elif path.is_file():
                pending[name] = file_identity(path)
            else:
                pending[name] = None
    return {"branch": git("branch", "--show-current").decode().strip(),
            "head": git("rev-parse", "HEAD").decode().strip(),
            "tracking": git("rev-parse", "refs/remotes/origin/test").decode().strip(),
            "index": file_identity(REPO / index), "pending": pending,
            "status": hashlib.sha256(changes).hexdigest(),
            "staged": hashlib.sha256(git("diff", "--cached", "--raw", "-z")).hexdigest()}


def reviewed_source(commit):
    tree = git("ls-tree", "-rz", commit, "--", *SOURCE_PATHS)
    entries = {}
    for record in tree.split(b"\0"):
        if not record:
            continue
        metadata, filename = record.split(b"\t", 1)
        mode, kind, blob = metadata.decode().split()
        name = os.fsdecode(filename)
        if name not in SOURCE_PATHS and not name.endswith(".py"):
            continue
        path = REPO / name
        require(kind == "blob" and mode in ("100644", "100755") and path.resolve(strict=True) == path,
                f"unapproved reviewed source layout: {name}")
        raw = path.read_bytes()
        calculated = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
        require(calculated == blob, f"reviewed source differs from published blob: {name}")
        entries[name] = file_identity(path)
    require(all(name in entries for name in SOURCE_PATHS if name not in ("src", "farm_env"))
            and git("rev-parse", f"{commit}:{MERGER}").decode().strip() == MERGER_BLOB
            and entries[PROFILE]["sha256"] == PINS["profile"], "frozen source or 5F owner is missing")
    return entries


def directory(value, label, *, aliases=False):
    path = Path(value)
    require(path.is_absolute() and ".." not in path.parts, f"relative or ambiguous directory: {label}")
    resolved = path.resolve(strict=True)
    require(resolved.is_dir() and (aliases or resolved == path), f"unsafe directory alias or kind: {label}")
    return resolved


def named_file(path, base, label, *, optional=False):
    path = Path(path)
    if optional and not os.path.lexists(path):
        return None
    resolved = path.resolve(strict=True)
    require(resolved.is_file() and below(resolved, base), f"file escapes its approved input role: {label}")
    return resolved


def validate_request(config):
    require(set(config) == {"schema", "published_commit", "combined_dir", "volatile_dir", "skim_dir", "charge_skim_dir",
                           "runtime_roots", "python_paths", "library_paths", "strace", "limits"}
            and config["schema"] == FORMAT and isinstance(config["published_commit"], str)
            and re.fullmatch(r"[0-9a-f]{40}", config["published_commit"]), "invalid private specification fields")
    limits = config["limits"]
    require(set(limits) == LIMIT_FIELDS and all(type(value) is int and value > 0 for value in limits.values())
            and limits["max_row_bytes"] <= min(limits["memory_bytes"], 64 * 1024 * 1024)
            and limits["max_file_bytes"] >= MAX_EVIDENCE_BYTES
            and limits["timeout_seconds"] <= 24 * 60 * 60, "invalid resource limits")
    for label in ("runtime_roots", "python_paths", "library_paths"):
        require(isinstance(config[label], list) and all(isinstance(value, str) for value in config[label])
                and len(set(config[label])) == len(config[label]), f"invalid path list: {label}")
    return config


def installed_paths():
    sys.path.insert(0, str(REPO))
    from farm_env.ltsep_paths import create_ltsep_root

    callers = {"reader": ("src/cuts/rand_sub.py", "Plot_LTSep"),
               "normalization": ("src/normalize/get_eff_charge.py", "Plot_LTSep"),
               "charge": ("src/setup/findEffectiveCharge.py",),
               "efficiency": ("src/setup/getDataTable.py",),
               "sum": ("src/setup/calcTotalEffectiveCharge.py",)}
    results = {}
    for label, (name, *mode) in callers.items():
        root = create_ltsep_root(str(REPO / name), *mode)
        results[label] = {field: str(getattr(root, field)) for field in
                          ("ANATYPE", "LTANAPATH", "UTILPATH", "VOLATILEPATH", "OUTPATH", "SKIMPATH")}
    import ltsep
    package = Path(ltsep.__file__).resolve(strict=True).parent
    return results, package


def validate_kaon_callers(resolved):
    require(all(item["ANATYPE"] == ANATYPE and Path(item["LTANAPATH"]).resolve() == REPO
                for item in resolved.values()), "installed ltsep caller points away from this Kaon checkout")


def cohort_paths(utilpath):
    root = Path(utilpath) / "run_list" / ANALYSIS_LEAF
    name = "Q4p4W2p74left_lowe"
    return {"data": root / name, "dummy": root / (name + "_dummy")}


def context():
    return {"kinematics": KINEMATICS.split("_"), "Q2": "4p4", "W": "2p74", "EPSSET": "low", "EPSVAL": "0.4805",
            "ParticleType": "kaon", "OutFilename": f"FullAnalysis_{KINEMATICS}",
            "InDATAFilename": f"Analysed_Data_{KINEMATICS}", "InDUMMYFilename": f"Analysed_Dummy_{KINEMATICS}",
            "joint_d_selection": {"estimator": "joint_d", "profile": "colleague_q4p4",
                                  "draws": 128, "seed": 202612040701, "rosenbluth_mode": "traditional"}}


def add_source_paths():
    sys.path[:0] = [str(REPO / "src" / name) for name in
                   ("cuts", "binning", "utility", "normalize", "setup", "plotting", "models", "simc_ana", "kaon", "pion")]
    sys.path.insert(0, str(REPO))


def support_inputs(resolved, cohort):
    analysis = Path(resolved["normalization"]["LTANAPATH"])
    util = directory(resolved["reader"]["UTILPATH"], "installed utility", aliases=True)
    efficiency_util = directory(resolved["efficiency"]["UTILPATH"], "installed efficiency utility", aliases=True)
    efficiency = Path(resolved["efficiency"]["UTILPATH"]) / "scripts/efficiency/OUTPUTS" / EFFICIENCY
    timing = Path(resolved["reader"]["UTILPATH"]) / "DB/PARAM/Timing_Parameters.csv"
    result = {"efficiency.csv": named_file(efficiency, efficiency_util, "launcher efficiency CSV"),
              "timing.csv": named_file(timing, util, "timing table")}
    aliases = {str(efficiency): result["efficiency.csv"], str(timing): result["timing.csv"]}
    for run in cohort["data"]["selected"]:
        name = f"Left_kaon_{run}_{KINEMATICS}.log"
        log = analysis / "log" / name
        result["log/" + name] = named_file(log, (analysis / "log").resolve(), f"PID log {run}", optional=True)
    require(any(path for label, path in result.items() if label.startswith("log/")),
            "no applicable PID logs for the selected normalization owner")
    return result, aliases


def cache_view(path):
    for prefix in ("/w/mss/", "/mss/"):
        if prefix in str(path):
            return directory("/cache/" + str(path).split(prefix, 1)[1], "native cache alias", aliases=True)
    return path


def protected_state(initial, source, paths, aliases, package):
    current = checkout()
    current_source = reviewed_source(initial["head"])
    require(current == initial and current_source == source, "ordinary checkout or source changed")
    ancestry = {}
    for label, path in paths.items():
        if path is None:
            ancestry[label] = None
        else:
            ancestry[label] = file_identity(path)
    for alias, canonical in aliases.items():
        require(Path(alias).resolve(strict=True) == canonical, "input path retargeted")
    return {"checkout": current, "source": current_source, "inputs": ancestry,
            "ltsep": {path.relative_to(package).as_posix(): file_identity(path) for path in
                      sorted(package.rglob("*")) if path.is_file() and path.suffix in (".py", ".path")}}


def private_identity(path, original=None):
    info = path.lstat()
    require(stat.S_ISDIR(info.st_mode) and info.st_uid == os.geteuid()
            and stat.S_IMODE(info.st_mode) in (0o700, 0o2700)
            and path.resolve(strict=True) == path
            and (original is None or os.path.samestat(info, original)),
            "unsafe or retargeted private attempt directory")
    return info


def private_dir(path):
    path.mkdir(mode=0o700)
    private_identity(path)
    return path


def write_record(path, record):
    with path.open("xb") as output:
        output.write(encode(record) + b"\n")
        output.flush()
        os.fsync(output.fileno())


class LandlockRules(ctypes.Structure):
    _fields_ = [("filesystem_access", ctypes.c_uint64)]


class LandlockPath(ctypes.Structure):
    _pack_ = 1
    _fields_ = [("access", ctypes.c_uint64), ("directory_fd", ctypes.c_int32)]


def confine(read_paths, write_path, *, list_paths=(), extra_writable=()):
    """Install a kernel allowlist before loading Python extensions or ROOT."""
    require(sys.platform == "linux" and os.uname().machine in ("x86_64", "aarch64"),
            "upstream isolation NOT VERIFIED: unsupported Landlock platform")
    libc = ctypes.CDLL(None, use_errno=True)
    libc.syscall.restype = ctypes.c_long
    abi = libc.syscall(444, 0, 0, 1)
    require(abi >= 3, "upstream isolation NOT VERIFIED: Landlock ABI 3 required")
    read_file = (1 << 0) | (1 << 2)
    read_dir = read_file | (1 << 3)
    handled = (1 << 15) - 1
    rules = LandlockRules(handled)
    fd = libc.syscall(444, ctypes.byref(rules), ctypes.sizeof(rules), 0)
    require(fd >= 0, "upstream isolation NOT VERIFIED: Landlock ruleset creation refused")
    try:
        allowances = ([(Path(name), None) for name in read_paths]
                      + [(Path(name), 1 << 3) for name in list_paths]
                      + [(path, handled) for path in (write_path, *extra_writable)])
        for path, access in allowances:
            target = os.open(path, os.O_PATH | os.O_CLOEXEC | os.O_NOFOLLOW)
            try:
                mode = os.fstat(target).st_mode
                require(stat.S_ISDIR(mode) or stat.S_ISREG(mode) or stat.S_ISCHR(mode), "invalid kernel allowlist target")
                rule = LandlockPath(access if access is not None else read_dir if stat.S_ISDIR(mode) else read_file, target)
                require(libc.syscall(445, fd, 1, ctypes.byref(rule), 0) == 0,
                        "upstream isolation NOT VERIFIED: Landlock rule rejected")
            finally:
                os.close(target)
        require(libc.prctl(38, 1, 0, 0, 0) == 0 and libc.syscall(446, fd, 0) == 0,
                "upstream isolation NOT VERIFIED: Landlock restriction refused")
    finally:
        os.close(fd)
    return abi


def child(job_path):
    import resource

    job = decode(job_path.read_bytes())
    here = Path.cwd().resolve(strict=True)
    require(job_path.parent == here and job["side"] in ("native", "portable", "negative"), "unexpected private child")
    here_identity = private_identity(here)
    private_identity(here / "scratch")
    limits = job["limits"]
    resource.setrlimit(resource.RLIMIT_AS, (limits["memory_bytes"], limits["memory_bytes"]))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    native = job["side"] == "native"
    abi = confine(job["read_paths"] if native else [*job["read_paths"], here],
                  here if native else here / "scratch", list_paths=job.get("list_paths", ()))
    result = {"landlock_abi": abi, "side": job["side"], "binding": job["binding"], "pid": os.getpid(),
              "cwd_identity": digest([here_identity.st_dev, here_identity.st_ino])}
    if job["side"] == "negative":
        try:
            with open(job["control"], "rb"):
                raise ValueError("upstream control unexpectedly opened")
        except PermissionError as error:
            require(error.errno == errno.EACCES, "upstream control has ambiguous denial")
        result["denied_control"] = True
    else:
        add_source_paths()
        import ROOT
        import ltsep
        import numpy

        ROOT.gROOT.SetBatch(True)
        ROOT.TH1.AddDirectory(False)
        os.environ["LT_JOINT_D_SKIM_INPUT_DIR"] = job.get("skim", "")
        if not native:
            job["cohort"] = read_cohort(job["context"], job["run_lists"], 32, 8017)
            for name, identity in job["support"].items():
                path = here / name
                require((identity is None and not os.path.lexists(path)) or
                        (identity is not None and file_identity(path) == identity), f"portable support changed: {name}")
        observation, index = observe(ROOT, job, native=native)
        result.update(observation)
        result["charge"] = charge_records(REPO, job, native=native)
        timing_path = Path(job["timing_path"]) if native else here / "timing.csv"
        result["timing"] = timing_records(timing_path, job, result["charge"]["factors"])
        result["charge_inputs_sha256"] = digest({"support": job["support"], "cohort": job["cohort"]})
        result["runtime_modules"] = {module.__name__: file_identity(module.__file__)
                                     for module in (ROOT, ltsep, numpy)}
        result["root_version"] = str(ROOT.gROOT.GetVersion())
        result["peak_rss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        if native:
            write_record(here / "index.json", index)
    write_record(here / "scratch/observation.json", result)


OPEN_RESULT = re.compile(rb" = (?:[0-9]+<([^>]+)>|(-1) ([A-Z0-9]+)(?: .*)?)$")


def audit_traces(paths, job, upstream, upstream_aliases=None):
    read_paths = set(map(Path, job["read_paths"]))
    directory_rules = {path for path in read_paths if path.is_dir()}
    list_paths = tuple(map(Path, job.get("list_paths", ())))
    here = Path(job["directory"])
    combined = {Path(value["path"]): role for role, value in job.get("roles", {}).items()}
    trace_hash = hashlib.sha256()
    relocated = {}
    if job["side"] == "portable":
        relocated = {here / label: label for label, identity in job["support"].items() if identity is not None}
    seen, upstream_seen, support_seen, unexpected = set(), set(), set(), []
    count, denied = 0, False
    upstream_names = {os.fsencode(path): label for path, label in upstream.items()}
    upstream_names.update({os.fsencode(path): upstream[target] for path, target in (upstream_aliases or {}).items()})
    require(paths, "upstream isolation NOT VERIFIED: missing native syscall trace")
    for path in sorted(paths):
        with path.open("rb") as trace:
            for line in trace:
                require(len(line) <= 16_384, "uninterpretable syscall trace line")
                trace_hash.update(line)
                if line.startswith((b"+++", b"---")):
                    continue
                match = OPEN_RESULT.search(line.rstrip())
                require(match is not None, "uninterpretable open syscall result")
                filename, failed, error = match.groups()
                if failed:
                    if (job["side"] == "negative" and error == b"EACCES"
                            and b'"' + os.fsencode(job["control"]) + b'"' in line):
                        denied = True
                    if job["side"] == "portable":
                        unexpected.extend(label for name, label in upstream_names.items() if b'"' + name + b'"' in line)
                    continue
                count += 1
                path_read = Path(os.fsdecode(filename)).resolve(strict=False)
                if path_read in combined:
                    seen.add(combined[path_read])
                if path_read in upstream:
                    upstream_seen.add(upstream[path_read])
                if path_read in relocated:
                    support_seen.add(relocated[path_read])
                if path_read not in read_paths and not below(path_read, here) and not any(
                        below(path_read, allowed) for allowed in directory_rules) and not (
                        b"O_DIRECTORY" in line and any(below(path_read, allowed) for allowed in list_paths)):
                    unexpected.append(path_read.name)
    return {"combined_reads": sorted(seen), "upstream_reads": sorted(upstream_seen), "support_reads": sorted(support_seen),
            "unexpected": sorted(set(unexpected)), "trace_sha256": trace_hash.hexdigest(),
            "traced_opens": count, "denied_control": denied, "facility": "landlock+strace"}


def run_child(job, directory_path, runtime, upstream, status, *, upstream_aliases=None):
    import resource

    name = job["side"]
    directory_identity = private_identity(directory_path)
    job = {**job, "directory": str(directory_path)}
    scratch = private_dir(directory_path / "scratch")
    write_record(directory_path / "job.json", job)
    environment = {
        **GIT_ENV, "PATH": os.pathsep.join(runtime["binary_paths"]),
        "PYTHONPATH": os.pathsep.join(runtime["python_paths"]), "PYTHONNOUSERSITE": "1",
        "LD_LIBRARY_PATH": os.pathsep.join(runtime["library_paths"]),
        "HOME": str(scratch), "TMPDIR": str(scratch), "XDG_CACHE_HOME": str(scratch),
        "MPLCONFIGDIR": str(scratch), "USER": runtime["user"], "LOGNAME": runtime["user"],
        "LC_ALL": "C", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
    }
    for key, value in runtime["root_environment"].items():
        environment[key] = value
    command = [runtime["strace"], "-ff", "-qq", "-yy", "-s", "4096", "-e",
               "trace=open,openat,openat2,creat", "-o", str(directory_path / "access"),
               sys.executable, "-B", str(OWNER), "--worker", str(directory_path / "job.json")]

    def bound_tracer():
        maximum = job["limits"]["max_file_bytes"]
        resource.setrlimit(resource.RLIMIT_FSIZE, (maximum, maximum))
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    with (directory_path / "child.log").open("xb") as log:
        with subprocess.Popen(command, cwd=directory_path, env=environment, stdout=log, stderr=subprocess.STDOUT,
                              close_fds=True, start_new_session=True, preexec_fn=bound_tracer) as proces:
            try:
                status["children"][name] = proces.wait(timeout=job["limits"]["timeout_seconds"])
            except (subprocess.TimeoutExpired, KeyboardInterrupt):
                os.killpg(proces.pid, signal.SIGKILL)
                status["children"][name] = proces.wait()
                raise
    if status["children"][name]:
        with (directory_path / "child.log").open("rb") as log:
            log.seek(max(0, log.seek(0, os.SEEK_END) - 4096))
            lines = log.read().decode(errors="replace").splitlines()
        raise ValueError(f"{name} child exited {status['children'][name]}: {lines[-1] if lines else 'no diagnostic'}")
    result = decode((directory_path / "scratch/observation.json").read_bytes())
    private_identity(directory_path, directory_identity)
    require(result["side"] == name and result["binding"] == job["binding"]
            and result["cwd_identity"] == digest([directory_identity.st_dev, directory_identity.st_ino]),
            f"worker identity changed: {name}")
    audit = audit_traces(list(directory_path.glob("access.*")), job, upstream, upstream_aliases)
    if name == "negative":
        require(audit["denied_control"] and result.get("denied_control") is True,
                "worker denial and syscall trace did not agree")
    audit.update({key: result[key] for key in ("side", "binding", "landlock_abi", "pid", "cwd_identity")})
    audit.update({"exit_code": 0, "control_input": upstream[Path(job["control"])] if name == "negative" else None})
    require(not audit["unexpected"], f"unapproved file read during {name}")
    return result, audit


def publish(attempt, records):
    identity = private_identity(attempt)
    raw = {name: encode(record) + b"\n" for name, record in records.items()}
    raw["manifest.json"] = encode({"schema": FORMAT, "files": {name: {
        "sha256": hashlib.sha256(member).hexdigest(), "size": len(member)} for name, member in raw.items()}}) + b"\n"
    require(sum(map(len, raw.values())) <= MAX_EVIDENCE_BYTES, "compact evidence storage limit exceeded")
    temporary, output = attempt / "pending-evidence.zip", attempt / "evidence.zip"
    directory_fd = os.open(attempt, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        require(os.path.samestat(identity, os.fstat(directory_fd)), "attempt changed before publication")
        stream_fd = os.open(temporary.name, os.O_CREAT | os.O_EXCL | os.O_RDWR | os.O_NOFOLLOW,
                            0o600, dir_fd=directory_fd)
        with os.fdopen(stream_fd, "w+b") as stream:
            with zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as archive:
                for name, member in sorted(raw.items()):
                    info = zipfile.ZipInfo(name)
                    info.compress_type = zipfile.ZIP_DEFLATED
                    info.external_attr = 0o100600 << 16
                    archive.writestr(info, member)
            stream.flush()
            os.fsync(stream.fileno())
            require(os.path.samestat(os.fstat(stream.fileno()), temporary.lstat()), "temporary archive retargeted")
            expected = check_zip(temporary)
            private_identity(attempt, identity)
            os.link(temporary.name, output.name, src_dir_fd=directory_fd, dst_dir_fd=directory_fd, follow_symlinks=False)
            require(os.path.samestat(os.fstat(stream.fileno()), output.lstat()) and check_zip(output) == expected,
                    "published bytes differ from checked archive")
        receipt = {key: expected[key] for key in ("sha256", "size", "status", "exit_code")}
        write_record(attempt / "evidence.receipt.json", receipt)
        check_zip(output, receipt)
        private_identity(attempt, identity)
        os.unlink(temporary.name, dir_fd=directory_fd)
        os.fsync(directory_fd)
    finally:
        os.close(directory_fd)
    return output


def runtime_configuration(config, package, protected):
    roots = [directory(path, "runtime root") for path in config["runtime_roots"]]
    require(roots and all(not below(target, root) and not below(root, target)
                          for root in roots for target in protected), "runtime root overlaps upstream or checkout")
    paths = {}
    for label in ("python_paths", "library_paths"):
        paths[label] = [str(directory(path, label)) for path in config[label]]
        require(all(any(below(Path(path), root) for root in roots) for path in paths[label]),
                f"unapproved {label} directory")
    executable = Path(sys.executable).resolve(strict=True)
    trace = Path(config["strace"])
    require(trace.is_absolute() and trace == trace.resolve(strict=True) and trace.is_file() and os.access(trace, os.X_OK)
            and all(any(below(item, root) for root in roots) for item in (executable, package, trace)),
            "upstream isolation NOT VERIFIED: unapproved interpreter, ltsep or strace")
    platform_files = [Path(name).resolve() for name in (
        "/etc/ld.so.cache", "/etc/localtime", "/etc/passwd", "/etc/nsswitch.conf", "/etc/fonts",
        "/dev/null", "/dev/urandom", "/sys/devices/system/cpu",
    ) if Path(name).exists()]
    root_environment = {}
    if os.environ.get("ROOTSYS"):
        rootdir = directory(os.environ["ROOTSYS"], "installed ROOTSYS", aliases=True)
        require(any(below(rootdir, root) for root in roots), "ROOTSYS outside runtime roots")
        root_environment["ROOTSYS"] = str(rootdir)
    runtime = {**paths, "strace": str(trace), "binary_paths": sorted({str(executable.parent), str(trace.parent)}),
               "read_paths": [str(path) for path in {*roots, *platform_files}], "root_environment": root_environment}
    receipt = {"platform": sys.platform, "python": file_identity(executable), "version": sys.version,
               "strace": file_identity(trace), "runtime_configuration_sha256": digest(runtime)}
    return runtime, receipt


def run_attempt(specification, expected):
    config = validate_request(decode(specification.read_bytes()))
    commit = config["published_commit"]
    require(commit == expected, "explicit expected published identity does not match request")
    opening = checkout()
    source_files = {}
    attempt = None
    attempt_identity = None
    records = {}
    status = {"status": "failed", "exit_code": 1, "first_failure": None, "last_durable_stage": "none",
              "children": {}, "secondary_errors": [], "unknowns": ["genuine ROOT equivalence", "upstream isolation"]}
    protected, aliases, absent = {}, {}, []
    first_state, package = None, None

    def checkpoint(stage):
        private_identity(attempt, attempt_identity)
        write_record(attempt / f"checkpoint-{stage}.json", {**status, "last_durable_stage": stage})
        status["last_durable_stage"] = stage

    def failure(error):
        return {"after_stage": status["last_durable_stage"], "type": type(error).__name__, "message": str(error)}

    try:
        require(opening["branch"] == "test" and opening["head"] == opening["tracking"] == commit
                and Path(os.fsdecode(git("rev-parse", "--show-toplevel").strip())).resolve() == REPO,
                "unexpected ordinary checkout identity")
        origin = git("remote", "get-url", "origin").decode().strip()
        require(origin in {"git@github.com:trottar/lt_analysis.git", "https://github.com/trottar/lt_analysis.git",
                           "https://github.com/trottar/lt_analysis"}, "unexpected publication origin")
        published = git("ls-remote", "--exit-code", "origin", "refs/heads/test").decode().strip()
        require(published == f"{commit}\trefs/heads/test", "published test branch mismatches expected identity")
        source_files = reviewed_source(commit)
        resolved, package = installed_paths()
        reader = resolved["reader"]
        util = directory(reader["UTILPATH"], "installed utility", aliases=True)
        validate_kaon_callers(resolved)
        volatile = directory(config["volatile_dir"], "private volatile")
        require(volatile == directory(reader["VOLATILEPATH"], "installed volatile", aliases=True)
                and not below(volatile, REPO) and not below(REPO, volatile), "unverified installed volatile root")
        limits = config["limits"]
        # Four exports plus bounded process output and trace files, small
        # support records and evidence. No data are opened before this gate.
        required_space = 16 * limits["max_file_bytes"] + 2 * MAX_EVIDENCE_BYTES
        require(shutil.disk_usage(volatile).free >= required_space, "volatile capacity below declared footprint")
        attempt_id = uuid.uuid4().hex
        attempt = private_dir(volatile / f"kaonlt-5f-{attempt_id}")
        attempt_identity = private_identity(attempt)
        source = {"kind": "genuine", "pins": PINS, "commit": commit, "published": commit,
                  "request_sha256": digest(config), "attempt": attempt_id, "seed": context()["joint_d_selection"]["seed"],
                  "limits": limits, "dependencies": source_files, "resolver_sha256": digest(resolved),
                  "analysis_type": ANATYPE}
        records["source.json"] = source
        status["binding"] = digest(source)
        checkpoint("admitted")
        combined = directory(config["combined_dir"], "combined inputs", aliases=True)
        require(combined == directory(reader["OUTPATH"], "installed combined inputs", aliases=True),
                "combined inputs differ from selected reader OUTPATH")
        skim_setting = directory(config["skim_dir"], "selected skim inputs", aliases=True)
        skim = cache_view(skim_setting)
        charge_skim_dir = directory(config["charge_skim_dir"], "charge skim presence", aliases=True)
        require(cache_view(charge_skim_dir) == skim, "charge and selected-reader skims refer to different inputs")
        protected_roots = (combined, skim, charge_skim_dir, util, Path(resolved["efficiency"]["UTILPATH"]).resolve(strict=True))
        require(all(not below(attempt, path) and not below(path, attempt) for path in protected_roots),
                "scientific inputs overlap the private writable attempt")
        runtime, source["runtime"] = runtime_configuration(config, package, (REPO, *protected_roots))
        source["ltsep_package_sha256"] = digest({str(path.relative_to(package)): file_identity(path) for path in
                                                  sorted(package.rglob("*")) if path.is_file() and path.suffix in (".py", ".path")})
        binding = digest(source)
        status["binding"] = binding
        runtime["user"] = os.environ.get("LOGNAME") or os.environ.get("USER")
        require(isinstance(runtime["user"], str) and runtime["user"], "installed login identity unavailable")
        add_source_paths()
        from background_config import joint_d_colleague_configuration

        scientific = joint_d_colleague_configuration(context(), "Left")
        require(scientific["scientific_projection_sha256"] == PINS["projection"], "wrong Left/low scientific projection")
        configured_lists = cohort_paths(reader["UTILPATH"])
        run_lists = {role: str(path) for role, path in configured_lists.items()}
        for role, raw in configured_lists.items():
            label = f"run_lists/{raw.name}"
            protected[label] = aliases[str(raw)] = named_file(raw, util, f"ordered {role} run list")
        cohort = read_cohort(context(), run_lists, 32, 8017)
        support, support_aliases = support_inputs(resolved, cohort)
        aliases.update(support_aliases)
        support.update({f"run_lists/{Path(path).name}": protected[f"run_lists/{Path(path).name}"] for path in run_lists.values()})
        for label, path in support.items():
            if label.startswith("log/"):
                logical = Path(resolved["normalization"]["LTANAPATH"]) / label
                if path is None:
                    absent.append(logical)
                else:
                    aliases[str(logical)] = path
        protected.update(support)
        native_dir = private_dir(attempt / "native")
        portable_dir = private_dir(attempt / "relocated-reader")
        private_dir(portable_dir / "run_lists")
        private_dir(portable_dir / "log")
        negative_dir = private_dir(attempt / "negative-control")
        for component in ("OUTPUT", "OUTPUT/Analysis", f"OUTPUT/Analysis/{ANALYSIS_LEAF}"):
            private_dir(native_dir / component)
        roles = {}
        for role in ROLES:
            species, sample = role.split("_")
            name = f"Left_{species}_Analysed_{sample.capitalize()}_{KINEMATICS}.root"
            raw = Path(config["combined_dir"]) / name
            combined_path = named_file(raw, combined, role)
            protected[role] = aliases[str(raw)] = combined_path
            roles[role] = {"path": str(combined_path), "export": str(native_dir / name), "backing": []}
            for run in cohort[sample]["selected"]:
                leaf = f"{species}_{run}_-1_Raw_Data.root"
                raw = skim / leaf
                backing = named_file(raw, skim, f"{role} run {run}")
                protected[f"{role}/{run}"] = aliases[str(raw)] = backing
                candidate = skim_setting / leaf
                approved_aliases = {str(raw), str(backing)}
                if candidate.exists() and candidate.resolve() == backing:
                    approved_aliases.add(str(candidate))
                    aliases[str(candidate)] = backing
                roles[role]["backing"].append({"run": run, "path": str(backing), "aliases": sorted(approved_aliases)})
                if species == "kaon":
                    presence = charge_skim_dir / leaf
                    require(presence.is_file() and (charge_skim_dir != skim or presence.resolve() == backing),
                            f"charge skim presence unavailable for {sample} run {run}")
        require(len({roles[role]["path"] for role in ROLES}) == len(ROLES), "combined input roles alias each other")
        first_state = protected_state(opening, source_files, protected, aliases, package)
        identities = first_state["inputs"]
        original_backing = {}
        for role, info in roles.items():
            original_backing[role] = []
            for item in info["backing"]:
                item["identity"] = identities[f"{role}/{item['run']}"]
                original_backing[role].append({"run": item["run"], "identity": item["identity"]})
        support_ids = {label: identities[label] for label in support}
        require(sum(item["size"] for item in support_ids.values() if item) <= MAX_EVIDENCE_BYTES // 8,
                "small support records exceed compact evidence budget")
        contents = {}
        for label, path in support.items():
            if path is None:
                contents[label] = None
                continue
            raw = path.read_bytes()
            require(hashlib.sha256(raw).hexdigest() == support_ids[label]["sha256"], f"changed support record: {label}")
            contents[label] = raw.hex()
            relocated = portable_dir / label
            with relocated.open("xb") as destination:
                destination.write(raw)
        records["inputs.json"] = {"binding": binding, "cohort": cohort, "files": {role: identities[role] for role in ROLES},
                                  "backing": original_backing, "support": support_ids}
        records["support.json"] = {"binding": binding, "identities": support_ids, "contents": contents,
                                   "contents_sha256": digest(contents),
                                   "kaon_timing_projection": scientific["scientific_configuration"],
                                   "pid_lookup_order": cohort["data"]["selected"]}
        checkpoint("inputs")
        code_paths = [str(REPO / name) for name, identity in source_files.items() if name.endswith((".py", ".json"))]
        common = {"binding": binding, "limits": limits, "seed": source["seed"], "context": context(), "support": support_ids,
                  "list_paths": sorted({str(Path(path).parent) for path in code_paths})}
        read_paths = sorted(set(runtime["read_paths"] + code_paths))
        upstream = {path: label for label, path in protected.items() if path is not None}
        norm = {"efficiency_table": EFFICIENCY, "charge_labels": dict.fromkeys(("data", "dummy"), KINEMATICS),
                "installed_skimpath": resolved["charge"]["SKIMPATH"], "anatype": resolved["charge"]["ANATYPE"],
                "charge_skim_dir": str(charge_skim_dir),
                "private_ltanapath": str(native_dir), "pid_root": resolved["normalization"]["LTANAPATH"]}
        native_job = {**common, "side": "native", "roles": roles, "skim": config["skim_dir"], "cohort": cohort,
                      "timing_path": str(support["timing.csv"]),
                      "normalization": norm, "reader_context": {key: reader[key] for key in ("UTILPATH", "LTANAPATH", "ANATYPE")},
                      "read_paths": sorted(set(read_paths + [str(path) for path in upstream]))}
        native, native_access = run_child(native_job, native_dir, runtime, upstream, status)
        records["native.json"] = native
        records["access.json"] = {"native": native_access}
        index = decode((native_dir / "index.json").read_bytes())
        require(native["index_sha256"] == digest(index), "native span sidecar changed")
        records["index.json"] = index
        checkpoint("native_export")
        portable_roles = {}
        for role, row in roles.items():
            source_path = Path(row["export"])
            destination = portable_dir / source_path.name
            os.link(source_path, destination, follow_symlinks=False)
            require(file_identity(destination) == native["files"][role], f"relocated bytes differ: {role}")
            portable_roles[role] = {"path": str(destination), "identity": native["files"][role]}
        portable_job = {**common, "side": "portable", "roles": portable_roles, "index": index,
                        "charge_payloads": {role: native["charge"][role]["payload"] for role in cohort},
                        "normalization": {"efficiency_table": EFFICIENCY, "pid_root": str(portable_dir)},
                        "run_lists": {role: str(portable_dir / "run_lists" / Path(name).name) for role, name in run_lists.items()},
                        "read_paths": read_paths}
        portable, portable_access = run_child(portable_job, portable_dir, runtime, upstream, status,
                                              upstream_aliases=aliases)
        records["portable.json"] = portable
        records["access.json"]["portable"] = portable_access
        for role, info in portable_roles.items():
            require(file_identity(info["path"]) == native["files"][role]
                    and file_identity(roles[role]["export"]) == native["files"][role],
                    f"combined export changed during relocated read: {role}")
        checkpoint("portable")
        control = roles["kaon_data"]["backing"][0]["path"]
        _, negative_access = run_child({**common, "side": "negative", "read_paths": read_paths, "control": control},
                                       negative_dir, runtime, upstream, status)
        records["access.json"]["negative"] = negative_access
        checkpoint("negative_control")
    except (Exception, KeyboardInterrupt, SystemExit) as error:
        status["first_failure"] = failure(error)
    finally:
        if "source.json" in records:
            status["binding"] = digest(records["source.json"])
        try:
            require(checkout() == opening, "ordinary checkout changed during attempt")
            if source_files:
                require(reviewed_source(commit) == source_files, "reviewed dependencies changed during attempt")
            require(all(not os.path.lexists(path) for path in absent), "previously absent PID input appeared")
            if first_state is not None:
                closing = protected_state(opening, source_files, protected, aliases, package)
                records["preservation.json"] = {"binding": status["binding"], "before": digest(first_state),
                                                "after": digest(closing), "errors": []}
                require(closing == first_state, "protected input changed during attempt")
            elif attempt is not None:
                records["preservation.json"] = {"binding": status["binding"], "checkout": "unchanged",
                                                "protected_inputs": "NOT VERIFIED"}
        except (Exception, KeyboardInterrupt, SystemExit) as error:
            if status["first_failure"] is None:
                status["first_failure"] = failure(error)
            else:
                status["secondary_errors"].append(failure(error))
    if attempt is None:
        print(f"BLOCKED: {status['first_failure']['message']}", file=sys.stderr)
        return 1
    if status["first_failure"] is None:
        try:
            check = check_observations(*(records[name + ".json"] for name in
                ("source", "inputs", "native", "portable", "index", "access", "preservation", "support")))
            checkpoint("compared")
            records["check.json"] = check
            status.update(status="complete", exit_code=0, unknowns=[])
        except (Exception, KeyboardInterrupt, SystemExit) as error:
            status["first_failure"] = failure(error)
    records["status.json"] = status
    try:
        private_identity(attempt, attempt_identity)
        result = publish(attempt, records)
    except (Exception, KeyboardInterrupt, SystemExit) as error:
        primary = status["first_failure"] or failure(error)
        print(f"BLOCKED: {primary['message']}", file=sys.stderr)
        if status["first_failure"]:
            print(f"Evidence publication also failed: {error}", file=sys.stderr)
        return 1
    print(result)
    return status["exit_code"]


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--worker":
        child(Path(sys.argv[2]))
        return 0
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--spec", type=Path, required=True, help="private JSON request and resource bounds")
    parser.add_argument("--expected-published", required=True, help="exact published test commit")
    args = parser.parse_args()
    try:
        require(sys.platform == "linux", "upstream isolation NOT VERIFIED: Linux required")
        require(sys.flags.dont_write_bytecode, "start Python with -B to keep checkout and installed packages read-only")
        specification = args.spec.absolute()
        info = specification.lstat()
        require(specification.resolve(strict=True) == specification and stat.S_ISREG(info.st_mode)
                and info.st_uid == os.getuid() and not info.st_mode & 0o077 and not below(specification, REPO),
                "private request must be user-owned, read-restricted and outside the checkout")
        os.umask(0o077)
        return run_attempt(specification, args.expected_published)
    except (Exception, KeyboardInterrupt, SystemExit) as error:
        print(f"BLOCKED: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
