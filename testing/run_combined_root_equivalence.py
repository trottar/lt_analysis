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

The read-only --capabilities-only mode takes only --expected-published.
Start the reviewed interpreter with -I -S -B for this mode.

Isolated runtime imports (no comparison):
  <reviewed-python> -I -S -B testing/run_combined_root_equivalence.py --imports-only
    --spec <private-json> --expected-published <test-commit>
    --expected-volatile <independently-approved-canonical-volatile-root>
"""

import argparse
import codecs
import ctypes
import errno
import hashlib
import json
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
CAPABILITY_FLAG = "--capabilities-only"
CAPABILITY_SCHEMA = "kaonlt_5f_capabilities/v1"
CAPABILITY_CHILD = "_kaonlt_capability_child"
CAPABILITY_TIMEOUT = 8
CONTROL_FILES = SOURCE_PATHS[1:3]
OPEN_TRACE_OPTIONS = ("-yy", "-s", "4096", "-e", "trace=open,openat,openat2,creat")
LANDLOCK_ARCHITECTURES = {"x86_64", "aarch64"}
LOGIN_HELPER = "farm_env/ltsep_paths.py"
LOGIN_NAMES = ("LOGNAME", "USER", "LNAME", "USERNAME")
CALLER_FIELDS = ("ANATYPE", "LTANAPATH", "UTILPATH", "VOLATILEPATH", "OUTPATH", "SKIMPATH")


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


def installed_paths(*, expected_user):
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
        results[label] = caller_fields(root, expected_user)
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
                   ("cuts", "binning", "utility", "normalize", "setup", "plotting", "models", "simc_ana")]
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


class LandlockError(ValueError):
    def __init__(self, stage, message, error_number=None):
        super().__init__(f"upstream isolation NOT VERIFIED: {message}")
        self.stage = stage
        self.errno = error_number


def landlock_library():
    libc = ctypes.CDLL(None, use_errno=True)
    libc.syscall.restype = ctypes.c_long
    return libc


def landlock_abi(libc):
    ctypes.set_errno(0)
    abi = libc.syscall(444, 0, 0, 1)
    return abi, ctypes.get_errno() if abi < 0 else None


def confine(read_paths, write_path, *, list_paths=(), extra_writable=()):
    """Install a kernel allowlist before loading Python extensions or ROOT."""
    if sys.platform != "linux" or os.uname().machine not in LANDLOCK_ARCHITECTURES:
        raise LandlockError("platform", "unsupported Landlock platform")
    libc = landlock_library()
    abi, error_number = landlock_abi(libc)
    if abi < 3:
        raise LandlockError("abi", "Landlock ABI 3 required", error_number)
    read_file = (1 << 0) | (1 << 2)
    read_dir = read_file | (1 << 3)
    handled = (1 << 15) - 1
    rules = LandlockRules(handled)
    fd = libc.syscall(444, ctypes.byref(rules), ctypes.sizeof(rules), 0)
    if fd < 0:
        raise LandlockError("ruleset", "Landlock ruleset creation refused", ctypes.get_errno())
    try:
        writable = (write_path, *extra_writable) if write_path is not None else extra_writable
        allowances = ([(Path(name), None) for name in read_paths]
                      + [(Path(name), 1 << 3) for name in list_paths]
                      + [(path, handled) for path in writable])
        for path, access in allowances:
            target = os.open(path, os.O_PATH | os.O_CLOEXEC | os.O_NOFOLLOW)
            try:
                mode = os.fstat(target).st_mode
                if not (stat.S_ISDIR(mode) or stat.S_ISREG(mode) or stat.S_ISCHR(mode)):
                    raise ValueError("invalid kernel allowlist target")
                rule = LandlockPath(access if access is not None else read_dir if stat.S_ISDIR(mode) else read_file, target)
                if libc.syscall(445, fd, 1, ctypes.byref(rule), 0) != 0:
                    raise LandlockError("rule", "Landlock rule rejected", ctypes.get_errno())
            finally:
                os.close(target)
        if libc.prctl(38, 1, 0, 0, 0) != 0 or libc.syscall(446, fd, 0) != 0:
            raise LandlockError("restriction", "Landlock restriction refused", ctypes.get_errno())
    finally:
        os.close(fd)
    return abi


def check_login_environment(name):
    imports_require(isinstance(name, str) and re.fullmatch(r"[a-zA-Z0-9._-]{1,64}", name)
                    and all(not os.environ.get(key) or os.environ[key] == name for key in LOGIN_NAMES),
                    "conflicting_or_invalid_login_identity")


def effective_account():
    import pwd

    uid = os.geteuid()
    try:
        account = pwd.getpwuid(uid)
    except (KeyError, OSError):
        raise ImportProbeError("effective_login_unresolved") from None
    imports_require(uid == os.getuid() == account.pw_uid, "effective_login_uid_mismatch")
    check_login_environment(account.pw_name)
    return {"uid": uid, "name": account.pw_name}


def worker_source_bytes(relative, sources):
    path = REPO / relative
    imports_require(relative in sources and path.resolve(strict=True) == path, "confined_caller_source_drift")
    raw = imports_read(path, IMPORT_SOURCE_LIMIT)
    imports_require(hashlib.sha256(raw).hexdigest() == sources[relative]["sha256"], "confined_caller_source_drift")
    return path, raw


def worker_source(relative, sources):
    path, _ = worker_source_bytes(relative, sources)
    return path


def load_confined_login_helper(sources):
    from importlib.machinery import ModuleSpec
    from importlib.util import module_from_spec, spec_from_file_location

    path, raw = worker_source_bytes(LOGIN_HELPER, sources)
    package_name, module_name = "farm_env", "farm_env.ltsep_paths"
    imports_require(package_name not in sys.modules and module_name not in sys.modules,
                    "login_helper_preloaded")
    # Namespace discovery lists REPO even when the helper file itself is
    # readable. Bind just the reviewed namespace and execute the checked bytes.
    namespace = ModuleSpec(package_name, loader=None, is_package=True)
    namespace.submodule_search_locations.append(str(path.parent))
    package = module_from_spec(namespace)
    helper = module_from_spec(spec_from_file_location(module_name, path))
    sys.modules[package_name] = package
    sys.modules[module_name] = helper
    try:
        exec(compile(raw, str(path), "exec"), vars(helper))
    except BaseException:
        del sys.modules[module_name]
        del sys.modules[package_name]
        raise
    package.ltsep_paths = helper
    return helper


def check_worker_account(account):
    name, uid = account["name"], account["uid"]
    imports_require(type(uid) is int and uid == os.getuid() == os.geteuid()
                    and all(os.environ.get(key) == name for key in ("USER", "LOGNAME")),
                    "confined_login_binding_mismatch")
    check_login_environment(name)
    return name


def confined_login(account, sources):
    # The parent resolves the account before detachment. Here the existing
    # guard can use its verified environment names without a confined NSS lookup.
    name = check_worker_account(account)
    ltsep_paths = load_confined_login_helper(sources)
    original_login = os.getlogin
    try:
        login = original_login()
    except OSError as error:
        detached = {"state": "failed", "errno": error.errno}
        ltsep_paths._ensure_safe_getlogin()
        imports_require(os.getlogin is ltsep_paths._safe_login_name, "login_guard_fallback_unverified")
        login = os.getlogin()
    else:
        detached = {"state": "available"}
    imports_require(login == name, "confined_login_identity_mismatch")
    worker_source(LOGIN_HELPER, sources)
    return {"guard": LOGIN_HELPER, "detached": detached,
            "fallback_used": os.getlogin is not original_login, "identity_consistent": True}


def require_fresh_direct_callers():
    imports_require(not ({"rand_sub", "get_eff_charge"} & sys.modules.keys()), "direct_caller_preloaded")


def caller_fields(root, expected_user):
    imports_require(getattr(root, "USER", None) == expected_user, "ltsep_caller_login_mismatch")
    return {field: str(getattr(root, field)) for field in CALLER_FIELDS}


def comparison_caller(module, label, job):
    relative = IMPORT_CALLERS[label][0]
    imports_require(Path(module.__file__) == worker_source(relative, job["caller_sources"]),
                    "comparison_caller_origin_mismatch")
    imports_require(caller_fields(module.lt, job["account"]["name"]) == job["caller_paths"][label],
                    "comparison_caller_mapping_mismatch")


def comparison_read_write(job, here):
    if job["side"] == "native":
        return job["read_paths"], here
    return [*job["read_paths"], here], here / "scratch"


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
    read_paths, writable = comparison_read_write(job, here)
    try:
        abi = confine(read_paths, writable, list_paths=job.get("list_paths", ()))
    except LandlockError as error:
        require(False, str(error))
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
        require_fresh_direct_callers()
        login = confined_login(job["account"], job["caller_sources"])
        # Attribute the guard in the existing private worker log. The
        # observation and comparison evidence schemas remain as before.
        print(json.dumps({"confined_login": login}, sort_keys=True), flush=True)
        os.environ["LT_JOINT_D_SKIM_INPUT_DIR"] = job.get("skim", "")
        if not native:
            job["cohort"] = read_cohort(job["context"], job["run_lists"], 32, 8017)
            for name, identity in job["support"].items():
                path = here / name
                require((identity is None and not os.path.lexists(path)) or
                        (identity is not None and file_identity(path) == identity), f"portable support changed: {name}")
        if native:
            worker_source(IMPORT_CALLERS["reader"][0], job["caller_sources"])
        observation, index = observe(ROOT, job, native=native)
        if native:
            comparison_caller(sys.modules["rand_sub"], "reader", job)
        worker_source(IMPORT_CALLERS["normalization"][0], job["caller_sources"])
        import get_eff_charge

        comparison_caller(get_eff_charge, "normalization", job)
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
WORKER_OPEN = re.compile(
    rb'^(?P<call>open|openat|openat2|creat)\((?:(?P<dirfd>AT_FDCWD|-?[0-9]+)(?:<[^>]*>)?, )?'
    rb'"(?P<path>(?:[^"\\]|\\(?:[\\"abfnrtv]|[0-7]{1,3}|x[0-9a-fA-F]{2}))*)"'
)
WORKER_OPEN_FLAGS = re.compile(rb", ([A-Z0-9_|]+)(?:, (0[0-7]*))?\)")
WORKER_OPEN_HOW = re.compile(rb", \{flags=([A-Z0-9_|]+)(?:, [^{}]+)?\}, [0-9]+\)")
WORKER_OPEN_RESULT = re.compile(rb" = (?:[0-9]+<(.+)>|-1 ([A-Z0-9]+)(?: .*)?)$")
WORKER_CHAR_DEVICE = re.compile(rb"(.+)<char ([0-9]+):([0-9]+)>")
SETUP_FLAGS = {b"O_PATH", b"O_CLOEXEC", b"O_NOFOLLOW"}
METADATA_LEAVES = {b"/etc/userdb", b"/run/userdb", b"/run/host",
                   b"/usr/local/lib/userdb", b"/usr/lib/userdb"}
METADATA_DIRECTORIES = {b"/etc", b"/run", b"/usr", b"/usr/lib",
                         b"/usr/local", b"/usr/local/lib"}
METADATA_ROOT = re.compile(
    rb'openat\(AT_FDCWD</[^>\r\n]*>, "/", ([A-Z0-9_|]+)\) = ([0-9]+)</>\n'
)
METADATA_COMPONENT = re.compile(
    rb'openat\(([0-9]+)<(/[a-z/]*)>, "([a-z]+)", ([A-Z0-9_|]+)\) = '
    rb'(?:([0-9]+)<(/[a-z/]+)>|(-1 ENOENT)(?: \([^()\r\n]*\))?)\n'
)
BOOTSTRAP_READ_FLAGS = {
    b"/proc/sys/crypto/fips_enabled": {b"O_RDONLY"},
    b"/etc/pki/tls/openssl.cnf": {b"O_RDONLY"},
    b"/etc/crypto-policies/back-ends/opensslcnf.config": {b"O_RDONLY"},
    b"/etc/pki/tls/openssl.d": {b"O_RDONLY", b"O_NONBLOCK", b"O_CLOEXEC", b"O_DIRECTORY"},
}


def worker_open(line):
    call = WORKER_OPEN.match(line)
    result = WORKER_OPEN_RESULT.search(line)
    require(call is not None and result is not None, "uninterpretable worker open syscall")
    arguments = line[call.end():result.start()]
    syscall = call["call"]
    direct_open = False
    if syscall == b"creat":
        require(re.fullmatch(rb", 0[0-7]*\)", arguments), "uninterpretable worker creat arguments")
        flags = {b"O_WRONLY", b"O_CREAT", b"O_TRUNC"}
    else:
        pattern = WORKER_OPEN_HOW if syscall == b"openat2" else WORKER_OPEN_FLAGS
        options = pattern.fullmatch(arguments)
        require(options is not None, "uninterpretable worker open flags")
        tokens = options[1].split(b"|")
        flags = set(tokens)
        require(len(flags) == len(tokens), "ambiguous worker open flags")
        if syscall != b"openat2":
            direct_open = (options[2] is None
                           and (syscall, call["dirfd"]) in {(b"open", None), (b"openat", b"AT_FDCWD")})
    requested = codecs.escape_decode(call["path"])[0]
    target, error = result.groups()
    return requested, target, error, flags, direct_open


def setup_target_matches(requested, target):
    # strace -yy may append the character-device identity inside the fd brackets.
    device = WORKER_CHAR_DEVICE.fullmatch(target)
    if device is None:
        return codecs.escape_decode(target)[0] == requested
    path, major, minor = device.groups()
    if codecs.escape_decode(path)[0] != requested:
        return False
    try:
        info = Path(os.fsdecode(requested)).lstat()
    except OSError:
        return False
    return (stat.S_ISCHR(info.st_mode)
            and major == str(os.major(info.st_rdev)).encode()
            and minor == str(os.minor(info.st_rdev)).encode())


def is_bootstrap_read(line, requested, target, flags, direct):
    return (target is not None and direct and line.startswith(b"openat(")
            and flags == BOOTSTRAP_READ_FLAGS.get(requested)
            and codecs.escape_decode(target)[0] == requested)


def metadata_flags(raw, expected):
    tokens = raw.split(b"|")
    flags = set(tokens)
    return len(tokens) == len(flags) and flags - {b"O_RDONLY"} == expected


class RuntimeMetadataWalk:
    """Recognize contiguous opens from one trace, using its fd annotations."""

    def __init__(self):
        self.start = None
        self.first_complete = None
        self.parent = None
        self.fd = None

    def consume(self, line, number, *, eligible):
        if self.start is None:
            root = METADATA_ROOT.fullmatch(line) if eligible else None
            if root is None or not metadata_flags(root[1], {b"O_PATH", b"O_CLOEXEC", b"O_DIRECTORY"}):
                return False
            self.start, self.parent, self.fd = number, b"/", root[2]
            return True

        component = METADATA_COMPONENT.fullmatch(line)
        if component is not None:
            fd, parent, name, flags, opened_fd, descriptor, missing = component.groups()
            requested = parent.rstrip(b"/") + b"/" + name
            if fd == self.fd and parent == self.parent and metadata_flags(flags, SETUP_FLAGS):
                if requested in METADATA_DIRECTORIES and descriptor == requested and opened_fd != fd:
                    self.parent, self.fd = requested, opened_fd
                    return True
                if requested in METADATA_LEAVES and missing:
                    if self.first_complete is None:
                        self.first_complete = self.start
                    self.start = None
                    return True
        return False


def audit_traces(paths, job, upstream, upstream_aliases=None, *, pid=None):
    read_paths = set(map(Path, job["read_paths"]))
    directory_rules = {path for path in read_paths if path.is_dir()}
    list_paths = tuple(map(Path, job.get("list_paths", ())))
    here = Path(job["directory"])
    worker_read, writable = comparison_read_write(job, here)
    expected_setup = [os.fsencode(Path(path)) for path in (*worker_read, *list_paths, writable)]
    setup_targets = set(expected_setup)
    setup_events, startup_reads = [], set()
    main_traces = [path for path in paths if path.name == f"access.{pid}"] if type(pid) is int and pid > 0 else []
    main = main_traces[0] if len(main_traces) == 1 else None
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
    metadata_location = None
    for path in sorted(paths):
        walk = RuntimeMetadataWalk()
        owned = (main is not None and path.parent == main.parent
                 and re.fullmatch(r"access\.[1-9][0-9]*", path.name) is not None)
        with path.open("rb") as trace:
            for number, line in enumerate(trace, start=1):
                require(len(line) <= 16_384, "uninterpretable syscall trace line")
                trace_hash.update(line)
                if walk.consume(line, number, eligible=owned and (path != main or setup_events == expected_setup)):
                    continue
                if walk.start is not None:
                    unexpected.append(f"{path.name}:{number}: invalid runtime metadata walk")
                    walk.start = None
                if line.startswith((b"+++", b"---")):
                    continue
                requested, target, error, flags, direct_open = worker_open(line.rstrip())
                if error and job["side"] == "portable" and requested in upstream_names:
                    unexpected.append(upstream_names[requested])
                if b"O_PATH" in flags:
                    valid_setup = (target is not None and direct_open and flags - {b"O_RDONLY"} == SETUP_FLAGS
                                   and requested in setup_targets and setup_target_matches(requested, target))
                    if path == main:
                        setup_events.append(requested if valid_setup else None)
                    if not valid_setup:
                        unexpected.append(Path(os.fsdecode(requested)).name)
                    count += error is None
                    continue
                if path == main and not setup_events and is_bootstrap_read(line, requested, target, flags, direct_open):
                    startup_reads.add(Path(os.fsdecode(requested)).name)
                    continue
                if error:
                    if (job["side"] == "negative" and error == b"EACCES" and direct_open
                            and flags - {b"O_CLOEXEC"} == {b"O_RDONLY"}
                            and requested == os.fsencode(job["control"])):
                        denied = True
                    continue
                count += 1
                if job["side"] == "portable" and requested in upstream_names:
                    unexpected.append(upstream_names[requested])

                descriptor = codecs.escape_decode(target)[0]
                path_read = Path(os.fsdecode(re.sub(rb"<char [0-9]+:[0-9]+>$", b"", descriptor)))
                require(path_read.is_absolute(), "uninterpretable worker descriptor target")
                path_read = path_read.resolve(strict=False)
                access_mode = flags & {b"O_RDONLY", b"O_RDWR", b"O_WRONLY"}
                # A successful read-capable open is access evidence only.
                if (access_mode in ({b"O_RDONLY"}, {b"O_RDWR"})
                        and not flags & {b"O_DIRECTORY", b"O_TMPFILE"} and not path_read.is_dir()):
                    if path_read in combined:
                        seen.add(combined[path_read])
                    if path_read in upstream:
                        upstream_seen.add(upstream[path_read])
                    if path_read in relocated:
                        support_seen.add(relocated[path_read])
                listing = (b"O_DIRECTORY" in flags and access_mode == {b"O_RDONLY"} and path_read.is_dir()
                           and any(below(path_read, allowed) for allowed in list_paths))
                if (path_read not in read_paths and not below(path_read, here)
                        and not any(below(path_read, allowed) for allowed in directory_rules) and not listing):
                    unexpected.append(path_read.name)
        if walk.start is not None:
            unexpected.append(f"{path.name}:{walk.start}: incomplete runtime metadata walk")
        if walk.first_complete is not None and metadata_location is None:
            metadata_location = f"{path.name}:{walk.first_complete}"
    # The comparison tracer suppresses exit markers. Establish the boundary
    # from the bound worker's own complete, ordered Landlock setup opens.
    if setup_events != expected_setup:
        unexpected.extend(startup_reads)
        # Secondary trace order cannot establish the main boundary. Discard
        # provisional recognition unless the bound main setup is complete.
        if metadata_location is not None:
            unexpected.append(f"{metadata_location}: missing verified main setup for runtime metadata")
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
    command = [runtime["strace"], "-ff", "-qq", *OPEN_TRACE_OPTIONS, "-o", str(directory_path / "access"),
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
            and type(result.get("pid")) is int and result["pid"] > 0
            and result["cwd_identity"] == digest([directory_identity.st_dev, directory_identity.st_ino]),
            f"worker identity changed: {name}")
    audit = audit_traces(list(directory_path.glob("access.*")), job, upstream, upstream_aliases, pid=result["pid"])
    if name == "negative":
        require(audit["denied_control"] and result.get("denied_control") is True,
                "worker denial and syscall trace did not agree")
    audit.update({key: result[key] for key in ("side", "binding", "landlock_abi", "pid", "cwd_identity")})
    audit.update({"exit_code": 0, "control_input": upstream[Path(job["control"])] if name == "negative" else None})
    require(not audit["unexpected"], f"unapproved file read during {name}: {', '.join(audit['unexpected'][:8])}")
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
        account = effective_account()
        resolved, package = installed_paths(expected_user=account["name"])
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
        runtime["user"] = account["name"]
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
        caller_binding = {"account": account, "caller_paths": {key: resolved[key] for key in ("reader", "normalization")},
                          "caller_sources": {name: source_files[name] for name in (
                              LOGIN_HELPER, IMPORT_CALLERS["reader"][0], IMPORT_CALLERS["normalization"][0])}}
        native_job = {**common, **caller_binding, "side": "native", "roles": roles, "skim": config["skim_dir"], "cohort": cohort,
                      "context": {**common["context"], "runNumLeft": " ".join(map(str, cohort["data"]["selected"]))},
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
        portable_job = {**common, **caller_binding, "side": "portable", "roles": portable_roles, "index": index,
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


def capability_invocation(arguments):
    return any(arg.startswith("--c") and CAPABILITY_FLAG.startswith(arg.split("=", 1)[0])
               for arg in arguments)


def capability_expected(arguments):
    if arguments.count(CAPABILITY_FLAG) != 1:
        return None
    remaining = [arg for arg in arguments if arg != CAPABILITY_FLAG]
    option = "--expected-published"
    if len(remaining) == 2 and remaining[0] == option:
        value = remaining[1]
    elif len(remaining) == 1 and remaining[0].startswith(option + "="):
        value = remaining[0].split("=", 1)[1]
    else:
        return None
    return value if re.fullmatch(r"[0-9a-f]{40}", value) else None


def capability_binary(name):
    paths = [part for part in os.get_exec_path()
             if Path(part).is_absolute() and not below(Path(part).resolve(), REPO)]
    found = shutil.which(name, path=os.pathsep.join(paths)) if paths else None
    if found:
        path = Path(found).resolve(strict=True)
        if path.is_file() and not below(path, REPO):
            return str(path)
    return None


def capability_environment():
    # Keep installation library paths. Suppress injected loader code and Git
    # redirects to other repositories, alternate objects or command settings.
    return {key: value for key, value in os.environ.items()
            if not key.startswith(("GIT_", "LD_DEBUG", "LD_PROFILE"))
            and key not in {"LD_PRELOAD", "LD_AUDIT", "DYLD_INSERT_LIBRARIES"}}


def capability_source(expected, identity):
    executable = capability_binary("git")
    if executable is None:
        return "git_unavailable"
    environment = {**capability_environment(), "GIT_OPTIONAL_LOCKS": "0",
                   "GIT_TERMINAL_PROMPT": "0", "GIT_NO_LAZY_FETCH": "1",
                   "GIT_ALLOW_PROTOCOL": "",
                   "GIT_CONFIG_NOSYSTEM": "1", "GIT_CONFIG_GLOBAL": os.devnull}

    def local_git(*args):
        return subprocess.check_output(
            [executable, "--no-replace-objects", "-c", "diff.autoRefreshIndex=false",
             "-c", "protocol.allow=never", *args], cwd=REPO, env=environment,
            stdin=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=5,
        ).strip()

    identity["branch"] = os.fsdecode(local_git("symbolic-ref", "-q", "HEAD"))
    if identity["branch"] != "refs/heads/test":
        return "local_branch_mismatch"
    for key, ref in (("head", "HEAD"), ("local_test", "refs/heads/test"),
                     ("tracking_test", "refs/remotes/origin/test")):
        identity[key] = local_git("rev-parse", "--verify", ref).decode("ascii")
    if any(identity[key] != expected for key in ("head", "local_test", "tracking_test")):
        return "local_commit_mismatch"
    if local_git("cat-file", "-t", expected) != b"commit":
        return "local_commit_type_mismatch"
    if Path(os.fsdecode(local_git("rev-parse", "--show-toplevel"))).resolve() != REPO:
        return "local_checkout_mismatch"
    controls = set()
    for name in (SOURCE_PATHS[0], *CONTROL_FILES):
        path = REPO / name
        info = path.lstat()
        if path.resolve(strict=True) != path or not stat.S_ISREG(info.st_mode):
            return "source_layout_mismatch"
        entry = local_git("ls-tree", "-z", expected, "--", name)
        metadata, _, filename = entry.partition(b"\t")
        fields = metadata.split()
        if (filename != os.fsencode(name) + b"\0" or len(fields) != 3
                or fields[0] not in {b"100644", b"100755"} or fields[1] != b"blob"):
            return "reviewed_source_layout_mismatch"
        with path.open("rb") as handle:
            raw = handle.read(256 * 1024 + 1)
        if len(raw) > 256 * 1024:
            return "source_file_too_large"
        blob = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
        reviewed = fields[2].decode("ascii")
        identity["files"][name] = {"observed_blob": blob, "reviewed_blob": reviewed,
                                   "sha256": hashlib.sha256(raw).hexdigest()}
        if blob != reviewed:
            return "source_bytes_mismatch"
        controls.add((info.st_dev, info.st_ino))
    if len(controls) != 3:
        return "source_files_alias"
    if Path(__file__).absolute() != REPO / SOURCE_PATHS[0]:
        return "owner_path_alias"
    return None


def capability_modules():
    import importlib.machinery
    import site

    external = [entry for entry in os.environ.get("PYTHONPATH", "").split(os.pathsep)
                if Path(entry).is_absolute()]
    executable = Path(sys.executable)
    prefixes = [sys.prefix, sys.exec_prefix]
    same_user = not hasattr(os, "getuid") or (os.getuid() == os.geteuid() and os.getgid() == os.getegid())
    use_user_site = not os.environ.get("PYTHONNOUSERSITE") and same_user
    venv_site = []
    for directory in (executable.parent, executable.parent.parent):
        config = directory / "pyvenv.cfg"
        if config.is_file():
            settings = dict((key.strip().lower(), value.strip().lower())
                            for line in config.read_text(encoding="utf-8").splitlines()
                            for key, sep, value in (line.partition("="),) if sep)
            if settings.get("include-system-site-packages") != "true":
                prefixes = []
                use_user_site = False
            venv_site = site.getsitepackages([str(directory)])
            break
    sites = venv_site
    if use_user_site:
        sites.append(site.getusersitepackages())
    if prefixes:
        sites.extend(site.getsitepackages(prefixes))
    paths = []

    def include(entry):
        path = Path(entry)
        if path.is_absolute() and not below(path.resolve(), REPO) and str(path) not in paths:
            paths.append(str(path))
            return True
        return False

    for entry in [*external, *sys.path]:
        include(entry)
    for entry in sites:
        if not include(entry):
            continue
        for pth in sorted(Path(entry).glob("*.pth")):
            if pth.name.startswith(".") or not pth.is_file() or below(pth.resolve(), REPO):
                continue
            # Only read path entries. Executable .pth lines and site hooks
            # are outside the scope of this static discovery.
            with pth.open(encoding="utf-8", errors="replace") as handle:
                for line in handle:
                    if line.strip() and not line.startswith(("#", "import ", "import\t")):
                        include(Path(entry) / line.rstrip())
    modules = {}
    for name in ("ltsep", "ROOT", "numpy", "scipy", "pandas", "matplotlib"):
        spec = importlib.machinery.PathFinder.find_spec(name, paths)
        locations = ([spec.origin] if spec.origin else list(spec.submodule_search_locations or ())) if spec else []
        modules[name] = {"state": "visible" if locations else "not_visible", "locations": locations[:4]}
        if len(locations) > 4:
            modules[name]["additional_locations"] = len(locations) - 4
    return modules


def control_open(path):
    try:
        with path.open("rb") as handle:
            return {"state": "readable" if handle.read(1) else "empty"}
    except OSError as error:
        return {"state": "open_failed", "errno": error.errno}


def capability_child(expected_abi):
    allowed, denied = (REPO / name for name in CONTROL_FILES)
    before = [control_open(path) for path in (allowed, denied)]
    result = {"before": before, "restriction": {"state": "not_attempted"}, "after": None}
    if expected_abi >= 3 and all(item["state"] == "readable" for item in before):
        try:
            abi = confine([allowed], None)
            result["restriction"] = {"state": "installed", "abi": abi}
            result["after"] = [control_open(path) for path in (allowed, denied)]
        except LandlockError as error:
            result["restriction"] = {"state": "failed", "stage": error.stage, "errno": error.errno}
        except OSError as error:
            result["restriction"] = {"state": "failed", "stage": "allowlist_target", "errno": error.errno}
    print(json.dumps(result, separators=(",", ":")))


CAPABILITY_CHILD_RUNNER = """\
import hashlib
from pathlib import Path
import sys
path, expected, abi = sys.argv[1:]
raw = Path(path).read_bytes()
if hashlib.sha256(raw).hexdigest() != expected:
    raise SystemExit(1)
scope = {"__name__": "_kaonlt_capability_child", "__file__": path}
exec(compile(raw, path, "exec"), scope)
scope["capability_child"](int(abi))
"""
CAPABILITY_OPEN = re.compile(
    rb'^(?P<syscall>open|openat|openat2|creat)\((?:(?P<dirfd>AT_FDCWD|-?[0-9]+)(?:<[^>]*>)?, )?'
    rb'"(?P<path>(?:[^"\\]|\\(?:[\\\"abfnrtv]|[0-7]{1,3}|x[0-9a-fA-F]{2}))*)"'
)
CAPABILITY_OPEN_FLAGS = re.compile(rb", ([A-Z0-9_|]+)\)")


def capture_capability(command):
    import resource
    import selectors
    import time

    deadline = time.monotonic() + CAPABILITY_TIMEOUT
    limits = {"child": 4096, "trace": 262144}
    captured = {name: bytearray() for name in limits}

    def disable_core_dump():
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))

    with subprocess.Popen(command, cwd=REPO, env={**capability_environment(), "LC_ALL": "C"},
                          stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          start_new_session=True, preexec_fn=disable_core_dump) as process:
        try:
            with selectors.DefaultSelector() as selector:
                selector.register(process.stdout, selectors.EVENT_READ, "child")
                selector.register(process.stderr, selectors.EVENT_READ, "trace")
                while selector.get_map():
                    remaining = deadline - time.monotonic()
                    if remaining <= 0:
                        return "trace_timeout", None, b"", b""
                    for key, _ in selector.select(remaining):
                        name = key.data
                        data = os.read(key.fd, min(16384, limits[name] - len(captured[name]) + 1))
                        if not data:
                            selector.unregister(key.fileobj)
                        else:
                            captured[name].extend(data)
                            if len(captured[name]) > limits[name]:
                                return "trace_capture_limit", None, b"", b""
            code = process.wait(timeout=max(0, deadline - time.monotonic()))
            return None, code, bytes(captured["child"]), bytes(captured["trace"])
        except subprocess.TimeoutExpired:
            return "trace_timeout", None, b"", b""
        finally:
            if process.returncode is None:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait()


def capability_trace(raw, allowed, denied, *, restricted):
    lines = raw.splitlines(keepends=True)
    if not lines or lines[-1] != b"+++ exited with 0 +++\n":
        return False, False
    allowed, denied = os.fsencode(allowed), os.fsencode(denied)
    controls = {allowed, denied}
    observations = []
    for line in lines[:-1]:
        call = CAPABILITY_OPEN.match(line)
        result = OPEN_RESULT.search(line.rstrip())
        if call is None or result is None:
            return False, False
        path = codecs.escape_decode(call["path"])[0]
        target = codecs.escape_decode(result[1])[0] if result[1] else None
        if path not in controls and target not in controls:
            continue
        flag_text = CAPABILITY_OPEN_FLAGS.fullmatch(line, call.end(), result.start())
        if (path not in controls or (target is not None and target != path)
                or (call["syscall"], call["dirfd"]) not in {(b"open", None), (b"openat", b"AT_FDCWD")}
                or flag_text is None):
            return False, False
        flags = sorted(flag_text[1].split(b"|"))
        if b"O_PATH" in flags and b"O_RDONLY" in flags:
            # strace can show the zero access bits as O_RDONLY for O_PATH.
            flags.remove(b"O_RDONLY")
        observations.append((path, flags, result[3] or b"opened"))

    read_flags = [b"O_CLOEXEC", b"O_RDONLY"]
    read_allowed = (allowed, read_flags, b"opened")
    expected = [read_allowed, (denied, read_flags, b"opened")]
    if restricted:
        # confine() opens the allowed file to install its Landlock rule.
        expected.extend(((allowed, [b"O_CLOEXEC", b"O_NOFOLLOW", b"O_PATH"], b"opened"),
                         read_allowed, (denied, read_flags, b"EACCES")))
    complete = observations == expected
    return complete, restricted and complete


def probe_capability(tracer, owner_sha, abi, receipt):
    with Path(tracer).open("rb") as handle:
        if handle.read(4) != b"\x7fELF":
            return "tracer_not_native"
    command = [tracer, *OPEN_TRACE_OPTIONS, sys.executable, "-I", "-S", "-B", "-c",
               CAPABILITY_CHILD_RUNNER, str(OWNER), owner_sha, str(max(abi, 0))]
    failure, code, output, trace = capture_capability(command)
    receipt["exit_code"] = code
    if failure:
        return failure
    if code != 0:
        if b"ptrace" in trace and b"Operation not permitted" in trace:
            return "ptrace_denied"
        return "tracer_or_child_failed"
    try:
        child = json.loads(output)
        before, after = child["before"], child["after"]
        restriction = child["restriction"]
        restricted = restriction["state"] == "installed"
    except (ValueError, TypeError, KeyError):
        return "invalid_child_receipt"
    # Keep only structured observations in the public-facing terminal record.
    if (set(child) != {"before", "after", "restriction"} or not isinstance(restriction, dict)
            or restriction["state"] not in {"installed", "failed", "not_attempted"}):
        return "invalid_child_receipt"
    for pair in (before,) if after is None else (before, after):
        if not isinstance(pair, list) or len(pair) != 2 or any(
                not isinstance(item, dict) or item.get("state") not in {"readable", "empty", "open_failed"}
                or set(item) - {"state", "errno"} or type(item.get("errno", 0)) is not int for item in pair):
            return "invalid_child_receipt"
    receipt["controls"] = {"before": before, "after": after, "restriction": {"state": restriction["state"]}}
    for key in ("abi", "errno"):
        if key in restriction and (type(restriction[key]) is int or restriction[key] is None):
            receipt["controls"]["restriction"][key] = restriction[key]
    if restriction.get("stage") in ("platform", "abi", "ruleset", "rule", "restriction", "allowlist_target"):
        receipt["controls"]["restriction"]["stage"] = restriction["stage"]
    complete, denied = capability_trace(trace, *(REPO / name for name in CONTROL_FILES), restricted=restricted)
    receipt.update(trace_state="complete" if complete else "incomplete_or_unexpected", trace_denial=denied)
    if before != [{"state": "readable"}] * 2:
        return "initial_controls_unreadable"
    if restriction["state"] == "failed":
        return "landlock_restriction_failed"
    if abi >= 3 and (restriction != {"state": "installed", "abi": abi} or after != [
            {"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}]):
        return "child_controls_failed"
    if not complete or (abi >= 3 and not denied):
        return "trace_missing_or_unexpected"
    receipt["state"] = "usable"
    return None


def observe_capabilities(expected, receipt, failures):
    import platform

    source, landlock, tracer = (receipt[key] for key in ("source", "landlock", "tracer"))
    machine = platform.machine()
    receipt["runtime"] = {"platform": sys.platform, "architecture": machine, "kernel": platform.release(),
                          "python": sys.version.split()[0], "interpreter": sys.executable,
                          "resolved_interpreter": str(Path(sys.executable).resolve())}
    try:
        source_failure = capability_source(expected, source)
    except subprocess.CalledProcessError as error:
        source["git_exit_code"] = error.returncode
        source_failure = "local_git_observation_failed"
    except (OSError, RuntimeError, subprocess.SubprocessError, UnicodeError) as error:
        source["errno"] = getattr(error, "errno", None)
        source_failure = "local_source_observation_failed"
    source["state"] = "blocked" if source_failure else "local_match"
    if source_failure:
        failures.append(source_failure)

    try:
        receipt["modules"] = capability_modules()
        if any(module["state"] == "not_visible" for module in receipt["modules"].values()):
            failures.append("dependencies_not_visible")
    except (OSError, RuntimeError, ImportError, ValueError) as error:
        receipt["module_discovery_errno"] = getattr(error, "errno", None)
        failures.append("module_discovery_failed")

    supported = sys.platform == "linux" and machine in LANDLOCK_ARCHITECTURES
    abi = -1
    if supported:
        try:
            abi, landlock["errno"] = landlock_abi(landlock_library())
        except (OSError, AttributeError) as error:
            landlock["errno"] = getattr(error, "errno", None)
        landlock["abi"] = abi if abi >= 0 else None
        landlock["state"] = "query_failed" if abi < 0 else "insufficient" if abi < 3 else "sufficient"
        if abi < 3:
            failures.append("landlock_abi_query_failed" if abi < 0 else "landlock_abi_below_3")
    else:
        landlock["state"] = "unsupported_platform"
        failures.append("unsupported_landlock_platform")

    try:
        tracer["path"] = capability_binary("strace")
        if not tracer["path"]:
            tracer["state"] = "unavailable"
            failures.append("tracer_unavailable")
        elif supported and not source_failure:
            tracer["state"] = "blocked"
            owner_sha = source["files"][SOURCE_PATHS[0]]["sha256"]
            trace_failure = probe_capability(tracer["path"], owner_sha, abi, tracer)
            if trace_failure:
                failures.append(trace_failure)
        else:
            tracer["state"] = "present_unverified"
    except (OSError, RuntimeError, subprocess.SubprocessError, ValueError) as error:
        tracer.update(state="blocked", errno=getattr(error, "errno", None))
        failures.append("tracer_observation_failed")


def capabilities_only(arguments):
    expected = capability_expected(arguments)
    receipt = {"schema": CAPABILITY_SCHEMA, "source": {"state": "not_checked", "expected": expected, "files": {}},
               "landlock": {"state": "not_checked", "abi": None, "errno": None},
               "tracer": {"state": "not_checked", "trace_state": "not_checked"}, "modules": {},
               "unverified": ["remote publication", "third-party imports and site hooks",
                              "full owner isolation", "storage", "ROOT analysis", "equivalence"]}
    failures = []
    if expected is None:
        failures.append("invalid_capability_arguments")
    elif not (sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode):
        failures.append("requires_python_I_S_B")
    else:
        try:
            observe_capabilities(expected, receipt, failures)
        except KeyboardInterrupt:
            failures.append("capability_observation_interrupted")
        except (OSError, RuntimeError) as error:
            receipt["observation_errno"] = getattr(error, "errno", None)
            failures.append("runtime_observation_failed")
    exit_code = int(bool(failures))
    receipt.update(status="blocked" if failures else "scoped_capability_established", exit_code=exit_code,
                   first_blocker=failures[0] if failures else None, additional_failures=failures[1:])
    print(json.dumps(receipt, sort_keys=True, separators=(",", ":")))
    return exit_code


IMPORT_FLAG = "--imports-only"
IMPORT_VOLATILE = "--expected-volatile"
IMPORT_SCOPE = "_kaonlt_confined_imports"
IMPORT_SCHEMA = "kaonlt_5f_isolated_imports/v1"
IMPORT_SPEC_LIMIT = 64 * 1024
IMPORT_RECEIPT_LIMIT = 128 * 1024
IMPORT_SOURCE_LIMIT = 4 * 1024 * 1024
IMPORT_MODULES = ("ROOT", "ltsep", "numpy", "scipy", "scipy.integrate", "pandas",
                  "matplotlib", "matplotlib.pyplot", "uproot", "root_numpy")
IMPORT_CALLERS = {
    "reader": ("src/cuts/rand_sub.py", "Plot_LTSep"),
    "normalization": ("src/normalize/get_eff_charge.py", "Plot_LTSep"),
    "charge": ("src/setup/findEffectiveCharge.py",),
    "efficiency": ("src/setup/getDataTable.py",),
    "sum": ("src/setup/calcTotalEffectiveCharge.py",),
}
IMPORT_CACHES = ("HOME", "TMPDIR", "XDG_CACHE_HOME", "MPLCONFIGDIR")
IMPORT_UNKNOWN = ("remote publication", "interactive parent installed_paths parity",
                  "ordinary pre-confinement startup parity", "upstream scientific isolation",
                  "comparison readiness", "ROOT equivalence", "production and scientific results")


class ImportProbeError(ValueError):
    pass


def imports_require(condition, reason):
    if not condition:
        raise ImportProbeError(reason)


def imports_invocation(arguments):
    options = [arg.split("=", 1)[0] for arg in arguments]
    return any((option.startswith("--i") and IMPORT_FLAG.startswith(option))
               or (option.startswith("--expected-v") and IMPORT_VOLATILE.startswith(option)) for option in options)


def imports_arguments(arguments):
    required = {"--spec", "--expected-published", IMPORT_VOLATILE}
    if arguments.count(IMPORT_FLAG) != 1:
        return None
    values = [arg for arg in arguments if arg != IMPORT_FLAG]
    if len(values) != 2 * len(required):
        return None
    options = dict(zip(values[::2], values[1::2]))
    if set(options) != required or any(value.startswith("-") for value in options.values()):
        return None
    if not re.fullmatch(r"[0-9a-f]{40}", options["--expected-published"]):
        return None
    return options


def imports_path(value):
    imports_require(isinstance(value, (str, Path)) and len(os.fsencode(value)) <= 2048,
                    "invalid_path_value")
    path = Path(value)
    imports_require(path.is_absolute() and ".." not in path.parts
                    and not any(c in os.fspath(value) for c in ("\0", "\n", "\r")),
                    "relative_or_ambiguous_path")
    return path


def imports_signature(info):
    return (info.st_dev, info.st_ino, info.st_mode, info.st_uid, info.st_gid)


def imports_role(value, *, canonical=False, kind="directory"):
    path = imports_path(value)
    target = path.resolve(strict=True)
    info = target.stat()
    permitted = {"directory": stat.S_ISDIR, "file": stat.S_ISREG, "platform": lambda mode:
                 stat.S_ISDIR(mode) or stat.S_ISREG(mode) or stat.S_ISCHR(mode)}
    imports_require(permitted[kind](info.st_mode)
                    and (not canonical or target == path and os.fspath(value) == str(path)),
                    "unsafe_role_layout")
    aliases = [(str(component), imports_signature(component.lstat()), os.readlink(component))
               for component in (*reversed(path.parents), path) if component.is_symlink()]
    record = {"lexical": str(path), "canonical": str(target), "kind": kind,
              "identity": imports_signature(info), "aliases": aliases}
    if kind == "file":
        record["file_state"] = (info.st_size, info.st_mtime_ns, info.st_ctime_ns)
    return record


def imports_read(path, maximum, *, dir_fd=None):
    fd = os.open(path, os.O_RDONLY | os.O_CLOEXEC | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=dir_fd)
    with os.fdopen(fd, "rb") as stream:
        before = os.fstat(stream.fileno())
        imports_require(stat.S_ISREG(before.st_mode) and before.st_size <= maximum, "unsafe_bounded_file")
        raw = stream.read(maximum + 1)
        after = os.stat(path, dir_fd=dir_fd, follow_symlinks=False)
        imports_require(imports_signature(before) == imports_signature(after)
                        and before.st_size == after.st_size == len(raw) <= maximum
                        and before.st_mtime_ns == after.st_mtime_ns
                        and before.st_ctime_ns == after.st_ctime_ns, "file_identity_drift")
    return raw


def imports_spec(value):
    path = imports_path(value)
    info = path.lstat()
    imports_require(path.resolve(strict=True) == path and os.fspath(value) == str(path) and not below(path, REPO)
                    and stat.S_ISREG(info.st_mode) and info.st_uid == os.geteuid()
                    and info.st_nlink == 1 and info.st_mode & 0o7777 in (0o400, 0o600),
                    "unsafe_private_request")
    raw = imports_read(path, IMPORT_SPEC_LIMIT)
    imports_require(imports_signature(path.lstat()) == imports_signature(info), "request_identity_drift")
    return path, raw, imports_signature(info)


def imports_git(executable, *arguments):
    environment = {**capability_environment(), "GIT_OPTIONAL_LOCKS": "0", "GIT_TERMINAL_PROMPT": "0",
                   "GIT_ALLOW_PROTOCOL": "", "GIT_NO_LAZY_FETCH": "1", "GIT_CONFIG_NOSYSTEM": "1",
                   "GIT_CONFIG_GLOBAL": os.devnull}
    environment.pop("LD_LIBRARY_PATH", None)
    return subprocess.check_output(
        [executable, "--no-replace-objects", "-c", "diff.autoRefreshIndex=false",
         "-c", "protocol.allow=never", *arguments],
        cwd=REPO, env=environment, stdin=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=8,
    )


def imports_source(expected):
    identity = {"expected": expected, "files": {}}
    # This is a single-threaded isolated owner. Do not load configured DSOs
    # into its local Git observer before that runtime is approved.
    libraries = os.environ.pop("LD_LIBRARY_PATH", None)
    try:
        failure = capability_source(expected, identity)
    finally:
        if libraries is not None:
            os.environ["LD_LIBRARY_PATH"] = libraries
    imports_require(failure is None, "local_reviewed_identity_mismatch")
    executable = capability_binary("git")
    records = imports_git(executable, "ls-tree", "-rz", expected, "--", *SOURCE_PATHS)
    entries = {}
    for record in records.rstrip(b"\0").split(b"\0"):
        metadata, filename = record.split(b"\t", 1)
        mode, kind, blob = metadata.decode("ascii").split()
        name = os.fsdecode(filename)
        if name not in SOURCE_PATHS and not name.endswith(".py"):
            continue
        path = REPO / name
        imports_require(mode in ("100644", "100755") and kind == "blob"
                        and path.resolve(strict=True) == path, "reviewed_source_layout_mismatch")
        raw = imports_read(path, IMPORT_SOURCE_LIMIT)
        actual = hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()
        imports_require(actual == blob, "reviewed_dependency_bytes_mismatch")
        entries[name] = {"blob": blob, "sha256": hashlib.sha256(raw).hexdigest()}
    imports_require(all(name in entries for name in (*IMPORT_CALLERS_PATHS, *CONTROL_FILES, MERGER,
                    SOURCE_PATHS[0], PROFILE, LOGIN_HELPER))
                    and entries[MERGER]["blob"] == MERGER_BLOB, "frozen_source_missing")
    return identity, entries


IMPORT_CALLERS_PATHS = tuple(value[0] for value in IMPORT_CALLERS.values())


def imports_load_helpers(sources):
    # Both modules contain only standard-library imports and definitions at
    # module scope. Load authenticated bytes without site or path discovery.
    from types import ModuleType

    modules = []
    for relative in CONTROL_FILES:
        path = REPO / relative
        raw = imports_read(path, IMPORT_SOURCE_LIMIT)
        imports_require(hashlib.sha256(raw).hexdigest() == sources[relative]["sha256"], "helper_source_drift")
        module = ModuleType(path.stem)
        module.__file__ = str(path)
        sys.modules[path.stem] = module
        exec(compile(raw, str(path), "exec"), module.__dict__)
        modules.append(module)
    core, checker = modules
    globals().update(FORMAT=checker.FORMAT, MAX_EVIDENCE_BYTES=checker.MAX_EVIDENCE_BYTES,
                     require=core.require, digest=core.digest)
    imports_require(sources[PROFILE]["sha256"] == checker.PINS["profile"], "frozen_profile_mismatch")
    return core, checker


def imports_overlap(a, b):
    return below(a, b) or below(b, a)


def imports_record_paths(records):
    return {Path(record[key]) for record in records for key in ("lexical", "canonical")}


def imports_disjoint(roots, protected, reason):
    imports_require(not any(imports_overlap(root, item) for root in roots for item in protected), reason)


def imports_check_roles(records):
    for role in records:
        imports_require(imports_role(role["lexical"], kind=role["kind"]) == role, "bound_role_retargeted")


def imports_placement(anchor, name, protected, *, attempt=None):
    imports_require(re.fullmatch(r"kaonlt-5f-imports-[0-9a-f]{32}", name) is not None,
                    "invalid_attempt_name")
    imports_check_roles((anchor,))
    parent = Path(anchor["canonical"])
    path = parent / name
    imports_require(path.resolve(strict=False) == path and path.parent == parent, "redirected_attempt")
    imports_disjoint((path,), protected, "private_attempt_overlaps_protected_role")
    if attempt is None:
        imports_require(not os.path.lexists(path), "occupied_attempt")
    else:
        private_identity(path, attempt)
    return path


def imports_create_attempt(anchor, path, protected):
    parent = Path(anchor["canonical"])
    fd = os.open(parent, os.O_RDONLY | os.O_DIRECTORY | os.O_CLOEXEC | os.O_NOFOLLOW)
    try:
        imports_require(imports_signature(os.fstat(fd)) == anchor["identity"], "volatile_anchor_retargeted")
        imports_placement(anchor, path.name, protected)
        os.mkdir(path.name, mode=0o700, dir_fd=fd)
        return os.stat(path.name, dir_fd=fd, follow_symlinks=False)
    finally:
        os.close(fd)


def imports_runtime(config, protected):
    roots = [imports_role(value, canonical=True) for value in config["runtime_roots"]]
    approved = imports_record_paths(roots)
    imports_require(roots and Path("/") not in approved, "missing_or_broad_runtime_roots")
    imports_disjoint(approved, protected, "runtime_root_overlaps_protected_role")
    records = list(roots)

    def bind(value, *, kind="directory", canonical=False, same_root=True):
        role = imports_role(value, kind=kind, canonical=canonical)
        lexical, target = (Path(role[key]) for key in ("lexical", "canonical"))
        imports_require(any(below(lexical, root) and (not same_root or below(target, root)) for root in approved)
                        and any(below(target, root) for root in approved), "unapproved_runtime_path")
        records.append(role)
        return role

    interpreter = bind(sys.executable, kind="file", same_root=False)
    tracer = bind(config["strace"], kind="file", canonical=True)
    for role in (tracer, interpreter):
        path = Path(role["canonical"])
        imports_require(os.access(path, os.X_OK), "runtime_binary_not_executable")
        with path.open("rb") as stream:
            imports_require(stream.read(4) == b"\x7fELF", "runtime_binary_not_native")
    searches = {}
    for label in ("python_paths", "library_paths"):
        roles = [bind(value) for value in config[label]]
        imports_require(len({role["canonical"] for role in roles}) == len(roles), "duplicate_search_alias")
        searches[label] = [role["lexical"] for role in roles]
    for value in sys.path:
        path = imports_path(value)
        if path.exists():
            bind(value, kind="directory" if path.is_dir() else "file")
        else:
            imports_require(any(below(path, root) and below(path.resolve(), root) for root in approved),
                            "unapproved_interpreter_search_path")
    root_environment = {}
    if os.environ.get("ROOTSYS"):
        root_environment["ROOTSYS"] = bind(os.environ["ROOTSYS"])["canonical"]
    system = [imports_role(name, kind="platform") for name in (
        "/etc/ld.so.cache", "/etc/localtime", "/etc/passwd", "/etc/nsswitch.conf", "/etc/fonts",
        "/dev/null", "/dev/urandom", "/sys/devices/system/cpu",
    ) if Path(name).exists()]
    system_targets = [Path(role["canonical"]) for role in system]
    imports_disjoint(system_targets, protected, "platform_grant_overlaps_protected_role")
    imports_require(all(not below(Path(role["lexical"]), REPO) for role in system),
                    "unsafe_platform_grant")
    account = effective_account()
    return {**searches, "interpreter": interpreter, "tracer": tracer, "roots": sorted(map(str, approved)),
            "platform": sorted(map(str, system_targets)), "root_environment": root_environment,
            "binary_paths": sorted({str(Path(role["canonical"]).parent) for role in (interpreter, tracer)}),
            "user": account["name"], "account": account, "roles": [*records, *system]}


def imports_configuration(config, expected_volatile, spec):
    anchor = imports_role(config["volatile_dir"], canonical=True)
    expected = imports_role(expected_volatile, canonical=True)
    imports_require(anchor == expected, "independent_volatile_mismatch")
    parent = Path(anchor["canonical"])
    info = parent.lstat()
    imports_require(info.st_uid == os.geteuid() and not info.st_mode & 0o022
                    and info.st_mode & 0o300 == 0o300, "unsafe_volatile_anchor")
    imports_disjoint((parent,), (REPO, spec), "volatile_anchor_overlaps_checkout_or_request")
    inputs = {name: imports_role(config[name]) for name in ("combined_dir", "skim_dir", "charge_skim_dir")}
    for name in ("skim_dir", "charge_skim_dir"):
        resolved = cache_view(Path(inputs[name]["canonical"]))
        inputs[name + "_cache"] = imports_role(resolved)
    imports_require(inputs["skim_dir_cache"]["canonical"] == inputs["charge_skim_dir_cache"]["canonical"],
                    "skim_cache_role_mismatch")
    from pwd import getpwuid
    home = imports_path(getpwuid(os.geteuid()).pw_dir)
    home_roles = {home, home.resolve()}
    if os.environ.get("HOME"):
        home = imports_path(os.environ["HOME"])
        home_roles.update((home, home.resolve()))
    protected = {REPO, spec, parent, *imports_record_paths(inputs.values())}
    # A venv below HOME is valid. A grant of HOME itself or any ancestor is not.
    runtime = imports_runtime(config, protected)
    imports_require(not any(below(home, Path(root)) for home in home_roles for root in runtime["roots"]),
                    "runtime_root_covers_home")
    imports_require(not any(parent == home or below(home, parent) for home in home_roles),
                    "volatile_anchor_covers_home")
    return anchor, inputs, runtime, (protected - {parent}) | imports_record_paths(runtime["roles"])


def imports_runtime_path(path, runtime):
    path = imports_path(path)
    target = path.resolve()
    return any(below(path, Path(root)) and below(target, Path(root)) for root in runtime["roots"])


def imports_package(runtime, protected):
    """Bind the reviewed installation's pathing layout without loading it."""
    from itertools import islice
    import site

    executable = Path(runtime["interpreter"]["lexical"])
    venv = executable.parent.parent
    prefixes = list(dict.fromkeys((sys.prefix, sys.exec_prefix)))
    cfg = venv / "pyvenv.cfg"
    paths = [*runtime["python_paths"], *sys.path]
    if cfg.is_file():
        imports_require(imports_runtime_path(cfg, runtime), "unapproved_venv_configuration")
        settings = dict(tuple(item.strip().lower() for item in line.split("=", 1))
                        for line in imports_read(cfg.resolve(strict=True), IMPORT_SPEC_LIMIT).decode().splitlines()
                        if "=" in line)
        paths.extend(site.getsitepackages([str(venv)]))
        if settings.get("include-system-site-packages") != "true":
            prefixes = []
    if prefixes:
        paths.extend(site.getsitepackages(prefixes))
    package = None
    for value in dict.fromkeys(paths):
        path = Path(value)
        if not path.is_dir() or not imports_runtime_path(path, runtime):
            continue
        init = path / "ltsep/__init__.py"
        if init.is_file():
            imports_require(imports_runtime_path(init, runtime), "installed_package_alias_escape")
            package = imports_role(init.parent)
            break
    imports_require(package is not None, "ltsep_installation_not_visible_in_approved_search")
    pathing = Path(package["canonical"]) / "PATH_TO_DIR"
    imports_require(imports_runtime_path(pathing, runtime) and pathing.is_dir(), "unapproved_ltsep_pathing_layout")
    matching = []
    for index, config in enumerate(sorted(islice(pathing.glob("*.path"), 129))):
        imports_require(index < 128 and config.resolve(strict=True) == config,
                        "unsafe_ltsep_path_configuration_layout")
        raw = imports_read(config, IMPORT_SPEC_LIMIT)
        fields = dict((key.strip(), value.strip().replace("$" + "{USER}", runtime["user"]))
                      for line in raw.decode().splitlines()
                      for key, sep, value in (line.partition("="),) if sep)
        checkout = Path(fields.get("LTANAPATH", ""))
        if checkout.is_absolute() and checkout.resolve() == REPO:
            matching.append((config, raw, fields))
    imports_require(len(matching) == 1, "ltsep_checkout_configuration_not_unique")
    config, raw, fields = matching[0]
    util = imports_role(fields.get("UTILPATH", ""))
    declared = {key: imports_path(fields[key]) for key in ("ROOTPATH", "REPLAYPATH", "SIMCPATH")
                if key in fields and Path(fields[key]).is_absolute()}
    external_inputs = imports_record_paths((util,)) | {path for role in declared.values()
                                                      for path in (role, role.resolve())}
    imports_disjoint(map(Path, (*runtime["roots"], *runtime["platform"])), external_inputs,
                     "runtime_grant_covers_ltsep_inputs")
    runtime["roles"].extend((package, util, imports_role(config, canonical=True, kind="file")))
    runtime["package"] = package
    runtime["path_config"] = {"path": str(config), "sha256": hashlib.sha256(raw).hexdigest()}
    runtime["utility"] = util
    runtime["declared_inputs"] = {key: [str(path), str(path.resolve())] for key, path in declared.items()}
    protected.update(external_inputs)


def imports_environment(runtime, scratch):
    # Keep the run_child environment exactly, including an unset ROOTSYS.
    return {
        **GIT_ENV, "PATH": os.pathsep.join(runtime["binary_paths"]),
        "PYTHONPATH": os.pathsep.join(runtime["python_paths"]), "PYTHONNOUSERSITE": "1",
        "LD_LIBRARY_PATH": os.pathsep.join(runtime["library_paths"]),
        **dict.fromkeys(IMPORT_CACHES, str(scratch)),
        "USER": runtime["user"], "LOGNAME": runtime["user"], "LC_ALL": "C",
        "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", **runtime["root_environment"],
    }


IMPORT_RUNNER = """\
import hashlib
import os
from pathlib import Path
import sys
path, owner_sha, job_path, job_sha, phase = sys.argv[1:]
def verified(path, expected, maximum):
    with open(path, "rb") as stream:
        raw = stream.read(maximum + 1)
    if len(raw) > maximum or hashlib.sha256(raw).hexdigest() != expected:
        raise SystemExit(3)
    return raw
raw = verified(path, owner_sha, 4194304)
job = verified(job_path, job_sha, 4194304)
scope = {"__name__": "_kaonlt_confined_imports", "__file__": path}
exec(compile(raw, path, "exec"), scope)
scope["imports_child_entry"](job, phase, job_path, job_sha, owner_sha)
"""


def imports_job(side, here, attempt, runtime, inputs, sources, anchor, abi):
    code = sorted(str(REPO / name) for name in sources if name.endswith(".py")
                  and name != SOURCE_PATHS[3] and name != MERGER)
    # Python may list source directories. The authenticated login helper
    # resolves without a checkout-root listing grant.
    list_paths = sorted({str(Path(path).parent) for path in code})
    allowed = attempt / (side + "-allow.txt")
    denied = attempt / (side + "-deny.txt")
    diagnostics = attempt / (side + "-diagnostics")
    read = sorted(set([*runtime["roots"], *runtime["platform"], *code, str(allowed),
                       str(diagnostics / "job.json")]))
    if side != "native":
        read.append(str(here))
    forbidden = (imports_record_paths(inputs.values()) | imports_record_paths((runtime["utility"],))
                 | {Path(path) for paths in runtime["declared_inputs"].values() for path in paths}
                 | {REPO / "input", (REPO / "input").resolve(), REPO / "log", (REPO / "log").resolve()})
    return {"side": side, "directory": str(here), "scratch": str(here / "scratch"),
            "diagnostics": str(diagnostics),
            "write": str(here if side == "native" else here / "scratch"),
            "read": read, "list": list_paths, "allow": str(allowed), "deny": str(denied),
            "forbidden_inputs": sorted(map(str, forbidden)),
            "sources": {name: sources[name] for name in sources}, "runtime": runtime,
            "inputs": inputs, "volatile": anchor["canonical"], "abi": abi}


def imports_restrict_process():
    # Landlock ABI 3 bounds file access. Also prevent socket creation and
    # session/process-group changes so startup hooks cannot make network
    # connections or move a descendant out of the owner's timeout group.
    class Filter(ctypes.Structure):
        _fields_ = [("code", ctypes.c_ushort), ("jt", ctypes.c_ubyte),
                    ("jf", ctypes.c_ubyte), ("k", ctypes.c_uint32)]

    class Program(ctypes.Structure):
        _fields_ = [("len", ctypes.c_ushort), ("filter", ctypes.POINTER(Filter))]

    architecture, syscalls = {
        "x86_64": (0xC000003E, (41, 53, 109, 112)),
        "aarch64": (0xC00000B7, (198, 199, 154, 157)),
    }[os.uname().machine]
    load_word, equal, return_value = 0x20, 0x15, 0x06
    allow, deny = 0x7FFF0000, 0x00050000 | errno.EACCES
    rules = [(load_word, 0, 0, 4), (equal, 1, 0, architecture), (return_value, 0, 0, deny),
             (load_word, 0, 0, 0)]
    for syscall in (*syscalls, *(number | 0x40000000 for number in syscalls)):
        rules.extend(((equal, 0, 1, syscall), (return_value, 0, 0, deny)))
    rules.append((return_value, 0, 0, allow))
    array = (Filter * len(rules))(*(Filter(*rule) for rule in rules))
    program = Program(len(array), array)
    libc = landlock_library()
    imports_require(libc.prctl(22, 2, ctypes.byref(program), 0, 0) == 0, "import_process_filter_refused")


def imports_child_entry(raw, phase, job_path, job_sha, owner_sha):
    """Private runner entry. The CLI exposes no internal worker argument."""
    job = json.loads(raw)
    here, scratch = Path(job["directory"]), Path(job["scratch"])
    diagnostics = Path(job["diagnostics"])
    imports_require(Path.cwd() == here and Path(job_path) == diagnostics / "job.json" and scratch == here / "scratch"
                    and diagnostics == here.parent / (job["side"] + "-diagnostics")
                    and job["side"] in ("native", "relocated", "resolver"), "unexpected_import_worker")
    private_identity(here)
    private_identity(scratch)
    private_identity(diagnostics)
    allowed, denied = Path(job["allow"]), Path(job["deny"])
    if phase == "bootstrap":
        imports_require(sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode,
                        "unisolated_bootstrap")
        before = [control_open(path) for path in (allowed, denied)]
        imports_require(before == [{"state": "readable"}] * 2, "initial_controls_unreadable")
        abi = confine(job["read"], Path(job["write"]), list_paths=job["list"])
        imports_require(abi == job["abi"], "worker_landlock_abi_mismatch")
        imports_restrict_process()
        after = [control_open(path) for path in (allowed, denied)]
        imports_require(after == [{"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}],
                        "worker_controls_failed")
        # Preserve the executable spelling and normal -B site/venv processing,
        # with Landlock inherited across exec before any executable site hook.
        result = {"before": before, "after": after, "abi": abi, "pid": os.getpid(), "sid": os.getsid(0),
                  "socket_and_group_filter": True}
        with (scratch / "bootstrap.json").open("xb") as stream:
            stream.write(json.dumps(result, separators=(",", ":")).encode())
        executable = job["runtime"]["interpreter"]["lexical"]
        os.execve(executable, [executable, "-B", "-c", IMPORT_RUNNER, str(OWNER), owner_sha,
                              job_path, job_sha, "confined"], imports_environment(job["runtime"], scratch))
    imports_require(phase == "confined" and sys.flags.dont_write_bytecode and not sys.flags.no_site
                    and not sys.flags.isolated and sys.executable == job["runtime"]["interpreter"]["lexical"],
                    "unexpected_confined_invocation")
    bootstrap = json.loads(imports_read(scratch / "bootstrap.json", 4096))
    imports_require(bootstrap.get("pid") == os.getpid() and bootstrap.get("abi") == job["abi"]
                    and control_open(denied) == {"state": "open_failed", "errno": errno.EACCES},
                    "missing_inherited_confinement")
    imports_worker(job, job_sha)


def imports_origin(module, job, *, source=None):
    path = imports_path(module.__file__)
    target = path.resolve(strict=True)
    if source:
        imports_require(path == target == REPO / source and source in job["sources"], "wrong_reader_origin")
        raw = imports_read(target, IMPORT_SOURCE_LIMIT)
        imports_require(hashlib.sha256(raw).hexdigest() == job["sources"][source]["sha256"], "reader_source_drift")
    else:
        imports_require(imports_runtime_path(path, job["runtime"]), "wrong_runtime_module_origin")
    return {"lexical": str(path), "canonical": str(target)}


def imports_site_paths(paths, runtime):
    imports_require(len(paths) <= 128 and len(set(paths)) == len(paths), "ambiguous_effective_search_path")
    return [str(imports_path(path)) for path in paths if imports_runtime_path(path, runtime)]


def imports_resolver_observation(job):
    import ast

    original_login = os.getlogin
    name = check_worker_account(job["runtime"]["account"])
    load_confined_login_helper(job["sources"])
    resolved, package = installed_paths(expected_user=name)
    validate_kaon_callers(resolved)
    imports_require(package == Path(job["runtime"]["package"]["canonical"])
                    and set(resolved) == set(IMPORT_CALLERS), "installed_resolver_package_mismatch")
    # Reuse only the reviewed path expression. The charge script executes
    # scientific file operations at module scope and must never be imported.
    charge = REPO / IMPORT_CALLERS["charge"][0]
    raw = imports_read(charge, IMPORT_SOURCE_LIMIT)
    imports_require(hashlib.sha256(raw).hexdigest() == job["sources"][IMPORT_CALLERS["charge"][0]]["sha256"],
                    "charge_resolver_source_drift")
    nodes = [node for node in ast.parse(raw, filename=str(charge)).body
             if isinstance(node, ast.FunctionDef) and node.name == "resolve_skim_outpath"]
    imports_require(len(nodes) == 1, "charge_presence_expression_missing")
    scope = {"os": os}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(charge), "exec"), scope)
    presence = scope["resolve_skim_outpath"](resolved["charge"]["SKIMPATH"], ANATYPE)
    charge_path = imports_role(presence)
    imports_require(charge_path["canonical"] == job["inputs"]["charge_skim_dir"]["canonical"]
                    and str(cache_view(Path(charge_path["canonical"]))) == job["inputs"]["skim_dir_cache"]["canonical"],
                    "resolver_charge_presence_mismatch")
    outcomes = {}
    for side, fields in resolved.items():
        volatile = imports_role(fields["VOLATILEPATH"])
        util = imports_role(fields["UTILPATH"])
        checkout = imports_role(fields["LTANAPATH"])
        outpath = imports_path(fields["OUTPATH"])
        imports_require(volatile["canonical"] == job["volatile"], "installed_volatile_mismatch")
        imports_require(util["canonical"] == job["runtime"]["utility"]["canonical"], "resolver_utility_mismatch")
        mode = IMPORT_CALLERS[side][1:]
        if mode:
            expected = REPO / "OUTPUT" / "Analysis" / ANALYSIS_LEAF
            imports_require(outpath == Path(fields["LTANAPATH"]) / "OUTPUT" / "Analysis" / ANALYSIS_LEAF
                            and outpath.resolve(strict=True) == expected.resolve(strict=True)
                            and str(outpath.resolve()) == job["inputs"]["combined_dir"]["canonical"],
                            "resolver_plot_combined_mismatch")
        # The no-mode OUTPATH is recorded separately and is not a combined
        # input. Charge redirects its table and efficiency uses UTILPATH.
        skim = imports_path(fields["SKIMPATH"])
        outcomes[side] = {"caller": IMPORT_CALLERS[side][0], "mode": list(mode), "anatype": fields["ANATYPE"],
                          "checkout": checkout["canonical"], "utility": util["canonical"],
                          "volatile": volatile["canonical"], "outpath": [str(outpath), str(outpath.resolve())],
                          "skimpath": [str(skim), str(skim.resolve())]}
    return {"callers": outcomes, "charge_presence": charge_path,
            "cache": job["inputs"]["skim_dir_cache"]["canonical"],
            "login_fallback_used": os.getlogin is not original_login}


def imports_worker(job, job_sha):
    import importlib
    import importlib.metadata
    import inspect

    side, runtime = job["side"], job["runtime"]
    result = {"side": side, "job_sha256": job_sha, "pid": os.getpid(), "sid": os.getsid(0),
              "stage": "site_paths", "modules": {}, "root_batch": False, "typed_reader": False}

    def load(name, relative=None):
        result["stage"] = name
        module = importlib.import_module(name)
        origin = imports_origin(module, job, source=relative)
        result["modules"][name] = {**origin, "version": str(getattr(module, "__version__", ""))[:128] or None}
        return module

    def direct_caller(label):
        relative = IMPORT_CALLERS[label][0]
        module = load(Path(relative).stem, relative)
        return caller_fields(module.lt, runtime["account"]["name"])

    try:
        # Python adds the -c empty entry after site initialization. Replace
        # that one entry with the ordinary script directory before imports.
        imports_require(sys.path and sys.path[0] == "", "unexpected_initial_script_path")
        sys.path[0] = str(OWNER.parent)
        search = imports_site_paths(sys.path[1:], runtime)
        imports_require(search == sys.path[1:] and search[:len(runtime["python_paths"])] == runtime["python_paths"],
                        "effective_site_path_outside_reviewed_order")
        imports_require(not any(name in sys.modules for name in (*IMPORT_MODULES, "rand_sub", "get_eff_charge")),
                        "site_hook_preloaded_probe_dependency")
        result["python_paths"] = list(sys.path)
        result["start"] = {"interpreter": sys.executable, "prefix": sys.prefix, "base_prefix": sys.base_prefix,
                           "python": sys.version.split()[0], "cwd": str(Path.cwd()),
                           "site_processed": not sys.flags.no_site, "no_bytecode": sys.flags.dont_write_bytecode}
        result["stage"] = "reviewed_helpers"
        core, _ = imports_load_helpers(job["sources"])
        if side == "resolver":
            result["stage"] = "installed_paths"
            try:
                login = os.getlogin()
            except OSError as error:
                result["detached_login"] = {"state": "failed", "errno": error.errno}
            else:
                imports_require(login == check_worker_account(runtime["account"]), "confined_login_identity_mismatch")
                result["detached_login"] = {"state": "available"}
        else:
            add_source_paths()
            root = load("ROOT")
        result["search_before_ltsep"] = list(sys.path)
        spec = importlib.machinery.PathFinder.find_spec("ltsep", sys.path)
        imports_require(spec is not None and spec.origin
                        and Path(spec.origin).resolve() == Path(runtime["package"]["canonical"]) / "__init__.py",
                        "ltsep_effective_origin_mismatch")
        if side == "resolver":
            result["stage"] = "installed_paths"
            result["resolver"] = imports_resolver_observation(job)
        ltsep = load("ltsep")
        for name in ("Root", "Misc"):
            definition = imports_path(inspect.getfile(getattr(ltsep, name)))
            imports_require(below(definition.resolve(strict=True), Path(runtime["package"]["canonical"])),
                            "ltsep_defining_source_mismatch")
            result["modules"]["ltsep"][name] = str(definition.resolve())
        if result["modules"]["ltsep"]["version"] is None:
            try:
                result["modules"]["ltsep"]["version"] = importlib.metadata.version("ltsep")[:128]
            except importlib.metadata.PackageNotFoundError:
                pass
        if side != "resolver":
            load("numpy")
            result["stage"] = "root_batch"
            root.gROOT.SetBatch(True)
            root.TH1.AddDirectory(False)
            result["root_batch"] = bool(root.gROOT.IsBatch())
            result["modules"]["ROOT"]["version"] = str(root.gROOT.GetVersion())[:128]
            imports_require(result["root_batch"] and bool(result["modules"]["ROOT"]["version"]), "root_batch_unverified")
            result["stage"] = "login_guard"
            require_fresh_direct_callers()
            result["login_guard"] = confined_login(runtime["account"], job["sources"])
            result["detached_login"] = result["login_guard"]["detached"]
            load("background_config", "src/utility/background_config.py")
            if side == "relocated":
                load("getRunNumbers", "src/setup/getRunNumbers.py")
            load("prompt_trees", "src/utility/prompt_trees.py")
            result["stage"] = "typed_reader"
            core.load_payload_reader(root)
            result["typed_reader"] = True
            callers = {}
            if side == "native":
                os.environ["LT_JOINT_D_SKIM_INPUT_DIR"] = job["inputs"]["skim_dir"]["lexical"]
                callers["reader"] = direct_caller("reader")
            else:
                os.environ["LT_JOINT_D_SKIM_INPUT_DIR"] = ""
            load("apply_cuts", "src/cuts/apply_cuts.py")
            load("joint_d_statistics", "src/cuts/joint_d_statistics.py")
            result["login_changed_before_normalization"] = result["login_guard"]["fallback_used"]
            callers["normalization"] = direct_caller("normalization")
            result["direct_callers"] = callers
            for name in IMPORT_MODULES:
                if name not in result["modules"]:
                    load(name)
            imports_require(not ({"findEffectiveCharge", "getDataTable", "calcTotalEffectiveCharge"} & sys.modules.keys()),
                            "unexpected_setup_module")
        result["effective_search_paths"] = list(sys.path)
        here = Path(job["directory"])
        for value in sys.path:
            path = here / value
            target = path.resolve()
            imports_require(below(target, REPO) or below(target, here) or imports_runtime_path(path, runtime),
                            "module_changed_search_to_unapproved_path")
        result["stage"] = "complete"
        result["failure"] = None
    except (Exception, SystemExit, KeyboardInterrupt) as error:
        result["failure"] = {"type": type(error).__name__, "errno": getattr(error, "errno", None)}
        if isinstance(error, ImportProbeError):
            result["failure"]["reason"] = str(error)
        if isinstance(error, ModuleNotFoundError) and re.fullmatch(r"[\w.]{1,128}", error.name or ""):
            result["failure"]["dependency"] = error.name
    output = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    imports_require(len(output) <= IMPORT_RECEIPT_LIMIT, "child_receipt_too_large")
    with (Path(job["scratch"]) / "imports.json").open("xb") as stream:
        stream.write(output)


IMPORT_CONTROL_EVENTS = (("allow", b"readable"), ("deny", b"readable"), ("allow", "setup"),
                         ("allow", b"readable"), ("deny", b"EACCES"), ("deny", b"EACCES"))


def import_read_diagnostic(path, number, line, requested, descriptor, flags, phase):
    result = WORKER_OPEN_RESULT.search(line)
    fd = re.match(rb" = ([0-9]+)<", line[result.start():])[1]
    return {"trace": path.name, "line": number, "syscall": WORKER_OPEN.match(line)["call"].decode(),
            "request": os.fsdecode(requested)[:512], "decoded_target": os.fsdecode(descriptor)[:512],
            "flags": [flag[:64].decode() for flag in sorted(flags)[:16]],
            "result": {"state": "opened", "fd": int(fd[:10])},
            "phase": phase,
            "truncated": len(os.fsdecode(requested)) > 512 or len(os.fsdecode(descriptor)) > 512
            or len(fd) > 10 or len(flags) > 16 or any(len(flag) > 64 for flag in flags)}


ROOT_METADATA_OPEN = re.compile(
    rb'openat\(AT_FDCWD(?:<(/[^<>\\\x00-\x1f]*)>)?, "([^"\\\x00-\x1f]+)", '
    rb'([A-Z_|]+), 0666\) = -1 EROFS \(Read-only file system\)\n'
)
ROOT_METADATA_FLAGS = {b"O_WRONLY", b"O_CREAT", b"O_TRUNC", b"O_CLOEXEC"}


def imports_root_library(job):
    if job.get("side") not in ("native", "relocated"):
        return None
    runtime = job["runtime"]
    searches = set(runtime.get("python_paths", ())) & set(runtime.get("library_paths", ()))
    rootsys = runtime.get("root_environment", {}).get("ROOTSYS")
    libraries = {
        Path(role["canonical"]) for role in runtime.get("roles", ())
        if role["kind"] == "directory" and not role["aliases"]
        and role["lexical"] == role["canonical"] and role["canonical"] in searches
        and Path(role["canonical"]).name == "lib"
        and (rootsys is None or str(Path(role["canonical"]).parent) == rootsys)
        and Path(role["canonical"]).resolve(strict=True) == Path(role["canonical"])
        and imports_runtime_path(role["canonical"], runtime)
    }
    if len(libraries) == 1:
        return libraries.pop()
    return None


def imports_root_metadata_library(line, job):
    match = ROOT_METADATA_OPEN.fullmatch(line)
    if match is None:
        return None
    cwd, requested, raw_flags = match.groups()
    if cwd is not None and cwd != b"/" and any(
            part in (b"", b".", b"..") for part in cwd[1:].split(b"/")):
        return None
    flags = raw_flags.split(b"|")
    if len(flags) != len(ROOT_METADATA_FLAGS) or set(flags) != ROOT_METADATA_FLAGS:
        return None
    library = imports_root_library(job)
    if library is None:
        return None
    target = library / "modules.timestamp"
    if requested.startswith(b"/") and requested == os.fsencode(target) and not target.is_symlink():
        return library
    return None


def imports_audit_traces(paths, job, pid, file_limit, findings=None):
    imports_require(paths and len(paths) <= 256, "missing_or_excessive_import_traces")
    imports_require(len({path.name for path in paths}) == len(paths), "ambiguous_import_trace_names")
    read_paths = {Path(path) for path in job["read"]}
    read_dirs = {path for path in read_paths if path.is_dir()}
    list_dirs = {Path(path) for path in job["list"]}
    writable = Path(job["write"])
    setup = {os.fsencode(path) for path in read_paths | list_dirs | {writable}}
    allow, deny = os.fsencode(job["allow"]), os.fsencode(job["deny"])
    main = f"access.{pid}"
    control_events, setup_events = [], []
    findings = {} if findings is None else findings
    read_count = write_count = 0
    denied_terminal_lookups = bootstrap_opens = 0
    config_counts = {}
    opened_files = set()
    forbidden = tuple(map(Path, job.get("forbidden_inputs", ())))
    config_dir = Path(job["runtime"]["package"]["canonical"]) / "PATH_TO_DIR"
    trace_hash = hashlib.sha256()
    root_metadata = root_metadata_library = None
    for path in sorted(paths):
        imports_require(re.fullmatch(r"access\.[1-9][0-9]*", path.name) is not None,
                        "unexpected_trace_name")
        raw = imports_read(path, file_limit)
        lines = raw.splitlines(keepends=True)
        imports_require(lines and lines[-1] == b"+++ exited with 0 +++\n", "incomplete_or_failed_import_trace")
        trace_hash.update(path.name.encode() + b"\0" + raw)
        walk = RuntimeMetadataWalk()
        for number, line in enumerate(lines[:-1], start=1):
            imports_require(len(line) <= 16_384 and line.endswith(b"\n"), "invalid_import_trace_line")
            eligible = (path.name != main or (tuple(control_events) == IMPORT_CONTROL_EVENTS
                        and len(setup_events) == len(setup) and set(setup_events) == setup))
            if walk.consume(line, number, eligible=eligible):
                continue
            if walk.start is not None:
                findings["runtime_metadata"] = {"trace": path.name, "line": number, "reason": "invalid_walk"}
                imports_require(False, "unapproved_import_setup_open")
            if re.fullmatch(rb"--- SIG[A-Z0-9]+ \{[^\n]*\} ---\n", line):
                continue
            requested, target, error, flags, direct = worker_open(line.rstrip())
            if b"O_PATH" in flags:
                imports_require(path.name == main and error is None and direct
                                and flags - {b"O_RDONLY"} == SETUP_FLAGS and requested in setup
                                and setup_target_matches(requested, target), "unapproved_import_setup_open")
                imports_require(tuple(control_events) in (IMPORT_CONTROL_EVENTS[:2], IMPORT_CONTROL_EVENTS[:3]),
                                "misordered_import_setup_trace")
                setup_events.append(requested)
                if requested == allow:
                    control_events.append(("allow", "setup"))
                continue
            if requested in (allow, deny):
                imports_require(path.name == main and direct and flags - {b"O_CLOEXEC"} == {b"O_RDONLY"}
                                and (error is not None or setup_target_matches(requested, target)),
                                "ambiguous_import_control_open")
                control_events.append(("allow" if requested == allow else "deny", error or b"readable"))
                continue
            if forbidden:
                requested_path = Path(job["directory"]) / os.fsdecode(requested)
                imports_require(not any(below(path, root) for root in forbidden
                                        for path in (requested_path, requested_path.resolve())),
                                "scientific_input_open_attempt")
            if (path.name == main and not control_events and not setup_events
                    and is_bootstrap_read(line, requested, target, flags, direct)):
                bootstrap_opens += 1
                continue
            write = bool(flags & {b"O_WRONLY", b"O_RDWR", b"O_CREAT", b"O_TRUNC", b"O_TMPFILE", b"O_APPEND"})
            if error:
                if (error == b"EACCES" and direct and requested == b"/dev/tty"
                        and flags == {b"O_RDWR", b"O_NONBLOCK"} and line.startswith(b"openat(")):
                    denied_terminal_lookups += 1
                    findings["denied_terminal_lookups"] = denied_terminal_lookups
                    continue
                # Successful opens are audited by descriptor identity. A
                # denied write also matters, including refused cache creation.
                library = (imports_root_metadata_library(line, job)
                           if write and error == b"EROFS" and eligible else None)
                if library is not None:
                    imports_require(root_metadata is None, "duplicate_root_metadata_refusal")
                    root_metadata_library = library
                    root_metadata = {"count": 1, "trace": path.name, "line": number,
                                     "reason": "root_modules_timestamp", "errno": "EROFS",
                                     "binding": "provisional"}
                    findings["root_metadata_write"] = root_metadata
                    continue
                imports_require(not write or error not in {b"EACCES", b"EPERM", b"EROFS"}, "denied_import_write")
                continue
            descriptor = codecs.escape_decode(target)[0]
            target_path = Path(os.fsdecode(re.sub(rb"<char [0-9]+:[0-9]+>$", b"", descriptor)))
            imports_require(target_path.is_absolute() and "(deleted)" not in str(target_path)
                            and not any(c in str(target_path) for c in ("\n", "\r")),
                            "ambiguous_import_descriptor")
            canonical = target_path.resolve()
            imports_require(not any(below(canonical, root) for root in forbidden), "scientific_input_opened")
            if write:
                imports_require(below(canonical, writable), "import_write_outside_attempt")
                write_count += 1
                continue
            listing = b"O_DIRECTORY" in flags and canonical in list_dirs
            if not (listing or canonical in read_paths or below(canonical, writable)
                    or any(below(canonical, directory) for directory in read_dirs)):
                if "unexpected_read" not in findings:
                    phase = "unknown"
                    progress = tuple(control_events)
                    if path.name == main and progress == IMPORT_CONTROL_EVENTS[:len(progress)]:
                        if progress == IMPORT_CONTROL_EVENTS:
                            phase = "after_confined_controls"
                        elif setup_events:
                            phase = "during_setup_or_confined_controls"
                        elif len(progress) <= 2:
                            phase = "before_observed_setup"
                    findings["unexpected_read"] = import_read_diagnostic(
                        path, number, line, requested, descriptor, flags, phase)
                continue
            if not listing and b"O_RDONLY" in flags and b"O_DIRECTORY" not in flags and not canonical.is_dir():
                read_count += 1
                opened_files.add(canonical)
                if canonical.parent == config_dir and canonical.suffix == ".path":
                    config_counts[str(canonical)] = config_counts.get(str(canonical), 0) + 1
        if walk.start is not None:
            findings["runtime_metadata"] = {"trace": path.name, "line": walk.start, "reason": "incomplete_walk"}
            imports_require(False, "unapproved_import_setup_open")
    imports_require("unexpected_read" not in findings, "unexpected_import_read")
    # All secondary walks are provisional until this independent main gate.
    imports_require({path.name for path in paths} >= {main}
                    and len(setup_events) == len(setup) and set(setup_events) == setup,
                    "incomplete_import_setup_trace")
    imports_require(tuple(control_events) == IMPORT_CONTROL_EVENTS,
                    "incomplete_import_control_trace")
    return {"trace_sha256": trace_hash.hexdigest(), "traced_processes": len(paths),
            "setup_opens": len(setup_events), "read_capable_opens": read_count,
            "bootstrap_opens": bootstrap_opens,
            "write_capable_opens": write_count, "denied_terminal_lookups": denied_terminal_lookups,
            "initial_controls_readable": True,
            "confined_read_and_eacces": True, "ltsep_config_reads": config_counts, "opened_files": opened_files,
            **({"root_metadata_write": root_metadata, "root_metadata_library": root_metadata_library}
               if root_metadata is not None else {})}


def imports_check_child_binding(job, job_sha, child, session):
    imports_require(isinstance(child, dict) and type(child.get("pid")) is int and child["pid"] > 0
                    and child.get("side") == job["side"] and child.get("job_sha256") == job_sha
                    and child.get("sid") == session, "import_child_binding_mismatch")


def imports_reported_failure(job, job_sha, child, session):
    # The owned report can explain a failure before the remaining checks run.
    # A bound claim is diagnostic until the trace and preservation gates pass.
    imports_check_child_binding(job, job_sha, child, session)
    imports_require("failure" in child, "missing_import_child_outcome")
    failure = child["failure"]
    if failure is None:
        return None
    stages = {*IMPORT_MODULES, "site_paths", "reviewed_helpers", "installed_paths", "root_batch", "typed_reader", "login_guard",
              "background_config", "getRunNumbers", "prompt_trees", "rand_sub", "apply_cuts",
              "joint_d_statistics", "get_eff_charge"}
    stage = child.get("stage")
    imports_require(isinstance(stage, str) and stage in stages and isinstance(failure, dict)
                    and {"type", "errno"} <= set(failure) <= {"type", "errno", "reason", "dependency"},
                    "contradictory_import_child_failure")
    kind, number = failure["type"], failure["errno"]
    reason = failure.get("reason", "confined_child_failed")
    dependency = failure.get("dependency")
    imports_require(isinstance(kind, str) and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]{0,63}", kind)
                    and (number is None or type(number) is int and -2**31 <= number < 2**31)
                    and isinstance(reason, str) and re.fullmatch(r"[a-z][a-z0-9_]{0,127}", reason)
                    and (dependency is None or isinstance(dependency, str) and re.fullmatch(r"[\w.]{1,128}", dependency)),
                    "malformed_import_child_failure")
    return {"stage": job["side"], "child_stage": stage, "type": kind, "errno": number, "reason": reason,
            "child_evidence": "unverified", **({"dependency": dependency} if dependency is not None else {})}


def imports_check_child(job, job_sha, child, bootstrap, access, session):
    import importlib.util

    imports_check_child_binding(job, job_sha, child, session)
    imports_require(bootstrap == {"pid": child["pid"], "sid": session, "abi": job["abi"],
                                      "socket_and_group_filter": True,
                                      "before": [{"state": "readable"}] * 2,
                                      "after": [{"state": "readable"}, {"state": "open_failed", "errno": errno.EACCES}]}
                    and access.get("confined_read_and_eacces") is True,
                    "import_child_binding_mismatch")
    if child.get("failure") is not None:
        imports_require(isinstance(child["failure"], dict) and child.get("stage") != "complete",
                        "contradictory_import_child_failure")
        imports_require("root_metadata_write" not in access, "unverified_root_metadata_refusal")
        return
    modules = child.get("modules", {})
    imports_require(child.get("stage") == "complete" and isinstance(modules, dict)
                    and child.get("start", {}).get("interpreter") == job["runtime"]["interpreter"]["lexical"]
                    and child["start"].get("site_processed") is True and child["start"].get("no_bytecode") is True,
                    "incomplete_import_child_success")
    if job["side"] == "resolver":
        imports_require(set(child.get("resolver", {}).get("callers", {})) == set(IMPORT_CALLERS)
                        and set(modules) == {"ltsep"}, "incomplete_resolver_observation")
    else:
        expected = set(IMPORT_MODULES) | {"background_config", "prompt_trees", "apply_cuts",
                                         "joint_d_statistics", "get_eff_charge"}
        expected.add("rand_sub" if job["side"] == "native" else "getRunNumbers")
        imports_require(set(modules) == expected and child.get("root_batch") is True
                        and child.get("typed_reader") is True and bool(modules["ROOT"].get("version")),
                        "incomplete_worker_import_observation")
        login = child.get("login_guard")
        detached = child.get("detached_login")
        imports_require(isinstance(login, dict) and isinstance(detached, dict)
                        and login.get("guard") == LOGIN_HELPER and login.get("detached") == detached
                        and login.get("identity_consistent") is True
                        and ((detached == {"state": "available"} and login.get("fallback_used") is False)
                             or (detached.get("state") == "failed" and type(detached.get("errno")) is int
                                 and login.get("fallback_used") is True)),
                        "incomplete_confined_login_observation")
    for name, module in modules.items():
        lexical = imports_path(module["lexical"])
        canonical = imports_path(module["canonical"])
        imports_require(lexical.resolve(strict=True) == canonical, "observed_module_retargeted")
        if below(canonical, REPO):
            pseudo_name = canonical.relative_to(REPO).as_posix()
            imports_require(pseudo_name in job["sources"] and canonical.stem == name,
                            "unreviewed_worker_module")
        else:
            imports_require(imports_runtime_path(lexical, job["runtime"]), "observed_module_outside_runtime")
        candidates = {canonical}
        if lexical.suffix == ".py":
            candidates.add(Path(importlib.util.cache_from_source(str(lexical))).resolve())
        imports_require(bool(candidates & access["opened_files"]), "module_origin_missing_from_trace")
        if name == "ROOT" and "root_metadata_write" in access:
            library = imports_root_library(job)
            source = library / "ROOT" / "__init__.py" if library is not None else None
            imports_require(source is not None and library == access["root_metadata_library"]
                            and module["lexical"] == module["canonical"] == str(source)
                            and not (library / "modules.timestamp").is_symlink(),
                            "unverified_root_metadata_refusal")
            bytecode = Path(importlib.util.cache_from_source(str(source)))
            imports_require(source in access["opened_files"] or
                            (bytecode in access["opened_files"] and bytecode.resolve(strict=True) == bytecode),
                            "root_metadata_module_missing_from_trace")
    package = Path(job["runtime"]["package"]["canonical"])
    imports_require(Path(modules["ltsep"]["canonical"]) == package / "__init__.py"
                    and all(below(Path(modules["ltsep"][symbol]), package) for symbol in ("Root", "Misc")),
                    "observed_ltsep_origin_mismatch")
    reads = access["ltsep_config_reads"]
    chosen = job["runtime"]["path_config"]["path"]
    imports_require(chosen in reads and all(reads[chosen] > count for path, count in reads.items() if path != chosen),
                    "ltsep_path_configuration_not_observed")
    if "root_metadata_write" in access:
        access["root_metadata_write"] = {**access["root_metadata_write"], "binding": "verified"}
        del access["root_metadata_library"]


def imports_footprint(root, budget, maximum_files):
    count = total = 0
    directory_flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_CLOEXEC | os.O_DIRECTORY

    def measure(fd, depth=0):
        nonlocal count, total
        imports_require(depth <= 64, "import_attempt_directory_depth")
        with os.scandir(fd) as entries:
            for entry in entries:
                try:
                    info = entry.stat(follow_symlinks=False)
                except FileNotFoundError:
                    # Libraries may replace their own private cache entries.
                    continue
                count += 1
                imports_require(info.st_uid == os.geteuid() and not info.st_mode & 0o077,
                                "unsafe_import_attempt_entry")
                total += max(info.st_size, info.st_blocks * 512)
                if stat.S_ISDIR(info.st_mode):
                    try:
                        child = os.open(entry.name, directory_flags, dir_fd=fd)
                    except FileNotFoundError:
                        continue
                    try:
                        imports_require(os.path.samestat(info, os.fstat(child)), "import_cache_directory_retargeted")
                        measure(child, depth + 1)
                    finally:
                        os.close(child)
                else:
                    imports_require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1,
                                    "unsafe_import_attempt_entry")
                imports_require(count <= maximum_files and total <= budget, "import_attempt_space_limit")

    fd = os.open(root, directory_flags)
    try:
        measure(fd)
    finally:
        os.close(fd)
    return {"entries": count, "bytes": total, "budget_bytes": budget, "entry_limit": maximum_files}


def imports_run_child(job, attempt, limits, status, recheck):
    from contextlib import ExitStack
    import resource
    import time

    here, scratch = Path(job["directory"]), Path(job["scratch"])
    diagnostics = Path(job["diagnostics"])
    runtime = job["runtime"]
    recheck()
    here_identity = private_identity(here)
    scratch_identity = private_identity(scratch)
    diagnostics_identity = private_identity(diagnostics)
    raw = json.dumps(job, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    imports_require(len(raw) <= IMPORT_SOURCE_LIMIT, "import_worker_request_too_large")
    job_sha = hashlib.sha256(raw).hexdigest()
    job_path = diagnostics / "job.json"
    with job_path.open("xb") as stream:
        stream.write(raw)
    command = [runtime["tracer"]["lexical"], "-ff", *OPEN_TRACE_OPTIONS, "-o", str(diagnostics / "access"),
               runtime["interpreter"]["lexical"], "-I", "-S", "-B", "-c", IMPORT_RUNNER,
               str(OWNER), job["sources"][SOURCE_PATHS[0]]["sha256"], str(job_path), job_sha, "bootstrap"]
    environment = imports_environment(runtime, scratch)
    # Start the tracer and stdlib launcher without the configurable loader
    # search path. The confined exec restores it before normal site startup.
    environment.pop("LD_LIBRARY_PATH")

    def limit_child():
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
        resource.setrlimit(resource.RLIMIT_FSIZE, (limits["file"], limits["file"]))
        resource.setrlimit(resource.RLIMIT_AS, (limits["memory"], limits["memory"]))

    with ExitStack() as readers:
        scratch_fd = os.open(scratch, os.O_RDONLY | os.O_DIRECTORY | os.O_CLOEXEC | os.O_NOFOLLOW)
        readers.callback(os.close, scratch_fd)
        imports_require(os.path.samestat(scratch_identity, os.fstat(scratch_fd)), "import_scratch_retargeted")
        log = readers.enter_context((diagnostics / "child.log").open("xb"))
        execution_error = None
        with subprocess.Popen(command, cwd=here, env=environment, stdin=subprocess.DEVNULL,
                              stdout=log, stderr=subprocess.STDOUT, start_new_session=True, close_fds=True,
                              preexec_fn=limit_child) as process:
            try:
                while True:
                    imports_footprint(attempt, limits["space"], limits["entries"])
                    remaining = limits["deadline"] - time.monotonic()
                    imports_require(remaining > 0, "import_probe_timeout")
                    try:
                        status["exit_code"] = process.wait(timeout=min(remaining, 0.1))
                        break
                    except subprocess.TimeoutExpired:
                        continue
            except (Exception, KeyboardInterrupt) as error:
                execution_error = error
            finally:
                if process.returncode is None:
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    status["exit_code"] = process.wait()
        # Read only the bounded report in the directory opened before launch.
        # Do not take observations or trace data from a moved/replaced path.
        decoder = sys.modules["check_combined_root_equivalence"].decode
        report_error = None
        try:
            child = decoder(imports_read(Path("imports.json"), IMPORT_RECEIPT_LIMIT, dir_fd=scratch_fd))
            failure = imports_reported_failure(job, job_sha, child, process.pid)
            if failure is not None:
                status["reported_failure"] = failure
        except (OSError, ValueError, RecursionError) as error:
            report_error = error

        if execution_error is not None:
            status["verification_stage"] = "worker_monitor"
            raise execution_error
        status["verification_stage"] = "worker_preservation"
        recheck()
        private_identity(here, here_identity)
        private_identity(scratch, scratch_identity)
        private_identity(diagnostics, diagnostics_identity)
        imports_footprint(attempt, limits["space"], limits["entries"])
        status["verification_stage"] = "worker_exit"
        imports_require(status["exit_code"] == 0, "tracer_bootstrap_or_child_failed")
        status["verification_stage"] = "child_report"
        if report_error is not None:
            raise report_error
        bootstrap = decoder(imports_read(Path("bootstrap.json"), 4096, dir_fd=scratch_fd))
        imports_require(isinstance(bootstrap, dict), "invalid_import_bootstrap_report")
        status["verification_stage"] = "trace_audit"
        findings = {}
        try:
            access = imports_audit_traces(list(diagnostics.glob("access.*")), job, child["pid"], limits["file"], findings)
        except (ValueError, OSError):
            if findings:
                status["trace_findings"] = findings
            raise
        status["verification_stage"] = "child_verification"
        if "root_metadata_write" in findings:
            status["trace_findings"] = {"root_metadata_write": findings["root_metadata_write"]}
        imports_check_child(job, job_sha, child, bootstrap, access, process.pid)
        del access["opened_files"]
        if failure is not None:
            failure["child_evidence"] = "verified"
        status.update(child=child, controls=bootstrap, access=access)
        status.pop("trace_findings", None)
        del status["verification_stage"]


def imports_check_callers(children):
    results = {side: record["child"] for side, record in children.items()}
    imports_require(len({child["pid"] for child in results.values()}) == 3
                    and len({child["sid"] for child in results.values()}) == 3, "import_processes_not_fresh")
    resolver = results["resolver"]["resolver"]["callers"]
    fields = {"ANATYPE": "anatype", "LTANAPATH": "checkout", "UTILPATH": "utility", "VOLATILEPATH": "volatile"}
    for side in ("native", "relocated"):
        callers = results[side]["direct_callers"]
        imports_require(set(callers) == ({"reader", "normalization"} if side == "native" else {"normalization"}),
                        "incomplete_direct_caller_identity")
        for label, values in callers.items():
            expected = resolver[label]
            imports_require(values["ANATYPE"] == expected["anatype"], "direct_caller_anatype_mismatch")
            for key in fields.keys() - {"ANATYPE"}:
                imports_require(str(imports_path(values[key]).resolve(strict=True)) == expected[fields[key]],
                                "direct_caller_directory_mismatch")
            for source, target in (("OUTPATH", "outpath"), ("SKIMPATH", "skimpath")):
                path = imports_path(values[source])
                imports_require([str(path), str(path.resolve())] == expected[target], "direct_caller_alias_mismatch")


def imports_experiment(options, receipt):
    spec, raw, spec_identity = imports_spec(options["--spec"])
    expected = options["--expected-published"]
    receipt["source"] = {"expected": expected, "request_sha256": hashlib.sha256(raw).hexdigest()}
    receipt["stage"] = "source_binding"
    identity, sources = imports_source(expected)
    receipt["source"].update({key: identity[key] for key in ("branch", "head", "local_test", "tracking_test")})
    core, checker = imports_load_helpers(sources)
    receipt["source"]["reviewed_dependencies_sha256"] = core.digest(sources)
    try:
        receipt["stage"] = "request_admission"
        config = validate_request(checker.decode(raw))
        imports_require(config["published_commit"] == expected, "request_commit_mismatch")
        imports_run(config, options[IMPORT_VOLATILE], spec, raw, spec_identity, sources, receipt)
    except (Exception, SystemExit, KeyboardInterrupt) as error:
        receipt["failures"].append(imports_failure(receipt["stage"], error))
    finally:
        try:
            imports_require(imports_source(expected) == (identity, sources), "reviewed_source_drift")
            imports_require(imports_spec(spec) == (spec, raw, spec_identity), "private_request_drift")
        except (Exception, KeyboardInterrupt) as error:
            receipt["failures"].append(imports_failure("source_exit_binding", error))
            imports_invalidate_observations(receipt)
    if not receipt["failures"]:
        receipt["stage"] = "complete"


def imports_run(config, expected_volatile, spec, raw, spec_identity, sources, receipt):
    import time

    anchor, inputs, runtime, protected = imports_configuration(config, expected_volatile, spec)
    imports_package(runtime, protected)
    receipt["stage"] = "capability_admission"
    abi, error_number = landlock_abi(landlock_library())
    receipt["runtime"] = {"landlock_abi": abi, "landlock_errno": error_number, "architecture": os.uname().machine,
                          "kernel": os.uname().release, "parent_python": sys.version.split()[0],
                          "interpreter": runtime["interpreter"], "tracer": runtime["tracer"],
                          "python_path_order": runtime["python_paths"], "library_path_order": runtime["library_paths"],
                          "path_config": runtime["path_config"], "rootsys": runtime["root_environment"].get("ROOTSYS")}
    imports_require(abi >= 3, "landlock_abi_below_3")
    limits = config["limits"]
    imports_require(limits["memory_bytes"] < 1 << 63, "invalid_import_memory_limit")
    file_limit = min(limits["max_file_bytes"], 32 * 1024 * 1024)
    budgets = {"memory": limits["memory_bytes"], "file": file_limit, "space": 8 * file_limit,
               "entries": min(limits["max_entries"], 2048),
               "deadline": time.monotonic() + limits["timeout_seconds"]}
    receipt["limits"] = {"memory_bytes": budgets["memory"], "max_file_bytes": file_limit,
                         "max_attempt_bytes": budgets["space"], "max_attempt_entries": budgets["entries"],
                         "timeout_seconds": limits["timeout_seconds"]}
    imports_require(shutil.disk_usage(anchor["canonical"]).free >= budgets["space"], "insufficient_volatile_space")
    receipt["stage"] = "attempt_admission"
    path = imports_placement(anchor, f"kaonlt-5f-imports-{uuid.uuid4().hex}", protected)
    role_records = [anchor, *inputs.values(), *runtime["roles"]]
    attempt = None
    created = False
    errors = receipt["failures"]

    def recheck():
        imports_check_roles(role_records)
        imports_require(imports_spec(spec) == (spec, raw, spec_identity), "private_request_drift")
        for paths in runtime["declared_inputs"].values():
            imports_require(str(Path(paths[0]).resolve()) == paths[1], "installed_input_alias_retargeted")
        config_path = Path(runtime["path_config"]["path"])
        imports_require(hashlib.sha256(imports_read(config_path, IMPORT_SPEC_LIMIT)).hexdigest()
                        == runtime["path_config"]["sha256"], "installed_path_configuration_drift")
        imports_placement(anchor, path.name, protected, attempt=attempt)

    try:
        recheck()
        attempt = imports_create_attempt(anchor, path, protected)
        created = True
        receipt["attempt"] = {"role": "private_volatile", "path": str(path), "retained": True}
        recheck()
        for side in ("native", "relocated", "resolver"):
            receipt["stage"] = side
            here = private_dir(path / side)
            private_dir(here / "scratch")
            job = imports_job(side, here, path, runtime, inputs, sources, anchor, abi)
            private_dir(Path(job["diagnostics"]))
            for key in ("allow", "deny"):
                with Path(job[key]).open("xb") as stream:
                    stream.write(b"KaonLT import probe surrogate\n")
            child_status = receipt["children"][side] = {}
            try:
                imports_run_child(job, path, budgets, child_status, recheck)
            finally:
                failure = child_status.pop("reported_failure", None)
                if failure is not None:
                    errors.append(failure)
        if not errors:
            receipt["stage"] = "caller_binding"
            imports_check_callers(receipt["children"])
    except (Exception, SystemExit, KeyboardInterrupt) as error:
        stage = receipt["stage"]
        failure = imports_failure(stage, error)
        check = receipt["children"].get(stage, {}).get("verification_stage")
        if check is not None:
            failure["check"] = check
        errors.append(failure)
    finally:
        if created:
            try:
                recheck()
                receipt["attempt"].update(imports_footprint(path, budgets["space"], budgets["entries"]))
            except (Exception, KeyboardInterrupt) as error:
                errors.append(imports_failure("attempt_exit_binding", error))
                imports_invalidate_observations(receipt)


def imports_invalidate_observations(receipt):
    for child_status in receipt["children"].values():
        refusal = child_status.get("access", {}).get("root_metadata_write")
        if refusal is not None:
            child_status.setdefault("trace_findings", {})["root_metadata_write"] = {
                **refusal, "binding": "provisional"}
        for field in ("child", "controls", "access"):
            child_status.pop(field, None)
    for failure in receipt["failures"]:
        if "child_evidence" in failure:
            failure["child_evidence"] = "unverified"


def imports_failure(stage, error):
    failure = {"stage": stage, "type": type(error).__name__, "errno": getattr(error, "errno", None)}
    if isinstance(error, ImportProbeError):
        failure["reason"] = str(error)
    elif isinstance(error, LandlockError):
        failure["reason"] = "landlock_" + error.stage
    else:
        failure["reason"] = "probe_operation_failed"
    return failure


def imports_only(arguments):
    receipt = {"schema": IMPORT_SCHEMA, "stage": "arguments", "source": {}, "runtime": {}, "attempt": None,
               "children": {}, "failures": [], "unverified": list(IMPORT_UNKNOWN),
               "startup": {"ordinary": "-B script; site and comparison helpers before worker confinement",
                           "probe": "-I -S -B stdlib bootstrap; inherited confinement before -B site; -c shim",
                           "environment_delta_before_exec": ["LD_LIBRARY_PATH omitted for tracer and bootstrap"],
                           "parent_resolver": "separate confined process",
                           "direct_login_guard": "shared with confined native and portable comparison workers",
                           "scientific_input_grants": 0, "retained_only_under": "private_volatile_attempt",
                           "trace_and_log_grants": "parent-owned sibling outside worker write grants",
                           "process_filter": "socket creation and session/process-group changes denied",
                           "parity": "withheld", "trace_scope": "open syscalls of owned workers and descendants"}}
    options = imports_arguments(arguments)
    try:
        imports_require(options is not None, "invalid_imports_arguments")
        imports_require(sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode,
                        "requires_python_I_S_B")
        imports_require(sys.platform == "linux" and os.uname().machine in LANDLOCK_ARCHITECTURES,
                        "unsupported_landlock_platform")
        previous = os.umask(0o077)
        try:
            imports_experiment(options, receipt)
        finally:
            os.umask(previous)
    except (Exception, SystemExit, KeyboardInterrupt) as error:
        receipt["failures"].append(imports_failure(receipt["stage"], error))
    failures = receipt.pop("failures")
    receipt.update(status="blocked" if failures else "scoped_imports_observed", exit_code=int(bool(failures)),
                   first_blocker=failures[0] if failures else None, secondary_failures=failures[1:])
    raw = json.dumps(receipt, sort_keys=True, separators=(",", ":"), allow_nan=False)
    if len(raw.encode()) > IMPORT_RECEIPT_LIMIT:
        diagnostics = {side: {key: child[key] for key in ("trace_findings", "verification_stage", "exit_code")}
                       for side, child in receipt["children"].items() if "trace_findings" in child}
        receipt.update(status="blocked", exit_code=1, children=diagnostics, runtime={}, stage="receipt",
                       first_blocker=receipt["first_blocker"] or {"stage": "receipt", "reason": "receipt_limit"},
                       secondary_failures=[*receipt["secondary_failures"],
                                           {"stage": "receipt", "reason": "receipt_limit"}])
        raw = json.dumps(receipt, sort_keys=True, separators=(",", ":"), allow_nan=False)
    print(raw)
    return receipt["exit_code"]


def owner_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--spec", type=Path, help="private JSON request and resource bounds")
    mode.add_argument(CAPABILITY_FLAG, action="store_true", help="read-only compatibility receipt")
    parser.add_argument("--expected-published", required=True, help="exact published test commit")
    return parser


def main():
    if imports_invocation(sys.argv[1:]):
        return imports_only(sys.argv[1:])
    if capability_invocation(sys.argv[1:]):
        return capabilities_only(sys.argv[1:])
    if len(sys.argv) == 3 and sys.argv[1] == "--worker":
        child(Path(sys.argv[2]))
        return 0
    args = owner_parser().parse_args()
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


# Both probe entry points dispatch before the ordinary comparison imports.
if __name__ == "__main__" and imports_invocation(sys.argv[1:]):
    require = imports_require
    raise SystemExit(imports_only(sys.argv[1:]))

if __name__ == "__main__" and sys.argv[1:] in (["--help"], ["-h"]):
    owner_parser().print_help()
    raise SystemExit(0)

# The capability child loads only the verified bytes of this file.
if __name__ == "__main__" and capability_invocation(sys.argv[1:]):
    raise SystemExit(capabilities_only(sys.argv[1:]))

if __name__ == IMPORT_SCOPE:
    require = imports_require

if __name__ not in (CAPABILITY_CHILD, IMPORT_SCOPE):
    from check_combined_root_equivalence import (
        FORMAT, MAX_EVIDENCE_BYTES, PINS, ROLES, check_observations, check_zip, decode,
    )
    from combined_root_equivalence import (
        charge_records, digest, encode, file_identity, observe, read_cohort, require, timing_records,
    )

if __name__ == "__main__":
    raise SystemExit(main())
