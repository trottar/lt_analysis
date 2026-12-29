"""Offline consistency and integrity checks for a 5F return. No ROOT imports."""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import zipfile

from combined_root_equivalence import digest, encode, file_identity, pion_timing_from_table, require


FORMAT = "kaonlt_combined_root_equivalence/v1"
PINS = {
    "profile": "38517d118ad4ad9a56dba89d947cf87ee51859b8fd178ee9cd17fb62c8054f63",
    "projection": "7f0838feecfb426cadcd3571e0da463590e440d12c3dc400a17d020e25c37466",
}
ROLES = ("kaon_data", "kaon_dummy", "pion_data", "pion_dummy")
KAON = "Uncut_Kaon_Events"
PION = ("Cut_Pion_Events_prompt_noRF", "Cut_Pion_Events_rand_noRF")
TREES = tuple(f"{role}/{name}" for role in ROLES for name in ((KAON,) if role.startswith("kaon") else PION))
KAON_VIEWS = ("prompt_noRF", "random_noRF", "prompt_RF", "random_RF")
MEMBERS = {"status.json", "source.json", "inputs.json", "native.json", "portable.json",
           "index.json", "access.json", "preservation.json", "check.json", "support.json"}
MAX_EVIDENCE_BYTES = 32 * 1024 * 1024


def sha(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def decode(raw):
    def unique(pairs):
        output = dict(pairs)
        require(len(pairs) == len(output), "duplicate JSON key")
        return output

    def invalid(value):
        raise ValueError(f"nonfinite JSON number: {value}")

    return json.loads(raw, object_pairs_hook=unique, parse_constant=invalid)


def file_record(record):
    return (isinstance(record, dict) and set(record) == {"sha256", "size"} and sha(record["sha256"])
            and type(record["size"]) is int and record["size"] > 0)


def counted(record, count):
    require(set(record) == {"sha256", "count"} and type(record["count"]) is int
            and record["count"] == count and sha(record["sha256"]), "invalid counted digest")


def finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


def check_charge(charge, cohort):
    import numpy as np

    require(set(charge) == {"data", "dummy", "factors", "data_graph", "pid_log_diagnostics_sha256"},
            "incomplete charge observation")
    rounded = {}
    for role in ("data", "dummy"):
        row = charge[role]
        require(set(row) == {"payload", "total", "error", "total_formatted", "efficiency", "efficiency_errors"},
                f"incomplete {role} charge result")
        lines = row["payload"].strip().splitlines()
        require(len(lines) == 7 and list(map(int, lines[6].split())) == cohort[role]["selected"],
                "charge run identity changed")
        columns = [list(map(float, line.split())) for line in lines[:6]]
        require(all(len(col) == len(cohort[role]["selected"]) and all(map(math.isfinite, col)) for col in columns)
                and all(value > 0 for value in columns[0]) and all(value >= 0 for value in columns[1]),
                "misaligned or invalid charge vector")
        require(columns[2] == row["efficiency"] and columns[3] == row["efficiency_errors"]
                and all(finite_number(value) for value in (*row["efficiency"], *row["efficiency_errors"])),
                "efficiency vectors differ from original charge output")
        # Audit the seven-line record with the same float64 reduction order
        # as calcTotalEffectiveCharge.py. Neither worker uses this verifier
        # to produce its measurements.
        with np.errstate(over="ignore", divide="ignore", invalid="ignore", under="ignore"):
            total = np.sum(columns[0])
            error = np.sqrt(np.sum([value ** 2 for value in columns[1]]) / total ** 2)
        formatted = f"{total:.3f}\n{error:.5f}\n"
        require(finite_number(row["total"]) and finite_number(row["error"])
                and float(total) == row["total"] and float(error) == row["error"]
                and row["total_formatted"] == formatted,
                f"{role} charge totals contradict the seven-line payload or launcher formatting")
        rounded[role] = float(formatted.splitlines()[0])
        require(rounded[role] > 0, f"{role} formatted charge is zero")
    graph = charge["data_graph"]
    require(set(graph) == {"efficiency", "errors", "absolute_errors"}
            and graph["efficiency"] == charge["data"]["efficiency"]
            and graph["errors"] == charge["data"]["efficiency_errors"]
            and all(finite_number(value) for vector in graph.values() for value in vector)
            and graph["absolute_errors"] == [value * error for value, error in
                                             zip(graph["efficiency"], graph["errors"])],
            "experimental efficiency graph does not match its inputs")
    # get_eff_charge(all_data=False) receives the launcher-formatted sums.
    expected = {"normfac_data": 1 / rounded["data"], "normfac_dummy": 1 / (rounded["dummy"] * 4.8579)}
    require(charge["factors"] == expected and all(finite_number(value) and value > 0
                                               for value in charge["factors"].values())
            and sha(charge["pid_log_diagnostics_sha256"]), "invalid experimental normalization")


def check_timing(support, cohort, factors, observation):
    projection = support["kaon_timing_projection"]
    require(digest(projection) == PINS["projection"], "kaon timing projection identity changed")
    timing_bytes = bytes.fromhex(support["contents"]["timing.csv"])
    pion = pion_timing_from_table(timing_bytes, cohort["data"]["selected"][-1])
    analysis = projection["analysis"]
    field = "CTime_eKCoinTime_ROC1"
    prompt = sum(hi - lo for lo, hi in analysis["prompt_cuts"][field])
    random = sum(hi - lo for lo, hi in analysis["random_cuts"][field])
    kaon = {"owner": "colleague_q4p4", "projection_sha256": PINS["projection"],
            "n_windows": random / prompt}
    for record in (kaon, pion):
        width = record["n_windows"]
        record["random_coefficients"] = {"data": -factors["normfac_data"] / width,
                                         "dummy": factors["normfac_dummy"] / width}
    require(encode(observation) == encode({"kaon": kaon, "pion": pion}),
            "timing evidence contradicts the pion table or kaon projection")


def check_access(access, binding, native, portable, inputs, *, fixture):
    require(set(access) == {"native", "portable", "negative"}, "missing isolation evidence")
    backing = {f"{role}/{row['run']}" for role in ROLES for row in inputs["backing"][role]}
    retained_support = {label for label, identity in inputs["support"].items() if identity is not None}
    known_upstream = backing | set(ROLES) | retained_support
    control = f"kaon_data/{inputs['cohort']['data']['selected'][0]}"
    for role in access:
        record = access[role]
        combined, upstream, relocated = (record[key] for key in ("combined_reads", "upstream_reads", "support_reads"))
        negative = role == "negative"
        require(record["binding"] == binding and record["side"] == role and record["unexpected"] == []
                and type(record["traced_opens"]) is int and record["traced_opens"] > 0
                and sha(record["trace_sha256"]) and type(record["exit_code"]) is int and record["exit_code"] == 0,
                f"unexpected access, missing trace or failed child: {role}")
        require(combined == ([] if negative else list(ROLES))
                and upstream == sorted(set(upstream)) and set(upstream) <= known_upstream
                and (role == "native" or upstream == [])
                and relocated == (sorted(retained_support) if role == "portable" else [])
                and len(set(combined) | set(upstream) | set(relocated)) <= record["traced_opens"]
                and record["denied_control"] is negative and record["control_input"] == (control if negative else None),
                f"contradictory ROOT access or upstream denial: {role}")
        require(type(record["pid"]) is int and record["pid"] > 0 and sha(record["cwd_identity"]),
                f"missing isolation worker identity: {role}")
        require(record["facility"] == ("fixture" if fixture else "landlock+strace")
                and (record["landlock_abi"] is None if fixture
                     else type(record["landlock_abi"]) is int and record["landlock_abi"] >= 3),
                "upstream isolation NOT VERIFIED")
    require(all(access[record["side"]][field] == record[field] for record in (native, portable)
                for field in ("pid", "cwd_identity", "landlock_abi"))
            and all(len({row[field] for row in access.values()}) == 3 for field in ("pid", "cwd_identity"))
            and len({row["landlock_abi"] for row in access.values()}) == 1
            and len({row["trace_sha256"] for row in access.values()}) == 3,
            "isolation records contradict worker, kernel or trace identity")
    read_roles = set(access["native"]["upstream_reads"])
    require(backing | {"timing.csv"} <= read_roles, "native backing or timing table reads missing from the trace")
    if not fixture:
        run_lists = {label for label in inputs["support"] if label.startswith("run_lists/")}
        require(run_lists | {"efficiency.csv"} <= read_roles
                and any(label.startswith("log/") for label in read_roles),
                "native normalization input reads missing from the trace")


def check_draw(draw, order, observations, index):
    unique, shared = draw["unique_keys"], draw["shared_occurrences"]
    require(type(unique) is int and type(shared) is int and min(unique, shared) >= 0,
            "invalid draw unique/shared counts")
    trees = [label.rsplit("/", 1)[0] for label in order]
    rf_companions = {position: order.index(label[:-2] + "noRF") for position, label in enumerate(order)
                     if label.endswith("_RF")}
    totals, distinct, tree_distinct = Counter(), Counter(), Counter()
    known_keys = 0
    previous = ()
    for group in draw["view_multiplicities"]:
        members, keys = group["views"], group["keys"]
        require(set(group) == {"views", "keys"} and type(keys) is int and keys > 0 and members,
                "invalid draw membership group")
        require(all(len(item) == 2 and type(item[0]) is int and 0 <= item[0] < len(order)
                    and type(item[1]) is int and item[1] > 0 for item in members),
                "invalid draw view multiplicity")
        positions = [item[0] for item in members]
        pattern = tuple(map(tuple, members))
        require(positions == sorted(set(positions)) and pattern > previous
                and len({order[position].split("/")[1] for position in positions}) == 1,
                "duplicate, unordered or cross-tree draw membership")
        previous = pattern
        known_keys += keys
        occurrences_by_view = dict(members)
        require(all(occurrences_by_view.get(position, 0) <= occurrences_by_view.get(companion, 0)
                    for position, companion in rf_companions.items()),
                "draw RF membership contradicts its noRF view")
        for tree in {trees[position] for position in positions}:
            tree_distinct[tree] += keys
        for position, occurrences in members:
            totals[position] += keys * occurrences
            distinct[position] += keys
    require(known_keys == unique and sum(totals.values()) - known_keys == shared,
            "draw membership contradicts unique/shared counts")
    for position, label in enumerate(order):
        tree, view = label.rsplit("/", 1)
        count = observations[tree]["views"][view]["keys"]["count"]
        counted(draw["views"][label], count)
        by_source = {}
        for span in index[tree]["spans"]:
            by_source[span["source"]] = max(by_source.get(span["source"], 0), span["length"])
        capacity = sum(by_source.values())
        require(totals[position] == count and distinct[position] <= tree_distinct[tree] <= capacity
                and (view != "control" or distinct[position] == capacity),
                f"draw membership contradicts selected view or original spans: {label}")


def check_observations(source, inputs, native, portable, index, access, preservation, support):
    fixture = source["kind"] == "fixture"
    require(source["kind"] in {"fixture", "genuine"} and source["pins"] == PINS
            and re.fullmatch(r"[0-9a-f]{40}", source["commit"]) and sha(source["request_sha256"])
            and re.fullmatch(r"[0-9a-f]{32}", source["attempt"]), "source or attempt identity missing")
    require(fixture or (source["published"] == source["commit"] and source["analysis_type"] == "Kaon"
                        and source["runtime"]["platform"] == "linux"
                        and file_record(source["runtime"]["python"]) and file_record(source["runtime"]["strace"])
                        and sha(source["runtime"]["runtime_configuration_sha256"]) and source["dependencies"]
                        and all(file_record(v) for v in source["dependencies"].values())),
            "genuine source/runtime identity missing")
    binding = digest(source)
    require(all(record["binding"] == binding for record in (inputs, native, portable, preservation, support)),
            "evidence belongs to another attempt")
    require(native["side"] == "native" and portable["side"] == "portable" and native["pid"] != portable["pid"]
            and native["cwd_identity"] != portable["cwd_identity"], "fresh relocated reader not evidenced")
    require(fixture or (native["root_version"] == portable["root_version"] and native["root_version"]
                        and native["runtime_modules"] == portable["runtime_modules"]
                        and set(native["runtime_modules"]) == {"ROOT", "ltsep", "numpy"}
                        and all(file_record(row) for row in native["runtime_modules"].values())),
            "native and relocated runtime modules differ")
    require(preservation["before"] == preservation["after"] and sha(preservation["before"])
            and preservation["errors"] == [], "protected inputs or checkout changed")
    cohort = inputs["cohort"]
    require(set(cohort) == {"data", "dummy"} and (fixture or
            len(cohort["data"]["selected"]) == 32 and cohort["dummy"]["selected"] == [8017]), "wrong cohort")
    for role, decision in cohort.items():
        selected, listed, excluded = decision["selected"], decision["listed"], decision["excluded"]
        require(selected and set(selected) <= set(listed) and len(set(listed)) == len(listed)
                and all(type(run) is int and run > 0 for run in listed)
                and len(set(selected)) == len(selected) and excluded == [run for run in listed if run not in selected],
                f"inconsistent cohort selection: {role}")
    for field in ("files", "backing"):
        require(set(inputs[field]) == set(ROLES), f"missing input roles: {field}")
    require(set(index) == set(TREES) and native["index_sha256"] == portable["index_sha256"] == digest(index)
            and set(native["trees"]) == set(portable["trees"]) == set(native["members"]) ==
            set(native["member_schema_sha256"]) == set(TREES),
            "incomplete or unbound logical trees")
    require(set(native["files"]) == set(portable["files"]) == set(ROLES) and native["files"] == portable["files"]
            and all(file_record(row) for row in [*inputs["files"].values(), *portable["files"].values()]),
            "missing or changed combined files")
    require(support["identities"] == inputs["support"] and digest(support["contents"]) == support["contents_sha256"],
            "portable normalization support is unbound")
    for label, record in support["identities"].items():
        raw = support["contents"].get(label)
        require((raw is None and record is None) or (isinstance(raw, str) and file_record(record)
                and (len(bytes.fromhex(raw)), hashlib.sha256(bytes.fromhex(raw)).hexdigest())
                == (record["size"], record["sha256"])), f"unexpected support bytes: {label}")
    require(set(support["contents"]) == set(support["identities"]), "unexpected portable support records")
    require(support["pid_lookup_order"] == cohort["data"]["selected"]
            and file_record(support["identities"].get("timing.csv")), "missing timing table or changed PID lookup order")
    if not fixture:
        projection = support["kaon_timing_projection"]
        pid_logs = {f"log/Left_kaon_{run}_Q4p4W2p74_lowe.log" for run in cohort["data"]["selected"]}
        run_lists = {"data": "run_lists/Q4p4W2p74left_lowe", "dummy": "run_lists/Q4p4W2p74left_lowe_dummy"}
        require(set(support["identities"]) == pid_logs | set(run_lists.values()) | {"timing.csv", "efficiency.csv"}
                and file_record(support["identities"]["efficiency.csv"]), "normalization support inventory changed")
        for role, label in run_lists.items():
            require(list(map(int, bytes.fromhex(support["contents"][label]).split())) == cohort[role]["listed"]
                    and projection[f"{role}_runs"] == cohort[role]["selected"], f"unbound {role} run-list selection")
    order = []
    for label in TREES:
        role, name = label.split("/")
        sample = role.split("_")[1]
        n, p = native["trees"][label], portable["trees"][label]
        schema, spans = index[label]["schema"], index[label]["spans"]
        backing = inputs["backing"][role]
        require(schema and n == p and n["schema"] == schema, f"different decoded content/schema or keys: {label}")
        require([row["run"] for row in backing] == cohort[sample]["selected"]
                and len(spans) == len(backing) == len(n["spans"])
                and native["member_schema_sha256"][label] == [digest(schema) for _ in backing],
                f"source population or member schema changed: {label}")
        start = 0
        for occurrence, (span, original, observed) in enumerate(zip(spans, backing, n["spans"])):
            length = span["length"]
            require(file_record(original["identity"]) and type(length) is int and length >= 0 and span == {
                "start": start, "length": length, "local_start": 0, "source": original["identity"]["sha256"],
                "tree": name, "run": original["run"], "occurrence": occurrence,
            }, f"incorrect span boundary or source: {label}")
            counted(observed, length)
            start += length
        require(start == n["entries"] and native["members"][label] ==
                [span["occurrence"] for span in spans if span["length"]], f"entry count or member order differs: {label}")
        counted(n["content"], start)
        views = KAON_VIEWS if name == KAON else ("control",)
        require(set(n["views"]) == set(views), f"selected views missing: {label}")
        for view in views:
            record = n["views"][view]
            count = record["content"]["count"]
            require(0 <= count <= start and (view != "control" or count == start), f"invalid view count: {label}/{view}")
            counted(record["content"], count)
            counted(record["keys"], count)
            order.append(f"{label}/{view}")
    require(native["draw"] == portable["draw"] and native["draw"]["seed"] == source["seed"]
            and native["draw"]["rng"] == "PCG64" and native["draw"]["order"] == order
            and set(native["draw"]["views"]) == set(order), "shared event draw diverged")
    check_draw(native["draw"], order, native["trees"], index)
    for side in (native, portable):
        check_charge(side["charge"], cohort)
        check_timing(support, cohort, side["charge"]["factors"], side["timing"])
        require(side["charge_inputs_sha256"] == digest({"support": inputs["support"], "cohort": cohort})
                and 0 < side["peak_rss_bytes"] <= source["limits"]["memory_bytes"]
                and sum(row["entries"] for row in side["trees"].values()) <= source["limits"]["max_entries"]
                and all(0 <= row["max_row_bytes"] <= source["limits"]["max_row_bytes"] for row in side["trees"].values()),
                "charge binding or resource bound failed")
    require(native["charge"] == portable["charge"], "experimental normalization diverged")
    check_access(access, binding, native, portable, inputs, fixture=fixture)
    return {"binding": binding, "equivalence": "FIXTURE PASS" if fixture else "MEASUREMENTS AGREE",
            "logical_trees": len(TREES), "views": len(order), "offline_check": "PASS"}


def check_zip(path, receipt=None):
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        require(len(names) == len(set(names)) and "manifest.json" in names
                and set(names) <= MEMBERS | {"manifest.json"}
                and sum(info.file_size for info in archive.infolist()) <= MAX_EVIDENCE_BYTES,
                "invalid or oversized evidence archive")
        manifest = decode(archive.read("manifest.json"))
        require(manifest["schema"] == FORMAT and set(manifest["files"]) == set(names) - {"manifest.json"},
                "manifest inventory mismatch")
        records = {}
        for name, record in manifest["files"].items():
            raw = archive.read(name)
            require(record == {"sha256": hashlib.sha256(raw).hexdigest(), "size": len(raw)}, f"altered member: {name}")
            records[name] = decode(raw)
    status = records["status.json"]
    require(type(status["exit_code"]) is int, "invalid terminal exit code")
    result = {"status": status["status"], "exit_code": status["exit_code"], **file_identity(path)}
    if receipt is not None:
        require(encode(receipt) == encode(result), "contradictory external evidence receipt")
    source = records["source.json"]
    require(status["binding"] == digest(source), "terminal status belongs to another attempt")
    if status["status"] == "complete":
        require(set(records) == MEMBERS and status["exit_code"] == 0 and status["last_durable_stage"] == "compared"
                and status["first_failure"] is None and status["secondary_errors"] == [] and status["unknowns"] == []
                and encode(status["children"]) == encode({"native": 0, "portable": 0, "negative": 0}),
                "contradictory complete status")
        evidence = check_observations(*(records[name + ".json"] for name in
            ("source", "inputs", "native", "portable", "index", "access", "preservation", "support")))
        require(evidence == records["check.json"], "recorded check differs from independent comparison")
        return {**result, **evidence}
    require(status["status"] == "failed" and status["exit_code"] == 1 and status["first_failure"]
            and "check.json" not in records, "contradictory failure status")
    return {**result, "equivalence": "NOT VERIFIED", "first_failure": status["first_failure"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--receipt", type=Path, required=True)
    arguments = parser.parse_args()
    try:
        result = check_zip(arguments.archive, decode(arguments.receipt.read_bytes()))
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, ArithmeticError, ImportError, zipfile.BadZipFile) as error:
        print(f"BLOCKED: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, sort_keys=True))
    return result["exit_code"]


if __name__ == "__main__":
    raise SystemExit(main())
