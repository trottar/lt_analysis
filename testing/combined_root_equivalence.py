"""Reader observations for combined experimental ROOT inputs.

No ROOT or analysis modules are imported by the evidence primitives. The
measurement functions import the existing readers in the isolated worker.
"""

from collections import Counter
from contextlib import ExitStack, redirect_stdout
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import runpy
import struct
import sys
from unittest.mock import patch


class Refusal(ValueError):
    """An invariant failed before a comparison could be admitted."""


def require(condition, message):
    if not condition:
        raise Refusal(message)


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def digest(value):
    return hashlib.sha256(encode(value)).hexdigest()


def file_identity(path):
    with Path(path).open("rb") as stream:
        before = os.fstat(stream.fileno())
        checksum = hashlib.sha256()
        size = 0
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
            size += len(block)
        after = os.fstat(stream.fileno())
        final = Path(path).stat()

    def stable(info):
        return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns,
                info.st_ctime_ns if os.name != "nt" else None)

    require(stable(before) == stable(after) == stable(final) and after.st_size == size,
            f"input changed during read: {Path(path).name}")
    return {"sha256": checksum.hexdigest(), "size": size}


class OrderedDigest:
    def __init__(self, domain, schema):
        self.checksum = hashlib.sha256()
        self.count = 0
        self.add(encode([domain, schema]))
        self.count = 0

    def add(self, record):
        self.checksum.update(struct.pack(">Q", len(record)))
        self.checksum.update(record)
        self.count += 1

    def result(self):
        return {"count": self.count, "sha256": self.checksum.hexdigest()}


def span_keys(spans, entries):
    """Expand the path-free original identity map, verifying each boundary."""
    position = 0
    for occurrence, span in enumerate(spans):
        require(set(span) == {"start", "length", "local_start", "source", "tree", "run", "occurrence"},
                "invalid span fields")
        require(all(type(span[key]) is int for key in ("start", "length", "local_start", "run", "occurrence"))
                and span["start"] == position and span["local_start"] == 0
                and span["length"] >= 0 and span["occurrence"] == occurrence and span["run"] > 0,
                "noncontiguous span or invalid occurrence")
        require(re.fullmatch(r"[0-9a-f]{64}", span["source"]) and span["tree"].isidentifier(),
                "invalid original source or tree identity")
        position += span["length"]
        require(position <= entries, "span exceeds tree entries")
        for local_entry in range(span["length"]):
            yield span["source"], span["tree"], local_entry
    require(position == entries, "span map does not cover tree")


def draw_record(populations, seed):
    import numpy as np
    from joint_d_statistics import shared_event_draw

    generator = np.random.Generator(np.random.PCG64(seed))
    draws = shared_event_draw({label: {
        "source": [key[0] for key in keys], "tree": [key[1] for key in keys],
        "entry": [key[2] for key in keys], "w": np.ones(len(keys)),
    } for label, keys in populations.items()}, generator)
    records = {}
    shared = {}
    occurrences = 0
    for view_index, (label, keys) in enumerate(populations.items()):
        stream = OrderedDigest("shared_event_draw", [label, "PCG64", seed])
        for key, multiplicity in zip(keys, draws[label]):
            value = int(multiplicity)
            previous, memberships = shared.setdefault(key, (value, []))
            require(previous == value, "shared event received different draw multiplicities")
            if memberships and memberships[-1][0] == view_index:
                memberships[-1] = (view_index, memberships[-1][1] + 1)
            else:
                memberships.append((view_index, 1))
            stream.add(encode([key, value]))
            occurrences += 1
        records[label] = stream.result()
    profiles = Counter(tuple(memberships) for _, memberships in shared.values())
    return {"seed": seed, "rng": "PCG64", "numpy": np.__version__,
            "order": list(populations), "views": records,
            "unique_keys": len(shared), "shared_occurrences": occurrences - len(shared),
            "view_multiplicities": [
                {"views": [list(item) for item in memberships], "keys": keys}
                for memberships, keys in sorted(profiles.items())
            ]}


LEAF_WIDTH = {
    "Bool_t": 1, "Char_t": 1, "UChar_t": 1, "Short_t": 2, "UShort_t": 2,
    "Int_t": 4, "UInt_t": 4, "Long64_t": 8, "ULong64_t": 8,
    "Float_t": 4, "Double_t": 8,
}


def no_indirection(tree):
    for items in (tree.GetListOfFriends(), tree.GetListOfAliases()):
        require(not items or not items.GetEntries(), "ROOT friends or aliases are unsupported")


def schema_of(tree):
    no_indirection(tree)
    schema = []
    for branch in tree.GetListOfBranches():
        name = str(branch.GetName())
        leaves = branch.GetListOfLeaves()
        require(branch.ClassName() == "TBranch" and not branch.GetFileName()
                and branch.GetEntries() == tree.GetEntries()
                and not branch.GetListOfBranches().GetEntries() and leaves.GetEntries() == 1,
                f"unsupported branch storage or layout: {name}")
        leaf = leaves.At(0)
        count = leaf.GetLeafCount()
        leaf_type = str(leaf.GetTypeName())
        require(leaf_type in LEAF_WIDTH and leaf.ClassName() != "TLeafC" and leaf.GetLenStatic() > 0,
                f"unsupported stored leaf type: {name}/{leaf_type}")
        schema.append({"branch": name, "branch_title": str(branch.GetTitle()),
                       "leaf": str(leaf.GetName()), "leaf_title": str(leaf.GetTitle()),
                       "type": leaf_type, "fixed_length": int(leaf.GetLenStatic()),
                       "count": str(count.GetName()) if count else None})
    require(schema and len({leaf["leaf"] for leaf in schema}) == len(schema),
            "missing or ambiguous primitive leaf layout")
    for leaf in schema:
        if leaf["count"] is not None:
            counters = [candidate for candidate in schema if candidate["leaf"] == leaf["count"]]
            require(len(counters) == 1 and counters[0]["type"] == "Int_t"
                    and counters[0]["fixed_length"] == 1 and counters[0]["count"] is None,
                    "unsupported count leaf")
    return schema


def load_payload_reader(ROOT):
    # GetValue() would coerce integers to double and can lose significant bits.
    # Encode the underlying typed buffers in little-endian order in C++.
    require(ROOT.gInterpreter.Declare(r"""
        #include <TLeaf.h>
        #include <TTree.h>
        #include <cstdint>
        #include <stdexcept>
        #include <string>
        #include <vector>
        class CombinedROOTRow {
            std::vector<TLeaf*> leaves;
            std::vector<unsigned> widths;
        public:
            void Add(TLeaf* leaf, unsigned width) {
                if (!leaf) throw std::runtime_error("missing typed leaf");
                leaves.push_back(leaf);
                widths.push_back(width);
            }
            std::string Hex(unsigned limit) const {
                const char* digits = "0123456789abcdef";
                uint16_t marker = 1;
                bool little = *reinterpret_cast<unsigned char*>(&marker) == 1;
                std::string out;
                auto append = [&](unsigned byte) {
                    out.push_back(digits[byte >> 4]);
                    out.push_back(digits[byte & 15]);
                };
                for (size_t i = 0; i < leaves.size(); ++i) {
                    auto leaf = leaves[i];
                    int count = leaf->GetLen();
                    unsigned width = widths[i];
                    if (count < 0 || count > leaf->GetNdata() || out.size()/2 + 4 + uint64_t(count)*width > limit)
                        throw std::runtime_error("decoded row byte limit exceeded");
                    for (unsigned j = 0; j < 4; ++j) append((unsigned(count) >> (8*j)) & 255);
                    auto data = static_cast<const unsigned char*>(leaf->GetValuePointer());
                    if (count && !data) throw std::runtime_error("missing decoded leaf buffer");
                    for (int j = 0; j < count; ++j)
                        for (unsigned k = 0; k < width; ++k)
                            append(data[j*width + (little ? k : width-1-k)]);
                }
                return out;
            }
        };
    """), "typed ROOT reader declaration failed")


def root_key(root, name, expected_class, *, absent=False):
    keys = [item for item in root.GetListOfKeys() if str(item.GetName()) == name]
    if not keys and absent:
        return None
    require(len(keys) == 1 and str(keys[0].GetClassName()) == expected_class,
            f"unexpected or missing stored {expected_class} key: {name}")
    item = root.Get(name)
    require(item and str(item.ClassName()) == expected_class, f"cannot read ROOT key: {name}")
    return item


def read_root(ROOT, stack, path):
    root = ROOT.TFile.Open(str(path), "READ")
    require(root, f"unreadable ROOT input: {Path(path).name}")
    stack.callback(root.Close)
    require(root.IsOpen() and not root.IsZombie() and not root.TestBit(ROOT.TFile.kRecovered),
            f"corrupt ROOT input: {Path(path).name}")
    return root


def chain_members(chain, name, approved):
    if chain is None:
        return []
    no_indirection(chain)
    members = []
    for member in chain.GetListOfFiles():
        text = str(member.GetTitle())
        path = Path(text)
        require(str(member.GetName()) == name and path.is_absolute() and ":" not in text
                and ".." not in path.parts and text in approved and path.resolve(strict=True) == approved[text],
                f"unapproved ROOT member for {name}")
        members.append((text, approved[text]))
    return members


def inspect_native(ROOT, root, name, files, role):
    approved = {alias: Path(item["path"]) for item in files for alias in item["aliases"]}
    chain = root_key(root, name, "TChain", absent=True)
    members = chain_members(chain, name, approved)
    spans, schemas, expected = [], [], []
    position = 0
    for item in files:
        with ExitStack() as stack:
            source = read_root(ROOT, stack, item["path"])
            tree = root_key(source, name, "TTree")
            schema = schema_of(tree)
            size = int(tree.GetEntries())
            require(size >= 0, f"invalid entry count for {role}/{name}/{item['run']}")
        spans.append({"run": item["run"], "occurrence": len(spans), "start": position,
                      "length": size, "local_start": 0, "source": item["identity"]["sha256"],
                      "tree": name})
        schemas.append(schema)
        if size:
            expected.append(Path(item["path"]))
        position += size
    require(schemas and all(schema == schemas[0] for schema in schemas), f"member schema drift: {role}/{name}")
    require([resolved for _, resolved in members] == expected,
            f"missing, duplicate or reordered chain member: {role}/{name}")
    require((chain is None and position == 0) or (chain is not None and int(chain.GetEntries()) == position),
            f"stored chain count mismatch: {role}/{name}")
    return chain, schemas[0], spans, [span["occurrence"] for span in spans if span["length"]]


def observe_tree(ROOT, tree, schema, spans, indices, role, name, limits, *, physical=False, files=()):
    from apply_cuts import original_skim_entry

    entries = sum(span["length"] for span in spans)
    require(entries <= limits["max_entries"] and (tree is None or int(tree.GetEntries()) == entries),
            f"tree exceeds declared entry bound or does not match its spans: {role}/{name}")
    active_views = {view: iter(rows) for view, rows in indices.items()}
    next_row = {view: next(rows, None) for view, rows in active_views.items()}
    context = [role, name, schema, spans]
    content = OrderedDigest("tree content", context)
    spans_content = [OrderedDigest("span content", [role, name, schema, span]) for span in spans]
    view_content = {view: OrderedDigest("view content", [context, view]) for view in indices}
    view_identity = {view: OrderedDigest("view identity", [role, name, view]) for view in indices}
    view_keys = {view: [] for view in indices}
    active_members = [(span_index, span) for span_index, span in enumerate(spans) if span["length"]]
    member_index, peak_row = 0, 0
    previous_member = None
    for row, key in enumerate(span_keys(spans, entries)):
        span_index, span = active_members[member_index]
        if row == span["start"] + span["length"]:
            member_index += 1
            span_index, span = active_members[member_index]
        if physical:
            filename, original_tree, local = original_skim_entry(tree, row)
            source = files[span_index]
            require(int(tree.GetTreeNumber()) == member_index and filename in source["aliases"]
                    and Path(filename).resolve(strict=True) == Path(source["path"])
                    and (source["identity"]["sha256"], original_tree, local) == key,
                    f"original physical entry mismatch: {role}/{name}/{row}")
        require(tree is not None and tree.GetEntry(row) > 0, f"unreadable row: {role}/{name}/{row}")
        if member_index != previous_member:
            current = tree.GetTree() if physical else tree
            require(schema_of(current) == schema, f"active ROOT schema mismatch: {role}/{name}/{row}")
            buffers = ROOT.CombinedROOTRow()
            for leaf in schema:
                buffers.Add(current.GetLeaf(leaf["leaf"]), LEAF_WIDTH[leaf["type"]])
            previous_member = member_index
        payload = bytes.fromhex(str(buffers.Hex(limits["max_row_bytes"])))
        peak_row = max(peak_row, len(payload))
        content.add(payload)
        spans_content[span_index].add(payload)
        for view, wanted in next_row.items():
            if wanted == row:
                view_content[view].add(payload)
                view_identity[view].add(encode(key))
                view_keys[view].append(key)
                next_row[view] = next(active_views[view], None)
    require(all(row is None for row in next_row.values()), f"invalid selected row order: {role}/{name}")
    result = {"schema": schema, "entries": entries, "content": content.result(),
              "spans": [stream.result() for stream in spans_content], "max_row_bytes": peak_row,
              "views": {view: {"content": view_content[view].result(), "keys": view_identity[view].result()}
                        for view in indices}}
    return result, view_keys


def views(tree, species, config, entries, label):
    if species == "pion":
        return {"control": range(entries)}
    from apply_cuts import SelectedSkimEntries, select_joint_d_colleague_skim
    source = tree if tree is not None else SelectedSkimEntries(None, (), label)
    return {f"{kind}_{rf}": view.original_entries for (kind, rf), view in
            select_joint_d_colleague_skim(source, config, label, apply_rf=True).items()}


def observe(ROOT, request, *, native):
    """Observe six logical trees. Export only validated stored combined objects."""
    from background_config import joint_d_colleague_configuration
    from prompt_trees import get_prompt_tree_name, get_rand_tree_name

    config = joint_d_colleague_configuration(request["context"], "Left")["scientific_configuration"]
    layout = {
        "kaon": ("Uncut_Kaon_Events",),
        "pion": (get_prompt_tree_name("pion", "lowe", "noRF"), get_rand_tree_name("pion", "lowe", "noRF")),
    }
    limits = request["limits"]
    load_payload_reader(ROOT)
    output = {"trees": {}, "files": {}, "members": {}, "member_schema_sha256": {}}
    index = {} if native else request["index"]
    populations = {}
    observed_entries = 0
    if native:
        import rand_sub
        require({key: getattr(rand_sub, key) for key in ("UTILPATH", "LTANAPATH", "ANATYPE")}
                == request["reader_context"], "native selected-reader resolver mismatch")
    ROOT.TTree.SetMaxTreeSize(limits["max_file_bytes"] + 1)
    for role, info in request["roles"].items():
        species, sample = role.split("_")
        with ExitStack() as stack:
            root = read_root(ROOT, stack, info["path"])
            if native:
                destination = Path(info["export"])
                require(not os.path.lexists(destination), f"foreign export name: {role}")
                exported = ROOT.TFile.Open(str(destination), "CREATE")
                require(exported and exported.IsOpen() and not exported.IsZombie(), f"export refused: {role}")
                stack.callback(exported.Close)
                prepared = {name: inspect_native(ROOT, root, name, info["backing"], role)
                            for name in layout[species]}
                validated = rand_sub._joint_d_source_trees(
                    root, request["context"], "Left", species, sample, layout[species],
                    config if species == "kaon" else None,
                )
            else:
                destination = Path(info["path"])
                require(file_identity(destination) == info["identity"], f"export bytes changed: {role}")
                expected_names = {name for name in layout[species] if
                                  any(span["length"] for span in index[f"{role}/{name}"]["spans"])}
                require({str(key.GetName()) for key in root.GetListOfKeys()} == expected_names,
                        f"unexpected portable ROOT objects: {role}")
            for name in layout[species]:
                label = f"{role}/{name}"
                if native:
                    tree, schema, spans, members = prepared[name]
                    require((tree is None and validated[name].GetEntries() == 0) or tree == validated[name],
                            f"production reader disagrees with inspected object: {label}")
                    output["members"][label] = members
                    output["member_schema_sha256"][label] = [digest(schema) for _ in spans]
                    index[label] = {"schema": schema, "spans": spans}
                else:
                    schema, spans = index[label]["schema"], index[label]["spans"]
                    tree = root_key(root, name, "TTree", absent=True)
                entries = sum(span["length"] for span in spans)
                observed_entries += entries
                require(observed_entries <= limits["max_entries"], "aggregate decoded entry limit exceeded")
                require(bool(tree) or not entries, f"missing tree with declared entries: {label}")
                if tree is not None:
                    require(int(tree.GetEntries()) == entries, f"tree entry count mismatch: {label}")
                    if not native:
                        require(schema_of(tree) == schema, f"portable tree schema mismatch: {label}")
                indices = views(tree, species, config, entries, label)
                observation, keys = observe_tree(ROOT, tree, schema, spans, indices, role, name, limits,
                                                 physical=native, files=info.get("backing", ()))
                output["trees"][label] = observation
                populations.update({f"{label}/{view}": values for view, values in keys.items()})
                if native and entries:
                    exported.cd()
                    clone = tree.CloneTree(-1, "fast")
                    require(clone and clone.ClassName() == "TTree" and clone.GetCurrentFile() == exported
                            and int(clone.GetEntries()) == entries and schema_of(clone) == schema,
                            f"standalone clone did not preserve layout and count: {label}")
                    require(clone.Write(name, ROOT.TObject.kOverwrite) > 0, f"ROOT export failed: {label}")
        output["files"][role] = file_identity(destination)
    output["draw"] = draw_record(populations, request["seed"])
    output["index_sha256"] = digest(index)
    return output, index


def owner_script(path, arguments):
    stdout = io.StringIO()
    with patch.object(sys, "argv", [str(path), *arguments]), redirect_stdout(stdout):
        scope = runpy.run_path(str(path), run_name="__main__")
    return stdout.getvalue(), scope


def read_cohort(context, run_lists, expected_count, expected_dummy):
    from background_config import resolve_joint_d_selection
    from getRunNumbers import read_run_list

    selection = resolve_joint_d_selection(context, environ={})
    result = {}
    for role, path in run_lists.items():
        selected = [int(token) for token in read_run_list(path, selection).split()]
        listed = [int(token) for token in Path(path).read_text(encoding="utf-8").split()]
        require((len(selected) == expected_count if role == "data" else selected == [expected_dummy]),
                f"unexpected selected {role} scope")
        result[role] = {"selected": selected, "listed": listed,
                        "excluded": [run for run in listed if run not in selected]}
    return result


def pion_timing_from_table(raw, run):
    """Project the last matching row of the frozen rand_sub timing lookup."""
    matches = []
    lines = io.StringIO(raw.decode("utf-8"), newline=None)
    next(lines, None)
    for line_number, row in enumerate(lines, 2):
        fields = row.partition("#")[0].rstrip().split(",")
        try:
            first, last = int(fields[0]), int(fields[1])
            if first <= run <= last:
                bunch, offset, skipped, windows, peak = (float(fields[i]) for i in range(2, 7))
                require(all(map(math.isfinite, (bunch, offset, skipped, windows, peak))) and windows > 0,
                        f"invalid pion timing values on line {line_number}")
                matches.append({"line": line_number, "run_range": [first, last],
                                "bunch_spacing": bunch, "coin_offset": offset, "skipped_windows": skipped,
                                "n_windows": windows, "prompt_peak": peak})
        except (IndexError, ValueError) as error:
            raise Refusal(f"invalid pion timing table line {line_number}: {error}") from error
    require(matches, f"no pion timing table entry for run {run}")
    return {"owner": "Timing_Parameters.csv", "table_sha256": hashlib.sha256(raw).hexdigest(),
            "run": run, "matching_lines": [row["line"] for row in matches], "selected_row": matches[-1],
            "n_windows": matches[-1]["n_windows"]}


def timing_records(path, request, factors):
    from background_config import joint_d_colleague_configuration, joint_d_colleague_random_windows

    raw = Path(path).read_bytes()
    require({"sha256": hashlib.sha256(raw).hexdigest(), "size": len(raw)} == request["support"]["timing.csv"],
            "timing table differs from the bound support input")
    # rand_sub uses the last run in the Left data list, even if its PID log
    # is absent. It keeps the table's count before replacing the kaon count.
    pion = pion_timing_from_table(raw, request["cohort"]["data"]["selected"][-1])
    configuration = joint_d_colleague_configuration(request["context"], "Left")
    kaon = {"owner": "colleague_q4p4", "projection_sha256": configuration["scientific_projection_sha256"],
            "n_windows": joint_d_colleague_random_windows(request["context"], "Left", None)}
    for role in (kaon, pion):
        role["random_coefficients"] = {"data": -factors["normfac_data"] / role["n_windows"],
                                       "dummy": factors["normfac_dummy"] / role["n_windows"]}
    return {"kaon": kaon, "pion": pion}


def charge_records(code, request, *, native):
    from background_config import resolve_analysis_runtime_config, validate_joint_d_charge_result
    from farm_env import ltsep_paths
    import get_eff_charge

    context = request["context"]
    config = request["normalization"]
    observed = {}
    payloads = {}
    for role, decision in request["cohort"].items():
        runs = " ".join(map(str, decision["selected"]))
        if native:
            original = ltsep_paths.create_ltsep_root
            script = code / "src/setup/findEffectiveCharge.py"
            label = config["charge_labels"][role]

            def private_charge_owner(caller, *args):
                resolved = original(caller, *args)
                if Path(caller) == script:
                    require(str(resolved.SKIMPATH) == config["installed_skimpath"]
                            and str(resolved.ANATYPE) == config["anatype"], "charge caller resolver mismatch")
                    # Redirect the charge owner's one output role. Preserve its
                    # real skim test and the efficiency/calibration callers.
                    from types import SimpleNamespace
                    return SimpleNamespace(UTILPATH=resolved.UTILPATH, OUTPATH=resolved.OUTPATH,
                                           SKIMPATH=resolved.SKIMPATH, ANATYPE=resolved.ANATYPE,
                                           LTANAPATH=config["private_ltanapath"])
                return resolved

            with patch.object(ltsep_paths, "create_ltsep_root", private_charge_owner):
                payload, scope = owner_script(script, [config["efficiency_table"], runs, "kaon", label])
            expected_table = (Path(config["private_ltanapath"]) / "OUTPUT" / "Analysis" / f"{config['anatype']}LT"
                              / f"table_kaon_{label}.csv")
            require(Path(scope["foutcsv"]) == expected_table == expected_table.resolve(strict=True),
                    "charge owner wrote outside its private analysis table role")
            require(Path(scope["SKIM_OUTPATH"]).resolve(strict=True) == Path(config["charge_skim_dir"]),
                    "charge owner checked a different skim-presence directory")
        else:
            payload = request["charge_payloads"][role]
        validate_joint_d_charge_result(runs, role, payload)
        payloads[role] = payload
        charge, errors, efficiency, efficiency_errors, _, _, _ = [
            line.split() for line in payload.strip().splitlines()]
        formatted, scope = owner_script(code / "src/setup/calcTotalEffectiveCharge.py",
                                        [" ".join(charge), " ".join(errors)])
        require(re.fullmatch(r"[0-9]+\.[0-9]{3}\n[0-9]+\.[0-9]{5}\n", formatted)
                and float(formatted.split()[0]) > 0, f"invalid formatted charge for {role}")
        observed[role] = {"payload": payload, "total_formatted": formatted,
                          "total": float(scope["tot_eff_charge"]), "error": float(scope["tot_eff_charge_err"]),
                          "efficiency": list(map(float, efficiency)), "efficiency_errors": list(map(float, efficiency_errors))}
    inp = dict(context)
    with patch.dict(os.environ, {"LT_ANALYSIS_ESTIMATOR": "joint_d", "LT_ANALYSIS_JOINT_D_PROFILE": "colleague_q4p4"}):
        configured = resolve_analysis_runtime_config(context["Q2"], context["W"], allow_test_setting=False)
    inp.update(tmin=configured["tmin"], tmax=configured["tmax"], NumtBins=configured["num_t_bins"],
               NumPhiBins=configured["num_phi_bins"])
    for side in ("left", "center", "right"):
        left = side == "left"
        inp["runNum" + side.capitalize()] = " ".join(map(str, request["cohort"]["data"]["selected"])) if left else "0"
        for role in ("data", "dummy"):
            table = observed[role]["total_formatted"].split()
            inp[f"{role}_charge_{side}"] = float(table[0]) if left else 0.0
            inp[f"{role}_charge_err_{side}"] = float(table[1]) if left else 0.0
        data_lines = payloads["data"].strip().splitlines()
        inp[f"InData_efficiency_{side}"] = " ".join(data_lines[2].split()) if left else "0"
        inp[f"InData_error_efficiency_{side}"] = " ".join(data_lines[3].split()) if left else "0"
    inp["efficiency_table"] = config["efficiency_table"]
    with patch.object(get_eff_charge, "LTANAPATH", config["pid_root"]), redirect_stdout(io.StringIO()) as log:
        factors = get_eff_charge.get_eff_charge({"phi_setting": "Left"}, inp, all_data=False)
    observed["factors"] = {name: float(factors[name]) for name in ("normfac_data", "normfac_dummy")}
    observed["data_graph"] = {"efficiency": factors["InData_efficiency"].tolist(),
                              "errors": factors["InData_error_efficiency"].tolist(),
                              "absolute_errors": [float(factors["G_data_eff"].GetErrorY(i))
                                                  for i in range(factors["G_data_eff"].GetN())]}
    require(all(math.isfinite(value) and value > 0 for value in observed["factors"].values()),
            "nonfinite experimental normalization")
    observed["pid_log_diagnostics_sha256"] = hashlib.sha256(log.getvalue().encode()).hexdigest()
    return observed
