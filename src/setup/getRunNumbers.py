#! /usr/bin/python

#
# Description:
# ================================================================
# Time-stamp: "2023-01-24 12:27:19 trottar"
# ================================================================
#
# Author:  Richard L. Trotta III <trotta@cua.edu>
#
# Copyright (c) trottar
#
import sys, os

def read_run_list(filename, selection):
    """Read the ordinary list, with the released cohort applied when selected."""
    selected = selection["estimator"] == "joint_d"
    if not selected:
        if not os.path.exists(filename):
            return ""
        with open(filename) as stream:
            return "".join(line + " " for line in stream)

    import re
    match = re.fullmatch(
        r"Q4p4W2p74(right|left|center)_(lowe|highe)(_dummy)?",
        os.path.basename(filename),
    )
    if not match:
        raise ValueError("Joint D run-list identity mismatch: " + str(filename))
    phi, epsilon, dummy = match.groups()
    if phi == "right" and epsilon == "lowe":
        return ""
    if not os.path.isfile(filename):
        raise FileNotFoundError("Joint D required run list missing: " + str(filename))
    with open(filename) as stream:
        try:
            runs = [int(run) for run in stream.read().split()]
        except ValueError as exc:
            raise ValueError("Joint D malformed run list: " + str(filename)) from exc
    if not runs or any(run <= 0 for run in runs) or len(runs) != len(set(runs)):
        raise ValueError("Joint D empty, invalid or duplicate run list: " + str(filename))
    if selection["profile"] == "colleague_q4p4":
        from background_config import joint_d_colleague_configuration

        row = joint_d_colleague_configuration(dict(EPSSET=epsilon), phi)
        expected = row["scientific_configuration"]["dummy_runs" if dummy else "data_runs"]
        missing = sorted(set(expected) - set(runs))
        if missing:
            raise ValueError(f"Joint D required runs {missing} absent from {filename}")
        removed = sorted(set(runs) - set(expected))
        if removed:
            print(f"Joint D colleague excludes unselected runs from {filename}: {removed}", file=sys.stderr)
        runs = expected
    return " ".join(map(str, runs))


if __name__ == "__main__":
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "utility"))
    from background_config import resolve_joint_d_selection

    print(read_run_list(sys.argv[1], resolve_joint_d_selection()))
