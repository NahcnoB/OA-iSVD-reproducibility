"""Recompute the four timing comparisons from archived records only.

The archive calls OA-iSVD 'plain'. The direct implementations use accepted
segments. The fixed H/R comparisons use uninterrupted streams. Neither
comparison requires running a solver or collecting new timings.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from itertools import product
from pathlib import Path
from statistics import fmean

REPS = range(1, 21)
SET_I = ("PA", "PB", "TA", "TB", "VA", "VB")
SET_II = ("P1", "P2", "P3", "P4", "V1", "V2", "V3", "V4")
LIMITS = {"x": 1e-12, "u": 1e-11, "v": 1e-11, "s": 1e-10, "top": 1e-11}


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _printed(value, expected):
    """Compare only after computing the statistic from unrounded records."""
    places = len(expected.split(".")[1])
    shown = format(value, f".{places}f")
    _require(shown == expected, f"Expected {expected} in the manuscript, got {shown}")
    return float(shown)


def _read(folder, name):
    with (folder / name).open(newline="", encoding="utf-8") as src:
        yield from csv.DictReader(src)


def _seconds(value):
    t = float(value)
    _require(0 < t < math.inf, "Invalid wall time")
    return t


def _segmented(folder):
    methods = ("plain", "brand", "hss")
    cases = SET_I + ("CA",)
    eligible = {}
    for row in _read(folder, "seg_audit.csv"):
        c, m = row["case"], row["method"]
        _require((c, m) not in eligible, f"Duplicate audit for {c} {m}")
        _require(int(row["outputs"]) == (94 if c == "CA" else 235), "Wrong output count")
        errors = {k: float(row[k + "_max"]) for k in LIMITS}
        _require(all(0 <= e < math.inf for e in errors.values()), "Invalid error maximum")
        failed = {k for k, limit in LIMITS.items() if errors[k] > limit}
        excluded = (c, m) == ("CA", "brand")
        _require(failed == ({"s"} if excluded else set()), f"Unexpected audit for {c} {m}")
        _require(int(row["violations"]) == (32 if excluded else 0), "Wrong failure count")
        eligible[c, m] = not failed
    _require(set(eligible) == set(product(cases, methods)), "Incomplete segment audit")
    common = [c for c in cases if all(eligible[c, m] for m in methods)]

    # Count only the first accepted attempt for each consecutive segment.
    # The copy and the cost of rejected attempts are outside the reported sum.
    streams = defaultdict(list)
    for row in _read(folder, "segment_counters.csv"):
        streams[row["case"], row["method"], int(row["rep"])].append(row)
    _require(set(streams) == set(product(cases, methods, REPS)), "Unpaired segments")
    times = {}
    for key, rows in streams.items():
        length = 168 if key[0] == "CA" else 480
        start, attempt = 1, 1
        accepted = []
        for row in rows:
            stop = min(start + 19, length)
            observed = tuple(int(row[k]) for k in ("lo", "hi", "attempt"))
            _require(start <= length and observed == (start, stop, attempt),
                     f"Segment sequence mismatch for {key}")
            ok = all(int(row[k]) == int(row["p"+k]) for k in ("user", "sys", "instr", "cycles"))
            _require(row["accepted"] == str(int(ok)), f"Counter mismatch for {key}")
            if ok:
                accepted.append(_seconds(row["wall"]))
                start, attempt = stop + 1, 1
            else:
                attempt += 1
        _require(start == length + 1, f"Incomplete stream for {key}")
        times[key] = math.fsum(accepted)

    # Cross-check each reconstructed stream against the independently stored total.
    checked = set()
    for row in _read(folder, "seg_times.csv"):
        key = row["case"], row["method"], int(row["rep"])
        _require(key in times and key not in checked, f"Unexpected stream total for {key}")
        _require(row["eligible"] == str(eligible[key[:2]]), f"Eligibility mismatch for {key}")
        _require(math.isclose(times[key], _seconds(row["wall"]), rel_tol=2e-13),
                 f"Segment sum mismatch for {key}")
        checked.add(key)
    _require(checked == set(times), "Missing segment totals")
    totals = {m: fmean(math.fsum(times[c, m, j] for c in common) for j in REPS)
              for m in methods}
    for m, expected in zip(methods, ("12.396", "60.402", "44.645")):
        _printed(totals[m], expected)
    return {"cases": common, "repetitions": len(REPS), "mean_total_s": totals,
            "excluded": {"case": "CA", "method": "brand", "s_failures": 32, "outputs": 94},
            "direct_over_oa": {m: totals[m] / totals["plain"] for m in ("brand", "hss")}}


def _continuous(folder, series, cases, reference_s, oa_s):
    # Set I stores milliseconds and set II stores seconds. Both files contain
    # accepted trials. Simulation cases are outside both combined rows.
    methods = ("plain", "H", "R", "D")
    column = "method" if series == "ab" else "key"
    outputs = defaultdict(set)
    for row in _read(folder, series + "_audit.csv"):
        c, m, n = row["case"], row[column], int(row["n"])
        if c not in cases:
            continue
        _require(33 <= n <= 512 and n not in outputs[c, m], f"Bad request for {c} {m}")
        _require(all(0 <= float(row[k]) <= lim for k, lim in LIMITS.items()),
                 f"Failed output check for {c} {m} at {n}")
        outputs[c, m].add(n)
    _require(set(outputs) == set(product(cases, methods)), "Missing continuous audit")
    for c in cases:
        _require(len(outputs[c, "plain"]) == (235 if series == "ab" else 250)
                 and all(outputs[c, m] == outputs[c, "plain"] for m in methods),
                 f"Different output schedules for {c}")
    times = {}
    for row in _read(folder, series + "_times.csv"):
        if row["case"] not in cases:
            continue
        key = row["case"], row[column], int(row["rep"])
        _require(key not in times and row.get("ok", "1") == "1", f"Bad accepted trial {key}")
        times[key] = (_seconds(row["wall_ms"]) / 1000 if series == "ab"
                      else _seconds(row["wall_s"]))
    _require(set(times) == set(product(cases, methods, REPS)), "Unpaired continuous trials")

    # Pick one fixed H or R per case using the mean across all 20 trials.
    # The saving is a ratio of sums, with no per-trial method selection.
    means = {(c, m): fmean(times[c, m, j] for j in REPS)
             for c, m in product(cases, methods)}
    fixed = {c: min(("H", "R"), key=lambda m: means[c, m]) for c in cases}
    reference = math.fsum(means[c, fixed[c]] for c in cases)
    oa = math.fsum(means[c, "plain"] for c in cases)
    _printed(reference, reference_s)
    _printed(oa, oa_s)
    return {"reference_by_case": fixed, "repetitions": len(REPS),
            "reference_s": reference, "oa_s": oa,
            "saving_pct": 100 * (1 - oa / reference)}


def reanalyse(root: Path) -> dict:
    """Read the reproduction archive and check the manuscript's printed digits."""
    folder = Path(root) / "work/experiments/paper/verification"
    segmented = _segmented(folder)
    ratios = segmented["direct_over_oa"]
    continuous = {"I": _continuous(folder, "ab", SET_I, "13.584", "12.214"),
                  "II": _continuous(folder, "cross", SET_II, "25.348", "24.150")}
    manuscript = {
        "dense_direct_over_oa": _printed(ratios["brand"], "4.87"),
        "hsspack_direct_over_oa": _printed(ratios["hss"], "3.60"),
        "continuous_I_saving_pct": _printed(continuous["I"]["saving_pct"], "10.09"),
        "continuous_II_saving_pct": _printed(continuous["II"]["saving_pct"], "4.73"),
    }
    return {"manuscript": manuscript, "segmented": segmented, "continuous": continuous}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(reanalyse(parser.parse_args().root), allow_nan=False, indent=2))
