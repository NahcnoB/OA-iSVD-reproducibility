"""Check the small numerical records without NumPy, source data or native code."""
import json
import math
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable Python assertions.")
records = json.loads(Path(__file__).with_name("results.json").read_text())


def check():
    for name, row in records.items():
        if name != "base":
            errors = [row["signed_percent"][k] for k in ("J", "L", "G")]
            rounded = [round(x, 2) for x in errors]
            assert rounded == {"round": [16.34, 100.03, 16.01], "carry": [4.35, 100.02, 3.19]}[name]
            print(name, "signed errors in percent for J, L, G", rounded)
        for key in ("temporal", "map_on_X"):
            v = row[key]
            assert len(v) == 20 and all(math.isfinite(x) and x >= 0 for x in v)
            ranks = [next(i for i, x in enumerate(v, 1) if x <= t) for t in (0.1, 0.01, 0.001, 0.0001)]
            print(name, key, "first ranks", ranks)
            assert ranks == [5, 9, 15, 20] and abs(v[-1] - 8.07e-5) < 5e-8
    for key in ("batch", "high"):
        for rank, target in (("9", 0.674), ("20", 2.78), ("200", 31.42)):
            a, b, c = (records[mode][key][rank] for mode in ("base", "round", "carry"))
            assert all(math.isfinite(x) and x > 0 for x in (a, b, c))
            print(key, "rank", rank, "base/carry", a / c)
            assert round(a / c, 3 if rank == "9" else 2) == target


if __name__ == "__main__":
    check()
