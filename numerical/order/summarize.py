"""Aggregate the conversion records. Run python3 -B summarize.py NEW_OUTPUT."""
from pathlib import Path
import csv
import sys
import numpy as np

CASES = {f"{src}{k}":n for src in "PV" for k,n in enumerate([152,332,92,392],1)}
SEEDS = list(range(8101,8121))


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, data):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def entry(row, order):
    x = {key: float(v) for key,v in row.items() if key!="case"}
    c = row["case"]
    assert x["n"] == CASES[c]
    d, pi, j = x["d"], x["p0"], x["j"]
    v, p, a = x["v"], x["p"], x["a"]
    radius = a*a+(2*a+a*a)*v+2*np.sqrt(1+v)*(1+a)*j+j*j
    assert 0 < abs(d-pi) <= radius and abs(radius/x["rad"]-1)<1e-14
    rel = abs(d-pi)/d
    assert all(np.isfinite(val) for val in x.values())
    cosine = (pi*pi-v*v-p*p)/(2*p*v)
    assert abs(cosine)<=1
    return dict(order=order, case=c, source=c[0], schedule=int(c[1]), n=int(x["n"]),
                kappa=x["kappa"], d=d, pi=pi, j_Z=j, abs_rel=rel,
                abs_rel_pct=100*rel, below_one_percent=int(rel<0.01),
                signed_rel_pct=100*(d-pi)/d, radius_pct=100*radius/d, j_over_d_pct=100*j/d,
                v=v, spatial=p, cosine=cosine, d_over_v=d/v,
                spatial_only_pct=100*abs(p-d)/d, temporal_only_pct=100*abs(v-d)/d,
                no_alignment_pct=100*abs(np.hypot(v,p)-d)/d)


def stats(label, data):
    vals = np.array([r["abs_rel_pct"] for r in data])
    worst = data[np.argmax(vals)]
    out = dict(group=label,n_cases=len(data),lt1=int(sum(vals<1)),eq1=int(sum(vals==1)),gt1=int(sum(vals>1)),
               d_above_pi=sum(r["d"]>r["pi"] for r in data),
               worst_order=worst["order"],worst_case=worst["case"])
    for key in ("abs_rel_pct","d","pi","j_Z","j_over_d_pct","radius_pct","cosine",
                "spatial_only_pct","temporal_only_pct","no_alignment_pct"):
        q = np.quantile([r[key] for r in data], [0,.25,.5,.75,.95,1], method="linear")
        out.update({key+"_"+k: v for k,v in zip(("min","q25","med","q75","q95","max"),q)})
    for key in ("spatial_only_pct","temporal_only_pct","no_alignment_pct"):
        out["pi_closer_than_"+key] = sum(r["abs_rel_pct"]<r[key] for r in data)
    return out


def summarize(out):
    original = [entry(r,"original") for r in rows(out/"original.csv")]
    all_orders = [entry(r,seed) for seed in SEEDS for r in rows(out/f"{seed}.csv")]
    assert [r["case"] for r in original] == list(CASES)
    assert [(r["order"],r["case"]) for r in all_orders] == [(i,c) for i in SEEDS for c in CASES]
    write(out/"conversions.csv", original + all_orders)
    write(out/"inputs.csv", [r for seed in SEEDS for r in rows(out/f"{seed}_inputs.csv")])
    groups = [stats("original",original),stats("permuted",all_orders)]
    for key, values in (("source",list("PV")), ("case",list(CASES))):
        for value in values:
            groups.append(stats(value,[r for r in all_orders if r[key]==value]))
    per_seed = [stats(s,[r for r in all_orders if r["order"]==s]) for s in SEEDS]
    write(out/"groups.csv",groups)
    write(out/"orders.csv",per_seed)
    for row in groups:
        print(row["group"],row["lt1"],"of",row["n_cases"],"below 1%. Median, 95th percentile and max (%)",
              *(f"{row['abs_rel_pct_'+key]:.9f}" for key in ("med","q95","max")))
    print("Seeds with all eight below 1%:", sum(row["lt1"]==8 for row in per_seed), "of",len(SEEDS))
    print("Worst case",groups[1]["worst_order"],groups[1]["worst_case"])


if __name__=="__main__":
    summarize(Path(sys.argv[1]))
