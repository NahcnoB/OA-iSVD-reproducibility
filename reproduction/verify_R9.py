"""Verify R9 stored records and optionally replay Figure 15 from a local MAT file."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess as sp
import sys
import tempfile

if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise SystemExit("Enable Python assertions.")
for key in ("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "VECLIB_MAXIMUM_THREADS",
            "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0", KOO_FIGURES_BACKEND="matplotlib")
os.environ.pop("POD_CORE_RECORD", None)
ROOT = Path(__file__).resolve().parent
CM = Path("work/experiments")
FIG = CM/"rev9/fig"
STUDY = CM/"rev7/study"
MAT_SHA = "3e39e1b7015fbd7260d6bab12e509764ddc765b7fb9d7f8881394cd16c744e8b"
PYTHON = [sys.executable, "-B"]


def rows(path):
    with (ROOT/path).open(newline="",encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads((ROOT/path).read_text(encoding="utf-8"))


def close(a,b,rtol=1.e-11):
    assert math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,rel_tol=rtol), (a,b)


def stored():
    base = [r for r in rows(STUDY/"audit.csv") if (r["case"],r["method"])==("B","O")]
    ref = rows(STUDY/"ref.csv")
    replay = rows(FIG/"replay/replay.csv")
    stats = load(FIG/"replay/stats.json")
    assert stats["input_sha256"] == (ROOT/STUDY/"input.sha").read_text().splitlines()[1].split()[0]
    assert (stats["case"],stats["method"],stats["n"],stats["raw_frame_one_based"])==("B","O",182,438)
    assert len(base)==len(ref)==len(replay)==stats["archive_steps_matched"]==288
    assert stats["archive_diagnostics_bitwise_text_match"] is True and stats["r99_vs_batch_mismatches"]==0
    for n,(r,b,a) in enumerate(zip(replay,base,ref),33):
        assert set(r) == set(b)-{"case","method"} and r == {k:b[k] for k in r}, n
        assert r["n"] == a["n"] == str(n) and r["r99"] == r["batch99"] == a["r99"]
    outputs = [r for r in replay if r["emit"]=="1"]
    assert len(outputs)==stats["output_probes_matched"]==90
    assert [(r["n"],r["route"],r["r99"]) for r in outputs if 176 <= int(r["n"]) <= 182] == [
        ("176","H","117"),("182","R","120")]
    assert replay[177-33]["route"]=="R" and replay[177-33]["emit"]=="0"
    for k,limit in dict(x=1.e-12,u=1.e-11,v=1.e-11,s=1.e-10,top=1.e-11).items():
        v = [float(r[k]) for r in outputs]
        assert all(0<=x<=limit for x in v) and max(v)==stats["max_over_outputs"][k]
    close(stats["full_relative_F_n182"],float(replay[182-33]["x"]))
    close(stats["max_relative_singular_error_n182"],float(replay[182-33]["s"]))
    small,large = [stats["ranks"][str(n)] for n in (117,120)]
    assert small["energy_fraction"] < .99 <= large["energy_fraction"]
    for d in (small,large):
        close(1.-d["energy_fraction"], d["relative_F"]**2)
        close(d["column182_l2"], d["column182_vector_rms_cm_s"]*math.sqrt(2024))
        assert 0 <= d["relative_F_difference_to_batch"] < 1.e-12
    for x,y in (("total_F","relative_F"),("column182_l2","column182_relative_l2")):
        close(small[x]/small[y], large[x]/large[y])
    check_figure(replay,stats)
    sys.path.insert(0,str(ROOT/FIG/"engine"))
    from validate import pdf_summary
    pdf = pdf_summary(ROOT/FIG/"Figure15.pdf",166)
    print("Figure 15: 288 steps, 90 outputs, two ranks on the same 182 columns,",
          pdf["width_mm"], "x",pdf["height_mm"],"mm,",len(pdf["embedded_fonts"]),"embedded fonts.",flush=True)


def check_figure(replay,stats):
    metrics = load(FIG/"metrics.json")
    ranks = rows(FIG/"ranks.csv")
    assert metrics["mat"] == MAT_SHA and len(ranks)==len(replay)
    assert metrics["raw_frame"] == stats["raw_frame_one_based"] == 256 + metrics["n"] == 438
    assert metrics["latest_request"]==176 and metrics["retained"]==2024 and metrics["excluded"]==40*52-2024
    latest = None
    no_request = []
    for a,b in zip(replay,ranks):
        if a["emit"]=="1":
            latest = a["r99"]
        gap = "" if latest is None else str(int(a["r99"])-int(latest))
        assert b==dict(n=a["n"],rank99=a["r99"],output=a["emit"],latest_reported_rank=latest or "",deficit=gap)
        if a["emit"]=="0" and latest is not None:
            no_request.append((int(a["q"]),int(gap)))
    assert all(delta>=0 for q,delta in no_request)
    assert metrics["unrequested_after_first"] == len(no_request) == 195
    assert metrics["deficit_after_first"] == sum(d>0 for q,d in no_request) == 125
    assert metrics["q6_between"] == sum(q==6 for q,d in no_request) == 60
    assert metrics["q6_deficit"] == sum(q==6 and d>0 for q,d in no_request) == 43
    assert metrics["timeline"] == [int(a["r99"]) for a in replay if 176<=int(a["n"])<=182]
    for k in ("117","120"):
        for m,s in (("energy","energy_fraction"),("prefix_pct","relative_F"),("column_pct","column182_relative_l2")):
            close(metrics[k][m],100*stats["ranks"][k][s])
    assert metrics["117"]["energy"] < metrics["energy119"] < 99 <= metrics["120"]["energy"]
    # These last relations check the reported signs only. Native replay verifies site-level quantities.
    assert 0 < metrics["abs_u_error_grew"] < metrics["retained"]
    assert metrics["117"]["u_pct"] > metrics["120"]["u_pct"] > 0
    assert 0 < metrics["117"]["u_abs_max"] < metrics["120"]["u_abs_max"]
    print("Reconciled the 99% energy ranks and the prefix and last-column residuals.",
          "Counts with an older, smaller rank: 125/195 overall and 43/60 at q=6.",flush=True)


def native_figure(mat):
    mat = mat.resolve(strict=True)
    assert mat.is_file() and hashlib.sha256(mat.read_bytes()).hexdigest()==MAT_SHA, "Unexpected MAT file."
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        fig = root/FIG
        study = root/STUDY
        for rel in (STUDY, CM/"cross", FIG):
            shutil.copytree(ROOT/rel, root/rel)
        (study/"Hl_pPIV.mat").symlink_to(mat)
        outputs = ["replay/replay.csv","replay/stats.json","ranks.csv","metrics.json","Figure15.pdf"]
        for name in outputs:
            (fig/name).unlink()
        env = dict(os.environ,MPLCONFIGDIR=str(root/"mpl"))
        sp.run([*PYTHON,fig/"replay/replay.py","--bundle",root,"--mat",mat,"--out",fig/"replay"],
               cwd=root,env=env,check=True)
        for name in ("draw.py","verify.py"):
            sp.run([*PYTHON,name,"--study",study],cwd=fig,env=env,check=True)
        for name in outputs[:-1]:
            actual = (fig/name).read_bytes()
            reference = (ROOT/FIG/name).read_bytes()
            if name.endswith(".json"):
                assert json.loads(actual)==json.loads(reference),name
            else:
                assert actual==reference,name
        def render(pdf):
            data=sp.check_output(["pdftoppm","-singlefile","-r","300",pdf],cwd=root)
            assert data.startswith(b"P6")
            return hashlib.sha256(data).hexdigest()
        digest = render(fig/"Figure15.pdf")
        assert digest==render(ROOT/FIG/"Figure15.pdf"),"Figure 15 raster changed."
        print("Figure 15 native replay matched both CSV files, both JSON summaries and the 300 dpi raster.",
              "RGB PPM SHA-256",digest,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native-figure",type=Path,metavar="MAT_FILE",help="rebuild Figure 15 from local Hl_pPIV.mat")
    p.add_argument("--native-map",type=Path,metavar="WORKING_COPY",help="R7 pressure map check")
    p.add_argument("--native-neighbor",type=Path,metavar="CFD_DIR",help="R8 adjacent-pair check")
    p.add_argument("--native-channel",type=Path,metavar="INPUT_BIN",help="R8 entry check")
    args=p.parse_args()
    options=[]
    for flag,path in [("--native-map",args.native_map),("--native-neighbor",args.native_neighbor),
                      ("--native-channel",args.native_channel)]:
        if path:
            options.extend([flag,path.resolve(strict=True)])
    sp.run([*PYTHON,"verify_R8.py",*options],cwd=ROOT,check=True)
    stored()
    if args.native_figure:
        native_figure(args.native_figure)
    print("R9 archived checks passed.",flush=True)
