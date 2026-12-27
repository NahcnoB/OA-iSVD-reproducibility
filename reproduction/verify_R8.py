"""Offline R8 checks. Optional regenerated records are read from a separate working copy."""
from pathlib import Path
import argparse
import csv
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
    raise SystemExit("Enable Python assertions.")
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","OMP_THREAD_LIMIT","VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
os.environ.pop("POD_CORE_RECORD",None)
ROOT = Path(__file__).resolve().parent
CM = ROOT / "work/experiments"
NEW = CM / "rev8"
STUDY = CM / "rev7/study"


def rows(file):
    with file.open(encoding="utf-8",newline="") as fp:
        return list(csv.DictReader(fp))


def load(file):
    return json.loads(file.read_text(encoding="utf-8"))


def same(a,b,tag="value"):
    if isinstance(a,dict):
        assert a.keys() == b.keys(),tag
        for k in a:
            same(a[k],b[k],tag+"."+k)
    elif isinstance(a,list):
        assert len(a)==len(b),tag
        for k,(v,w) in enumerate(zip(a,b)):
            same(v,w,f"{tag}[{k}]")
    elif isinstance(a,float):
        assert math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,rel_tol=2e-10,abs_tol=0), (tag,a,b)
    else:
        assert a==b,(tag,a,b)


def replay(stem,result,*args):
    raw = subprocess.check_output([sys.executable,"-B",NEW/(stem+".py"),*args],cwd=ROOT,text=True)
    same(load(NEW/result),json.loads(raw),stem)
    print(f"Matched all fields of {result}.",flush=True)


def secondary(records):
    d = {r["measure"]:float(r["value"]) for r in records}
    assert len(records)==len(d)==20
    return d


def stored():
    replay("targeted","targeted.json")
    replay("mixed","mixed.json")
    x = load(NEW/"targeted.json")
    original = load(STUDY/"summary.json")
    for k in "AB":
        measured = original[k]["accepted"]
        same(x[k]["mean_ms_OTNHR"],[1000*measured["means"][i] for i in "OTNHR"])
        for i in "TNHR":
            same(x[k][i][0],measured["vs"+i][0])
            same(x[k][i][2],measured["vs"+i][3])
    assert x["gap"]["min_split_r"]==x["OA"]["argmax_direct"]==x["H"]["argmax_direct"]==128
    assert x["gap"]["rank128_order_of_199"]==1
    v = load(NEW/"neighbor.json")
    assert len(v)==8
    for name in ("oa","explicit"):
        for key in "UW":
            a,b = [v[f"{name}_{key}_{n}"] for n in (128,129)]
            assert a[1]*b[1]<0
            for norm,proj,frac in (a,b):
                assert 0<frac<=1 and norm>0
                same(frac,(proj/norm)**2)
    j = load(NEW/"entry_result.json")
    a = [r for r in rows(STUDY/"audit.csv") if r["case"]=="B" and r["method"]=="O"]
    assert len(a)==j["steps"]==288 and sum(int(r["emit"]) for r in a)==j["probed"]==90
    old,new = [(int(p["n"]),int(r["n"]),int(r["q"])) for p,r in zip(a,a[1:])
               if p["route"]=="H" and r["route"]=="R"][0][:2]
    assert [(int(p["n"]),int(r["n"]),int(r["q"])) for p,r in zip(a,a[1:])
            if p["route"]=="H" and r["route"]=="R"]==[(j["switch_after"],j["append"],j["q"])]==[(176,177,6)]
    assert [r["emit"] for r in a if int(r["n"]) in (old,new)]==["1","0"]
    assert sum(int(r["emit"]) for r in a if int(r["n"])<=old)==54
    d = secondary(rows(NEW/"secondary/check.csv"))
    for key in ("kappa","pi","dSin","jZ","radius"):
        same(j[key],d[key],key)
    for name,key in (("dV","v"),("cosine","cos"),("pi_error_percent","full_absrel_pct"),
                     ("no_weights_percent","unweighted_absrel_pct"),("no_alignment_percent","unaligned_absrel_pct")):
        same(j[name],d[key],name)
    v,p,c,h,t,s = [d[k] for k in ("v","p","cos","alpha","jZ","dSin")]
    same(d["pi"],math.sqrt(v*v+p*p+2*v*p*c))
    same(d["unaligned"],math.hypot(v,p))
    same(d["radius"],h*h+(2*h+h*h)*v+2*math.sqrt(1+v)*(1+h)*t+t*t)
    same(d["lower"],d["pi"]-d["radius"])
    same(d["upper"],d["pi"]+d["radius"])
    assert d["lower"]<=s<=d["upper"] and d["gram_Remainder"]<=d["radius"]
    assert 0<=d["eq22_relative"]<1e-24 and 0<=d["closure"]<1e-26
    same(j["abs_diff"],abs(j["pi"]-s))
    same(j["radius_div_dSin"],d["radius"]/s)
    for name,value in (("pi",d["pi"]),("no_weights",d["unweighted"]),("no_alignment",d["unaligned"]),("weight_term_alone",p)):
        same(j[name+"_percent" if name!="pi" else "pi_error_percent"],100*abs(value/s-1))
    print("Checked the archived n=176 transition, both arithmetic summaries and the neighboring-mode projections.",flush=True)


def native_channel(file):
    file = file.resolve(strict=True)
    replay("channel_entry","entry_result.json",file)
    with tempfile.TemporaryDirectory() as tmp:
        t=Path(tmp)
        (t/"dumps").mkdir()
        (t/"input.bin").symlink_to(file)
        shutil.copyfile(STUDY/"main.cpp",t/"archived.cpp")
        shutil.copyfile(NEW/"secondary/take_state.cpp",t/"main.cpp")
        subprocess.run(["bash",STUDY/"build.sh",CM/"cross"],cwd=t,check=True)
        z = subprocess.check_output(["./trial"],cwd=t,text=True)
        a = list(csv.DictReader(io.StringIO(z)))
        b = [{k:r[k] for k in ("n","q","route","probe")} for r in rows(STUDY/"audit.csv")
             if r["case"]=="B" and r["method"]=="O" and int(r["n"])<=176 and r["emit"]=="1"]
        assert a==b and len(a)==54
        header = (CM/"rev3/independent/entry320/dd.cpp").read_text().split("void trial",1)[0]
        assert header.count("constexpr int n=320;")==1
        (t/"mat.hpp").write_text(header.replace("constexpr int n=320;","constexpr int n=176;"))
        shutil.copyfile(NEW/"secondary/check.cpp",t/"check.cpp")
        sdk = subprocess.check_output(["xcrun","--show-sdk-path"],text=True).strip()
        subprocess.run(["clang++","-isystem",sdk+"/usr/include/c++/v1","-O3","-ffp-contract=off",
                        "-std=c++17","check.cpp","-o","check"],cwd=t,check=True)
        data = subprocess.check_output(["./check"],cwd=t,text=True)
        same(secondary(rows(NEW/"secondary/check.csv")),secondary(list(csv.DictReader(io.StringIO(data)))),"secondary")
        print("Replayed 288 steps and 90 outputs. The separate two-component check matched 54 outputs through n=176 and all 20 stored quantities.",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native-map",type=Path,metavar="WORKING_COPY",help="pass a regenerated working extraction to the R7 map check")
    p.add_argument("--native-neighbor",type=Path,metavar="CFD_DIR",help="use regenerated batch.bin, oa.bin and explicit.bin")
    p.add_argument("--native-channel",type=Path,metavar="INPUT_BIN",help="replay the two transition diagnostics from the prepared input.bin on macOS")
    args=p.parse_args()
    options=["--native-map",args.native_map.resolve()] if args.native_map else []
    subprocess.run([sys.executable,"-B","verify_R7.py",*options],cwd=ROOT,check=True)
    stored()
    if args.native_neighbor:
        replay("neighbor","neighbor.json",args.native_neighbor.resolve(strict=True))
    if args.native_channel:
        native_channel(args.native_channel)
    print("R8 archived checks passed.")
