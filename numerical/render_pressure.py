"""Render the three pressure figures in a NEW folder. See README.md."""
from pathlib import Path as P
import shutil, subprocess, sys,os
if len(sys.argv)!=3:raise SystemExit('Usage: python3 render_pressure.py REPLAY_DIRECTORY NEW_FIGURE_DIRECTORY')
here=P(__file__).resolve().parent
raw=P(sys.argv[1]).resolve()
out=P(sys.argv[2]).resolve()
if out.exists() or here in out.parents:raise ValueError('Use a new path outside the numerical supplement')
assert (raw/'pressure_fields.npz').is_file()
shutil.copytree(here/'plots',out)
for f in ['all_ranks.csv','extra.csv']:
 shutil.copyfile(raw/'data'/f,out/f)
shutil.copyfile(here/'jacobi/data/jacobi.csv',out/'jacobi.csv')
for args in [('draw.py','Response'),('draw.py','Comparison'),('contours.py',str(raw/'pressure_fields.npz'))]:
 subprocess.run([sys.executable,'-B',*args],cwd=out,check=True)
