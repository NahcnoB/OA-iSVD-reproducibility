import os,sys
from pathlib import Path
p=Path(__file__).resolve().parent/'work/experiments/rev6'
os.chdir(p)
sys.path.insert(0,str(p))
from claims6 import claims
from external import external
print(claims())
print(external(Path('../paper/verification')))
print('R6 stored checks passed')
