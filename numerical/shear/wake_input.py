import numpy as np,hashlib,sys
from scipy.io import loadmat
from pathlib import Path
args=loadmat(sys.argv[1],variable_names=['X_star','p_star'])
p=args['p_star'][args['X_star'][:,0]<=5].copy(order='F')
p-=p.mean(axis=0);p-=p.mean(axis=1,keepdims=True)
assert hashlib.sha256(p.T.tobytes()).hexdigest()=='07ec989edf777170a59df45141361e7ae2646a93b99fc72cfd39913321d4024a'
p.T.tofile('P.bin')
assert hashlib.sha256(Path('X.bin').read_bytes()).hexdigest()=='9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179'
