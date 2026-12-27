from pathlib import Path
import numpy as np
r = Path(__file__).resolve().parents[1]
X = np.fromfile(r.parent/'rev3/data/V.bin',dtype='<f8').reshape(512,8192).T
def omg(x):
    v=x.T.reshape(-1,2,64,64)
    F=np.fft.fft2(v,norm='ortho')
    f=np.fft.fftfreq(64)*64
    f[32]=0
    return (1j*(f*F[:,1]-f[:,None]*F[:,0])).reshape(len(v),-1).T
def norm2(v):return np.vdot(v,v).real
W=omg(X)
for k in 'BHRNZ':
    if k=='B': u,s,vt=np.linalg.svd(X,full_matrices=False)
    else:
        u,s,vt=(np.fromfile(r/f'field/raw/V{k}512{z}',dtype='<f8') for z in 'USW')
        u=u.reshape(512,-1).T
        vt=vt.reshape(512,-1)
    cu=omg(u)
    E=np.cumsum(s*s)/norm2(X)
    Z=np.cumsum((abs(cu)**2).sum(axis=0)*s*s)/norm2(W)
    print(k,np.searchsorted(E,.9)+1,np.searchsorted(Z,.9)+1)
    print('r  E    Z    (1-omega residual²/omega²)   (1-omega last residual²/omega last²)')
    for m in [259,260,327,328]:
        if k!='B': continue
        w=omg((u[:,:m]*s[:m])@vt[:m])
        print(m, E[m-1], Z[m-1], 1-norm2(W-w)/norm2(W),1-norm2((W-w)[:,-1])/norm2(W[:,-1]))
