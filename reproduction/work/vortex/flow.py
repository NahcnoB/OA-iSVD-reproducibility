"""Freely decaying, uniformly advected vortices in 2-D incompressible Navier–Stokes.
Fields in flow.bin are velocities in lab coordinates minus the prescribed uniform velocity.
Python >=3.10, NumPy >=1.22. No external inputs. Run from this file's directory.
"""
from __future__ import annotations
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key]="1"
from pathlib import Path
import sys, time, csv, json
import numpy as np

NS=192
GRID=64
NU=0.02
K0=5.
KC=11
SEED=261221
U0, V0=10., 5.*(np.sqrt(5.)-1.)
H=0.04
DT=0.005
KOUT=21
def setup(n):
    assert n>3*KC and KOUT<n//2 and KOUT<GRID//2
    k=np.rint(np.fft.fftfreq(n)*n).astype(int)
    a,b=np.meshgrid(k,k)
    q=a*a+b*b
    keep=(3*np.abs(a)<n)&(3*np.abs(b)<n)&(q>0)
    inv=1./np.maximum(q,1)
    w=np.zeros((n,n),complex)
    rng=np.random.default_rng(SEED)
    for i in range(KC+1):
        for j in range(-KC,KC+1):
            if (i==0 and j<=0) or i*i+j*j>KC**2:continue
            r=np.sqrt(i*i+j*j)
            amp=r**3*np.exp(-1.25*(r/K0)**2)
            w[j,i]=amp*np.exp(2j*np.pi*rng.random())
            w[-j,-i]=w[j,i].conjugate()
    w/=np.sqrt(np.sum(inv*abs(w)**2))
    return a,b,q,keep,inv,w

def write_csv(path,rows):
    with Path(path).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)

def spectral_moments(W,q,inv):
    mag=abs(W)**2
    return .5*np.sum(mag*inv), .5*np.sum(mag), .5*np.sum(mag*q)

def solve(n,dt,label,save=True):
    t0=time.perf_counter()
    a,b,q,keep,inv,w=setup(n)
    d=np.stack((1j*b*inv,-1j*a*inv,np.ones_like(a)))
    # w_t = -div[(u',v') w] + nu Delta w. The physical mean current is
    # integrated exactly by the phase factor at output, absent from RK4.
    def rhs(W):
        u,v,z=np.fft.ifft2(d*W,norm='forward').real
        ux,vy=np.fft.fft2(np.stack((u*z,v*z)),norm='forward')
        dw=(-1j*(a*ux+b*vy))*keep-NU*q*W
        E,Z,P=spectral_moments(W,q,inv)
        return dw,np.array([Z,P])
    k=np.rint(np.fft.fftfreq(GRID)*GRID).astype(int)
    filt=(np.abs(k)<=KOUT)
    # Project *before* sampling on GRID x GRID. Do not wrap fine modes.
    pr=np.ix_(k,k)
    filt2=filt[:,None]*filt[None,:]
    ax,ay=a[pr],b[pr]
    mod=(d[:2,:, :][:,k,:][:,:,k])*filt2
    rate=U0*ax+V0*ay
    E0,Z0,_=spectral_moments(w,q,inv)
    table=[]
    X=np.empty((NS,2,GRID,GRID))
    steps=round(H/dt)
    assert abs(steps*dt-H)<1e-12
    accum=np.zeros(2)
    for j in range(NS):
        t=j*H
        E,Z,P=spectral_moments(w,q,inv)
        uv=mod*w[pr]*np.exp(-1j*rate*t)
        vel=np.fft.ifft2(uv,norm='forward')
        X[j]=vel.real
        eout=.5*np.mean(np.sum(vel.real**2,axis=0))
        fu,fv=np.fft.fft2(X[j],norm='forward')
        div=np.fft.ifft2(1j*(ax*fu+ay*fv),norm='forward')
        table.append(dict(frame=j+1,time=t,E=E,Z=Z,E_output=eout,
                    E_defect=(E+2*NU*accum[0]-E0)/E0,Z_defect=(Z+2*NU*accum[1]-Z0)/Z0,
                    div_max=abs(div).max(),mean_velocity_defect=max(abs(X[j].mean((1,2)))),
                    leakage_imag=abs(vel.imag).max(),CFL_fluct=dt*n/(2*np.pi)*np.max(abs(vel.real).sum(0))))
        if j+1<NS:
            for _ in range(steps):
                k1,d1=rhs(w)
                k2,d2=rhs(w+.5*dt*k1)
                k3,d3=rhs(w+.5*dt*k2)
                k4,d4=rhs(w+dt*k3)
                w+=(dt/6.)*(k1+2*k2+2*k3+k4)
                accum+=(dt/6.)*(d1+2*d2+2*d3+d4)
        if j%48==0:print(label,j,round(E,7),round(Z,7),round(time.perf_counter()-t0,1),flush=True)
    assert np.isfinite(X).all()
    if save:X.astype('<f8').tofile(label+'.bin')
    write_csv(label+'_balance.csv',table)
    print(label,'maxima',*[max(abs(r[z]) for r in table) for z in ['E_defect','Z_defect','div_max','CFL_fluct']],flush=True)
    return X

def spectrum(X):
    a=X.reshape(NS,-1).T
    sv=np.linalg.svd(a,compute_uv=False)
    ratios=np.cumsum(sv**2)/sum(sv**2)
    write_csv("spectrum.csv",[dict(i=i+1,sigma=v,energy_fraction=ratios[i]) for i,v in enumerate(sv)])
    d=dict(N=2*GRID*GRID,frames=NS,kappa=sv[0]/sv[-1],sigma1=sv[0],sigma_last=sv[-1],
           rank_int=int(np.sum(sv>sv[0]*max(a.shape)*np.finfo(float).eps)),rank99=int(np.searchsorted(ratios,.99)+1))
    print(d)
    Path("spectrum.json").write_text(json.dumps(d,indent=2)+"\n")

if __name__=="__main__":
    if len(sys.argv)==1:
        size,dt,label=96,DT,'flow'
    else:
        size,dt,label=sys.argv[1:]
    x=solve(int(size),float(dt),label)
    spectrum(x)
