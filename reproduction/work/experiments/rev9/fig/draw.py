"""Recreate Figure 15 from the archived input and the OA replay. See README.md."""
from pathlib import Path
import os,sys,hashlib,csv,json,argparse
for k in ['OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[k]='1'
import numpy as np
from scipy.io import loadmat
import contourpy
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'engine'))
from koo_tec import Figure,Box,Scale,pt,render
p=argparse.ArgumentParser()
p.add_argument('--study',type=Path,default=base/'../../rev7/study')
study=p.parse_args().study.resolve()
os.chdir(base)
src=study/'Hl_pPIV.mat'
sha=hashlib.sha256(src.read_bytes()).hexdigest()
assert sha=='3e39e1b7015fbd7260d6bab12e509764ddc765b7fb9d7f8881394cd16c744e8b'
d=loadmat(src)
x,z=[d[k].ravel() for k in ['x','y']]
u,w=[d[k][:,:,:576] for k in ('u','w')]
mask=(np.isfinite(u)&np.isfinite(w)).all(2)
assert mask.shape==(40,52) and mask.sum()==2024
assert np.allclose(np.diff(x),np.diff(z)[0]) and np.allclose(np.diff(z),np.diff(x)[0])
data=np.load('replay/fields.npz')
X=data['X'];s=data['s'];rank=data['rank'];emit=data['emit'].astype(bool)
Y={k:data['Y'+str(k)] for k in (117,120)}
raw=np.vstack([u[mask],w[mask]])
avg=np.zeros(4048)
for j in range(256): avg+=raw[:,j]/256
assert np.array_equal(X,raw[:,256:438]-avg[:,None])
N=np.arange(33,321)
rows=[a for a in csv.DictReader((study/'audit.csv').open()) if (a['case'],a['method'])==('B','O')]
assert np.array_equal(N,[int(a['n']) for a in rows])
assert np.array_equal(rank,[int(a['batch99'])for a in rows])
assert np.array_equal(emit,[int(a['emit'])for a in rows])
assert np.array_equal(rank[N==182],[120])
last=np.maximum.accumulate(np.where(emit,np.arange(len(N)),-1))
ix=(last>=0)&~emit
q6=ix&(N>176)&(N<249)
delta=rank-rank[last]
assert np.all(delta[ix]>=0)
with open('ranks.csv','w') as out:
    print('n,rank99,output,latest_reported_rank,deficit',file=out)
    for i,n in enumerate(N):
        print(n,rank[i],int(emit[i]),rank[last[i]] if last[i]>=0 else '',delta[i] if last[i]>=0 else '',file=out,sep=',')
energy=100*np.cumsum(s*s)/np.sum(s*s)
assert energy[118]<99<=energy[119]
def norm(a):return float(np.linalg.norm(a))
U=X[:2024,-1]
errors={k:U-Y[k][:2024,-1] for k in Y}
def locate(i):
    j,l=np.argwhere(mask)[i]
    return [float(x[j]),float(z[l])]
info={'mat':sha,'raw_frame':438,'n':182,'latest_request':176,'retained':int(mask.sum()),
      'excluded':int((~mask).sum()),'energy119':float(energy[118]),
      'unrequested_after_first':int(ix.sum()),'deficit_after_first':int((delta[ix]>0).sum()),
      'q6_between':int(q6.sum()),'q6_deficit':int((delta[q6]>0).sum()),
      'abs_u_error_grew':int(np.sum(abs(errors[120])>abs(errors[117]))),
      'timeline':rank[(N>=176)&(N<=182)].tolist()}
for k in Y:
    D=X-Y[k]; e=errors[k]
    info[str(k)]={'energy':float(energy[k-1]),'prefix_pct':100*norm(D)/norm(X),
        'column_pct':100*norm(D[:,-1])/norm(X[:,-1]),'u_pct':100*norm(e)/norm(U),
        'u_abs_max':float(abs(e).max()),'peak_cm':locate(np.argmax(abs(e)))}
print(json.dumps(info,indent=2),flush=True)
# All valid sites participate. The finite DAT placeholder is outside every colored cell.
np.savetxt('mask.dat',mask.T.astype(int),fmt='%d')
f=Figure('Figure15',width_mm=166,line_width=.75)
# Match the prescribed line weights at the final 166 mm width.
f.put(r'\path (0,-26) rectangle (467,554);')
X0=[46,231];L=151;H=L*np.ptp(z)/np.ptp(x)
Y0=[148+H+23,148]
scl=[Scale(-15,15,group='streamwise'),Scale(-1.6,1.6,group='error')]
datafields=[U,Y[120][:2024,-1],errors[117],errors[120]]
titles=['Measured fluctuation',r'Reconstruction, $r=120$',r'Residual, $r=117$',r'Residual, $r=120$']
for i,t in enumerate(datafields):
    a,b=divmod(i,2);name=('input','reconstruction','err117','err120')[i]
    B=Box(f,name,X0[b],Y0[a],L,H,(x[0],x[-1]),(z[0],z[-1]),[6,7,8,9,10],[1,2,3,4,5],
        tag='abcd'[i],title=titles[i],ylabel=r'$z$ (cm)' if not b else '',off=21,
        xlabel=r'$x$ (cm)' if a else '',yl=True,xl=bool(a))
    grid=np.zeros_like(mask,dtype=float)
    grid[mask]=t
    B.valid_sites=mask.T
    B.flood(x,z,grid.T,scale=scl[a])
    # No interpolation or line across a cell adjoining a masked measurement.
    gen=contourpy.contour_generator(x=x,y=z,z=np.ma.array(grid.T,mask=~mask.T),corner_mask=False)
    for sign in [1,-1]:
        level=sign*(7.5 if a==0 else .8)
        for j,path in enumerate(gen.lines(level)):
            if len(path)<2:continue
            coords=[pt(B.X(xi),B.Y(zi))for xi,zi in path]
            spec='solid' if sign>0 else 'dash pattern=on 1.65bp off 1.1bp'
            f.put(r'\draw[ink,opacity=.78,line width=.33bp,line join=round,'+spec+'] '+' -- '.join(coords)+';')
def vertical(scale,lo,title):
    f.bars.append(scale)
    x0=402; y0=lo+7; h=H-14; wid=9
    for j in range(8):
        f.put(r'\shade[bottom color=diverging%d,top color=diverging%d] %s rectangle %s;'%(j,j+1,pt(x0,y0+j*h/8),pt(x0+wid,y0+(j+1)*h/8+.03)))
    f.put(r'\draw %s rectangle %s;'%(pt(x0,y0),pt(x0+wid,y0+h)))
    for y in np.linspace(scale.lo,scale.hi,7 if scale.hi==15 else 9):
        y0t=y0+h*(y-scale.lo)/(scale.hi-scale.lo)
        f.line((x0+wid-2,y0t),(x0+wid,y0t))
        f.label(x0+wid+3,y0t,'$%g$'%y,'west',size=8.35)
    f.label(x0+44,y0+h/2,title,angle=90,size=9.3)
vertical(scl[0],Y0[0],r"$u'$ (cm\,s$^{-1}$)")
vertical(scl[1],Y0[1],r"$u'-\widehat{u}'_r$ (cm\,s$^{-1}$)")
def steps(t,r):return np.repeat(t,2)[1:],np.repeat(r,2)[:-1]
A=Box(f,'rank',46,0,214,96,(28,326),(20,170),[40,80,120,160,200,240,280,320],[20,60,100,140],
    tag='e',title='Full record',xlabel=r'Snapshots, $n$',ylabel=r'Required modes, $r_{99}$',off=30)
A.xy(*steps(N,rank),name='Rank at each arrival')
A.mark([176,182],[117,120],c='red',m='s',name='Adjacent requests',sz=4.1)
A.note(218,82,r'$176$--$182$',size=8.3)
f.put(r'\draw[ink,thin,-{Stealth[length=3.1bp]}] '+pt(A.X(207),A.Y(89))+' -- '+pt(A.X(182),A.Y(111))+';')
B=Box(f,'detail',313,0,145,96,(175.7,182.3),(116.45,120.6),list(range(176,183)),[117,118,119,120],
    tag='f',title='Successive requests',xlabel=r'Snapshots, $n$',ylabel=r'$r_{99}$',off=25)
sel=(N>=176)&(N<=182)
B.xy(*steps(N[sel],rank[sel]),name='Rank at each arrival')
B.mark(N[sel&~emit],rank[sel&~emit],m='o',name='Intervening arrivals',sz=4.4)
B.mark(N[sel&emit],rank[sel&emit],c='red',m='s',name='Modes requested',sz=5.)
f.keyline(B.x+7,B.y+85,'Request','red','','s')
f.keyline(B.x+7,B.y+73,'Between requests','blue','','o')
render(names=['Figure15'],backend='matplotlib')
Path('metrics.json').write_text(json.dumps(info,indent=2)+'\n')
