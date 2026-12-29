"""Run from a directory containing all_angles.csv with the koo_tec and layouts modules on PYTHONPATH."""
import numpy as np
from koo_tec import Figure,render
from layouts import Grid
d=np.genfromtxt('all_angles.csv',delimiter=',',names=True)
x=np.arange(1,200)
assert np.all(d['rank'].reshape(13,199)==x)
y=d['lead_deg'].reshape(13,199)[1:]
assert y.min()>1e-10 and y.max()<90
f=Figure('Sensitivity',width_mm=166,line_width=.75)
g=Grid(f,1,2,aspect=1.37,left=39,right=12,hgap=44,legend=1)
xl=r'Retained velocity modes, $r$'
yl=r'Largest principal angle (deg)'
a=g.box(0,0,[0,202],[1.e-10,200],[0,40,80,120,160,200],{10.**j:'10^{%s}'%j for j in range(-10,3,2)},xlabel=xl,ylabel=yl,log='y',off=32,name='full',title='Leading temporal subspace')
b=g.box(0,1,[75,161],[0,94],[80,100,120,140,160],[0,15,30,45,60,75,90],xlabel=xl,ylabel=yl,off=20,name='weak',title='Sensitivity at higher ranks')
for t in (a,b):t.titles=('Retained velocity modes','Largest principal angle in degrees')
curves=[(y.min(0),'Minimum','teal','--','s'),(y.max(0),'Maximum','red','-.','d'),(np.median(y,axis=0),'Median','blue','-','o')]
for i,(z,l,c,sty,m) in enumerate(curves):
 for ax,ms in [(a,x>0),(b,(x>=75)&(x<=161))]:
    ax.xy(x[ms],z[ms],c,sty,name=l)
    sel=ms & np.isin(x,np.arange(6+i*4,199,21) if ax==a else np.arange(80+i*3,160,11))
    ax.mark(x[sel],z[sel],c,m,name=l+' markers',sz=3.2)
g.legend([(l,c,sty,m) for z,l,c,sty,m in [curves[0],curves[2],curves[1]]])
render(backend='matplotlib')
