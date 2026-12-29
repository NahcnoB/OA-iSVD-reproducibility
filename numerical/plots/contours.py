"""Figure for the pressure response to the same unit vector. Run in a new folder."""
import sys, os
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
from koo_tec import Figure,Scale,render
from layouts import Grid
data=np.load(sys.argv.pop(1))
assert list(data['ranks'])==[128,129] and int(data['input_mode'])==129
x,y=np.unique(data['x']),np.unique(data['y'])
assert np.array_equal(np.array(np.meshgrid(x,y)).reshape(2,-1),np.array([data['x'],data['y']]))
f=Figure('Fields',width_mm=166,line_width=.75)
g=Grid(f,2,4,aspect=(x[-1]-x[0])/(y[-1]-y[0]),bars='row',sharex=True,sharey=True,left=32,right=6,hgap=12,vgap=27)
for row,(ex,limit,lev,ticks) in enumerate([(10,4.2,.45,[-4,-2,0,2,4]),(11,2.4,.4,[-2,-1,0,1,2])]):
 sc=Scale(-limit,limit,group='rank'+str(row+128))
 for j,(key,name) in enumerate([('batch','DGESDD'),('oa','OA-iSVD'),('H','Fixed H'),('CGS2_DGESDD','CGS2 + DGESDD')]):
  z=data[key][row].reshape((len(y),len(x)))*10.**ex
  b=g.box(row,j,(x.min(),x.max()),(y.min(),y.max()),[1,2,3,4],[-2,-1,0,1,2],title=name if row==0 else '',xlabel=r'$x/D$',ylabel=r'$y/D$',name=key+str(128+row),off=22)
  b.titles=('x/D','y/D')
  b.flood(x,y,z,scale=sc)
  b.contours(x,y,z,levels=[-lev,lev],opt='ink,line width=.39bp',negative='dash pattern=on 1.45bp off 1.05bp')
 g.colorbar(sc,row=row,title=r'$r=%d,\qquad 10^{%d}\,\delta p_{%d}$'%(128+row,ex,128+row),ticks=ticks,width=176)
render(backend='matplotlib')
