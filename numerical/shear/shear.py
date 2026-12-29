from pathlib import Path
import os,sys
import numpy as np
source=Path(sys.argv.pop(1)).resolve()
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
from koo_tec import Figure,Scale,render
from layouts import Grid
def curves():
 d=np.genfromtxt(source/'curves.csv',names=True,delimiter=',')
 x=d['rank']
 assert np.array_equal(x,np.arange(1,201))
 f=Figure('Shear',width_mm=166,line_width=.75)
 g=Grid(f,1,2,aspect=1.30,left=41,right=9,hgap=46,legend=1)
 xt=r'Retained velocity modes, $r$'
 a=g.box(0,0,[0,203],[1e-15,4e-6],[0,40,80,120,160,200],{10.**i:'10^{%s}'%i for i in [-15,-13,-11,-9,-7,-6]},xlabel=xt,ylabel=r'Relative map error, $e_r$',log='y',off=34,name='all',title='Periodic shear flow')
 b=g.box(0,1,[134.6,145.4],[.32,14],[135,137,139,141,143,145],{.4:'0.4',.6:'0.6',1:'1',2:'2',4:'4',6:'6',10:'10'},xlabel=xt,ylabel=r'Relative map error, $10^7 e_r$',log='y',off=24,name='near',title='Truncation near modes 139 and 140')
 a.titles=('Retained velocity modes','Relative spectral error')
 b.titles=('Retained velocity modes','Relative spectral error x 1e7')
 keys=[('oa','OA-iSVD','blue','-','o'),('batch','Batch DGESDD','red','--','s'),('H','Fixed H','teal','-.','d'),('cgs','CGS2 + DGESDD','violet',':','^')]
 for j,(k,l,c,sty,m) in enumerate(keys):
  y=d[k]
  a.xy(x,y,c,sty,name=l)
  ix=np.arange(2+4*j,200,19)
  a.mark(x[ix],y[ix],c,m,name=l+' markers',sz=3.1)
  sel=(x>=135)&(x<=145)
  b.xy(x[sel],y[sel]*1e7,c,sty,mark=m,name=l,sz=3.8)
 g.legend([(l,c,sty,m) for k,l,c,sty,m in keys],placement='bottom')
def fields():
 d=np.load(source/'fields.npz')
 assert tuple(d['ranks'])==(139,140) and int(d['input_mode'])==140
 X=np.fromfile(source/'X.bin','<f8').reshape(200,2,32,64)
 f=Figure('ShearFields',width_mm=166,line_width=.75)
 g=Grid(f,3,2,aspect=63/31,bars='row',sharex=True,sharey=True,left=32,right=9,hgap=18,vgap=26)
 for i in range(3):
  sc=Scale(-.1,.1,group='velocity') if not i else Scale(-1.6,1.6,group='errors'+str(i))
  lev=.015 if not i else .25
  for j in range(2):
   if i==0:
    z=X[9*j,1]
    title=r'Transverse velocity at $t=%.1f$'%(.9*j)
   else:
    name=['','batch','oa'][i]
    title=['','Batch DGESDD','OA-iSVD'][i]+r', $r=%d$'%(139+j)
    z=d[name][j].reshape(32,64)*1.e8
   a=g.box(i,j,(1,64),(1,32),[1,16,32,48,64],[1,8,16,24,32],title=title,xlabel=r'Block index, $j_y$',ylabel=r'$j_x$',off=19,name='block%d%d'%(i,j))
   a.titles=('y block','x block')
   xx,yy=np.arange(1,65),np.arange(1,33)
   a.flood(xx,yy,z,scale=sc)
   if abs(z).max()>lev:
    a.contours(xx,yy,z,levels=[-lev,lev],opt='ink,line width=.36bp',negative='dash pattern=on 1.3bp off 1.05bp')
  g.colorbar(sc,row=i,title=r'$u_y$' if not i else r'$10^8\,\delta p_r$',ticks=[-.1,-.05,0,.05,.1] if not i else [-1.5,-1,-.5,0,.5,1,1.5],width=187)
curves()
fields()
render(backend='matplotlib')
