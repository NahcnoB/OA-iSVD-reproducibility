from pathlib import Path
import os,sys,numpy as np,subprocess as sp
root=Path(__file__).resolve().parent; kit=Path(os.environ['KIT'])
sys.path.insert(0,str(kit));from koo_tec import Figure,Scale,Box,render
out=root/'figures';out.mkdir(exist_ok=True);os.chdir(out)
def save(name):
 render(names=[name],backend='matplotlib')
 sp.run([sys.executable,'-B',str(kit/'validate.py'),name+'.check.json','--width-mm','166'],check=True)
 sp.run(['pdftoppm','-scale-to','1300','-singlefile','-png',name+'.pdf',name+'web'],check=True)
def panels(name):
 f=Figure(name,width_mm=166,line_width=.75)
 p=np.load(root/(name+'.npz'))
 return f,p
def pairlines(b,x,y,z,v):
 b.contours(x,y,z,[-v,v],opt='ink,line width=.38bp',negative='dash pattern=on 1.5bp off 1.0bp')
def errors():
 f,p=panels('terms');x,y=p['x'],p['y'];w=130;h=w*np.ptp(y)/np.ptp(x)
 for i,(key,title0,lim,lab) in enumerate([('V','Reprojection error',6,r'Transverse mode error $(\times 10^{-6})$'),('P','Pressure response error',2,r'Pressure response error $(\times 10^{-6})$')]):
  sc=Scale(-lim,lim,'diverging','cf'+key)
  for j,title in enumerate([title0,r'Accumulated $J$ term',r'Residual $\times 500$']):
   z=p[key][j]*(500 if j==2 else 1)
   b=Box(f,'c%dr%d'%(j,i),34+(20+w)*j,68+(1-i)*(h+86),w,h,[x[0],x[-1]],[y[0],y[-1]],[1,2,3,4],[-2,-1,0,1,2],xlabel='$x/D$',ylabel='$y/D$' if not j else '',off=19,title=title,tag='abcdef'[i*3+j],yl=(not j))
   b.titles=('x/D','y/D');b.flood(x,y,z,scale=sc)
   pairlines(b,x,y,z,2 if not i else 0.6)
  f.bar(87,10+(1-i)*(h+86),308,scale=sc,ticks=range(-lim,lim+1,2 if not i else 1),title=lab)
 save('terms')
errors()
