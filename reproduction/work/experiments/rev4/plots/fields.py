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
def phase():
 f,p=panels('piv');x,y=p['x'],p['y'];w=130;h=w*np.ptp(y)/np.ptp(x)
 sc=Scale(-6,6,'diverging','velocity')
 for j in range(3):
  for i,title in enumerate(['Measured','Modes 2 and 3','Residual']):
   z=p['vel'][j*2,i]
   b=Box(f,'c%dr%d'%(j,i),34+(20+w)*j,68+(2-i)*(h+21),w,h,[x[0],x[-1]],[y[0],y[-1]],range(10,61,10),[-10,0,10],xlabel=r'$x$ (mm)' if i==2 else '',ylabel=r'$y$ (mm)' if not j else '',off=21,title=title+r', $%d^\circ$'%(90*j),tag='abcdefghi'[i*3+j],xl=i==2,yl=(not j))
   b.titles=('x (mm)','y (mm)');b.flood(x,y,z,scale=sc)
   if i<2:pairlines(b,x,y,z,2)
 f.bar(86,12,310,scale=sc,ticks=[-6,-4,-2,0,2,4,6],title=r'Transverse velocity fluctuation or residual (m s$^{-1}$)')
 save('piv')
def vort():
 f,p=panels('vortex');z=np.load(root/'two.npy')
 x=y=np.linspace(0,2*np.pi,65);w=129
 ticks={0:'0',np.pi/2:r'\pi/2',np.pi:r'\pi',1.5*np.pi:r'3\pi/2',2*np.pi:r'2\pi'}
 sc=Scale(-30,30,'diverging','curl')
 for k,a in enumerate(z):
  i,j=divmod(k,3);title=['Input',r'$r=260$',r'$r=328$'][j]+r', $t_{%d}$'%(256*(i+1))
  a=np.pad(a,((0,1),(0,1)),mode='wrap')
  b=Box(f,'k%d'%k,39+(20+w)*j,67+(1-i)*(w+23),w,w,[0,2*np.pi],[0,2*np.pi],ticks,ticks,xlabel='$x$' if i else '',ylabel='$y$' if not j else '',off=25,title=title,tag='abcdef'[k],xl=bool(i),yl=not j)
  b.titles=('x','y');b.flood(x,y,a,scale=sc)
  pairlines(b,x,y,a,10)
 f.bar(86,12,310,scale=sc,ticks=range(-30,31,10),title=r'Vorticity, $\omega$')
 save('vortex')
for m in (sys.argv[1:] or ['phase','vort']):globals()[m]()
