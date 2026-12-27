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
 p=np.load(root/('plate_data/'+name+'.npz'))
 return f,p
def pairlines(b,x,y,z,v):
 b.contours(x,y,z,[-v,v],opt='ink,line width=.38bp',negative='dash pattern=on 1.5bp off 1.0bp')
def piv():
 f,p=panels('piv');x,y=p['x'],p['y'];w=198;h=w*np.ptp(y)/np.ptp(x)
 sc=Scale(-6,6,'diverging','velocity')
 for j in range(2):
  for i,title in enumerate(['Phase average','Modes 2 and 3','Residual']):
   z=p['vel'][j*2,i]
   b=Box(f,'c%dr%d'%(j,i),36+(27+w)*j,69+(2-i)*(h+23),w,h,[x[0],x[-1]],[y[0],y[-1]],range(10,61,10),[-10,-5,0,5,10],xlabel=r'$x$ (mm)' if i==2 else '',ylabel=r'$y$ (mm)' if not j else '',off=25,title=title+r', $%d^\circ$'%(90*j),tag='abcdef'[i*2+j],xl=i==2,yl=(not j))
   b.titles=('x (mm)','y (mm)');b.flood(x,y,z,scale=sc)
   if i<2:pairlines(b,x,y,z,2)
 f.bar(86,12,310,scale=sc,ticks=[-6,-4,-2,0,2,4,6],title=r'Transverse velocity fluctuation or residual (m s$^{-1}$)')
 save('piv')
def vortex():
 f,p=panels('vortex')
 x=y=np.linspace(0,2*np.pi,65);w=189
 ticks={0:'0',np.pi/2:r'\pi/2',np.pi:r'\pi',1.5*np.pi:r'3\pi/2',2*np.pi:r'2\pi'}
 sc=Scale(-22,22,'diverging','curl')
 for k,title in enumerate(['Input field',r'$r=6$',r'$r=260$',r'$r=328$']):
  i,j=divmod(k,2)
  z=np.pad(p['omega'][k],((0,1),(0,1)),mode='wrap')
  b=Box(f,'k%d'%k,42+(27+w)*j,69+(1-i)*(w+23),w,w,[0,2*np.pi],[0,2*np.pi],ticks,ticks,xlabel='$x$' if i else '',ylabel='$y$' if not j else '',off=27,title=title,tag='abcd'[k],xl=bool(i),yl=not j)
  b.titles=('x','y');b.flood(x,y,z,scale=sc)
 f.bar(86,12,310,scale=sc,ticks=range(-20,21,5),title=r'Vorticity, $\omega$')
 save('vortex')
def wake():
 f,p=panels('wake');x,y=p['x'],p['y'];w=184;h=w*np.ptp(y)/np.ptp(x)
 for i,(key,titles,lim,lab) in enumerate([('V',['Reprojection error','Contribution of modes 1 and 2'],6,r'Transverse mode error $(\times 10^{-6})$'),('P',['Pressure response error','Contribution of nonorthogonality'],2,r'Pressure response error $(\times 10^{-6})$')]):
  sc=Scale(-lim,lim,'diverging','cf'+key)
  for j,title in enumerate(titles):
   z=p[key][j];b=Box(f,'c%dr%d'%(j,i),45+(33+w)*j,68+(1-i)*(h+86),w,h,[x[0],x[-1]],[y[0],y[-1]],[1,2,3,4],[-2,-1,0,1,2],xlabel='$x/D$',ylabel='$y/D$' if not j else '',off=19,title=title,tag='abcd'[i*2+j],yl=(not j))
   b.titles=('x/D','y/D');b.flood(x,y,z,scale=sc)
   pairlines(b,x,y,z,2 if not i else 0.6)
  f.bar(87,10+(1-i)*(h+86),308,scale=sc,ticks=range(-lim,lim+1,2 if not i else 1),title=lab)
 save('wake')
from layouts import Grid
def spectrum():
 f=Figure('spectrum',width_mm=166,line_width=.75);p=np.load(root/'plate_data/wake.npz')
 g=Grid(f,1,1,legend=1,aspect=2.98,tags=False,left=48,right=13)
 b=g.box(0,0,[1,200],[1e-16,2e-3],[1,25,50,75,100,125,150,175,200],{10.**i:'10^{'+str(i)+'}'for i in range(-16,-2,2)},log='y',xlabel='Mode index, $j$',ylabel=r'Reprojection error, $\epsilon_j$',off=34)
 t=np.arange(1,201)
 b.xy([114,114],[1e-16,2e-3],'fog',':',lw=.6,name='Selected mode')
 for z,col,ls,lab in [(p['Y'][0],'red','-','Forced R'),(p['Y'][1],'blue','--','OA-iSVD'),(p['Y'][2],'teal','-.','Fixed H')]:
  b.xy(t,z,col,ls,lw=.75,name=lab)
 b.mark([114],[p['Y'][0,113]],'red','o',name='Mode 114',sz=4)
 g.legend([('Forced R','red','-',None),('OA-iSVD','blue','--',None),('Fixed H','teal','-.',None),('$j=114$','red','','o')],placement='bottom')
 save('spectrum')
def ranks():
 f=Figure('ranks',width_mm=166,line_width=.75);p=np.load(root/'plate_data/vortex.npz')
 g=Grid(f,1,1,legend=1,aspect=3.15,tags=False,left=43,right=12)
 b=g.box(0,0,[0,512],[0,1.03],{0:'0',64:'64',128:'128',192:'192',260:'260',328:'328',384:'384',448:'448',512:'512'},[0,.2,.4,.6,.8,1],xlabel='Retained velocity modes, $r$',ylabel='Cumulative fraction',off=28)
 t=np.arange(513)
 b.xy([0,512],[.9,.9],'ink',':',lw=.75,name='90 percent')
 for z,r,col,ls,lab in [(p['vel'],260,'blue','-','Velocity'),(p['ens'],328,'red','--','Vorticity')]:
  b.xy([r,r],[0,z[r-1]],'fog',':',lw=.6,name='Selected rank')
  b.xy(t,np.r_[0,z],col,ls,lw=.75,name=lab)
  b.mark([r],[z[r-1]],col,'o',name=lab+' threshold',sz=4)
 g.legend([('Kinetic energy','blue','-',None),('Enstrophy','red','--',None),(r'$90\%$ target','ink',':',None)],placement='auto')
 save('ranks')
def projection():
 import csv
 tab=list(csv.DictReader(open(root/'projector.csv')))
 f=Figure('projection',width_mm=166,line_width=.75)
 g=Grid(f,1,2,legend=1,aspect=1.67,sharey=True,left=39,hgap=20,right=12)
 for j,(field,lab) in enumerate([('P','Measured cylinder wake'),('V','Translating vortices')]):
  b=g.box(0,j,[320,516],[.0,1.07],[324,360,400,440,480,512],[0,.2,.4,.6,.8,1],title=lab,xlabel=r'Snapshots, $n$',ylabel='Operator error ratio',off=24)
  b.xy([320,516],[1,1],'ink',':',lw=.75,name='Equal errors')
  for code,col,ls in [('all','blue','-'),('six','red','--')]:
   sel=lambda k:np.array([(int(r['n']),float(r['op']))for r in tab if r['field']==field and r['cutoff']==code and r['k']==k])
   u,v=sel('R'),sel('N')
   b.xy(u[:,0],v[:,1]/u[:,1],col,ls,name=code,lw=.75)
 g.legend([('All modes','blue','-',None),('Six modes','red','--',None),('Equal errors','ink',':',None)],placement='bottom')
 save('projection')
for m in (sys.argv[1:] or ['piv','vortex','wake','spectrum','ranks','projection']):globals()[m]()
