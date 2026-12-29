"""Call with the supplied engine and pdflatex available. Publication width 166 mm."""
from pathlib import Path
import os,sys
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0,str(Path('engine').resolve()))
import numpy as np
from koo_tec import Figure,render
from layouts import Grid
d=np.genfromtxt('all_ranks.csv',names=True,delimiter=','); a=np.genfromtxt('extra.csv',names=True,delimiter=',')
x=d['rank']
assert np.array_equal(x,np.arange(1,201)) and np.array_equal(x,a['rank'])
assert (d['oa']<d['batch']).sum()==190 and (d['oa']<a['CGS2_DGESDD']).sum()==93
assert all(np.argmax(d[k])==127 for k in ('batch','oa','H'))
def errors():
 f=Figure('Response',width_mm=166,line_width=.75)
 grid=Grid(f,1,2,aspect=1.24,left=41,right=10,hgap=46,legend=1)
 xt=r'Retained velocity modes, $r$'
 box1=grid.box(0,0,[0,203],[1e-15,2e-8],[0,40,80,120,160,200],{10.**j:'10^{%s}'%j for j in range(-15,-7)},xlabel=xt,ylabel=r'Relative map error, $e_r$',log='y',off=34,name='all',title='Full rank sweep')
 box2=grid.box(0,1,[119.5,136.5],[0,9],[120,124,128,132,136],[0,2,4,6,8],xlabel=xt,ylabel=r'Relative map error, $10^9e_r$',off=21,name='pair',title='Truncation near modes 128 and 129')
 box1.titles=('Retained velocity modes','Relative spectral error')
 box2.titles=('Retained velocity modes','Relative spectral error x 1e9')
 keys=[('oa','OA-iSVD','blue','-','o'),('batch','Batch DGESDD','red','--','s'),('H','Fixed H','teal','-.','d')]
 for k,l,c,sty,m in keys:
  u=d[k]
  assert (u>0).all() and max(u)<2e-8
  box1.xy(x,u,c,sty,name=l)
  mask=np.isin(x,[2,9,20,40,64,88,109,128,149,173,199])
  box1.mark(x[mask],u[mask],c,m,name=l+' markers',sz=3.2)
  mask=(x>=120)&(x<=136)
  box2.xy(x[mask],u[mask]*1e9,c,sty,mark=m,name=l,sz=3.6)
 grid.legend([(l,c,sty,m) for k,l,c,sty,m in keys])
 render(backend='matplotlib')
def ratios():
 j=np.genfromtxt('jacobi.csv',delimiter=',',names=True)
 assert np.array_equal(j['OA'],d['oa']) and np.array_equal(j['DGESDD'],d['batch'])
 assert (j['OA']<j['DGEJSV']).sum()==27

 f=Figure('Comparison',width_mm=166,line_width=.75)
 grid=Grid(f,1,1,aspect=2.80,left=36,right=12,legend=1,tags=False)
 b=grid.box(0,0,[0,202],[.05,20],[0,20,40,60,80,100,120,140,160,180,200],{.05:'0.05',.1:'0.1',.2:'0.2',.5:'0.5',1:'1',2:'2',5:'5',10:'10',20:'20'},xlabel=r'Retained velocity modes, $r$',ylabel=r'$e_{r,\mathrm{batch}}/e_{r,\mathrm{OA}}$',log='y',off=26,name='ratios')
 b.titles=('Retained velocity modes','Error ratio to OA')
 b.xy([0,202],[1,1],'ink','-',lw=.45,name='Parity')
 for v,l,c,sty,m in [(d['batch'],'Batch DGESDD','red','--','s'),(a['CGS2_DGESDD'],'CGS2 + DGESDD','blue','-','o'),(j['DGEJSV'],'DGEJSV','teal','-.','d')]:
  y=v/d['oa'];assert min(y)>.05 and max(y)<20
  b.xy(x,y,c,sty,name=l)
  mask=np.isin(x,[2,9,20,40,64,88,109,128,149,173,199])
  b.mark(x[mask],y[mask],c,m,name=l+' markers',sz=3.5)
 grid.legend([('Batch DGESDD','red','--','s'),('CGS2 + DGESDD','blue','-','o'),('DGEJSV','teal','-.','d')],placement='bottom')
 render(backend='matplotlib')
if __name__=='__main__':
 if 'Response' in sys.argv:errors()
 else:ratios()
