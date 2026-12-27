"""Replay the schedule B transition using prepared input.bin. See the archive README."""
from pathlib import Path
import os, hashlib,csv,subprocess,sys,tempfile,json
import numpy as np
root=Path(__file__).resolve().parent.parent.resolve()
study=root/'rev7/study'
raw=Path(sys.argv[1] if len(sys.argv)>1 else study/'input.bin').resolve()
assert hashlib.sha256(raw.read_bytes()).hexdigest()==(study/'input.sha').read_text().splitlines()[1].split()[0]
source=(study/'main.cpp').read_text().split('int main(){')[0]+r'''
int main(){
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 Data d(4048,32,288,1226,"input.bin"); Machine a("plain");int Q[4]={4,2,6,3};int crosses=0;
 for(int j=1;j<=288;j++){
  int q=Q[(j-1)/72],n=32+j;
  if(a.r==Route::dual && a.decide(a.spectrum(),q)==Route::left){
   if(n!=177||++crosses!=1)throw runtime_error("unexpected switch");
   auto h=a.stack;auto v=h.nodes.front().H; h.compress_right(); auto w=h.expand().V;
   ofstream f("transition.bin",ios::binary);
   for(Vec *x:{&h.s,&h.nodes.front().C,&v,&h.R,&w})f.write((char*)x->data(),x->size()*8);
  }
  Stats st;Extra et;a.step(d.initial,d,j,1226,q,st,et);
  uint64_t fp=0;
  if(j%q==0) fp=a.r==Route::direct?probe(a.fixed):probe(a.stack.expand());
  cout<<n<<','<<q<<','<<"DHR"[int(a.r)]<<','<<fp<<endl;
 }
 if(crosses!=1)return 1;
}
'''
with tempfile.TemporaryDirectory() as tmp:
 t=Path(tmp);(t/'input.bin').symlink_to(raw)
 (t/'main.cpp').write_text(source)
 subprocess.run(['bash',study/'build.sh',root/'cross'],cwd=t,check=True)
 z=subprocess.check_output(['./trial'],cwd=t,text=True).splitlines()
 obs=[','.join(a[k]for k in ('n','q','route','probe')) for a in csv.DictReader((study/'audit.csv').open()) if a['case']=='B' and a['method']=='O']
 assert z==obs
 raw=np.fromfile(t/'transition.bin',dtype='<f8')
n=176
assert len(raw)==n+4*n*n
s=raw[:n]
C,V,Z,W=[u.reshape((n,n),order='F') for u in np.split(raw[n:],4)]
# Shared exact dyadic scale and unbounded integer products. Divide only after cancellation.
e=max(float(x).as_integer_ratio()[1].bit_length()-1 for x in raw)
f=1<<e
def ints(a):return np.frompyfunc(lambda x:int(np.ldexp(x,e)),1,1)(a)
S,c,v,z,w=map(ints,[s,C,V,Z,W])
I=np.eye(n,dtype=int).astype(object)
g=c.T@c
def div(a,b):return np.array(a/b,dtype=np.float64)
DC=div(g-f*f*I,f*f)
DV=div(v.T@v-f*f*I,f*f)
DW=div(w.T@w-f*f*I,f*f)
N=z.T@c
DS=div(N.T@N-(S*S)*(f*f)*I,(S[:,None]*S[None,:])*(f*f))
JZ=div(N*(f*f)-(v*S)@g,S*(f**3))
H=s[:,None]*DC/s[None,:];P=H+H.T
norm=lambda x:float(np.linalg.norm(x))
d,alpha,vv,jz=map(norm,[DS,H,DV,JZ])
r=alpha**2+(2*alpha+alpha**2)*vv+2*np.sqrt(1+vv)*(1+alpha)*jz+jz**2
pi=norm(DV+P)
out=dict(switch_after=n,append=177,q=6,probed=90,steps=288,kappa=s[0]/s[-1],dyadic_exponent=e,dV=vv,dSin=d,dW_hypothetical=norm(DW),pi=pi,jZ=jz,abs_diff=abs(pi-d),radius=r,radius_div_dSin=r/d,pi_error_percent=100*abs(pi/d-1),no_weights_percent=100*abs(norm(DV+2*DC)/d-1),no_alignment_percent=100*abs(np.hypot(vv,norm(P))/d-1),weight_term_alone_percent=100*abs(norm(P)/d-1),cosine=(DV*P).sum()/(vv*norm(P)))
assert abs(pi-d)<=r
print(json.dumps(out,indent=2))
