#include "../perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"

#include <sstream>
#include <iomanip>
#include <cstdint>
#include <cstring>
using namespace choose;
static void guard(bool ok,const char*msg){if(!ok)throw runtime_error(msg);}
const int m=32;
Ref load_ref(const Data&d,int n,string id){
 string path="refs/"+id+"/"+to_string(n)+".bin";
 ifstream f(path,ios::binary);
 if(f){
  Ref r{Vec(n),Vec(6*d.N)};
  for(auto v:{&r.first,&r.second})guard(bool(f.read((char*)v->data(),8*v->size())),"short reference");
  guard(f.peek()==EOF,"long reference");return r;
 }
 auto r=d.ref(n);
 ofstream out(path+".part",ios::binary);
 for(auto v:{&r.first,&r.second}) out.write((char*)v->data(),v->size()*8);
 out.close(); guard(bool(out)&&!rename((path+".part").c_str(),path.c_str()),"reference write");
 return r;
}
vector<Vec> read_hp(){
 ifstream f("reference/sigma.csv");string s;getline(f,s);vector<Vec>v(201);
 for(int n=32;n<=200;n++)for(int i=1;i<=n;i++){
  int a,b;double x;char c,e;guard(bool(f>>a>>c>>b>>e>>x)&&a==n&&b==i&&x>0&&c==','&&e==',',"hp");
  v[n].push_back(x);
 }
 return v;
}
struct Row{
 int j,n,emit,route,repair,cert,reject,lock,retry,dense,decision,deny,rank;
 double gap=0.,updCPU,outCPU,wall,prior,upper,kappa,gain,width,rx=NAN,ru=NAN,rv=NAN,rs=NAN,rt=NAN,r6=NAN,energy=NAN,coef=NAN,ab=NAN,vmax=NAN,both=NAN;
 uint64_t fp=0;
};
static uint64_t fingerprint(const State&x){
 // Sparse deterministic output probe. No inputs to numerical decisions.
 uint64_t h=0xcbf29ce484222325ULL;
 for(const auto* a:{&x.s,&x.U,&x.V}){
  for(int j=0;j<=16;j++){
   uint64_t k;memcpy(&k,a->data()+j*(a->size()-1)/16,8);
   h=(h^k)*1099511628211ULL;
  }
 }
 return h;
}
static void verify(const State&y,const Data&d,const Ref&r,const Vec&hp,Row &x){
 int N=d.N,n=x.n;auto e=check(d,y,&r);x.gap=e.gap;x.rx=e.ex;x.ru=e.eu;x.rv=e.ev;x.rs=e.es;x.ab=e.eabs;x.rt=e.et;
 if(!hp.empty()){
  x.rs=0.;x.ab=0.;
  for(int i=0;i<n;i++){
   x.rs=max(x.rs,abs(y.s[i]-hp[i])/hp[i]);x.ab=max(x.ab,abs(y.s[i]-hp[i])/hp[0]);
  }
 }
 // At each request, physical-space latest column from all modes as well as 6-mode reconstruction.
 double z=0,tot=0;for(int i=0;i<n;i++){tot+=y.s[i]*y.s[i];if(i<6)z+=y.s[i]*y.s[i];}
 x.energy=z/tot;
 Vec u(N),w(N),b(n),c(6);
 auto col=d.x.data()+size_t(n-1)*N;
 for(int i=0;i<n;i++)b[i]=y.s[i]*y.V[n-1+n*i];
 auto mv=[&](const double*A,bool t,int k,const double*b,double*y){cblas_dgemv(CblasColMajor,t?CblasTrans:CblasNoTrans,N,k,1.,A,N,b,1,0.,y,1);};
 mv(r.second.data(),true,6,col,c.data());mv(r.second.data(),false,6,c.data(),w.data());
 mv(y.U.data(),false,6,b.data(),u.data());axpy(-1.,w,u);
 double v=cblas_dnrm2(N,col,1);x.r6=norm(u)/v;
 mv(y.U.data(),false,n,b.data(),u.data());cblas_daxpy(N,-1.,col,1,u.data(),1);x.coef=norm(u)/v;
 // Worst normalized triplet residual bounded via orthogonality and reconstruction defects.
 x.vmax=x.rx/(1.-x.rx)*sqrt(tot)*sqrt((1+x.ru)*(1+x.rv))/y.s.front();
 x.both=max(x.vmax*sqrt(1+x.rv)+sqrt(1+x.ru)*x.rv,x.vmax*sqrt(1+x.ru)+sqrt(1+x.rv)*x.ru);
}
