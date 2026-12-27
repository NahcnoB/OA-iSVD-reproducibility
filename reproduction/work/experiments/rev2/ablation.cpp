#include "perf_scope.hpp"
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
struct Schedule{
 int B=8,len[8],q[8];
 void read(string id,int L){
  guard((id=="P1"||id=="V1")&&L==480,"schedule 1");
  for(int i=0;i<8;i++){len[i]=60;q[i]="12432314"[i]-48;}
 }
};
int main(int argc,char**argv)try{
 guard(argc==4,"trial case key audit");perf_scope::prefer();
 nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 string name=argv[1],id=name.substr(0,1),key=argv[2];int audit=stoi(argv[3]),seed=1226;
 int L=id=="C"?168:480,N=id=="C"?5700:id=="V"?8192:4260;
 Schedule s;s.read(name,L);
 cfg.sparse=stoi(key);
 Data d(N,32,L,seed,"inputs/"+id+".bin");
 auto hp=id=="C"&&audit==1?read_hp():vector<Vec>(m+L+1);
 Machine a("plain");
 vector<Row>rows(L);int last=0,idx=0;double reserve_us=0;

 const auto perf_start=perf_scope::sample();const double cpu0=cpu(),w0=now();double mark=w0;
 for(int b=0;b<s.B;b++){
  int runq=s.q[b];
  for(int local=1;local<=s.len[b];local++){
   int j=++idx,n=32+j;Row&z=rows[j-1];
   {
    Stats st;Extra et;State expanded;
    a.step(d.initial,d,j,seed,runq,st,et);
    z.j=j;z.n=n;z.emit=(local%s.q[b]==0);z.route=int(a.r);z.repair=a.repairs;z.lock=a.lock;
    z.rank=b+1;z.decision=runq;z.kappa=st.kappa;z.prior=a.overhead;
    if(z.emit){
     if(a.r!=Route::direct)expanded=a.stack.expand();
     const State&y=a.r==Route::direct?a.fixed:expanded;
     guard(y.s.size()==n&&y.U.size()==size_t(n)*N&&y.V.size()==n*n,"shape");
     z.fp=fingerprint(y);
     if(audit==1){auto ref=load_ref(d,n,id);verify(y,d,ref,hp[n],z);}
    }
   } // Output storage and work arrays released before marking the step.
   double stop=now();z.wall=stop-mark;mark=stop;
   if(audit==2&&j>=80)break;
  }
  if(audit==2&&idx>=80)break;
 }
 const double wall=mark-w0,cc=cpu()-cpu0;bool pcore=perf_scope::accept(perf_start);
 if(!pcore&&audit==0)return 76;
 cout<<setprecision(17)<<"case,key,j,n,block,q,emit,path,repair,locked,kappa,planned_period,transition,step,wall,cpu,reserve_us,probe,x,u,v,s,top,gap,pcore\n";
 for(int i=0;i<idx;i++){
  auto&z=rows[i];
  cout<<name<<','<<key<<','<<z.j<<','<<z.n<<','<<z.rank<<','<<s.q[z.rank-1]<<','<<z.emit<<','<<"DHR"[z.route]<<','<<z.repair<<','<<z.lock<<','<<z.kappa<<','<<z.decision<<','<<z.prior<<','<<z.wall<<','<<wall<<','<<cc<<','<<reserve_us<<','<<z.fp<<','<<z.rx<<','<<z.ru<<','<<z.rv<<','<<z.rs<<','<<z.rt<<','<<z.gap<<','<<pcore<<'\n';
 }
 return 0;
}catch(const exception&e){cerr<<"study stopped "<<e.what()<<endl;return 1;}
