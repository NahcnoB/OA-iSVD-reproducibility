#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <iomanip>
#include <cstring>
using namespace choose;
constexpr int N=4260,N0=32,endN=512,L=endN-N0,seed=1226;
constexpr int periods[8]={1,2,4,3,2,3,1,4};
void ensure(bool x,const char* s){if(!x)throw runtime_error(s);}
uint64_t fingerprint(const State& x){
 uint64_t h=0xcbf29ce484222325ULL;
 for(const auto *a:{&x.s,&x.U,&x.V})for(int i=0;i<=16;i++){
  uint64_t k;memcpy(&k,a->data()+i*(a->size()-1)/16,8);h=(h^k)*1099511628211ULL;
 }
 return h;
}
struct Basis{
 Vec B,Z;
 void start(const State& initial){
  B.reserve(size_t(N)*endN);B.assign(initial.U.begin(),initial.U.end());
  Z.resize(endN*endN);
  for(int j=0;j<N0;j++)for(int i=0;i<N0;i++)Z[i+j*endN]=initial.s[i]*initial.V[j+i*N0];
 }
 void append(const double *w,int n){
  const int k=n-1;Vec a(k),h(k),r(w,w+N);
  for(auto *v:{&a,&h}){
   cblas_dgemv(CblasColMajor,CblasTrans,N,k,1.,B.data(),N,r.data(),1,0.,v->data(),1);
   cblas_dgemv(CblasColMajor,CblasNoTrans,N,k,-1.,B.data(),N,v->data(),1,1.,r.data(),1);
  }
  axpy(1.,h,a);const double rho=norm(r);
  ensure(rho>0.&&isfinite(rho),"dependent in QR");
  for(auto &v:r)v/=rho;
  B.insert(B.end(),r.begin(),r.end());
  copy_n(a.data(),k,Z.data()+k*endN);Z[k+k*endN]=rho;
 }
 State expand(int n,bool only=false)const{
  Vec z(n*n),c(only?1:n*n),vt(only?1:n*n),work(1);vector<int>iw(8*n);
  for(int j=0;j<n;j++)copy_n(Z.data()+j*endN,n,z.data()+j*n);
  State out;out.s.resize(n);
  char job=only?'N':'S';int info=0,len=-1;
  auto run=[&](){
   dgesdd_(&job,&n,&n,z.data(),&n,out.s.data(),c.data(),&n,vt.data(),&n,work.data(),&len,iw.data(),&info);
   ensure(info==0,"DGESDD failure");
  };
  run();len=int(work[0]);work.resize(len);run();
  if(only)return out;
  out.V.resize(n*n);
  for(int j=0;j<n;j++)for(int i=0;i<n;i++)out.V[i+j*n]=vt[j+i*n];
  out.U.resize(size_t(N)*n);gemm(N,n,n,B.data(),N,c.data(),n,out.U.data(),N);
  return out;
 }
};
struct Row{int q=0;char path='?';bool emit=false;uint64_t fp=0;double step=0;Error e;};
int main(int argc,char**argv)try{
 ensure(argc==3,"usage: bench plain|qr audit|warm|time");string key=argv[1],mode=argv[2];
 bool all=key=="monitor",qr=key=="qr"||all,audit=mode=="audit",warm=mode=="warm";
 ensure((qr||key=="plain")&&(audit||warm||mode=="time"),"bad arguments");
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 Data d(N,N0,L,seed,"../../cross/inputs/P.bin");
 vector<Row>obs(warm?80:L);Machine plain("plain");Basis b;
 const auto first=perf_scope::sample();const double c0=cpu(),t0=now();double last=t0;
 for(int j=1;j<=int(obs.size());j++){
  int n=N0+j,block=(j-1)/60,q=atoi(getenv("PERIOD"));auto &x=obs[j-1];
  {
   State temp;Stats st;Extra et;
   if(qr){
    if(j==1)b.start(d.initial);
    b.append(d.x.data()+size_t(n-1)*N,n);
   }else plain.step(d.initial,d,j,seed,q,st,et);
   x.emit=(((j-1)%60+1)%q==0);x.path=qr?'Q':"DHR"[int(plain.r)];x.q=q;
   if(!x.emit&&(all||!qr)){
    if(all)temp=b.expand(n,true);
    auto &sv=all?temp.s:plain.spectrum();
    ensure(sv.size()==n&&sv.back()>0,"spectrum");
    memcpy(&x.fp,sv.data()+n-1,8);
    if(audit){
     ifstream f("../../cross/refs/P/"+to_string(n)+".bin",ios::binary);
     Vec v(n);ensure(bool(f.read((char*)v.data(),8*n)),"missing spectrum");
     x.e.es=0;
     for(int j=0;j<n;j++){ensure(isfinite(sv[j]),"bad singular value");x.e.es=max(x.e.es,abs(sv[j]/v[j]-1.0));}
    }
   }
   if(x.emit){
    if(qr)temp=b.expand(n);
    else if(plain.r!=Route::direct)temp=plain.stack.expand();
    const State&y=(!qr&&plain.r==Route::direct)?plain.fixed:temp;
    ensure(y.U.size()==size_t(N)*n&&y.V.size()==size_t(n)*n&&y.s.size()==size_t(n)&&y.s.back()>0&&isfinite(y.s[0]),"shape or spectrum");
    x.fp=fingerprint(y);
    if(audit){
     for(auto *v:{&y.U,&y.s,&y.V})for(auto z:*v)ensure(isfinite(z),"nonfinite");
     pair<Vec,Vec> ref{Vec(n),Vec(6*N)};
     ifstream f("../../cross/refs/P/"+to_string(n)+".bin",ios::binary);
     for(auto *v:{&ref.first,&ref.second})ensure(bool(f.read((char*)v->data(),8*v->size())),"missing reference");
     ensure(f.peek()==EOF,"reference size");x.e=check(d,y,&ref);
    }
   }
  }
  double stop=now();x.step=stop-last;last=stop;
 }
 double wall=last-t0,cc=cpu()-c0;bool pc=perf_scope::accept(first);
 cout<<setprecision(17)<<"key,j,n,q,emit,path,probe,x,u,v,s,top,step,wall,cpu,pcore\n";
 int j=0;
 for(auto&r:obs){
  ++j;auto&e=r.e;
  cout<<key<<','<<j<<','<<N0+j<<','<<r.q<<','<<r.emit<<','<<r.path<<','<<r.fp<<','<<e.ex<<','<<e.eu<<','<<e.ev<<','<<e.es<<','<<e.et<<','<<r.step<<','<<wall<<','<<cc<<','<<pc<<'\n';
 }
 return !pc&&!audit?76:0;
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}
