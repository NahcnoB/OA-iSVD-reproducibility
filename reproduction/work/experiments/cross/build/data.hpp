#ifdef WITH_GPU
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <MetalPerformanceShaders/MetalPerformanceShaders.h>
#endif
#include <Accelerate/Accelerate.h>
#include <omp.h>
#include <cstdio>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <chrono>
#include <random>
#include <stdexcept>
#include <map>
#include <ctime>
#include <fstream>
#include <iostream>
#include "roots.hpp"
#include "lasd.hpp"
using namespace std;
using Vec=vector<double>;
int nt=1;
void blas(bool mt){
 if(nt==1)mt=false;
 auto mode=mt?BLAS_THREADING_MULTI_THREADED:BLAS_THREADING_SINGLE_THREADED;
 if(BLASSetThreading(mode)!=0||BLASGetThreading()!=mode)abort();
}
void singleblas(){blas(false);}
inline void gemm(int a,int b,int k,const double*A,int la,const double*B,int lb,double*C,int lc,bool trB=false,double beta=0.){
 cblas_dgemm(CblasColMajor,CblasNoTrans,trB?CblasTrans:CblasNoTrans,a,b,k,1.,A,la,B,lb,beta,C,lc);
}
#include "structured.hpp"
double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
double cpu(){struct timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1.e-9*t.tv_nsec;}
struct State {Vec U,s,V;};
double norm(const Vec&v){return cblas_dnrm2(v.size(),v.data(),1);}
void axpy(double a,const Vec&x,Vec&y){cblas_daxpy(x.size(),a,x.data(),1,y.data(),1);}
void svd(Vec& a,int n,Vec& u,Vec& s,Vec& vt){
  char job='A';int info,len=-1;Vec w(1);vector<int> iw(8*n);
  u.resize(n*n);vt.resize(n*n);s.resize(n);
  auto run=[&](){dgesdd_(&job,&n,&n,a.data(),&n,s.data(),u.data(),&n,vt.data(),&n,w.data(),&len,iw.data(),&info);if(info)throw runtime_error("dgesdd failed");};
  run();len=int(w[0]);w.resize(len);run();
}
void qrsvd(Vec&a,int n,Vec&u,Vec&s,Vec&vt){
 char job='A';int info=0,len=-1;Vec w(1);
 u.resize(n*n);vt.resize(n*n);s.resize(n);
 auto run=[&](){dgesvd_(&job,&job,&n,&n,a.data(),&n,s.data(),u.data(),&n,vt.data(),&n,w.data(),&len,&info);if(info)throw runtime_error("dgesvd failed");};
 run();len=int(w[0]);w.resize(len);run();
}
State batch(const Vec& X,int N,int n){
 Vec a(X.begin(),X.begin()+size_t(N)*n),vt(n*n),wrk(1);
 vector<int>iw(8*n);
 State out;out.U.resize(size_t(N)*n);out.s.resize(n);out.V.resize(n*n);
 int info,l=-1;char job='S';
 auto calc=[&](){dgesdd_(&job,&N,&n,a.data(),&N,out.s.data(),out.U.data(),&N,vt.data(),&n,wrk.data(),&l,iw.data(),&info);
  if(info)throw runtime_error("batch SVD");};
 calc();l=int(wrk[0]);wrk.resize(l);calc();
 for(int j=0;j<n;j++)for(int i=0;i<n;i++)out.V[i+n*j]=vt[j+n*i];
 return out;
}
struct Data{
 int N,m,M,seed;string kind;
 State initial;Vec basis,alpha,rhos,x;
 Data(int N,int m,int steps,int seed,string kind):N(N),m(m),M(m+steps),seed(seed),kind(kind){
  if(M>N||m<7)throw invalid_argument("dimensions");
  blas(true);
  auto& a=initial;
  if(kind=="flow"||kind=="wake"||kind=="real"||kind.find(".bin")!=string::npos){
   const string path=kind=="flow"?"flow/flow.bin":kind=="wake"?"flow/flow_long.bin":kind;
   ifstream f(path,ios::binary);x.resize(size_t(N)*M);
   if(!f.read((char*)x.data(),x.size()*sizeof(double)))throw runtime_error("missing flow");
   a=batch(x,N,m);return;
  }
  throw invalid_argument("Use the binary snapshot streams");
 }
 pair<Vec,Vec> ref(int n)const{
  blas(true); auto r=batch(x,N,n);r.U.resize(N*6);
  return {std::move(r.s),std::move(r.U)};
 }
};
double orth(const Vec& M,int N,int n){
 Vec a(n*n);cblas_dsyrk(CblasColMajor,CblasUpper,CblasTrans,n,N,1.,M.data(),N,0.,a.data(),n);
 double t=0;for(int j=0;j<n;j++){for(int i=0;i<j;i++)t+=2*a[i+j*n]*a[i+j*n];t+=pow(a[j+j*n]-1.,2);}
 return sqrt(t);
}
struct Error{double eu=NAN,ev=NAN,ex=NAN,es=NAN,et=NAN,eabs=NAN,gap=NAN;};
Error check(const Data&data,const State& a,const pair<Vec,Vec>*ref){
 blas(true);Error e;int N=data.N,n=a.s.size();bool full=static_cast<int>(a.U.size())==N*n;
 e.ev=orth(a.V,n,n);
 if(full){
  e.eu=orth(a.U,N,n);
  Vec us=a.U;for(int j=0;j<n;j++)cblas_dscal(N,a.s[j],us.data()+j*N,1);
  Vec r(N*n);gemm(N,n,n,us.data(),N,a.V.data(),n,r.data(),N,true);
  cblas_daxpy(N*n,-1.,data.x.data(),1,r.data(),1);
  e.ex=norm(r)/cblas_dnrm2(N*n,data.x.data(),1);
 }
 if(ref){
  e.es=0.;for(int i=0;i<n;i++)e.es=max(e.es,abs(a.s[i]/ref->first[i]-1.));
  e.eabs=0.;for(int i=0;i<n;i++)e.eabs=max(e.eabs,abs(a.s[i]-ref->first[i])/ref->first[0]);
  e.gap=(ref->first[5]-ref->first[6])/ref->first[5];
  Vec u(a.U.begin(),a.U.begin()+N*6),ov(36),res(N*6);
  for(int j=0;j<6;j++){
   double *v=&u[N*j];for(int i=0;i<j;i++)cblas_daxpy(N,-cblas_ddot(N,v,1,u.data()+i*N,1),u.data()+i*N,1,v,1);
   cblas_dscal(N,1./cblas_dnrm2(N,v,1),v,1);
  }
  cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,6,6,N,1.,ref->second.data(),N,u.data(),N,0.,ov.data(),6);
  gemm(N,6,6,ref->second.data(),N,ov.data(),6,res.data(),N);axpy(-1.,u,res);
  e.et=norm(res)/sqrt(6.);
 }
 return e;
}
