#include <Accelerate/Accelerate.h>
#include <vector>
#include <cmath>
#include <algorithm>
using Vec=std::vector<double>;
extern "C" int run_svd(double*a,int N,int n,double*U,double*s,double*vt,int which){
 if(BLASSetThreading(BLAS_THREADING_SINGLE_THREADED)!=0||BLASGetThreading()!=BLAS_THREADING_SINGLE_THREADED)return -999;
 Vec w(1); std::vector<int> iw(8*n); int info=0,l=-1;
 char job='S';
 for(int it=0;it<2;++it){
  if(which==0)dgesdd_(&job,&N,&n,a,&N,s,U,&N,vt,&n,w.data(),&l,iw.data(),&info);
  else dgesvd_(&job,&job,&N,&n,a,&N,s,U,&N,vt,&n,w.data(),&l,&info);
  if(info)return info;
  if(!it){l=int(w[0]);w.resize(l);}
 }
 return 0;
}
extern "C" int run_qr(double*a,int N,int n,double*r){
 Vec tau(n),w(1);int info=0,l=-1;
 for(int it=0;it<2;++it){
  dgeqrf_(&N,&n,a,&N,tau.data(),w.data(),&l,&info);
  if(info)return info;
  if(!it){l=int(w[0]);w.resize(l);}
 }
 for(int j=0;j<n;j++)for(int i=0;i<=j;i++)r[i+j*n]=a[i+j*N];
 l=-1;
 for(int it=0;it<2;++it){
  dorgqr_(&N,&n,&n,a,&N,tau.data(),w.data(),&l,&info);
  if(info)return info;
  if(!it){l=int(w[0]);w.resize(l);}
 }
 return 0;
}
extern "C" int cgs2(double*q,int m,int n,double*r){
 Vec co(n);for(int j=0;j<n;j++){
  double*b=q+j*m;
  for(int it=0;it<2&&j>0;it++){
   cblas_dgemv(CblasColMajor,CblasTrans,m,j,1.,q,m,b,1,0.,co.data(),1);
   cblas_dgemv(CblasColMajor,CblasNoTrans,m,j,-1.,q,m,co.data(),1,1.,b,1);
   for(int i=0;i<j;i++)r[i+j*n]+=co[i];
  }
  double v=cblas_dnrm2(m,b,1); if(!std::isfinite(v)||v<=0)return 2;r[j+j*n]=v;
  cblas_dscal(m,1./v,b,1);
 }
 return 0;
}
