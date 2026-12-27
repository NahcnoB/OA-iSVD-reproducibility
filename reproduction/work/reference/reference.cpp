// Independent offline reference only. Every dot product uses the exact
// binary64 input represented by scaled integers. No normal equations in
// binary64, snapshot subtraction, or reuse of the online secular solver.
#include <Accelerate/Accelerate.h>
#include <gmp.h>
#include <mpfr.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
using std::vector;
constexpr int N=5700,M=200;
using V=vector<double>;
struct DD {
 double h,l;
 DD(double a=0.,double b=0.):h(a),l(b){}
};
inline DD two(double a,double b){
 double s=a+b,p=s-a;
 return {s,(a-(s-p))+(b-p)};
}
inline DD operator+(DD a, DD b){
 DD x=two(a.h,b.h);return two(x.h,x.l+(a.l+b.l));
}
inline DD operator-(DD a){return {-a.h,-a.l};}
inline DD operator-(DD a,DD b){return a+(-b);}
inline DD operator*(DD a,DD b){
 double p=a.h*b.h;
 return two(p,std::fma(a.h,b.h,-p)+(a.h*b.l+a.l*b.h));
}
inline DD operator/(DD a,DD b){
 double q=a.h/b.h;DD r=a-b*q;
 return two(q,r.h/b.h);
}
inline DD root(DD a){
 if(!(a.h>0.))throw std::runtime_error("nonpositive norm");
 double h=std::sqrt(a.h);DD r=a-DD(h)*DD(h);
 return two(h,r.h*.5/h);
}
using W=vector<DD>;
W exactGram(const V &x){
 int exponent=0;
 for(double v:x)if(v)exponent=std::min(exponent,std::ilogb(v)-52);
 W G(M*M);mpz_t *q=new mpz_t[N*M];mpz_t sum;mpz_init(sum);
 size_t bits=0;
 for(int k=0;k<N*M;k++){
  double z=std::ldexp(x[k],-exponent);assert(std::isfinite(z)&&std::trunc(z)==z);
  mpz_init_set_d(q[k],z);bits=std::max(bits,mpz_sizeinbase(q[k],2));
 }
 unsigned prec=2*bits+24;
 mpfr_t h;mpfr_init2(h,prec);
 assert(N<1<<20);
 std::ofstream fp("gram.tmp");
 fp<<exponent*2<<' '<<M<<'\n';
 for(int j=0;j<M;j++){
  for(int i=0;i<=j;i++){
   mpz_set_ui(sum,0);
   for(int t=0;t<N;t++)mpz_addmul(sum,q[N*j+t],q[N*i+t]);
   if(mpfr_set_z_2exp(h,sum,exponent*2,MPFR_RNDN))throw std::runtime_error("unexpected integer rounding");
   double hi=mpfr_get_d(h,MPFR_RNDN);
   if(mpfr_sub_d(h,h,hi,MPFR_RNDN))throw std::runtime_error("unexpected subtraction rounding");
   G[i+M*j]=G[j+M*i]={hi,mpfr_get_d(h,MPFR_RNDN)};
   char line[256];fp<<mpz_get_str(line,10,sum)<<' ';
  }
  fp<<'\n';
 }
 fp.close();std::rename("gram.tmp","gram.txt");
 for(int k=0;k<N*M;k++)mpz_clear(q[k]);delete[] q;mpz_clear(sum);mpfr_clear(h);
 std::cerr<<"Unit exponent input="<<exponent<<", max bits="<<bits<<", MPFR conversion precision="<<prec<<'\n';
 return G;
}
V spec(const W&g,int n,bool reverse=false){
 W a(n*n),v(n),w(n),e(n);
 DD trace;
 for(int j=0;j<n;j++){
  for(int i=0;i<n;i++)a[i+n*j]=g[reverse?(n-1-i)+M*(n-1-j):i+M*j];
  trace=trace+a[j+n*j];
 }
 // Householder tridiagonalisation on the lower triangle.
 for(int k=0;k<n-1;k++){
  DD norm;
  for(int i=k+1;i<n;i++){v[i]=a[i+k*n];norm=norm+v[i]*v[i];w[i]={};}
  e[k+1]=norm;
  if(k==n-2||norm.h==0.)continue;
  DD z=root(norm);if(v[k+1].h<0.)z=-z;
  v[k+1]=v[k+1]+z;
  DD beta=DD(1.)/(v[k+1]*z);
  for(int j=k+1;j<n;j++){
   DD t=a[j+j*n]*v[j];
   for(int i=j+1;i<n;i++){
    t=t+a[i+j*n]*v[i];
    w[i]=w[i]+a[i+j*n]*v[j];
   }
   w[j]=w[j]+t;
  }
  DD b;
  for(int i=k+1;i<n;i++){w[i]=w[i]*beta;b=b+v[i]*w[i];}
  b=b*beta*DD(.5);
  for(int i=k+1;i<n;i++)w[i]=w[i]-v[i]*b;
  for(int j=k+1;j<n;j++)for(int i=j;i<n;i++)a[i+j*n]=a[i+j*n]-(w[i]*v[j]+v[i]*w[j]);
 }
 // Sturm count of negative pivots.
 auto count=[&](DD u){
  int c=0; DD p(1.);
  for(int k=0;k<n;k++){
   p=a[k+n*k]-u-e[k]/p;
   if(std::abs(p.h)<1e-120)p=-1e-120;
   c+=int(p.h<0.);
  }
  return c;
 };
 V s(n);DD ceiling=trace*DD(2.);
 if(count(0.)||count(ceiling)!=n)throw std::runtime_error("bracket");
 for(int j=0;j<n;j++){
  DD lo=0.,hi=ceiling;
  for(int it=0;it<140;it++){
   DD mid=(lo+hi)*DD(.5);
   if(count(mid)<n-j)lo=mid;else hi=mid;
   if((hi-lo).h<=hi.h*1e-24)break;
  }
  s[j]=root((lo+hi)*DD(.5)).h;
  if(j&&s[j-1]<s[j])throw std::runtime_error("sorting");
 }
 return s;
}
V lapack(const V&x,int n,bool qr){
 int N0=N,one=1,info=0,l=-1;char thin='S',none='N';
 V a(x.begin(),x.begin()+N*n),buf(1),u(qr?1:N*n),vt(qr?1:n*n),s(n);
 vector<int> iw(8*n);
 auto run=[&](){
  if(qr)dgesvd_(&none,&none,&N0,&n,a.data(),&N0,s.data(),u.data(),&one,vt.data(),&one,buf.data(),&l,&info);
  else dgesdd_(&thin,&N0,&n,a.data(),&N0,s.data(),u.data(),&N0,vt.data(),&n,buf.data(),&l,iw.data(),&info);
  if(info)throw std::runtime_error("Lapack error");
 };
 run();l=int(buf[0]);buf.resize(l);run();return s;
}
int main(){
 BLASSetThreading(BLAS_THREADING_SINGLE_THREADED);
 V x(N*M);
 if(!std::ifstream("../cyl/flow.bin",std::ios::binary).read((char*)x.data(),8*x.size()))throw std::runtime_error("Input");
 auto g=exactGram(x);
 vector<V> sig(M+1);
 std::ofstream all("sigma.tmp"),cmp("comparison.tmp"),checkpoint("checkpoint.csv"),rev("reversal.csv");
 for(auto f:{&all,&checkpoint})*f<<std::setprecision(17)<<"n,i,sigma\n";
 cmp<<std::setprecision(17)<<"n,i,sigma,dgesdd,dgesvd,relative_dd,relative_qr,relative_cross\n";
 rev<<std::setprecision(17)<<"n,max_relative,modes_different\n";
 auto verify=[&](int n){
  sig[n]=spec(g,n);
  for(int j=0;j<n;j++)checkpoint<<n<<','<<j+1<<','<<sig[n][j]<<'\n';
  checkpoint.flush();
  std::cerr<<"checkpoint "<<n<<' '<<std::setprecision(16)<<sig[n].back()<<'\n';
 };
 verify(128);verify(32);verify(33);for(int n=48;n<=M;n+=16)if(n!=128)verify(n);verify(200);
 for(int n=32;n<=M;n++){
  if(sig[n].empty())sig[n]=spec(g,n);
  for(int j=0;j<n;j++)all<<n<<','<<j+1<<','<<sig[n][j]<<'\n';
 }
 all.close();std::rename("sigma.tmp","sigma.csv");
 for(int n=32;n<=M;n++){
  auto sd=lapack(x,n,false),sq=lapack(x,n,true);
  for(int j=0;j<n;j++){
   double s=sig[n][j];
   cmp<<n<<','<<j+1<<','<<s<<','<<sd[j]<<','<<sq[j]<<','<<std::abs(sd[j]-s)/s<<','<<std::abs(sq[j]-s)/s<<','<<std::abs(sd[j]-sq[j])/s<<'\n';
  }
  cmp.flush();
 }
 cmp.close();std::rename("comparison.tmp","comparison.csv");
 for(int n=32;n<=M;n++){
  auto vv=spec(g,n,true);int d=0;double r=0;
  for(int j=0;j<n;j++){r=std::max(r,std::abs(vv[j]-sig[n][j])/sig[n][j]);d+=int(vv[j]!=sig[n][j]);}
  rev<<n<<','<<r<<','<<d<<'\n';rev.flush();
 }
}
