#include "ref.hpp"
inline Plan* save_rotation=nullptr;
#include "fused.hpp"
#include "policy.hpp"
#include "dense_core.hpp"

// CPU specialization for the direct rotation used in this study.
State update(const State&a,const double*w,int N,const string& method,int j,int seed,Policy& policy,Stats& st){
 int m=a.s.size(),n=m+1;
 if(method!="fastfixed")throw invalid_argument("direct update");
#ifdef FAIR
 const bool guarded=true;
#else
 const bool guarded=false;
#endif
 auto c0=cpu(),t0=now();State out;
 {
 singleblas();Vec p(m),r(w,w+N),h(m);
 auto mv=[&](const double*x,double*y,bool tr,double alpha,double beta){
  cblas_dgemv(CblasColMajor,tr?CblasTrans:CblasNoTrans,N,m,alpha,a.U.data(),N,x,1,beta,y,1);
 };
 mv(r.data(),p.data(),true,1.,0.);mv(p.data(),r.data(),false,-1.,1.);
 mv(r.data(),h.data(),true,1.,0.);mv(h.data(),r.data(),false,-1.,1.);axpy(1.,h,p);
 double rho=norm(r);
 if(!(rho>0.))throw runtime_error("dependent input");
 auto t1=now();st.prep=t1-t0;
 st.eta=rho/cblas_dnrm2(N,w,1);
 Roots z;
 Plan dense_plan;
 const bool dense_repair=method=="fastfixed" && inactive_or_repeated(a.s,p);
 if(dense_repair){
  out.s=dense_core_plan(a.s,p,rho,dense_plan);
 }else{
 try {z=solve_roots(a.s,p,rho,nt);}
 catch(const runtime_error&){if(!guarded)throw;}
 if(guarded){
  if(!rootsok(a.s,z)||residual(a.s,p,rho,z)>1.e-11){
   policy.promote("root");st.rootretry++;
   z=solve_lasd(a.s,p,rho,nt);
   if(!rootsok(a.s,z)||residual(a.s,p,rho,z)>1.e-11)throw runtime_error("invalid roots");
  }
  st.resid=residual(a.s,p,rho,z);
 }
 out.s=z.t;
 }
 st.solve=now()-t1;
 auto tg=now();
 st.kappa=out.s.front()/out.s.back();st.gap=(out.s[5]-out.s[6])/out.s[5];
 st.monitor+=now()-tg;
 {
  auto t2=now();
  Plan l;
  if(dense_repair)l=std::move(dense_plan);
  else build(l,a.s,p,rho,z,nt,1.e-16,128,false,false);
  auto fraction=[&](){return (N*l.workP+n*l.workQ)/((N+n)*double(n)*n);};
  st.rank=l.peak;st.work=fraction();
  st.used=l.nlow;
  st.path="CH";
  st.reason=dense_repair?"dense_core":policy.why;
  auto t3=now();st.plan+=t3-t2;
  directload::rotate(l,a,r,rho,out,N,n,nt,true);
  if(save_rotation)*save_rotation=std::move(l);
  st.multiply+=now()-t3;
  if(guarded&&((j%16)==0)){
    auto tm=now();singleblas();mt19937 gen(seed*97+j);
    double metric=max(probe(out.U,N,n,gen),probe(out.V,n,n,gen));
    if(st.tries==0)st.sketch=metric;
    st.monitor+=now()-tm;
    if(metric>1.e-11)throw runtime_error("strict Gram alarm");
  }
 }
 double energy=cblas_ddot(m,a.s.data(),1,a.s.data(),1)+cblas_ddot(N,w,1,w,1);
 if(!isfinite(energy)||!isfinite(norm(out.s)))throw runtime_error("nonfinite");
 }
 st.total=now()-t0; st.cpu=cpu()-c0;
 return out;
}
