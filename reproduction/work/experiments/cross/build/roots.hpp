#pragma once
// Full positive spectrum of K=[diag(s) p; 0 rho].  Compute all shifts in
// the secular equation of K K^T = diag(s^2,0)+[p;rho][p;rho]^T.
// Requires strictly decreasing positive binary64 poles and nonzero couplings.
// Compile with -ffp-contract=off. Keep pole-relative offsets when evaluating
// Cauchy entries, i.e. ((anchor[j]-d[i])+delta[j]), d[i]=s[i]*s[i].
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <omp.h>
struct Roots { std::vector<double> t,c,delta,anchor; };
namespace podroot_detail {
struct Eval { double f,df; };
// Exclude the anchor. The two disjoint pieces are evaluated separately.
inline Eval terms(const double *d,const double *w,int l,int h,double a,double x) {
    double f=0,df=0;
    #pragma omp simd reduction(+:f,df)
    for(int i=l;i<h;i++) {
        const double inv=1.0/((a-d[i])+x), q=w[i]*inv;
        f+=q; df+=q*inv;
    }
    return {f,df};
}
inline Eval outside(const double *d,const double *w,int n,int k,double x) {
    Eval left=terms(d,w,0,k,d[k],x), right=terms(d,w,k+1,n,d[k],x);
    return {(1.-left.f)-right.f,left.df+right.df};
}
}
inline Roots solve_roots(const std::vector<double>& s,const std::vector<double>& p,double rho,int nt) {
    using namespace podroot_detail;
    const int m=(int)s.size(),n=m+1;
    if(m<1 || (int)p.size()!=m || !(rho>0.) || nt<1)
        throw std::invalid_argument("invalid K");
    std::vector<double> d(n),w(n);
    double bound=rho*rho; w[m]=bound;
    for(int i=0;i<m;i++) {
        d[i]=s[i]*s[i]; w[i]=p[i]*p[i]; bound+=w[i];
        if(!(w[i]>0.)||!(s[i]>0.)||!(d[i]>0.)||(i && !(d[i-1]>d[i])))
            throw std::invalid_argument("deflation needed for inactive or repeated poles");
    }
    Roots out;
    out.t.resize(n); out.c.resize(n); out.delta.resize(n); out.anchor.resize(n);
    int failed=0;
    #pragma omp parallel for schedule(static,1) num_threads(nt) if(nt>1) reduction(+:failed)
    for(int j=0;j<n;j++) {
        int k=j;
        double sign=1.,u=j ? (d[j-1]-d[j])*0.5 : bound;
        auto ev=outside(d.data(),w.data(),n,k,u);
        if(j && ev.f*u<w[k]) {
            k=j-1; sign=-1.;
            ev=outside(d.data(),w.data(),n,k,-u);
        }
        // x = d[k]+sign*u. Solve g(u)-w[k]/u = 0. Linearize g only,
        // keeping the dominant singular term exact. Safeguard by bracket.
        double lo=0.,hi=u;
        int it=0;
        for(;it<100;it++) {
            double g=sign*ev.f, h=ev.df, diff=u*g-w[k];
            if(std::abs(diff)<=4.*std::numeric_limits<double>::epsilon()*(w[k]+u*(u*h))) break;
            if(diff>0.) hi=u; else lo=u;
            double b=g-u*h;
            double r=std::sqrt(b*b+4.*h*w[k]);
            double v=b>=0. ? (2.*w[k])/(b+r) : (r-b)/(2.*h);
            if(v==u)break;
            if(!(v>lo && v<hi)) v=lo+(hi-lo)*.5;
            if(v==lo || v==hi)break;
            u=v; ev=outside(d.data(),w.data(),n,k,sign*u);
        }
        const double lambda=d[k]+sign*u;
        out.anchor[j]=d[k]; out.delta[j]=sign*u;
        out.t[j]=std::sqrt(lambda);
        out.c[j]=1./std::sqrt(lambda*(ev.df+(w[k]/u)/u));
        if(it==100 || !(out.c[j]>0.) || !std::isfinite(out.t[j]))failed++;
    }
    if(failed)throw std::runtime_error("shifted secular convergence failure");
    return out;
}
