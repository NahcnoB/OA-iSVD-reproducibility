#pragma once
// Include after the declaration of Roots. Link with -framework Accelerate.
// Same active-pole assumptions as solve_roots; compile with -ffp-contract=off.
#include <Accelerate/Accelerate.h>
#include <omp.h>
#include <vector>
#include <cmath>

// Independent LAPACK baseline: each DLASD4 solves one secular equation of
// KK^T = diag(s^2,0) + [p;rho] [p;rho]^T. An empty result signals failure.
inline Roots solve_lasd(const std::vector<double>& s, const std::vector<double>& p,
                        double rho, int nt) {
    const int m=static_cast<int>(s.size()), n=m+1;
    if (m<1 || p.size()!=s.size() || !(rho>0.) || nt<1) return {};
    // DLASD4 uses *increasing singular values*, a unit update vector, and
    // its squared norm as rank-one coefficient. Retain rounded squared poles.
    std::vector<double> d(n), z(n), d2(n), sp(m);
    z[0]=rho;
    for(int i=0;i<m;i++) {
        d[m-i]=s[i]; z[m-i]=p[i]; d2[m-i]=s[i]*s[i]; sp[i]=s[i]*p[i];
        if(!(s[i]>0.) || !(d2[m-i]>0.) || !(std::abs(p[i])>0.) ||
           (i && !(d2[m-i+1]>d2[m-i]))) return {};
    }
    const double norm=cblas_dnrm2(n,z.data(),1);
    if(!(norm*norm>0.) || !std::isfinite(norm*norm)) return {};
    for(double& v:z) v/=norm;
    Roots out;
    out.t.resize(n); out.c.resize(n); out.anchor.resize(n); out.delta.resize(n);
    int failures=0;
    #pragma omp parallel num_threads(nt) if(nt>1) reduction(+:failures)
    {
        std::vector<double> diff(n), sum(n);
        #pragma omp for schedule(static,1)
        for(int j=0;j<n;j++) {
            int nn=n, idx=n-j, info=0;
            double alpha=norm*norm, sigma=0.;
            dlasd4_(&nn,&idx,d.data(),z.data(),diff.data(),&alpha,&sigma,sum.data(),&info);
            if(info || !(sigma>0.) || !std::isfinite(sigma)) { ++failures; continue; }
            // DLASD4 returns high-relative-accuracy d_k - sigma and d_k + sigma.
            // Do not compute sigma^2 - d_k^2 by direct subtraction near a pole.
            int k=m-j;
            double shift=-diff[k]*sum[k];
            if(k<m && std::abs(diff[k+1]*sum[k+1]) < std::abs(shift)) {
                ++k;
                shift=-diff[k]*sum[k];
            }
            double anchor=d2[k], qsq=0.;
            #pragma omp simd reduction(+:qsq)
            for(int i=0;i<m;i++) {
                const double q=sp[i]/((anchor-d2[m-i])+shift);
                qsq+=q*q;
            }
            out.t[j]=sigma; out.anchor[j]=anchor; out.delta[j]=shift;
            out.c[j]=1./std::sqrt(1.+qsq);
            if(!(out.c[j]>0.) || !std::isfinite(shift) || shift==0.) ++failures;
        }
    }
    if(failures) return {};
    return out;
}
