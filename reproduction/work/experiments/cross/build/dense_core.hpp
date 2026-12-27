#pragma once
// Exact zero in the binary64 weights or a collision in the squared poles.
// The test is intentionally local. No tunable threshold, rank drop or
// regularization. The low-level routine still expects finite data and
// strictly positive singular values before the append.
inline bool inactive_or_repeated(const Vec& s, const Vec& p) {
    for(size_t i=0;i<s.size();++i) {
        if (p[i]*p[i]==0. || (i && s[i]*s[i]==s[i-1]*s[i-1])) return true;
    }
    return false;
}

// The fused kernels consume a dense body and a separate border row. Reuse
// those exact multiplies in D and H/L, replacing only the secular solver.
// In L, appendR has already recorded the pre-rotation projection and rho.
inline Vec dense_core_plan(const Vec& s,const Vec& p,double rho,Plan& plan) {
    const int m=int(s.size()), n=m+1;
    Vec K(size_t(n)*n,0.);
    for (int i=0;i<m;i++) { K[i+i*n]=s[i]; K[i+m*n]=p[i]; }
    K.back()=rho;
    State r=batch(K,n,n);
    auto pack=[&](const Vec& a,vector<Block>& blocks) {
        Block body(0,0,m,n), edge(m,0,1,n);
        body.X.resize(size_t(m)*n);
        edge.X.resize(n);
        for(int j=0;j<n;j++){
            copy_n(a.data()+j*n,m,body.X.data()+j*m);
            edge.X[j]=a[m+j*n];
        }
        blocks.push_back(std::move(body));
        blocks.push_back(std::move(edge));
    };
    pack(r.U,plan.P);
    pack(r.V,plan.Q);
    plan.workP=plan.workQ=double(n)*n;
    return std::move(r.s);
}
