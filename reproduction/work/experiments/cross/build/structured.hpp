#pragma once
// The off-diagonal kernel 1/(y-x) has an exact separable residual
// f(x)g(y)/(y-x) after any number of cross pivots.  Diagonal blocks
// and any block not worth factoring use the pole-relative dense formula.
struct Block {
    int i,j,h,w,k=0;
    Vec X,Y; // input-side and output-side factors or just a dense X
    Block(int i,int j,int h,int w):i(i),j(j),h(h),w(w){}
};
struct Plan {
    vector<Block> P,Q;
    double workP=0,workQ=0,cert=0;
    int peak=0,nlow=0;
};
inline void split(Plan& l,int i,int n,int leaf) {
    if(n<=leaf){l.Q.emplace_back(i,i,n,n);return;}
    int a=n/2,b=n-a;
    l.Q.emplace_back(i,i+a,a,b);
    l.Q.emplace_back(i+a,i,b,a);
    split(l,i,a,leaf);split(l,i+a,b,leaf);
}
inline double maxabs_index(const Vec &a,int &k){
    double best=-1;for(int i=0;i<(int)a.size();++i)if(abs(a[i])>best)best=abs(a[i]),k=i;
    return best;
}
inline void build(Plan& l,const Vec& s,const Vec& p,double rho,const Roots& z,
                  int nt,double tol,int leaf,bool onlyQ,bool common){
    int m=s.size(),n=m+1;
    Vec d(m);for(int i=0;i<m;i++)d[i]=s[i]*s[i];
    if(tol==0.){
        l.Q.emplace_back(0,0,n,n);l.Q[0].X.resize(n*n);
        if(!onlyQ){l.P.emplace_back(0,0,n,n);l.P[0].X.resize(n*n);}
        auto* Q=l.Q[0].X.data(); auto* P=onlyQ?nullptr:l.P[0].X.data();
        #pragma omp parallel for num_threads(nt) if(nt>1)
        for(int j=0;j<n;j++){
            for(int i=0;i<m;i++){
                double f=(p[i]*z.c[j])/((z.anchor[j]-d[i])+z.delta[j]);
                Q[j*n+i]=s[i]*f;
                if(P)P[j*n+i]=z.t[j]*f;
            }
            Q[j*n+m]=z.c[j];if(P)P[j*n+m]=rho*z.c[j]/z.t[j];
        }
        l.workQ=n*n;if(!onlyQ)l.workP=n*n;
        return;
    }
    split(l,0,n,leaf);
    // include the last row as a separate exact row when needed
    for(auto& b:l.Q)if(b.i+b.h==n)--b.h;
    l.Q.emplace_back(m,0,1,n);
    if(!onlyQ)l.P=l.Q;
    int count=l.Q.size();Vec errs(count);
    #pragma omp parallel for num_threads(nt) schedule(dynamic,1) if(nt>1)
    for(int index=0;index<count;index++){
        auto& b=l.Q[index]; auto* e=onlyQ?nullptr:&l.P[index];
        const int i=b.i,j=b.j,h=b.h,w=b.w;
        if(i==m){
            b.X=z.c;
            if(e){e->X.resize(n); for(int v=0;v<n;v++)e->X[v]=rho*z.c[v]/z.t[v];}
            continue;
        }
        auto dyx=[&](int u,int v){return (z.anchor[j+v]-d[i+u])+z.delta[j+v];};
        bool factored=false;
        if(i!=j && tol>0){
            Vec f(h,1.),g(w,1.);
            int a=i<j?h-1:0,bb=i<j?0:w-1;
            int maxk=min({96,h,w,int(0.70*double(h)*w/(h+w))});
            int k=0;
            b.X.reserve(h*min(maxk,32));b.Y.reserve(w*min(maxk,32));
            while(k<maxk){
                double piv=dyx(a,bb);
                if(!isfinite(piv)||piv==0)break;
                // Cauchy cross interpolation, using the more accurate shifted differences
                for(int u=0;u<h;u++){
                    double v=dyx(u,bb);
                    b.X.push_back(f[u]*(piv/v)*p[i+u]*s[i+u]);
                    f[u]*=(d[i+a]-d[i+u])/v;
                }
                for(int v=0;v<w;v++){
                    double u=dyx(a,v);
                    b.Y.push_back((g[v]*z.c[j+v])/u);
                    g[v]*=((z.anchor[j+v]-z.anchor[j+bb])+(z.delta[j+v]-z.delta[j+bb]))/u;
                }
                k++;
                double mf=maxabs_index(f,a),mg=maxabs_index(g,bb);
                if(mf*mg<=tol){
                    b.k=k;factored=true;errs[index]=mf*mg;
                    if(e){
                        const bool extra=i>j&&!common;
                        e->k=k+int(extra);
                        e->X.resize(h*e->k);e->Y.resize(w*e->k);
                        for(int t=0;t<k;t++){
                            if(extra){
                                for(int u=0;u<h;u++)e->X[u+t*h]=b.X[u+t*h]*s[i+u];
                                for(int v=0;v<w;v++)e->Y[v+t*w]=b.Y[v+t*w]/z.t[j+v];
                            }else{
                                for(int u=0;u<h;u++)e->X[u+t*h]=b.X[u+t*h]/s[i+u];
                                for(int v=0;v<w;v++)e->Y[v+t*w]=b.Y[v+t*w]*z.t[j+v];
                            }
                        }
                        if(extra){
                            for(int u=0;u<h;u++)e->X[u+k*h]=p[i+u];
                            for(int v=0;v<w;v++)e->Y[v+k*w]=z.c[j+v]/z.t[j+v];
                        }
                    }
                    break;
                }
            }
        }
        if(!factored){
            b.X.resize(h*w);b.Y.clear();if(e)e->X.resize(h*w);
            for(int v=0;v<w;v++)for(int u=0;u<h;u++){
                double base=(p[i+u]*z.c[j+v])/dyx(u,v);
                b.X[u+v*h]=s[i+u]*base;
                if(e)e->X[u+v*h]=z.t[j+v]*base;
            }
        }
    }
    for(const auto& b:l.Q){
        l.workQ+=b.k?(b.h+b.w)*b.k:b.h*b.w;
        if(b.k)l.nlow++,l.peak=max(l.peak,b.k);
    }
    for(const auto& b:l.P)l.workP+=b.k?(b.h+b.w)*b.k:b.h*b.w;
    l.cert=*max_element(errs.begin(),errs.end());
}
// Parallelize disjoint output row panels, never sum GEMMs from different threads.
inline void apply(const vector<Block>& blocks,const Vec& in,Vec& out,int rows,int n,int nt){
    out.assign((size_t)rows*n,0.);
    #pragma omp parallel num_threads(max(1,nt)) if(nt>1)
    {
        if(nt>0)singleblas();
        auto id=omp_get_thread_num();int nth=omp_get_num_threads();
        int start=rows*id/nth,end=rows*(id+1)/nth,nb=end-start;
        Vec tmp;
        for(const Block& b:blocks){
            int h=b.h,w=b.w,k=b.k;
            const double* A=in.data()+b.i*rows+start;
            double* C=out.data()+b.j*rows+start;
            // The first contribution always overwrites fresh zeros; no prior output is reused.
            if(k){
                tmp.resize(nb*k);
                gemm(nb,k,h,A,rows,b.X.data(),h,tmp.data(),nb);
                gemm(nb,w,k,tmp.data(),nb,b.Y.data(),w,C,rows,true,1.);
            }else gemm(nb,w,h,A,rows,b.X.data(),h,C,rows,false,1.);
        }
    }
}
