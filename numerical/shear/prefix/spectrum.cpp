// Prefix validation only. Adapted from OA-iSVD reproduction/work/reference/reference.cpp.
// GMP integer Gram matrix, MPFR Householder tridiagonalization and Sturm counts.
// No computed singular values from any tested method enter the reference.
#include <gmp.h>
#include <mpfr.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
static constexpr auto RN=MPFR_RNDN;
struct Real {
    mpfr_t a;
    Real(){mpfr_init(a);mpfr_set_zero(a,1);}
    ~Real(){mpfr_clear(a);}
    Real(const Real& x){mpfr_init_set(a,x.a,RN);}
    Real& operator=(const Real& x){mpfr_set(a,x.a,RN);return *this;}
    operator mpfr_ptr(){return a;}
    operator mpfr_srcptr()const{return a;}
};
struct Integer {
    mpz_t a;
    Integer(){mpz_init(a);}
    ~Integer(){mpz_clear(a);}
    Integer(const Integer& x)=delete;
};
using Block=vector<Real>;
Block gram(const vector<double>& x,int m,int n){
    int power=0;
    for(double v:x){
        if(!isfinite(v))throw runtime_error("nonfinite data");
        if(v)power=min(power,ilogb(v)-52);
    }
    vector<Integer> q(x.size());
    for(size_t k=0;k<x.size();k++){
        double v=ldexp(x[k],-power);
        if(!isfinite(v)||trunc(v)!=v)throw runtime_error("integer input");
        mpz_set_d(q[k].a,v);
    }
    Integer s;Block g(n*n);size_t bits=0;
    for(int j=0;j<n;j++)for(int i=0;i<=j;i++){
        mpz_set_ui(s.a,0);
        for(int k=0;k<m;k++)mpz_addmul(s.a,q[i*m+k].a,q[j*m+k].a);
        bits=max(bits,mpz_sizeinbase(s.a,2));
        if(mpfr_set_z_2exp(g[i+n*j],s.a,2*power,RN))throw runtime_error("integer conversion not exact, increase precision");
        g[j+n*i]=g[i+n*j];
    }
    cerr<<"computed exact Gram, input scaling 2^"<<-power<<", bits at most "<<bits<<endl;
    return g;
}
void solve(const Block& g,int N,int n,bool reverse,ostream& out){
    Block A(n*n),v(n),w(n),e(n);
    Real trace,s,beta,b,t,z,mid,lo,hi,diff,p;
    for(int j=0;j<n;j++){
        for(int i=j;i<n;i++)A[i+n*j]=g[reverse?(n-1-i)+N*(n-1-j):i+N*j];
        mpfr_add(trace,trace,A[j+n*j],RN);
    }
    // Reflect column k. e[k+1] is the squared tridiagonal off-diagonal.
    for(int k=0;k<n-1;k++){
        mpfr_set_zero(s,1);
        for(int i=k+1;i<n;i++){
            v[i]=A[i+k*n];mpfr_set_zero(w[i],1);
            mpfr_sqr(t,v[i],RN);mpfr_add(s,s,t,RN);
        }
        e[k+1]=s;
        if(k==n-2||mpfr_zero_p(s.a))continue;
        mpfr_sqrt(z,s,RN);
        if(mpfr_sgn(v[k+1].a)<0)mpfr_neg(z,z,RN);
        mpfr_add(v[k+1],v[k+1],z,RN);
        mpfr_mul(t,v[k+1],z,RN);mpfr_ui_div(beta,1,t,RN);
        for(int j=k+1;j<n;j++){
            for(int i=j;i<n;i++){
                mpfr_mul(t,A[i+j*n],v[j],RN);mpfr_add(w[i],w[i],t,RN);
                if(i!=j){mpfr_mul(t,A[i+j*n],v[i],RN);mpfr_add(w[j],w[j],t,RN);}
            }
        }
        mpfr_set_zero(b,1);
        for(int i=k+1;i<n;i++){
            mpfr_mul(w[i],w[i],beta,RN);
            mpfr_mul(t,v[i],w[i],RN);mpfr_add(b,b,t,RN);
        }
        mpfr_mul(b,b,beta,RN);mpfr_div_2ui(b,b,1,RN);
        for(int i=k+1;i<n;i++){
            mpfr_mul(t,v[i],b,RN);mpfr_sub(w[i],w[i],t,RN);
        }
        for(int j=k+1;j<n;j++)for(int i=j;i<n;i++){
            mpfr_mul(t,w[i],v[j],RN);mpfr_mul(s,v[i],w[j],RN);mpfr_add(t,t,s,RN);
            mpfr_sub(A[i+j*n],A[i+j*n],t,RN);
        }
    }
    auto count=[&](const Real& u){
        int c=0;
        mpfr_set_ui(p,1,RN);
        for(int k=0;k<n;k++){
            mpfr_div(t,e[k],p,RN);
            mpfr_sub(p,A[k+n*k],u,RN);mpfr_sub(p,p,t,RN);
            if(mpfr_zero_p(p.a))mpfr_set_si_2exp(p,-1,-1000,RN);
            c+=mpfr_sgn(p.a)<0;
        }
        return c;
    };
    mpfr_mul_2ui(trace,trace,1,RN);
    if(count(lo)!=0||count(trace)!=n)throw runtime_error("not positive definite or root range");
    hi=trace;
    for(int j=0;j<n;j++){
        // Previous upper endpoint also brackets the next eigenvalue.
        mpfr_set_zero(lo,1);
        for(int iter=0;;iter++){
            if(iter>320)throw runtime_error("cannot bracket eigenvalue");
            mpfr_add(mid,lo,hi,RN);mpfr_div_2ui(mid,mid,1,RN);
            if(count(mid)<n-j)lo=mid;else hi=mid;
            mpfr_sub(diff,hi,lo,RN);
            mpfr_mul_2ui(diff,diff,104,RN);
            if(mpfr_cmp(diff,hi)<=0)break;
        }
        mpfr_add(s,hi,lo,RN);mpfr_div_2ui(s,s,1,RN);mpfr_sqrt(s,s,RN);
        char val[128];mpfr_snprintf(val,sizeof val,"%.31Re",s.a);
        out<<n<<','<<j+1<<','<<val<<'\n';
    }
    out.flush();
    if(!out)throw runtime_error("output");
    cerr<<"prefix "<<n<<" smallest "<<mpfr_get_d(s,RN)<<endl;
}
int main(int argc,char **argv){
    if(argc!=7)throw runtime_error("X.bin rows n bits reverse output.csv (prefix lengths on stdin)");
    int m=stoi(argv[2]),n=stoi(argv[3]),bits=stoi(argv[4]);
    bool reverse=stoi(argv[5])!=0;
    mpfr_set_default_prec(bits);
    cerr<<"GMP "<<gmp_version<<", MPFR "<<mpfr_get_version()<<", precision "<<bits<<", reverse "<<reverse<<endl;
    vector<double> x(size_t(m)*n);
    if(!ifstream(argv[1],ios::binary).read((char*)x.data(),x.size()*8))throw runtime_error("bad input");
    auto g=gram(x,m,n);ofstream out(argv[6]);out<<"n,mode,sigma\n";
    int k;
    while(cin>>k){
        if(k<1||k>n)throw runtime_error("prefix");
        solve(g,n,k,reverse,out);
    }
}
