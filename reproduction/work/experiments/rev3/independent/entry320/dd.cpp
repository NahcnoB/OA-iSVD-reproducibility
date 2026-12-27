// Stand-alone two-component calculation. No solver functions or BLAS used here.
// Matrix products and differences use pairs of binary64 numbers. Output norms
// are rounded to binary64 after summing their squares in two-component arithmetic.
#include <cmath>
#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <stdexcept>
#include <algorithm>
using namespace std;
constexpr int n=320;
using Vec=vector<double>;
struct DD{
    double hi,lo;
    DD(double hi_=0,double lo_=0):hi(hi_),lo(lo_){}
    static DD renorm(double p,double q){ double h=p+q; return {h,q-(h-p)}; }
    DD operator-()const{return {-hi,-lo};}
    DD operator+(DD b)const{
        double p=hi+b.hi,v=p-hi;
        double q=((hi-(p-v))+(b.hi-v))+(lo+b.lo);
        return renorm(p,q);
    }
    DD operator-(DD b)const{return *this+(-b);}
    DD operator*(DD b)const{
        double p=hi*b.hi;
        return renorm(p,fma(hi,b.hi,-p)+(hi*b.lo+lo*b.hi));
    }
    DD operator/(double b)const{
        double q=hi/b;
        return renorm(q,(*this-DD(q)*DD(b)).hi/b);
    }
};
Vec raw(const string&path,int count=n*n){
    ifstream f("dumps/"+path+".bin",ios::binary);Vec a(count);
    f.read(reinterpret_cast<char*>(a.data()),count*sizeof(double));
    if(!f||f.peek()!=EOF)throw runtime_error(path);
    return a;
}
struct Mat{
    vector<DD>a;
    Mat():a(n*n){}
    explicit Mat(const string&file):Mat(){Vec data=raw(file);copy(data.begin(),data.end(),a.begin());}
    DD& operator()(int i,int j){return a[i+j*n];}
    DD operator()(int i,int j)const{return a[i+j*n];}
    Mat t()const{Mat r;for(int i=0;i<n;i++)for(int j=0;j<n;j++)r(j,i)=(*this)(i,j);return r;}
    Mat shift(double b)const{Mat r=*this;for(int i=0;i<n;i++)r(i,i)=r(i,i)+b;return r;}
    Mat scale(const Vec&s,bool invert=false)const{Mat r;for(int k=0;k<n*n;k++)r.a[k]=invert?a[k]/s[k/n]:a[k]*s[k/n];return r;}
    Mat operator+(const Mat&b)const{Mat r;for(int k=0;k<n*n;k++)r.a[k]=a[k]+b.a[k];return r;}
    Mat operator-(const Mat&b)const{Mat r;for(int k=0;k<n*n;k++)r.a[k]=a[k]-b.a[k];return r;}
    Mat operator*(const Mat&b)const{
        Mat r;
        for(int j=0;j<n;j++)for(int k=0;k<n;k++){
            const auto v=b(k,j);
            for(int i=0;i<n;i++)r(i,j)=r(i,j)+(*this)(i,k)*v;
        }
        return r;
    }
    DD inner(const Mat&b)const{DD s;for(int k=0;k<n*n;k++)s=s+a[k]*b.a[k];return s;}
    Mat defect()const{return (t()*(*this)).shift(-1.);}
    double norm()const{return sqrt(inner(*this).hi);}
};
void trial(const string&id){
    string f=id+"_";
    const Vec s=raw(f+"s",n); const double k=s.front()/s.back();
    const Mat V(f+"V"),G=V.defect();
    const double v=G.norm();
    for(char key:string("RNZ")){
        const bool coord=key=='Z';
        Mat C(f+(key=='N'?"CN":"C")), Z(f+key), W(f+"W"+key);
        Mat D=C.defect(), H=D.t().scale(s).t().scale(s,true),P=H+H.t(),H2=H*H;
        const double c=D.norm(),a=H.norm(),mu=H2.norm(),p=P.norm(),pi=(P+G).norm(),cosine=P.inner(G).hi/(p*v);
        // In Z, include rounding in the correction itself in J.  Use original
        // C here, not the binary64 auxiliary matrix used to form the coordinates.
        const Mat idealC=coord ? C-C*D:C;
        const Mat idealZ=idealC.scale(s)*V.t();
        const Mat J=Z-idealZ, A=(J.t()*C).scale(s,true);
        const Mat S=(Z.t()*C).scale(s,true);
        const Mat M=coord?Mat()-H2:H;
        const Mat dV=V*M;
        const Mat cross=V.t()*dV;
        const Mat dGram=cross+cross.t()+dV.t()*dV;
        const double ideal=(G+dGram).norm();
        const double deltaIdeal=(DD(2.)*dGram.inner(G)+dGram.inner(dGram)).hi/(v+ideal);
        const double closure=(S-(V+dV+A)).norm(),j=A.norm(),d=S.defect().norm();
        const double centre=coord?v:pi;
        const double idealRadius=coord?(1+v)*(2*mu+mu*mu):a*a+(2*a+a*a)*v;
        const double radius=idealRadius+2*sqrt(1+v)*(1+(coord?mu:a))*j+j*j;
        const double lower=max(0.,centre-radius),upper=centre+radius;
        const double e=(W-S).norm(),dw=W.defect().norm();
        if(!(lower<=d && d<=upper && abs(deltaIdeal)<=(coord?idealRadius:abs(pi-v)+idealRadius)*1.00001
              && mu<=min(a*a,k*c*c)*1.00001 && closure<1e-26))throw runtime_error("bound or closure");
        cout<<id<<','<<key<<','<<k<<','<<c<<','<<a<<','<<p<<','<<pi<<','<<v<<','<<cosine<<','<<mu
            <<','<<j<<','<<ideal<<','<<deltaIdeal<<','<<idealRadius<<','<<d<<','<<centre<<','<<radius<<','<<lower<<','<<upper
            <<','<<e<<','<<dw<<','<<closure<<','<<J.norm()<<endl;
    }
}
int main(){
    cout<<setprecision(17)<<"case,key,kappa,c,alpha,p,pi,v,cos,mu,j,d_ideal,d_ideal_minus_v,ideal_radius,d_stored,centre,radius,lo,hi,e,d_returned,closure,J_norm"<<endl;
    trial("P");trial("V");
}
