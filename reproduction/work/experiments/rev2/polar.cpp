// Diagnostic replay. Not used for timings. The caller inserts a copy of p in a private header.
#include "perf_scope.hpp"
#include "update.hpp"
Vec seen_p;
#include "pared.hpp"
#include <iomanip>
#include <cstring>
using namespace choose;
namespace diagtest {
struct dd {
 double x,y;
 dd(double x=0,double y=0):x(x),y(y){}
 static dd ren(double a,double b){double r=a+b;return {r,b-(r-a)};}
 dd operator+(dd b)const{double r=x+b.x,v=r-x;double w=(x-(r-v))+(b.x-v);return ren(r,w+(y+b.y));}
 dd operator-(dd b)const{return *this+dd(-b.x,-b.y);}
 dd operator*(dd b)const{double z=x*b.x;return ren(z,fma(x,b.x,-z)+(x*b.y+y*b.x));}
 dd div(double d)const{double r=x/d;return ren(r,(*this-dd(r)*d).x/d);}
};
struct Mat {
 int n;vector<dd>a;
 Mat(int n=0):n(n),a(n*n){}
 Mat(const Vec&v,int n,int ld=0):Mat(n){for(int j=0;j<n;j++)for(int i=0;i<n;i++)at(i,j)=v[i+(ld?ld:n)*j];}
 dd&at(int i,int j){return a[i+j*n];}
 dd at(int i,int j)const{return a[i+j*n];}
 Mat tr()const{Mat b(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)b.at(i,j)=at(j,i);return b;}
 Mat pad(double last=0)const{Mat b(n+1);for(int j=0;j<n;j++)copy_n(&a[j*n],n,&b.a[j*(n+1)]);b.a.back()=last;return b;}
 Mat scale(const Vec&s,bool inv=false)const{auto b=*this;for(int i=0;i<n*n;i++)b.a[i]=inv?a[i].div(s[i/n]):a[i]*s[i/n];return b;}
 Mat operator*(const Mat&b)const{Mat c(n);for(int j=0;j<n;j++)for(int k=0;k<n;k++){
  auto v=b.at(k,j);if(v.x==0&&v.y==0)continue;
  for(int i=0;i<n;i++)c.at(i,j)=c.at(i,j)+at(i,k)*v;}return c;}
 Mat operator*(double s)const{auto b=*this;for(auto&v:b.a)v=v*s;return b;}
 Mat operator+(const Mat&b)const{Mat c(n);for(int i=0;i<n*n;i++)c.a[i]=a[i]+b.a[i];return c;}
 Mat operator-(const Mat&b)const{Mat c(n);for(int i=0;i<n*n;i++)c.a[i]=a[i]-b.a[i];return c;}
 double frob()const{double t=0;for(auto v:a)t+=v.x*v.x;return sqrt(t);}
 Mat gram()const{Mat g=tr()*(*this);for(int i=0;i<n;i++)g.at(i,i)=g.at(i,i)-1;return g;}
 Mat polar()const{return *this-(*this*gram())*.5;}
};
Mat yof(Stack&t,int n){return Mat(t.R,n,t.cap).tr()*Mat(t.nodes[0].C,n);}
uint64_t probe(const State&x){
 uint64_t h=0xcbf29ce484222325ULL;
 for(const auto* a:{&x.s,&x.U,&x.V})for(int j=0;j<=16;j++){
 uint64_t k;double v=(*a)[j*(a->size()-1)/16];memcpy(&k,&v,8);h=(h^k)*1099511628211ULL;}return h;
}

void refine(Vec& C,int n){
 Vec G(n*n),E(n*n);
 cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,n,n,n,1,C.data(),n,C.data(),n,0,G.data(),n);
 for(int i=0;i<n;i++)G[i+i*n]-=1.;
 cblas_dgemm(CblasColMajor,CblasNoTrans,CblasNoTrans,n,n,n,1,C.data(),n,G.data(),n,0,E.data(),n);
 for(int k=0;k<n*n;k++)C[k]-=0.5*E[k];
}
void runs(){
 cout<<setprecision(17)<<"case,n,kind,start,probe,x,u,v,s,top,pre,post"<<endl;
 for(string id:{"P","V"}){
 int seed=1226,N=id=="P"?4260:8192;
 Data d(N,32,480,seed,"../cross/inputs/"+id+".bin");
 vector<string> sched={"12432314","23143421","34214132","41321243"};
 for(int k=1;k<=4;k++){
 Machine m("plain"),mc("plain");int start=0;double pre=0,post=0;
 for(int n=33;n<=512;n++){
   int q=sched[k-1][(n-33)/60]-48;
   if(m.r==Route::dual&&q==4){
     if(start)throw runtime_error("second transition");
     start=n-1;mc=m;
     auto&c=mc.stack.nodes[0].C;pre=Mat(c,start).gram().frob();
     refine(c,start);post=Mat(c,start).gram().frob();
   }
   Stats st;Extra et;m.step(d.initial,d,n-32,seed,q,st,et);
   if(!start)continue;
   Stats st2;Extra et2;mc.step(d.initial,d,n-32,seed,q,st2,et2);
   if((n-start)%4==0){
    Ref ref{Vec(n),Vec(6*N)};ifstream f("../cross/refs/"+id+"/"+to_string(n)+".bin",ios::binary);
    for(auto v:{&ref.first,&ref.second})if(!f.read((char*)v->data(),8*v->size()))throw runtime_error("missing ref");
    for(Machine*a:{&m,&mc}){
     if(a->r!=Route::left)throw runtime_error("different path");
     auto u=a->stack.expand();auto e=check(d,u,&ref);
     cout<<id<<k<<','<<n<<','<<(a==&m?"base":"refined")<<','<<start<<','<<probe(u)<<','<<e.ex<<','<<e.eu<<','<<e.ev<<','<<e.es<<','<<e.et<<','<<pre<<','<<post<<endl;
    }
   }
   if(n==start+60)break;
 }
 }}
}
}
int main(){perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();diagtest::runs();}
