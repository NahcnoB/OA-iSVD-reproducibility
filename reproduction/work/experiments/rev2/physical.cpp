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

void record(string name,Stack &t){
 int n=t.s.size();
 Mat C(t.nodes[0].C,n), V(t.nodes[0].H,n),D=C.gram(),G=V.gram();
 Mat H=D.tr().scale(t.s).tr().scale(t.s,true);
 double a=H.frob(), v=G.frob(),p=(H+H.tr()).frob(),p0=(H+H.tr()+G).frob();
 t.compress_right();
 Mat S=yof(t,n).scale(t.s,true);
 double d=S.gram().frob();
 Mat J=Mat(t.R,n,t.cap)-C.scale(t.s)*V.tr();
 double j=(J.tr()*C).scale(t.s,true).frob(), e=(Mat(t.expand().V,n)-S).frob();
 double rad=a*a+(2*a+a*a)*v+2*sqrt(1+v)*(1+a)*j+j*j;
 cout<<name<<','<<n<<','<<t.s.front()/t.s.back()<<','<<D.frob()<<','<<a<<','<<v<<','<<p<<','<<p0<<','<<d<<','<<j<<','<<e<<','<<rad<<endl;
}
void more(){
 cout<<setprecision(17)<<"case,n,kappa,c,a,v,p,p0,d,j,e,rad"<<endl;
 for(string id:{"P","V","C"}){
 int seed=1226,N=id=="C"?5700:id=="P"?4260:8192,M=id=="C"?200:512;
 Data d(N,32,M-32,seed,"../cross/inputs/"+id+".bin");
 vector<string> sched={"12432314","23143421","34214132","41321243"};
 if(id=="C")sched={"12432314"};
 for(int k=1;k<=int(sched.size());k++){
 Machine m("plain");Stack cf;
 if(id=="C"){cf.init(d.initial,N,"rflat");cf.guard=false;}
 for(int n=33;n<=M;n++){
   int q=id=="C"?((n<=176)?sched[k-1][(n-33)/36]-48:3):sched[k-1][(n-33)/60]-48;
   if(id!="C"&&m.r==Route::dual&&q==4){
    Stack x=m.stack;record(id+to_string(k),x);
   }
   Stats st;Extra et;m.step(d.initial,d,n-32,seed,q,st,et);
   if(id=="C"){
    Stats st2;Extra et2;cf.append(d.x.data()+size_t(n-1)*N,1,seed,st2,et2);
    if(n>=80&&n%20==0) {Stack c=m.stack;record("Ctrial",c);}
    if(n==200){
      auto a=m.stack.expand(),b=cf.expand();
      for(auto q:{&a,&b}){
       Mat g=Mat(q->V,n).gram();Vec arr;for(auto z:g.a)arr.push_back(z.x);
       ofstream dst(q==&a?"analysis/c1.bin":"analysis/cf.bin",ios::binary);
       dst.write((char*)arr.data(),8*arr.size());
       cerr<<id<<n<<" "<<probe(*q)<<" "<<g.frob()<<endl;
      }
    }
   }
 }
 }}
 Data d(4260,32,608,1226,"../paper/extension.bin");Machine m("plain");
 for(int n=33;n<=544;n++){
  int q=n<=512?"12432314"[(n-33)/60]-48:4;Stats st;Extra et;m.step(d.initial,d,n-32,1226,q,st,et);
  if(n!=540&&n!=544)continue;
  auto a=m.stack.expand(),b=batch(d.x,4260,n);cerr<<n<<" "<<probe(a)<<endl;
  ofstream dest("analysis/f"+to_string(n)+".bin",ios::binary);
  dest.write((char*)&d.x[(n-1)*4260],8*4260);
  for(auto q:{&a,&b}){
   Vec last(4260),pairenergy(4260);
   for(int j=0;j<6;j++)for(int i=0;i<4260;i++) {
    last[i]+=q->U[i+j*4260]*q->s[j]*q->V[n-1+n*j];
    pairenergy[i]+=pow(q->U[i+j*4260]*q->s[j],2)/n;
   }
   dest.write((char*)last.data(),8*4260);dest.write((char*)pairenergy.data(),8*4260);
  }
 }
}
}
int main(){perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();diagtest::more();}
