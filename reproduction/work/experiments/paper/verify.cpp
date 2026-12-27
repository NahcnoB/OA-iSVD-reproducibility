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
void test(string name,int begin,int end,bool raw){
 string id=name.substr(0,1);int N=id=="C"?5700:id=="V"?8192:4260,seed=1226;
 Data d(N,32,id=="C"?168:480,seed,"inputs/"+id+".bin");Machine m("plain");
 for(int n=33;n<=begin;n++){Stats st;Extra et;m.step(d.initial,d,n-32,seed,begin==452?"12432314"[(n-33)/60]-48:3,st,et);}
 Stack&t=m.stack;
 Mat V(begin);
 if(begin==32){V=Mat(d.initial.V,begin);t.init(d.initial,N,"rflat");}
 else if(begin==452){V=Mat(m.fixed.V,begin);t.init(m.fixed,N,"rflat");}
 else{V=Mat(t.nodes.front().H,begin);t.compress_right();}
 t.guard=!raw;t.bound=2e-12;
 Mat O=V.polar(),Y=yof(t,begin),F=Y-O.scale(t.s);
 double entryOrth=O.gram().frob(); Mat carried=F;
 double start=F.frob(),sum=start,sumG=start;
 for(int n=begin+1;n<=end;n++){
  Vec prev=t.s;Plan plan;save_rotation=&plan;Stats st;Extra et;
  t.append(d.x.data()+size_t(n-1)*N,raw?1:n-32,seed,st,et);save_rotation=nullptr;
  if(!t.derive||int(seen_p.size())!=n-1)throw runtime_error("state");
  Mat P=Mat(unwrap(plan.P,n),n).polar(),Q=Mat(unwrap(plan.Q,n),n).polar();
  Mat M=Y.pad(),Kt(n);
  for(int i=0;i<n-1;i++){Kt.at(i,i)=prev[i];Kt.at(n-1,i)=M.at(n-1,i)=seen_p[i];}
  Kt.at(n-1,n-1)=M.at(n-1,n-1)=t.R[n-1+t.cap*(n-1)];
  Mat L=Kt*P-Q.scale(t.s),YY=yof(t,n),A=YY-M*P,G=O.pad(1)*L+A,old=F.pad()*P;
  carried=carried.pad()*P+G; O=O.pad(1)*Q;Y=YY;F=Y-O.scale(t.s);
  double idres=(F-(old+G)).frob()/t.s.front(),inc=G.frob(),defL=L.frob(),defA=A.frob();
  sum+=defL+defA;sumG+=inc;
  double den=0x1p-53*sqrt(n)*t.s.front(),h=2*den/t.s.back();
  State w=t.expand();Mat W(w.V,n),E=W.scale(t.s)-Y;
  Mat D=O.tr()*(carried+E).scale(t.s,true);
  double theta=(sum+E.frob())/den,ng=D.frob()*2/h;
  double delta=W.gram().frob(),first=(D+D.tr()).frob(),eta=(D+D.tr()+D.tr()*D).frob();
  double upper=theta*h*(1+theta*h/4);
  cout<<name<<','<<n<<','<<begin<<','<<probe(w)<<','<<h<<','<<orth(w.V,n,n)<<','<<delta<<','<<first<<','<<eta<<','<<theta<<','<<ng<<','<<upper<<','<<idres<<','<<O.gram().frob()<<','<<P.gram().frob()<<','<<Q.gram().frob()<<','<<den<<','<<start<<','<<defL<<','<<defA<<','<<inc<<','<<F.frob()<<','<<E.frob()<<','<<sumG<<','<<sum<<','<<entryOrth<<','<<(carried-F).frob()/t.s.front()<<','<<carried.frob()<<endl;
 }
}
}
int main(int argc,char**argv){
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 cout<<setprecision(17)<<"case,n,begin,probe,h,fp64,delta,linear,identity,theta,scaled_diff,bound,res,Orth,Porth,Qorth,den,start,L,A,G,F,E,sumG,budget,entryorth,carryerr,carrynorm"<<endl;
 for(string c:{"P4","V4","P3","V3","Craw","P1","V1"})if(argc==1||argv[1]==c){
 int b=c[1]=='3'?92:c[1]=='1'?452:32;diagtest::test(c,b,c[0]=='C'?200:b+60,c[0]=='C');}
}
