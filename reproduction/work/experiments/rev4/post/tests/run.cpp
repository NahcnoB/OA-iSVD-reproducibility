#include <map>
#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <iomanip>
#include <cstring>
using namespace choose;
constexpr int nSplit=320,last=512,seed=1226;
void need(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
uint64_t fingerprint(const State& x){
 uint64_t h=0xcbf29ce484222325ULL;
 for(auto *a:{&x.s,&x.U,&x.V})for(int j=0;j<=16;j++){
  uint64_t k;memcpy(&k,a->data()+j*(a->size()-1)/16,8);
  h=(h^k)*1099511628211ULL;
 }return h;
}
void control(Vec&C,double step,int n=nSplit){
 need(C.size()==size_t(n)*n,"dimensions");Vec G(n*n),F(n*n);
 cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,n,n,n,1,C.data(),n,C.data(),n,0,G.data(),n);
 for(int i=0;i<n;i++)G[i+i*n]-=1.;
 cblas_dgemm(CblasColMajor,CblasNoTrans,CblasNoTrans,n,n,n,1,C.data(),n,G.data(),n,0,F.data(),n);
 for(int i=0;i<n*n;i++)C[i]-=step*F[i];
}
struct SuffixRow {int n,route,emit;double wall,hh;uint64_t fp=0;Error e;};
struct Run {double wall,cc,entry=0;int perf;uint64_t digest=0;vector<SuffixRow> log;};
struct Bench {
 string id;int N;Data d;Machine common;vector<Ref>refs;
 Bench(string tag):id(tag),N(tag=="P"?4260:8192),d(N,32,480,seed,"../../rev3/data/"+tag+".bin"),common("plain"),refs(last+1){
   for(int n=33;n<=nSplit;n++){
    Stats st;Extra et;common.step(d.initial,d,n-32,seed,2,st,et);
    need(common.r==Route::dual,"prefix");
   }
 }
 void ref(){
  for(int n=nSplit+4;n<=last;n+=4)refs[n]=d.ref(n);
 }
 Run run(char type,int q,int rep,int tryid,bool audit,bool warm,Machine* other=nullptr){
  Machine m=common;
  if(type=='H')m.mode="flat";
  Run out;out.log.resize(last-nSplit);
  bool allow=m.decide(m.spectrum(),q)==Route::left;
  auto pc=perf_scope::sample();double c0=cpu(),t0=now();
  if(type=='N'&&allow)control(m.stack.nodes[0].C,0.5);
  if(type=='Z'&&allow){
   auto C=m.stack.nodes[0].C;
   control(m.stack.nodes[0].C,1.);
   m.enter(Route::left,d.initial,d,nSplit);
   m.stack.nodes[0].C=std::move(C);
  }
  out.entry=now()-t0;
  for(int n=nSplit+1;n<=last;n++){
    SuffixRow&pt=out.log[n-nSplit-1];pt.n=n;
    {
     Stats st;Extra et;m.step(d.initial,d,n-32,seed,q,st,et);
     if(n==nSplit+1)out.entry+=m.overhead;
     if(other){
       Stats st2;Extra et2;other->step(d.initial,d,n-32,seed,q,st2,et2);
       need(other->r==m.r && m.stack.B==other->stack.B&&m.stack.s==other->stack.s&&
       m.stack.nodes[0].C==other->stack.nodes[0].C,"shared history");
     }
     pt.route=int(m.r);pt.hh=eps*sqrt(n)*m.spectrum().front()/m.spectrum().back();
     pt.emit=((n-nSplit)%q==0);
     if(pt.emit){
      auto y=m.stack.expand();
      if(type=='O'&&other){
       auto z=other->stack.expand();
       need(y.U==z.U && y.s==z.s && y.V==z.V,"R and O before polishing");
      }
      if(type=='O'){
       control(y.V,0.5,n);
      }
      if(audit){
       need(y.U.size()==size_t(n)*N && y.V.size()==size_t(n)*n && y.s.size()==size_t(n),"factor sizes");
      }
      pt.fp=fingerprint(y);out.digest=out.digest*1099511628211ULL+pt.fp;
      if(audit){
       pt.e=check(d,y,&refs[n]);
       for(auto *v:{&y.s,&y.U,&y.V})for(double z:*v)need(isfinite(z),"bad output");
      }
     }
    }
    pt.wall=now()-t0;if(warm&&n==nSplit+24)break;
  }
  out.wall=now()-t0;out.cc=cpu()-c0;out.perf=perf_scope::accept(pc);
  return out;
 }
};
int main(int argc,char**argv)try{
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 need(argc==2,"mode");bool audit=string(argv[1])=="audit";
 Bench P("P"),V("V");ofstream log;
 if(audit){
  log.open("verification/check.csv");log<<setprecision(17)<<"case,q,key,n,path,emit,h,probe,x,u,v,s,top\n";
  for(auto *B:{&P,&V}){
   B->ref();
   for(int q:{4,12})for(char key:string("HRNO")){
    auto other=B->common;
    auto r=B->run(key,q,0,0,true,false,key=='O'?&other:nullptr);
    for(auto&pt:r.log)log<<B->id<<','<<q<<','<<key<<','<<pt.n<<','<<"DHR"[pt.route]<<','<<pt.emit<<','<<pt.hh<<','<<pt.fp<<','<<pt.e.ex<<','<<pt.e.eu<<','<<pt.e.ev<<','<<pt.e.es<<','<<pt.e.et<<'\n';
    log.flush();cout<<B->id<<" "<<q<<" "<<key<<" "<<r.digest<<endl;
   }
  }
 }else{
  map<string,vector<uint64_t>>match;ifstream in("verification/expected.txt");string i;int q,n,pos;char k;uint64_t fp;
  while(in>>i>>q>>k>>n>>fp)match[i+to_string(q)+k].push_back(fp);
  need(match.size()==16,"precheck");
  log.open("verification/attempt.csv");log<<setprecision(17)<<"rep,case,q,key,pos,try,ok,wall,cpu,entry,digest\n";
  for(auto *B:{&P,&V})for(int q:{4,12})for(char k:string("HRNO"))B->run(k,q,0,0,false,true);
  ifstream order("tests/order.txt");int rep=0,lines=0;
  while(order>>rep>>i>>q>>k>>pos){
   Bench* B=i=="P"?&P:&V;
   for(int j=1;j<=200;j++){
    auto r=B->run(k,q,rep,j,false,false);
    auto &expected=match.at(i+to_string(q)+k);
    int count=0;
    for(auto&pt:r.log)if(pt.emit)need(pt.fp==expected.at(count++),"probe mismatch");
    need(count==int(expected.size()),"count");
    log<<rep<<','<<i<<','<<q<<','<<k<<','<<pos<<','<<j<<','<<r.perf<<','<<r.wall<<','<<r.cc<<','<<r.entry<<','<<r.digest<<endl;
    if(r.perf)break;
    need(j<200,"performance retry");
   }
   if(++lines%16==0)cout<<"paired "<<rep<<endl;
  }
  need(lines==320,"order");
 }
 return 0;
}catch(const exception&e){cerr<<"stop "<<e.what()<<endl;return 2;}
