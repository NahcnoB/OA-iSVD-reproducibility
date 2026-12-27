#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <iomanip>
#include <cstring>
using namespace choose;
using Batch=pair<Vec,Vec>;
using Digest=vector<pair<char,uint64_t>>;
static uint64_t probe(const State&x){
 uint64_t h=0xcbf29ce484222325ULL;
 for(auto a:{&x.s,&x.U,&x.V}) for(int i=0;i<=16;i++){
  uint64_t u;memcpy(&u,a->data()+i*(a->size()-1)/16,8);h=(h^u)*1099511628211ULL;
 }
 return h;
}
int rank99(const Vec& s){
 double t=0,c=0;for(auto x:s)t+=x*x;
 for(int i=0;i<int(s.size());i++){c+=s[i]*s[i];if(c>=.99*t)return i+1;}
 throw runtime_error("invalid spectrum");
}
int main(){
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 Data d(4048,32,288,1226,"input.bin");vector<Batch> refs(321);
 ofstream aud("audit.csv"),out("attempts.csv"),refout("ref.csv");
 aud<<setprecision(17)<<"case,method,n,q,emit,route,repair,lock,probe,r99,batch99,x,u,v,s,top,gap\n";
 out<<setprecision(17)<<"block,case,slot,method,attempt,wall,cpu,accept,match\n";
 refout<<setprecision(17)<<"n,max,min,gap6,r99\n";
 for(int n=33;n<=320;n++){
  refs[n]=d.ref(n);auto& s=refs[n].first;
  if(!(s.back()>0))throw runtime_error("singular reference");
  refout<<n<<','<<s.front()<<','<<s.back()<<','<<(s[5]-s[6])/s[5]<<','<<rank99(s)<<'\n';
 }
 refout.close();
 map<pair<char,char>,Digest> verified;
 auto run=[&](char sched,char method,int block,int slot,int attempt){
  bool audit=block==0;
  cfg.sparse=method=='T'?2:method=='N'?10000:4;
  Machine a(method=='H'?"flat":method=='R'?"rflat":"plain");
  Digest probes(288);
  int Q[4]={4,2,sched=='A'?1:6,3};
  auto p0=perf_scope::sample();double t0=cpu(),w0=now();
  for(int j=1;j<=288;j++){
   int n=32+j,q=Q[(j-1)/72];bool emit=(j%q)==0;
   Stats st;Extra et;State expand;
   a.step(d.initial,d,j,1226,q,st,et);
   char route="DHR"[int(a.r)];Error e;uint64_t f=0;
   if(emit){
    if(a.r!=Route::direct)expand=a.stack.expand();
    const auto& y=a.r==Route::direct?a.fixed:expand;
    if(y.U.size()!=size_t(n)*d.N||y.s.size()!=n||y.V.size()!=n*n)throw runtime_error("output shape");
    f=probe(y);
    if(audit){
     for(auto v:{&y.s,&y.U,&y.V})for(auto x:*v)if(!std::isfinite(x))throw runtime_error("output");
     e=check(d,y,&refs[n]);
    }
   }
   probes[j-1]={route,f};
   if(audit)aud<<sched<<','<<method<<','<<n<<','<<q<<','<<emit<<','<<route<<','<<a.repairs<<','<<a.lock<<','<<f<<','<<rank99(a.spectrum())<<','<<rank99(refs[n].first)<<','<<e.ex<<','<<e.eu<<','<<e.ev<<','<<e.es<<','<<e.et<<','<<e.gap<<'\n';
  }
  double w=now()-w0,cc=cpu()-t0;
  if(audit){verified[{sched,method}]=probes;aud.flush();return true;}
  bool ok=perf_scope::accept(p0),match=probes==verified.at({sched,method});
  out<<block<<','<<sched<<','<<slot<<','<<method<<','<<attempt<<','<<w<<','<<cc<<','<<ok<<','<<match<<endl;
  if(!match)throw runtime_error("timing probe");
  return ok;
 };
 for(char s: string("AB"))for(char m:string("OTNHR"))run(s,m,0,0,0);
 aud.close();cout<<"audits completed"<<endl;
 ifstream plan("plan.txt");char s;string order;int block=0;
 while(plan>>s>>order){
  block++; for(int j=0;j<5;j++){
   int i=1;while(!run(s,order[j],block,j+1,i)){if(++i>100)throw runtime_error("no accepted attempt");}
  }
  cout<<block<<' '<<s<<' '<<order<<endl;
 }
 if(block!=40)throw runtime_error("order");
}
