#pragma once
#include "core.hpp"
namespace choose {
using namespace treepod;
constexpr double eps=numeric_limits<double>::epsilon();
struct Params{double budget=2e-12,extreme=1e-10/eps; int sparse=4;} cfg;
enum class Route {direct,dual,left,anchor};
const char*label(Route r){switch(r){case Route::direct:return "direct";case Route::dual:return "dual";case Route::left:return "left";default:return "anchor";}}
struct Machine{
 string mode; State fixed;Stack stack;Policy pol;Route r=Route::direct;
 bool began=false,lock=false; int changes=0,repairs=0;double overhead=0;
 explicit Machine(string id):mode(id){}
 const Vec& spectrum()const{return r==Route::direct?fixed.s:stack.s;}
 Route decide(const Vec&s,int period)const{
  if(mode=="fastfixed")return Route::direct;
  if(mode=="flat")return Route::dual;
  if(mode=="rflat")return Route::left;
  if(mode=="safe")return Route::anchor;
  double k=s.front()/s.back();
  if(mode!="plain"&&(k>cfg.extreme||r==Route::anchor))return Route::anchor;
  if(period==1)return Route::direct;
  if(mode=="nol"||lock||!(!period||period>=cfg.sparse))return Route::dual;
  return eps*sqrt(double(s.size()))*k<=cfg.budget?Route::left:Route::dual;
 }
 void enter(Route next,const State&initial,const Data&d,int m){
  singleblas();
  if(next==Route::anchor){
   stack=Stack{};stack.start_strong(d.x.data(),d.N,m);fixed=State{};
  }else if(r==Route::direct){
   if(next!=Route::direct){
    stack=Stack{};stack.init(began?fixed:initial,d.N,next==Route::left?"rflat":"flat");
    fixed=State{};
   }
  }else if(next==Route::direct){
   fixed=stack.expand();stack=Stack{};
  }else if(next==Route::left)stack.compress_right();
  else stack.recover();
  changes+=began;r=next;
 }
 void step(const State&initial,const Data&d,int j,int seed,int period,Stats&st,Extra&et){
  int n=d.m+j;const double*w=d.x.data()+size_t(n-1)*d.N;
  changes=repairs=0;double t=now();
  Route next=decide(began?spectrum():initial.s,period);
  if(!began||next!=r)enter(next,initial,d,n-1);
  overhead=now()-t;
  if(r==Route::direct){
   fixed=update(began?fixed:initial,w,d.N,"fastfixed",j,seed,pol,st);
   et.stateBytes=8*(fixed.U.size()+fixed.V.size()+fixed.s.size());
  }else{
   stack.guard=mode=="plain"||mode=="adaptive"||mode=="nol";stack.bound=cfg.budget;
   int old=stack.rebuilt; stack.append(w,j,seed,st,et);
   if(stack.rebuilt!=old){
    if(stack.derive)throw runtime_error("unresolved");
    lock=true;r=Route::dual;repairs++;changes++;
   }
  }
  if(mode=="adaptive"&&r!=Route::anchor&&st.kappa>cfg.extreme){
   double t0=now();enter(Route::anchor,initial,d,n);overhead+=now()-t0;
   et.stateBytes=8*(stack.B.size()+stack.s.size()+2*n*n+stack.anchor.size());repairs++;
  }
  began=true;if(int(spectrum().size())!=n)throw runtime_error("lost singular pair");
 }
};
}
