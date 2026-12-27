#define main archived_trial_main
#include "archived.cpp"
#undef main
void snapshot(const string &id, const Vec& a){
  ofstream f("dumps/"+id+".bin",ios::binary);
  f.write(reinterpret_cast<const char*>(a.data()),a.size()*sizeof(double));
  if(!f)throw runtime_error("dump failed");
}
int main(){
  nt=1; omp_set_dynamic(0); omp_set_num_threads(1); singleblas();
  Data d(4048,32,288,1226,"input.bin");
  Machine m("plain"); cfg.sparse=4;
  cout<<"n,q,route,probe\n";
  for(int i=1;i<=144;i++){
    Stats st; Extra ex;
    int q=i<=72?4:2;
    m.step(d.initial,d,i,1226,q,st,ex);
    if(m.lock||m.repairs||m.r!=(i<=72?Route::left:Route::dual))throw runtime_error("unexpected path");
    if(i%q==0)cout<<32+i<<','<<q<<','<<"DHR"[int(m.r)]<<','<<probe(m.stack.expand())<<'\n';
  }
  auto& t=m.stack;
  if(t.s.size()!=176||t.nodes.size()!=1||t.derive||m.decide(t.s,6)!=Route::left)throw runtime_error("conversion");
  Vec ci=t.nodes.front().C, vi=t.nodes.front().H, si=t.s;
  m.enter(Route::left,d.initial,d,176);
  if(t.s!=si||t.nodes.front().C!=ci||!t.derive||t.R.size()!=176*176||t.cap!=176)throw runtime_error("state");
  snapshot("C",ci); snapshot("s",si); snapshot("V",vi); snapshot("Z",t.R);
}
