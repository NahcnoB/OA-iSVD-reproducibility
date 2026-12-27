// Reproduce the two paths in manuscript Fig. 4, plus explicit H and batch controls.
#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <iomanip>
#include <cstring>
using namespace choose;
uint64_t probe(const State&x){
 uint64_t h=0xcbf29ce484222325ULL;
 for(const auto* a:{&x.s,&x.U,&x.V})for(int j=0;j<=16;j++){
 uint64_t k;double v=(*a)[j*(a->size()-1)/16];memcpy(&k,&v,8);h=(h^k)*1099511628211ULL;}return h;
}
void save(string label, const State&out){
 cout << label << " " << probe(out) << endl;
 ofstream dst(label+".bin",ios::binary);
 for(auto*q:{&out.s,&out.U,&out.V})dst.write((char*)q->data(),8*q->size());
 if(!dst)throw runtime_error("write");
}
int main(int argc,char**argv){
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 int seed=1226,N=5700,M=200;
 if(argc!=2)throw runtime_error("expected C.bin");
 Data d(N,32,M-32,seed,argv[1]);Machine m("plain"),h("flat");
 Stack cf;cf.init(d.initial,N,"rflat");cf.guard=false;
 for(int n=33;n<=M;n++){
   int q=(n<=176)?"12432314"[(n-33)/36]-48:3;
   Stats st;Extra et;m.step(d.initial,d,n-32,seed,q,st,et);
   Stats st2;Extra et2;cf.append(d.x.data()+size_t(n-1)*N,1,seed,st2,et2);
   Stats st3;Extra et3;h.step(d.initial,d,n-32,seed,q,st3,et3);
 }
 save("oa",m.stack.expand());save("forced",cf.expand());save("explicit",h.stack.expand());save("batch",batch(d.x,N,M));
}
