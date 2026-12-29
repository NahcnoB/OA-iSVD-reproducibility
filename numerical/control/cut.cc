#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <cstring>
using namespace choose;
void save(const string&file,const Vec&field) {
 ofstream f(file,ios::binary);f.write(reinterpret_cast<const char*>(field.data()),field.size()*8);
 if(!f) throw runtime_error("save");
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 singleblas();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);
 int N=5700,n=200,seed=1226;
 Data d(N,32,n-32,seed,argv[1]);

 for(int cut:{32,33,40,50,68,100,128,200}){
  Machine a("plain");
  for(int m=33;m<=n;m++){
   Stats st; Extra et;
   a.step(d.initial,d,m-32,seed,(m<=cut)?1:2,st,et);
   if(a.r!=((m<=cut)?Route::direct:Route::dual))throw runtime_error("unexpected route");
  }
  auto actual=cut==n?a.fixed:a.stack.expand();
  Vec factors=actual.s;
  for(auto*v:{&actual.U,&actual.V})factors.insert(factors.end(),v->begin(),v->end());
  save("D"+to_string(cut)+".bin",factors);
 }
}
