// Minimal full-spectrum OA-iSVD example, with fixed D/H/R controls.
// Arguments: column-major binary64 input, rows, column count, method, comma-separated periods (one per append).
// The sample audit prints a compact diagnostic at each requested full output. Not a timer.
#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <iomanip>
#include <sstream>
#include <cstring>
using namespace choose;
uint64_t digest(const State&x){
 uint64_t h=0xcbf29ce484222325ULL;
 for(const auto* v:{&x.s,&x.U,&x.V})for(int j=0;j<=16;j++){
  uint64_t k;memcpy(&k,v->data()+j*(v->size()-1)/16,8);h=(h^k)*1099511628211ULL;
 }
 return h;
}
int main(int argc,char**argv)try{
 if(argc!=6)throw runtime_error("oa snapshots.bin m n OA|D|H|R q1,q2,... (period per append)");
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 int N=stoi(argv[2]),L=stoi(argv[3])-32;
 string key=argv[4],file=argv[1];
 if(L<1||N<L+32||file.find(".bin")==string::npos)throw runtime_error("shape or .bin suffix");
 map<string,string> mode{{"OA","plain"},{"D","fastfixed"},{"H","flat"},{"R","rflat"}};
 Data d(N,32,L,1226,file);Machine model(mode.at(key));
 istringstream list(argv[5]);string field;
 int prev=-1,offset=0;
 cout<<setprecision(17)<<"n,state,indicator,gram,probe"<<endl;
 for(int j=1;j<=L;j++){
  if(!getline(list,field,','))throw runtime_error("period missing");
  int q=stoi(field);if(q<0)throw runtime_error("negative period");
  if(q!=prev){offset=0;prev=q;}++offset;
  Stats st;Extra et;model.step(d.initial,d,j,1226,q,st,et);
  if((q&&offset%q==0)||j==L){
   State y=model.r==Route::direct?model.fixed:model.stack.expand();int n=j+32;
   // y.U, y.s and y.V now hold all n triplets.
   cout<<n<<','<<"DHR"[int(model.r)]<<','<<eps*sqrt(n)*st.kappa<<','<<orth(y.V,n,n)<<','<<digest(y)<<endl;
  }
 }
 if(getline(list,field,','))throw runtime_error("unexpected periods");
}catch(const exception&e){cerr<<e.what()<<endl;return 1;}
