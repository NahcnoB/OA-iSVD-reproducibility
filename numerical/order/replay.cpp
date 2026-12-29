// Set II uncorrected H -> R diagnostic on the assigned row orders.
// Reuse the published two-component record() on a copy of the H state.
#define main archived_entry_main
#include "physical.cpp"
#undef main
using namespace diagtest;

int main(int argc, char** argv) {
  if (argc != 3) throw runtime_error("Expected P and V input matrices");
  nt=1; omp_set_dynamic(0); omp_set_num_threads(1); singleblas();
  if (omp_get_max_threads()!=1 || BLASGetThreading()!=BLAS_THREADING_SINGLE_THREADED)
    throw runtime_error("single thread required");
  cout<<setprecision(17)<<"case,n,kappa,c,a,v,p,p0,d,j,e,rad"<<endl;
  cerr<<setprecision(17)<<"case,n,q,path,kappa,repairs,emit,probe"<<endl;
  const vector<string> schedule={"12432314","23143421","34214132","41321243"};
  const int expected[]={152,332,92,392};
  const int seed=1226;
  for(int i=0;i<2;++i) {
    const string id=i==0?"P":"V";
    const int N=i==0?4260:8192;
    Data data(N,32,480,seed,argv[i+1]);
    for(int k=0;k<4;++k) {
      Machine m("plain");
      const string tag=id+to_string(k+1);
      for(int n=33;n<=expected[k]+1;++n) {
        int q=schedule[k][(n-33)/60]-'0';
        if (m.r==Route::dual && q==4) {
          if (n!=expected[k]+1 || m.lock || m.decide(m.spectrum(),q)!=Route::left)
            throw runtime_error("unexpected conversion at "+tag);
          Stack copy=m.stack;
          record(tag,copy);
          break;
        }
        if(n>expected[k])throw runtime_error("missing conversion at "+tag);
        Stats stats; Extra extra;
        m.step(data.initial,data,n-32,seed,q,stats,extra);
        bool emit=((n-33)%60+1)%q==0;
        uint64_t h=emit?(m.r==Route::direct?probe(m.fixed):probe(m.stack.expand())):0;
        cerr<<tag<<','<<n<<','<<q<<','<<"DHR"[int(m.r)]<<','<<stats.kappa<<','<<m.repairs<<','<<emit<<','<<h<<'\n';
      }
    }
  }
}
