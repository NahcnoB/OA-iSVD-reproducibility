// Generate the requested DGESDD references for the diagnostic and QR drivers.
// Run from work/experiments/cross after the input matrices have been prepared.
#include "build/trial.cpp"
int main() try {
  nt=1;
  omp_set_dynamic(0);
  omp_set_num_threads(1);
  singleblas();
  for (const string id : {"P","V"}) {
    filesystem::create_directories("refs/"+id);
    Data data(id=="P"?4260:8192,32,480,1226,"inputs/"+id+".bin");
    for(int n=33;n<=512;++n){
      const int j=n-33;
      const int q="12432314"[j/60]-'0';
      // Schedule 1 and the four transition experiments.
      bool need=((j%60+1)%q==0);
      for(int start : {152,332,92,392})
        need=need||(n>start&&n<=start+60&&(n-start)%4==0);
      if(need) (void)load_ref(data,n,id);
    }
  }
  return 0;
} catch(const exception& e) {
  cerr<<e.what()<<endl;
  return 1;
}
