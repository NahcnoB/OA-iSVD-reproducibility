// Replacement main for archive diagnostics/cfd/extract.cpp.
// Use the archived choices, spectral guard, monitor, and expand() unchanged.
const char *tag(Route r) {
 switch(r){
 case Route::direct:return "D"; case Route::dual:return "H";
 case Route::left:return "R"; default:throw runtime_error("unexpected route"); }
}
int main(int argc,char**argv){
 int n=32;string which="initialization";
 try {
  if(argc!=4)throw runtime_error("expected input.bin rows columns");
  perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
  const int seed=1226,N=stoi(argv[2]),M=stoi(argv[3]);
  if(M<33||M>200||N<M)throw runtime_error("schedule or shape");
  Data d(N,32,M-32,seed,argv[1]);Machine m("plain"),h("flat");
  ofstream trace("trace.csv"), checks("requests.csv"), spectra("spectra.csv");
  trace<<setprecision(17)<<"n,method,q,requested,prior,planned,actual,changes,repairs,lock,root_retry,dense_core,kappa_before,kappa_after,sketch,root_residual"<<endl;
  checks<<setprecision(17)<<"n,method,e_X,e_U,e_W,e_sub6_vs_dgesdd,max_rel_sigma_vs_dgesdd"<<endl;
  spectra<<setprecision(17)<<"n,mode,oa,explicit,batch"<<endl;
  for(n=33;n<=M;n++){
   int q=(n<=176)?"12432314"[(n-33)/36]-48:3;
   bool asked=(((n-33)%36+1)%q==0 || n==M);
   for(auto* current:{&m,&h}){
    which=current==&m?"oa":"explicit";
    const auto& s=current->began?current->spectrum():d.initial.s;
    double k=s.front()/s.back();
    auto planned=current->decide(s,q);
    auto before=current->began?tag(current->r):"init";
    Stats st; Extra et;
    current->step(d.initial,d,n-32,seed,q,st,et);
    const auto& post=current->spectrum();
    trace<<n<<','<<which<<','<<q<<','<<asked<<','<<before<<','<<tag(planned)<<','
         <<tag(current->r)<<','<<current->changes<<','<<current->repairs<<','<<current->lock
         <<','<<st.rootretry<<','<<(st.reason=="dense_core")<<','<<k<<','<<post.front()/post.back()
         <<','<<st.sketch<<','<<st.resid<<endl;
   }
   if(!asked)continue;
   which="diagnostics";
   auto ref=d.ref(n);
   for(auto* current:{&m,&h}){
    string id=current==&m?"oa":"explicit";
    State state=current->r==Route::direct?current->fixed:current->stack.expand();
    auto e=check(d,state,&ref);
    checks<<n<<','<<id<<','<<e.ex<<','<<e.eu<<','<<e.ev<<','<<e.et<<','<<e.es<<endl;
    if(n==M)save(id,state);
   }
   for(int i=0;i<n;i++)spectra<<n<<','<<i+1<<','<<m.spectrum()[i]<<','<<h.spectrum()[i]<<','<<ref.first[i]<<'\n';
  }
  if(!trace || !checks || !spectra)throw runtime_error("diagnostics write");
  save("batch",batch(d.x,N,M));return 0;
 }catch(const std::exception&e){
  cerr<<"failed at n="<<n<<" in "<<which<<": "<<e.what()<<endl;return 1;
 }
}
