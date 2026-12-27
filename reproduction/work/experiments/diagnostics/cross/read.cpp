#define main archived_main
#include "run.cpp"
#undef main
void dump(const string& path,const Vec& d,size_t n){
 need(n<=d.size(),"length");
 ofstream f(path,ios::binary);
 f.write(reinterpret_cast<const char*>(d.data()),n*sizeof(double));
 f.close(); need(bool(f),"write");
}
int main(int argc,char**argv)try{
 need(argc==2,"directory");perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 cout<<"case,key,n,probe"<<endl;
 for(string id:{"P","V"}){
  Bench b(id);
  for(char k:string("HRNZ")){
   Machine m=b.common;
   if(k=='H')m.mode="flat";
   if(k!='H')need(m.decide(m.spectrum(),4)==Route::left,"unavailable");
   if(k=='N')control(m.stack.nodes[0].C,0.5);
   if(k=='Z'){auto C=m.stack.nodes[0].C;control(m.stack.nodes[0].C,1.);
    m.enter(Route::left,b.d.initial,b.d,nSplit);m.stack.nodes[0].C=std::move(C);}
   for(int n=321;n<=last;n++){
    Stats st; Extra et;
    m.step(b.d.initial,b.d,n-32,seed,4,st,et);
    if(m.r!=Route::left&&k!='H'&&n>=321)cerr<<id<<k<<" "<<n<<" switched"<<endl;
    if(n%4||!(n==324||n==512))continue;
    auto y=m.stack.expand();
    string stem=string(argv[1])+"/"+id+k+to_string(n);
    dump(stem+"S",y.s,n);dump(stem+"W",y.V,n*n);dump(stem+"U",y.U,b.N*(n==512?n:6));
    cout<<id<<','<<k<<','<<n<<','<<fingerprint(y)<<endl;
   }
  }
 }
 return 0;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
