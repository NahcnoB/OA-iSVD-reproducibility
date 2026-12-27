#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <cstring>
#include <iomanip>
#include <filesystem>
using namespace choose;
static void ensure(bool v,const char *message){if(!v)throw runtime_error(message);}
static uint64_t probe(const State& y){
 uint64_t h=0xcbf29ce484222325ULL;
 for(auto a:{&y.s,&y.U,&y.V})for(int j=0;j<=16;++j){
  uint64_t k;memcpy(&k,a->data()+j*(a->size()-1)/16,8);
  h=(h^k)*1099511628211ULL;
 }
 return h;
}
int main(int argc,char** argv) try{
 ensure(argc==2,"use a case label");
 string key=argv[1],id=key.substr(0,1);
 const bool ca=key=="CA",c=id=="C";
 ensure((id=="P"||id=="V"||c)&&key.size()==2&&(ca||(key[1]>='1'&&key[1]<='4')),"unknown case");
 const int m=c?5700:id=="P"?4260:8192,last=c?200:512,seed=1226;
 const string periods[]={"12432314","23143421","34214132","41321243"};
 const int block=ca?80:c?36:60;
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 Data data(m,32,last-32,seed,"../../cross/inputs/"+id+".bin");
 // Restore missing DGESDD references in this directory only. Cylinder
 // references use the archived high precision stream in the Python pass.
 if(!c){
  filesystem::create_directories("tmp/"+id);
  for(int n=33;n<=last;++n){
   string path=id+"/"+to_string(n)+".bin";
   if(filesystem::exists("../../cross/refs/"+path)||filesystem::exists("tmp/"+path))continue;
   auto r=data.ref(n);ofstream out("tmp/"+path,ios::binary);
   for(auto v:{&r.first,&r.second})out.write((char*)v->data(),8*v->size());
   out.close();ensure(bool(out),"reference write");
  }
 }
 Machine a("plain");
 ofstream rows("tmp/"+key+".csv"),sv("tmp/"+key+".f64",ios::binary);
 rows<<setprecision(17)<<"case,n,q,request,path,probe,kappa,repair,locked\n";
 sv.write((const char*)data.initial.s.data(),8*32);
 const auto start=perf_scope::sample();
 for(int j=1;j<=last-32;++j){
  int n=32+j,b=(j-1)/block;
  int q=ca?"182"[b]-'0':c&&b==4?3:periods[key[1]-'1'][b]-'0';
  bool request=((j-1)%block+1)%q==0||n==last;
  Stats st;Extra et;State temp;
  a.step(data.initial,data,j,seed,q,st,et);
  const Vec& s=a.spectrum();
  ensure(s.size()==n,"missing singular values");
  sv.write((const char*)s.data(),8*n);
  uint64_t fp=0;
  if(request){
   if(a.r!=Route::direct)temp=a.stack.expand();
   const State& y=a.r==Route::direct?a.fixed:temp;
   ensure(y.s==s&&y.U.size()==size_t(m)*n&&y.V.size()==size_t(n)*n,"output");
   fp=probe(y);
  }
  rows<<key<<','<<n<<','<<q<<','<<request<<','<<"DHR"[int(a.r)]<<','<<fp<<','<<st.kappa<<','<<a.repairs<<','<<a.lock<<'\n';
 }
 bool accepted=perf_scope::accept(start);
 rows.close();sv.close();ensure(bool(rows)&&bool(sv),"write");
 return accepted?0:76;
}catch(const exception& e){cerr<<e.what()<<endl;return 1;}
