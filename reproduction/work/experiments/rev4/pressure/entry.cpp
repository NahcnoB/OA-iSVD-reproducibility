// Follow the archived set-II schedule-1 path. Inspect copies only and never advance them.
#define main unused_original_main
#include "../../rev2/sham.cpp"
#undef main
using namespace diagtest;
void put(ofstream& f,const Vec& x){ if(!f.write((const char*)x.data(),8*x.size())) throw runtime_error("dump"); }
void put(ofstream& f,const Mat& a){ Vec x; for(auto z:a.a)x.push_back(z.x);put(f,x); }
void inspect(const Data& d, int n, const Stack& in){
 const int N=d.N;
 if(in.derive||in.nodes.size()!=1||in.s.size()!=n)throw runtime_error("not H");
 auto b=batch(d.x,N,n);
 Ref ref{Vec(n),Vec(b.U.begin(),b.U.begin()+6*N)};
 // Spatial references are DGESDD. The CFD spectral reference is separate.
 ifstream hp("../../../reference/sigma.csv");
 if(!hp)hp.open("../../cross/reference/sigma.csv");
 string header;getline(hp,header);
 for(int i=32;i<=n;i++)for(int j=1;j<=i;j++){
   int a,b;double x;char c,e;
   if(!(hp>>a>>c>>b>>e>>x)||a!=i||b!=j||!(x>0)||c!=','||e!=',')throw runtime_error("hp");
   if(i==n)ref.first[j-1]=x;
 }
 Mat V(in.nodes[0].H,n);
 for(string method:{"B","H","R","N"}){
   Stack t=in;
   if(method=="N")diagtest::refine(t.nodes[0].C,n);
   bool entry=(method=="N"||method=="R");
   if(entry)t.compress_right();
   State out=method=="B"?b:t.expand();
   Mat W(out.V,n),S=entry?yof(t,n).scale(t.s,true):W;
   Mat C(t.nodes[0].C,n),D=C.gram(), H=D.tr().scale(t.s).tr().scale(t.s,true);
   Mat A=entry?(Mat(t.R,n,t.cap)-C.scale(t.s)*V.tr()).tr()*C:Mat(n);
   auto GS=S.gram(),GW=W.gram(),E=W-S;
   auto e=check(d,out,&ref);
   ofstream f("tmp/"+to_string(n)+method+".bin",ios::binary);
   put(f,out.s);put(f,out.U);put(f,out.V);put(f,S);put(f,GS);put(f,GW);put(f,E);
   put(f,D);put(f,A.scale(t.s,true));put(f,t.nodes[0].C);put(f,entry?t.R:Vec(n*n));
   cout<<n<<','<<method<<','<<diagtest::probe(out)<<','<<e.ex<<','<<e.eu<<','<<e.ev<<','<<e.es<<','<<e.et<<','<<GS.frob()<<','<<GW.frob()<<','<<E.frob()<<','<<A.scale(t.s,true).frob()<<','<<(entry?(H+H.tr()+V.gram()).frob():GS.frob())<<endl;
 }
}
int main(){
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 int seed=1226;Data d(5700,32,168,seed,"../../cross/inputs/C.bin");
 Machine m("plain");
 auto c=perf_scope::sample();
 cout<<setprecision(17)<<"n,method,probe,x,u,v,s,top,dS,dW,round,j,pi"<<endl;
 for(int n=33;n<=200;n++){
   int q=n<=176?"12432314"[(n-33)/36]-48:3;
   Stats st;Extra et;m.step(d.initial,d,n-32,seed,q,st,et);
   if(n<80||n%20)continue;
   if(m.r!=Route::dual)throw runtime_error("path");
   inspect(d,n,m.stack);
 }
 return perf_scope::accept(c)?0:5;
}
