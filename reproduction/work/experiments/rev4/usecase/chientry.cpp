#define main unused_original_main
#include "../../rev2/sham.cpp"
#undef main
using namespace diagtest;
Vec fetch(string f,int n){
 Vec v(n);
 ifstream file(f+".bin",ios::binary);
 if(!file.read((char*)v.data(),8*n)||file.peek()!=EOF)throw runtime_error(f);
 return v;
}
void write0(string f,const Vec&v){
 ofstream file("tmp/"+f+".bin",ios::binary);
 if(!file.write((char*)v.data(),8*v.size()))throw runtime_error(f);
}
void write0(string f,const Mat&M){
 Vec y; y.reserve(M.a.size()); for(auto v:M.a)y.push_back(v.x);
 write0(f,y);
}
void calc(const string&name,const Vec&s,const Mat&C,const Mat&V,const Mat&Z,const Mat&W,bool only){
 const int n=s.size();Mat D=C.gram(),G=V.gram(),H=D.tr().scale(s).tr().scale(s,true);
 Mat S=(Z.tr()*C).scale(s,true);
 Mat L=only?(H*H)*(-1.):H;
 Mat A=S-(V+V*L);
 write0(name+"_D",D);write0(name+"_G",G);write0(name+"_V",V);write0(name+"_sv",s);write0(name+"_S",S);write0(name+"_W",W);
 write0(name+"_GS",S.gram());write0(name+"_GW",W.gram());write0(name+"_A",A);write0(name+"_E",W-S);
 cerr<<name<<" n="<<n<<endl;
}
void once(string name,Stack t){
 int n=t.s.size(); Mat C(t.nodes[0].C,n),V(t.nodes[0].H,n);
 t.compress_right();
 calc(name,t.s,C,V,Mat(t.R,n,t.cap),Mat(t.expand().V,n),false);
}
int main() {
 perf_scope::prefer(); nt=1; omp_set_dynamic(0); omp_set_num_threads(1);singleblas();
 cout<<"case,n,kind,probe"<<endl;
 for(string c:{"P","V"}){
  string b="../../rev3/independent/entry320/dumps/"+c+"_";
  auto f=[&](string v){return Mat(fetch(b+v,320*320),320);};
  for(string k:{"R","N","Z"})
   calc(c+"320"+k,fetch(b+"s",320),f(k=="N"?"CN":"C"),f("V"),f(k),f("W"+k),k=="Z");
 }
 for(string id:{"P","V"}){
  int seed=1226,N=id=="P"?4260:8192;
  Data d(N,32,480,seed,"../../cross/inputs/"+id+".bin");
  vector<string> sched={"12432314","23143421","34214132","41321243"};
  for(int k=1;k<=4;k++){
   Machine m("plain"),mc("plain");int start=0;
   string tag=id+to_string(k);
   for(int n=33;n<=512;n++){
    int q=sched[k-1][(n-33)/60]-48;
    if(m.r==Route::dual&&q==4){
     if(start)throw runtime_error("second transition");
     start=n-1;mc=m;
     once(tag+"R",m.stack);diagtest::refine(mc.stack.nodes[0].C,start);once(tag+"N",mc.stack);
    }
    Stats st;Extra et;m.step(d.initial,d,n-32,seed,q,st,et);
    if(!start)continue;
    Stats st2;Extra et2;mc.step(d.initial,d,n-32,seed,q,st2,et2);
    if((n-start)%4==0){
      if(m.r!=Route::left||mc.r!=Route::left)throw runtime_error("path");
      cout<<tag<<','<<n<<",base,"<<diagtest::probe(m.stack.expand())<<endl;
      cout<<tag<<','<<n<<",refined,"<<diagtest::probe(mc.stack.expand())<<endl;
    }
    if(n==start+60)break;
   }
  }
 }
}
