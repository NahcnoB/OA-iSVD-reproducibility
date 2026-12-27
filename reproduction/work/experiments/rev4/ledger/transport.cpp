#define main include_benchmark
#include "../../rev2/diagnose.cpp"
#undef main
using namespace diagtest;
ofstream data0;
void dump(const Mat&A){
 Vec y(A.a.size()); for(int i=0;i<y.size();i++)y[i]=A.a[i].x;
 data0.write((const char*)y.data(),8*y.size());if(!data0)throw runtime_error("disk");
}
int main(){
 perf_scope::prefer(); nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 int N=5700,seed=1226;
 Data d(N,32,168,seed,"../../cross/inputs/C.bin");
 Machine m("plain"); Stack&t=m.stack;
 Mat V(d.initial.V,32); t.init(d.initial,N,"rflat"); t.guard=false;t.bound=2e-12;
 Mat S=yof(t,32).scale(t.s,true),C(t.nodes.at(0).C,32);
 data0.open("tmp.bin",ios::binary);
 dump(S.gram());dump(V.gram());
 cout<<setprecision(17)<<"n,probe,delta,w,e,r,rl,rj,rp,splitcheck"<<endl;
 for(int n=33;n<=200;n++){
  Vec prev=t.s; Plan plan; save_rotation=&plan;Stats st;Extra et;
  t.append(d.x.data()+size_t(n-1)*N,1,seed,st,et);save_rotation=nullptr;
  if(!t.derive||int(seen_p.size())!=n-1||t.nodes.size()!=1)throw runtime_error("state");
  Mat Q(unwrap(plan.Q,n),n),P(unwrap(plan.P,n),n),K(n),rr(n),Z(t.R,n,t.cap),c(t.nodes.at(0).C,n);
  for(int i=0;i<n-1;i++){
    K.at(i,i)=prev[i]; K.at(i,n-1)=seen_p[i];
    dd a(seen_p[i]);for(int j=0;j<n-1;j++)a=a-C.at(j,i)*Z.at(j,n-1);
    rr.at(n-1,i)=a;
  }
  K.at(n-1,n-1)=Z.at(n-1,n-1);
  Mat L=K.tr()*P-Q.scale(t.s),J=c-C.pad(1)*P;
  Mat RL=(S.pad(1)*L).scale(t.s,true), RJ=(Z.tr()*J).scale(t.s,true), Rp=((rr*(-1))*P).scale(t.s,true);
  Mat Sp=(Z.tr()*c).scale(t.s,true),X=S.pad(1)*Q,R=Sp-X;
  State w=t.expand();Mat W(w.V,n),g=W.gram();
  double diff=(R-RL-RJ-Rp).frob();
  if(diff>1.e-22)throw runtime_error("split closure");
  cout<<n<<','<<probe(w)<<','<<g.frob()<<','<<Q.gram().frob()<<','<<(W-Sp).frob()<<','<<R.frob()<<','<<RL.frob()<<','<<RJ.frob()<<','<<Rp.frob()<<','<<diff<<endl;
  dump(Q);dump(Q.gram());dump(X);dump(RL);dump(RJ);dump(Rp);dump(Sp.gram());dump(g);
  S=std::move(Sp);C=std::move(c);
 }
}
