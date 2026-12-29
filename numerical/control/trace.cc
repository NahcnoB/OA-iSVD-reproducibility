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
 for(int id:{0,1}){
  Machine a(id?"flat":"plain");int m0=id?32:68;
  string prefix=id?"H":"OA";
  State b=d.initial;
  for(int m=33;m<=n;m++){
   int q=(m<=176)?"12432314"[(m-33)/36]-48:3;
   Stats st;Extra et;a.step(d.initial,d,m-32,seed,q,st,et);
   if(m<=m0){if(a.r!=Route::direct)throw runtime_error("D");if(m==m0)b=a.fixed;}
   else if(a.r!=Route::dual)throw runtime_error("H");
  }
  auto actual=a.stack.expand();
  Vec factors=actual.s;
  for(auto*v:{&actual.U,&actual.V})factors.insert(factors.end(),v->begin(),v->end());
  save(prefix+"_check.bin",factors);
  save(prefix+"_basis.bin",a.stack.B);save(prefix+"_ss.bin",b.s);save(prefix+"_vv.bin",b.V);
  // Recreate H's projected coordinate columns with the same input and two projection passes.
  Vec Z(n*n),B=b.U;
  for(int j=0;j<m0;j++)for(int i=0;i<m0;i++)Z[i+j*n]=b.s[i]*b.V[j+i*m0];
  for(int m=m0;m<n;m++){
   Vec x(d.x.data()+m*N,d.x.data()+(m+1)*N),p(m),h(m);
   for(auto*y:{&p,&h}){
    cblas_dgemv(CblasColMajor,CblasTrans,N,m,1.,B.data(),N,x.data(),1,0.,y->data(),1);
    cblas_dgemv(CblasColMajor,CblasNoTrans,N,m,-1.,B.data(),N,y->data(),1,1.,x.data(),1);
   }
   axpy(1.,h,p);double rho=norm(x);copy_n(p.data(),m,Z.data()+m*n);Z[m*n+m]=rho;
   for(auto&v:x)v/=rho;
   B.insert(B.end(),x.begin(),x.end());
  }
  if(B!=a.stack.B)throw runtime_error("basis replay");
  save(prefix+"_coordinates.bin",Z);
  cout<<prefix<<" confirmed "<<m0<<" initial columns + "<<n-m0<<" projected appends"<<endl;
 }
}
