#define main audit_main
#include "../tests/run.cpp"
#undef main
// For each row i, choose a power of two g_i such that |A_ij/g_i| <= 2^20.
// The high part has integer coefficients on this grid, so every dot product
// between two such rows uses at most 50 significant bits for n<=512.
// Low parts of U*diag(s) are formed from the original factors by fma.
void row_split(const Vec& X,int m,int n,const Vec* s,Vec& H,Vec& L){
 H.resize(m*n);L.resize(m*n);Vec units(m,0.);
 for(int j=0;j<n;j++)for(int i=0;i<m;i++)
   units[i]=max(units[i],abs(X[j*m+i]*(s?(*s)[j]:1.)));
 for(int i=0;i<m;i++){int e=0;frexp(units[i],&e);units[i]=ldexp(1.,e-20);}
 for(int j=0;j<n;j++)for(int i=0;i<m;i++){
   double a=X[j*m+i],b=s?(*s)[j]:1.;
   double count=nearbyint((a*b)/units[i]);
   if(!(abs(count)<=1048576.))throw runtime_error("split coefficient");
   H[j*m+i]=count*units[i];
   L[j*m+i]=fma(a,b,-H[j*m+i]);
 }
}
Vec split_residual(const Data& d,const Vec& H,const Vec& L,const Vec& W,int n){
 int m=d.N;
 Vec Wh,Wl,r(m*n);row_split(W,n,n,nullptr,Wh,Wl);
 // The leading dot products are exactly representable. Independent low products
 // follow the leading cancellation. No interval enclosure is claimed.
 gemm(m,n,n,H.data(),m,Wh.data(),n,r.data(),m,true);
 for(int i=0;i<m*n;i++)r[i]=d.x[i]-r[i];
 cblas_dgemm(CblasColMajor,CblasNoTrans,CblasTrans,m,n,n,-1.,L.data(),m,W.data(),n,1.,r.data(),m);
 cblas_dgemm(CblasColMajor,CblasNoTrans,CblasTrans,m,n,n,-1.,H.data(),m,Wl.data(),n,1.,r.data(),m);
 return r;
}
Vec gram(const Vec& w,int n){
 Vec g(n*n);
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
   double s=(i==j?-1.:0.),t=0.;
   for(int a=0;a<n;a++){
     double x=w[i*n+a],y=w[j*n+a],p=x*y,h=s+p,v=h-s;
     t+=((s-(h-v))+(p-v))+fma(x,y,-p);
     s=h;
   }
   g[j*n+i]=g[i*n+j]=s+t;
 }
 return g;
}
double dot(const Vec& X,const Vec& Y){return cblas_ddot(X.size(),X.data(),1,Y.data(),1);}

int main()try{
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 ofstream f("precision/gram.csv");
 f<<setprecision(17)<<"case,n,key,probe,binary64,compensated"<<endl;
 for(const auto& tag:{"P","V"}){
  Bench b(tag);
  for(char key:string("HRN")){
   Machine M=b.common;Data &d=b.d;
   if(key=='H')M.mode="flat";
   if(key=='N')control(M.stack.nodes[0].C,.5);
   for(int n=321;n<=512;n++){
    Stats st;Extra et;
    M.step(d.initial,d,n-32,seed,4,st,et);
    need(M.r==(key=='H'?Route::dual:Route::left),"path");
    if(n%4)continue;
    auto Y=M.stack.expand();
    auto row=[&](char k){
     f<<tag<<','<<n<<','<<k<<','<<fingerprint(Y)<<','<<orth(Y.V,n,n)<<','<<norm(gram(Y.V,n))<<endl;
    };
    row(key);
    if(key=='R'){control(Y.V,.5,n);row('O');}
   }
  }
 }
 return 0;
}catch(const exception&e){cerr<<"stop "<<e.what()<<endl;return 2;}
