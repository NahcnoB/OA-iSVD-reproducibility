#pragma once
// C and H are square rotations on the coordinate prefix 0..end-1.
// C includes no initial U0 (it lives in B), H includes V0 in the oldest node.
namespace treepod {
struct Node{int end=0,len=0;Vec C,H;};
struct Extra{double cgs=0,project=0,leaf=0,fold=0,output=0,sketch=0;int merges=0,count=0;long long stateBytes=0;};
void multiply(int rows,int cols,int k,const double*A,const double*B,int ldb,double*D,int ldd){
 if(nt==1||rows<256){
  gemm(rows,cols,k,A,rows,B,ldb,D,ldd);return;
 }
 #pragma omp parallel for schedule(static) num_threads(nt)
 for(int t=0;t<nt;t++){
  int i=rows*t/nt,r=rows*(t+1)/nt-i;
  auto prev=BLASGetThreading();singleblas();
  gemm(r,cols,k,A+i,rows,B,ldb,D+i,ldd);BLASSetThreading(prev);
 }
}
Node combine(const Node& l,const Node& r){
 const int m=l.end,n=r.end;
 if(m+r.len!=n)throw runtime_error("chronology");
 Node o{n,l.len+r.len};
 for(int which=0;which<(l.H.empty()?1:2);which++){
  const Vec&A=which?l.H:l.C;const Vec&X=which?r.H:r.C;
  Vec&Y=which?o.H:o.C;Y.resize(size_t(n)*n);
  multiply(m,n,m,A.data(),X.data(),n,Y.data(),n);
  for(int j=0;j<n;j++)copy_n(X.data()+m+j*n,n-m,Y.data()+m+j*n);
 }
 return o;
}
Vec unwrap(const vector<Block>&blocks,int n){
 Vec a(n*n);
 for(const auto&b:blocks){
  if(b.k)gemm(b.h,b.w,b.k,b.X.data(),b.h,b.Y.data(),b.w,a.data()+b.i+n*b.j,n,true);
  else for(int j=0;j<b.w;j++)copy_n(b.X.data()+b.h*j,b.h,a.data()+b.i+(b.j+j)*n);
 }
 return a;
}
struct Stack{
 int N=0,m0=0,block=0;bool two=false;
 Vec B,s;vector<Node> nodes;
 // Optional control: maintain X=B R, V=R^T C / s. R is square, padded as it grows.
 Vec R; int cap=0; bool derive=false;
 Vec anchor;double scale0=0.;
 bool guard=false; double bound=0.; int rebuilt=0;
 // Recover the complete current core from coordinates, never from a stale H.
 void recover(){
  int n=s.size();Vec X(n*n);
  for(int j=0;j<n;j++)copy_n(R.data()+j*cap,n,X.data()+j*n);
  State d=batch(X,n,n);singleblas();s=std::move(d.s);
  nodes.front().C=std::move(d.U);nodes.front().H=std::move(d.V);
  Vec().swap(R);cap=0;derive=false;rebuilt++;
 }
 // For a new period with low risk, initialize the coordinates from both cores.
 void compress_right(){
  Node&t=nodes.front();const int n=s.size();
  Vec temp=t.C;
  for(int j=0;j<n;j++)cblas_dscal(n,s[j],temp.data()+j*n,1);
  cap=n;R.resize(n*n);gemm(n,n,n,temp.data(),n,t.H.data(),n,R.data(),n,true);
  Vec().swap(t.H);derive=true;
 }
 // Use a fixed difference anchor to compute a more accurate noncentered QR.
 void start_strong(const double*X,int rows,int cols){
   N=rows;m0=cols;anchor.assign(X,X+N);scale0=norm(anchor);
   if(!(scale0>0))throw runtime_error("zero anchor");
   B=anchor;for(auto&v:B)v/=scale0;
   Vec core(cols*cols);core[0]=scale0;
   for(int j=1;j<cols;j++){
    Vec w(N),a(j),h(j);
    for(int i=0;i<N;i++)w[i]=X[i+j*N]-anchor[i];
    for(auto*t:{&a,&h}){
     cblas_dgemv(CblasColMajor,CblasTrans,N,j,1.,B.data(),N,w.data(),1,0.,t->data(),1);
     cblas_dgemv(CblasColMajor,CblasNoTrans,N,j,-1.,B.data(),N,t->data(),1,1.,w.data(),1);
    }
    axpy(1.,h,a);a[0]+=scale0;double rho=norm(w);
    if(!(rho>0))throw runtime_error("dependent start");
    copy_n(a.data(),j,core.data()+j*cols);core[j+j*cols]=rho;
    for(double x:w)B.push_back(x/rho);
   }
   State q=batch(core,cols,cols);s=std::move(q.s);singleblas();
   nodes.push_back(Node{cols,0,std::move(q.U),std::move(q.V)});
 }

 void appendR(const Vec&a,double rho){
   const int m=a.size(),n=m+1;
   if(n>cap){
     Vec t(size_t(2*cap)*(2*cap));
     for(int j=0;j<m;j++)copy_n(R.data()+j*cap,m,t.data()+2*j*cap);
     cap*=2; R=std::move(t);
   }
   copy_n(a.data(),m,R.data()+m*cap);R[m*cap+m]=rho;
 }
 void rightact(Vec& q,int cols,bool trans)const{
   int n=s.size();
   auto scale=[&](){for(int j=0;j<cols;j++)for(int i=0;i<n;i++)q[i+j*n]/=s[i];};
   if(!trans){scale();act(q,cols,false,false);}
   Vec tmp(n*cols);
   cblas_dgemm(CblasColMajor,trans?CblasNoTrans:CblasTrans,CblasNoTrans,n,cols,n,1.,R.data(),cap,q.data(),n,0.,tmp.data(),n);
   q.swap(tmp);
   if(trans){act(q,cols,true,false);scale();}
 }

 void init(const State& a,int rows,string name){
  N=rows;m0=a.s.size();B=a.U;s=a.s;
  if(name[0]=='r'){
   name=name.substr(1);derive=true;cap=m0;R.resize(size_t(m0)*m0);
   for(int j=0;j<m0;j++)for(int i=0;i<m0;i++)R[i+j*m0]=s[i]*a.V[j+i*m0];
  }
  if(name=="flat")block=0;
  else if(name.substr(0,3)=="bin")block=stoi(name.substr(3));
  else if(name.substr(0,3)=="two")two=true,block=stoi(name.substr(3));
  else throw runtime_error(name);
  nodes.push_back(Node{m0,0,Vec(m0*m0),derive?Vec{}:a.V});
  for(int j=0;j<m0;j++)nodes[0].C[j+j*m0]=1.;
 }
 void act(Vec&x,int cols,bool trans,bool right)const{
  int n=s.size();Vec tmp(n*cols);
  for(size_t j=0;j<nodes.size();j++){
   const Node&t=nodes[trans?j:nodes.size()-1-j];
   const auto&A=right?t.H:t.C;int k=t.end;
   if(cols==1)cblas_dgemv(CblasColMajor,trans?CblasTrans:CblasNoTrans,k,k,1.,A.data(),k,x.data(),1,0.,tmp.data(),1);
   else cblas_dgemm(CblasColMajor,trans?CblasTrans:CblasNoTrans,CblasNoTrans,k,cols,k,1.,A.data(),k,x.data(),n,0.,tmp.data(),n);
   for(int h=0;h<cols;h++)copy_n(tmp.data()+h*n,k,x.data()+h*n);
  }
 }
 double audit(bool right,mt19937&gen)const{
  int n=s.size(),idx[4];Vec q(n*4);
  for(int j=0;j<4;j++){
   idx[j]=uniform_int_distribution<int>(0,n-1)(gen);
   if(guard&&derive&&right&&j==3)idx[j]=n-1; q[idx[j]+j*n]=1.;
  }
  if(right&&derive)rightact(q,4,false);else act(q,4,false,right);
  if(!right){
   Vec v(N*4);gemm(N,4,n,B.data(),N,q.data(),n,v.data(),N);
   cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,n,4,N,1.,B.data(),N,v.data(),N,0.,q.data(),n);
  }
  if(right&&derive)rightact(q,4,true);else act(q,4,true,right);
  for(int j=0;j<4;j++)q[idx[j]+j*n]-=1.;
  return norm(q)*.5;
 }
 // Only read the frontier. No refit or recovery from the snapshot matrix.
 State expand()const{
  singleblas();const int n=s.size();State a;a.s=s;
  Node temp;const Node*t=&nodes.front();
  for(size_t j=1;j<nodes.size();j++){temp=combine(*t,nodes[j]);t=&temp;}
  a.U.resize(size_t(N)*n);
  multiply(N,n,n,B.data(),t->C.data(),n,a.U.data(),N);
  if(derive){
   a.V.resize(size_t(n)*n);
   cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,n,n,n,1.,R.data(),cap,t->C.data(),n,0.,a.V.data(),n);
   for(int j=0;j<n;j++)cblas_dscal(n,1./s[j],a.V.data()+j*n,1);
  }else if(t==&temp)a.V=std::move(temp.H);else a.V=t->H;
  return a;
 }
 void append(const double*w,int j,int seed,Stats&st,Extra&et){
  int m=s.size(),n=m+1;singleblas();double ts=now();
  Vec a(m),corr(m),r(w,w+N);
  auto proj=[&](Vec&coef){
   cblas_dgemv(CblasColMajor,CblasTrans,N,m,1.,B.data(),N,r.data(),1,0.,coef.data(),1);
   cblas_dgemv(CblasColMajor,CblasNoTrans,N,m,-1.,B.data(),N,coef.data(),1,1.,r.data(),1);
  };
  if(!anchor.empty())for(int i=0;i<N;i++)r[i]-=anchor[i];
  proj(a);proj(corr);axpy(1.,corr,a);
  if(!anchor.empty())a[0]+=scale0;
  double rho=norm(r);if(!(rho>0.))throw runtime_error("dependent input");
  for(auto&v:r)v/=rho;
  B.insert(B.end(),r.begin(),r.end());
  double tc=now();et.cgs=tc-ts;
  if(derive)appendR(a,rho);act(a,1,true,false);const Vec&p=a;
  double tp=now();et.project=tp-tc;st.prep=tp-ts;st.eta=rho/cblas_dnrm2(N,w,1);
  Roots z;
  Plan l;
  const bool dense_repair=inactive_or_repeated(s,p);
  if(dense_repair){
   z.t=dense_core_plan(s,p,rho,l);
   st.reason="dense_core";
  }else{
  try{z=solve_roots(s,p,rho,nt);}catch(const runtime_error&){}
  if(!rootsok(s,z)||residual(s,p,rho,z)>1.e-11){
    st.rootretry++;z=solve_lasd(s,p,rho,nt);
    if(!rootsok(s,z)||residual(s,p,rho,z)>1.e-11)throw runtime_error("invalid roots");
  }
  st.resid=residual(s,p,rho,z);
  }
  st.kappa=z.t[0]/z.t.back();st.gap=(z.t[5]-z.t[6])/z.t[5];
  double tg=now();st.solve=tg-tp;
  if(!dense_repair)build(l,s,p,rho,z,nt,1e-16,128,false,false);
  st.rank=l.peak;st.used=l.nlow;st.work=(l.workP+l.workQ)/(2.*n*n);
  double tl=now();st.plan=tl-tg;
  if(!block||nodes.back().len<block){
   auto&old=nodes.back();Node next{n,old.len+1};
   directload::compressed(l.P,old.C,r,next.C,m,n,nt,true);
   if(!derive)directload::compressed(l.Q,old.H,r,next.H,m,n,nt,true);
   old=std::move(next);
  }else{
   nodes.push_back(Node{n,1,unwrap(l.P,n),derive?Vec{}:unwrap(l.Q,n)});
  }
  if(save_rotation)*save_rotation=std::move(l);
  double tf=now();et.leaf=tf-tl;
  if(block&&nodes.back().len==block){
   while(nodes.size()>1){
    auto &last=nodes.back(),&prev=nodes[nodes.size()-2];
    if(!two&&last.len!=prev.len)break;
    prev=combine(prev,last);nodes.pop_back();et.merges++;
   }
  }
  s=std::move(z.t);
  if(derive&&guard&&st.kappa*numeric_limits<double>::epsilon()*sqrt(double(n))>bound)recover();
  int pos=m0;
  for(const auto& b:nodes){
   pos+=b.len;
   if(b.end!=pos||b.C.size()!=size_t(pos)*pos||b.H.size()!=(derive?0:b.C.size()))throw runtime_error("missing rotations");
   et.stateBytes+=8*(b.C.size()+b.H.size());
  }
  et.stateBytes+=8*(B.size()+s.size()+R.size()+anchor.size());
  if(pos!=n||B.size()!=size_t(N)*n)throw runtime_error("state shape");
  et.count=nodes.size();et.fold=now()-tf;st.multiply=et.fold+et.leaf;
  if(j%16==0){
   double tm=now();singleblas();mt19937 gen(seed*97+j);
   double left=audit(false,gen),right=audit(true,gen);st.sketch=max(left,right);
   if(guard&&derive&&(!isfinite(st.sketch)||st.sketch>2.5e-12)){
    recover();st.sketch=max(audit(true,gen),audit(false,gen));
   }
   if(!isfinite(st.sketch)||st.sketch>1.e-11)throw runtime_error("Gram alarm");
   st.monitor=now()-tm;
  }
  if(!isfinite(norm(s)))throw runtime_error("nonfinite");
 }
};
}
