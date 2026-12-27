#pragma once
// Direct packing: no full copy of [U r/rho] or diag(V,1). For the
// right update diag(V,1)Q the final row is exactly the last row of Q.
namespace directload {
template<int rowsPerTile=128>
void compressed(const vector<Block>& blocks, const Vec& X, const Vec& border,
                Vec& out,int rows,int n,int nt,bool right){
 int m=n-1,ld=right?n:rows;
 out.resize(size_t(ld)*n);
 vector<const Block*> list;int rmax=1;
 for(auto& b:blocks){rmax=max(rmax,b.k);if(b.i==b.j&&b.h&&b.w)list.push_back(&b);}
 for(auto it=blocks.rbegin();it!=blocks.rend();++it)if(it->i!=it->j&&it->h>1&&it->w)list.push_back(&*it);
 const auto& last=blocks.back();if(last.i!=m||last.j||last.w!=n||last.h!=1)throw runtime_error("border");
 int jobs=(rows+rowsPerTile-1)/rowsPerTile;
 #pragma omp parallel num_threads(nt) if(nt>1)
 {
  auto prev=BLASGetThreading();singleblas();
  Vec tmp(rowsPerTile*rmax),src(rowsPerTile*m),dst(rowsPerTile*n);
  #pragma omp for schedule(dynamic,1)
  for(int tile=0;tile<jobs;tile++){
   auto offset=tile*rowsPerTile;int nb=min(rowsPerTile,rows-offset);
   for(int j=0;j<m;j++)copy_n(X.data()+offset+j*rows,nb,src.data()+j*rowsPerTile);
   for(auto ptr:list){
    const auto& b=*ptr;auto a=src.data()+b.i*rowsPerTile,c=dst.data()+b.j*rowsPerTile;
    if(b.k){
     gemm(nb,b.k,b.h,a,rowsPerTile,b.X.data(),b.h,tmp.data(),rowsPerTile);
     gemm(nb,b.w,b.k,tmp.data(),rowsPerTile,b.Y.data(),b.w,c,rowsPerTile,true,1.);
    }else gemm(nb,b.w,b.h,a,rowsPerTile,b.X.data(),b.h,c,rowsPerTile,false,b.i==b.j?0.:1.);
   }
   for(int j=0;j<n;j++){
    auto* __restrict dest=out.data()+offset+j*ld;
    const auto* __restrict x=dst.data()+j*rowsPerTile;
    if(right){copy_n(x,nb,dest);continue;}
    const auto* __restrict src=border.data()+offset;double c=last.X[j];
    #pragma omp simd
    for(int i=0;i<nb;i++)dest[i]=x[i]+c*src[i];
   }
  }
  BLASSetThreading(prev);
 }
 if(right)for(int j=0;j<n;j++)out[m+j*ld]=last.X[j];
}
void rotate(const Plan& l,const State&a,Vec& r,double rho,State&out,int N,int n,int nt,bool compress){
 int m=n-1;for(auto&v:r)v/=rho;
 if(compress){
  compressed(l.P,a.U,r,out.U,N,n,nt,false);
  compressed(l.Q,a.V,r,out.V,m,n,nt,true);
 }else{
  blas(true);out.U.resize(size_t(N)*n);out.V.resize(n*n);
  auto*P=l.P[0].X.data();auto*Q=l.Q[0].X.data();
  gemm(N,n,m,a.U.data(),N,P,n,out.U.data(),N);
  for(int j=0;j<n;j++)cblas_daxpy(N,P[j*n+m],r.data(),1,out.U.data()+j*N,1);
  gemm(m,n,m,a.V.data(),m,Q,n,out.V.data(),n);
  for(int j=0;j<n;j++)out.V[m+j*n]=Q[m+j*n];
 }
}
}
