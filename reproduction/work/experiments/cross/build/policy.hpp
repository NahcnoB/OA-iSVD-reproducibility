#pragma once
struct Policy {
 bool latch=false; string why="none";
 double last=0;
 void promote(const string& s){if(!latch){latch=true;why=s;}}
};
struct Stats{
 double total=0,prep=0,solve=0,plan=0,multiply=0,monitor=0,gpu=0,eta=0,resid=0,kappa=0,gap=0,sketch=NAN,work=0,cpu=0;
 int rank=0,used=0,tries=0,discard=0,rootretry=0;
 string path="-",reason="-";
};
// Four independent uniform columns sampled with replacement, each yields
// an unbiased estimator of ||M^T M-I||_F^2/n, before the square root.
double probe(const Vec& X,int r,int n,mt19937& g){
 const int b=4;Vec panel(r*b),gram(n*b);int js[b];
 for(int j=0;j<b;j++){
  int k=js[j]=uniform_int_distribution<int>(0,n-1)(g);
  copy_n(X.data()+r*k,r,panel.data()+r*j);
 }
 cblas_dgemm(CblasColMajor,CblasTrans,CblasNoTrans,n,b,r,1.,X.data(),r,panel.data(),r,0.,gram.data(),n);
 for(int j=0;j<b;j++)gram[js[j]+j*n]-=1.;
 return norm(gram)/sqrt(double(b));
}
// Spot-check pole-relative secular equation; no unshifted subtraction.
double residual(const Vec&s,const Vec&p,double rho,const Roots&z){
 int m=s.size(); double worst=0;
 for(int j:{0,5,m/4,m/2,3*m/4,m}){
  double f=1.,dn=1.;
  for(int i=0;i<=m;i++){
   double a=i==m?rho:p[i],d=i==m?0.:s[i]*s[i];
   double q=a*a/((z.anchor[j]-d)+z.delta[j]);
   f-=q;dn+=abs(q);
  }
  if(!isfinite(f/dn))return INFINITY;
  worst=max(worst,abs(f)/dn);
 }
 return worst;
}
bool rootsok(const Vec&s,const Roots& z){
 int m=s.size();
 if(z.t.size()!=m+1)return false;
 for(int j=0;j<=m;j++){
  if(!(z.t[j]>0.)||!isfinite(z.t[j])||!(z.c[j]>0.)||!isfinite(z.c[j]))return false;
  if(j>0&&(z.t[j]>s[j-1]*(1.+4.e-15)||z.t[j]>=z.t[j-1]))return false;
  if(j<m&&z.t[j]<s[j]*(1.-4.e-15))return false;
 }
 return true;
}
