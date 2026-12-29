// Exact signed integer product of a scaled binary64 field and a 2^-180 coefficient matrix.
// Compute the residual after rounding each element once to nearest binary64.
#include <cmath>
#include <cstdlib>
#include <cassert>
#include <cstdio>
#include <vector>
#include <gmp.h>
#include <mpfr.h>
int main(int argc,char**argv){
  if(argc!=4)return 2;
  int n=200,m=std::atoi(argv[1]),b=std::atoi(argv[2]);
  std::vector<double>a(m*n),hi(m*n),lo(m*n);
  auto f=std::fopen(argv[3],"rb");assert(f&&fread(a.data(),8,m*n,f)==m*n);fclose(f);
  mpz_t *K=new mpz_t[n*n],*z=new mpz_t[n],s,r;
  mpz_inits(s,r,NULL);mpfr_t t;mpfr_init2(t,512);
  for(int i=0;i<n*n;i++){mpz_init(K[i]);assert(mpz_inp_str(K[i],stdin,10)>0);}
  for(int i=0;i<n;i++)mpz_init(z[i]);
  for(int i=0;i<m;i++){
    for(int k=0;k<n;k++){
      double x=ldexp(a[n*i+k],b); assert(std::trunc(x)==x);mpz_set_d(z[k],x);
    }
    for(int j=0;j<n;j++){
      mpz_set_ui(s,0);
      for(int k=0;k<n;k++)mpz_addmul(s,z[k],K[j*n+k]);
      assert(mpfr_set_z(t,s,MPFR_RNDN)==0);
      double h=mpfr_get_d(t,MPFR_RNDN);hi[n*i+j]=ldexp(h,-b-180);
      mpz_set_d(r,h);mpz_sub(s,s,r); assert(mpfr_set_z(t,s,MPFR_RNDN)==0);
      lo[n*i+j]=ldexp(mpfr_get_d(t,MPFR_RNDN),-b-180);
    }
  }
  assert(fwrite(hi.data(),8,m*n,stdout)==m*n);
  assert(fwrite(lo.data(),8,m*n,stdout)==m*n);
}
