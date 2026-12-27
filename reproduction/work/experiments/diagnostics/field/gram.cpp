#include <cstdio>
#include <cassert>
#include <cmath>
#include <vector>
#include <string>
using namespace std;
int main(){
 constexpr int n=512;vector<double> w(n*n),g(n*n);
 for(string c:{"P","V"})for(char k:string("HRNZ")){
   string b="raw/"+c+k+"512";FILE*f=fopen((b+"W").c_str(),"rb");
   assert(f&&fread(w.data(),8,n*n,f)==n*n);fclose(f);
   for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
    double s=(i==j?-1.:0.),t=0.;
    for(int a=0;a<n;a++){
      double x=w[i*n+a],y=w[j*n+a],p=x*y,h=s+p,v=h-s;
      t+=((s-(h-v))+(p-v))+fma(x,y,-p);
      s=h;
    }
    g[j*n+i]=g[i*n+j]=s+t;
   }
   f=fopen((b+"G").c_str(),"wb");assert(f&&fwrite(g.data(),8,n*n,f)==n*n);fclose(f);
 }
}
