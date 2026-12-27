#include "mat.hpp"
int main(){
 const Mat C("C"),V("V"),Z("Z");
 const Vec s=raw("s",n);
 const Mat Dc=C.defect(),Dv=V.defect(),H=Dc.t().scale(s).t().scale(s,true),P=H+H.t();
 const Mat S=(Z.t()*C).scale(s,true);
 const Mat J=Z-C.scale(s)*V.t();
 const Mat A=(J.t()*C).scale(s,true);
 const double j=A.norm(),v=Dv.norm(),a=H.norm(),pi=(Dv+P).norm(),d=S.defect().norm(),p=P.norm();
 const double err_gram=(S.defect()-(Dv+P)).norm(),err_factor=(S-(V+V*H+A)).norm();
 const double bound=a*a+(2*a+a*a)*v+2*sqrt(1+v)*(1+a)*j+j*j;
 const double unw=(Dv+Dc+Dc).norm(),unal=hypot(v,p),cosine=P.inner(Dv).hi/(p*v);
 DD rhs=Dc.inner(Dc)*DD(4.);
 for(int i=0;i<n;i++)for(int k=i+1;k<n;k++){
  const DD term=(DD(s[i])/s[k]-DD(s[k])/s[i])*Dc(i,k);
  rhs=rhs+term*term*DD(2.);
 }
 const double eq22=abs((rhs-P.inner(P)).hi)/rhs.hi;
 if(!(abs(pi-d)<=bound&&err_gram<=bound&&err_factor<1e-26&&eq22<1e-24))throw runtime_error("bound or pairs or closure");
 cout<<setprecision(17)<<"measure,value\n";
 auto emit=[&](string id,double val){cout<<id<<','<<val<<'\n';};
 emit("kappa",s.front()/s.back());emit("v",v);emit("normDC",Dc.norm());emit("p",p);emit("alpha",a);
 emit("cos",cosine);emit("pi",pi);emit("dSin",d);emit("unweighted",unw);emit("unaligned",unal);
 emit("full_absrel_pct",100*abs(pi/d-1));emit("unweighted_absrel_pct",100*abs(unw/d-1));emit("unaligned_absrel_pct",100*abs(unal/d-1));
 emit("jZ",j);emit("radius",bound);emit("lower",pi-bound);emit("upper",pi+bound);emit("gram_Remainder",err_gram);emit("eq22_relative",eq22);emit("closure",err_factor);
}
