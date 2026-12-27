int main(){
 perf_scope::prefer();nt=1;omp_set_dynamic(0);omp_set_num_threads(1);singleblas();
 Data d(4260,32,608,1226,"extension.bin");Machine a("plain"),b("rflat");
 cout<<setprecision(17)<<"n,route,locked,repairs,emit,probe,hbefore,hafter,unrestricted_h,policy_delta,raw_delta,policy_x,raw_x,policy_sigma,raw_sigma,policy_left,raw_left,policy_top,raw_top"<<endl;
 for(int n=33;n<=640;n++){
  int j=n-32,q=n<=512?"12432314"[(n-33)/60]-48:4;
  Stats u,w;Extra e,f;
  a.step(d.initial,d,j,1226,q,u,e);
  if(n<512)continue;
  if(n==512){b=a;b.mode="rflat";}else b.step(d.initial,d,j,1226,q,w,f);
  auto t=a.stack.expand(),r=b.stack.expand();
  bool emit=n%4==0;Error k,l;
  if(emit){auto ref=d.ref(n);k=check(d,t,&ref);l=check(d,r,&ref);}
  double h=eps*sqrt(double(n));
  cout<<n<<','<<"DHR"[int(a.r)]<<','<<a.lock<<','<<a.repairs<<','<<emit<<','<<fingerprint(t)<<','<<h*u.kappa<<','<<h*t.s[0]/t.s.back()<<','<<h*r.s[0]/r.s.back()<<','<<orth(t.V,n,n)<<','<<orth(r.V,n,n)<<','<<k.ex<<','<<l.ex<<','<<k.es<<','<<l.es<<','<<k.eu<<','<<l.eu<<','<<k.et<<','<<l.et<<endl;
 }
}
