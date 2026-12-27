from pathlib import Path
s=Path('sign/check.cpp').read_text().split('int main()try{')[0]
s+=r'''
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
'''
Path('precision/gram.cpp').write_text(s)
