// Include the unmodified trial implementation to use the exact same prefix, decision and conversion.
#define main included_benchmark_main
#include "run.cpp"
#undef main

namespace entry320 {
void save(const string &name, const Vec &a) {
    ofstream f(name,ios::binary);
    f.write(reinterpret_cast<const char*>(a.data()),sizeof(double)*a.size());
    f.close();
    need(bool(f),"dump failed: "+name);
}
void run(const string &id,const string &dir){
    Bench bench(id);
    auto const& t=bench.common.stack;
    const string base=dir+"/"+id+"_";
    need(t.s.size()==nSplit && t.nodes.size()==1 && !t.derive,"prefix dimension or route");
    auto const &C=t.nodes.front().C;
    save(base+"B.bin",t.B);save(base+"C.bin",C);save(base+"V.bin",t.nodes.front().H);save(base+"s.bin",t.s);
    auto ref=bench.d.ref(nSplit);
    for(char key : string("HRNZ")){
        Machine branch=bench.common;
        if(key=='H')branch.mode="flat";
        if(key!='H'){
            for(int q : {4,12})need(branch.decide(branch.spectrum(),q)==Route::left,"not entering R");
            if(key=='N'||key=='Z')control(branch.stack.nodes.front().C,key=='N'?.5:1.);
            if(key=='N')save(base+"CN.bin",branch.stack.nodes.front().C);
            if(key=='Z')save(base+"CZbuild.bin",branch.stack.nodes.front().C);
            // This is precisely Machine::step's conversion before the first append.
            branch.enter(Route::left,bench.d.initial,bench.d,nSplit);
            if(key=='Z')branch.stack.nodes.front().C=C;
            need(branch.stack.cap==nSplit && branch.stack.R.size()==nSplit*nSplit,"wrong Z");
            need(branch.stack.B==t.B&&branch.spectrum()==t.s,"changed B or spectrum");
            save(base+key+".bin",branch.stack.R);
        }
        State out=branch.stack.expand();
        save(base+"W"+key+".bin",out.V);
        auto e=check(bench.d,out,&ref);
        cout<<id<<','<<key<<','<<nSplit<<','<<fingerprint(out)<<','<<e.ex<<','<<e.eu<<','<<e.ev<<','<<e.es<<','<<e.et<<endl;
        // Match all probes through the first q=12 request with the original audit.
        for(int n=nSplit+1;n<=nSplit+12;n++){
            Stats st;Extra et;
            branch.step(bench.d.initial,bench.d,n-32,seed,4,st,et);
            need(branch.r==(key=='H'?Route::dual:Route::left),"unexpected recovery");
            if(n%4==0){
                out=branch.stack.expand();
                cout<<id<<','<<key<<','<<n<<','<<fingerprint(out)<<",,,,,"<<endl;
            }
        }
    }
}
}
int main(int argc,char**argv)try {
    need(argc==2,"dump directory");
    perf_scope::prefer(); nt=1; omp_set_dynamic(0); omp_set_num_threads(1); singleblas();
    cout<<setprecision(17)<<"case,key,n,probe,x,u,v,s,top"<<endl;
    for(string id:{"P","V"})entry320::run(id,argv[1]);
    return 0;
} catch(const exception &e){cerr<<e.what()<<endl;return 1;}
