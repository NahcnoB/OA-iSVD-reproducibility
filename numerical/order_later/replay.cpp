// Diagnostic adaptation of archived rev3/tests/run.cpp. Generate all 4 branches
// at q=4 only. No batch comparator or timing. Record sampled output probes.
#define main unused_archived_main
#include "run.cpp"
#undef main

void replay(Bench& b, char type) {
    constexpr int q = 4;
    Machine m = b.common;
    if (type == 'H') m.mode = "flat";
    bool allow = m.decide(m.spectrum(),q) == Route::left;
    if (type == 'N' && allow) control(m.stack.nodes[0].C,0.5);
    if (type == 'Z' && allow) {
        auto C = m.stack.nodes[0].C;
        control(m.stack.nodes[0].C,1.);
        m.enter(Route::left,b.d.initial,b.d,nSplit);
        m.stack.nodes[0].C=std::move(C);
    }
    int nR=0, nH=0, repairs=0;
    double hmax=0;
    for (int n=nSplit+1;n<=last;++n) {
        Stats st;
        Extra et;
        m.step(b.d.initial,b.d,n-32,seed,q,st,et);
        nR += m.r == Route::left;
        nH += m.r == Route::dual;
        repairs += m.repairs;
        need(nR+nH==n-nSplit,"Unexpected route");
        double h = eps*sqrt(n)*m.spectrum().front()/m.spectrum().back();
        need(isfinite(h),"Nonfinite spectral indicator");
        hmax = max(hmax,h);
        if ((n-nSplit)%q) continue;
        auto y=m.stack.expand();
        uint64_t probe=fingerprint(y);
        double v=orth(y.V,n,n);
        need(isfinite(v) && v>0 && y.V.size()==size_t(n)*n,"Temporal defect");
        cout << b.id << ',' << type << ',' << n << ',' << "DHR"[int(m.r)] << ',' << h << ','
             << probe << ',' << v << ',' << nR << ',' << nH << ',' << repairs << ',' << hmax
             << ',' << allow << '\n';
    }
    cout.flush();
}

int main() try {
    nt=1;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    singleblas();
    need(omp_get_max_threads()==1,"OMP thread count");
    need(BLASGetThreading()==BLAS_THREADING_SINGLE_THREADED,"BLAS thread count");
    cout<<setprecision(17)<<"case,key,n,path,h,probe,v,nR,nH,repairs,hmax,allow\n";
    for (string tag:{"P","V"}) {
        Bench b(tag);
        for (char k:string("RNHZ")) replay(b,k);
    }
    return 0;
} catch (const exception& e) {
    cerr<<e.what()<<endl;
    return 2;
}
