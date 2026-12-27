// Untimed schedule B replay using the original solver and R7 probe locations.
#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <iomanip>
#include <cstring>
using namespace choose;

static uint64_t fingerprint(const State& y) {
    uint64_t h=0xcbf29ce484222325ULL;
    for(auto a : {&y.s, &y.U, &y.V}) for(int i=0;i<=16;i++) {
        uint64_t bits;
        memcpy(&bits,a->data()+i*(a->size()-1)/16,8);
        h=(h^bits)*1099511628211ULL;
    }
    return h;
}
static int r99(const Vec& s) {
    double sum=0,p=0;
    for(double x:s) sum+=x*x;
    for(int i=0;i<(int)s.size();i++) {
        p+=s[i]*s[i];
        if(p>=.99*sum) return i+1;
    }
    throw runtime_error("invalid energy");
}
static void save_state(const State& y,const char* filename) {
    ofstream file(filename,ios::binary);
    file.exceptions(ios::badbit|ios::failbit);
    for(auto a:{&y.s,&y.U,&y.V}) file.write((const char*)a->data(),8*a->size());
    file.close();
}
int main() {
    nt=1; omp_set_dynamic(0); omp_set_num_threads(1); singleblas();
    Data d(4048,32,288,1226,"input.bin");
    cfg.sparse=4;
    Machine a("plain");
    int Q[4]={4,2,6,3};
    cout << setprecision(17) << "n,q,emit,route,repair,lock,probe,r99,batch99,x,u,v,s,top,gap\n";
    for(int j=1;j<=288;j++) {
        int n=32+j, q=Q[(j-1)/72];
        bool emit=(j%q)==0;
        Stats st; Extra et;
        a.step(d.initial,d,j,1226,q,st,et);
        auto b=batch(d.x,d.N,n);
        if(n==182) save_state(b,"batch.bin");
        b.U.resize(6*d.N);
        pair<Vec,Vec> ref{std::move(b.s),std::move(b.U)};
        Error e;
        uint64_t f=0;
        if(emit) {
            State expanded;
            if(a.r!=Route::direct) expanded=a.stack.expand();
            const auto& y=a.r==Route::direct?a.fixed:expanded;
            if(y.U.size()!=size_t(n)*d.N||y.s.size()!=n||y.V.size()!=n*n)
                throw runtime_error("shape");
            for(auto v:{&y.s,&y.U,&y.V}) for(double x:*v)
                if(!std::isfinite(x)) throw runtime_error("nonfinite");
            f=fingerprint(y);
            e=check(d,y,&ref);
            if(n==182) save_state(y,"oa.bin");
        }
        cout<<n<<','<<q<<','<<emit<<','<<"DHR"[int(a.r)]<<','<<a.repairs<<','<<a.lock
            <<','<<f<<','<<r99(a.spectrum())<<','<<r99(ref.first)<<','<<e.ex<<','<<e.eu
            <<','<<e.ev<<','<<e.es<<','<<e.et<<','<<e.gap<<'\n';
    }
}
