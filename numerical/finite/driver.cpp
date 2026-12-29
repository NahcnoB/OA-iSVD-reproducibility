// Diagnostic driver for both variants of the archived OA implementation.
#include "perf_scope.hpp"
#include "update.hpp"
#include "pared.hpp"
#include <CommonCrypto/CommonDigest.h>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <sstream>
using namespace choose;

static uint64_t fingerprint(const State &out) {
    uint64_t h = 0xcbf29ce484222325ULL;
    for (const Vec *a : {&out.s, &out.U, &out.V}) {
        for (int j = 0; j <= 16; j++) {
            uint64_t bits;
            memcpy(&bits, a->data() + j*(a->size()-1)/16, 8);
            h = (h ^ bits)*1099511628211ULL;
        }
    }
    return h;
}

static string digest(initializer_list<const Vec *> parts) {
    CC_SHA256_CTX context;
    unsigned char bytes[CC_SHA256_DIGEST_LENGTH];
    if (!CC_SHA256_Init(&context)) throw runtime_error("init");
    for (const Vec *a : parts) {
        if (!CC_SHA256_Update(&context, a->data(), a->size()*sizeof(double)))
            throw runtime_error("update");
    }
    if (!CC_SHA256_Final(bytes, &context)) throw runtime_error("final");
    ostringstream out;
    for (unsigned char ch : bytes) out << hex << setfill('0') << setw(2) << unsigned(ch);
    return out.str();
}

int main(int argc, char **argv) try {
    if (argc != 3) throw runtime_error("case and input file required");
    static_assert(sizeof(double)==8);
    const string label = argv[1];
    const int periods[2][6] = {{1,8,2,1,16,4},{1,2,8,1,4,16}};
    int m = label[0]=='V' ? 8192 : 4260;
    nt = 1;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    singleblas();
    Data d(m, 32, 480, 1226, argv[2]);
    Machine model("plain");
    cout << setprecision(17)
         << "n,emit,route,kappa,repair,retry,dense,probe,q,lock,sketch,root_residual,spectrum,output\n";
    for (int j = 1; j <= 480; j++) {
        int n = j+32, q = periods[label.at(1)=='B'][(j-1)/80];
        bool emit = ((j-1)%80+1)%q == 0 || n == 512;
        Stats st; Extra extra;
        model.step(d.initial, d, j, 1226, q, st, extra);
        const Vec &s = model.spectrum();
        if (s.size()!=n || s.back()<=0. || !isfinite(st.kappa) || st.kappa!=s.front()/s.back())
            throw runtime_error("spectrum");
        if ((j%16 == 0) != bool(isfinite(st.sketch))) throw runtime_error("sample schedule");
        for (double v : s) if (!isfinite(v)) throw runtime_error("nonfinite singular value");
        uint64_t fp = 0;
        string output;
        if (emit) {
            State expanded;
            if (model.r != Route::direct) expanded = model.stack.expand();
            const State &y = model.r == Route::direct ? model.fixed : expanded;
            if (y.s != s || y.U.size()!=m*n || y.V.size()!=n*n) throw runtime_error("output");
            fp = fingerprint(y);
            output = digest({&y.s, &y.U, &y.V});
        }
        cout << n << ',' << emit << ',' << "DHR"[int(model.r)] << ',' << st.kappa
             << ',' << model.repairs << ',' << st.rootretry << ',' << (st.reason=="dense_core")
             << ',' << fp << ',' << q << ',' << model.lock << ',' << st.sketch
             << ',' << st.resid << ',' << digest({&s}) << ',' << output << '\n';
    }
    return cout ? 0 : 2;
} catch (const exception &e) { cerr << e.what() << endl; return 1; }
