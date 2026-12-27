// run.py stages the checked headers and a validated snapshot file in a private directory.
// Reuse the archived monitor's output fingerprint. Its original main is never called.
#define main archived_monitor_main
#include "monitor.cpp"
#undef main
#include "checked.hpp"

static void check_spectrum(const Vec& s, int n) {
    ensure(s.size() == size_t(n) && is_sorted(s.rbegin(), s.rend()) &&
           all_of(s.begin(), s.end(), [](double x){ return isfinite(x) && x > 0.; }),
           "invalid spectrum");
}

static void check_factors(const State& y, int m, int n) {
    ensure(y.U.size() == size_t(m)*n && y.V.size() == size_t(n)*n, "factor size");
    for (const auto* a : {&y.U, &y.V})
        ensure(all_of(a->begin(), a->end(), [](double x){ return isfinite(x); }),
               "nonfinite factor");
}

static void check_guard() {
    ensure(finite_sample(2., 1.) == 2. && finite_sample(1., 2.) == 2., "Gram maximum");
    for (double x : {NAN, INFINITY, -INFINITY}) for (bool left : {false, true}) {
        try { finite_sample(left ? x : 0., left ? 0. : x); }
        catch (const runtime_error&) { continue; }
        throw runtime_error("nonfinite Gram sample accepted");
    }
}

int main(int argc, char** argv) try {
    ensure(argc == 5, "use run.py");
    const int m = stoi(argv[1]), n0 = stoi(argv[2]), last = stoi(argv[3]), q = stoi(argv[4]);
    const bool demo = q == -1;
    ensure(7 <= n0 && n0 < last && last <= m && (q >= 0 || (demo && n0 == 32 && last == 176)),
           "invalid dimensions or interval");
    if (demo) check_guard();
    nt = 1;
    omp_set_dynamic(0);
    omp_set_num_threads(1);
    singleblas();
    constexpr int seed = 1226;
    Data data(m, n0, last-n0, seed, "stream.bin");
    check_spectrum(data.initial.s, n0);
    check_factors(data.initial, m, n0);
    Machine oa("plain");
    cout << setprecision(17) << "n,q,request,path,probe,kappa,repair,locked\n";
    for (int j = 1; j <= last-n0; ++j) {
        const int n = n0+j;
        const int period = demo ? "124"[(j-1)/60]-'0' : q;
        const int offset = demo ? (j-1)%60+1 : j;
        const bool request = n == last || (period > 0 && offset%period == 0);
        Stats st;
        Extra et;
        oa.step(data.initial, data, j, seed, period, st, et);
        const Vec& s = oa.spectrum();
        check_spectrum(s, n);
        const double kappa = s.front()/s.back();
        ensure(isfinite(kappa), "nonfinite condition estimate");
        uint64_t fingerprint = 0;
        if (request) {
            State expanded;
            if (oa.r != Route::direct) expanded = oa.stack.expand();
            const State& y = oa.r == Route::direct ? oa.fixed : expanded;
            check_factors(y, m, n);
            ensure(y.s == s, "returned spectrum");
            // Consume y.U, y.s and y.V here while the output is valid.
            fingerprint = probe(y);
            if (demo && n == last) {
                auto ref = data.ref(n);
                Error e = check(data, y, &ref);
                ensure(e.ex <= 1.e-12 && e.eu <= 1.e-11 && e.ev <= 1.e-11 &&
                       e.es <= 1.e-10 && e.et <= 1.e-11, "final accuracy check");
                cerr << setprecision(6) << "Final e_X, e_U, e_V, e_sigma, e_6 = "
                     << e.ex << ", " << e.eu << ", " << e.ev << ", " << e.es << ", " << e.et << '\n';
            }
        }
        cout << n << ',' << period << ',' << request << ',' << "DHR"[int(oa.r)] << ','
             << fingerprint << ',' << kappa << ',' << oa.repairs << ',' << oa.lock << '\n';
    }
    return 0;
} catch (const exception& e) {
    cerr << e.what() << '\n';
    return 1;
}
