// Independent arithmetic for the full-order pressure maps.
// Reads the regenerated binary64 velocity and factors. Outputs row-major
// square roots of the reference and four error Gram matrices for each n.
#include <gmpxx.h>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <stdexcept>
#include <vector>

using namespace std;
using F = mpf_class;
using Z = mpz_class;
using Matrix = vector<vector<F>>;
const int m = 5700;

Matrix zeros(int n) { return Matrix(n, vector<F>(n)); }

vector<double> load(const string& name, int count) {
    ifstream f(name, ios::binary);
    vector<double> a(count);
    f.read(reinterpret_cast<char*>(a.data()), 8*count);
    assert(f.good());
    return a;
}

vector<Z> integral(const double* x, int count) {
    vector<Z> r(count);
    for (int i=0; i<count; ++i) {
        double t = ldexp(x[i], 128);
        assert(isfinite(t) && floor(t)==t);
        mpz_set_d(r[i].get_mpz_t(), t);
    }
    return r;
}

// Exact column products before the conversion to a 320-bit working precision.
Matrix gram(const vector<Z>& a, const vector<Z>& b, int n, bool symmetric=false) {
    Matrix c = zeros(n);
    for (int i=0; i<n; ++i) for (int j=0; j<(symmetric ? i+1 : n); ++j) {
        Z t = 0;
        for (int k=0; k<m; ++k)
            mpz_addmul(t.get_mpz_t(), a[i*m+k].get_mpz_t(), b[j*m+k].get_mpz_t());
        c[i][j] = F(t) >> 256;
        if (symmetric) c[j][i] = c[i][j];
    }
    return c;
}

Matrix product(const Matrix& a, const Matrix& b, bool transpose_b=false) {
    int n = a.size();
    Matrix c = zeros(n);
    for (int i=0; i<n; ++i) for (int k=0; k<n; ++k) for (int j=0; j<n; ++j)
        c[i][j] += a[i][k]*(transpose_b ? b[j][k] : b[k][j]);
    return c;
}

Matrix cholesky(const Matrix& g, int n) {
    Matrix l = zeros(n);
    for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
        F v = g[i][j];
        for (int k=0; k<j; ++k) v -= l[i][k]*l[j][k];
        if (i==j) {
            assert(v>0);
            l[i][i] = sqrt(v);
        } else l[i][j] = v/l[j][j];
    }
    return l;
}

void send(const Matrix& a) {
    for (auto& row : a) for (auto& x : row) {
        double v = x.get_d();
        if (fwrite(&v, 8, 1, stdout) != 1) throw runtime_error("output");
    }
    fflush(stdout);
}

int main(int argc, char** argv) {
    assert(argc==3 && sizeof(double)==8);
    mpf_set_default_prec(320);
    auto raw = load(argv[1], m*200);
    auto x = integral(raw.data(), m*200);
    auto g = gram(x, x, 200, true);
    for (int n=80; n<=200; n+=20) {
        auto l = cholesky(g, n);
        Matrix ht = zeros(n);
        for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
            F v = i==j ? 1 : 0;
            for (int k=j; k<i; ++k) v -= l[i][k]*ht[j][k];
            ht[j][i] = v/l[i][i];
        }
        // ht = L^{-T}, so ht ht^T = (X^T X)^{-1}.
        auto y = product(ht, ht, true);
        send(ht);
        Matrix a, b;
        string stem = string(argv[2]) + "/" + to_string(n);
        for (char method : string("BHRN")) {
            auto d = load(stem+method+".bin", n*(1+m+n));
            if (method != 'R') {
                auto u = integral(d.data()+n, m*n);
                a = gram(u, u, n, true);
                b = gram(u, x, n);
            } else {
                // R keeps the singular values and spatial modes of H.
                auto retained = load(stem+"H.bin", n*(1+m));
                for (int i=0; i<n*(1+m); ++i) assert(d[i]==retained[i]);
            }
            Matrix k = zeros(n);
            for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
                k[i][j] = F(d[n*(1+m)+i+j*n])/F(d[j]);
            auto c = product(product(k, a), k, true);
            auto t = product(product(k, b), y);
            for (int i=0; i<n; ++i) for (int j=0; j<n; ++j)
                c[i][j] += y[i][j]-t[i][j]-t[j][i];
            // For E = UK^T - XY, c = E^T E. Factor before rounding.
            send(cholesky(c, n));
        }
    }
}
