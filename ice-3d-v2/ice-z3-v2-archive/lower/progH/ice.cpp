// Independent layer transfer-matrix code for the 3D ice rule (in-degree 3 of 6 on Z^3).
// State a in {0,1}^{PQ}: orientations of z-edges between consecutive layers (1 = points +z).
// T(a,b) = #orientations of in-plane edges (internal, wrap, dangling) with in-plane in-degree
//          of each site s equal to 2 - a_s + b_s.
// Tv is computed by an in-place site-by-site sweep: the vector is indexed by
// (config bits, frontier edge bits); processing site k replaces config bit b_k by a_k
// while summing over the orientations of the edges of site k.
//
// Build: g++ -O3 -march=native -fopenmp -o ice ice.cpp
// Usage:
//   ice dense TYPE P Q              -> prints the dense matrix (small n only), T(a,b) row a
//   ice solve TYPE P Q K tol maxit  -> power iteration (double) + exact Collatz-Wielandt
//   TYPE: A (x free, y free), B (x free, y periodic), T (x periodic, y periodic)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <omp.h>
#include <sys/time.h>

typedef unsigned __int128 u128;

static double now() { timeval t; gettimeofday(&t, 0); return t.tv_sec + 1e-6 * t.tv_usec; }

struct Geo { int W, H; bool xper, yper; int n, f; };

struct SiteOp {
    int m;            // number of local bits
    int sorted[4];    // index positions, ascending (for zero insertion)
    long off[16];     // index offset of local state j
    std::vector<int> st, old, coef;  // sparse rows: new j -> list (old, coef)
};

static int binom(int n, int k) {
    if (k < 0 || k > n) return 0;
    int r = 1; for (int i = 0; i < k; i++) r = r * (n - i) / (i + 1); return r;
}

// Build the local operator for site (x,y); ywx = orientation of the y-wrap edge of column x
// (1 = into (x,0)), used only if yper.
static SiteOp build_op(const Geo& g, int x, int y, int ywx) {
    SiteOp op;
    int k = y * g.W + x;
    bool hasxw = g.xper && (x == 0 || x == g.W - 1);
    op.m = hasxw ? 4 : 3;
    int pos[4] = { g.f + k, x, g.W, g.W + 1 };
    for (int j = 0; j < (1 << op.m); j++) {
        long o = 0; for (int i = 0; i < op.m; i++) if (j >> i & 1) o |= 1L << pos[i];
        op.off[j] = o;
    }
    for (int i = 0; i < op.m; i++) op.sorted[i] = pos[i];
    std::sort(op.sorted, op.sorted + op.m);
    int M = 1 << op.m;
    op.st.push_back(0);
    for (int nw = 0; nw < M; nw++) {
        int ak = nw & 1, dN = nw >> 1 & 1, hN = nw >> 2 & 1, xN = nw >> 3 & 1;
        for (int od = 0; od < M; od++) {
            int bk = od & 1, dO = od >> 1 & 1, hO = od >> 2 & 1, xO = od >> 3 & 1;
            if (y == 0 && dO) continue;
            if (x == 0 && hO) continue;
            if (hasxw && x == 0 && xO) continue;
            if (y == g.H - 1 && dN) continue;
            if (x == g.W - 1 && hN) continue;
            if (hasxw && x == g.W - 1 && xN) continue;
            int fixed = 0, nd = 0;
            // up
            if (y > 0) fixed += dO; else if (g.yper) fixed += ywx; else nd++;
            // left
            if (x > 0) fixed += hO; else if (g.xper) fixed += 1 - xN; else nd++;
            // right
            if (x < g.W - 1) fixed += 1 - hN; else if (g.xper) fixed += xO; else nd++;
            // down
            if (y < g.H - 1) fixed += 1 - dN; else if (g.yper) fixed += 1 - ywx; else nd++;
            int req = 2 - ak + bk;
            int c = binom(nd, req - fixed);
            if (c) { op.old.push_back(od); op.coef.push_back(c); }
        }
        op.st.push_back((int)op.old.size());
    }
    return op;
}

template <class T>
static void apply_site(T* buf, int N, const SiteOp& op) {
    long nb = 1L << (N - op.m);
    int M = 1 << op.m;
    #pragma omp parallel for schedule(static, 4096)
    for (long t = 0; t < nb; t++) {
        long idx = t;
        for (int i = 0; i < op.m; i++) {
            int p = op.sorted[i];
            idx = ((idx >> p) << (p + 1)) | (idx & ((1L << p) - 1));
        }
        T o[16]; bool any = false;
        for (int j = 0; j < M; j++) { o[j] = buf[idx + op.off[j]]; if (o[j] != 0) any = true; }
        if (!any) continue;
        for (int j = 0; j < M; j++) {
            T s = 0;
            for (int q = op.st[j]; q < op.st[j + 1]; q++) s += (T)op.coef[q] * o[op.old[q]];
            buf[idx + op.off[j]] = s;
        }
    }
}

struct Machine {
    Geo g; int N; int next;  // number of external y-wrap choices
    std::vector<std::vector<SiteOp>> ops;  // [ext][site]
    Machine(Geo gg) : g(gg) {
        g.n = g.W * g.H;
        g.f = g.W + 1 + (g.xper ? 1 : 0);
        N = g.n + g.f;
        next = g.yper ? (1 << g.W) : 1;
        ops.resize(next);
        for (int e = 0; e < next; e++)
            for (int y = 0; y < g.H; y++)
                for (int x = 0; x < g.W; x++)
                    ops[e].push_back(build_op(g, x, y, (e >> x) & 1));
    }
    // w = T v ; buf has 2^N entries
    template <class T, class V>
    void matvec(const V* v, T* w, T* buf) {
        long ns = 1L << g.n;
        for (long a = 0; a < ns; a++) w[a] = 0;
        for (int e = 0; e < next; e++) {
            long tot = 1L << N;
            #pragma omp parallel for schedule(static)
            for (long i = 0; i < tot; i++) buf[i] = 0;
            #pragma omp parallel for schedule(static)
            for (long b = 0; b < ns; b++) buf[b << g.f] = (T)v[b];
            for (int k = 0; k < g.n; k++) apply_site(buf, N, ops[e][k]);
            #pragma omp parallel for schedule(static)
            for (long a = 0; a < ns; a++) w[a] += buf[a << g.f];
        }
    }
};

static std::string u128str(u128 x) {
    if (x == 0) return "0";
    std::string s; while (x) { s += char('0' + (int)(x % 10)); x /= 10; }
    std::reverse(s.begin(), s.end()); return s;
}
// exact comparison of a*b vs c*d for u128 operands (256-bit products)
static void mul256(u128 a, u128 b, u128& hi, u128& lo) {
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64), b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    u128 p00 = (u128)a0 * b0, p01 = (u128)a0 * b1, p10 = (u128)a1 * b0, p11 = (u128)a1 * b1;
    u128 mid = (p00 >> 64) + (uint64_t)p01 + (uint64_t)p10;
    lo = (mid << 64) | (uint64_t)p00;
    hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
}
static int cmpprod(u128 a, u128 b, u128 c, u128 d) {  // sign(a*b - c*d)
    u128 h1, l1, h2, l2; mul256(a, b, h1, l1); mul256(c, d, h2, l2);
    if (h1 != h2) return h1 < h2 ? -1 : 1;
    if (l1 != l2) return l1 < l2 ? -1 : 1;
    return 0;
}
static int bits(u128 x) { int b = 0; while (x) { b++; x >>= 1; } return b; }

static Geo make_geo(char type, int P, int Q) {
    Geo g;
    if (type == 'A') { g.W = std::min(P, Q); g.H = std::max(P, Q); g.xper = false; g.yper = false; }
    else if (type == 'a') { g.W = P; g.H = Q; g.xper = false; g.yper = false; } // no transposition
    else if (type == 'B') { g.W = P; g.H = Q; g.xper = false; g.yper = true; }
    else if (type == 'T') { g.W = P; g.H = Q; g.xper = true; g.yper = true; }
    else { fprintf(stderr, "bad type\n"); exit(1); }
    return g;
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    std::string mode = argv[1]; char type = argv[2][0];
    int P = atoi(argv[3]), Q = atoi(argv[4]);
    Machine mc(make_geo(type, P, Q));
    long ns = 1L << mc.g.n, tot = 1L << mc.N;
    fprintf(stderr, "type %c P=%d Q=%d -> W=%d H=%d xper=%d yper=%d n=%d f=%d N=%d ext=%d threads=%d\n",
            type, P, Q, mc.g.W, mc.g.H, mc.g.xper, mc.g.yper, mc.g.n, mc.g.f, mc.N, mc.next, omp_get_max_threads());
    if (mode == "dense") {
        std::vector<u128> buf(tot), w(ns); std::vector<uint64_t> v(ns);
        std::vector<std::vector<u128>> Tm(ns, std::vector<u128>(ns));
        for (long b = 0; b < ns; b++) {
            std::fill(v.begin(), v.end(), 0); v[b] = 1;
            mc.matvec(v.data(), w.data(), buf.data());
            for (long a = 0; a < ns; a++) Tm[a][b] = w[a];
        }
        printf("%ld\n", ns);
        for (long a = 0; a < ns; a++) { for (long b = 0; b < ns; b++) printf("%s ", u128str(Tm[a][b]).c_str()); printf("\n"); }
        return 0;
    }
    if (mode == "power") {  // float only (validation of Tper), prints Rayleigh quotient and max ratio
        int maxit = atoi(argv[5]);
        std::vector<double> buf(tot), v(ns, 1.0), w(ns);
        double rq = 0;
        for (int it = 0; it < maxit; it++) {
            mc.matvec(v.data(), w.data(), buf.data());
            double num = 0, den = 0, mx = 0;
            for (long a = 0; a < ns; a++) { num += v[a] * w[a]; den += v[a] * v[a]; mx = std::max(mx, w[a]); }
            rq = num / den;
            for (long a = 0; a < ns; a++) v[a] = w[a] / mx;
            if (it % 10 == 9 || it == maxit - 1) fprintf(stderr, "it %d rayleigh %.15g\n", it + 1, rq);
        }
        printf("rayleigh %.15g\n", rq);
        return 0;
    }
    if (mode == "solve") {
        int K = atoi(argv[5]); double tol = atof(argv[6]); int maxit = atoi(argv[7]);
        double t0 = now();
        std::vector<double> v(ns, 1.0), w(ns);
        double lo = 0, hi = 0; int it;
        {
            std::vector<double> buf(tot);
            for (it = 1; it <= maxit; it++) {
                mc.matvec(v.data(), w.data(), buf.data());
                lo = 1e300; hi = 0; double mx = 0;
                for (long a = 0; a < ns; a++) { double r = w[a] / v[a]; lo = std::min(lo, r); hi = std::max(hi, r); mx = std::max(mx, w[a]); }
                for (long a = 0; a < ns; a++) v[a] = w[a] / mx;
                if (it % 5 == 0 || (hi - lo) / hi < tol)
                    fprintf(stderr, "it %d lo %.16g hi %.16g rel %.3g  (%.1fs)\n", it, lo, hi, (hi - lo) / hi, now() - t0);
                if ((hi - lo) / hi < tol) break;
            }
        }
        double tpow = now() - t0;
        // exact step
        double vmax = 0, vmin = 1e300;
        for (long a = 0; a < ns; a++) { vmax = std::max(vmax, v[a]); vmin = std::min(vmin, v[a]); }
        std::vector<uint64_t> vi(ns);
        double scale = std::ldexp(1.0, K) / vmax;
        for (long a = 0; a < ns; a++) { double x = std::floor(v[a] * scale + 0.5); vi[a] = x < 1 ? 1 : (uint64_t)x; }
        double t1 = now();
        std::vector<u128> wi(ns);
        {
            std::vector<u128> buf(tot);
            mc.matvec(vi.data(), wi.data(), buf.data());
        }
        double texact = now() - t1;
        // consistency check against double evaluation of the same integer vector (guards overflow)
        {
            std::vector<double> buf(tot), vd(ns), wd(ns);
            for (long a = 0; a < ns; a++) vd[a] = (double)vi[a];
            mc.matvec(vd.data(), wd.data(), buf.data());
            double maxrel = 0;
            for (long a = 0; a < ns; a++) maxrel = std::max(maxrel, std::fabs((double)wi[a] - wd[a]) / wd[a]);
            fprintf(stderr, "exact vs double max rel diff %.3g\n", maxrel);
            if (maxrel > 1e-9) { fprintf(stderr, "MISMATCH\n"); return 2; }
        }
        int bw = 0, bv = 0;
        for (long a = 0; a < ns; a++) { bw = std::max(bw, bits(wi[a])); bv = std::max(bv, bits((u128)vi[a])); }
        if (bv > 63 || bw > 126) { fprintf(stderr, "values too large (%d, %d bits)\n", bw, bv); return 3; }
        long amin = 0, amax = 0;
        for (long a = 1; a < ns; a++) {
            if (cmpprod(wi[a], (u128)vi[amin], wi[amin], (u128)vi[a]) < 0) amin = a;
            if (cmpprod(wi[a], (u128)vi[amax], wi[amax], (u128)vi[a]) > 0) amax = a;
        }
        printf("type %c P %d Q %d W %d H %d n %d\n", type, P, Q, mc.g.W, mc.g.H, mc.g.n);
        printf("iters %d float_lo %.17g float_hi %.17g\n", it, lo, hi);
        printf("K %d vmin_over_vmax %.6g bits_w %d bits_v %d\n", K, vmin / vmax, bw, bv);
        printf("L_num %s L_den %s argmin %ld\n", u128str(wi[amin]).c_str(), u128str((u128)vi[amin]).c_str(), amin);
        printf("U_num %s U_den %s argmax %ld\n", u128str(wi[amax]).c_str(), u128str((u128)vi[amax]).c_str(), amax);
        printf("time_power %.2f time_exact %.2f threads %d\n", tpow, texact, omp_get_max_threads());
        return 0;
    }
    return 1;
}
