/* check4/gsolve.c -- float64 numerics on the chain DAG written by gbuild.
 * Nothing here is part of the proof: the certificate it writes is checked in
 * exact integer arithmetic by certify.py.
 *
 *   gsolve DIR fix INVX            least fixed point at x = 1/INVX, spectral radius
 *   gsolve DIR crit INVLO INVHI    critical 1/x* (INVLO < 1/x* < INVHI)
 *   gsolve DIR cert INVX0 INVX1 K OUT
 *        fixed point at x1 = 1/INVX1 (INVX1 < INVX0... i.e. x0 < x1 < x*),
 *        y = ceil(2^K * Y * (1+pad)), written one integer per line to OUT.
 * Compile: gcc -O2 -fopenmp -o gsolve gsolve.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static long nv, nn, nlev, root_var;
static uint8_t *nlevel;
/* per level pull-CSR: rows = destination nodes */
static long nrows[6]; static int32_t *rnode[6]; static long *rptr[6];
static int32_t *csrc[6], *cvar[6];
/* ends grouped by variable */
static long *vptr; static int32_t *vnode;
static double *P, *dP;

static void *readall(const char *dir, const char *name, size_t sz, long *n) {
    char p[4096]; snprintf(p, sizeof p, "%s/%s", dir, name);
    FILE *f = fopen(p, "rb"); if (!f) { perror(p); exit(1); }
    fseek(f, 0, SEEK_END); long b = ftell(f); fseek(f, 0, SEEK_SET);
    void *a = malloc(b ? b : 1); if (b && fread(a, 1, b, f) != (size_t)b) { perror("read"); exit(1); }
    fclose(f); *n = b / sz; return a;
}

static void load(const char *dir) {
    char p[4096]; snprintf(p, sizeof p, "%s/meta.txt", dir);
    FILE *f = fopen(p, "r"); char k[64]; long v;
    while (fscanf(f, "%63s %ld", k, &v) == 2) {
        if (!strcmp(k, "nvars")) nv = v; else if (!strcmp(k, "nnodes")) nn = v;
        else if (!strcmp(k, "root_var")) root_var = v;
    }
    fclose(f);
    long n; nlevel = readall(dir, "node_level.u8", 1, &n);
    int32_t *pos = malloc(nn * sizeof(int32_t));
    nlev = 0;
    for (int L = 0; L < 6; L++) {
        char a[64]; long ne;
        snprintf(a, 64, "e%d_src.i32", L); int32_t *s = readall(dir, a, 4, &ne);
        snprintf(a, 64, "e%d_dst.i32", L); int32_t *d = readall(dir, a, 4, &n);
        snprintf(a, 64, "e%d_var.i32", L); int32_t *w = readall(dir, a, 4, &n);
        if (ne == 0) break;
        nlev = L + 1;
        /* rows: nodes at level L+1 */
        long r = 0; for (long i = 0; i < nn; i++) if (nlevel[i] == L + 1) pos[i] = r++;
        nrows[L] = r; rnode[L] = malloc(r * sizeof(int32_t)); rptr[L] = calloc(r + 1, sizeof(long));
        for (long i = 0; i < nn; i++) if (nlevel[i] == L + 1) rnode[L][pos[i]] = i;
        for (long e = 0; e < ne; e++) rptr[L][pos[d[e]] + 1]++;
        for (long i = 0; i < r; i++) rptr[L][i + 1] += rptr[L][i];
        long *fill = malloc(r * sizeof(long)); memcpy(fill, rptr[L], r * sizeof(long));
        csrc[L] = malloc((size_t)ne * 4); cvar[L] = malloc((size_t)ne * 4);
        for (long e = 0; e < ne; e++) { long q = fill[pos[d[e]]]++; csrc[L][q] = s[e]; cvar[L][q] = w[e]; }
        free(fill); free(s); free(d); free(w);
    }
    long nend; int32_t *en = readall(dir, "end_node.i32", 4, &nend), *ev = readall(dir, "end_var.i32", 4, &n);
    vptr = calloc(nv + 1, sizeof(long)); vnode = malloc(nend * 4);
    for (long e = 0; e < nend; e++) vptr[ev[e] + 1]++;
    for (long i = 0; i < nv; i++) vptr[i + 1] += vptr[i];
    long *fill = malloc(nv * sizeof(long)); memcpy(fill, vptr, nv * sizeof(long));
    for (long e = 0; e < nend; e++) vnode[fill[ev[e]]++] = en[e];
    free(fill); free(en); free(ev); free(pos);
    P = malloc(nn * sizeof(double)); dP = malloc(nn * sizeof(double));
}

/* out = Phi(x, Y); if dY: dout = J(x,Y) dY */
static void phi(double x, const double *Y, double *out, const double *dY, double *dout) {
    #pragma omp parallel for schedule(static) if (nn > 200000)
    for (long i = 0; i < nn; i++) { P[i] = nlevel[i] == 0 ? 1.0 : 0.0; if (dY) dP[i] = 0.0; }
    for (int L = 0; L < nlev; L++) {
        #pragma omp parallel for schedule(dynamic, 4096) if (nrows[L] > 100000)
        for (long r = 0; r < nrows[L]; r++) {
            double acc = 0, dacc = 0;
            for (long q = rptr[L][r]; q < rptr[L][r + 1]; q++) {
                int s = csrc[L][q], w = cvar[L][q];
                if (w < 0) { acc += P[s]; if (dY) dacc += dP[s]; }
                else { acc += P[s] * Y[w]; if (dY) dacc += dP[s] * Y[w] + P[s] * dY[w]; }
            }
            P[rnode[L][r]] = acc; if (dY) dP[rnode[L][r]] = dacc;
        }
    }
    #pragma omp parallel for schedule(static) if (nv > 100000)
    for (long v = 0; v < nv; v++) {
        double acc = 0, dacc = 0;
        for (long q = vptr[v]; q < vptr[v + 1]; q++) { acc += P[vnode[q]]; if (dY) dacc += dP[vnode[q]]; }
        out[v] = x * acc; if (dY) dout[v] = x * dacc;
    }
}

/* least fixed point from 0 by plain (monotone) iteration.
 * returns iterations; -1 divergence (values > 1e15); -2 not converged in maxit */
static long fixpoint(double x, double *Y, double tol, long maxit) {
    double *Yn = malloc(nv * sizeof(double));
    double hist[64]; int nh = 0;
    memset(Y, 0, nv * sizeof(double));
    for (long it = 1; it <= maxit; it++) {
        phi(x, Y, Yn, NULL, NULL);
        double d = 0, mx = 0;
        for (long v = 0; v < nv; v++) {
            double rel = (Yn[v] - Y[v]) / (Yn[v] > 0 ? Yn[v] : 1);
            if (rel > d) d = rel;
            if (Yn[v] > mx) mx = Yn[v];
        }
        memcpy(Y, Yn, nv * sizeof(double));
        if (!(mx < 1e15)) { free(Yn); return -1; }
        if (d <= 1e-15) { free(Yn); return it; }
        hist[nh++ % 64] = d;
        if (nh > 64) {
            double rate = pow(d / hist[nh % 64], 1.0 / 63);   /* d_it / d_{it-63} */
            if (rate < 1 && d * rate / (1 - rate) < tol) { free(Yn); return it; }
        }
    }
    free(Yn); return -2;
}

static double specrad(double x, const double *Y, int iters) {
    double *v = malloc(nv * sizeof(double)), *w = malloc(nv * sizeof(double)), *o = malloc(nv * sizeof(double));
    for (long i = 0; i < nv; i++) v[i] = 1.0;
    double lam = 0, lo = 0, hi = 0;
    int it;
    for (it = 1; it <= iters; it++) {
        phi(x, Y, o, v, w);
        double nw = 0, nvv = 0;
        lo = 1e300; hi = 0;
        for (long i = 0; i < nv; i++) {
            nw += w[i] * w[i]; nvv += v[i] * v[i];
            if (v[i] > 1e-250) { double r = w[i] / v[i]; if (r < lo) lo = r; if (r > hi) hi = r; }
        }
        lam = sqrt(nw / nvv);
        double s = 1 / sqrt(nw);
        for (long i = 0; i < nv; i++) v[i] = w[i] * s;
        if (hi - lo < 1e-13) break;   /* Collatz-Wielandt: lo <= rho <= hi */
    }
    fprintf(stderr, "  power iteration %.13f after %d its, Collatz-Wielandt [%.13f, %.13f]\n", lam, it, lo, hi);
    free(v); free(w); free(o);
    return (hi - lo < 1e-9) ? 0.5 * (lo + hi) : lam;
}

/* Anderson-accelerated fixed point (numerics only). Starts from Y (or 0),
 * returns iterations, or -2 if not converged; tol on max relative residual. */
static long fixpoint_aa(double x, double *Y, double tol, long maxit, int warm) {
    const int m = 12;
    double *G = malloc(nv * sizeof(double)), *Fk = malloc(nv * sizeof(double));
    double *dF = malloc((size_t)m * nv * sizeof(double)), *dG = malloc((size_t)m * nv * sizeof(double));
    double *Fp = malloc(nv * sizeof(double)), *Gp = malloc(nv * sizeof(double));
    if (!warm) memset(Y, 0, nv * sizeof(double));
    for (int k = 0; k < 30; k++) { phi(x, Y, G, NULL, NULL); memcpy(Y, G, nv * sizeof(double)); }
    int nh = 0, head = 0; long it;
    double best = 1e300;
    for (it = 1; it <= maxit; it++) {
        phi(x, Y, G, NULL, NULL);
        double res = 0, mx = 0;
        for (long v = 0; v < nv; v++) {
            Fk[v] = G[v] - Y[v];
            double r = fabs(Fk[v]) / (G[v] > 1e-300 ? G[v] : 1e-300);
            if (r > res) res = r;
            if (G[v] > mx) mx = G[v];
        }
        if (!(mx < 1e15)) { it = -1; break; }
        if (res < tol) { memcpy(Y, G, nv * sizeof(double)); break; }
        if (it % 200 == 0) fprintf(stderr, "    AA it %ld res %.3e root %.12g\n", it, res, G[root_var]);
        if (res < best) best = res;
        if (it > 1) {
            double *df = dF + (size_t)head * nv, *dg = dG + (size_t)head * nv;
            for (long v = 0; v < nv; v++) { df[v] = Fk[v] - Fp[v]; dg[v] = G[v] - Gp[v]; }
            head = (head + 1) % m; if (nh < m) nh++;
        }
        memcpy(Fp, Fk, nv * sizeof(double)); memcpy(Gp, G, nv * sizeof(double));
        if (nh == 0) { memcpy(Y, G, nv * sizeof(double)); continue; }
        /* least squares min |Fk - dF gamma| via normal equations (regularised) */
        double A[12][13];
        for (int i = 0; i < nh; i++) {
            for (int j = 0; j <= i; j++) {
                double s = 0; const double *a = dF + (size_t)i * nv, *b = dF + (size_t)j * nv;
                #pragma omp parallel for reduction(+:s) if (nv > 100000)
                for (long v = 0; v < nv; v++) s += a[v] * b[v];
                A[i][j] = A[j][i] = s;
            }
            double s = 0; const double *a = dF + (size_t)i * nv;
            #pragma omp parallel for reduction(+:s) if (nv > 100000)
            for (long v = 0; v < nv; v++) s += a[v] * Fk[v];
            A[i][nh] = s;
        }
        double tr = 0; for (int i = 0; i < nh; i++) tr += A[i][i];
        for (int i = 0; i < nh; i++) A[i][i] += 1e-12 * tr / nh;
        for (int c = 0; c < nh; c++) {
            int p = c; for (int r = c + 1; r < nh; r++) if (fabs(A[r][c]) > fabs(A[p][c])) p = r;
            for (int k = 0; k <= nh; k++) { double t = A[c][k]; A[c][k] = A[p][k]; A[p][k] = t; }
            for (int r = 0; r < nh; r++) if (r != c) { double f = A[r][c] / A[c][c]; for (int k = c; k <= nh; k++) A[r][k] -= f * A[c][k]; }
        }
        double gam[12]; for (int i = 0; i < nh; i++) gam[i] = A[i][nh] / A[i][i];
        for (long v = 0; v < nv; v++) {
            double y = G[v];
            for (int i = 0; i < nh; i++) y -= gam[i] * dG[(size_t)i * nv + v];
            Y[v] = y > 0 ? y : 0.5 * G[v];
        }
        if (res > 1e3 * best) { nh = 0; head = 0; best = 1e300; }   /* restart on blow-up */
    }
    free(G); free(Fk); free(dF); free(dG); free(Fp); free(Gp);
    return it > maxit ? -2 : it;
}

/* exact series [x^n] Y_v, n <= N, int64 with overflow checks */
static void series(int N) {
    int S = N + 1;
    int64_t *Ys = calloc((size_t)(nv + 1) * S, 8), *Ps = calloc((size_t)nn * S, 8), *Yn = calloc((size_t)(nv + 1) * S, 8);
    Ys[(size_t)nv * S] = 1;   /* index nv: constant 1 for skip edges */
    int ovf = 0;
    for (int iter = 0; iter < N; iter++) {
        #pragma omp parallel for schedule(static)
        for (long i = 0; i < nn; i++) { memset(Ps + (size_t)i * S, 0, S * 8); if (nlevel[i] == 0) Ps[(size_t)i * S] = 1; }
        for (int L = 0; L < nlev; L++) {
            #pragma omp parallel for schedule(dynamic, 1024) reduction(|:ovf)
            for (long r = 0; r < nrows[L]; r++) {
                int64_t acc[64] = {0};
                for (long q = rptr[L][r]; q < rptr[L][r + 1]; q++) {
                    const int64_t *a = Ps + (size_t)csrc[L][q] * S;
                    const int64_t *b = Ys + (size_t)(cvar[L][q] < 0 ? nv : cvar[L][q]) * S;
                    for (int i = 0; i < S; i++) if (a[i])
                        for (int j = 0; i + j < S; j++) {
                            int64_t t;
                            if (__builtin_mul_overflow(a[i], b[j], &t) || __builtin_add_overflow(acc[i + j], t, &acc[i + j])) ovf = 1;
                        }
                }
                memcpy(Ps + (size_t)rnode[L][r] * S, acc, S * 8);
            }
        }
        #pragma omp parallel for schedule(static) reduction(|:ovf)
        for (long v = 0; v < nv; v++) {
            int64_t *y = Yn + (size_t)v * S; memset(y, 0, S * 8);
            for (long q = vptr[v]; q < vptr[v + 1]; q++) {
                const int64_t *p = Ps + (size_t)vnode[q] * S;
                for (int i = 0; i + 1 < S; i++) if (__builtin_add_overflow(y[i + 1], p[i], &y[i + 1])) ovf = 1;
            }
        }
        Yn[(size_t)nv * S] = 1;
        int64_t *t = Ys; Ys = Yn; Yn = t;
    }
    if (ovf) { printf("series: int64 OVERFLOW, result invalid\n"); return; }
    printf("series root:");
    for (int n = 1; n <= N; n++) printf(" %lld", (long long)Ys[(size_t)root_var * S + n]);
    printf("\n");
}

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    load(argv[1]);
    fprintf(stderr, "loaded: %ld vars, %ld nodes, %ld levels\n", nv, nn, nlev);
    double *Y = malloc(nv * sizeof(double));
    if (!strcmp(argv[2], "fix")) {
        double x = 1 / atof(argv[3]);
        long it = fixpoint(x, Y, 1e-14, 2000000);
        if (it < 0) { printf("diverged/unconverged (%ld)\n", it); return 0; }
        printf("iterations %ld root %.15g\n", it, Y[root_var]);
        printf("rho %.12f\n", specrad(x, Y, 3000));
    } else if (!strcmp(argv[2], "crit")) {
        double lo = 1 / atof(argv[4]), hi = 1 / atof(argv[3]);   /* x in (lo, hi) */
        /* bracket by divergence, then fit (1-rho)^2 linear in x at 3 points */
        for (int i = 0; i < 40 && hi - lo > 1e-7 * lo; i++) {
            double mid = (lo + hi) / 2;
            long it = fixpoint(mid, Y, 1e-12, 400000);
            fprintf(stderr, "1/x=%.10f %s (%ld)\n", 1 / mid, it > 0 ? "conv" : "div", it);
            if (it > 0) lo = mid; else hi = mid;
        }
        /* near the fold, x is analytic in r = 1 - rho:  x = x* - a r^2 - b r^3 - c r^4.
           Sample 4 points below the bracket and solve the 4x4 linear system. */
        double xs[4], rr[4], M[4][5];
        for (int j = 0; j < 4; j++) {
            xs[j] = lo * (1 - 2e-6 * (j + 1));
            fixpoint(xs[j], Y, 1e-15, 4000000);
            rr[j] = 1 - specrad(xs[j], Y, 20000);
            M[j][0] = 1; M[j][1] = -rr[j] * rr[j]; M[j][2] = -pow(rr[j], 3); M[j][3] = -pow(rr[j], 4); M[j][4] = xs[j];
        }
        for (int c = 0; c < 4; c++) {           /* Gaussian elimination, partial pivoting */
            int p = c; for (int r = c + 1; r < 4; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
            for (int k = 0; k < 5; k++) { double t = M[c][k]; M[c][k] = M[p][k]; M[p][k] = t; }
            for (int r = 0; r < 4; r++) if (r != c) { double fct = M[r][c] / M[c][c]; for (int k = 0; k < 5; k++) M[r][k] -= fct * M[c][k]; }
        }
        double xr = M[0][4] / M[0][0];
        /* 3-point fit without the r^4 term, as a consistency indicator */
        double N[3][4];
        for (int j = 0; j < 3; j++) { N[j][0] = 1; N[j][1] = -rr[j] * rr[j]; N[j][2] = -pow(rr[j], 3); N[j][3] = xs[j]; }
        for (int c = 0; c < 3; c++) {
            for (int r = 0; r < 3; r++) if (r != c) { double fct = N[r][c] / N[c][c]; for (int k = 0; k < 4; k++) N[r][k] -= fct * N[c][k]; }
        }
        double xl = N[0][3] / N[0][0];
        printf("bracket 1/x* in [%.10f, %.10f]\n", 1 / hi, 1 / lo);
        printf("extrapolated 1/x* = %.10f (4-point fit), %.10f (3-point fit)\n", 1 / xr, 1 / xl);
    } else if (!strcmp(argv[2], "series")) {
        series(atoi(argv[3]));
    } else if (!strcmp(argv[2], "fixaa")) {
        double x = 1 / atof(argv[3]);
        long it = fixpoint_aa(x, Y, 1e-14, 200000, 0);
        printf("fixaa: iterations %ld root %.15g\n", it, it > 0 ? Y[root_var] : -1.0);
        if (it > 0) printf("rho %.13f\n", specrad(x, Y, 200000));
    } else if (!strcmp(argv[2], "div")) {          /* plain iteration from 0: divergence test */
        double x = 1 / atof(argv[3]);
        long it = fixpoint(x, Y, 1e-14, atol(argv[4]));
        printf("plain iteration at 1/x=%s: %s (%ld)\n", argv[3], it == -1 ? "DIVERGED" : it > 0 ? "converged" : "undecided", it);
    } else if (!strcmp(argv[2], "fit")) {          /* 1/x* from rho at 1/x = INV*(1+d*j), j=1..4 */
        double inv = atof(argv[3]), dl = atof(argv[4]);
        double xs[4], rr[4], M[4][5];
        int warm = 0;
        for (int j = 3; j >= 0; j--) {
            xs[j] = 1 / (inv * (1 + dl * (j + 1)));
            long it = fixpoint_aa(xs[j], Y, 1e-15, 200000, warm); warm = 1;
            if (it < 0) { printf("no convergence at 1/x=%.10f\n", 1 / xs[j]); return 1; }
            rr[j] = 1 - specrad(xs[j], Y, 200000);
            fprintf(stderr, "1/x=%.10f root %.12g 1-rho %.6e (%ld its)\n", 1 / xs[j], Y[root_var], rr[j], it);
            M[j][0] = 1; M[j][1] = -rr[j] * rr[j]; M[j][2] = -pow(rr[j], 3); M[j][3] = -pow(rr[j], 4); M[j][4] = xs[j];
        }
        double N3[3][4];
        for (int j = 0; j < 3; j++) { N3[j][0] = 1; N3[j][1] = -rr[j] * rr[j]; N3[j][2] = -pow(rr[j], 3); N3[j][3] = xs[j]; }
        for (int c = 0; c < 4; c++) {
            int p = c; for (int r = c + 1; r < 4; r++) if (fabs(M[r][c]) > fabs(M[p][c])) p = r;
            for (int k = 0; k < 5; k++) { double t = M[c][k]; M[c][k] = M[p][k]; M[p][k] = t; }
            for (int r = 0; r < 4; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int k = 0; k < 5; k++) M[r][k] -= f * M[c][k]; }
        }
        for (int c = 0; c < 3; c++) for (int r = 0; r < 3; r++) if (r != c) { double f = N3[r][c] / N3[c][c]; for (int k = 0; k < 4; k++) N3[r][k] -= f * N3[c][k]; }
        printf("fit 1/x* = %.10f (4-point), %.10f (3-point)\n", M[0][0] / M[0][4], N3[0][0] / N3[0][3]);
    } else if (!strcmp(argv[2], "certaa")) {       /* like cert, Anderson solver, hex-float output */
        double x0 = 1 / atof(argv[3]), x1 = 1 / atof(argv[4]);
        double eta = 1 - x0 / x1, pad = eta / 20;
        long it = fixpoint_aa(x1, Y, eta / 1000, 200000, 0);
        if (it < 0) { fprintf(stderr, "fixed point at x1 failed\n"); return 2; }
        fprintf(stderr, "fixed point at x1 after %ld iterations, root %.12g\n", it, Y[root_var]);
        double *y = malloc(nv * sizeof(double)), *o = malloc(nv * sizeof(double));
        FILE *f = fopen(argv[5], "w");
        double ymin = 1e300;
        for (long v = 0; v < nv; v++) {
            y[v] = Y[v] * (1 + pad);
            if (!(y[v] > 0)) { fprintf(stderr, "nonpositive y\n"); return 3; }
            if (y[v] < ymin) ymin = y[v];
            fprintf(f, "%a\n", y[v]);
        }
        fclose(f);
        phi(x0, y, o, NULL, NULL);
        double worst = 0;
        for (long v = 0; v < nv; v++) if (o[v] / y[v] > worst) worst = o[v] / y[v];
        printf("float check: worst ratio Phi(x0,y)/y = %.10f, min y = %.3e\n", worst, ymin);
    } else if (!strcmp(argv[2], "cert")) {
        double x0 = 1 / atof(argv[3]), x1 = 1 / atof(argv[4]);
        int K = atoi(argv[5]);
        double eta = 1 - x0 / x1, pad = eta / 20;
        long it = fixpoint(x1, Y, eta / 100, 5000000);
        if (it < 0) { fprintf(stderr, "fixed point at x1 failed\n"); return 2; }
        fprintf(stderr, "fixed point at x1 after %ld iterations, root %.12g\n", it, Y[root_var]);
        double *y = malloc(nv * sizeof(double)), *o = malloc(nv * sizeof(double));
        FILE *f = fopen(argv[6], "w");
        for (long v = 0; v < nv; v++) {
            double s = ceil(ldexp(Y[v] * (1 + pad), K)) + 1;
            y[v] = ldexp(s, -K);
            fprintf(f, "%.0f\n", s);
            if (s >= 9007199254740992.0) { fprintf(stderr, "K too large for exact double\n"); return 3; }
        }
        fclose(f);
        phi(x0, y, o, NULL, NULL);
        double worst = 0;
        for (long v = 0; v < nv; v++) if (o[v] / y[v] > worst) worst = o[v] / y[v];
        printf("float check: worst ratio Phi(x0,y)/y = %.10f\n", worst);
    }
    return 0;
}
