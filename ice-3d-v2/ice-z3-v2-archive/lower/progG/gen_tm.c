/* gen_tm.c -- generic layer transfer matrix for 3-in/3-out orientations of Z^3-type
 * slabs/tori, transfer along axis 3, cross-section an a x c grid (row length a, c rows).
 * x-direction: periodic (px=1) or free (px=0: each end site has one dangling edge,
 * orientation summed freely).  y-direction: periodic with twist tw (row c identified
 * with row 0 shifted: (x,c) == (x - tw, 0)), or free (dangling edges at both ends).
 * Full 2^n vectors (no sectors).  Exploration tool: round-to-nearest unless UPWARD=1.
 *
 * Modes:
 *   gen_tm a c px py tw iters          power iteration, prints Rayleigh quotient
 *                                      (lower bound for rho when T is symmetric),
 *                                      min ratio, max ratio (CW upper bound if UPWARD=1)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <fenv.h>
#include <math.h>
#include <omp.h>
#pragma STDC FENV_ACCESS ON

static int A, C, PX, PY, TW, n;
static int upward = 0; /* 1 = FE_UPWARD, -1 = FE_DOWNWARD */
/* DP index: slots (n bits) | U (A bits) << n | H << (n+A) | W << (n+A+1) */
static uint64_t DPSZ;

static void site_step(const double *F, double *G, int x, int y) {
    const int s = x + A * y;
    const uint64_t slotmask = (1ull << n) - 1;
    #pragma omp parallel
    {
        fesetround(upward > 0 ? FE_UPWARD : (upward < 0 ? FE_DOWNWARD : FE_TONEAREST));
        #pragma omp for schedule(static)
        for (uint64_t t = 0; t < DPSZ; t++) {
            uint64_t slots = t & slotmask;
            int U = (t >> n) & ((1 << A) - 1);
            int H = (t >> (n + A)) & 1, W = (t >> (n + A + 1)) & 1;
            int as = (slots >> s) & 1;
            int D = (U >> x) & 1;          /* target up-edge bit (new) */
            int Hn = H;                    /* target right-edge bit */
            /* validity of target: */
            if (x == A - 1 && Hn) { G[t] = 0; continue; }
            if (y == C - 1 && !PY && D) { G[t] = 0; continue; }
            double acc = 0.0;
            for (int bs = 0; bs < 2; bs++) {
                int need = 2 - as + bs;    /* horizontal in-degree */
                uint64_t sslots = (slots & ~(1ull << s)) | ((uint64_t)bs << s);
                /* enumerate source U_x, source H, source W, and dangling choices */
                int hasDownF = (y > 0) || PY;
                int nU = hasDownF ? 2 : 1;
                int nHs = (x > 0) ? 2 : 1;
                for (int Uo = 0; Uo < nU; Uo++)
                for (int Ho = 0; Ho < nHs; Ho++) {
                    /* W handling */
                    int Wlist[2], nW = 0;
                    if (PX && x == 0 && x == A - 1) { /* A==1 not supported */ }
                    if (PX && x == 0) { Wlist[nW++] = 0; }          /* source W = 0, target W chosen */
                    else if (PX && x == A - 1) { if (W == 0) { Wlist[0] = 0; Wlist[1] = 1; nW = 2; } else nW = 0; }
                    else { Wlist[nW++] = W; }
                    for (int wi = 0; wi < nW; wi++) {
                        int Ws = Wlist[wi];
                        /* the W edge value relevant for this site */
                        int Wval = (PX && x == 0) ? W : ((PX && x == A - 1) ? Ws : 0);
                        /* count in-degree from determined edges; dangling edges add a free 0/1 */
                        int fixedIn = 0, dang = 0;
                        /* left */
                        if (x > 0) fixedIn += Ho;
                        else if (PX) fixedIn += Wval;          /* W=1 points into (0,y) */
                        else dang++;
                        /* right */
                        if (x < A - 1) fixedIn += (Hn == 0);   /* Hn=1 points right = out */
                        else if (PX) fixedIn += (Wval == 0);    /* W=1 points out of (A-1,y) */
                        else dang++;
                        /* down */
                        if (hasDownF) fixedIn += Uo; else dang++;
                        /* up */
                        if (y < C - 1 || PY) fixedIn += (D == 0); else dang++;
                        int r = need - fixedIn;
                        if (r < 0 || r > dang) continue;
                        double mult = (dang == 0) ? 1 : (dang == 1 ? 1 : (dang == 2 ? (r == 1 ? 2 : 1) : (r == 0 || r == 3 ? 1 : 3)));
                        if (dang == 4) mult = (r == 2 ? 6 : (r == 1 || r == 3 ? 4 : 1));
                        uint64_t sU = (U & ~(1 << x)) | (Uo << x);
                        uint64_t si = sslots | (sU << n) | ((uint64_t)Ho << (n + A)) | ((uint64_t)Ws << (n + A + 1));
                        acc += mult * F[si];
                    }
                }
            }
            G[t] = acc;
        }
    }
}

static double *b1, *b2;
static void matvec(const double *v, double *y) {
    uint64_t NS = 1ull << n;
    memset(y, 0, NS * sizeof(double));
    int nseam = PY ? (1 << A) : 1;
    for (int c = 0; c < nseam; c++) {
        memset(b1, 0, DPSZ * sizeof(double));
        memcpy(b1 + ((uint64_t)c << n), v, NS * sizeof(double));
        double *F = b1, *G = b2;
        for (int yy = 0; yy < C; yy++) for (int xx = 0; xx < A; xx++) {
            site_step(F, G, xx, yy);
            double *t = F; F = G; G = t;
        }
        int gend = 0;
        if (PY) for (int x = 0; x < A; x++) if ((c >> (((x - TW) % A + A) % A)) & 1) gend |= 1 << x;
        const double *Fc = F + ((uint64_t)gend << n);
        fesetround(upward > 0 ? FE_UPWARD : (upward < 0 ? FE_DOWNWARD : FE_TONEAREST));
        for (uint64_t r = 0; r < NS; r++) y[r] += Fc[r];
        fesetround(FE_TONEAREST);
    }
}

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
    A = atoi(argv[1]); C = atoi(argv[2]); PX = atoi(argv[3]); PY = atoi(argv[4]); TW = atoi(argv[5]);
    int iters = atoi(argv[6]);
    upward = getenv("UPWARD") ? atoi(getenv("UPWARD")) : 0;
    n = A * C;
    if (A < 2 || C < 1 || n > 30) { fprintf(stderr, "bad\n"); return 1; }
    DPSZ = 1ull << (n + A + 2);
    uint64_t NS = 1ull << n;
    b1 = malloc(DPSZ * sizeof(double)); b2 = malloc(DPSZ * sizeof(double));
    double *v = malloc(NS * sizeof(double)), *y = malloc(NS * sizeof(double));
    if (!b1 || !b2 || !v || !y) { fprintf(stderr, "oom\n"); return 1; }
    const char *vf = argc > 7 ? argv[7] : NULL;
    int loaded = 0;
    if (vf) { FILE *f = fopen(vf, "rb"); if (f) { loaded = fread(v, 8, NS, f) == NS; fclose(f); } }
    if (!loaded) for (uint64_t r = 0; r < NS; r++) v[r] = 1.0;
    double lam = 0;
    if (getenv("ONESTATS")) { /* 1^T T^j 1 for j = 1..iters (free ends), as log */
        double logscale = 0;
        for (int j = 1; j <= iters; j++) {
            matvec(v, y); double s = 0, mx = 0;
            for (uint64_t r = 0; r < NS; r++) { s += y[r]; if (y[r] > mx) mx = y[r]; }
            printf("j=%d log(1^T T^j 1)=%.15g\n", j, log(s) + logscale);
            for (uint64_t r = 0; r < NS; r++) v[r] = y[r] / mx; logscale += log(mx);
        }
        return 0;
    }
    for (int it = 0; it < iters; it++) {
        matvec(v, y);
        double num = 0, den = 0, mx = 0;
        for (uint64_t r = 0; r < NS; r++) { num += y[r] * v[r]; den += v[r] * v[r]; if (y[r] > mx) mx = y[r]; }
        lam = num / den;
        for (uint64_t r = 0; r < NS; r++) v[r] = y[r] / mx;
    }
    if (getenv("CERT")) {
        for (uint64_t r = 0; r < NS; r++) if (!(v[r] > 0)) { fprintf(stderr, "nonpositive\n"); return 2; }
        upward = -1; matvec(v, y); fesetround(FE_DOWNWARD);
        double lo = INFINITY; for (uint64_t r = 0; r < NS; r++) { double q = y[r] / v[r]; if (q < lo) lo = q; }
        upward = 1; matvec(v, y); fesetround(FE_UPWARD);
        double hi = 0; for (uint64_t r = 0; r < NS; r++) { double q = y[r] / v[r]; if (q > hi) hi = q; }
        fesetround(FE_TONEAREST); upward = 0;
        printf("CERT a=%d c=%d px=%d py=%d tw=%d LOWER_HEX %a UPPER_HEX %a LOWER %.17g UPPER %.17g\n", A, C, PX, PY, TW, lo, hi, lo, hi);
    }
    matvec(v, y);
    double cwmax = 0, cwmin = INFINITY, num = 0, den = 0;
    for (uint64_t r = 0; r < NS; r++) { double q = y[r] / v[r]; if (q > cwmax) cwmax = q; if (q < cwmin) cwmin = q; num += y[r]*v[r]; den += v[r]*v[r]; }
    printf("a=%d c=%d px=%d py=%d tw=%d n=%d rayleigh=%.15g cwmin=%.15g cwmax=%.15g logrho/n=%.12f rho^(1/n)=%.10f\n",
           A, C, PX, PY, TW, n, num/den, cwmin, cwmax, log(num/den)/n, pow(num/den, 1.0/n));
    if (vf) { FILE *f = fopen(vf, "wb"); fwrite(v, 8, NS, f); fclose(f); }
    return 0;
}
