/*
 * tubecheck.c -- independent implementation (referee) of the diagonal-tube
 * transfer matrix M and certificate checker for lambda_max(M M^T).
 * Written from the theorem statement only; does not use diagtube.c.
 *
 * Model.  q = number of independent sets of the z-cycle C_B, listed as bitmasks
 * m in [0,2^B) (bit z = site z) in increasing numeric order; "rank" = position.
 * State = (r_0..r_{a-1}) of line ranks, index = sum r_i q^i (r_0 least significant).
 * E-line i sits at u = 2i, O-line i at u = 2i+1 (u mod 2a), so O-line i touches
 * E-lines i and i+1:  M(s,t) = prod_i [s_i & t_i = 0][s_{i+1} & t_i = 0].
 *
 *   (M^T v)(t) = sum_s prod_i C(t_i, s_i) C(t_i, s_{i+1}) v(s)   -> "out_i ~ in_i, in_{i+1}"
 *   (M  y)(s) = sum_t prod_i C(s_i, t_i) C(s_i, t_{i-1}) y(t)    -> same after the
 *                relabelling j -> -j (mod a) of the line positions.
 *
 * Algorithm (different from a plain sparse matrix): cut the 2a-cycle of lines
 * out_{a-1} - in_0 - out_0 - in_1 - out_1 - ... - in_{a-1} - out_{a-1}
 * by fixing f = out_{a-1}, g = out_0, then contract in_0 (a mask), in_1, ...,
 * in_{a-1} one line at a time; working tensors have a-1 line indices.
 *
 * Modes:
 *   tubecheck power  a B iters [vec_out.f32]   float power iteration (nearest rounding)
 *   tubecheck apply  a B vec_in.f32 vec_out.f64 one product (M M^T) v, doubles, for testing
 *   tubecheck cert   a B vec_in.f32             rigorous: upper bound on max_s (M M^T v)_s / v_s
 *                                               with all arithmetic rounded upward.
 * Threads: OMP_NUM_THREADS (default 1 if unset is up to the OpenMP runtime; set it).
 *
 * Build: gcc -O2 -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -o tubecheck tubecheck.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

#pragma STDC FENV_ACCESS ON

static int a, B, q;
static int *mask;          /* mask[r] = bitmask of rank r */
static int **cl;           /* cl[r] = list of ranks n with mask[n]&mask[r]==0 */
static int *ncl;
static int **clm;          /* clm[m] for bitmask m in [0,2^B): ranks n with mask[n]&m==0 */
static int *nclm;
static int64_t Qpow[16];
static int64_t NS;         /* q^a */

static void setup(void) {
    int full = 1 << B;
    mask = malloc(sizeof(int) * full);
    q = 0;
    for (int m = 0; m < full; m++) {
        int rot = ((m << 1) | (m >> (B - 1))) & (full - 1);
        if ((m & rot) == 0) mask[q++] = m;
    }
    cl = malloc(sizeof(int *) * q); ncl = calloc(q, sizeof(int));
    for (int r = 0; r < q; r++) {
        cl[r] = malloc(sizeof(int) * q);
        for (int n = 0; n < q; n++) if ((mask[n] & mask[r]) == 0) cl[r][ncl[r]++] = n;
    }
    clm = malloc(sizeof(int *) * full); nclm = calloc(full, sizeof(int));
    for (int m = 0; m < full; m++) {
        clm[m] = malloc(sizeof(int) * q);
        for (int n = 0; n < q; n++) if ((mask[n] & m) == 0) clm[m][nclm[m]++] = n;
    }
    Qpow[0] = 1;
    for (int i = 1; i <= a; i++) Qpow[i] = Qpow[i - 1] * q;
    NS = Qpow[a];
}

/* stride of virtual line j in the actual index, for direction sigma (+1: identity, -1: j -> -j mod a) */
static inline int64_t vstride(int j, int sigma) {
    int p = (sigma > 0) ? j : ((a - j) % a);
    return Qpow[p];
}

/*
 * One cycle contraction: out(o) = sum_n prod_j C(o_j, n_j) C(o_j, n_{j+1}) in(n), in virtual
 * coordinates of direction sigma.  Input given either as float (inf) or double (ind).
 * If outd != NULL, the result is stored there; if ratio_v != NULL, instead the
 * maximum over states of out/ratio_v is returned (out not stored).
 * Rounding mode is whatever the caller set (set per thread inside).
 */
static double contract(const float *inf, const double *ind, int sigma, double *outd,
                       const float *ratio_v, int round_up, int64_t *argmax_out) {
    double gmax = 0.0;
    int64_t gargmax = -1;
    const int64_t bufsz = Qpow[a - 1] > 0 ? Qpow[a - 1] : 1;
    int64_t S[16];
    for (int j = 0; j < a; j++) S[j] = vstride(j, sigma);

    #pragma omp parallel
    {
        if (round_up) fesetround(FE_UPWARD); else fesetround(FE_TONEAREST);
        double *Z = malloc(sizeof(double) * bufsz);
        double *W = malloc(sizeof(double) * bufsz);
        double lmax = 0.0; int64_t largmax = -1;
        int64_t D[16], St[16];

        #pragma omp for schedule(dynamic, 1)
        for (int fg = 0; fg < q * q; fg++) {
            int f = fg / q, g = fg % q;      /* f = o_{a-1}, g = o_0 */
            int mfg = mask[f] | mask[g];
            const int *n0l = clm[mfg]; int nn0 = nclm[mfg];
            if (a == 2) {
                /* out(g,f) = sum over n_0,n_1 both disjoint from f|g */
                double acc = 0.0;
                for (int i1 = 0; i1 < nn0; i1++)
                    for (int i0 = 0; i0 < nn0; i0++) {
                        int64_t idx = n0l[i0] * S[0] + n0l[i1] * S[1];
                        acc += inf ? (double)inf[idx] : ind[idx];
                    }
                int64_t oidx = g * S[0] + f * S[1];
                if (outd) outd[oidx] = acc;
                if (ratio_v) {
                    double r = acc / (double)ratio_v[oidx];
                    if (!(r <= lmax)) { lmax = r; largmax = oidx; }
                }
                continue;
            }
            /* ---- step 0: Z[d_1..d_{a-1}], d_1 in cl[g] (compact), d_{a-1} in cl[f] (compact) ---- */
            for (int j = 1; j <= a - 1; j++) D[j] = q;
            D[1] = ncl[g]; D[a - 1] = ncl[f];
            St[1] = 1;
            for (int j = 2; j <= a - 1; j++) St[j] = St[j - 1] * D[j - 1];
            int64_t zsz = St[a - 1] * D[a - 1];
            /* iterate over all digit tuples with an odometer */
            {
                int dig[16]; memset(dig, 0, sizeof(dig));
                for (int64_t zi = 0; zi < zsz; zi++) {
                    int64_t base = 0;
                    for (int j = 1; j <= a - 1; j++) {
                        int line = dig[j];
                        if (j == 1) line = cl[g][dig[j]];
                        if (j == a - 1) line = cl[f][dig[j]];
                        base += line * S[j];
                    }
                    double acc = 0.0;
                    if (inf) for (int i0 = 0; i0 < nn0; i0++) acc += (double)inf[base + n0l[i0] * S[0]];
                    else     for (int i0 = 0; i0 < nn0; i0++) acc += ind[base + n0l[i0] * S[0]];
                    Z[zi] = acc;
                    for (int j = 1; j <= a - 1; j++) { if (++dig[j] < D[j]) break; dig[j] = 0; }
                }
            }
            /* ---- step 1: contract digit 1 (n_1 compact in cl[g]) -> o_1 (dim q); only if a >= 3 and 1 <= a-2 ---- */
            {
                int64_t high = zsz / D[1];
                int64_t newsz = high * q;
                memset(W, 0, sizeof(double) * newsz);
                for (int64_t h = 0; h < high; h++) {
                    const double *zin = Z + h * D[1];
                    double *wout = W + h * q;
                    for (int ni = 0; ni < D[1]; ni++) {
                        int n = cl[g][ni];
                        double val = zin[ni];
                        if (val == 0.0) continue;
                        const int *ol = cl[n]; int no = ncl[n];
                        for (int k = 0; k < no; k++) wout[ol[k]] += val;
                    }
                }
                D[1] = q;
                double *tmp = Z; Z = W; W = tmp;
                zsz = newsz;
            }
            /* ---- steps k = 2..a-2: contract digit k with dependency on o_{k-1} (digit k-1) ---- */
            for (int k = 2; k <= a - 2; k++) {
                int64_t lowrest = 1;
                for (int j = 1; j <= k - 2; j++) lowrest *= D[j];
                int64_t low = lowrest * q;           /* digits 1..k-1 */
                int64_t high = zsz / (low * D[k]);   /* digits k+1..a-1 (D[k] = q here) */
                int64_t newsz = low * q * high;
                memset(W, 0, sizeof(double) * newsz);
                for (int64_t h = 0; h < high; h++) {
                    const double *zin = Z + h * low * q;
                    double *wout = W + h * low * q;
                    for (int x = 0; x < q; x++) {
                        const int *nl = cl[x]; int nnl = ncl[x];
                        for (int ii = 0; ii < nnl; ii++) {
                            int n = nl[ii];
                            const double *src = zin + lowrest * (x + (int64_t)q * n);
                            const int *ol = cl[n]; int no = ncl[n];
                            for (int k2 = 0; k2 < no; k2++) {
                                double *dst = wout + lowrest * (x + (int64_t)q * ol[k2]);
                                for (int64_t r = 0; r < lowrest; r++) dst[r] += src[r];
                            }
                        }
                    }
                }
                double *tmp = Z; Z = W; W = tmp;
                zsz = newsz;
            }
            /* ---- final: contract digit a-1 (n_{a-1} compact in cl[f]) with o_{a-2} (digit a-2) ---- */
            {
                int64_t lowrest = 1;
                for (int j = 1; j <= a - 3; j++) lowrest *= q;
                int64_t P = lowrest * q;            /* digits 1..a-2 */
                int nf = ncl[f];
                for (int64_t p = 0; p < P; p++) {
                    int x = (int)(p / lowrest);      /* o_{a-2} */
                    int mx = mask[x];
                    double acc = 0.0;
                    for (int ni = 0; ni < nf; ni++) {
                        int n = cl[f][ni];
                        if (mask[n] & mx) continue;
                        acc += Z[p + P * ni];
                    }
                    /* output index: o_0 = g, o_{a-1} = f, o_1..o_{a-2} from p (digit 1 least significant) */
                    int64_t oidx = g * S[0] + f * S[a - 1];
                    int64_t pp = p;
                    for (int j = 1; j <= a - 2; j++) { oidx += (pp % q) * S[j]; pp /= q; }
                    if (outd) outd[oidx] = acc;
                    if (ratio_v) {
                        double r = acc / (double)ratio_v[oidx];
                        if (!(r <= lmax)) { lmax = r; largmax = oidx; }
                    }
                }
            }
        }
        #pragma omp critical
        {
            if (!(lmax <= gmax)) { gmax = lmax; gargmax = largmax; }
        }
        free(Z); free(W);
        fesetround(FE_TONEAREST);
    }
    if (argmax_out) *argmax_out = gargmax;
    return gmax;
}

static float *read_f32(const char *fn) {
    FILE *fp = fopen(fn, "rb");
    if (!fp) { perror(fn); exit(1); }
    fseek(fp, 0, SEEK_END);
    long long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (sz != (long long)NS * 4) {
        fprintf(stderr, "file size %lld != q^a*4 = %lld\n", sz, (long long)NS * 4);
        exit(1);
    }
    float *v = malloc(sizeof(float) * NS);
    if (!v) { fprintf(stderr, "out of memory\n"); exit(1); }
    if ((long long)fread(v, 4, NS, fp) != (long long)NS) { fprintf(stderr, "short read\n"); exit(1); }
    fclose(fp);
    return v;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s power a B iters [out.f32] | apply a B in.f32 out.f64 | cert a B in.f32\n", argv[0]);
        return 1;
    }
    a = atoi(argv[2]); B = atoi(argv[3]);
    if (a < 2 || a > 12 || B < 2 || B > 14 || (B % 2)) { fprintf(stderr, "need a in [2,12], B even in [2,14]\n"); return 1; }
    setup();
    int N = a * B;
    fprintf(stderr, "a=%d B=%d q=%d states=%lld threads=%d\n", a, B, q, (long long)NS, omp_get_max_threads());

    if (!strcmp(argv[1], "power")) {
        int iters = atoi(argv[4]);
        double *x = malloc(sizeof(double) * NS), *y = malloc(sizeof(double) * NS), *z = malloc(sizeof(double) * NS);
        for (int64_t i = 0; i < NS; i++) x[i] = 1.0;
        double lam_rq = 0;
        for (int it = 1; it <= iters; it++) {
            contract(NULL, x, +1, y, NULL, 0, NULL);    /* y = M^T x */
            contract(NULL, y, -1, z, NULL, 0, NULL);    /* z = M y   */
            double xx = 0, yy = 0, zmax = 0, cwmax = 0, cwmin = INFINITY;
            for (int64_t i = 0; i < NS; i++) {
                xx += x[i] * x[i]; yy += y[i] * y[i];
                double r = z[i] / x[i];
                if (r > cwmax) cwmax = r;
                if (r < cwmin) cwmin = r;
                if (z[i] > zmax) zmax = z[i];
            }
            lam_rq = yy / xx;   /* Rayleigh quotient of M M^T at x (lower bound for lambda) */
            if (it % 10 == 0 || it == iters)
                printf("it %d  RQ^(1/2N)=%.12f  CWmin^(1/2N)=%.12f  CWmax^(1/2N)=%.12f\n", it,
                       pow(lam_rq, 1.0 / (2 * N)), pow(cwmin, 1.0 / (2 * N)), pow(cwmax, 1.0 / (2 * N)));
            fflush(stdout);
            for (int64_t i = 0; i < NS; i++) x[i] = z[i] / zmax;
        }
        if (argc > 5) {
            FILE *fp = fopen(argv[5], "wb");
            float *v = malloc(sizeof(float) * NS);
            for (int64_t i = 0; i < NS; i++) v[i] = (float)x[i];
            fwrite(v, 4, NS, fp); fclose(fp); free(v);
        }
        return 0;
    }
    if (!strcmp(argv[1], "apply")) {
        float *v = read_f32(argv[4]);
        double *y = malloc(sizeof(double) * NS), *z = malloc(sizeof(double) * NS);
        contract(v, NULL, +1, y, NULL, 0, NULL);
        contract(NULL, y, -1, z, NULL, 0, NULL);
        FILE *fp = fopen(argv[5], "wb"); fwrite(z, 8, NS, fp); fclose(fp);
        return 0;
    }
    if (!strcmp(argv[1], "cert")) {
        float *v = read_f32(argv[4]);
        int64_t bad = 0;
        for (int64_t i = 0; i < NS; i++) if (!(v[i] > 0.0f) || isinf(v[i])) bad++;
        if (bad) { fprintf(stderr, "FAIL: %lld entries of v are not positive finite\n", (long long)bad); return 2; }
        double *y = malloc(sizeof(double) * NS);
        if (!y) { fprintf(stderr, "out of memory\n"); return 1; }
        /* y = M^T v, rounded up (all terms nonnegative => y >= exact) */
        contract(v, NULL, +1, y, NULL, 1, NULL);
        /* x = M y rounded up, ratio x_s / v_s rounded up, max over s */
        int64_t am;
        double R = contract(NULL, y, -1, NULL, v, 1, &am);
        printf("CERT a=%d B=%d q=%d states=%lld\n", a, B, q, (long long)NS);
        printf("R_upper (>= max_s (M M^T v)_s / v_s >= lambda_max(M M^T)) = %.17g  hex %a\n", R, R);
        printf("R_UPPER_HEX %a\n", R);
        printf("argmax state index %lld\n", (long long)am);
        printf("kappa3 <= R^(1/%d) ~ %.12f (float display; use kappa_bound.py for a rigorous decimal)\n",
               2 * N, pow(R, 1.0 / (2 * N)));
        return 0;
    }
    fprintf(stderr, "unknown mode\n");
    return 1;
}
