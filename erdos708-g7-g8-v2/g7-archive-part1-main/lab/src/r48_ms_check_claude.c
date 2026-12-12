/* r48_ms_check_claude.c -- R48, independent referee code for Entry 197 (Claude Opus 5.5 agent, 2026-11-28).
 * Shares no code with largeM3_ms_claude.py / l3_zv_claude.py.
 *
 * Pair test: N = x*z is W'-packable at (6,3) iff N = d1*d2*d3 with each d_i equal to 1, a prime, or a composite,
 * and the composite ones, sorted descending, satisfy c_(i) <= M/(6+i).  Decided here by brute force over all
 * divisor triples d1 >= d2 >= d3 of N (no structural shortcut; the only pruning is that a composite piece > M/7
 * is never allowed).
 *
 * modes
 *   mid MLO MHI W NW CAPSEC     per-M search (filters ST(a), pair statement, SM, NF2', NF0, NF2), M = W mod NW
 *   pairs CAPSEC M1 M2 ...      exhaustive Lemma 7S check at each M: every ST-form x of beta <= 1 in (M/7, M]
 *                               against every ST-form z != x in (M/7, M]: brute packability, and the note's
 *                               explicit pieces (7S-A: x/t, t p', z/p'; 7S-B: x/a, z/c, ac)
 *   rand NTRIALS SEED MLO MHI CAPSEC   random SM / 7S-A / 7S-B instances, brute packability + explicit pieces
 *   d7 NMAX                     D7(i), and consecutive divisors of N have ratio <= 7 (equivalent to D7(ii) for
 *                               every real lambda in [1, N]), for every 7-smooth N <= NMAX
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

typedef long long ll;
typedef unsigned long long ull;
static double CAP = 1e9;
static double cpu(void) { return (double)clock() / CLOCKS_PER_SEC; }
static void capcheck(void) {
    if (cpu() > CAP) { printf("# CAP %.0f s reached, abort\n", CAP); fflush(stdout); exit(3); }
}

/* ---------- factorisation by trial division */
typedef struct { int n; ll p[16]; int e[16]; } Fac;
static void factor(ll y, Fac *f) {
    f->n = 0;
    for (ll d = 2; d * d <= y; d += (d == 2 ? 1 : 2)) {
        if (y % d == 0) {
            int e = 0;
            while (y % d == 0) { y /= d; e++; }
            f->p[f->n] = d; f->e[f->n] = e; f->n++;
        }
    }
    if (y > 1) { f->p[f->n] = y; f->e[f->n] = 1; f->n++; }
}
static int isprime_ll(ll n) {
    if (n < 2) return 0;
    for (ll d = 2; d * d <= n; d++) if (n % d == 0) return 0;
    return 1;
}
static int omega(const Fac *f) { int s = 0; for (int i = 0; i < f->n; i++) s += f->e[i]; return s; }
static int band(ll p, ll M) { return 7 * p * p > M && p * p < 7 * M; }     /* sigma < p < 7 sigma */

/* ---------- brute pair test */
#define MAXD 40000
static ll dv[MAXD];
static int dom[MAXD];
static int cmpd(const void *a, const void *b) { ll x = *(const ll *)a, y = *(const ll *)b; return x < y ? -1 : x > y; }
static ll npack_calls = 0;
static int packable(const Fac *fx, const Fac *fz, ll M) {
    npack_calls++;
    Fac N; N.n = 0;
    for (int i = 0; i < fx->n; i++) { N.p[N.n] = fx->p[i]; N.e[N.n] = fx->e[i]; N.n++; }
    for (int i = 0; i < fz->n; i++) {
        int j;
        for (j = 0; j < N.n; j++) if (N.p[j] == fz->p[i]) break;
        if (j < N.n) N.e[j] += fz->e[i];
        else { N.p[N.n] = fz->p[i]; N.e[N.n] = fz->e[i]; N.n++; }
    }
    ll Nv = 1; int Om = 0;
    for (int i = 0; i < N.n; i++) for (int k = 0; k < N.e[i]; k++) { Nv *= N.p[i]; Om++; }
    /* divisors that are valid pieces: 1, primes, composites <= M/7 (multiples of an excluded composite are
       composite and larger, so excluded too) */
    int nd = 1; dv[0] = 1; dom[0] = 0;
    for (int i = 0; i < N.n; i++) {
        int cur = nd;
        for (int t = 0; t < cur; t++) {
            ll v = dv[t]; int o = dom[t];
            for (int k = 1; k <= N.e[i]; k++) {
                v *= N.p[i]; o++;
                if (o >= 2 && 7 * v > M) break;
                if (nd >= MAXD) { fprintf(stderr, "MAXD\n"); exit(2); }
                dv[nd] = v; dom[nd] = o; nd++;
            }
        }
    }
    for (int i = 0; i < nd; i++) dv[i] = dv[i] * 64 + dom[i];
    qsort(dv, nd, sizeof(ll), cmpd);
    for (int i = 0; i < nd; i++) { dom[i] = (int)(dv[i] % 64); dv[i] /= 64; }
    for (int i = nd - 1; i >= 0; i--) {
        ll d1 = dv[i];
        if ((__int128)d1 * d1 * d1 < (__int128)Nv) break;      /* d1 is the largest of the three */
        if (Nv % d1) continue;
        ll R = Nv / d1;
        for (int j = i; j >= 0; j--) {
            ll d2 = dv[j];
            if ((__int128)d2 * d2 < (__int128)R) break;
            if (R % d2) continue;
            ll d3 = R / d2;
            if (d3 > d2) continue;
            int o3 = Om - dom[i] - dom[j];
            if (!(d3 == 1 || o3 == 1 || 7 * d3 <= M)) continue;
            ll c[3]; int nc = 0;
            if (dom[i] >= 2) c[nc++] = d1;
            if (dom[j] >= 2) c[nc++] = d2;
            if (o3 >= 2) c[nc++] = d3;
            int ok = 1;
            for (int k = 0; k < nc; k++) if (c[k] * (7 + k) > M) ok = 0;   /* already sorted descending */
            if (ok) return 1;
        }
    }
    return 0;
}

/* ---------- elements */
typedef struct { ll y; Fac f; int beta; int flag; } E;
/* ST(a): composite, every prime >= 11 is band; returns beta (band units) or -1 */
static int stform(ll y, ll M, Fac *f) {
    factor(y, f);
    if (omega(f) < 2) return -1;
    int b = 0;
    for (int i = 0; i < f->n; i++) {
        if (f->p[i] <= 7) continue;
        if (!band(f->p[i], M)) return -1;
        b += f->e[i];
    }
    if (b > 2) { fprintf(stderr, "beta>2 at y=%lld M=%lld\n", y, M); exit(2); }
    return b;
}
static int smflag(const E *e, ll M) {   /* a prime a | y with 9y/M <= a <= sigma */
    for (int i = 0; i < e->f.n; i++) {
        ll a = e->f.p[i];
        if (9 * e->y <= a * M && 7 * a * a <= M) return 1;
    }
    return 0;
}

/* NF2' / NF0 / NF2 on n elements */
static int nf2p_ok(E **A, int n) {
    for (int i = 0; i < n; i++) for (int k = 0; k < A[i]->f.n; k++) {
        ll p = A[i]->f.p[k];
        if (p < 7) continue;
        int c = 0;
        for (int j = 0; j < n; j++) if (A[j]->y % p == 0) c++;
        if (c < 3) return 0;
    }
    return 1;
}
static int nf02_ok(E **A, int n, ll M) {
    for (int b = 0; b < n; b++) for (int a = -1; a < n; a++) {
        if (a == b) continue;
        ll r = 1; int o = 0;
        for (int k = 0; k < A[b]->f.n; k++) {
            ll p = A[b]->f.p[k];
            int sh = 0;
            for (int j = 0; j < n; j++) if (j != b && j != a && A[j]->y % p == 0) sh = 1;
            if (sh) { for (int t = 0; t < A[b]->f.e[k]; t++) r *= p; o += A[b]->f.e[k]; }
        }
        if (o < 2) return 0;                          /* 1 or prime */
        if (a < 0) { if (9 * r <= M) return 0; }       /* NF0: r_A(b) > M/9 */
        else { if (7 * r <= M) return 0; }             /* NF2: r_{A\a}(b) > M/7 */
    }
    return 1;
}

/* ---------- per-M search */
static E *C;
static E **Zp;
static unsigned char *adj;
static int nZ, nseed;
static ll cl, cl_sm, cl_sm_nf2p, surv, cl_nf2p_nosm, surv_nosm;
static E *eMp;
static ll Mg;
static void leaf(int *ch) {
    E *A[7];
    for (int k = 0; k < 6; k++) A[k] = Zp[ch[k]];
    A[6] = eMp;
    cl++;
    if ((cl & 0x3fff) == 0) capcheck();
    int fl = 0;
    for (int k = 0; k < 7; k++) fl += A[k]->flag;
    int n2 = nf2p_ok(A, 7);
    int n02 = n2 ? nf02_ok(A, 7, Mg) : 0;
    if (n2) { cl_nf2p_nosm++; if (n02) surv_nosm++; }
    if (fl <= 1) {
        cl_sm++;
        if (n2) {
            cl_sm_nf2p++;
            if (n02) {
                surv++;
                printf("SURV %lld", Mg);
                for (int k = 0; k < 7; k++) printf(" %lld", A[k]->y);
                printf("\n");
            }
        }
    }
}
static void rec(int *ch, int d, const int *cand, int nc) {
    if (d == 6) { leaf(ch); return; }
    int *nc2 = malloc(sizeof(int) * (nc + 1));
    for (int k = 0; k < nc; k++) {
        if (nc - k < 6 - d) break;
        int v = cand[k], m = 0;
        for (int t = k + 1; t < nc; t++) if (adj[(ll)v * nZ + cand[t]]) nc2[m++] = cand[t];
        ch[d] = v;
        rec(ch, d + 1, nc2, m);
    }
    free(nc2);
}
static int cmpbeta(const void *a, const void *b) {   /* beta <= 1 first, then by value */
    const E *x = *(E * const *)a, *y = *(E * const *)b;
    int bx = x->beta <= 1 ? 0 : 1, by = y->beta <= 1 ? 0 : 1;
    if (bx != by) return bx - by;
    return x->y < y->y ? -1 : x->y > y->y;
}
static void do_mid(ll lo, ll hi, int w, int nw) {
    C = malloc(sizeof(E) * 60000);
    Zp = malloc(sizeof(E *) * 60000);
    E eM;
    ll stats[8] = {0}, bcount[3] = {0};
    for (ll M = lo; M <= hi; M++) {
        if (M % nw != w) continue;
        capcheck();
        Mg = M;
        eM.y = M;
        eM.beta = stform(M, M, &eM.f);
        if (eM.beta < 0) { stats[0]++; continue; }
        bcount[eM.beta]++;
        eM.flag = smflag(&eM, M);
        eMp = &eM;
        int nC = 0;
        nZ = 0;
        for (ll y = M / 7 + 1; y < M; y++) {
            E *e = &C[nC];
            e->y = y;
            e->beta = stform(y, M, &e->f);
            if (e->beta < 0) continue;
            e->flag = smflag(e, M);
            nC++;
            if (!packable(&e->f, &eM.f, M)) Zp[nZ++] = e;
        }
        qsort(Zp, nZ, sizeof(E *), cmpbeta);
        nseed = 0;
        for (int i = 0; i < nZ; i++) if (Zp[i]->beta <= 1) nseed++;
        cl = cl_sm = cl_sm_nf2p = surv = cl_nf2p_nosm = surv_nosm = 0;
        const char *st;
        if (eM.beta == 2 && nseed == 0) { st = "NOSEED"; stats[1]++; }
        else if (nZ < 6) { st = "SMALLZ"; stats[2]++; }
        else {
            st = "SEARCH"; stats[3]++;
            adj = calloc((size_t)nZ * nZ, 1);
            for (int i = 0; i < nZ; i++) for (int j = i + 1; j < nZ; j++)
                adj[(ll)i * nZ + j] = adj[(ll)j * nZ + i] = !packable(&Zp[i]->f, &Zp[j]->f, M);
            int ch[6];
            int *cand = malloc(sizeof(int) * (nZ + 1));
            if (eM.beta == 2) {
                for (int r = 0; r < nseed; r++) {      /* r = least-index seed of the 6-set (seeds sorted first) */
                    int m = 0;
                    for (int t = r + 1; t < nZ; t++) if (adj[(ll)r * nZ + t]) cand[m++] = t;
                    ch[0] = r;
                    rec(ch, 1, cand, m);
                }
            } else {
                for (int t = 0; t < nZ; t++) cand[t] = t;
                rec(ch, 0, cand, nZ);
            }
            free(cand);
            free(adj);
        }
        stats[4] += surv;
        stats[5] += cl_sm;
        printf("M %lld beta %d C %d Z %d seeds %d %s cl %lld cl_sm %lld cl_sm_nf2p %lld surv %lld | nosm: nf2p %lld surv %lld\n",
               M, eM.beta, nC, nZ, eM.beta == 2 ? nseed : -1, st, cl, cl_sm, cl_sm_nf2p, surv, cl_nf2p_nosm, surv_nosm);
        fflush(stdout);
    }
    printf("# mid %lld %lld w %d/%d: nostruct %lld beta0/1/2 %lld/%lld/%lld noseed %lld smallZ %lld search %lld "
           "leaves(SM) %lld survivors %lld packtests %lld cpu %.1f\n",
           lo, hi, w, nw, stats[0], bcount[0], bcount[1], bcount[2], stats[1], stats[2], stats[3], stats[5], stats[4],
           npack_calls, cpu());
}

/* ---------- the note's explicit constructions */
static ll smooth_part(const Fac *f) {
    ll s = 1;
    for (int i = 0; i < f->n; i++) if (f->p[i] <= 7) for (int k = 0; k < f->e[i]; k++) s *= f->p[i];
    return s;
}
static int caps3(ll q1, ll q2, ll q3, ll M) {          /* W' caps (6,3) for three pieces, any order */
    ll q[3] = {q1, q2, q3}, c[3];
    int nc = 0;
    for (int i = 0; i < 3; i++) if (q[i] > 1 && !isprime_ll(q[i])) c[nc++] = q[i];
    for (int i = 0; i < nc; i++) for (int j = i + 1; j < nc; j++) if (c[j] > c[i]) { ll t = c[i]; c[i] = c[j]; c[j] = t; }
    for (int i = 0; i < nc; i++) if (c[i] * (7 + i) > M) return 0;
    return 1;
}
static ll least_div_ge(ll s, ll num, ll den) {   /* least divisor d of s with d*den >= num, or -1 */
    ll best = -1;
    for (ll d = 1; d * d <= s; d++) if (s % d == 0) {
        ll e = s / d;
        if (d * den >= num && (best < 0 || d < best)) best = d;
        if (e * den >= num && (best < 0 || e < best)) best = e;
    }
    return best;
}
static int constr7S(const E *x, const E *z, ll M) {
    ll s = smooth_part(&x->f);
    if (z->beta == 2) {
        static const int T[7] = {7, 8, 9, 10, 12, 15, 25};
        int t = -1;
        for (int k = 0; k < 7; k++) if (s % T[k] == 0) { t = T[k]; break; }
        if (t < 0) return 0;
        ll pp = -1;
        for (int i = 0; i < z->f.n; i++) if (z->f.p[i] > 7 && (pp < 0 || z->f.p[i] < pp)) pp = z->f.p[i];
        ll q1 = x->y / t, q2 = t * pp, q3 = z->y / pp;
        if ((__int128)q1 * q2 * q3 != (__int128)x->y * z->y) return 0;
        return caps3(q1, q2, q3, M);
    } else {
        ll s2 = smooth_part(&z->f);
        ll a = least_div_ge(s, 8 * x->y, M), c = least_div_ge(s2, 9 * z->y, M);
        if (a < 0 || c < 0) return 0;
        return caps3(x->y / a, z->y / c, a * c, M);
    }
}
static void do_pairs(int argc, char **argv, int i0) {
    E *X = malloc(sizeof(E) * 400000);
    for (int ai = i0; ai < argc; ai++) {
        ll M = atoll(argv[ai]);
        int n = 0;
        for (ll y = M / 7 + 1; y <= M; y++) {
            E *e = &X[n];
            e->y = y;
            e->beta = stform(y, M, &e->f);
            if (e->beta >= 0) n++;
        }
        ll np = 0, notpack = 0, cfail = 0, cfail_pack = 0, nx = 0, ex1 = -1, ex2 = -1, cf1 = -1, cf2 = -1;
        for (int i = 0; i < n; i++) {
            if (X[i].beta > 1) continue;
            nx++;
            capcheck();
            for (int j = 0; j < n; j++) {
                if (j == i) continue;
                np++;
                int pk = packable(&X[i].f, &X[j].f, M);
                if (!pk) { notpack++; if (ex1 < 0) { ex1 = X[i].y; ex2 = X[j].y; } }
                if (!constr7S(&X[i], &X[j], M)) { cfail++; if (pk) cfail_pack++; if (cf1 < 0) { cf1 = X[i].y; cf2 = X[j].y; } }
            }
        }
        printf("PAIRS M %lld STform %d beta<=1 %lld pairs %lld not_packable %lld (first %lld %lld) "
               "construction_fail %lld (packable anyway %lld; first %lld %lld)\n",
               M, n, nx, np, notpack, ex1, ex2, cfail, cfail_pack, cf1, cf2);
        fflush(stdout);
    }
    printf("# pairs cpu %.1f\n", cpu());
}

/* ---------- random tests */
static ull rs;
static ull rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static ll rr(ll lo, ll hi) { if (hi < lo) return lo; return lo + (ll)(rnd() % (ull)(hi - lo + 1)); }
static ll rprime(ll lo, ll hi) {
    if (hi < lo) return -1;
    for (int k = 0; k < 100000; k++) { ll p = rr(lo, hi); if (isprime_ll(p)) return p; }
    return -1;
}
static ll rsmooth(ll lo, ll hi) {
    static const int P[8] = {2, 2, 2, 3, 3, 5, 5, 7};
    for (int k = 0; k < 500; k++) {
        ll v = 1;
        while (v < lo) v *= P[rnd() % 8];
        if (v <= hi) return v;
    }
    return -1;
}
static void mkE(E *e, ll y, ll M) { e->y = y; e->beta = stform(y, M, &e->f); e->flag = smflag(e, M); }
static void do_rand(ll nt, ll lo, ll hi) {
    ll cnt[6] = {0}, viol[6] = {0};
    for (ll it = 0; it < nt; it++) {
        if ((it & 63) == 0) capcheck();
        ll M = rr(lo, hi);
        double sg = sqrt(M / 7.0);
        ll plo = (ll)sg + 1, phi = (ll)(7 * sg);
        /* Lemma SM: x = a*u, z = c*w with primes a, c in [9x/M, sigma] (a = c allowed) */
        {
            ll a = rprime(2, (ll)sg), c = (rnd() % 4) ? rprime(2, (ll)sg) : a;
            if (a > 0 && c > 0) {
                ll ux = rr(M / (7 * a) + 1, (M / 9 < M / a ? M / 9 : M / a));
                ll uz = rr(M / (7 * c) + 1, (M / 9 < M / c ? M / 9 : M / c));
                ll x = a * ux, z = c * uz;
                if (x <= M && z <= M && 7 * x > M && 7 * z > M && x != z && 9 * x <= a * M && 9 * z <= c * M
                    && 7 * a * a <= M && 7 * c * c <= M) {
                    Fac fx, fz;
                    factor(x, &fx); factor(z, &fz);
                    cnt[0]++;
                    int pk = packable(&fx, &fz, M), co = caps3(x / a, z / c, a * c, M);
                    if (!pk || !co) { viol[0]++; printf("SMVIOL M %lld x %lld a %lld z %lld c %lld pk %d co %d\n", M, x, a, z, c, pk, co); }
                }
            }
        }
        /* Lemma 7S: x = s*p or x = s */
        ll x;
        if (rnd() % 5) {
            ll p = rprime(plo, phi);
            if (p < 0 || !band(p, M)) continue;
            ll s = rsmooth(M / (7 * p) + 1, M / p);
            if (s < 0) continue;
            x = s * p;
        } else {
            ll s = rsmooth(M / 7 + 1, M);
            if (s < 0) continue;
            x = s;
        }
        E ex;
        mkE(&ex, x, M);
        if (ex.beta < 0 || ex.beta > 1 || 7 * x <= M) continue;
        {   /* case A: z = s' p' q' */
            ll sp = rr(1, 6);
            ll p1 = rprime(plo, (ll)sqrt((double)M / sp));
            ll q1 = p1 > 0 ? rprime(p1, M / (sp * p1)) : -1;
            if (p1 > 0 && q1 > 0 && band(p1, M) && band(q1, M)) {
                ll z = sp * p1 * q1;
                if (z <= M && 7 * z > M && z != x) {
                    E ez;
                    mkE(&ez, z, M);
                    if (ez.beta == 2) {
                        cnt[1]++;
                        int pk = packable(&ex.f, &ez.f, M), co = constr7S(&ex, &ez, M);
                        if (!pk) { viol[1]++; printf("7SA_NOTPACK M %lld x %lld z %lld\n", M, x, z); }
                        if (!co && M >= 30625) { viol[2]++; printf("7SA_CONSTR M %lld x %lld z %lld\n", M, x, z); }
                    }
                }
            }
        }
        {   /* case B: z = s' p' or s' */
            ll z;
            if (rnd() % 3) {
                ll p = rprime(plo, phi);
                if (p < 0 || !band(p, M)) continue;
                ll s = rsmooth(M / (7 * p) + 1, M / p);
                if (s < 0) continue;
                z = s * p;
            } else {
                ll s = rsmooth(M / 7 + 1, M);
                if (s < 0) continue;
                z = s;
            }
            if (z != x && 7 * z > M) {
                E ez;
                mkE(&ez, z, M);
                if (ez.beta >= 0 && ez.beta <= 1) {
                    cnt[3]++;
                    int pk = packable(&ex.f, &ez.f, M), co = constr7S(&ex, &ez, M);
                    if (!pk) { viol[3]++; printf("7SB_NOTPACK M %lld x %lld z %lld\n", M, x, z); }
                    if (!co && M >= 24696) { viol[4]++; printf("7SB_CONSTR M %lld x %lld z %lld\n", M, x, z); }
                }
            }
        }
    }
    printf("# rand M in [%lld, %lld]: SM %lld (viol %lld); 7S-A %lld (not packable %lld, construction fail %lld); "
           "7S-B %lld (not packable %lld, construction fail %lld) cpu %.1f\n",
           lo, hi, cnt[0], viol[0], cnt[1], viol[1], viol[2], cnt[3], viol[3], viol[4], cpu());
}

/* ---------- D7 */
static int cmpll(const void *a, const void *b) { ll x = *(const ll *)a, y = *(const ll *)b; return x < y ? -1 : x > y; }
static void do_d7(ll NMAX) {
    static ll sm[400000];
    int n = 0;
    sm[n++] = 1;
    const int P[4] = {2, 3, 5, 7};
    for (int k = 0; k < 4; k++) {
        int cur = n;
        for (int i = 0; i < cur; i++) { ll v = sm[i]; while (v <= NMAX / P[k]) { v *= P[k]; sm[n++] = v; } }
    }
    ll bad1 = 0, bad2 = 0;
    static ll d[200000];
    for (int i = 0; i < n; i++) {
        ll s = sm[i];
        if (s >= 7) {
            int ok = 0;
            const int T[7] = {7, 8, 9, 10, 12, 15, 25};
            for (int k = 0; k < 7; k++) if (s % T[k] == 0) ok = 1;
            if (!ok) bad1++;
        }
        Fac f;
        factor(s, &f);
        int nd = 1;
        d[0] = 1;
        for (int j = 0; j < f.n; j++) {
            int cur = nd;
            for (int t = 0; t < cur; t++) { ll v = d[t]; for (int e = 1; e <= f.e[j]; e++) { v *= f.p[j]; d[nd++] = v; } }
        }
        qsort(d, nd, sizeof(ll), cmpll);
        for (int t = 1; t < nd; t++) if (d[t] > 7 * d[t - 1]) { bad2++; break; }
    }
    printf("# d7: %d 7-smooth N <= %lld; D7(i) failures %lld; N with a consecutive-divisor ratio > 7: %lld; cpu %.1f\n",
           n, NMAX, bad1, bad2, cpu());
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    if (!strcmp(argv[1], "mid")) { CAP = atof(argv[6]); do_mid(atoll(argv[2]), atoll(argv[3]), atoi(argv[4]), atoi(argv[5])); }
    else if (!strcmp(argv[1], "pairs")) { CAP = atof(argv[2]); do_pairs(argc, argv, 3); }
    else if (!strcmp(argv[1], "rand")) {
        rs = 0x9E3779B97F4A7C15ULL ^ ((ull)atoll(argv[3]) * 0x2545F4914F6CDD1DULL);
        CAP = atof(argv[6]);
        do_rand(atoll(argv[2]), atoll(argv[4]), atoll(argv[5]));
    }
    else if (!strcmp(argv[1], "d7")) do_d7(atoll(argv[2]));
    return 0;
}
