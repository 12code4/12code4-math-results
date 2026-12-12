/* r51_low_check_claude.c -- R51, referee of Entry 202 (g(7) on 125 <= M <= 440) (Claude Opus 5.5 agent, 2026-11-28).
 * Adapted from R48's src/r48_ms_check_claude.c (refereed in Entry 199): its helpers factor / isprime_ll / omega /
 * band / packable (brute divisor-triple pair test) / stform / smflag are copied verbatim (lines 32-136 of R48).
 * Shares no code with low_scope_claude.py / largeM3_ms_claude.py / l3_zv_claude.py.
 *
 * Changes for M < 441 (Entry 202's Lemma NF-G):
 *   G(M) = GS(M; 7): d in [2, M] with no factorisation d = u*v into two W' pieces at level 7 (each piece 1, prime,
 *          or composite; composite pieces sorted descending <= M/8, M/9), by brute force over divisors v <= sqrt d.
 *   search: every 6-subset of Z(M) (ST-form y in (M/7, M), {y, M} not packable), pairwise not packable, NO seed
 *          restriction; leaf filters: <= 1 SM-flagged element (M included), NF2' (every prime >= 7 in >= 3 of the 7),
 *          NF0 for every b, NF2 for every a not in G(M) and every b != a.
 *   prune (option PRUNE=1; my own formulation): at a node with k slots left, every prime p >= 7 already present in
 *          c < 3 elements needs 3 - c <= k and >= 3 - c carriers among the remaining candidates.  No "sum" prune.
 *          PRUNE=0: no prune at all (every 6-clique is a leaf).
 *
 * modes
 *   gs MLO MHI                       print "G M d1 d2 .." for every M
 *   run PRUNE CAPSEC M1 M2 ...       per-M search; prints SURV lines (sorted sets) and one "M ..." line per M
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


/* ---------- G(M) by brute force */
static int comp_ll(ll v) { return v > 1 && !isprime_ll(v); }
static int pack72(ll d, ll M) {          /* d = u*v, u >= v, W' at (7,2): composite pieces desc <= M/8, M/9 */
    for (ll v = 1; v * v <= d; v++) {
        if (d % v) continue;
        ll u = d / v;
        ll c[2]; int nc = 0;
        if (comp_ll(u)) c[nc++] = u;
        if (comp_ll(v)) c[nc++] = v;
        int ok = 1;
        for (int k = 0; k < nc; k++) if (c[k] * (8 + k) > M) ok = 0;    /* u >= v: already descending */
        if (ok) return 1;
    }
    return 0;
}
static ll Gs[64]; static int nG;
static void compute_G(ll M) {
    nG = 0;
    for (ll d = 2; d <= M; d++) if (!pack72(d, M)) { if (nG >= 64) { fprintf(stderr, "nG\n"); exit(2); } Gs[nG++] = d; }
}
static int inG(ll y) { for (int i = 0; i < nG; i++) if (Gs[i] == y) return 1; return 0; }

/* ---------- leaf filters */
typedef struct { ll y; Fac f; int beta; int flag; int ing; int nb; ll big[2]; } X;
static int nf2p(X **A, int n) {
    for (int i = 0; i < n; i++) for (int k = 0; k < A[i]->f.n; k++) {
        ll p = A[i]->f.p[k];
        if (p < 7) continue;
        int c = 0;
        for (int j = 0; j < n; j++) if (A[j]->y % p == 0) c++;
        if (c < 3) return 0;
    }
    return 1;
}
/* shared part of A[b] in A minus {A[a]} (a = -1: nothing removed); *om = Omega of it */
static ll shared(X **A, int n, int b, int a, int *om) {
    ll r = 1; int o = 0;
    for (int k = 0; k < A[b]->f.n; k++) {
        ll p = A[b]->f.p[k];
        int sh = 0;
        for (int j = 0; j < n; j++) if (j != b && j != a && A[j]->y % p == 0) { sh = 1; break; }
        if (sh) { for (int t = 0; t < A[b]->f.e[k]; t++) r *= p; o += A[b]->f.e[k]; }
    }
    *om = o;
    return r;
}
static int nf0(X **A, int n, ll M) {
    for (int b = 0; b < n; b++) { int o; ll r = shared(A, n, b, -1, &o); if (o < 2 || 9 * r <= M) return 0; }
    return 1;
}
static int nf2g(X **A, int n, ll M) {
    for (int a = 0; a < n; a++) {
        if (A[a]->ing) continue;
        for (int b = 0; b < n; b++) {
            if (b == a) continue;
            int o; ll r = shared(A, n, b, a, &o);
            if (o < 2 || 7 * r <= M) return 0;
        }
    }
    return 1;
}

/* ---------- search */
static X *Cs; static X **Zp; static unsigned char *adj; static int nZ; static X *eMp; static ll Mg;
static int PRUNE;
static ll leaves, k_sm, k_nf2p, k_nf0, k_nf2, nsurv, pruned;
static int ch[6];
static ll pr[32]; static int prc[32]; static int npr;     /* carriers among chosen + M, primes >= 7 */
static void addp(ll p, int d) {
    for (int i = 0; i < npr; i++) if (pr[i] == p) { prc[i] += d; return; }
    if (npr >= 32) { fprintf(stderr, "npr\n"); exit(2); }
    pr[npr] = p; prc[npr] = d; npr++;
}
static void addX(X *x, int d) { for (int i = 0; i < x->nb; i++) addp(x->big[i], d); }
static void leaf(void) {
    X *A[7];
    for (int k = 0; k < 6; k++) A[k] = Zp[ch[k]];
    A[6] = eMp;
    leaves++;
    if ((leaves & 0x3fff) == 0) capcheck();
    int fl = 0;
    for (int k = 0; k < 7; k++) fl += A[k]->flag;
    if (fl > 1) { k_sm++; return; }
    if (!nf2p(A, 7)) { k_nf2p++; return; }
    if (!nf0(A, 7, Mg)) { k_nf0++; return; }
    if (!nf2g(A, 7, Mg)) { k_nf2++; return; }
    nsurv++;
    ll s[7];
    for (int k = 0; k < 7; k++) s[k] = A[k]->y;
    for (int i = 0; i < 7; i++) for (int j = i + 1; j < 7; j++) if (s[j] < s[i]) { ll t = s[i]; s[i] = s[j]; s[j] = t; }
    printf("SURV %lld", Mg);
    for (int k = 0; k < 7; k++) printf(" %lld", s[k]);
    printf("\n");
}
static void rec(int d, const int *cand, int nc) {
    if (d == 6) { leaf(); return; }
    int k = 6 - d;
    if (PRUNE) {
        for (int i = 0; i < npr; i++) {
            if (prc[i] == 0 || prc[i] >= 3) continue;
            int need = 3 - prc[i];
            if (need > k) { pruned++; return; }
            int have = 0;
            for (int t = 0; t < nc && have < need; t++) {
                X *x = Zp[cand[t]];
                for (int q = 0; q < x->nb; q++) if (x->big[q] == pr[i]) { have++; break; }
            }
            if (have < need) { pruned++; return; }
        }
    }
    int *nc2 = malloc(sizeof(int) * (nc + 1));
    for (int t = 0; t < nc; t++) {
        if (nc - t < k) break;
        int v = cand[t], m = 0;
        for (int u = t + 1; u < nc; u++) if (adj[(ll)v * nZ + cand[u]]) nc2[m++] = cand[u];
        if (m < k - 1) continue;
        ch[d] = v;
        addX(Zp[v], 1);
        rec(d + 1, nc2, m);
        addX(Zp[v], -1);
    }
    free(nc2);
}
static void fillX(X *e, ll y, ll M) {
    e->y = y;
    e->beta = stform(y, M, &e->f);
    if (e->beta < 0) return;
    E tmp; tmp.y = y; tmp.f = e->f;
    e->flag = smflag(&tmp, M);
    e->ing = inG(y);
    e->nb = 0;
    for (int i = 0; i < e->f.n; i++) if (e->f.p[i] >= 7) {
        if (e->nb >= 2) { fprintf(stderr, "nb>2\n"); exit(2); }
        e->big[e->nb++] = e->f.p[i];
    }
}
static void do_run(int argc, char **argv, int i0) {
    Cs = malloc(sizeof(X) * 4000);
    Zp = malloc(sizeof(X *) * 4000);
    X eM;
    for (int ai = i0; ai < argc; ai++) {
        ll M = atoll(argv[ai]);
        double t0 = cpu();
        Mg = M;
        compute_G(M);
        fillX(&eM, M, M);
        printf("# M %lld G", M);
        for (int i = 0; i < nG; i++) printf(" %lld", Gs[i]);
        printf("\n");
        if (eM.beta < 0) { printf("M %lld NOSTRUCT\n", M); continue; }
        eMp = &eM;
        int nC = 0; nZ = 0;
        for (ll y = M / 7 + 1; y < M; y++) {
            X *e = &Cs[nC];
            fillX(e, y, M);
            if (e->beta < 0) continue;
            nC++;
            if (!packable(&e->f, &eM.f, M)) Zp[nZ++] = e;
        }
        leaves = k_sm = k_nf2p = k_nf0 = k_nf2 = nsurv = pruned = 0;
        adj = calloc((size_t)nZ * nZ + 1, 1);
        for (int i = 0; i < nZ; i++) for (int j = i + 1; j < nZ; j++)
            adj[(ll)i * nZ + j] = adj[(ll)j * nZ + i] = !packable(&Zp[i]->f, &Zp[j]->f, M);
        npr = 0;
        addX(&eM, 1);
        int *cand = malloc(sizeof(int) * (nZ + 1));
        for (int t = 0; t < nZ; t++) cand[t] = t;
        if (nZ >= 6) rec(0, cand, nZ);
        free(cand); free(adj);
        printf("M %lld C %d Z %d prune %d leaves %lld pruned %lld kill_sm %lld kill_nf2p %lld kill_nf0 %lld kill_nf2 %lld surv %lld cpu %.2f\n",
               M, nC, nZ, PRUNE, leaves, pruned, k_sm, k_nf2p, k_nf0, k_nf2, nsurv, cpu() - t0);
        fflush(stdout);
    }
    printf("# run cpu %.1f\n", cpu());
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    if (!strcmp(argv[1], "gs")) {
        ll lo = atoll(argv[2]), hi = atoll(argv[3]);
        for (ll M = lo; M <= hi; M++) {
            compute_G(M);
            printf("G %lld", M);
            for (int i = 0; i < nG; i++) printf(" %lld", Gs[i]);
            printf("\n");
        }
    } else if (!strcmp(argv[1], "run")) {
        PRUNE = atoi(argv[2]);
        CAP = atof(argv[3]);
        do_run(argc, argv, 4);
    }
    return 0;
}
