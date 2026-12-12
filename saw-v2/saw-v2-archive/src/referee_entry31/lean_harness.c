/* Referee of Entry 31 (Claude, 2026-11-26): comparison harness for the --lean path of bridges_per.c.
 * It #includes the code under review (main renamed) so that the SAME gen() feeds both table builders, and
 * compares, for one start class i and spans Wlo..Whi:
 *   (1) structure: state count and move count (edges + completions) of every stage, tm_build vs lean_build;
 *   (2) a numbering-independent fingerprint of the two matrices: integer propagation mod 2^64 with weights
 *       1, c, c^2 (c odd, two values), R rows; after every stage the multiset hash sum_t mix(v_t) and the
 *       number of nonzero entries, and the completion sums, must agree (integer arithmetic is exact mod 2^64,
 *       so summation order is irrelevant; a dropped, duplicated or mis-indexed move changes the hash);
 *   (3) exact series b_{n,W}^{ij} mod 2^64 for n <= NMAX from both tables (SER lines, compared here and with
 *       an independent DFS by indep_dfs.c);
 *   (4) values at x: CERT (two-sided eval_cert), TMLOW (eval_cert lower-only pass, the stored-matrix exact
 *       pass of the top span), LEANLOW (lean_top's pass, K = 0), printed in hex for an exact rational
 *       comparison by compare_lean.py.
 * Build: gcc -O2 -fopenmp -frounding-math -I<dir of bridges_per.c> -o lh lean_harness.c -lm
 * Usage: lh LAT HA HB SC SD i Wlo Whi X NMAX [ROWS]      (NMAX = 0: skip the series) */
#define main bper_main_unused
#include "bridges_per.c"
#undef main

static inline uint64_t mix64(uint64_t z) { z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }

typedef struct { uint64_t h, nnz; } FP;
static FP fp_of(const uint64_t *v, uint32_t n) { FP r = {0, 0}; for (uint32_t i = 0; i < n; i++) if (v[i]) { r.h += mix64(v[i]); r.nnz++; } return r; }

/* integer propagation, tm side (pull CSR) */
static void tm_int_stage(const Stage *s, const uint64_t *f, uint64_t *g, const uint64_t *w, uint64_t *comp) {
    for (uint32_t t = 0; t < s->nout; t++) { uint64_t a = 0; for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) a += w[s->ex[e]] * f[s->src[e]]; g[t] = a; }
    for (uint64_t c = 0; c < s->ncomp; c++) comp[s->cj[c]] += w[s->cex[c]] * f[s->csrc[c]];
}
/* integer propagation, lean side (push, packed moves) */
static void lean_int_stage(const LStage *A, uint32_t nn, const uint64_t *f, uint64_t *g, const uint64_t *w, uint64_t *comp) {
    memset(g, 0, (size_t)nn * 8);
    uint64_t m = 0;
    for (uint32_t i = 0; i < A->n; i++) {
        uint32_t c = A->cnt[i];
        for (uint32_t k = 0; k < c; k++, m++) {
            uint32_t code = A->mv[m]; uint64_t val = w[(code >> 29) & 3] * f[i];
            if (code & 0x80000000u) comp[code & 0x1fffffffu] += val; else g[code & 0x1fffffffu] += val;
        }
    }
    if (m != A->nm) die("harness: move count mismatch in lean stage");
}

int main(int argc, char **argv) {
    if (argc < 11) { fprintf(stderr, "usage: lh LAT HA HB SC SD i Wlo Whi X NMAX [ROWS]\n"); return 1; }
    read_lat(argv[1]);
    HA = atol(argv[2]); HB = atol(argv[3]); SC = atol(argv[4]); SD = atol(argv[5]);
    int ci = atoi(argv[6]), Wlo = atoi(argv[7]), Whi = atoi(argv[8]);
    double x = strtod(argv[9], NULL); int NMAX = atoi(argv[10]); int R = argc > 11 ? atoi(argv[11]) : 40;
    NSTART = C; for (int c = 0; c < C; c++) STARTS[c] = c;
    omp_set_num_threads(1);
    printf("# lean_harness: %s h=%ldx+%ldy s=%ldx+%ldy i=%d W=%d..%d x=%a NMAX=%d ROWS=%d\n", argv[1], HA, HB, SC, SD, ci, Wlo, Whi, x, NMAX, R);
    printf("XC %a %.17g\n", x, x);
    long bad = 0;
    for (int W = Wlo; W <= Whi; W++) {
        if (!has_top(ci, W)) continue;
        double t0 = now();
        TM *tm = tm_build(ci, W);
        LInfo li; LStage *L = lean_build(ci, W, 0, &li);
        int P = tm->P; if (li.P != P) die("P differs");
        /* (1) structure */
        int sbad = !li.closed || li.dropped; uint64_t tmmoves = 0;
        for (int p = 0; p < P; p++) {
            tmmoves += tm->sg[p].nedge + tm->sg[p].ncomp;
            if (tm->S[p].n != L[p].n) sbad = 1;
            if (tm->sg[p].nedge + tm->sg[p].ncomp != L[p].nm) sbad = 1;
        }
        printf("STRUCT i=%d W=%d P=%d states tm=%llu lean=%llu moves tm=%llu lean=%llu closed=%d dropped=%llu %s\n", ci, W, P,
               (unsigned long long)tm->nstates, (unsigned long long)li.total, (unsigned long long)tmmoves, (unsigned long long)li.nmoves,
               li.closed, (unsigned long long)li.dropped, sbad ? "BAD" : "ok");
        bad += sbad;
        /* (2) fingerprints */
        uint32_t M = tm_maxsize(tm);
        uint64_t *f1 = xcalloc(M + 1, 8), *g1 = xcalloc(M + 1, 8), *f2 = xcalloc(M + 1, 8), *g2 = xcalloc(M + 1, 8);
        uint64_t cs[2] = {0x9E3779B97F4A7C15ULL, 0xD1B54A32D192ED03ULL};
        long fbad = 0, ncmp = 0;
        uint8_t **seen = xcalloc(P, sizeof(uint8_t *)); uint64_t nseen = 0;
        for (int p = 0; p < P; p++) seen[p] = xcalloc(tm->S[p].n + 1, 1);
        for (int q = 0; q < 2; q++) {
            uint64_t w[3] = {1, cs[q], cs[q] * cs[q]};
            memset(f1, 0, (size_t)(M + 1) * 8); memset(f2, 0, (size_t)(M + 1) * 8); f1[tm->init] = 1; f2[0] = 1;
            uint64_t c1[MAXC] = {0}, c2[MAXC] = {0};
            for (int row = 0; row < R; row++) for (int p = 0; p < P; p++) {
                uint32_t nn = L[(p + 1) % P].n;
                tm_int_stage(&tm->sg[p], f1, g1, w, c1);
                lean_int_stage(&L[p], nn, f2, g2, w, c2);
                FP a = fp_of(g1, tm->sg[p].nout), b = fp_of(g2, nn);
                if (q == 0) { uint8_t *sn = seen[(p + 1) % P]; for (uint32_t t = 0; t < tm->sg[p].nout; t++) if (g1[t] && !sn[t]) { sn[t] = 1; nseen++; } }
                fbad += a.h != b.h || a.nnz != b.nnz; ncmp++;
                uint64_t *t = f1; f1 = g1; g1 = t; t = f2; f2 = g2; g2 = t;
            }
            for (int j = 0; j < C; j++) fbad += c1[j] != c2[j];
        }
        if (!seen[0][tm->init]) nseen++;
        for (int p = 0; p < P; p++) free(seen[p]); free(seen);
        printf("FINGERPRINT i=%d W=%d rows=%d stages_compared=%ld coverage=%llu/%llu mismatches=%ld %s\n", ci, W, R, ncmp,
               (unsigned long long)nseen, (unsigned long long)tm->nstates, fbad, fbad ? "BAD" : "ok");
        bad += fbad;
        free(f1); free(g1); free(f2); free(g2);
        /* (3) series mod 2^64 */
        if (NMAX > 0) {
            int Ln = NMAX + 1;
            uint64_t *a1 = xcalloc((size_t)(M + 1) * Ln, 8), *b1 = xcalloc((size_t)(M + 1) * Ln, 8);
            uint64_t *a2 = xcalloc((size_t)(M + 1) * Ln, 8), *b2 = xcalloc((size_t)(M + 1) * Ln, 8);
            uint64_t s1[MAXC][128], s2[MAXC][128]; memset(s1, 0, sizeof s1); memset(s2, 0, sizeof s2);
            if (Ln > 128) die("NMAX <= 127");
            a1[(size_t)tm->init * Ln] = 1; a2[0] = 1;
            for (int row = 0; row < 100000; row++) {
                int any = 0;
                for (int p = 0; p < P; p++) {
                    const Stage *s = &tm->sg[p]; const LStage *A = &L[p]; uint32_t nn = L[(p + 1) % P].n;
                    memset(b1, 0, (size_t)s->nout * Ln * 8); memset(b2, 0, (size_t)nn * Ln * 8);
                    for (uint32_t t = 0; t < s->nout; t++) for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) {
                        int o = s->ex[e]; uint64_t *src = a1 + (size_t)s->src[e] * Ln, *dst = b1 + (size_t)t * Ln;
                        for (int n = 0; n + o < Ln; n++) dst[n + o] += src[n];
                    }
                    for (uint64_t c = 0; c < s->ncomp; c++) { int o = s->cex[c]; uint64_t *src = a1 + (size_t)s->csrc[c] * Ln; for (int n = 0; n + o < Ln; n++) s1[s->cj[c]][n + o] += src[n]; }
                    uint64_t m = 0;
                    for (uint32_t i = 0; i < A->n; i++) for (uint32_t k = 0; k < A->cnt[i]; k++, m++) {
                        uint32_t code = A->mv[m]; int o = (code >> 29) & 3; uint64_t *src = a2 + (size_t)i * Ln;
                        uint64_t *dst = (code & 0x80000000u) ? s2[code & 0x1fffffffu] : b2 + (size_t)(code & 0x1fffffffu) * Ln;
                        for (int n = 0; n + o < Ln; n++) dst[n + o] += src[n];
                    }
                    uint64_t *t = a1; a1 = b1; b1 = t; t = a2; a2 = b2; b2 = t;
                    for (size_t z = 0; z < (size_t)nn * Ln; z++) if (a2[z]) { any = 1; break; }
                    if (!any) for (size_t z = 0; z < (size_t)s->nout * Ln; z++) if (a1[z]) { any = 1; break; }
                }
                if (!any) break;
            }
            long sbad2 = 0;
            for (int j = 0; j < C; j++) {
                int nz = 0; for (int n = 0; n < Ln; n++) { nz |= s1[j][n] != 0 || s2[j][n] != 0; sbad2 += s1[j][n] != s2[j][n]; }
                if (!nz) continue;
                printf("SER %d %d %d", ci, W, j); for (int n = 0; n < Ln; n++) printf(" %llu", (unsigned long long)s2[j][n]); printf("\n");
            }
            printf("SERIES i=%d W=%d tm_vs_lean_mismatches=%ld %s\n", ci, W, sbad2, sbad2 ? "BAD" : "ok");
            bad += sbad2;
            free(a1); free(b1); free(a2); free(b2);
        }
        /* (4) values */
        Res rc = eval_cert(tm, x, 1);
        if (!rc.certified) die("tail certificate failed");
        Res rl = eval_cert(tm, x, 0);
        double slo[MAXC]; uint64_t np = 0;
        int rows = lean_pass(L, P, x, FE_DOWNWARD, 0, 0, slo, &np, NULL);
        for (int j = 0; j < C; j++) {
            if (rc.Plo[j] == 0 && rc.Phi[j] == 0 && rl.Plo[j] == 0 && slo[j] == 0) continue;
            printf("CERT %d %d %d %a %a %a %a\n", ci, W, j, rc.Plo[j], rc.Phi[j], rc.chi[j], rc.theta);
            printf("TMLOW %d %d %d %a %d\n", ci, W, j, rl.Plo[j], rl.rows);
            printf("LEANLOW %d %d %d %a %d\n", ci, W, j, slo[j], rows);
        }
        printf("# i=%d W=%d states=%llu (%.1fs, rss=%ldMB)\n", ci, W, (unsigned long long)tm->nstates, now() - t0, rss_mb());
        fflush(stdout);
        tm_free(tm); lean_free(L, &li);
    }
    printf("HARNESS %s (%ld problems)\n", bad ? "BAD" : "ALL OK", bad);
    return bad != 0;
}
