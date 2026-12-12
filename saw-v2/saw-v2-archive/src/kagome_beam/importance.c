/* importance.c -- diagnostic (no rigour claimed, round-to-nearest): how much of B_W^{i.}(x) survives a STATIC
 * truncation of the strip transfer matrix of bridges_per.c to a fraction q of its states, chosen by
 *   (a) forward mass F_p(s) = sum_R f_{R,p}(s)          (what a value beam sees), or
 *   (b) importance F_p(s) g_p(s), g = backward completion weight (exact, from the full matrix).
 * Prints the relative deficit 1 - B_S / B for several q.  Claude, 2026-11-26.
 * Build: gcc -O2 -fopenmp -frounding-math -o imp importance.c -lm   (includes ../bridges_per.c)
 * Usage: imp LAT HA HB SC SD START W X q1,q2,..                                                     */
#define main bper_main
#include "../bridges_per.c"
#undef main

static int cmpd(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return x < y ? 1 : x > y ? -1 : 0; }

/* lower-type pass (nearest) with a 0/1 mask per (stage, state); returns sum_j B^{ij} */
static double masked(const TM *tm, double x, unsigned char **mask, double *Fout_dummy) {
    (void)Fout_dummy;
    int P = tm->P; uint32_t M = tm_maxsize(tm);
    double *a = xcalloc(M, 8), *b = xcalloc(M, 8), tot = 0, last = -1; int stable = 0;
    a[tm->init] = mask[0][tm->init] ? 1.0 : 0.0;
    double w[3] = {1, x, x * x};
    for (int row = 0; row < MAXROWS; row++) {
        double c = 0;
        for (int p = 0; p < P; p++) {
            const Stage *s = &tm->sg[p]; int q = (p + 1) % P;
            for (uint32_t t = 0; t < s->nout; t++) {
                double acc = 0;
                if (mask[q][t]) for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) acc += w[s->ex[e]] * a[s->src[e]];
                b[t] = acc;
            }
            for (uint64_t k = 0; k < s->ncomp; k++) c += w[s->cex[k]] * a[s->csrc[k]];
            double *z = a; a = b; b = z;
        }
        tot += c;
        if (tot > 0 && last >= 0 && tot - last <= 1e-16 * tot) { if (++stable >= 3) break; } else stable = 0;
        last = tot;
    }
    free(a); free(b);
    return tot;
}

int main(int argc, char **argv) {
    if (argc < 10) { fprintf(stderr, "usage\n"); return 1; }
    read_lat(argv[1]);
    HA = atol(argv[2]); HB = atol(argv[3]); SC = atol(argv[4]); SD = atol(argv[5]);
    int ci = atoi(argv[6]), W = atoi(argv[7]); double x = strtod(argv[8], NULL);
    double qs[16]; int nq = 0; char *pp = argv[9];
    while (*pp && nq < 16) { qs[nq++] = strtod(pp, &pp); if (*pp == ',') pp++; }
    double t0 = now();
    TM *tm = tm_build(ci, W);
    int P = tm->P; uint32_t M = tm_maxsize(tm);
    printf("# i=%d W=%d P=%d states=%llu maxstage=%u (%.1fs)\n", ci, W, P, (unsigned long long)tm->nstates, M, now() - t0);
    double w[3] = {1, x, x * x};
    /* forward: F_p = sum_R f_{R,p} (f at the INPUT of stage p) */
    double **F = xmalloc(P * sizeof(double *)), **G = xmalloc(P * sizeof(double *));
    for (int p = 0; p < P; p++) { F[p] = xcalloc(tm->S[p].n, 8); G[p] = xcalloc(tm->S[p].n, 8); }
    double *a = xcalloc(M, 8), *b = xcalloc(M, 8), tot = 0, last = -1; int stable = 0, rows = 0;
    a[tm->init] = 1.0;
    for (int row = 0; row < MAXROWS; row++) {
        double c = 0;
        for (int p = 0; p < P; p++) {
            for (uint32_t i = 0; i < tm->S[p].n; i++) F[p][i] += a[i];
            const Stage *s = &tm->sg[p];
            for (uint32_t t = 0; t < s->nout; t++) { double acc = 0; for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) acc += w[s->ex[e]] * a[s->src[e]]; b[t] = acc; }
            for (uint64_t k = 0; k < s->ncomp; k++) c += w[s->cex[k]] * a[s->csrc[k]];
            double *z = a; a = b; b = z;
        }
        tot += c; rows = row + 1;
        if (tot > 0 && last >= 0 && tot - last <= 1e-16 * tot) { if (++stable >= 3) break; } else stable = 0;
        last = tot;
    }
    double Btot = tot;
    /* backward: g_p(s) = sum_{s->t} w g_{p+1}(t) + sum_comp w, iterated to the fixed point */
    double *g0 = xcalloc(tm->S[0].n, 8);
    for (int it = 0; it < rows + 50; it++) {
        double *gn = g0;   /* g at stage P == stage 0 of the next row */
        for (int p = P - 1; p >= 0; p--) {
            const Stage *s = &tm->sg[p];
            double *gp = xcalloc(tm->S[p].n, 8);
            for (uint32_t t = 0; t < s->nout; t++) for (uint32_t e = s->off[t]; e < s->off[t + 1]; e++) gp[s->src[e]] += w[s->ex[e]] * gn[t];
            for (uint64_t k = 0; k < s->ncomp; k++) gp[s->csrc[k]] += w[s->cex[k]];
            memcpy(G[p], gp, tm->S[p].n * 8);
            if (gn != g0) {}
            gn = G[p];
            free(gp);
        }
        memcpy(g0, G[0], tm->S[0].n * 8);
    }
    printf("# B = %.15e rows=%d; check g_0(init) = %.15e\n", Btot, rows, G[0][tm->init]);
    /* rank all (p, s) by F and by F*g */
    uint64_t N = tm->nstates; double *key = xmalloc(N * 8);
    for (int crit = 0; crit < 2; crit++) {
        uint64_t k = 0;
        for (int p = 0; p < P; p++) for (uint32_t i = 0; i < tm->S[p].n; i++) key[k++] = crit ? F[p][i] * G[p][i] : F[p][i];
        double *srt = xmalloc(N * 8); memcpy(srt, key, N * 8); qsort(srt, N, 8, cmpd);
        for (int iq = 0; iq < nq; iq++) {
            uint64_t keep = (uint64_t)(qs[iq] * N); if (keep < 1) keep = 1; if (keep > N) keep = N;
            double thr = srt[keep - 1];
            unsigned char **mask = xmalloc(P * sizeof(void *)); uint64_t kept = 0; k = 0;
            for (int p = 0; p < P; p++) { mask[p] = xcalloc(tm->S[p].n, 1); for (uint32_t i = 0; i < tm->S[p].n; i++, k++) if (key[k] >= thr && key[k] > 0) { mask[p][i] = 1; kept++; } }
            double Bs = masked(tm, x, mask, NULL);
            printf("%s q=%.3f kept=%llu (%.3f) deficit=%.4e\n", crit ? "F*g" : "F  ", qs[iq], (unsigned long long)kept, (double)kept / N, 1 - Bs / Btot);
            fflush(stdout);
            for (int p = 0; p < P; p++) free(mask[p]); free(mask);
        }
        free(srt);
    }
    return 0;
}
