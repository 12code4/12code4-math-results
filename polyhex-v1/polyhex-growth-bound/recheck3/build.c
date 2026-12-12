/* build.c -- recheck3: independent construction of the polyhex DFS grammar.
 *
 * Hex cells in axial coordinates; the 19 cells of the radius-2 ball around a
 * node are indexed 0..18 and a "state" is a 19-bit mask in the node's own
 * normalised frame (node at origin, incoming direction rotated to 0, so the
 * parent sits at D[3] = (-1,0)).  The root has its own type (index 0), whose
 * frame is unrotated and which has no parent.
 *
 * Output (stdout): one line per monomial
 *     M <lhs_var> <k> <v1> ... <vk>
 * meaning  Y_lhs = x * ( ... + Y_v1 * ... * Y_vk + ... )  (repeats allowed and
 * mean coefficient > 1), preceded by type and variable tables.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const int DQ[6] = {1, 1, 0, -1, -1, 0};
static const int DR[6] = {0, -1, -1, 0, 1, 1};

static int cq[19], cr[19], ncell;
static int idx_of(int q, int r) {
    for (int i = 0; i < ncell; i++) if (cq[i] == q && cr[i] == r) return i;
    return -1;
}
static int hdist(int q, int r) { int s = -q - r; int a = abs(q), b = abs(r), c = abs(s); int m = a > b ? a : b; return m > c ? m : c; }
static void rot(int *q, int *r, int times) { /* R(q,r) = (q+r,-q), times mod 6 */
    times = ((times % 6) + 6) % 6;
    for (int t = 0; t < times; t++) { int nq = *q + *r, nr = -*q; *q = nq; *r = nr; }
}

static int T[6][19];   /* v-frame cell -> child-frame cell (child in dir d), or -1 */
static int U[6][19];   /* child-frame cell -> v-frame cell, or -1 */
static int ORIGIN, NB[6];
static unsigned BALLPAR; /* cells within dist 2 of parent (-1,0) in normalised frame */

static unsigned mapmask(unsigned m, const int *tab) {
    unsigned out = 0;
    for (int i = 0; i < ncell; i++) if ((m >> i) & 1u) { if (tab[i] >= 0) out |= 1u << tab[i]; }
    return out;
}

/* ---- types and exits ---- */
#define MAXT 4096
#define MAXE 64
static unsigned tmask[MAXT]; static int ntypes;   /* type 0 = root */
static unsigned exits[MAXT][MAXE]; static int nexit[MAXT];
static int changed;

static int get_type(unsigned m) {
    for (int t = 1; t < ntypes; t++) if (tmask[t] == m) return t;
    if (ntypes >= MAXT) { fprintf(stderr, "too many types\n"); exit(1); }
    tmask[ntypes] = m; nexit[ntypes] = 0; changed = 1;
    return ntypes++;
}
static int add_exit(int t, unsigned o) {
    for (int i = 0; i < nexit[t]; i++) if (exits[t][i] == o) return 0;
    if (nexit[t] >= MAXE) { fprintf(stderr, "too many exits\n"); exit(1); }
    exits[t][nexit[t]++] = o; changed = 1; return 1;
}
static int var_id(int t, unsigned o) { /* after closure: variables numbered type-major */
    int v = 0;
    for (int s = 0; s < t; s++) v += nexit[s];
    for (int i = 0; i < nexit[t]; i++) if (exits[t][i] == o) return v + i;
    fprintf(stderr, "missing var\n"); exit(1);
}

static int emit_mode; static int cur_lhs_type;
static int chain_vars[8]; static int chain_len;
static int kids[6], nkids;
static long nmono;

static void chain(int pos, unsigned Sv, unsigned outmask) {
    if (pos == nkids) {
        unsigned o = Sv & outmask;
        if (!emit_mode) add_exit(cur_lhs_type, o);
        else {
            printf("M %d %d", var_id(cur_lhs_type, o), chain_len);
            for (int i = 0; i < chain_len; i++) printf(" %d", chain_vars[i]);
            printf("\n"); nmono++;
        }
        return;
    }
    int d = kids[pos];
    unsigned entry = mapmask(Sv, T[d]);
    int ct = get_type(entry);
    int ne = nexit[ct];               /* snapshot: exits may grow during this pass */
    for (int i = 0; i < ne; i++) {
        unsigned o = exits[ct][i];
        unsigned back = mapmask(o, U[d]);
        if (emit_mode) chain_vars[chain_len++] = var_id(ct, o);
        chain(pos + 1, Sv | back, outmask);
        if (emit_mode) chain_len--;
    }
}

static void expand(int t) {
    static const int ROOTORD[6] = {0, 1, 2, 3, 4, 5};
    static const int NODEORD[5] = {5, 0, 1, 2, 4};
    const int *ord = t == 0 ? ROOTORD : NODEORD; int nord = t == 0 ? 6 : 5;
    unsigned S = tmask[t];
    int allowed[6], na = 0;
    for (int i = 0; i < nord; i++) if (!((S >> NB[ord[i]]) & 1u)) allowed[na++] = ord[i];
    unsigned Sv = S;
    for (int d = 0; d < 6; d++) Sv |= 1u << NB[d];
    unsigned outmask = t == 0 ? 0u : BALLPAR;
    cur_lhs_type = t;
    for (int sub = 0; sub < (1 << na); sub++) {
        nkids = 0;
        for (int i = 0; i < na; i++) if ((sub >> i) & 1) kids[nkids++] = allowed[i];
        chain_len = 0;
        chain(0, Sv, outmask);
    }
}

int main(void) {
    ncell = 0;
    for (int q = -2; q <= 2; q++) for (int r = -2; r <= 2; r++) if (hdist(q, r) <= 2) { cq[ncell] = q; cr[ncell] = r; ncell++; }
    ORIGIN = idx_of(0, 0);
    for (int d = 0; d < 6; d++) NB[d] = idx_of(DQ[d], DR[d]);
    BALLPAR = 0;
    for (int i = 0; i < ncell; i++) if (hdist(cq[i] + 1, cr[i]) <= 2) BALLPAR |= 1u << i;
    for (int d = 0; d < 6; d++) for (int i = 0; i < ncell; i++) {
        int q = cq[i] - DQ[d], r = cr[i] - DR[d]; rot(&q, &r, -d);
        T[d][i] = hdist(q, r) <= 2 ? idx_of(q, r) : -1;
        q = cq[i]; r = cr[i]; rot(&q, &r, d); q += DQ[d]; r += DR[d];
        U[d][i] = hdist(q, r) <= 2 ? idx_of(q, r) : -1;
    }
    /* sanity: T[d] maps child cell to origin, v to (-1,0) */
    for (int d = 0; d < 6; d++) {
        if (T[d][NB[d]] != ORIGIN || T[d][ORIGIN] != idx_of(-1, 0)) { fprintf(stderr, "frame bug\n"); return 1; }
        for (int i = 0; i < ncell; i++) if (T[d][i] >= 0 && U[d][T[d][i]] != i) { fprintf(stderr, "inverse bug\n"); return 1; }
    }
    ntypes = 1; tmask[0] = 1u << ORIGIN; nexit[0] = 0;   /* root */
    emit_mode = 0;
    int rounds = 0;
    do { changed = 0; for (int t = 0; t < ntypes; t++) expand(t); rounds++; } while (changed);
    int nvar = 0; for (int t = 0; t < ntypes; t++) nvar += nexit[t];
    printf("# cells=%d rounds=%d types=%d vars=%d\n", ncell, rounds, ntypes, nvar);
    for (int i = 0; i < ncell; i++) printf("C %d %d %d\n", i, cq[i], cr[i]);
    for (int t = 0; t < ntypes; t++) {
        printf("T %d %u %d", t, tmask[t], nexit[t]);
        for (int i = 0; i < nexit[t]; i++) printf(" %u", exits[t][i]);
        printf("\n");
    }
    emit_mode = 1; nmono = 0;
    for (int t = 0; t < ntypes; t++) expand(t);
    printf("# monomials=%ld\n", nmono);
    fprintf(stderr, "types=%d vars=%d monomials=%ld rounds=%d\n", ntypes, nvar, nmono, rounds);
    return 0;
}
