/* test_sym.c -- B_d-equivariance of the step function and invariance of the canonical form.
 * usage: test_sym d K ranks ntests
 * Random self-avoiding stored strings sigma (length 1..K-1, random walks), random signed permutations g:
 *   canon(g sigma) == canon(sigma);  accept(g sigma, g e) == accept(sigma, e);
 *   canon(tau(g sigma . g e)) == canon(tau(sigma . e)).
 * Also: canon(sigma) is itself a member of the orbit (re-canonicalising is idempotent).
 */
#include "zdcommon.h"

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }

int main(int argc, char **argv) {
    D = atoi(argv[1]); K = atoi(argv[2]); if (parse_ranks(argv[3])) return 1; long nt = atol(argv[4]);
    BITS = D <= 3 ? 3 : 4; build_ck();
    long bad = 0, done = 0;
    for (long it = 0; it < nt; it++) {
        int L = 1 + (int)(rnd() % (K - 1)), t[MAXL + 1];
        vtx path[MAXL + 2]; memset(path, 0, sizeof path); int ok = 1;
        for (int i = 0; i < L && ok; i++) {
            int tries = 0;
            for (;;) {
                int s = (int)(rnd() % (2 * D)); vtx w = path[i]; vstep(&w, s);
                int hit = 0; for (int k = 0; k <= i; k++) if (veq(&w, &path[k])) hit = 1;
                if (!hit) { t[i] = s; path[i + 1] = w; break; }
                if (++tries > 50) { ok = 0; break; }
            }
        }
        if (!ok) continue;
        /* random signed permutation */
        int perm[MAXD], sg[MAXD];
        for (int i = 0; i < D; i++) perm[i] = i;
        for (int i = D - 1; i > 0; i--) { int k = (int)(rnd() % (i + 1)); int x = perm[i]; perm[i] = perm[k]; perm[k] = x; }
        for (int i = 0; i < D; i++) sg[i] = (int)(rnd() & 1);
        #define G(dir) ((perm[(dir) >> 1] << 1) | (((dir) & 1) ^ sg[(dir) >> 1]))
        int gt[MAXL + 1]; for (int i = 0; i < L; i++) gt[i] = G(t[i]);
        if (canon_key(t, L) != canon_key(gt, L)) bad++;
        int c[MAXL + 1]; decode_key(canon_key(t, L), c);
        if (canon_key(c, L) != canon_key(t, L)) bad++;
        for (int e = 0; e < 2 * D; e++) {
            int n1[MAXL + 1], n2[MAXL + 1], l1, l2;
            int a1 = step_fn(t, L, e, n1, &l1), a2 = step_fn(gt, L, G(e), n2, &l2);
            if (a1 != a2) bad++;
            else if (a1 && (l1 != l2 || canon_key(n1, l1) != canon_key(n2, l2))) bad++;
            done++;
        }
    }
    printf("test_sym d=%d K=%d: %ld (sigma,g,e) triples, %ld failures\n", D, K, done, bad);
    return bad ? 2 : 0;
}
