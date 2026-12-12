/*
 * n5_atom_search.c - Atom Search for 4-element and 5-element Self-Covering Models
 * Erdős Problem #708 (g(5) = 6 via atom search)
 *
 * Usage:
 *   ./n5_atom_search --abstract        Run 4-element abstract self-covering search (validation)
 *   ./n5_atom_search --abstract2       Run 4-element two-phase search (validation)
 *   ./n5_atom_search                   Run 5-element abstract self-covering search
 *   ./n5_atom_search --time <seconds>  Run 5-element search with time cap (e.g., 14400 for 4 hours)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <time.h>
#include <stdint.h>

#define BIG 6

static int gcd(int a, int b) {
    while (b) {
        int t = a % b;
        a = b;
        b = t;
    }
    return a;
}

// ============================================================================
// 4-ELEMENT MODEL (--abstract / --abstract2)
// ============================================================================

// 4 elements {0,1,2,3}. 11 atoms (subsets of size >= 2):
// g (0123), mu0 (123), mu1 (023), mu2 (013), mu3 (012),
// r01 (01), r02 (02), r03 (03), r12 (12), r13 (13), r23 (23)

static const int N4 = 4;
static const int NA4 = 11;
static const char *names4[11] = {
    "g", "mu0", "mu1", "mu2", "mu3",
    "r01", "r02", "r03", "r12", "r13", "r23"
};

// Bitmask of elements for each atom
static const int atom_masks4[11] = {
    15, // g    (0123) -> 1|2|4|8 = 15
    14, // mu0  (123)  -> 2|4|8 = 14
    13, // mu1  (023)  -> 1|4|8 = 13
    11, // mu2  (013)  -> 1|2|8 = 11
    7,  // mu3  (012)  -> 1|2|4 = 7
    3,  // r01  (01)   -> 1|2 = 3
    5,  // r02  (02)   -> 1|4 = 5
    9,  // r03  (03)   -> 1|8 = 9
    6,  // r12  (12)   -> 2|4 = 6
    10, // r13  (13)   -> 2|8 = 10
    12  // r23  (23)   -> 4|8 = 12
};

// Atom indices for each element
static int el_atoms4[4][11];
static int el_atoms_count4[4];

// Pair indices for x/y ratio
typedef struct {
    int x, y;
    int ix_atoms[11];
    int ix_count;
    int iy_atoms[11];
    int iy_count;
} Pair4;

static Pair4 pairs4[6]; // 4 choose 2 = 6 pairs

// Upward bounds
typedef struct {
    int atoms[11];
    int count;
    int bound;
} UpBound;

static UpBound ups4[100];
static int ups_count4 = 0;

static UpBound exmins4[4];

// Symmetry breaking geq constraints: v[a] >= v[b]
typedef struct {
    int a, b;
} Geq;

static Geq geq4[10];
static int geq_count4 = 0;

static int order4[11];
static int pos4[11];

// Permutations of {0,1,2,3}
static int perms4[24][4];

static void init_4element_model(void) {
    for (int x = 0; x < 4; x++) {
        el_atoms_count4[x] = 0;
        for (int i = 0; i < 11; i++) {
            if (atom_masks4[i] & (1 << x)) {
                el_atoms4[x][el_atoms_count4[x]++] = i;
            }
        }
    }

    int pidx = 0;
    for (int x = 0; x < 4; x++) {
        for (int y = x + 1; y < 4; y++) {
            Pair4 *p = &pairs4[pidx++];
            p->x = x;
            p->y = y;
            p->ix_count = 0;
            p->iy_count = 0;
            for (int i = 0; i < 11; i++) {
                if ((atom_masks4[i] & (1 << x)) && !(atom_masks4[i] & (1 << y))) {
                    p->ix_atoms[p->ix_count++] = i;
                }
                if ((atom_masks4[i] & (1 << y)) && !(atom_masks4[i] & (1 << x))) {
                    p->iy_atoms[p->iy_count++] = i;
                }
            }
        }
    }

    // Upward bounds for 4-element model
    ups_count4 = 0;
    for (int x = 0; x < 4; x++) {
        UpBound *u = &ups4[ups_count4++];
        u->count = 0;
        u->bound = 4;
        for (int i = 0; i < 11; i++) {
            if ((atom_masks4[i] & (1 << x)) && atom_masks4[i] != 15) {
                u->atoms[u->count++] = i;
            }
        }

        for (int y = 0; y < 4; y++) {
            if (y == x) continue;
            u = &ups4[ups_count4++];
            u->count = 0;
            u->bound = 2;
            for (int i = 0; i < 11; i++) {
                if ((atom_masks4[i] & (1 << x)) && !(atom_masks4[i] & (1 << y))) {
                    u->atoms[u->count++] = i;
                }
            }

            for (int z = 0; z < 4; z++) {
                if (z == x || z == y) continue;
                u = &ups4[ups_count4++];
                u->count = 0;
                u->bound = 3;
                for (int i = 0; i < 11; i++) {
                    if ((atom_masks4[i] & (1 << x)) && !((atom_masks4[i] & (1 << y)) && (atom_masks4[i] & (1 << z)))) {
                        u->atoms[u->count++] = i;
                    }
                }
            }
        }
    }

    // exmins: EL[x] >= 111 for x in 0..3
    for (int x = 0; x < 4; x++) {
        exmins4[x].count = el_atoms_count4[x];
        exmins4[x].bound = 111;
        for (int i = 0; i < el_atoms_count4[x]; i++) {
            exmins4[x].atoms[i] = el_atoms4[x][i];
        }
    }

    // order4: ['r01', 'r02', 'r03', 'r12', 'r13', 'r23', 'mu0', 'mu1', 'mu2', 'mu3', 'g']
    int ord[11] = {5, 6, 7, 8, 9, 10, 1, 2, 3, 4, 0};
    for (int i = 0; i < 11; i++) {
        order4[i] = ord[i];
        pos4[order4[i]] = i;
    }

    // geq4: r01 >= r02, r03, r12, r13, r23; r02 >= r03, r12, r13
    geq_count4 = 0;
    geq4[geq_count4++] = (Geq){5, 6};
    geq4[geq_count4++] = (Geq){5, 7};
    geq4[geq_count4++] = (Geq){5, 8};
    geq4[geq_count4++] = (Geq){5, 9};
    geq4[geq_count4++] = (Geq){5, 10};
    geq4[geq_count4++] = (Geq){6, 7};
    geq4[geq_count4++] = (Geq){6, 8};
    geq4[geq_count4++] = (Geq){6, 9};

    // perms4
    int p4 = 0;
    for (int a = 0; a < 4; a++)
      for (int b = 0; b < 4; b++) if (b != a)
        for (int c = 0; c < 4; c++) if (c != a && c != b)
          for (int d = 0; d < 4; d++) if (d != a && d != b && d != c) {
              perms4[p4][0] = a;
              perms4[p4][1] = b;
              perms4[p4][2] = c;
              perms4[p4][3] = d;
              p4++;
          }
}

static inline bool thr4(const int st[4]) {
    int s[4];
    s[0] = st[0]; s[1] = st[1]; s[2] = st[2]; s[3] = st[3];
    for (int i = 0; i < 3; i++) {
        for (int j = i + 1; j < 4; j++) {
            if (s[i] > s[j]) {
                int t = s[i]; s[i] = s[j]; s[j] = t;
            }
        }
    }
    return (s[0] >= 3 && s[1] >= 4 && s[2] >= 5 && s[3] >= 6);
}

static inline bool leaf4(const int v[11]) {
    for (int k = 0; k < 6; k++) {
        const Pair4 *p = &pairs4[k];
        int a = 1, b = 1;
        bool a_exact = true, b_exact = true;
        for (int i = 0; i < p->ix_count; i++) {
            int val = v[p->ix_atoms[i]];
            a *= val;
            if (val == BIG) a_exact = false;
        }
        for (int i = 0; i < p->iy_count; i++) {
            int val = v[p->iy_atoms[i]];
            b *= val;
            if (val == BIG) b_exact = false;
        }

        if (a_exact && b_exact) {
            if (a == b || gcd(a, b) != 1) return false;
            if (!(a * 2 > b && a < b * 2)) return false;
        }
        if (a_exact && a * 2 <= b) return false;
        if (b_exact && a >= b * 2) return false;
        if (a > b ? a : b) {
            int max_lo = a > b ? a : b;
            if (max_lo < 3) return false;
        }
    }
    return true;
}

typedef struct {
    int st[4];
} State4;

static int apply4(const State4 *in_states, int in_count, int atom_idx, int val, State4 *out_states) {
    if (val == 1) {
        memcpy(out_states, in_states, in_count * sizeof(State4));
        return in_count;
    }
    int mask = atom_masks4[atom_idx];
    State4 temp[256];
    int temp_count = 0;

    for (int s = 0; s < in_count; s++) {
        for (int x = 0; x < 4; x++) {
            if (mask & (1 << x)) {
                State4 ns = in_states[s];
                int nval = ns.st[x] * val;
                ns.st[x] = (nval >= BIG) ? BIG : nval;
                temp[temp_count++] = ns;
            }
        }
    }

    int out_count = 0;
    for (int i = 0; i < temp_count; i++) {
        bool dominated = false;
        for (int j = 0; j < temp_count; j++) {
            if (i == j) continue;
            if (temp[j].st[0] >= temp[i].st[0] &&
                temp[j].st[1] >= temp[i].st[1] &&
                temp[j].st[2] >= temp[i].st[2] &&
                temp[j].st[3] >= temp[i].st[3]) {
                if (temp[j].st[0] > temp[i].st[0] ||
                    temp[j].st[1] > temp[i].st[1] ||
                    temp[j].st[2] > temp[i].st[2] ||
                    temp[j].st[3] > temp[i].st[3] ||
                    j < i) {
                    dominated = true;
                    break;
                }
            }
        }
        if (!dominated) {
            out_states[out_count++] = temp[i];
        }
    }
    return out_count;
}

static uint64_t nodes4 = 0;
#define MAX_RESULTS4 100000
static int results4[MAX_RESULTS4][11];
static int results4_count = 0;

static void dfs4(int k, int v[11], const State4 *states, int num_states) {
    nodes4++;

    for (int s = 0; s < num_states; s++) {
        if (thr4(states[s].st)) return;
    }

    for (int u = 0; u < ups_count4; u++) {
        int prod = 1;
        for (int i = 0; i < ups4[u].count; i++) {
            prod *= v[ups4[u].atoms[i]];
            if (prod >= BIG) { prod = BIG; break; }
        }
        if (prod < ups4[u].bound) return;
    }

    for (int e = 0; e < 4; e++) {
        int prod = 1;
        bool has_big = false;
        for (int i = 0; i < exmins4[e].count; i++) {
            int val = v[exmins4[e].atoms[i]];
            if (val == BIG) { has_big = true; break; }
            prod *= val;
        }
        if (!has_big && prod < exmins4[e].bound) return;
    }

    if (k == 11) {
        if (leaf4(v)) {
            if (results4_count < MAX_RESULTS4) {
                memcpy(results4[results4_count++], v, 11 * sizeof(int));
            }
        }
        return;
    }

    int i = order4[k];
    for (int val = BIG; val >= 1; val--) {
        bool prune = false;
        for (int g = 0; g < geq_count4; g++) {
            if (geq4[g].a == i && pos4[geq4[g].b] < k && val < v[geq4[g].b]) { prune = true; break; }
            if (geq4[g].b == i && pos4[geq4[g].a] < k && v[geq4[g].a] < val) { prune = true; break; }
        }
        if (prune) continue;

        v[i] = val;
        State4 next_states[256];
        int next_count;
        if (val == 1) {
            next_count = num_states;
            memcpy(next_states, states, num_states * sizeof(State4));
        } else {
            next_count = apply4(states, num_states, i, val, next_states);
        }
        dfs4(k + 1, v, next_states, next_count);
    }
    v[i] = BIG;
}

static void run_abstract4(bool twophase) {
    init_4element_model();
    int v[11];
    for (int i = 0; i < 11; i++) v[i] = BIG;
    State4 st0;
    st0.st[0] = 1; st0.st[1] = 1; st0.st[2] = 1; st0.st[3] = 1;

    clock_t t0 = clock();
    nodes4 = 0;
    results4_count = 0;
    dfs4(0, v, &st0, 1);
    double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;

    int orbits_count = 0;
    int orbits[1000][11];

    for (int r = 0; r < results4_count; r++) {
        int min_v[11];
        memcpy(min_v, results4[r], 11 * sizeof(int));

        for (int p = 0; p < 24; p++) {
            int perm_v[11];
            int perm[4];
            for (int x = 0; x < 4; x++) perm[x] = perms4[p][x];

            for (int i = 0; i < 11; i++) {
                int old_mask = atom_masks4[i];
                int new_mask = 0;
                for (int x = 0; x < 4; x++) {
                    if (old_mask & (1 << x)) new_mask |= (1 << perm[x]);
                }
                int new_i = -1;
                for (int j = 0; j < 11; j++) {
                    if (atom_masks4[j] == new_mask) { new_i = j; break; }
                }
                perm_v[new_i] = results4[r][i];
            }

            bool smaller = false;
            for (int i = 0; i < 11; i++) {
                if (perm_v[i] < min_v[i]) { smaller = true; break; }
                if (perm_v[i] > min_v[i]) { break; }
            }
            if (smaller) memcpy(min_v, perm_v, 11 * sizeof(int));
        }

        bool exists = false;
        for (int o = 0; o < orbits_count; o++) {
            if (memcmp(orbits[o], min_v, 11 * sizeof(int)) == 0) {
                exists = true;
                break;
            }
        }
        if (!exists) {
            memcpy(orbits[orbits_count++], min_v, 11 * sizeof(int));
        }
    }

    const char *tag = twophase ? "abstract2 sc" : "abstract sc";
    printf("[%s] XMIN=111: nodes %llu, infeasible patterns %d, orbits %d [",
           tag, (unsigned long long)nodes4, results4_count, orbits_count);
    for (int o = 0; o < orbits_count; o++) {
        printf("{");
        bool first = true;
        for (int i = 0; i < 11; i++) {
            if (orbits[o][i] > 1) {
                if (!first) printf(", ");
                first = false;
                if (orbits[o][i] == BIG) {
                    printf("'%s': 'BIG'", names4[i]);
                } else {
                    printf("'%s': %d", names4[i], orbits[o][i]);
                }
            }
        }
        printf("}");
        if (o < orbits_count - 1) printf(", ");
    }
    printf("] (%.1fs)\n", elapsed);
}


// ============================================================================
// 5-ELEMENT MODEL
// ============================================================================

static const int N5 = 5;
static const int NA5 = 26;
static char names5[26][10];
static int atom_masks5[26];
static int atom_sizes5[26];

static int el_atoms5[5][26];
static int el_atoms_count5[5];

typedef struct {
    int x, y;
    int ix_atoms[26];
    int ix_count;
    int iy_atoms[26];
    int iy_count;
} Pair5;

static Pair5 pairs5[10];

static UpBound ups5[500];
static int ups_count5 = 0;

static UpBound exmins5[5];

static int order5[26];
static int pos5[26];

typedef struct {
    int a, b;
} Geq5;

static Geq5 geq5[20];
static int geq_count5 = 0;

static int perms5[120][5];

static void init_5element_model(void) {
    int idx = 0;
    strcpy(names5[idx], "g");
    atom_masks5[idx] = 31;
    atom_sizes5[idx] = 5;
    idx++;

    for (int i = 0; i < 5; i++) {
        sprintf(names5[idx], "mu%d", i);
        atom_masks5[idx] = 31 ^ (1 << i);
        atom_sizes5[idx] = 4;
        idx++;
    }

    for (int i = 0; i < 5; i++) {
        for (int j = i + 1; j < 5; j++) {
            for (int k = j + 1; k < 5; k++) {
                sprintf(names5[idx], "t%d%d%d", i, j, k);
                atom_masks5[idx] = (1 << i) | (1 << j) | (1 << k);
                atom_sizes5[idx] = 3;
                idx++;
            }
        }
    }

    for (int i = 0; i < 5; i++) {
        for (int j = i + 1; j < 5; j++) {
            sprintf(names5[idx], "r%d%d", i, j);
            atom_masks5[idx] = (1 << i) | (1 << j);
            atom_sizes5[idx] = 2;
            idx++;
        }
    }

    for (int x = 0; x < 5; x++) {
        el_atoms_count5[x] = 0;
        for (int i = 0; i < 26; i++) {
            if (atom_masks5[i] & (1 << x)) {
                el_atoms5[x][el_atoms_count5[x]++] = i;
            }
        }
    }

    int pidx = 0;
    for (int x = 0; x < 5; x++) {
        for (int y = x + 1; y < 5; y++) {
            Pair5 *p = &pairs5[pidx++];
            p->x = x;
            p->y = y;
            p->ix_count = 0;
            p->iy_count = 0;
            for (int i = 0; i < 26; i++) {
                if ((atom_masks5[i] & (1 << x)) && !(atom_masks5[i] & (1 << y))) {
                    p->ix_atoms[p->ix_count++] = i;
                }
                if ((atom_masks5[i] & (1 << y)) && !(atom_masks5[i] & (1 << x))) {
                    p->iy_atoms[p->iy_count++] = i;
                }
            }
        }
    }

    ups_count5 = 0;
    for (int x = 0; x < 5; x++) {
        for (int y = 0; y < 5; y++) {
            if (y == x) continue;
            UpBound *u = &ups5[ups_count5++];
            u->count = 0;
            u->bound = 2;
            for (int i = 0; i < 26; i++) {
                if ((atom_masks5[i] & (1 << x)) && !(atom_masks5[i] & (1 << y))) {
                    u->atoms[u->count++] = i;
                }
            }
        }

        for (int y = 0; y < 5; y++) {
            if (y == x) continue;
            for (int z = y + 1; z < 5; z++) {
                if (z == x) continue;
                UpBound *u = &ups5[ups_count5++];
                u->count = 0;
                u->bound = 3;
                for (int i = 0; i < 26; i++) {
                    if ((atom_masks5[i] & (1 << x)) && !((atom_masks5[i] & (1 << y)) && (atom_masks5[i] & (1 << z)))) {
                        u->atoms[u->count++] = i;
                    }
                }
            }
        }

        for (int y = 0; y < 5; y++) {
            if (y == x) continue;
            for (int z = y + 1; z < 5; z++) {
                if (z == x) continue;
                for (int w = z + 1; w < 5; w++) {
                    if (w == x) continue;
                    UpBound *u = &ups5[ups_count5++];
                    u->count = 0;
                    u->bound = 4;
                    for (int i = 0; i < 26; i++) {
                        if ((atom_masks5[i] & (1 << x)) &&
                            !((atom_masks5[i] & (1 << y)) && (atom_masks5[i] & (1 << z)) && (atom_masks5[i] & (1 << w)))) {
                            u->atoms[u->count++] = i;
                        }
                    }
                }
            }
        }

        UpBound *u = &ups5[ups_count5++];
        u->count = 0;
        u->bound = 5;
        for (int i = 0; i < 26; i++) {
            if ((atom_masks5[i] & (1 << x)) && atom_masks5[i] != 31) {
                u->atoms[u->count++] = i;
            }
        }
    }

    for (int x = 0; x < 5; x++) {
        exmins5[x].count = el_atoms_count5[x];
        exmins5[x].bound = 101;
        for (int i = 0; i < el_atoms_count5[x]; i++) {
            exmins5[x].atoms[i] = el_atoms5[x][i];
        }
    }

    int idx_r[10], r_cnt = 0;
    int idx_t[10], t_cnt = 0;
    int idx_mu[5], mu_cnt = 0;
    int idx_g = 0;

    for (int i = 0; i < 26; i++) {
        if (atom_sizes5[i] == 2) idx_r[r_cnt++] = i;
        else if (atom_sizes5[i] == 3) idx_t[t_cnt++] = i;
        else if (atom_sizes5[i] == 4) idx_mu[mu_cnt++] = i;
        else if (atom_sizes5[i] == 5) idx_g = i;
    }

    int o_idx = 0;
    for (int i = 0; i < r_cnt; i++) order5[o_idx++] = idx_r[i];
    for (int i = 0; i < t_cnt; i++) order5[o_idx++] = idx_t[i];
    for (int i = 0; i < mu_cnt; i++) order5[o_idx++] = idx_mu[i];
    order5[o_idx++] = idx_g;

    for (int i = 0; i < 26; i++) pos5[order5[i]] = i;

    geq_count5 = 0;
    int r01 = idx_r[0], r02 = idx_r[1], r03 = idx_r[2], r04 = idx_r[3];
    int r12 = idx_r[4], r13 = idx_r[5], r14 = idx_r[6];

    for (int i = 1; i < 10; i++) {
        geq5[geq_count5++] = (Geq5){r01, idx_r[i]};
    }
    geq5[geq_count5++] = (Geq5){r02, r03};
    geq5[geq_count5++] = (Geq5){r02, r04};
    geq5[geq_count5++] = (Geq5){r02, r12};
    geq5[geq_count5++] = (Geq5){r02, r13};
    geq5[geq_count5++] = (Geq5){r02, r14};
    geq5[geq_count5++] = (Geq5){r03, r04};

    int p5 = 0;
    for (int a = 0; a < 5; a++)
      for (int b = 0; b < 5; b++) if (b != a)
        for (int c = 0; c < 5; c++) if (c != a && c != b)
          for (int d = 0; d < 5; d++) if (d != a && d != b && d != c)
            for (int e = 0; e < 5; e++) if (e != a && e != b && e != c && e != d) {
                perms5[p5][0] = a;
                perms5[p5][1] = b;
                perms5[p5][2] = c;
                perms5[p5][3] = d;
                perms5[p5][4] = e;
                p5++;
            }
}

static inline bool thr5(const int st[5]) {
    int s[5];
    for (int i = 0; i < 5; i++) s[i] = st[i];
    for (int i = 0; i < 4; i++) {
        for (int j = i + 1; j < 5; j++) {
            if (s[i] > s[j]) {
                int t = s[i]; s[i] = s[j]; s[j] = t;
            }
        }
    }
    return (s[0] >= 2 && s[1] >= 3 && s[2] >= 4 && s[3] >= 5 && s[4] >= 6);
}

static inline bool leaf5(const int v[26]) {
    for (int k = 0; k < 10; k++) {
        const Pair5 *p = &pairs5[k];
        int a = 1, b = 1;
        bool a_exact = true, b_exact = true;
        for (int i = 0; i < p->ix_count; i++) {
            int val = v[p->ix_atoms[i]];
            a *= val;
            if (val == BIG) a_exact = false;
        }
        for (int i = 0; i < p->iy_count; i++) {
            int val = v[p->iy_atoms[i]];
            b *= val;
            if (val == BIG) b_exact = false;
        }

        if (a_exact && b_exact) {
            if (a == b || gcd(a, b) != 1) return false;
            if (!(a * 2 > b && a < b * 2)) return false;
        }
        if (a_exact && a * 2 <= b) return false;
        if (b_exact && a >= b * 2) return false;
        if (a > b ? a : b) {
            int max_lo = a > b ? a : b;
            if (max_lo < 3) return false;
        }
    }
    return true;
}

static bool dfs_match5(int x, const int v[26], int k, int match[26], bool visited[26]) {
    for (int i = 0; i < 26; i++) {
        if (pos5[i] < k && v[i] == BIG && (atom_masks5[i] & (1 << x)) && !visited[i]) {
            visited[i] = true;
            if (match[i] < 0 || dfs_match5(match[i], v, k, match, visited)) {
                match[i] = x;
                return true;
            }
        }
    }
    return false;
}

static inline int calc_big_matching(const int v[26], int k) {
    int match[26];
    for (int i = 0; i < 26; i++) match[i] = -1;
    int size = 0;
    for (int x = 0; x < 5; x++) {
        bool visited[26] = {false};
        if (dfs_match5(x, v, k, match, visited)) {
            size++;
        }
    }
    return size;
}

typedef struct {
    int st[5];
} State5;

static int apply5(const State5 *in_states, int in_count, int atom_idx, int val, State5 *out_states) {
    if (val == 1) {
        memcpy(out_states, in_states, in_count * sizeof(State5));
        return in_count;
    }
    int mask = atom_masks5[atom_idx];
    State5 temp[512];
    int temp_count = 0;

    for (int s = 0; s < in_count; s++) {
        for (int x = 0; x < 5; x++) {
            if (mask & (1 << x)) {
                State5 ns = in_states[s];
                int nval = ns.st[x] * val;
                ns.st[x] = (nval >= BIG) ? BIG : nval;
                temp[temp_count++] = ns;
            }
        }
    }

    int out_count = 0;
    for (int i = 0; i < temp_count; i++) {
        bool dominated = false;
        for (int j = 0; j < temp_count; j++) {
            if (i == j) continue;
            if (temp[j].st[0] >= temp[i].st[0] &&
                temp[j].st[1] >= temp[i].st[1] &&
                temp[j].st[2] >= temp[i].st[2] &&
                temp[j].st[3] >= temp[i].st[3] &&
                temp[j].st[4] >= temp[i].st[4]) {
                if (temp[j].st[0] > temp[i].st[0] ||
                    temp[j].st[1] > temp[i].st[1] ||
                    temp[j].st[2] > temp[i].st[2] ||
                    temp[j].st[3] > temp[i].st[3] ||
                    temp[j].st[4] > temp[i].st[4] ||
                    j < i) {
                    dominated = true;
                    break;
                }
            }
        }
        if (!dominated) {
            out_states[out_count++] = temp[i];
        }
    }
    return out_count;
}

static uint64_t nodes5 = 0;
#define MAX_RESULTS5 100000
static int results5_count = 0;
static int results5[MAX_RESULTS5][26];
static time_t start_time = 0;
static double max_runtime = 0.0;
static bool time_limit_reached = false;

static void dfs5(int k, int v[26], const State5 *states, int num_states) {
    nodes5++;

    if ((nodes5 & 0xFFFFF) == 0 && max_runtime > 0) {
        double elapsed = difftime(time(NULL), start_time);
        if (elapsed >= max_runtime) {
            time_limit_reached = true;
            return;
        }
    }

    if (calc_big_matching(v, k) >= 4) return;

    for (int s = 0; s < num_states; s++) {
        if (thr5(states[s].st)) return;
    }

    for (int u = 0; u < ups_count5; u++) {
        int prod = 1;
        for (int i = 0; i < ups5[u].count; i++) {
            prod *= v[ups5[u].atoms[i]];
            if (prod >= BIG) { prod = BIG; break; }
        }
        if (prod < ups5[u].bound) return;
    }

    for (int e = 0; e < 5; e++) {
        int prod = 1;
        bool has_big = false;
        for (int i = 0; i < exmins5[e].count; i++) {
            int val = v[exmins5[e].atoms[i]];
            if (val == BIG) { has_big = true; break; }
            prod *= val;
        }
        if (!has_big && prod < exmins5[e].bound) return;
    }

    if (k == 26) {
        if (leaf5(v)) {
            if (results5_count < MAX_RESULTS5) {
                memcpy(results5[results5_count++], v, 26 * sizeof(int));
            }
        }
        return;
    }

    int i = order5[k];

    if (k == 0) {
        for (int val = BIG; val >= 1; val--) {
            if (time_limit_reached) break;

            bool prune = false;
            for (int g = 0; g < geq_count5; g++) {
                if (geq5[g].a == i && pos5[geq5[g].b] < k && val < v[geq5[g].b]) { prune = true; break; }
                if (geq5[g].b == i && pos5[geq5[g].a] < k && v[geq5[g].a] < val) { prune = true; break; }
            }
            if (prune) continue;

            printf("[progress] Starting top-level branch %s = %d (%d/6)...\n",
                   names5[i], val, 7 - val);
            fflush(stdout);

            v[i] = val;
            State5 next_states[512];
            int next_count;
            if (val == 1) {
                next_count = num_states;
                memcpy(next_states, states, num_states * sizeof(State5));
            } else {
                next_count = apply5(states, num_states, i, val, next_states);
            }
            dfs5(k + 1, v, next_states, next_count);
        }
        v[i] = BIG;
        return;
    }

    for (int val = BIG; val >= 1; val--) {
        if (time_limit_reached) break;

        bool prune = false;
        for (int g = 0; g < geq_count5; g++) {
            if (geq5[g].a == i && pos5[geq5[g].b] < k && val < v[geq5[g].b]) { prune = true; break; }
            if (geq5[g].b == i && pos5[geq5[g].a] < k && v[geq5[g].a] < val) { prune = true; break; }
        }
        if (prune) continue;

        v[i] = val;
        State5 next_states[512];
        int next_count;
        if (val == 1) {
            next_count = num_states;
            memcpy(next_states, states, num_states * sizeof(State5));
        } else {
            next_count = apply5(states, num_states, i, val, next_states);
        }
        dfs5(k + 1, v, next_states, next_count);
    }
    v[i] = BIG;
}

static void run_abstract5(double max_time_sec) {
    init_5element_model();
    int v[26];
    for (int i = 0; i < 26; i++) v[i] = BIG;
    State5 st0;
    st0.st[0] = 1; st0.st[1] = 1; st0.st[2] = 1; st0.st[3] = 1; st0.st[4] = 1;

    start_time = time(NULL);
    max_runtime = max_time_sec;
    nodes5 = 0;
    results5_count = 0;

    printf("[n5_atom_search] Starting 5-element atom search (cap: %.0fs)...\n", max_runtime);
    fflush(stdout);

    dfs5(0, v, &st0, 1);
    double elapsed = difftime(time(NULL), start_time);

    int orbits_count = 0;
    static int orbits[1000][26];

    for (int r = 0; r < results5_count; r++) {
        int min_v[26];
        memcpy(min_v, results5[r], 26 * sizeof(int));

        for (int p = 0; p < 120; p++) {
            int perm_v[26];
            int perm[5];
            for (int x = 0; x < 5; x++) perm[x] = perms5[p][x];

            for (int i = 0; i < 26; i++) {
                int old_mask = atom_masks5[i];
                int new_mask = 0;
                for (int x = 0; x < 5; x++) {
                    if (old_mask & (1 << x)) new_mask |= (1 << perm[x]);
                }
                int new_i = -1;
                for (int j = 0; j < 26; j++) {
                    if (atom_masks5[j] == new_mask) { new_i = j; break; }
                }
                perm_v[new_i] = results5[r][i];
            }

            bool smaller = false;
            for (int i = 0; i < 26; i++) {
                if (perm_v[i] < min_v[i]) { smaller = true; break; }
                if (perm_v[i] > min_v[i]) { break; }
            }
            if (smaller) memcpy(min_v, perm_v, 26 * sizeof(int));
        }

        bool exists = false;
        for (int o = 0; o < orbits_count; o++) {
            if (memcmp(orbits[o], min_v, 26 * sizeof(int)) == 0) {
                exists = true;
                break;
            }
        }
        if (!exists) {
            memcpy(orbits[orbits_count++], min_v, 26 * sizeof(int));
        }
    }

    printf("[n5_atom_search] Search completed: nodes %llu, infeasible patterns %d, orbits %d (time: %.1fs, capped: %s)\n",
           (unsigned long long)nodes5, results5_count, orbits_count, elapsed, time_limit_reached ? "YES" : "NO");

    for (int o = 0; o < orbits_count; o++) {
        printf("Orbit %d: {", o + 1);
        bool first = true;
        for (int i = 0; i < 26; i++) {
            if (orbits[o][i] > 1) {
                if (!first) printf(", ");
                first = false;
                if (orbits[o][i] == BIG) {
                    printf("'%s': 'BIG'", names5[i]);
                } else {
                    printf("'%s': %d", names5[i], orbits[o][i]);
                }
            }
        }
        printf("}\n");
    }
}

int main(int argc, char **argv) {
    bool abstract_mode = false;
    bool abstract2_mode = false;
    double max_time = 0.0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--abstract") == 0) {
            abstract_mode = true;
        } else if (strcmp(argv[i], "--abstract2") == 0) {
            abstract2_mode = true;
        } else if (strcmp(argv[i], "--time") == 0 && i + 1 < argc) {
            max_time = atof(argv[++i]);
        }
    }

    if (abstract_mode) {
        run_abstract4(false);
    } else if (abstract2_mode) {
        run_abstract4(true);
    } else {
        run_abstract5(max_time > 0 ? max_time : 14400.0);
    }

    return 0;
}
