/* Build instructions:
 *   gcc -O3 -fopenmp problems/erdos-708/src/h_solver.c -o problems/erdos-708/src/h_solver
 *
 * Erdős Problem #708 fast C solver.
 * Exact set cover / branch-and-bound solver over multiset prime power demands.
 * Independent implementation from Python checkers (referee_check.py, h_small.py).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <time.h>
#include <omp.h>
#include <assert.h>

#define MAX_N 16
#define MAX_PRIMES 32
#define MAX_M 1024
#define INF 999999

typedef struct {
    int num_primes;
    uint64_t primes[MAX_PRIMES];
    int demands[MAX_PRIMES];
    uint64_t bias_mask;
    uint64_t overflow_mask;
} DemandInfo;

typedef struct {
    uint64_t val;
    int v[MAX_PRIMES];
} Candidate;

typedef struct {
    int h;
    uint64_t witness[MAX_M];
    uint64_t lo;
} SolResult;

/* Factorization of an integer */
static void factorize(uint64_t n, uint64_t *p_arr, int *k_arr, int *cnt) {
    *cnt = 0;
    uint64_t d = 2;
    while (d * d <= n) {
        if (n % d == 0) {
            p_arr[*cnt] = d;
            k_arr[*cnt] = 0;
            while (n % d == 0) {
                k_arr[*cnt]++;
                n /= d;
            }
            (*cnt)++;
        }
        d = (d == 2) ? 3 : d + 2;
    }
    if (n > 1) {
        p_arr[*cnt] = n;
        k_arr[*cnt] = 1;
        (*cnt)++;
    }
}

/* Compute omega(a) = number of prime factors with multiplicity */
static int compute_sum_omega(const uint64_t *A, int n) {
    int sum_omega = 0;
    for (int i = 0; i < n; i++) {
        uint64_t p_arr[MAX_PRIMES];
        int k_arr[MAX_PRIMES];
        int cnt = 0;
        factorize(A[i], p_arr, k_arr, &cnt);
        for (int c = 0; c < cnt; c++) {
            sum_omega += k_arr[c];
        }
    }
    return sum_omega;
}

/* Compute prime power demands for set A and SWAR bitmasks */
static void compute_demand(const uint64_t *A, int n, DemandInfo *info) {
    info->num_primes = 0;
    for (int i = 0; i < n; i++) {
        uint64_t p_arr[MAX_PRIMES];
        int k_arr[MAX_PRIMES];
        int cnt = 0;
        factorize(A[i], p_arr, k_arr, &cnt);
        for (int c = 0; c < cnt; c++) {
            uint64_t p = p_arr[c];
            int k = k_arr[c];
            int idx = -1;
            for (int j = 0; j < info->num_primes; j++) {
                if (info->primes[j] == p) {
                    idx = j;
                    break;
                }
            }
            if (idx == -1) {
                idx = info->num_primes++;
                info->primes[idx] = p;
                info->demands[idx] = 0;
            }
            info->demands[idx] += k;
        }
    }
    /* Sort primes for consistency */
    for (int i = 0; i < info->num_primes - 1; i++) {
        for (int j = i + 1; j < info->num_primes; j++) {
            if (info->primes[i] > info->primes[j]) {
                uint64_t tp = info->primes[i];
                info->primes[i] = info->primes[j];
                info->primes[j] = tp;
                int td = info->demands[i];
                info->demands[i] = info->demands[j];
                info->demands[j] = td;
            }
        }
    }

    /* Compute SWAR bias_mask and overflow_mask (5 bits per prime, up to 12 primes) */
    info->bias_mask = 0;
    info->overflow_mask = 0;
    for (int j = 0; j < info->num_primes && j < 12; j++) {
        int d = info->demands[j];
        uint64_t bias = (16 - d) & 0x1F;
        info->bias_mask |= (bias << (5 * j));
        info->overflow_mask |= ((uint64_t)16 << (5 * j));
    }
}

/* Pack a valuation vector into SWAR 64-bit integer */
static uint64_t pack_vec_swar(const int *v, int num_primes) {
    uint64_t mask = 0;
    int limit = (num_primes < 12) ? num_primes : 12;
    for (int j = 0; j < limit; j++) {
        uint64_t val = (v[j] > 15) ? 15 : v[j];
        mask |= (val << (5 * j));
    }
    return mask;
}

/* Compute capped valuation vector for integer t */
static void get_capped_vec(uint64_t t, const DemandInfo *info, int *v_out) {
    for (int j = 0; j < info->num_primes; j++) {
        uint64_t p = info->primes[j];
        int e = info->demands[j];
        int c = 0;
        uint64_t temp = t;
        while (c < e && temp % p == 0) {
            temp /= p;
            c++;
        }
        v_out[j] = c;
    }
}

/* Compute Period P = prod_{p} p^{e_p} */
static uint64_t compute_period(const DemandInfo *info) {
    uint64_t P = 1;
    for (int j = 0; j < info->num_primes; j++) {
        for (int k = 0; k < info->demands[j]; k++) {
            P *= info->primes[j];
        }
    }
    return P;
}

/* Branch and bound state for exact set cover */
typedef struct {
    int best_size;
    uint64_t best_selection[MAX_M];
    uint64_t current_selection[MAX_M];
} BBState;

static void bb_search(int depth, int cand_idx, int *rem_demands,
                      const Candidate *cands, int cand_cnt,
                      const DemandInfo *info, BBState *state) {
    /* Check if all demands met */
    bool all_met = true;
    for (int j = 0; j < info->num_primes; j++) {
        if (rem_demands[j] > 0) {
            all_met = false;
            break;
        }
    }
    if (all_met) {
        if (depth < state->best_size) {
            state->best_size = depth;
            for (int i = 0; i < depth; i++) {
                state->best_selection[i] = state->current_selection[i];
            }
        }
        return;
    }

    if (depth + 1 >= state->best_size) {
        return; /* Prune: cannot beat current best_size */
    }

    /* Admissible lower bound calculation */
    int max_lb = 0;
    int tot_rem = 0;
    int max_tot_contrib = 0;

    for (int j = 0; j < info->num_primes; j++) {
        if (rem_demands[j] > 0) {
            tot_rem += rem_demands[j];
            int max_v = 0;
            for (int i = cand_idx; i < cand_cnt; i++) {
                if (cands[i].v[j] > max_v) max_v = cands[i].v[j];
            }
            if (max_v == 0) return; /* Demand j can never be met */
            int lb_j = (rem_demands[j] + max_v - 1) / max_v;
            if (lb_j > max_lb) max_lb = lb_j;
        }
    }

    for (int i = cand_idx; i < cand_cnt; i++) {
        int tot_c = 0;
        for (int j = 0; j < info->num_primes; j++) {
            if (rem_demands[j] > 0) tot_c += cands[i].v[j];
        }
        if (tot_c > max_tot_contrib) max_tot_contrib = tot_c;
    }
    if (max_tot_contrib == 0) return;
    int lb_tot = (tot_rem + max_tot_contrib - 1) / max_tot_contrib;
    int lb = (lb_tot > max_lb) ? lb_tot : max_lb;

    if (depth + lb >= state->best_size) {
        return; /* Prune */
    }

    /* Recursive branching */
    for (int i = cand_idx; i < cand_cnt; i++) {
        /* Check if candidate i helps with any remaining demand */
        bool helpful = false;
        for (int j = 0; j < info->num_primes; j++) {
            if (rem_demands[j] > 0 && cands[i].v[j] > 0) {
                helpful = true;
                break;
            }
        }
        if (!helpful) continue;

        /* Apply candidate i */
        state->current_selection[depth] = cands[i].val;
        for (int j = 0; j < info->num_primes; j++) {
            rem_demands[j] -= cands[i].v[j];
        }

        bb_search(depth + 1, i + 1, rem_demands, cands, cand_cnt, info, state);

        /* Undo candidate i */
        for (int j = 0; j < info->num_primes; j++) {
            rem_demands[j] += cands[i].v[j];
        }
    }
}

/* Solve exact cover bounded by max_size (returns <= max_size or INF) */
static int solve_exact_cover_bounded(const Candidate *cands, int cand_cnt,
                                      const DemandInfo *info, int max_size, uint64_t *witness_out) {
    BBState state;
    state.best_size = max_size + 1;

    int rem_demands[MAX_PRIMES];
    for (int j = 0; j < info->num_primes; j++) {
        rem_demands[j] = info->demands[j];
    }

    bb_search(0, 0, rem_demands, cands, cand_cnt, info, &state);

    if (state.best_size <= max_size) {
        if (witness_out != NULL) {
            for (int i = 0; i < state.best_size; i++) {
                witness_out[i] = state.best_selection[i];
            }
        }
        return state.best_size;
    }
    return INF;
}

/* SWAR bitwise fast check: does window contain a cover of size <= max_k? */
static bool has_cover_of_size_le_k_swar(const int *cand_indices, int cand_cnt,
                                       const uint64_t *swar_masks, uint64_t max_m,
                                       const DemandInfo *info, int max_k) {
    if (cand_cnt == 0) return false;

    uint64_t bias = info->bias_mask;
    uint64_t over = info->overflow_mask;

    if (max_k >= 1) {
        for (int i = 0; i < cand_cnt; i++) {
            uint64_t m1 = swar_masks[cand_indices[i]];
            if (((m1 + bias) & over) == over) return true;
        }
    }

    if (max_k >= 2) {
        for (int i = 0; i < cand_cnt; i++) {
            uint64_t m1 = swar_masks[cand_indices[i]];
            for (int k2 = i + 1; k2 < cand_cnt; k2++) {
                uint64_t m12 = m1 + swar_masks[cand_indices[k2]];
                if (((m12 + bias) & over) == over) return true;
            }
        }
    }

    if (max_k >= 3) {
        for (int i = 0; i < cand_cnt; i++) {
            uint64_t m1 = swar_masks[cand_indices[i]];
            for (int k2 = i + 1; k2 < cand_cnt; k2++) {
                uint64_t m12 = m1 + swar_masks[cand_indices[k2]];
                if (((m12 + max_m + bias) & over) != over) continue; /* Prune k2 */

                for (int k3 = k2 + 1; k3 < cand_cnt; k3++) {
                    uint64_t m123 = m12 + swar_masks[cand_indices[k3]];
                    if (((m123 + bias) & over) == over) return true;
                }
            }
        }
    }

    if (max_k >= 4) {
        for (int i = 0; i < cand_cnt; i++) {
            uint64_t m1 = swar_masks[cand_indices[i]];
            for (int k2 = i + 1; k2 < cand_cnt; k2++) {
                uint64_t m12 = m1 + swar_masks[cand_indices[k2]];
                if (((m12 + 2 * max_m + bias) & over) != over) continue; /* Prune k2 */

                for (int k3 = k2 + 1; k3 < cand_cnt; k3++) {
                    uint64_t m123 = m12 + swar_masks[cand_indices[k3]];
                    if (((m123 + max_m + bias) & over) != over) continue; /* Prune k3 */

                    for (int k4 = k3 + 1; k4 < cand_cnt; k4++) {
                        uint64_t m1234 = m123 + swar_masks[cand_indices[k4]];
                        if (((m1234 + bias) & over) == over) return true;
                    }
                }
            }
        }
    }

    if (max_k > 4) {
        Candidate cands[MAX_M];
        for (int c = 0; c < cand_cnt; c++) {
            cands[c].val = cand_indices[c];
            get_capped_vec(cand_indices[c], info, cands[c].v);
        }
        return solve_exact_cover_bounded(cands, cand_cnt, info, max_k, NULL) <= max_k;
    }

    return false;
}

/* Helper to sort candidates by total demand contribution descending */
static void sort_candidates(Candidate *cands, int cand_cnt, const DemandInfo *info) {
    for (int i = 0; i < cand_cnt - 1; i++) {
        for (int j = i + 1; j < cand_cnt; j++) {
            int sum_i = 0, sum_j = 0;
            for (int k = 0; k < info->num_primes; k++) {
                sum_i += cands[i].v[k];
                sum_j += cands[j].v[k];
            }
            if (sum_j > sum_i) {
                Candidate tmp = cands[i];
                cands[i] = cands[j];
                cands[j] = tmp;
            }
        }
    }
}

/* Solve exact cover for a given list of candidates in a window */
static int solve_exact_cover(const Candidate *cands, int cand_cnt,
                             const DemandInfo *info, uint64_t *witness_out) {
    Candidate sorted_cands[MAX_M];
    for (int c = 0; c < cand_cnt; c++) sorted_cands[c] = cands[c];
    sort_candidates(sorted_cands, cand_cnt, info);

    BBState state;
    state.best_size = INF;

    int rem_demands[MAX_PRIMES];
    for (int j = 0; j < info->num_primes; j++) {
        rem_demands[j] = info->demands[j];
    }

    bb_search(0, 0, rem_demands, sorted_cands, cand_cnt, info, &state);

    if (state.best_size != INF && witness_out != NULL) {
        for (int i = 0; i < state.best_size; i++) {
            witness_out[i] = state.best_selection[i];
        }
    }
    return state.best_size;
}

int solve_window_bounded(const uint64_t *A, int n, uint64_t lo, uint64_t len, int max_size, SolResult *res) {
    DemandInfo info;
    compute_demand(A, n, &info);

    Candidate cands[MAX_M];
    int cand_cnt = 0;

    for (uint64_t t = lo; t < lo + len; t++) {
        Candidate c;
        c.val = t;
        get_capped_vec(t, &info, c.v);
        bool non_zero = false;
        for (int j = 0; j < info.num_primes; j++) {
            if (c.v[j] > 0) { non_zero = true; break; }
        }
        if (non_zero) {
            cands[cand_cnt++] = c;
        }
    }

    sort_candidates(cands, cand_cnt, &info);

    res->lo = lo;
    uint64_t witness[MAX_M];
    res->h = solve_exact_cover_bounded(cands, cand_cnt, &info, max_size, witness);
    if (res->h != INF) {
        for (int i = 0; i < res->h - 1; i++) {
            for (int j = i + 1; j < res->h; j++) {
                if (witness[i] > witness[j]) {
                    uint64_t tmp = witness[i];
                    witness[i] = witness[j];
                    witness[j] = tmp;
                }
            }
        }
        for (int i = 0; i < res->h; i++) {
            res->witness[i] = witness[i];
        }
    }
    return res->h;
}

/* Solve single window I = [lo, lo + len - 1] */
int solve_window(const uint64_t *A, int n, uint64_t lo, uint64_t len, SolResult *res) {
    DemandInfo info;
    compute_demand(A, n, &info);

    Candidate cands[MAX_M];
    int cand_cnt = 0;

    for (uint64_t t = lo; t < lo + len; t++) {
        Candidate c;
        c.val = t;
        get_capped_vec(t, &info, c.v);
        bool non_zero = false;
        for (int j = 0; j < info.num_primes; j++) {
            if (c.v[j] > 0) { non_zero = true; break; }
        }
        if (non_zero) {
            cands[cand_cnt++] = c;
        }
    }

    res->lo = lo;
    uint64_t witness[MAX_M];
    res->h = solve_exact_cover(cands, cand_cnt, &info, witness);
    if (res->h != INF) {
        /* Sort witness for output */
        for (int i = 0; i < res->h - 1; i++) {
            for (int j = i + 1; j < res->h; j++) {
                if (witness[i] > witness[j]) {
                    uint64_t tmp = witness[i];
                    witness[i] = witness[j];
                    witness[j] = tmp;
                }
            }
        }
        for (int i = 0; i < res->h; i++) {
            res->witness[i] = witness[i];
        }
    }
    return res->h;
}

/* Verify exact witness divisibility using __int128 */
static bool verify_witness(const uint64_t *A, int n, const uint64_t *B, int h_size) {
    DemandInfo info;
    compute_demand(A, n, &info);
    uint64_t P = compute_period(&info);

    /* Check prime-by-prime valuations */
    for (int j = 0; j < info.num_primes; j++) {
        uint64_t p = info.primes[j];
        int req_e = info.demands[j];
        int sum_e = 0;
        for (int i = 0; i < h_size; i++) {
            uint64_t t = B[i];
            while (t % p == 0) {
                sum_e++;
                t /= p;
            }
        }
        if (sum_e < req_e) return false;
    }

    /* Check prod(B) % P == 0 using __int128 */
    unsigned __int128 rem = 1;
    for (int i = 0; i < h_size; i++) {
        rem = (rem * (B[i] % P)) % P;
    }
    return (rem == 0);
}

/* Print structural certificate for a given window */
static void print_certificate(const uint64_t *A, int n, uint64_t lo, uint64_t len) {
    DemandInfo info;
    compute_demand(A, n, &info);

    printf("   demands e_p: ");
    for (int j = 0; j < info.num_primes; j++) {
        printf("%lu:%d%s", info.primes[j], info.demands[j], (j + 1 < info.num_primes) ? ", " : "");
    }
    printf("\n");

    printf("   elements divisible by >=2 primes of A: [");
    bool first_multi = true;
    for (uint64_t t = lo; t < lo + len; t++) {
        int hit_cnt = 0;
        uint64_t hits[MAX_PRIMES];
        for (int j = 0; j < info.num_primes; j++) {
            if (t % info.primes[j] == 0) {
                hits[hit_cnt++] = info.primes[j];
            }
        }
        if (hit_cnt >= 2) {
            if (!first_multi) printf(", ");
            printf("(%lu, [", t);
            for (int k = 0; k < hit_cnt; k++) {
                printf("%lu%s", hits[k], (k + 1 < hit_cnt) ? ", " : "");
            }
            printf("])");
            first_multi = false;
        }
    }
    printf("]\n");

    printf("   elements divisible by p^2: {");
    for (int j = 0; j < info.num_primes; j++) {
        uint64_t p = info.primes[j];
        uint64_t p2 = p * p;
        printf("%lu: [", p);
        bool first_sq = true;
        for (uint64_t t = lo; t < lo + len; t++) {
            if (t % p2 == 0) {
                if (!first_sq) printf(", ");
                printf("%lu", t);
                first_sq = false;
            }
        }
        printf("]%s", (j + 1 < info.num_primes) ? ", " : "");
    }
    printf("}\n");
}

/* Thread-local buffer management for valuation precomputation */
static __thread int *tls_vecs = NULL;
static __thread size_t tls_vecs_cap = 0;
static __thread bool *tls_is_zero = NULL;
static __thread size_t tls_is_zero_cap = 0;
static __thread uint64_t *tls_swar_masks = NULL;
static __thread size_t tls_swar_cap = 0;

static void ensure_tls_cap(size_t total_elems, int num_primes) {
    size_t needed_vecs = total_elems * num_primes;
    if (needed_vecs > tls_vecs_cap) {
        size_t new_cap = (needed_vecs > tls_vecs_cap * 2) ? needed_vecs * 2 : tls_vecs_cap * 2;
        if (new_cap < 200000) new_cap = 200000;
        tls_vecs = (int *)realloc(tls_vecs, new_cap * sizeof(int));
        tls_vecs_cap = new_cap;
    }
    if (total_elems > tls_is_zero_cap) {
        size_t new_cap = (total_elems > tls_is_zero_cap * 2) ? total_elems * 2 : tls_is_zero_cap * 2;
        if (new_cap < 100000) new_cap = 100000;
        tls_is_zero = (bool *)realloc(tls_is_zero, new_cap * sizeof(bool));
        tls_is_zero_cap = new_cap;
    }
    if (total_elems > tls_swar_cap) {
        size_t new_cap = (total_elems > tls_swar_cap * 2) ? total_elems * 2 : tls_swar_cap * 2;
        if (new_cap < 100000) new_cap = 100000;
        tls_swar_masks = (uint64_t *)realloc(tls_swar_masks, new_cap * sizeof(uint64_t));
        tls_swar_cap = new_cap;
    }
}

/* Compute worst-case max_I h(A, I) over all I_x x in [0, P-1] */
static SolResult worst_case_h(const uint64_t *A, int n) {
    uint64_t M = A[n - 1];
    int sum_omega = compute_sum_omega(A, n);

    DemandInfo info;
    compute_demand(A, n, &info);
    uint64_t P = compute_period(&info);

    SolResult best_res;
    best_res.h = 0;
    best_res.lo = 0;

    /* Fast check window lo = 1 */
    solve_window(A, n, 1, M, &best_res);
    if (best_res.h >= sum_omega) {
        return best_res; /* Reached absolute upper bound Corollary 2a */
    }

    /* Reuse thread-local memory buffers to prevent malloc/free lock contention */
    int num_primes = info.num_primes;
    size_t total_elems = P + M;
    ensure_tls_cap(total_elems, num_primes);

    int *vecs = tls_vecs;
    bool *is_zero = tls_is_zero;
    uint64_t *swar_masks = tls_swar_masks;

    memset(vecs, 0, total_elems * num_primes * sizeof(int));

    /* Fast Stride Sieve precomputation of capped valuations */
    int max_v_per_prime[MAX_PRIMES] = {0};
    for (int j = 0; j < num_primes; j++) {
        uint64_t p = info.primes[j];
        int req_e = info.demands[j];
        uint64_t pow_p = p;
        for (int k = 1; k <= req_e; k++) {
            for (uint64_t t = 0; t < total_elems; t += pow_p) {
                vecs[t * num_primes + j] = k;
            }
            max_v_per_prime[j] = k;
            if (pow_p > total_elems / p) break;
            pow_p *= p;
        }
    }

    uint64_t overall_max_swar = pack_vec_swar(max_v_per_prime, num_primes);

    for (uint64_t t = 0; t < total_elems; t++) {
        bool z = true;
        int *v = &vecs[t * num_primes];
        for (int j = 0; j < num_primes; j++) {
            if (v[j] > 0) { z = false; break; }
        }
        is_zero[t] = z;
        swar_masks[t] = z ? 0 : pack_vec_swar(v, num_primes);
    }

    int cand_indices[MAX_M];
    int cand_cnt = 0;

    for (uint64_t lo = 1; lo <= P; lo++) {
        if (best_res.h >= sum_omega) {
            break;
        }

        /* Deduplication: if leaving element (lo-1) and entering element (lo+M-1) are both zero */
        if (lo > 1 && is_zero[lo - 1] && is_zero[lo + M - 1]) {
            continue;
        }

        /* Build candidates for I_{lo} = [lo, lo + M - 1] */
        cand_cnt = 0;
        for (uint64_t t = lo; t < lo + M; t++) {
            if (!is_zero[t]) {
                cand_indices[cand_cnt++] = t;
            }
        }

        /* Bounded-depth check: can we cover this window with size <= best_res.h? */
        if (best_res.h > 0) {
            if (has_cover_of_size_le_k_swar(cand_indices, cand_cnt, swar_masks, overall_max_swar, &info, best_res.h)) {
                continue; /* This window has h <= best_res.h, cannot improve best_res.h */
            }
        }

        /* Exact cover solver to find new higher h */
        Candidate cands[MAX_M];
        for (int c = 0; c < cand_cnt; c++) {
            cands[c].val = cand_indices[c];
            memcpy(cands[c].v, &vecs[cand_indices[c] * num_primes], num_primes * sizeof(int));
        }

        uint64_t witness[MAX_M];
        int cur_h = solve_exact_cover(cands, cand_cnt, &info, witness);

        if (cur_h > best_res.h) {
            best_res.h = cur_h;
            best_res.lo = lo;
            int copy_cnt = (cur_h < MAX_M) ? cur_h : MAX_M;
            for (int i = 0; i < copy_cnt; i++) best_res.witness[i] = witness[i];
            /* Sort witness */
            for (int i = 0; i < best_res.h - 1; i++) {
                for (int j = i + 1; j < best_res.h; j++) {
                    if (best_res.witness[i] > best_res.witness[j]) {
                        uint64_t tmp = best_res.witness[i];
                        best_res.witness[i] = best_res.witness[j];
                        best_res.witness[j] = tmp;
                    }
                }
            }
        }
    }

    return best_res;
}

/* Run table check matching referee_check.py --table */
static void run_table_check(void) {
    printf("Running table validation...\n");

    /* Single instances check */
    {
        uint64_t A1[3] = {77, 91, 143};
        SolResult r1;
        solve_window(A1, 3, 5935, 143, &r1);
        printf("ErSu n=3: A=[77, 91, 143], I=[5935,6077] (|I|=143)\n");
        printf("   h = %d, witness B = [", r1.h);
        for (int i = 0; i < r1.h; i++) printf("%lu%s", r1.witness[i], (i + 1 < r1.h) ? ", " : "");
        printf("]  (prod(B) %% prod(A) == 0: %s)\n", verify_witness(A1, 3, r1.witness, r1.h) ? "CHECKED" : "FAILED");
        print_certificate(A1, 3, 5935, 143);
    }
    {
        uint64_t A2[4] = {299, 323, 391, 437};
        SolResult r2;
        solve_window(A2, 4, 96359, 437, &r2);
        printf("hub n=4 : A=[299, 323, 391, 437], I=[96359,96795] (|I|=437)\n");
        printf("   h = %d, witness B = [", r2.h);
        for (int i = 0; i < r2.h; i++) printf("%lu%s", r2.witness[i], (i + 1 < r2.h) ? ", " : "");
        printf("]  (prod(B) %% prod(A) == 0: %s)\n", verify_witness(A2, 4, r2.witness, r2.h) ? "CHECKED" : "FAILED");
        print_certificate(A2, 4, 96359, 437);
    }
    {
        uint64_t A3[4] = {13, 77, 91, 143};
        SolResult r3;
        solve_window(A3, 4, 5935, 143, &r3);
        printf("n=4 #2  : A=[13, 77, 91, 143], I=[5935,6077] (|I|=143)\n");
        printf("   h = %d, witness B = [", r3.h);
        for (int i = 0; i < r3.h; i++) printf("%lu%s", r3.witness[i], (i + 1 < r3.h) ? ", " : "");
        printf("]  (prod(B) %% prod(A) == 0: %s)\n", verify_witness(A3, 4, r3.witness, r3.h) ? "CHECKED" : "FAILED");
        print_certificate(A3, 4, 5935, 143);
    }

    /* Exhaustive tables */
    struct { int n; int maxM; } tests[3] = { {2, 16}, {3, 13}, {4, 10} };
    for (int t = 0; t < 3; t++) {
        int n = tests[t].n;
        int maxM = tests[t].maxM;

        int global_max_h = 0;
        uint64_t max_A[MAX_N];
        SolResult max_res;

        for (uint64_t M = n + 1; M <= (uint64_t)maxM; M++) {
            if (n == 2) {
                for (uint64_t a1 = 2; a1 < M; a1++) {
                    uint64_t A[2] = {a1, M};
                    SolResult res = worst_case_h(A, 2);
                    if (res.h > global_max_h) {
                        global_max_h = res.h;
                        max_A[0] = a1; max_A[1] = M;
                        max_res = res;
                    }
                }
            } else if (n == 3) {
                for (uint64_t a1 = 2; a1 < M; a1++) {
                    for (uint64_t a2 = a1 + 1; a2 < M; a2++) {
                        uint64_t A[3] = {a1, a2, M};
                        SolResult res = worst_case_h(A, 3);
                        if (res.h > global_max_h) {
                            global_max_h = res.h;
                            max_A[0] = a1; max_A[1] = a2; max_A[2] = M;
                            max_res = res;
                        }
                    }
                }
            } else if (n == 4) {
                for (uint64_t a1 = 2; a1 < M; a1++) {
                    for (uint64_t a2 = a1 + 1; a2 < M; a2++) {
                        for (uint64_t a3 = a2 + 1; a3 < M; a3++) {
                            uint64_t A[4] = {a1, a2, a3, M};
                            SolResult res = worst_case_h(A, 4);
                            if (res.h > global_max_h) {
                                global_max_h = res.h;
                                max_A[0] = a1; max_A[1] = a2; max_A[2] = a3; max_A[3] = M;
                                max_res = res;
                            }
                        }
                    }
                }
            }
        }
        printf("n=%d, M<=%d: max h = (%d, ([", n, maxM, global_max_h);
        for (int i = 0; i < n; i++) printf("%lu%s", max_A[i], (i + 1 < n) ? ", " : "");
        printf("], %lu))\n", max_res.lo);
    }
}

typedef struct {
    uint64_t a[MAX_N];
    int n;
} SetTuple;

/* Exhaustive search for n-element sets with req_minM <= max(A) <= maxM */
static void run_exhaustive_search_range(int target_n, int req_minM, int maxM, int num_threads) {
    omp_set_num_threads(num_threads);
    int minM = (req_minM > target_n + 1) ? req_minM : (target_n + 1);
    printf("Starting exhaustive search for n=%d, %d <= max(A) <= %d using %d threads...\n", target_n, minM, maxM, num_threads);
    fflush(stdout);

    double t0 = omp_get_wtime();

    int total_sets = 0;
    for (int M = minM; M <= maxM; M++) {
        int choices = 0;
        if (target_n == 4) {
            choices = (M - 2) * (M - 3) * (M - 4) / 6;
        } else if (target_n == 5) {
            choices = (M - 2) * (M - 3) * (M - 4) * (M - 5) / 24;
        }
        total_sets += choices;
    }

    printf("Total %d-element sets A to test: %d\n", target_n, total_sets);
    fflush(stdout);

    SetTuple *sets = (SetTuple *)malloc(total_sets * sizeof(SetTuple));

    int idx = 0;
    for (int M = minM; M <= maxM; M++) {
        if (target_n == 4) {
            for (uint64_t a1 = 2; a1 < (uint64_t)M; a1++) {
                for (uint64_t a2 = a1 + 1; a2 < (uint64_t)M; a2++) {
                    for (uint64_t a3 = a2 + 1; a3 < (uint64_t)M; a3++) {
                        sets[idx].a[0] = a1; sets[idx].a[1] = a2; sets[idx].a[2] = a3; sets[idx].a[3] = M;
                        sets[idx].n = 4;
                        idx++;
                    }
                }
            }
        } else if (target_n == 5) {
            for (uint64_t a1 = 2; a1 < (uint64_t)M; a1++) {
                for (uint64_t a2 = a1 + 1; a2 < (uint64_t)M; a2++) {
                    for (uint64_t a3 = a2 + 1; a3 < (uint64_t)M; a3++) {
                        for (uint64_t a4 = a3 + 1; a4 < (uint64_t)M; a4++) {
                            sets[idx].a[0] = a1; sets[idx].a[1] = a2; sets[idx].a[2] = a3; sets[idx].a[3] = a4; sets[idx].a[4] = M;
                            sets[idx].n = 5;
                            idx++;
                        }
                    }
                }
            }
        }
    }

    int *h_results = (int *)malloc(total_sets * sizeof(int));
    SolResult *sol_results = (SolResult *)malloc(total_sets * sizeof(SolResult));

    for (int M = minM; M <= maxM; M++) {
        double tm0 = omp_get_wtime();
        int m_start = 0;
        for (int m = minM; m < M; m++) {
            if (target_n == 4) m_start += (m - 2) * (m - 3) * (m - 4) / 6;
            else if (target_n == 5) m_start += (m - 2) * (m - 3) * (m - 4) * (m - 5) / 24;
        }
        int m_cnt = 0;
        if (target_n == 4) m_cnt = (M - 2) * (M - 3) * (M - 4) / 6;
        else if (target_n == 5) m_cnt = (M - 2) * (M - 3) * (M - 4) * (M - 5) / 24;

        #pragma omp parallel for schedule(dynamic, 16)
        for (int i = m_start; i < m_start + m_cnt; i++) {
            sol_results[i] = worst_case_h(sets[i].a, sets[i].n);
            h_results[i] = sol_results[i].h;
        }
        double tm1 = omp_get_wtime();
        printf("Done M = %2d (%4d sets) in %6.2f s (total elapsed: %6.2f s)\n", M, m_cnt, tm1 - tm0, tm1 - t0);
        fflush(stdout);
    }

    double t1 = omp_get_wtime();

    int counts[16] = {0};
    int max_h_found = 0;
    for (int i = 0; i < total_sets; i++) {
        int h = h_results[i];
        if (h >= 0 && h < 16) counts[h]++;
        if (h > max_h_found) max_h_found = h;
    }

    printf("\n=== EXHAUSTIVE SEARCH RESULTS (n=%d, max(A) <= %d) ===\n", target_n, maxM);
    printf("Total sets evaluated: %d\n", total_sets);
    printf("Runtime: %.2f seconds\n", t1 - t0);
    printf("Distribution of max_I h(A, I):\n");
    for (int h = 0; h < 16; h++) {
        if (counts[h] > 0) {
            printf("  h = %d : %d sets (%.2f%%)\n", h, counts[h], 100.0 * counts[h] / total_sets);
        }
    }

    if (target_n == 4) {
        printf("\nSets attaining max_I h(A, I) = 5:\n");
        int count_5 = 0;
        for (int i = 0; i < total_sets; i++) {
            if (h_results[i] == 5) {
                count_5++;
                SolResult res = sol_results[i];
                printf("  #%d: A={%lu, %lu, %lu, %lu}, I=[%lu, %lu], witness B=[",
                       count_5, sets[i].a[0], sets[i].a[1], sets[i].a[2], sets[i].a[3], res.lo, res.lo + sets[i].a[3] - 1);
                for (int k = 0; k < res.h; k++) {
                    printf("%lu%s", res.witness[k], (k + 1 < res.h) ? ", " : "");
                }
                printf("]\n");
                print_certificate(sets[i].a, 4, res.lo, sets[i].a[3]);
            }
        }
        if (count_5 == 0) printf("  None\n");

        printf("\nSets attaining max_I h(A, I) >= 6:\n");
        int count_6 = 0;
        for (int i = 0; i < total_sets; i++) {
            if (h_results[i] >= 6) {
                count_6++;
                SolResult res = sol_results[i];
                printf("  #%d: A={%lu, %lu, %lu, %lu}, max_I h(A,I) = %d, I=[%lu, %lu], witness B=[",
                       count_6, sets[i].a[0], sets[i].a[1], sets[i].a[2], sets[i].a[3], res.h, res.lo, res.lo + sets[i].a[3] - 1);
                for (int k = 0; k < res.h; k++) {
                    printf("%lu%s", res.witness[k], (k + 1 < res.h) ? ", " : "");
                }
                printf("]\n");
                print_certificate(sets[i].a, 4, res.lo, sets[i].a[3]);
            }
        }
        if (count_6 == 0) printf("  None\n");
    } else if (target_n == 5) {
        printf("\nSets attaining max_I h(A, I) = 6:\n");
        int count_6 = 0;
        for (int i = 0; i < total_sets; i++) {
            if (h_results[i] == 6) {
                count_6++;
                SolResult res = sol_results[i];
                printf("  #%d: A={%lu, %lu, %lu, %lu, %lu}, I=[%lu, %lu], witness B=[",
                       count_6, sets[i].a[0], sets[i].a[1], sets[i].a[2], sets[i].a[3], sets[i].a[4], res.lo, res.lo + sets[i].a[4] - 1);
                for (int k = 0; k < res.h; k++) {
                    printf("%lu%s", res.witness[k], (k + 1 < res.h) ? ", " : "");
                }
                printf("]\n");
                print_certificate(sets[i].a, 5, res.lo, sets[i].a[4]);
            }
        }
        if (count_6 == 0) printf("  None\n");

        printf("\nSets attaining max_I h(A, I) >= 7:\n");
        int count_7 = 0;
        for (int i = 0; i < total_sets; i++) {
            if (h_results[i] >= 7) {
                count_7++;
                SolResult res = sol_results[i];
                printf("  #%d: A={%lu, %lu, %lu, %lu, %lu}, max_I h(A,I) = %d, I=[%lu, %lu], witness B=[",
                       count_7, sets[i].a[0], sets[i].a[1], sets[i].a[2], sets[i].a[3], sets[i].a[4], res.h, res.lo, res.lo + sets[i].a[4] - 1);
                for (int k = 0; k < res.h; k++) {
                    printf("%lu%s", res.witness[k], (k + 1 < res.h) ? ", " : "");
                }
                printf("]\n");
                print_certificate(sets[i].a, 5, res.lo, sets[i].a[4]);
            }
        }
        if (count_7 == 0) printf("  None\n");
    }

    free(sets);
    free(h_results);
    free(sol_results);
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--table") == 0) {
        double t0 = omp_get_wtime();
        run_table_check();
        printf("seconds %.2f\n", omp_get_wtime() - t0);
        return 0;
    }

    if (argc >= 2 && strcmp(argv[1], "--search") == 0) {
        int minM = -1;
        int maxM = 40;
        int threads = 4;
        int target_n = 4;
        for (int i = 2; i < argc; i++) {
            if (strcmp(argv[i], "--minM") == 0 && i + 1 < argc) {
                minM = atoi(argv[i + 1]);
                i++;
            } else if (strcmp(argv[i], "--maxM") == 0 && i + 1 < argc) {
                maxM = atoi(argv[i + 1]);
                i++;
            } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
                threads = atoi(argv[i + 1]);
                i++;
            } else if (strcmp(argv[i], "--n") == 0 && i + 1 < argc) {
                target_n = atoi(argv[i + 1]);
                i++;
            }
        }
        if (minM != -1) {
            /* If minM is specified, run search for minM <= max(A) <= maxM */
            /* We handle this by setting minM in run_exhaustive_search */
        }
        run_exhaustive_search_range(target_n, minM, maxM, threads);
        return 0;
    }

    /* Single set / window check */
    if (argc >= 2) {
        int n = 0;
        uint64_t A[MAX_N];
        uint64_t lo = 0, hi = 0;
        bool has_interval = false;

        for (int i = 1; i < argc; i++) {
            if (strcmp(argv[i], "--interval") == 0 && i + 2 < argc) {
                lo = strtoull(argv[i + 1], NULL, 10);
                hi = strtoull(argv[i + 2], NULL, 10);
                has_interval = true;
                i += 2;
            } else if (argv[i][0] != '-') {
                A[n++] = strtoull(argv[i], NULL, 10);
            }
        }

        if (n > 0 && has_interval) {
            uint64_t len = hi - lo + 1;
            SolResult res;
            solve_window(A, n, lo, len, &res);
            printf("A=[");
            for (int i = 0; i < n; i++) printf("%lu%s", A[i], (i + 1 < n) ? ", " : "");
            printf("], I=[%lu, %lu] (|I|=%lu)\n", lo, hi, len);
            printf("   h = %d, witness B = [", res.h);
            for (int i = 0; i < res.h; i++) printf("%lu%s", res.witness[i], (i + 1 < res.h) ? ", " : "");
            printf("]  (prod(B) %% prod(A) == 0: %s)\n", verify_witness(A, n, res.witness, res.h) ? "CHECKED" : "FAILED");
            print_certificate(A, n, lo, len);
            return 0;
        }
    }

    printf("Usage:\n");
    printf("  %s --table                     # Run table validation matching referee_check.py\n", argv[0]);
    printf("  %s --search [--maxM M] [--threads T]  # Run exhaustive search for n=4 up to M\n", argv[0]);
    printf("  %s a1 a2 ... an --interval lo hi       # Evaluate single set A on interval [lo, hi]\n", argv[0]);
    return 0;
}
