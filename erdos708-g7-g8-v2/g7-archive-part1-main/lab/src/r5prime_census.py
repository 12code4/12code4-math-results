"""Erdős #708 Task J10 (c): GT Census for 201 <= M <= 600.
Scans all self-covering 5-sets in (M/2, M] with max(A) = M for 201 <= M <= 600,
testing GT on each.
Uses an optimized C scanner for speed and verifies failures in Python with is_k4e.
"""

import os
import sys
import time
import subprocess

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from n5_branches_check import is_k4e
from r5prime_gt import gt_ok

# C code for fast scanning of self-covering 5-sets and plain GT testing
C_CODE = r"""
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>

typedef struct {
    int p;
    int e;
} PrimeExp;

typedef struct {
    int num;
    PrimeExp pe[4];
    int count;
} Fact;

Fact facts[601];

void precompute_facts() {
    for (int i = 1; i <= 600; i++) {
        facts[i].num = i;
        facts[i].count = 0;
        int temp = i;
        for (int p = 2; p * p <= temp; p++) {
            if (temp % p == 0) {
                int e = 0;
                while (temp % p == 0) { temp /= p; e++; }
                facts[i].pe[facts[i].count].p = p;
                facts[i].pe[facts[i].count].e = e;
                facts[i].count++;
            }
        }
        if (temp > 1) {
            facts[i].pe[facts[i].count].p = temp;
            facts[i].pe[facts[i].count].e = 1;
            facts[i].count++;
        }
    }
}

int vp(int n, int p) {
    int e = 0;
    while (n % p == 0) { n /= p; e++; }
    return e;
}

int unc_fast3(int x, int y1, int y2, int y3) {
    int unc = 1;
    for (int k = 0; k < facts[x].count; k++) {
        int p = facts[x].pe[k].p;
        int ex = facts[x].pe[k].e;
        int e1 = vp(y1, p);
        int e2 = vp(y2, p);
        int e3 = vp(y3, p);
        int max_e = e1;
        if (e2 > max_e) max_e = e2;
        if (e3 > max_e) max_e = e3;
        if (ex > max_e) {
            for (int i = 0; i < ex - max_e; i++) unc *= p;
        }
    }
    return unc;
}

int unc_fast4(int x, int y1, int y2, int y3, int y4) {
    int unc = 1;
    for (int k = 0; k < facts[x].count; k++) {
        int p = facts[x].pe[k].p;
        int ex = facts[x].pe[k].e;
        int e1 = vp(y1, p);
        int e2 = vp(y2, p);
        int e3 = vp(y3, p);
        int e4 = vp(y4, p);
        int max_e = e1;
        if (e2 > max_e) max_e = e2;
        if (e3 > max_e) max_e = e3;
        if (e4 > max_e) max_e = e4;
        if (ex > max_e) {
            for (int i = 0; i < ex - max_e; i++) unc *= p;
        }
    }
    return unc;
}

long long gcd(long long a, long long b) {
    while (b) {
        long long t = a % b;
        a = b;
        b = t;
    }
    return a;
}

long long safe_lcm(long long a, long long b) {
    if (a == 0 || b == 0) return 0;
    long long g = gcd(a, b);
    long long a_g = a / g;
    if (a_g > LLONG_MAX / b) return LLONG_MAX;
    return a_g * b;
}

int is_prime_power(int n) {
    return facts[n].count <= 1;
}

typedef struct {
    int p;
    int e;
} PrimePow;

typedef struct {
    PrimePow pe[10];
    int count;
    int val;
} Div;

Div divs_arr[5][64];
int num_divs[5];
int budget[601];
int used_thr[5];
int thr_vals[5] = {2, 3, 4, 5, 6};

int gt_rec(int k, int *order) {
    if (k == 5) return 1;
    int elem_idx = order[k];
    int tried[10] = {0};

    for (int j = 0; j < 5; j++) {
        if (used_thr[j]) continue;
        int th = thr_vals[j];
        if (tried[j]) continue;
        tried[j] = 1;

        used_thr[j] = 1;
        for (int d = 0; d < num_divs[elem_idx]; d++) {
            Div *dv = &divs_arr[elem_idx][d];
            if (dv->val < th) continue;
            int is_min = 1;
            for (int d2 = 0; d2 < num_divs[elem_idx]; d2++) {
                if (d2 == d) continue;
                Div *dv2 = &divs_arr[elem_idx][d2];
                if (dv2->val >= th && dv2->val < dv->val && (dv->val % dv2->val == 0)) {
                    is_min = 0;
                    break;
                }
            }
            if (!is_min) continue;

            int ok_bud = 1;
            for (int p_i = 0; p_i < dv->count; p_i++) {
                if (budget[dv->pe[p_i].p] < dv->pe[p_i].e) {
                    ok_bud = 0;
                    break;
                }
            }
            if (ok_bud) {
                for (int p_i = 0; p_i < dv->count; p_i++) {
                    budget[dv->pe[p_i].p] -= dv->pe[p_i].e;
                }
                if (gt_rec(k + 1, order)) {
                    for (int p_i = 0; p_i < dv->count; p_i++) {
                        budget[dv->pe[p_i].p] += dv->pe[p_i].e;
                    }
                    used_thr[j] = 0;
                    return 1;
                }
                for (int p_i = 0; p_i < dv->count; p_i++) {
                    budget[dv->pe[p_i].p] += dv->pe[p_i].e;
                }
            }
        }
        used_thr[j] = 0;
    }
    return 0;
}

int gt_ok_c(int X[5]) {
    int lam[601] = {0};
    int primes_used[20];
    int num_p = 0;

    for (int i = 0; i < 5; i++) {
        int x = X[i];
        for (int k = 0; k < facts[x].count; k++) {
            int p = facts[x].pe[k].p;
            int e = facts[x].pe[k].e;
            if (lam[p] == 0) {
                primes_used[num_p++] = p;
            }
            if (e > lam[p]) lam[p] = e;
        }
    }

    for (int i = 0; i < num_p; i++) {
        budget[primes_used[i]] = lam[primes_used[i]];
    }

    for (int i = 0; i < 5; i++) {
        int x = X[i];
        int nd = 0;
        int count_pe = facts[x].count;
        int max_comb = 1;
        for (int k = 0; k < count_pe; k++) max_comb *= (facts[x].pe[k].e + 1);

        for (int c = 0; c < max_comb; c++) {
            int temp_c = c;
            int val = 1;
            Div dv;
            dv.count = 0;
            for (int k = 0; k < count_pe; k++) {
                int exp_k = temp_c % (facts[x].pe[k].e + 1);
                temp_c /= (facts[x].pe[k].e + 1);
                if (exp_k > 0) {
                    dv.pe[dv.count].p = facts[x].pe[k].p;
                    dv.pe[dv.count].e = exp_k;
                    dv.count++;
                    for (int pow = 0; pow < exp_k; pow++) val *= facts[x].pe[k].p;
                }
            }
            dv.val = val;
            divs_arr[i][nd++] = dv;
        }
        num_divs[i] = nd;
    }

    int order[5] = {0, 1, 2, 3, 4};
    for (int i = 0; i < 4; i++) {
        for (int j = i + 1; j < 5; j++) {
            if (num_divs[order[i]] > num_divs[order[j]]) {
                int t = order[i]; order[i] = order[j]; order[j] = t;
            }
        }
    }

    for (int j = 0; j < 5; j++) used_thr[j] = 0;

    return gt_rec(0, order);
}

int main() {
    precompute_facts();
    int total = 0;

    for (int M = 201; M <= 600; M++) {
        int lo = M / 2 + 1;
        int cands[300];
        int nc = 0;
        for (int x = lo; x < M; x++) {
            if (!is_prime_power(x)) {
                cands[nc++] = x;
            }
        }
        for (int i0 = 0; i0 < nc; i0++) {
            long long x0 = cands[i0];
            for (int i1 = i0 + 1; i1 < nc; i1++) {
                long long x1 = cands[i1];
                for (int i2 = i1 + 1; i2 < nc; i2++) {
                    long long x2 = cands[i2];

                    long long uM  = unc_fast3(M,  x0, x1, x2);
                    long long u0  = unc_fast3(x0, x1, x2, M);
                    long long u1  = unc_fast3(x1, x0, x2, M);
                    long long u2  = unc_fast3(x2, x0, x1, M);

                    long long step = uM;
                    step = safe_lcm(step, u0);
                    if (step >= M) continue;
                    step = safe_lcm(step, u1);
                    if (step >= M) continue;
                    step = safe_lcm(step, u2);
                    if (step >= M) continue;

                    long long start = x2 + 1;
                    long long first_c = ((start + step - 1) / step) * step;

                    for (long long c = first_c; c < M; c += step) {
                        if (!is_prime_power(c)) {
                            if (unc_fast4(x0, x1, x2, c, M) == 1 &&
                                unc_fast4(x1, x0, x2, c, M) == 1 &&
                                unc_fast4(x2, x0, x1, c, M) == 1 &&
                                unc_fast4(c,  x0, x1, x2, M) == 1 &&
                                unc_fast4(M,  x0, x1, x2, c) == 1) {
                                total++;
                                int X[5] = {x0, x1, x2, c, M};
                                if (!gt_ok_c(X)) {
                                    printf("FAIL %d %d %d %d %d %d\n", M, X[0], X[1], X[2], X[3], X[4]);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    printf("TOTAL %d\n", total);
    return 0;
}
"""


def main():
    lo, hi = 201, 600
    t0 = time.time()

    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip()
    py_ver = sys.version.replace('\n', ' ')

    c_src_path = "/tmp/r5prime_census_fast.c"
    c_bin_path = "/tmp/r5prime_census_fast"

    with open(c_src_path, "w") as f:
        f.write(C_CODE)

    subprocess.check_call(["gcc", "-O3", c_src_path, "-o", c_bin_path])

    proc = subprocess.Popen([c_bin_path], stdout=subprocess.PIPE, text=True)

    total_sets = 0
    bad_plain = []

    for line in proc.stdout:
        line = line.strip()
        if line.startswith("FAIL"):
            parts = [int(x) for x in line.split()[1:]]
            M = parts[0]
            X = tuple(parts[1:])
            # Double check in Python
            k4e = is_k4e(X)
            bad_plain.append((M, X, k4e))
        elif line.startswith("TOTAL"):
            total_sets = int(line.split()[1])

    proc.wait()

    elapsed = time.time() - t0

    non_k4e_plain = [b for b in bad_plain if not b[2]]

    lines = []
    lines.append(f"Git commit: {commit}")
    lines.append(f"Python version: {py_ver}")
    lines.append(f"Wall-clock runtime: {elapsed:.2f}s")
    lines.append("========================================\n")
    lines.append(f"Scanned range: {lo} <= M <= {hi}")
    lines.append(f"Total self-covering 5-sets: {total_sets}")
    lines.append(f"Plain GT failures: {len(bad_plain)}")
    lines.append(f"Non-K4-e plain GT failures: {len(non_k4e_plain)}\n")

    lines.append("Plain GT failures (M, X, is_k4e):")
    for b in bad_plain:
        lines.append(f"  M={b[0]}: {b[1]} (is_k4e={b[2]})")

    lines.append("\nFirst Plain GT failure:")
    if bad_plain:
        lines.append(f"  M={bad_plain[0][0]}: {bad_plain[0][1]} (is_k4e={bad_plain[0][2]})")
    else:
        lines.append("  None")

    lines.append("\nFirst non-K4-e Plain GT failure:")
    if non_k4e_plain:
        lines.append(f"  M={non_k4e_plain[0][0]}: {non_k4e_plain[0][1]} (is_k4e={non_k4e_plain[0][2]})")
    else:
        lines.append("  None (Expected)")

    out_content = "\n".join(lines) + "\n"

    out_path = os.path.join(os.path.dirname(__file__), "..", "results", "r5prime_census_201_600.txt")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        f.write(out_content)

    print(out_content)
    print(f"Results written to {out_path}")


if __name__ == "__main__":
    main()
