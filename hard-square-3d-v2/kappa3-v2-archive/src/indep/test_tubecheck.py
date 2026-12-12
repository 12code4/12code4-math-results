#!/usr/bin/env python3
"""Test tubecheck.c against the literal dense M of check_tube.py (small a, B).

For each case: random positive float32 v in the compact order (index = sum r_i q^i),
compare (M M^T v) from `tubecheck apply` with numpy (dense literal M, states ordered
by the same compact index), and check that `tubecheck cert` returns an R that is
>= the float max ratio and >= lambda_max(MM^T) from numpy.
"""
import itertools, os, subprocess, sys, tempfile
import numpy as np
from check_tube import line_masks

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "tubecheck")


def dense_M_compact(a, B):
    lm = line_masks(B)
    q = len(lm)
    nS = q ** a
    ranks = np.array(list(itertools.product(range(q), repeat=a)))[:, ::-1]  # row k -> digits r_0..r_{a-1} of index k
    # verify ordering: index = sum r_i q^i
    idx = (ranks * (q ** np.arange(a))).sum(axis=1)
    assert (idx == np.arange(nS)).all()
    masks = np.array(lm)[ranks]  # (nS, a)
    M = np.ones((nS, nS), dtype=np.int8)
    for i in range(a):  # E-line i at u=2i touches O-lines with u = 2i-1, 2i+1 (mod 2a)
        for du in (-1, 1):
            j = (((2 * i + du) % (2 * a)) - 1) // 2
            M &= ((masks[:, i][:, None] & masks[:, j][None, :]) == 0).astype(np.int8)
    return M.astype(np.float64), q


def main():
    rng = np.random.default_rng(12345)
    cases = [(2, 2), (2, 4), (2, 6), (3, 2), (3, 4), (3, 6), (4, 2), (4, 4), (5, 2), (5, 4), (2, 8), (6, 2)]
    tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR"))
    ok_all = True
    for a, B in cases:
        M, q = dense_M_compact(a, B)
        nS = q ** a
        if nS > 6000:
            continue
        A = M @ M.T
        lam = np.linalg.eigvalsh(A).max()
        v = rng.uniform(0.1, 1.0, nS).astype(np.float32)
        fin = os.path.join(tmp, "v.f32"); fout = os.path.join(tmp, "w.f64")
        v.tofile(fin)
        subprocess.run([EXE, "apply", str(a), str(B), fin, fout], check=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"), stderr=subprocess.DEVNULL)
        w = np.fromfile(fout, dtype=np.float64)
        ref = A @ v.astype(np.float64)
        err = np.max(np.abs(w - ref) / ref)
        # Perron-like vector to make the cert test meaningful
        x = np.ones(nS)
        for _ in range(300):
            x = A @ x; x /= x.max()
        xv = x.astype(np.float32)
        xv.tofile(fin)
        out = subprocess.run([EXE, "cert", str(a), str(B), fin], check=True, capture_output=True, text=True,
                             env=dict(os.environ, OMP_NUM_THREADS="1")).stdout
        R = float.fromhex([l for l in out.splitlines() if l.startswith("R_UPPER_HEX")][0].split()[1])
        ratio_np = np.max((A @ xv.astype(np.float64)) / xv.astype(np.float64))
        ok = err < 1e-12 and R >= ratio_np and R >= lam
        ok_all &= ok
        N = a * B
        print(f"a={a} B={B} q={q} states={nS}: apply rel.err={err:.2e}; lambda^(1/2N)={lam ** (1 / (2 * N)):.12f}; "
              f"cert R^(1/2N)={R ** (1 / (2 * N)):.12f} (R-ratio_np)/R={(R - ratio_np) / R:.1e} "
              f"{'OK' if ok else 'FAIL'}", flush=True)
    print("ALL OK" if ok_all else "FAILURES")


if __name__ == "__main__":
    main()
