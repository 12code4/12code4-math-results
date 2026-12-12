"""Python side of glue_region.c: build a region's gluing DP in C and evaluate region laws through
a persistent server process (float, or exact via residues modulo 62-bit primes + CRT).

Exactness of the modular route: every final numerator is a sum of products of unit-table
numerators, hence an integer in [0, D] where D = prod(unit denominators) (the numerators sum to D
because each unit law sums to 1; this is re-checked after reconstruction).  Residues modulo
primes q_1..q_m with prod q_i > D determine it uniquely (CRT)."""
from __future__ import annotations

import os
import subprocess
import tempfile

import numpy as np

import kagome_regions as kr

try:
    import gmpy2
    _mpz = gmpy2.mpz
except ImportError:          # pragma: no cover
    gmpy2 = None
    _mpz = int


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):   # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_below(start, count):
    out, n = [], start - 1 if start % 2 == 0 else start
    while len(out) < count:
        n -= 2
        if _is_prime(n):
            out.append(n)
    return out


PRIMES = primes_below(1 << 62, 64)


class GlueServer:
    def __init__(self, binary, tiles_parts, tiles_tips, boundary, log=None):
        self.dir = tempfile.mkdtemp(prefix="glue_")
        ids = {}
        for tips in tiles_tips:
            for v in tips:
                ids.setdefault(v, len(ids))
        for v in boundary:
            assert v in ids
        spec = os.path.join(self.dir, "spec.bin")
        with open(spec, "wb") as f:
            np.array([len(tiles_tips)], np.int64).tofile(f)
            for parts, tips in zip(tiles_parts, tiles_tips):
                np.array([len(tips)], np.int64).tofile(f)
                np.array([ids[v] for v in tips], np.int64).tofile(f)
                np.array([len(parts)], np.int64).tofile(f)
                np.array(parts, np.uint8).reshape(len(parts), len(tips)).tofile(f)
            np.array([len(boundary)], np.int64).tofile(f)
            np.array([ids[v] for v in boundary], np.int64).tofile(f)
        fin = os.path.join(self.dir, "final.bin")
        self.proc = subprocess.Popen([binary, spec, fin], stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        # wait for the build: the server writes final.bin, then the stderr line "built"
        msgs = []
        while True:
            line = self.proc.stderr.readline().decode()
            if not line:
                raise RuntimeError("glue_region failed: %s" % "".join(msgs))
            msgs.append(line)
            if log:
                log("    " + line.rstrip())
            if "built" in line:
                break
        self.build_log = "".join(msgs)
        with open(fin, "rb") as f:
            nlive = int(np.fromfile(f, np.int64, 1)[0])
            live = np.fromfile(f, np.int64, nlive).tolist()
            ns = int(np.fromfile(f, np.int64, 1)[0])
            S = np.fromfile(f, np.uint8, ns * nlive).reshape(ns, nlive)
        inv = {i: v for v, i in ids.items()}
        live = [inv[i] for i in live]
        assert sorted(map(repr, live)) == sorted(map(repr, boundary))
        perm = [live.index(b) for b in boundary]
        self.final = [kr.canon(tuple(int(r[k]) for k in perm)) for r in S.tolist()]
        assert len(set(self.final)) == len(self.final)
        self.nparts = [len(p) for p in tiles_parts]
        self.nfinal = ns

    def _send(self, arr):
        self.proc.stdin.write(arr.tobytes())

    def float(self, tvecs):
        self._send(np.array([1], np.int64))
        for t, n in zip(tvecs, self.nparts):
            t = np.asarray(t, np.float64)
            assert len(t) == n
            self._send(t)
        self.proc.stdin.flush()
        buf = self.proc.stdout.read(8 * self.nfinal)
        return np.frombuffer(buf, np.float64).copy()

    def mod(self, q, tres):
        self._send(np.array([2], np.int64))
        self._send(np.array([q], np.uint64))
        for t, n in zip(tres, self.nparts):
            assert len(t) == n
            self._send(np.array(t, np.uint64))
        self.proc.stdin.flush()
        buf = self.proc.stdout.read(8 * self.nfinal)
        return np.frombuffer(buf, np.uint64).copy()

    def exact(self, tnums, D):
        """tnums: per tile, list of nonneg Python ints; D = product of the tile denominators.
        Returns the exact final numerators (Python ints) over D."""
        need, m, ps = D + 1, 1, []
        for q in PRIMES:
            if m > need:
                break
            ps.append(q)
            m *= q
        assert m > need, "not enough primes"
        x = [_mpz(0)] * self.nfinal
        M = _mpz(1)
        for q in ps:
            res = self.mod(q, [[int(v) % q for v in t] for t in tnums]).tolist()
            inv = pow(int(M % q), -1, q)
            Mq = int(M % q)
            new = []
            for xi, r in zip(x, res):
                k = ((r - int(xi % q)) * inv) % q
                new.append(xi + M * k)
            x = new
            M *= q
            del Mq
        out = [int(v) for v in x]
        assert sum(out) == D, "CRT reconstruction does not sum to D"
        assert min(out) >= 0 and max(out) <= D
        return out

    def close(self):
        try:
            self._send(np.array([0], np.int64))
            self.proc.stdin.close()
            self.proc.wait(timeout=10)
        except Exception:
            self.proc.kill()
