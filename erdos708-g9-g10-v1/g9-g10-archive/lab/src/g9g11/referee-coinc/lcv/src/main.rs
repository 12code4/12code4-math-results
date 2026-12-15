// lcv: independent re-implementation of the Lemma C game (referee, Entry 286-R), written from the note
// notes/coincidence-certificate-claude-2026-12-14.md, in Rust, with EXACT state keys (no hashing) and
// explicit invariant checks. Modes:
//   lcv check T CAP        < sets      : value of the game, same strategy rules as the note (rule 2 then rule 1)
//   lcv play  T CAP K SEED < sets      : as check, then for every OK set replay the strategy in K real windows
//                                        (random and crafted to force coincidences), asserting every step of the
//                                        abstraction and the final divisibility N | prod B with |B| <= value.
// Input lines: "a1 .. an" or "L M a1 .. an"; strict: exactly NREQ (env, default 9) distinct integers in [2, 32767],
// max = M when given. Anything else prints ERR.
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
#[derive(Default)]
struct Fnv(u64);
impl Hasher for Fnv {
    fn finish(&self) -> u64 { let mut z = self.0; z ^= z >> 33; z = z.wrapping_mul(0xff51afd7ed558ccd); z ^= z >> 33; z }
    fn write(&mut self, b: &[u8]) {
        let mut h = self.0 ^ 0x9E3779B97F4A7C15;
        let mut it = b.chunks_exact(8);
        for c in &mut it { let x = u64::from_le_bytes(c.try_into().unwrap()); h = (h ^ x).wrapping_mul(0xbf58476d1ce4e5b9).rotate_left(31); }
        for &x in it.remainder() { h = (h ^ x as u64).wrapping_mul(0x94d049bb133111eb); }
        self.0 = h;
    }
    fn write_u64(&mut self, x: u64) { self.0 = (self.0 ^ x ^ 0x9E3779B97F4A7C15).wrapping_mul(0xbf58476d1ce4e5b9).rotate_left(31); }
    fn write_usize(&mut self, x: usize) { self.write_u64(x as u64); }
}
type FB = BuildHasherDefault<Fnv>;
use std::io::{self, BufRead, Write};

const FAIL: i32 = 99;

struct G {
    m: u64,
    t: i32,
    p: Vec<u64>,
    rule: u8,
    ord: u8,
    memo: HashMap<Box<[u64]>, (i32, u64), FB>,
    done: u64,
    onpath: HashSet<Box<[u64]>, FB>,
    depth: usize,
    nstates: u64,
    cap: u64,
    capped: bool,
    over48: u64,
    tab: Vec<Ty>,
}

// A point type (exponent vector over the primes of N) is packed 4 bits per prime (at most 16 primes), prime index 0 in
// the top nibble, so u64 order is the lexicographic order of exponent vectors (the order the author's code sorts by).
// Every D_x is an lcm or coprime product of moduli <= M, so each exponent is <= log2(M); ev() asserts < 15, and the
// parser refuses sets with more than 16 primes.
type Ty = u64;
#[derive(Clone, Debug)]
struct St {
    pts: Vec<Ty>,
    pend: Vec<u64>,
}
#[inline]
fn nib(e: Ty, i: usize) -> u64 {
    (e >> (60 - 4 * i)) & 15
}

impl G {
    fn build_tab(&mut self) {
        let mut t = vec![u64::MAX; (self.m + 1) as usize];
        for v in 1..=self.m {
            let mut w = v;
            let mut e: Ty = 0;
            for (i, &q) in self.p.iter().enumerate() {
                let mut c = 0u64;
                while w % q == 0 { w /= q; c += 1; }
                if c >= 15 { e = u64::MAX; break; }
                e |= c << (60 - 4 * i);
            }
            if w == 1 && e != u64::MAX { t[v as usize] = e; }
        }
        self.tab = t;
    }
    fn ev(&self, v: u64) -> Ty {
        if (v as usize) < self.tab.len() {
            let e = self.tab[v as usize];
            assert!(e != u64::MAX, "modulus has a prime outside N");
            return e;
        }
        self.ev_slow(v)
    }
    fn ev_slow(&self, mut v: u64) -> Ty {
        let mut e: Ty = 0;
        for (i, &q) in self.p.iter().enumerate() {
            let mut c = 0u64;
            while v % q == 0 {
                v /= q;
                c += 1;
            }
            assert!(c < 15);
            e |= c << (60 - 4 * i);
        }
        assert!(v == 1, "modulus has a prime outside N");
        e
    }
    fn capv(&self, e: Ty) -> u64 {
        let mut x: u64 = 1;
        for i in 0..self.p.len() {
            for _ in 0..nib(e, i) {
                x *= self.p[i];
                if x > self.m {
                    return self.m + 1;
                }
            }
        }
        x
    }
    fn lcm(&self, a: Ty, b: Ty) -> Ty {
        let mut r = 0;
        for i in 0..self.p.len() {
            r |= nib(a, i).max(nib(b, i)) << (60 - 4 * i);
        }
        r
    }
    fn divides(&self, a: Ty, b: Ty) -> bool {
        (0..self.p.len()).all(|i| nib(a, i) <= nib(b, i))
    }
    fn coprime(&self, a: Ty, b: Ty) -> bool {
        (0..self.p.len()).all(|i| nib(a, i) == 0 || nib(b, i) == 0)
    }
    fn kappa_lcm(&self, a: Ty, b: Ty) -> u64 {
        let lv = self.capv(self.lcm(a, b));
        if lv >= self.m { 1 } else { (self.m + lv - 1) / lv }
    }
    fn norm(&self, s: &mut St) {
        s.pts.sort_unstable();
        let m = self.m;
        // processing order (Entry 288): 0 = floor(M/d) asc, larger d first; 1 = floor(M/d) asc, smaller d first;
        // 4 = ceil(M/d) asc, smaller d first. Any order is a choice of the strategy (note, "Order").
        match self.ord {
            0 => s.pend.sort_by(|&a, &b| (m / a).cmp(&(m / b)).then(b.cmp(&a))),
            1 => s.pend.sort_by(|&a, &b| (m / a).cmp(&(m / b)).then(a.cmp(&b))),
            _ => s.pend.sort_by(|&a, &b| ((m + a - 1) / a).cmp(&((m + b - 1) / b)).then(a.cmp(&b))),
        }
    }
    fn key(&self, s: &St) -> Box<[u64]> {
        let mut k = Vec::with_capacity(1 + s.pts.len() + s.pend.len());
        k.extend_from_slice(&s.pts);
        k.push(u64::MAX);
        k.extend_from_slice(&s.pend);
        k.into_boxed_slice()
    }
    fn is_prime_piece(&self, v: u64) -> bool {
        self.p.contains(&v)
    }
    fn okm(&self, mm: u64, pts: &[Ty]) -> bool {
        if mm > self.m {
            return false;
        }
        let e = self.ev(mm);
        let c = pts.iter().filter(|&&d| self.divides(e, d)).count() as u64;
        if self.rule == 2 { self.m / mm > c } else { c == 0 }
    }
    fn regroup(&self, pieces: &[u64], pts: &[Ty]) -> Vec<u64> {
        let mut band: Vec<u64> = pieces.iter().copied().filter(|&x| x > 7).collect();
        let mut sm: Vec<u64> = pieces.iter().copied().filter(|&x| x <= 7).collect();
        band.sort_by(|a, b| b.cmp(a));
        sm.sort_by(|a, b| b.cmp(a));
        let mut ub = vec![false; band.len()];
        let mut us = vec![false; sm.len()];
        let mut out = vec![];
        for i in 0..band.len() {
            if ub[i] {
                continue;
            }
            ub[i] = true;
            let mut m = band[i];
            let mut done = false;
            for j in i + 1..band.len() {
                if !ub[j] && band[j] == band[i] && self.okm(m * band[j], pts) {
                    m *= band[j];
                    ub[j] = true;
                    done = true;
                    break;
                }
            }
            if !done {
                for j in i + 1..band.len() {
                    if !ub[j] && self.okm(m * band[j], pts) {
                        m *= band[j];
                        ub[j] = true;
                        break;
                    }
                }
            }
            for j in 0..sm.len() {
                if !us[j] && self.okm(m * sm[j], pts) {
                    m *= sm[j];
                    us[j] = true;
                }
            }
            out.push(m);
        }
        for i in 0..sm.len() {
            if us[i] {
                continue;
            }
            us[i] = true;
            let mut m = sm[i];
            for j in i + 1..sm.len() {
                if !us[j] && self.okm(m * sm[j], pts) {
                    m *= sm[j];
                    us[j] = true;
                }
            }
            out.push(m);
        }
        out
    }
    fn psum(&self, l: &[u64]) -> Vec<u32> {
        let mut a = vec![0u32; self.p.len()];
        for &x in l {
            let e = self.ev(x);
            for i in 0..self.p.len() {
                a[i] += nib(e, i) as u32;
            }
        }
        a
    }
    fn pend_opts(&mut self, base: &St, rest: &[u64], extra: &[u64], all: bool) -> Vec<(i32, St)> {
        let mut r = vec![];
        let mut t = base.clone();
        t.pend = rest.iter().chain(extra.iter()).copied().collect();
        if t.pend.len() > 48 {
            self.over48 += 1;
        }
        self.norm(&mut t);
        let v = self.val(&t);
        r.push((v, t.clone()));
        if all || v > self.t {
            let mut loose = vec![];
            let mut keep = vec![];
            for &x in rest {
                if self.is_prime_piece(x) { loose.push(x) } else { keep.push(x) }
            }
            loose.extend_from_slice(extra);
            let out = self.regroup(&loose, &base.pts);
            let mut u = base.clone();
            u.pend = keep;
            u.pend.extend(out);
            for &x in &u.pend {
                assert!(x >= 2 && x <= self.m, "regrouped modulus out of range");
            }
            assert!(self.psum(&t.pend) == self.psum(&u.pend), "regroup changed the prime multiset");
            self.norm(&mut u);
            if u.pend != t.pend {
                let w = self.val(&u);
                r.push((w, u));
            }
        }
        r
    }
    fn evalpend(&mut self, base: &St, rest: &[u64], extra: &[u64]) -> i32 {
        let o = self.pend_opts(base, rest, extra, false);
        o.iter().map(|x| x.0).min().unwrap()
    }
    fn val(&mut self, s: &St) -> i32 {
        let k = self.key(s);
        if let Some(&(v, _)) = self.memo.get(&k) {
            return v;
        }
        if self.onpath.contains(&k) {
            return FAIL;
        }
        self.nstates += 1;
        if self.nstates > self.cap {
            self.capped = true;
            return FAIL;
        }
        if self.depth >= 4096 {
            return FAIL;
        }
        self.onpath.insert(k.clone());
        self.depth += 1;
        let v = self.val0(s);
        self.depth -= 1;
        self.onpath.remove(&k);
        if !self.capped {
            self.done += 1;
            self.memo.insert(k, (v, self.done));
        }
        v
    }
    fn info(&self, s: &St) -> Option<(i32, u64)> {
        self.memo.get(&self.key(s)).copied()
    }
    fn pieces(&self, e: Ty) -> Vec<u64> {
        let mut r = vec![];
        for i in 0..self.p.len() {
            for _ in 0..nib(e, i) {
                r.push(self.p[i]);
            }
        }
        r
    }
    fn case2_possible(&self, s: &St, de: Ty, d: u64) -> bool {
        let mut tot = 0u64;
        let mut i = 0;
        while i < s.pts.len() {
            let mut n = 1;
            while i + n < s.pts.len() && s.pts[i + n] == s.pts[i] {
                n += 1;
            }
            tot += (n as u64).min(self.kappa_lcm(s.pts[i], de));
            i += n;
        }
        tot >= self.m / d
    }
    fn val0(&mut self, s: &St) -> i32 {
        let used = s.pts.len() as i32;
        if used > self.t {
            return FAIL;
        }
        if s.pend.is_empty() {
            return used;
        }
        let d = s.pend[0];
        assert!(d >= 2 && d <= self.m);
        let de = self.ev(d);
        let rest: Vec<u64> = s.pend[1..].to_vec();
        if s.pts.len() >= 24 {
            return FAIL;
        }
        let mut c1 = St { pts: s.pts.clone(), pend: rest.clone() };
        c1.pts.push(de);
        self.norm(&mut c1);
        let mut worst = self.val(&c1);
        if worst > self.t {
            return FAIL;
        }
        if !self.case2_possible(s, de, d) {
            return worst;
        }
        let pp = self.pieces(de);
        let splitv = if pp.len() > 1 { self.evalpend(s, &rest, &pp) } else { FAIL };
        // Entry 289 (named types): in case 2 the met points come from a set S of types with
        // sum_{D in S} min(n_D, kappa(lcm(D, d))) >= floor(M/d); the strategy picks the best type in S.
        // So the adversary's value is the largest t such that the types with opt >= t can supply floor(M/d) points.
        let mut opts: Vec<(i32, u64)> = vec![];
        let mut i = 0;
        while i < s.pts.len() {
            let mut n = 1;
            while i + n < s.pts.len() && s.pts[i + n] == s.pts[i] {
                n += 1;
            }
            let dd = s.pts[i];
            let c = (n as u64).min(self.kappa_lcm(dd, de));
            let opt = if self.divides(de, dd) {
                splitv
            } else if self.coprime(de, dd) {
                let mut t = St { pts: s.pts.clone(), pend: rest.clone() };
                t.pts[i] = dd + de;
                self.norm(&mut t);
                self.val(&t).min(splitv)
            } else {
                let mut t = St { pts: s.pts.clone(), pend: vec![] };
                let mut g = vec![];
                for j in 0..self.p.len() {
                    for _ in 0..nib(de, j).min(nib(dd, j)) {
                        g.push(self.p[j]);
                    }
                }
                t.pts[i] = self.lcm(de, dd);
                self.norm(&mut t);
                self.evalpend(&t, &rest, &g).min(splitv)
            };
            opts.push((if opt > self.t { FAIL } else { opt }, c));
            i += n;
        }
        opts.sort_by(|a, b| b.0.cmp(&a.0));
        let need = self.m / d;
        let mut acc = 0u64;
        let mut adv = 0i32;
        for (o, c) in &opts {
            acc += *c;
            if acc >= need {
                adv = *o;
                break;
            }
        }
        if adv > worst {
            worst = adv;
        }
        if worst > self.t { FAIL } else { worst }
    }
}

// ---------- input ----------
fn parse(line: &str, nreq: usize) -> Result<Vec<u64>, String> {
    let toks: Vec<&str> = line.split_whitespace().collect();
    if toks.is_empty() {
        return Err("empty".into());
    }
    let (lm, nums) = if toks[0] == "L" {
        if toks.len() < 2 {
            return Err("L without M".into());
        }
        (Some(toks[1]), &toks[2..])
    } else {
        (None, &toks[..])
    };
    let mut a = vec![];
    for t in nums {
        if !t.bytes().all(|c| c.is_ascii_digit()) || t.len() > 7 {
            return Err(format!("bad token {t}"));
        }
        let v: u64 = t.parse().map_err(|_| "bad int")?;
        if v < 2 || v > 32_767 {
            return Err("out of range".into());
        }
        a.push(v);
    }
    if (nreq > 0 && a.len() != nreq) || a.is_empty() {
        return Err(format!("{} numbers, need {}", a.len(), nreq));
    }
    let mut b = a.clone();
    b.sort();
    b.dedup();
    if b.len() != a.len() {
        return Err("repeated element".into());
    }
    let m = *a.iter().max().unwrap();
    if let Some(l) = lm {
        if l.parse::<u64>().ok() != Some(m) {
            return Err("max != M".into());
        }
    }
    Ok(a)
}

fn primes_of(a: &[u64]) -> Vec<u64> {
    // discovery order as in the author's code (input order, trial division ascending)
    let mut p: Vec<u64> = vec![];
    for &x in a {
        let mut v = x;
        let mut q = 2;
        while q * q <= v {
            while v % q == 0 {
                if !p.contains(&q) {
                    p.push(q);
                }
                v /= q;
            }
            q += 1;
        }
        if v > 1 && !p.contains(&v) {
            p.push(v);
        }
    }
    p
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn vl(mut x: u128, l: u64) -> u32 {
    let mut c = 0;
    while x % (l as u128) == 0 {
        x /= l as u128;
        c += 1;
    }
    c
}
fn gcd(a: u128, b: u128) -> u128 {
    if b == 0 { a } else { gcd(b, a % b) }
}

// Replay the strategy in a real window [s, s+M-1]. Returns Ok(|B|) or Err(description).
fn play(g: &mut G, a: &[u64], s: u128, rng: &mut Rng, stats: &mut [u64; 4]) -> Result<usize, String> {
    let m = g.m as u128;
    let np = g.p.len();
    let need: Vec<u32> = (0..np).map(|i| a.iter().map(|&x| vl(x as u128, g.p[i])).sum()).collect();
    let mut x: Vec<(u128, Ty)> = vec![];
    let mut st = St { pts: vec![], pend: a.to_vec() };
    g.norm(&mut st);
    let mut claim = g.val(&st);
    if claim > g.t {
        return Err("start not OK".into());
    }
    let mut cidx = match g.info(&st) { Some(x) => x.1, None => return Err("start not memoized".into()) };
    for _step in 0..100000 {
        // invariants: D_x | x, distinct points in window, Cov, abstract state matches
        let mut cov = vec![0u32; np];
        for (xv, d) in &x {
            if *xv < s || *xv >= s + m {
                return Err("point outside window".into());
            }
            for i in 0..np {
                if vl(*xv, g.p[i]) < nib(*d, i) as u32 {
                    return Err("D_x does not divide x".into());
                }
                cov[i] += nib(*d, i) as u32;
            }
        }
        for &q in &st.pend {
            if q < 2 || q > g.m {
                return Err("pending modulus out of range".into());
            }
            let e = g.ev(q);
            for i in 0..np {
                cov[i] += nib(e, i) as u32;
            }
        }
        for i in 0..np {
            if cov[i] < need[i] {
                return Err(format!("Cov fails at prime {}", g.p[i]));
            }
        }
        let mut types: Vec<Ty> = x.iter().map(|z| z.1).collect();
        types.sort();
        if types != st.pts {
            return Err("abstract state mismatch".into());
        }
        let (v, idx) = match g.info(&st) { Some(x) => x, None => return Err("state not memoized".into()) };
        if v > claim {
            return Err(format!("value rose {} -> {}", claim, v));
        }
        if idx > cidx {
            return Err("completion order not decreasing".into());
        }
        claim = v;
        cidx = idx;
        if st.pend.is_empty() {
            // final check on the real numbers
            for i in 0..np {
                let tot: u32 = x.iter().map(|z| vl(z.0, g.p[i])).sum();
                if tot < need[i] {
                    return Err("final product not divisible".into());
                }
            }
            let mut xs: Vec<u128> = x.iter().map(|z| z.0).collect();
            xs.sort();
            xs.dedup();
            if xs.len() != x.len() {
                return Err("repeated point".into());
            }
            if x.len() as i32 > claim {
                return Err("more points than claimed".into());
            }
            return Ok(x.len());
        }
        let d = st.pend[0];
        let de = g.ev(d);
        let rest: Vec<u64> = st.pend[1..].to_vec();
        let dd = d as u128;
        let first = ((s + dd - 1) / dd) * dd;
        let mut mults = vec![];
        let mut y = first;
        while y < s + m {
            mults.push(y);
            y += dd;
        }
        if (mults.len() as u64) < g.m / d {
            return Err("fewer than floor(M/d) multiples".into());
        }
        let free: Vec<u128> = mults.iter().copied().filter(|y| !x.iter().any(|z| z.0 == *y)).collect();
        if !free.is_empty() {
            stats[0] += 1;
            let yy = free[rng.below(free.len() as u64) as usize];
            x.push((yy, de));
            st.pts.push(de);
            st.pend = rest;
            g.norm(&mut st);
            continue;
        }
        // case 2 in a real window
        stats[1] += 1;
        if !g.case2_possible(&st, de, d) {
            return Err(format!("case 2 happened but abstraction excluded it (d={d})"));
        }
        let mut met: Vec<Ty> = x.iter().filter(|z| z.0 % dd == 0).map(|z| z.1).collect();
        met.sort();
        met.dedup();
        if met.is_empty() {
            return Err("no met point".into());
        }
        // all options for all met types; choose the best value
        let mut best: Option<(i32, St, Option<Ty>, Ty)> = None; // value, next abstract state, met type (None = split), new D
        let pp = g.pieces(de);
        if pp.len() > 1 {
            for (w, t) in g.pend_opts(&st, &rest, &pp, false) {
                let ok = g.info(&t).map_or(false, |x| x.1 < cidx);
                if ok && best.as_ref().map_or(true, |b| w < b.0) {
                    best = Some((w, t, None, 0));
                }
            }
        }
        for dty in &met {
            let dty = *dty;
            if g.divides(de, dty) {
                continue;
            }
            let idx = st.pts.iter().position(|&q| q == dty).unwrap();
            let newd: Ty = g.lcm(de, dty);
            let mut g_pieces = vec![];
            for j in 0..np {
                for _ in 0..nib(de, j).min(nib(dty, j)) {
                    g_pieces.push(g.p[j]);
                }
            }
            let mut t = st.clone();
            t.pts[idx] = newd;
            g.norm(&mut t);
            let opts = if g_pieces.is_empty() {
                let mut u = t.clone();
                u.pend = rest.clone();
                g.norm(&mut u);
                vec![(g.val(&u), u)]
            } else {
                let base = t.clone();
                g.pend_opts(&base, &rest, &g_pieces, false)
            };
            for (w, u) in opts {
                let ok = g.info(&u).map_or(false, |x| x.1 < cidx);
                if ok && best.as_ref().map_or(true, |b| w < b.0) {
                    best = Some((w, u, Some(dty), newd));
                }
            }
        }
        let (w, next, mt, newd) = match best {
            Some(b) => b,
            None => return Err("no option".into()),
        };
        if w > claim {
            return Err(format!("best option {} exceeds claim {}", w, claim));
        }
        match mt {
            None => stats[2] += 1,
            Some(ty) => {
                stats[3] += 1;
                let cands: Vec<usize> = (0..x.len()).filter(|&i| x[i].0 % dd == 0 && x[i].1 == ty).collect();
                let ci = cands[rng.below(cands.len() as u64) as usize];
                x[ci].1 = newd;
            }
        }
        st = next;
        let _ = gcd(1, 1);
    }
    Err("too many steps".into())
}

fn real_main() {
    let args: Vec<String> = std::env::args().collect();
    let _mode = args.get(1).cloned().unwrap_or("check".into()); // "check" or "play" (play iff K > 0)
    let t: i32 = args.get(2).map(|x| x.parse().unwrap()).unwrap_or(12);
    let cap: u64 = args.get(3).map(|x| x.parse().unwrap()).unwrap_or(16_000_000);
    let k: usize = args.get(4).map(|x| x.parse().unwrap()).unwrap_or(0);
    let seed: u64 = args.get(5).map(|x| x.parse().unwrap()).unwrap_or(12345);
    let nreq: usize = std::env::var("NREQ").ok().map(|x| x.parse().unwrap()).unwrap_or(9);
    let stdin = io::stdin();
    let mut out = io::BufWriter::new(io::stdout());
    let mut rng = Rng(seed | 1);
    for line in stdin.lock().lines() {
        let line = line.unwrap();
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let a = match parse(l, nreq) {
            Ok(a) => a,
            Err(e) => {
                writeln!(out, "ERR {e}: {l}").unwrap();
                continue;
            }
        };
        let m = *a.iter().max().unwrap();
        if primes_of(&a).len() > 16 {
            writeln!(out, "ERR more than 16 primes: {l}").unwrap();
            continue;
        }
        let mut g = G {
            m,
            t,
            p: primes_of(&a),
            rule: 2,
            ord: 0,
            memo: HashMap::default(),
            done: 0,
            onpath: HashSet::default(),
            depth: 0,
            nstates: 0,
            cap,
            capped: false,
            over48: 0,
            tab: vec![],
        };
        g.build_tab();
        let mut v = FAIL;
        let mut rule = 0;
        let mut st_total = 0;
        let mut anycap = false;
        let mut over = 0;
        let mut ordu = 0u8;
        'outer: for o in [0u8, 1u8, 4u8] {
        for r in [2u8, 1u8] {
            if v <= t {
                break 'outer;
            }
            g.ord = o;
            g.rule = r;
            g.memo.clear();
            g.onpath.clear();
            g.nstates = 0;
            g.capped = false;
            g.depth = 0;
            let mut s0 = St { pts: vec![], pend: a.clone() };
            g.norm(&mut s0);
            v = g.val(&s0);
            st_total += g.nstates;
            anycap |= g.capped;
            over += g.over48;
            rule = r;
            ordu = o;
        }
        }
        let mut extra = String::new();
        if over > 0 {
            extra.push_str(&format!(" OVER48={over}"));
        }
        if v <= t && k > 0 {
            let mut stats = [0u64; 4];
            let mut fails = 0;
            let mut maxb = 0;
            let mut firsterr = String::new();
            // candidate moduli for crafted windows: divisors > 1 of elements
            let mut divs: Vec<u64> = vec![];
            for &x in &a {
                for dv in 2..=x {
                    if x % dv == 0 {
                        divs.push(dv);
                    }
                }
            }
            for it in 0..k {
                let s: u128 = if it % 3 == 0 {
                    1 + rng.below(1_000_000_000_000_000) as u128
                } else {
                    let r = 2 + rng.below(3);
                    let mut l: u128 = 1;
                    for _ in 0..r {
                        let q = divs[rng.below(divs.len() as u64) as usize] as u128;
                        let nl = l / gcd(l, q) * q;
                        if nl < (1u128 << 80) {
                            l = nl;
                        }
                    }
                    let mult = 1 + rng.below(1_000_000) as u128;
                    let off = rng.below(m) as u128;
                    (l * mult).saturating_sub(off).max(1)
                };
                match play(&mut g, &a, s, &mut rng, &mut stats) {
                    Ok(b) => maxb = maxb.max(b),
                    Err(e) => {
                        fails += 1;
                        if firsterr.is_empty() {
                            firsterr = format!("{e} at s={s}");
                        }
                    }
                }
            }
            extra.push_str(&format!(
                " play={} fail={} maxB={} newpt={} case2={} split={} merge={}{}",
                k,
                fails,
                maxb,
                stats[0],
                stats[1],
                stats[2],
                stats[3],
                if fails > 0 { format!(" FIRSTERR[{firsterr}]") } else { String::new() }
            ));
        }
        let aset: Vec<String> = a.iter().map(|x| x.to_string()).collect();
        writeln!(
            out,
            "{} M={} val={} rule={} ord={} states={}{}{} set: {}",
            if v <= t { "OK" } else { "NO" },
            m,
            v,
            rule,
            ordu,
            st_total,
            if anycap { " CAPPED" } else { "" },
            extra,
            aset.join(" ")
        )
        .unwrap();
        out.flush().unwrap();
    }
}

fn main() {
    let h = std::thread::Builder::new().stack_size(4 << 30).spawn(real_main).unwrap();
    h.join().unwrap();
}
