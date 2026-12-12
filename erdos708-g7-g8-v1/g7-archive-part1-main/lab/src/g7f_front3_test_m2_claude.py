"""Tests for the hardening of src/g7f_front3.py (lane L24a, machine 2; notes/l24_cheap125_m2_claude.md,
motivated by referee R36, notes/r36_entry172_m2_claude.md, Sections 2-4).  Build first, in src/:
  gcc -O2 -o g7f_window2 g7f_window2.c && gcc -O2 -o g7f_front2 g7f_front2.c
Run:  python3 src/g7f_front3_test_m2_claude.py   (about 1 min, 1 core)

1. load(): a K id repeated with the same content is accepted; with different content (in one file,
   in either order, and between a file and a seed) it is an error.  R36's control C14 (corrupted
   line + correct copy with the same id, which --check used to accept) now fails.
2. The decider's echo: parse_answer accepts the three answer kinds and rejects a wrong M, prime,
   exponent, a missing or extra pair, a missing result, an empty or unterminated answer.  Live:
   the real g7f_window2 passes; a fake decider that echoes a wrong demand makes Dec.ok raise
   EchoMismatch and drops (kills) its process.
3. Exit status: a chunk aborted at the --hard limit exits 3 and logs "# ABORTED"; a normal run 0.
4. Provenance: decider_sig changes with the binary's bytes and with the flags; QMemo uses only
   records under a matching "# DECIDER" header, ignores headerless records unless legacy=True,
   ignores other deciders' sections, and keeps the old behaviour for sig=None.  CLI: the run
   writes the header to the query log and the .log.txt; a second run takes the memo from it; a run
   with other flags ignores it; a headerless log is used only with --qmemo-legacy.
"""
import io, os, shutil, stat, subprocess, sys, tempfile, unittest

SRC = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SRC)
import g7f_front3 as f3

PY = sys.executable


def write(path, text):
    with open(path, 'w') as fh:
        fh.write(text)


def cli(*args):
    return subprocess.run([PY, os.path.join(SRC, 'g7f_front3.py')] + list(args), cwd=SRC,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


class TestLoad(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_same_content_ok(self):
        p = os.path.join(self.d, 'a')
        write(p + '.cert.txt', 'K 5 30 3 2 2 3 1\nK 5 30 3 2 2 3 1\nF 30 5 11 1 0 0 0 0 0 0 0 1\n')
        K, Fl = f3.load(p)
        self.assertEqual(K[5], (30, 3, {2: 2, 3: 1}))

    def test_conflict_in_file_either_order(self):
        for a, b in (('K 5 30 3 2 2 3 1', 'K 5 30 3 2 2'), ('K 5 30 3 2 2', 'K 5 30 3 2 2 3 1'),
                     ('K 5 30 3 2 2', 'K 5 31 3 2 2'), ('K 5 30 3 2 2', 'K 5 30 4 2 2')):
            p = os.path.join(self.d, 'b')
            write(p + '.cert.txt', a + '\n' + b + '\n')
            with self.assertRaises(ValueError):
                f3.load(p)

    def test_conflict_with_seed(self):
        p, s = os.path.join(self.d, 'c'), os.path.join(self.d, 's')
        write(p + '.cert.txt', 'K 5 30 3 2 2\n')
        write(s + '.cert.txt', 'K 5 30 3 2 3\n')
        with self.assertRaises(ValueError):
            f3.check(p, 30, 30, 23, seeds=[s])
        write(s + '.cert.txt', 'K 5 30 3 2 2\n')
        f3.check(p, 30, 30, 23, seeds=[s])          # same content: no error (M = 30 just uncovered)

    def test_r36_c14(self):
        """R36 C14: a K line corrupted to the empty core, then a correct copy with the same id.  Old
        load(): last copy wins, so --check accepted.  Now an error."""
        p = os.path.join(self.d, 'run')
        r = cli('run', '30', '30', p, '--PF', '23', '--sched', '11c,17c,23c,11,17,23', '--cap', '300000',
                '--win', 'g7f_window2', '--refl', '--hard', '600')
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(f3.check(p, 30, 30, 23))
        lines = open(p + '.cert.txt').read().splitlines()
        used = {int(L.split()[2]) for L in lines if L[0] in 'FG'} - {-1}
        ki = next(i for i, L in enumerate(lines) if L.startswith('K ') and int(L.split()[1]) in used)
        t = lines[ki].split()
        lines[ki] = ' '.join(t[:4])                # empty core, same id
        lines.append(' '.join(t))                  # the correct copy, appended
        write(p + '.cert.txt', '\n'.join(lines) + '\n')
        with self.assertRaises(ValueError):
            f3.check(p, 30, 30, 23)


class TestEcho(unittest.TestCase):
    Q = 'D 119 2 8 3 1 5 2\n'

    def test_accept(self):
        self.assertEqual(f3.parse_answer(self.Q, 'D 119 2 8 3 1 5 2 OK 123 t=0.1\n',
                                         'D 119 2 8 3 1 5 2 OK 123 t=0.1'.split())[:2], ('OK', 123))
        self.assertEqual(f3.parse_answer(self.Q, 'D 119 2 8 3 1 5 2 CAP 300001 t=0.1\n',
                                         'D 119 2 8 3 1 5 2 CAP 300001 t=0.1'.split())[:2], ('CAP', 300001))
        a = 'D 119 2 8 3 1 5 2 FAIL 77 5:25:1 2:16:3 3:3:0 t=0.0\n'
        self.assertEqual(f3.parse_answer(self.Q, a, a.split())[:2], ('FAIL', 77))

    def test_reject(self):
        bad = ['D 118 2 8 3 1 5 2 OK 5 t=0\n',        # wrong M
               'D 119 2 8 3 1 7 2 OK 5 t=0\n',        # wrong prime
               'D 119 2 8 3 2 5 2 OK 5 t=0\n',        # wrong exponent
               'D 119 2 8 3 1 OK 5 t=0\n',            # missing pair
               'D 119 2 8 3 1 5 2 7 1 OK 5 t=0\n',    # extra pair
               'D 119 2 8 3 1 5 2 t=0\n',             # no result
               'D 119 2 8 3 1 5 2 OK t=0\n',          # no node count
               'S 119 2 8 3 1 5 2 OK 5 t=0\n',        # not a demand answer
               'SKIP\n', '', '\n',                    # empty / EOF
               'D 119 2 8 3 1 5 2 OK 5']              # unterminated
        for a in bad:
            with self.assertRaises(f3.EchoMismatch, msg=a):
                f3.parse_answer(self.Q, a, a.split())

    def test_live_real_decider(self):
        dec = f3.Dec('g7f_window2', ['--refl'])
        try:
            self.assertEqual(dec.ok(30, {2: 3, 3: 1}, 3), dec.ok(30, {2: 3, 3: 1}, 3))
            r, nd = dec.ok(30, {2: 3, 3: 1, 5: 1}, 2, 1)
            self.assertIn(r, ('OK', 'CAP', 'FAIL'))
        finally:
            dec.close()

    def test_live_fake_decider(self):
        d = tempfile.mkdtemp()
        try:
            fake = os.path.join(d, 'fake_win')
            write(fake, '#!%s\nimport sys\nfor L in sys.stdin:\n    t = L.split()\n    t[1] = str(int(t[1]) + 1)\n'
                        '    print(" ".join(t) + " OK 1 t=0", flush=True)\n' % PY)
            os.chmod(fake, os.stat(fake).st_mode | stat.S_IEXEC)
            dec = f3.Dec(fake)
            with self.assertRaises(f3.EchoMismatch):
                dec.ok(30, {2: 3, 3: 1}, 3)
            self.assertEqual(dec.w, {})               # the process was dropped
            fake2 = os.path.join(d, 'dead_win')
            write(fake2, '#!/bin/sh\nexit 0\n')
            os.chmod(fake2, os.stat(fake2).st_mode | stat.S_IEXEC)
            dec2 = f3.Dec(fake2)
            with self.assertRaises((f3.EchoMismatch, BrokenPipeError)):
                dec2.ok(30, {2: 3}, 3)
        finally:
            shutil.rmtree(d)


class TestExitAndProvenance(unittest.TestCase):
    SCHED = '11c,17c,23c,11,17,23'

    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def run_cli(self, prefix, qlog, *extra, M=('30', '34')):
        return cli('run', M[0], M[1], prefix, '--PF', '23', '--sched', self.SCHED, '--cap', '200',
                   '--win', 'g7f_window2', '--qlog', qlog, '--hard', '600', *extra)

    def header(self, prefix):
        return [L for L in open(prefix + '.log.txt') if L.startswith('# g7f_front3')][-1]

    def test_abort_exit_3(self):
        p = os.path.join(self.d, 'ab')
        r = cli('run', '30', '34', p, '--PF', '23', '--sched', self.SCHED, '--win', 'g7f_window2', '--hard', '0')
        self.assertEqual(r.returncode, 3, r.stderr)
        self.assertIn('# ABORTED M 30', open(p + '.log.txt').read())
        r = cli('run', '30', '34', p, '--PF', '23', '--sched', self.SCHED, '--win', 'g7f_window2', '--hard', '600')
        self.assertEqual(r.returncode, 0, r.stderr)

    def test_sig(self):
        s1 = f3.decider_sig('g7f_window2', ['--refl'])
        self.assertEqual(s1, f3.decider_sig('g7f_window2', ['--refl']))
        self.assertNotEqual(s1, f3.decider_sig('g7f_window2'))
        cp = os.path.join(self.d, 'w2copy')
        shutil.copy(os.path.join(SRC, 'g7f_window2'), cp)
        self.assertEqual(f3.decider_sig(cp, ['--refl']).split()[0], s1.split()[0])
        with open(cp, 'ab') as fh:
            fh.write(b'\0')
        self.assertNotEqual(f3.decider_sig(cp, ['--refl']).split()[0], s1.split()[0])

    def test_qmemo_sections(self):
        S, S2 = 'sha256=aa binary=w flags=--refl', 'sha256=bb binary=w flags=--refl'
        rec = '40 11ac 3 CAP 301 0.1 2 5 3 2\n40 11ac 2 FAIL 9 0.0 2 6\n'
        fn = os.path.join(self.d, 'q.txt')
        write(fn, '# RESULT: an old header\n' + rec)                          # legacy only
        m = f3.QMemo([fn], sig=S)
        self.assertEqual((m.n, m.n_legacy_ignored, m.n_other_ignored), (0, 2, 0))
        self.assertEqual(dict(m.capped), {})
        m = f3.QMemo([fn], sig=S, legacy=True)
        self.assertEqual(m.n, 2)
        self.assertEqual(m.capped[40][(((2, 5), (3, 2)), 3)], 300)
        m = f3.QMemo([fn])                                                     # library default: as before
        self.assertEqual(m.n, 2)
        write(fn, rec + f3.DEC_TAG + S + '\n' + rec.replace('40 ', '41 ') + f3.DEC_TAG + S2 + '\n'
              + rec.replace('40 ', '42 '))
        m = f3.QMemo([fn], sig=S)
        self.assertEqual((m.n, m.n_legacy_ignored, m.n_other_ignored), (2, 2, 2))
        self.assertEqual(set(m.capped), {41})
        self.assertEqual(set(m.fails), {41})
        m = f3.QMemo([fn], sig=S2, legacy=True)
        self.assertEqual(set(m.capped), {40, 42})
        write(fn, f3.DEC_TAG + S)                                              # unterminated header line
        self.assertEqual(f3.QMemo([fn], sig=S).n, 0)

    def test_cli_round_trip(self):
        p1, q1 = os.path.join(self.d, 'r1'), os.path.join(self.d, 'r1.q.txt')
        r = self.run_cli(p1, q1)
        self.assertEqual(r.returncode, 0, r.stderr)
        sig = f3.decider_sig('g7f_window2')
        ql = open(q1).read().splitlines()
        self.assertEqual(ql[0], f3.DEC_TAG + sig)
        n_cf = sum(1 for L in ql if L[:1].isdigit() and L.split()[3] in ('CAP', 'FAIL'))
        self.assertGreater(n_cf, 0)
        self.assertIn('decider=[%s]' % sig, self.header(p1))
        # second run, fresh cache, memo = run 1's log: used
        p2, q2 = os.path.join(self.d, 'r2'), os.path.join(self.d, 'r2.q.txt')
        r = self.run_cli(p2, q2, '--qmemo', q1)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn('memo_lines=%d memo_ignored_legacy=0 memo_ignored_other=0' % n_cf, self.header(p2))
        self.assertTrue(f3.check(p2, 30, 34, 23))
        # other flags (--refl): run 1's records are another decider's
        p3, q3 = os.path.join(self.d, 'r3'), os.path.join(self.d, 'r3.q.txt')
        r = self.run_cli(p3, q3, '--qmemo', q1, '--refl')
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn('memo_lines=0 memo_ignored_legacy=0 memo_ignored_other=%d' % n_cf, self.header(p3))
        # headerless (legacy) copy: ignored by default, used with --qmemo-legacy
        leg = os.path.join(self.d, 'legacy.q.txt')
        write(leg, ''.join(L + '\n' for L in ql if not L.startswith('#')))
        p4, q4 = os.path.join(self.d, 'r4'), os.path.join(self.d, 'r4.q.txt')
        r = self.run_cli(p4, q4, '--qmemo', leg)
        self.assertIn('memo_lines=0 memo_ignored_legacy=%d' % n_cf, self.header(p4))
        p5, q5 = os.path.join(self.d, 'r5'), os.path.join(self.d, 'r5.q.txt')
        r = self.run_cli(p5, q5, '--qmemo', leg, '--qmemo-legacy')
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn('memo_lines=%d memo_ignored_legacy=0' % n_cf, self.header(p5))
        self.assertTrue(f3.check(p5, 30, 34, 23))
        # restart on the same log: the run's own section is read back (same decider)
        r = self.run_cli(p1, q1, M=('30', '36'))
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(sum(1 for L in open(q1) if L.startswith(f3.DEC_TAG)), 2)
        self.assertIn('memo_lines=%d memo_ignored_legacy=0 memo_ignored_other=0' % n_cf, self.header(p1))


if __name__ == '__main__':
    unittest.main(verbosity=2)
