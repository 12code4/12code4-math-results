"""Fast regression tests for src/pt_automaton.py (each case < 1 s)."""
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

import pt_automaton as pt  # noqa: E402

C_SQ = [4, 12, 36, 100, 284, 780, 2172, 5916]
C_CUB = [6, 30, 150, 726, 3534, 16926]
C_TRI = [6, 30, 138, 618, 2730, 11946]


def _bound(states, src, dst):
    _, lam, _ = pt.certify(src, dst, len(states))
    return lam


def test_square_counts_and_pt_table():
    states, src, dst, _ = pt.build('sq', 8)
    assert pt.count_walks(src, dst, len(states), 8, 4) == C_SQ
    lam = _bound(states, src, dst)
    assert Fraction(27444, 10000) < lam <= Fraction(27445, 10000)  # PT 2000: 2.7445


def test_cubic_two_implementations_agree():
    s1, a1, b1, _ = pt.build('cub', 6)
    s2, a2, b2 = pt.build_zd(3, 6)
    assert pt.count_walks(a1, b1, len(s1), 6, 6) == C_CUB
    assert pt.count_walks(a2, b2, len(s2), 6, 6) == C_CUB
    l1, l2 = _bound(s1, a1, b1), _bound(s2, a2, b2)
    assert abs(float(l1) - float(l2)) < 1e-9
    assert Fraction(48074, 10000) < l1 <= Fraction(48075, 10000)  # PT 2000: 4.8075


def test_triangular_counts():
    states, src, dst, _ = pt.build('tri', 6)
    assert pt.count_walks(src, dst, len(states), 6, 6) == C_TRI
