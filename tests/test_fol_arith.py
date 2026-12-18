# -*- coding: utf-8 -*-
__version__ = '0.64.0' # Time-stamp: <2026-12-18T04:22:23Z>

import pytest
from sympy import symbols, Symbol
from sympy_matrix_tools.fol import Theorem, Proof, ProofError, by_steps, \
    by_auto, by_linarith, by_positivity, by_linear_combination, \
    by_polyrith, by_field_simp, by_gcongr, by_omega
from sympy_matrix_tools.linarith import relation_hyps, omega_refute, \
    check_derivation

x, y, a, b, c, t = symbols("x y a b c t")
n = Symbol("n", integer=True)
k = Symbol("k", integer=True, nonnegative=True)
S = dict(x=x, y=y, a=a, b=b, c=c, t=t, n=n, k=k)


def T (name, s, tac):
    return Theorem(name, s, tac, symbols=S)


def test_positivity ():
    th = T("p1", "[x**2 + exp(t) > 0]", by_positivity())
    assert th.verify()
    assert "even power" in th.explain() and "exp" in th.explain()
    assert T("p2", "[a > 0] ∧ [b >= 1] → [a*b**2 + (x - y)**2 > 0]",
             by_positivity()).verify()
    assert T("p3", "[a > 0] → a ≠ 0", by_positivity()).verify()
    assert T("p4", "[a > 1] → [0 < a**3]", by_positivity()).verify()
    assert T("p5", "[a > 0] → [Abs(x) + a > 0]", by_positivity()).verify()
    with pytest.raises(ProofError, match="does not show its sign"):
        T("bad", "[x*y > 0]", by_positivity()).verify()
    with pytest.raises(ProofError):
        T("bad2", "[a > 0] → [-a > 0]", by_positivity()).verify()


def test_linear_combination ():
    th = T("l1", "a = b → a*c = b*c", by_linear_combination("c*h1"))
    assert th.verify()
    assert "c*h1" in th.explain()
    assert T("l2", "x + y = 3 ∧ x - y = 1 → x = 2",
             by_linear_combination("(h1 + h2)/2")).verify()
    assert T("ring", "(a + b)**2 = a**2 + 2*a*b + b**2",
             by_linear_combination()).verify()
    with pytest.raises(ProofError, match="is not 0"):
        T("bad", "a = b → a*c = b", by_linear_combination("c*h1")).verify()
    # A combination that is not 0 when the equations hold is refused.
    with pytest.raises(ProofError):
        T("bad2", "a = b → a + 1 = b + 2",
          by_linear_combination("h1 - 1")).verify()
    # A fact without variables, by its name.
    e = Theorem("e", "x = 2*y", axiom=True, symbols=S)
    assert T("l3", "[y > 0] → 2*x = 4*y",
             by_linear_combination("2*e", e)).verify()


def test_polyrith ():
    th = T("r1", "a = b**2 ∧ b = c + 1 → a = c**2 + 2*c + 1", by_polyrith())
    assert th.verify()
    assert "by_linear_combination(" in th.explain()
    pf = Proof("pf", "∀a b c. a = b + 1 ∧ c = 2*a → c = 2*b + 2")
    pf.have("d", "c = 2*b + 2", by_polyrith(), using=["h1", "h2"])
    assert pf.show(by_auto(), using=["d"]).verified
    with pytest.raises(ProofError, match="no combination"):
        T("bad", "a = b → a = c", by_polyrith()).verify()


def test_field_simp ():
    th = T("f1", "¬(b = 0) ∧ a = b*c → a/b = c",
           by_steps(by_field_simp(), by_auto()))
    assert th.verify()
    assert "b ≠ 0 by positivity" in th.explain()
    # Without b ≠ 0, the condition remains.
    with pytest.raises(ProofError, match="b = 0 ∧ a = b\\*c ⊢ ⊥"):
        T("f2", "a = b*c → a/b = c", by_field_simp()).verify()
    assert T("f3", "[b > 0] ∧ [a < b*c] → [a/b < c]",
             by_steps(by_field_simp(), by_linarith())).verify()
    # An inequality needs a positive denominator.
    with pytest.raises(ProofError, match="sign of the denominator"):
        T("f4", "[a < b*c] → [a/b < c]", by_field_simp()).verify()


def test_gcongr ():
    th = T("g1", "[a <= b] → [exp(a) + c <= exp(b) + c]", by_gcongr())
    assert th.verify()
    assert "monotonicity (+, exp)" in th.explain()
    assert T("g2", "[a < b] ∧ [c > 0] → [c*a < c*b]", by_gcongr()).verify()
    assert T("g3", "[a <= b] → [-2*b <= -2*a]", by_gcongr()).verify()
    assert T("g4", "[0 <= x] ∧ [x <= y] → [x**2 + 1 <= y**2 + 1]",
             by_gcongr()).verify()
    # The sign condition remains when positivity cannot prove it.
    with pytest.raises(ProofError, match="⊢ x >= 0"):
        T("g5", "[x <= y] → [x**2 <= y**2]", by_gcongr()).verify()
    with pytest.raises(ProofError, match="no common form"):
        T("g6", "[a <= b] → [a <= exp(b)]", by_gcongr()).verify()


def test_omega ():
    th = T("o1", "[n > 0] → [n >= 1]", by_omega())
    assert th.verify()
    assert "integer rounding" in th.explain()
    assert T("o2", "[3*n >= 1] → [n >= 1]", by_omega()).verify()
    assert T("o3", "[k < 1] → k = 0", by_omega()).verify()
    with pytest.raises(ProofError):
        T("o4", "[n > 0] → [n >= 1]", by_linarith()).verify()
    with pytest.raises(ProofError):
        T("bad", "[x > 0] → [x >= 1]", by_omega()).verify()
    # The derivation is checked again: a wrong one is refused.
    from sympy import Gt, Lt
    hs = relation_hyps(Gt(n, 0)) + relation_hyps(Lt(n, 1))
    d = omega_refute(hs)
    assert check_derivation(hs, d) is not None
    assert check_derivation(hs, d[:-1]) is None
    assert check_derivation(relation_hyps(Gt(x, 0))
                            + relation_hyps(Lt(x, 1)), d) is None
