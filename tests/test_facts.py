# -*- coding: utf-8 -*-
__version__ = '0.67.0' # Time-stamp: <2026-12-18T23:11:59Z>
"""Tests of the fact packs (sympy_matrix_tools.facts) and by_simp."""

import pytest
from sympy import symbols, Symbol, Function
from sympy_matrix_tools.fol import Theorem, Proof, by_auto, by_steps, \
    by_simp, by_simp_only
from sympy_matrix_tools.facts import Pack, check_numerically
from sympy_matrix_tools.facts import reals
from sympy_matrix_tools.facts import sums, by_formula

x, y, z = symbols("x y z", real=True)
W = {"x": x, "y": y, "z": z}


@pytest.mark.parametrize("th", list(reals) + list(sums),
                         ids=lambda th: th.name)
def test_entries_numerically (th):
    bad, good = check_numerically(th)
    assert not bad and good >= 10


def test_wrong_entries_are_found ():
    for s in ["∀a b. [a <= b] → [exp(b) <= exp(a)]",
              "∀x y. log(x*y) = log(x) + log(y)",
              "∀f n. (∀i. [1 <= i] ∧ [i <= n] → [f(i) >= 0]) → "
              "[Sum(f(i), (i, 1, n)) >= 0]"]:
        bad, good = check_numerically(Theorem("w", s, axiom=True))
        assert bad


def test_tags_are_checked ():
    p = Pack("test")
    with pytest.raises(ValueError, match="larger"):
        p.axiom("bad", "∀x. x = x*1 + 0*exp(x) + log(exp(x)) - x", "none",
                tags=("simp",))
    with pytest.raises(ValueError, match="invent"):
        p.axiom("bad2", "∀a b c. [a <= b] ∧ [b <= c] → [a <= c]", "none",
                tags=("auto",))
    with pytest.raises(ValueError, match="cite"):
        p.axiom("bad3", "∀x. [exp(x) > 0]", "")
    assert len(p) == 0


def test_find_and_cite ():
    assert [th.name for th in reals.find("log(_) <= log(_)")] == \
        ["log_le_log"]
    t = Theorem("t", "[x > 0] → [x*exp(x) > 0]",
                by_auto(*reals.auto), symbols=W)
    t.verify()
    assert "cited: " in t.explain()


def test_simp_default_and_conditions ():
    t = Theorem("t", "[x > 0] → Abs(x) + log(exp(x)) = 2*x", by_simp(),
                symbols=W)
    t.verify()
    e = t.explain()
    assert "abs_of_nonneg" in e and "sq_abs" not in e
    # The condition x > 0 of log_mul is not proved without premises.
    t = Theorem("t", "log(x*y) = log(x) + log(y)", by_simp(reals.log_mul),
                symbols=W)
    with pytest.raises(ValueError, match="needs x > 0"):
        t.verify()
    t = Theorem("t", "[x > 0] ∧ [y > 0] → log(x*y) = log(x) + log(y)",
                by_simp(reals.log_mul), symbols=W)
    t.verify()


def test_simp_premises ():
    t = Theorem("t", "x = 2*y ∧ y = 3*z → x = 6*z", by_simp_only("*"),
                symbols=W)
    t.verify()
    t = Theorem("t", "x = 2*y ∧ y = 3*z → x = 6*z",
                by_simp_only("h1", "h2"), symbols=W)
    t.verify()
    # Unnamed premises are not rewrite rules.
    t = Theorem("t", "x = y**2 ∧ y = 3*z → x = 9*z**2", by_simp_only("h1"),
                symbols=W)
    with pytest.raises(ValueError):
        t.verify()
    t = Theorem("t", "[x > 0] ∧ log(x*y) = 0 ∧ [y > 0] → "
                "log(x) + log(y) = 0", by_simp(reals.log_mul, asm="h2"),
                symbols=W)
    t.verify()


def test_simp_loop_stops ():
    comm = Theorem("comm", "∀a b. f(a, b) = f(b, a)", axiom=True)
    t = Theorem("t", "f(x, y) = f(y, x) ∧ [x > 0] → [x > 0]",
                by_steps(by_simp_only(comm)), symbols=W)
    with pytest.raises(ValueError):
        t.verify()


def test_sums ():
    n = Symbol("n", integer=True)
    a, b = Function("a"), Function("b")
    S = {"n": n, "a": a, "b": b}
    t = Theorem("t", "Sum(2*a(i) + b(i), (i, 1, n)) = "
                "2*Sum(a(k), (k, 1, n)) + Sum(b(j), (j, 1, n))",
                by_simp(sums.sum_add), symbols=S)
    t.verify()
    assert "mul_sum" in t.explain()
    t = Theorem("t", "Sum(i**3, (i, 1, n)) = (n*(n + 1)/2)**2",
                by_formula(), symbols=S)
    t.verify()
    t = Theorem("t", "Sum(i**3, (i, 1, n)) = n**2*(n + 1)**2/2",
                by_formula(), symbols=S)
    with pytest.raises(ValueError, match="not a closed form"):
        t.verify()


def test_simp_in_proof ():
    P = Proof("p", "[x > 1] ∧ y = log(x) → [y > 0]", symbols=W)
    P.have("h3", "[log(x) > 0]", by_auto(reals.log_pos))
    th = P.show(by_simp_only("h2"))
    assert "log_pos" in th.explain()


def test_sum_const_backwards_and_contains ():
    # religious_studies 2026-12-19: n of sum_const is an integer, so
    # n*exp(M/t) is not Sum(n, (i, 1, exp(M/t))).
    from sympy_matrix_tools.fol import by_rewrite, by_enum
    n = Symbol("n", integer=True)
    t = Symbol("t", positive=True)
    M = Symbol("M", real=True)
    assert Theorem("c", "n*exp(M/t) = Sum(exp(M/t), (i, 1, n))",
                   by_rewrite(sums.sum_const, reverse=True),
                   symbols={"n": n, "M": M, "t": t}).verify()
    # Contains(x, S) written in the text is SymPy's Contains (x ∈ S).
    assert Theorem("e", "∀x. Contains(x, FiniteSet(1, -1)) → x**2 = 1",
                   by_enum()).verify()
