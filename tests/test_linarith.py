# -*- coding: utf-8 -*-
__version__ = '0.67.0' # Time-stamp: <2026-12-18T23:11:59Z>

import pytest
from fractions import Fraction
from sympy import symbols, Symbol, exp, Lt, Le, Gt, Eq
from sympy_matrix_tools.fol import Theorem, Proof, by_linarith, \
    by_steps, by_auto, ProofError, by_rule
from sympy_matrix_tools.linarith import relation_hyps, \
    farkas_certificate, check_certificate, linarith_refute, Hyp

w1, w2, a, b, x, y = symbols("w1 w2 a b x y")
S = {"w1": w1, "w2": w2, "a": a, "b": b, "x": x, "y": y}


def test_certificate ():
    hs = relation_hyps(Gt(x, 2)) + relation_hyps(Lt(x, 1))
    cert = farkas_certificate(hs)
    assert cert == [Fraction(1), Fraction(1)]
    assert check_certificate(hs, cert) == -1
    # A wrong certificate is not accepted: the check is what is
    # trusted.
    assert check_certificate(hs, [Fraction(1), Fraction(2)]) is None
    assert check_certificate(hs, [Fraction(-1), Fraction(1)]) is None
    assert linarith_refute(relation_hyps(Gt(x, 2))) is None


def test_linarith ():
    t = Theorem("addpos", "[w1 > 0] ∧ [w2 > 0] → [w1 + w2 > 0]",
                by_linarith(), symbols=S)
    assert t.verify()
    # middle_never_weighted_best of religious_studies.
    t = Theorem("mid", "[w1 + w2 > 0] → [w1 > 9*w1/20 + 9*w2/20] ∨ "
                "[w2 > 9*w1/20 + 9*w2/20]", by_linarith(), symbols=S)
    assert t.verify()
    assert "Farkas certificate" in t.explain()
    assert "[negated conclusion]" in t.explain()
    assert Theorem("eq", "x + y = 3 ∧ x - y = 1 → x = 2", by_linarith(),
                   symbols=S).verify()
    assert Theorem("bot", "[x < 1] ∧ [x > 2] → ⊥", by_linarith(),
                   symbols=S).verify()
    assert Theorem("mid2", "∀x y. [x < y] → [x < (x + y)/2]",
                   by_linarith()).verify()
    with pytest.raises(ProofError, match="no linear combination"):
        Theorem("bad", "[x < 1] → [x < 0]", by_linarith(),
                symbols=S).verify()


def test_linarith_atoms ():
    # Nonlinear terms are atoms; assumptions of SymPy are used.
    p = Symbol("p", positive=True)
    t = Symbol("t", real=True)
    assert Theorem("atoms", "[x*y >= 1] → [2*x*y + exp(t) > 2]",
                   by_linarith(), symbols=dict(S, t=t)).verify()
    # exp(a) of a complex a is not positive.
    with pytest.raises(ProofError):
        Theorem("atoms", "[x*y >= 1] → [2*x*y + exp(a) > 2]",
                by_linarith(), symbols=S).verify()
    assert Theorem("pos", "[x + p > x]", by_linarith(),
                   symbols={"x": x, "p": p}).verify()


def test_nlinarith ():
    assert Theorem("amgm", "[a*b <= (a**2 + b**2)/2]",
                   by_linarith(hints=["a - b"]), symbols=S).verify()
    assert Theorem("mul_pos", "[a > 0] ∧ [b > 0] → [a*b > 0]",
                   by_linarith(products=True), symbols=S).verify()
    with pytest.raises(ProofError):
        Theorem("mul_pos", "[a > 0] ∧ [b > 0] → [a*b > 0]",
                by_linarith(), symbols=S).verify()
    # A division in a premise (div_lt_one.mp of Lean): the product of
    # x < u and (u - y)/(u - x) < 1 is cancelled to y - x.
    t = Theorem("chebyshev_reaches_1d",
                "∀u x y. [x < u] ∧ [(u - y)/(u - x) < 1] → [x < y]",
                by_linarith(products=True))
    assert t.verify()


def test_linarith_facts_and_proof ():
    h = Theorem("h", "[w1 >= 1]", axiom=True, symbols=S)
    t = Theorem("t", "[w2 >= w1] → [w2 > 0]", by_linarith(h), symbols=S)
    assert t.verify()
    assert "axioms: h" in t.explain()
    le = Theorem("le", "∀a. [a >= 1]", axiom=True)
    with pytest.raises(ValueError, match="over=\\[\\]"):
        Theorem("t2", "[w2 > 0]", by_linarith(le.instance(a=w2)),
                symbols=S).verify()
    assert Theorem("t2", "[w2 > 0]",
                   by_linarith(le.instance(a=w2, over=[])),
                   symbols=S).verify()
    with pytest.raises(ValueError, match="made of relations"):
        Theorem("t3", "[w2 > 0]",
                by_linarith(Theorem("pq", "P → [w2 > 0]", axiom=True)),
                symbols=S).verify()
    pf = Proof("pf", "∀x y. [x < y] ∧ [y < 1] → [x + y < 2]")
    pf.have("a", "[x < 1]", by_linarith(), using=["h1", "h2"])
    t = pf.show(by_linarith(), using=["a", "h2"])
    assert t.verified
    # With other steps and an index.
    t = Theorem("idx", "([x > 0] → [x + 1 > 0]) ∧ ([y > 0] → [2*y > 0])",
                by_steps(by_linarith(index=0), by_linarith()))
    assert t.verify()


def test_linarith_conditional_fact ():
    t = Symbol("t", real=True)
    u = Symbol("u", real=True)
    exp_le = Theorem("exp_le", "∀a b. [a <= b] → [exp(a) <= exp(b)]",
                     axiom=True)
    th = Theorem("e", "[t <= u - 1] → [exp(t) <= exp(u) + 1]",
                 by_linarith(exp_le.instance(a=t, b=u, over=[])),
                 symbols={"t": t, "u": u})
    assert th.verify()
    assert "the premise" in th.explain()
    # Its premise cannot be proved: not used.
    with pytest.raises(ProofError):
        Theorem("e2", "[t <= u + 1] → [exp(t) <= exp(u) + 1]",
                by_linarith(exp_le.instance(a=t, b=u, over=[])),
                symbols={"t": t, "u": u}).verify()


def test_linarith_sums_equal_up_to_names ():
    # religious_studies 2026-12-19 (A): sums whose indices differ only
    # in names are one atom.
    import sympy as sp
    from sympy_matrix_tools.fol import Theorem, by_linarith, by_have, \
        by_steps
    f = sp.Function('f', real=True); g = sp.Function('g', real=True)
    n, i, j = sp.symbols('n i j', integer=True)
    a = sp.Symbol('a', real=True)
    W = {'f': f, 'g': g, 'n': n, 'i': i, 'j': j, 'a': a}
    assert Theorem('A1', '[Sum(f(i), (i, 1, n)) <= Sum(g(i), (i, 1, n))] ∧ '
                   '[Sum(g(j), (j, 1, n)) < Sum(f(j), (j, 1, n))] → ⊥',
                   by_linarith(), symbols=W).verify()
    assert Theorem('A3', '[Sum(f(i), (i, 1, n)) <= a] → '
                   '[Sum(f(i), (i, 1, n)) <= a + 1]',
                   by_steps(by_have('[Sum(f(k), (k, 1, n)) <= a]',
                                    by_linarith()), by_linarith()),
                   symbols=W).verify()


def test_linarith_products_use_signs_of_symbols ():
    # religious_studies 2026-12-19 (B): t > 0 of a positive t is a
    # factor of the products.
    import sympy as sp
    from sympy_matrix_tools.fol import Theorem, by_linarith
    t = sp.Symbol('t', positive=True)
    a, L = sp.symbols('a L', real=True)
    th = Theorem('B1', '[a/t <= L] → [a <= t*L]', by_linarith(products=True),
                 symbols={'t': t, 'a': a, 'L': L})
    assert th.verify()
    assert "t is positive (assumption)" in th.explain()


def test_statement_true_by_sympy ():
    # SymPy computes it to True: verify passes whatever the proof.
    import sympy as sp
    from sympy_matrix_tools.fol import Theorem, by_linarith
    f = sp.Function('f', real=True)
    n = sp.Symbol('n', integer=True); a = sp.Symbol('a', real=True)
    with pytest.warns(UserWarning, match="True"):
        th = Theorem('A2', '[Sum(f(i), (i, 1, n)) <= a] ∧ '
                     '[a < Sum(f(i), (i, 1, n))] → ⊥', by_linarith(),
                     symbols={'f': f, 'n': n, 'a': a})
    assert th.verify()
    assert "SymPy computes the statement to True" in th.explain()
