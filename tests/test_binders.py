# -*- coding: utf-8 -*-
__version__ = '0.66.0' # Time-stamp: <2026-12-18T15:26:18Z>
"""Bound variables of terms: Sum, Product, Integral, Limit, Subs,
ConditionSet, ImageSet, ArrayComprehension, Lambda; equal up to their
names, and substituted without capture."""

import pytest
from sympy import symbols, Symbol, Function, Wild, Sum, Integral, Limit, \
    Subs, ConditionSet, ImageSet, Lambda, S, Derivative, MatrixSymbol
from sympy.tensor.array import ArrayComprehension
from sympy_matrix_tools.apply import Apply
from sympy_matrix_tools.hounif import ho_unify
from sympy_matrix_tools.logic_tools import alpha_key
from sympy_matrix_tools.unif_tools import xreplace_avoiding
from sympy_matrix_tools.fol import Theorem, ProofError, by_rewrite, \
    by_auto, by_steps, by_cas

x, y, a, b, n, c = symbols("x y a b n c")
f = Function("f")
W = {"x": x, "f": f, "n": n, "a": a, "b": b}


@pytest.mark.parametrize("p, q, other", [
    (Sum(f(x), (x, 1, n)), Sum(f(y), (y, 1, n)), Sum(f(y), (y, 1, n + 1))),
    (Integral(f(x), (x, a, b)), Integral(f(y), (y, a, b)),
     Integral(f(y), (y, a, b + 1))),
    (Limit(f(x), x, 0), Limit(f(y), y, 0), Limit(f(y), y, 1)),
    (ConditionSet(x, x > 0, S.Reals), ConditionSet(y, y > 0, S.Reals),
     ConditionSet(y, y > 1, S.Reals)),
    (ImageSet(Lambda(x, x**2), S.Integers),
     ImageSet(Lambda(y, y**2), S.Integers),
     ImageSet(Lambda(y, y**3), S.Integers)),
    (ArrayComprehension(x**2, (x, 1, 3)), ArrayComprehension(y**2, (y, 1, 3)),
     ArrayComprehension(y**2, (y, 1, 4))),
    (Lambda(x, f(x)), Lambda(y, f(y)), Lambda(y, f(y) + 1)),
    # A variable bound by one and free in the other.
    (Sum(f(x), (x, 1, n)), Sum(f(y), (y, 1, n)), Sum(f(x), (y, 1, n)))],
    ids=lambda e: type(e).__name__)
def test_alpha_equivalent (p, q, other):
    assert p != q
    assert alpha_key(p) == alpha_key(q)
    assert list(ho_unify(p, q)) == [{}]
    assert alpha_key(p) != alpha_key(other)
    assert list(ho_unify(p, other)) == []


def test_entry_of_a_product ():
    # SymPy makes a new Dummy index for each entry.
    A, B = MatrixSymbol("A", n, n), MatrixSymbol("B", n, n)
    i, j = symbols("i j")
    assert (A*B)[i, j] != (A*B)[i, j]
    assert alpha_key((A*B)[i, j]) == alpha_key((A*B)[i, j])


def test_unify_through_binders ():
    F, w = Wild("F"), Wild("w")
    assert list(ho_unify(Integral(Apply(F, x), (x, w, b)),
                         Integral(f(y)**2, (y, a, b)))) \
        == [{w: a, F: Lambda(Symbol("_x"), f(Symbol("_x"))**2)}] \
        or len(list(ho_unify(Integral(Apply(F, x), (x, w, b)),
                             Integral(f(y)**2, (y, a, b))))) == 1
    assert list(ho_unify(Limit(Apply(F, x), x, 0),
                         Limit(f(y) + 1, y, 1))) == []


def test_lemmas_about_integrals_and_limits ():
    ax = Theorem("int_add", "∀f g a b. Integral(f(x) + g(x), (x, a, b)) = "
                 "Integral(f(x), (x, a, b)) + Integral(g(x), (x, a, b))",
                 axiom=True)
    assert Theorem("t", "Integral(f(t) + t**2, (t, a, b)) = "
                   "Integral(f(s), (s, a, b)) + Integral(u**2, (u, a, b))",
                   by_rewrite(ax), symbols=W).verify()
    lim = Theorem("lim_add", "∀f g c. Limit(f(x) + g(x), x, c) = "
                  "Limit(f(x), x, c) + Limit(g(x), x, c)", axiom=True)
    assert Theorem("t", "Limit(f(t) + t**3, t, a) = Limit(f(s), s, a) + "
                   "Limit(u**3, u, a)", by_rewrite(lim), symbols=W).verify()


@pytest.mark.parametrize("body, good, bad", [
    ("Sum(f(x)*c, (x, 1, n))", "Sum(f(y)*x, (y, 1, n))",
     "Sum(f(x)*x, (x, 1, n))"),
    ("Limit(f(x)*c, x, 0)", "Limit(f(y)*x, y, 0)", "Limit(f(x)*x, x, 0)"),
    ("Integral(f(x)*c, (x, 0, 1))", "Integral(f(y)*x, (y, 0, 1))",
     "Integral(f(x)*x, (x, 0, 1))"),
    ("Subs(f(x)*c, x, 1)", "Subs(f(y)*x, y, 1)", "Subs(f(x)*x, x, 1)"),
    ("h(Lambda(x, f(x)*c))", "h(Lambda(y, f(y)*x))",
     "h(Lambda(x, f(x)*x))")])
def test_no_capture (body, good, bad):
    # c := x must not put x under the binder of x (before 0.66.0, the
    # bad ones were proved).
    eq = Theorem("d", "∀c. g(c) = " + body, axiom=True)
    assert Theorem("good", "g(x) = " + good, by_rewrite(eq),
                   symbols=W).verify()
    with pytest.raises(ProofError):
        Theorem("bad", "g(x) = " + bad, by_rewrite(eq), symbols=W).verify()
    rl = Theorem("r", "∀c. [c > 0] → P(" + body + ")", axiom=True)
    assert Theorem("good", "[x > 0] → P(" + good + ")", by_auto(rl),
                   symbols=W).verify()
    with pytest.raises(ProofError):
        Theorem("bad", "[x > 0] → P(" + bad + ")", by_auto(rl),
                symbols=W).verify()


def test_derivative_is_opened ():
    # Derivative(c*f(x), x) with c := x is the derivative of c*f(x) at
    # x, not of x*f(x).
    e = xreplace_avoiding(Derivative(c*f(x), x), {c: x})
    assert isinstance(e, Subs)
    assert e.doit() == x*Derivative(f(x), x)
    d = Theorem("d", "∀c. g(c) = Derivative(c*f(x), x)", axiom=True)
    with pytest.raises(ProofError):
        Theorem("bad", "g(x) = Derivative(x*f(x), x)", by_rewrite(d),
                symbols=W).verify()
    assert Theorem("good", "g(x) = x*Derivative(f(x), x)",
                   by_steps(by_rewrite(d), by_cas("doit")),
                   symbols=W).verify()
