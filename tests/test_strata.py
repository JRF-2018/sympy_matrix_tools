# -*- coding: utf-8 -*-
__version__ = '0.72.0' # Time-stamp: <2026-12-20T15:54:36Z>
"""Tests of the levels (strata) of variables, the guard against x(x)
through instances, rewritings and unification (0.72.0)."""

import warnings
import pytest
from sympy import Symbol, Lambda, Eq
from sympy_matrix_tools.fol import Theorem, ProofError, by_rewrite, \
    by_steps, by_auto, by_rule
from sympy_matrix_tools.facts import nats, iterate, ZF
from sympy_matrix_tools.logic_parser import parse_formula, \
    FormulaSyntaxError
from sympy_matrix_tools.apply import Apply, PredApply
from sympy_matrix_tools.strata import stratify_problem, \
    StratificationError

warnings.simplefilter("ignore")
T, x, a, b, Q = [Symbol(n) for n in "T x a b Q".split()]


def test_problems ():
    assert stratify_problem(PredApply(Q, Apply(T, T))) == "T above T"
    assert stratify_problem(Eq(iterate(T, 0, T), T)
                            & PredApply(Q, Apply(T, x))) is not None
    # A λ-term that applies its first argument to its second is fine.
    assert stratify_problem(Lambda((a, b), PredApply(a, b))) is None


@pytest.mark.parametrize("s, sy", [
    ("∀T n x. T(iterate(T, n, x)) = iterate(T, n + 1, x)",
     {"iterate": iterate}),
    ("∀P. ∃R. ∀x. R(x) ↔ ¬P(x, x)", None),
    ("∀y T. y = T ∧ P(y) → T(x)", None),
    ("∀A. ¬({x ∈ A | ¬(x ∈ x)} ∈ A)", ZF),
    ("∀X F. F(⋂{A ∈ Pow(X) | F(A) ⊆ A}) ⊆ X", ZF),
])
def test_stratified (s, sy):
    assert stratify_problem(parse_formula(s, symbols=sy)) is None


def test_instance_refused ():
    # The comprehension of HOL, at P := λa b. a(b), is Russell's set.
    comp = Theorem("comp", "∀P. ∃R. ∀x. R(x) ↔ ¬P(x, x)", axiom=True)
    with pytest.raises(StratificationError, match="x above x"):
        comp.instance(P=Lambda((a, b), PredApply(a, b)))


def test_rewriting_refused ():
    # iterate(T, 0, x) = x at x := T would make T(T).
    th = Theorem("i", "∀T. Q(T(iterate(T, 0, T))) → R(T)",
                 by_rewrite(nats.iterate_zero, asm=0))
    with pytest.raises(ProofError, match="not stratified"):
        th.verify()


def test_parse_through_equation ():
    with pytest.raises(FormulaSyntaxError, match="not stratified"):
        parse_formula("∀T. iterate(T, 0, T) = T ∧ Q(T(x))",
                      symbols={"iterate": iterate})
