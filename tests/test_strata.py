# -*- coding: utf-8 -*-
__version__ = '0.73.0' # Time-stamp: <2026-12-20T16:35:31Z>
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
    assert stratify_problem(PredApply(Q, Apply(T, T))) == \
        "T = place 1 of T above T = place 1 of T"
    # A constant (mem) whose second place is a predicate in one part
    # and an individual in the other (0.73.0).
    with pytest.raises(FormulaSyntaxError, match="of mem above"):
        parse_formula("(∀A x. x ∈ A ↔ A(x)) ∧ (∀x. d(x) ↔ ¬(x ∈ x))",
                      symbols=ZF)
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
    with pytest.raises(StratificationError, match="not stratified: .* above"):
        comp.instance(P=Lambda((a, b), PredApply(a, b)))


def test_rewriting_refused ():
    # iterate(T, 0, x) = x at x := T would make T(T).
    th = Theorem("i", "∀T. Q(T(iterate(T, 0, T))) → R(T)",
                 by_rewrite(nats.iterate_zero, asm=0))
    with pytest.raises(ProofError, match="not stratified"):
        th.verify()


def test_parse_through_equation ():
    with pytest.raises(FormulaSyntaxError, match="not stratified"):
        parse_formula("∀T y. y = T ∧ T(y)")
    # iterate is a constant without axioms here: it may give a function.
    assert stratify_problem(parse_formula(
        "∀T. iterate(T, 0, T) = T ∧ Q(T(x))",
        symbols={"iterate": iterate})) is None


BRIDGE = "(∀A x. x ∈ A ↔ A(x))"


def test_gemini_a ():
    # The bridge and a Russell predicate, without ZF: refused (0.73.0).
    with pytest.raises(FormulaSyntaxError, match="not stratified"):
        Theorem("A", "%s ∧ (∀x. d(x) ↔ ¬(x ∈ x)) → ⊥" % BRIDGE,
                by_auto(), symbols=ZF)


def test_gemini_b ():
    # The bridge with a universal predicate and the Russell lemma of
    # ZF, whose proof has mem(x, x): refused with the theorems used.
    from sympy_matrix_tools.fol import by_steps, by_have
    from sympy_matrix_tools.facts import zf
    R = "{x ∈ A | ¬(x ∈ x)}"
    russell = Theorem("russell", "∀A. ¬(%s ∈ A)" % R, by_steps(
        by_have("¬(%s ∈ %s)" % (R, R), by_auto(zf.CollectD2, forward=True)),
        by_have("%s ∈ %s" % (R, R), by_auto(zf.CollectI)), by_auto()),
        symbols=ZF)
    assert russell.verify()
    b = Theorem("B", "%s ∧ (∀x. T(x)) → ⊥" % BRIDGE, by_steps(
        by_have("∀e. e ∈ T", by_auto()),
        by_have("¬({x ∈ T | ¬(x ∈ x)} ∈ T)", by_auto(russell)),
        by_auto()), symbols=ZF)
    with pytest.raises(ProofError, match="not stratified"):
        b.verify()


def test_equation_per_use ():
    # = is not one constant: f = g of functions and x = y of
    # individuals in one theorem.
    assert stratify_problem(parse_formula(
        "∀f g x y. f = g ∧ x = y ∧ P(f(x)) → P(g(y))")) is None


def test_apply_and_predapply_unify ():
    # T(e) made from a bare T (a term) and T(x) of a premise (a
    # formula) are one application (0.73.0); a term f(x) in arithmetic
    # stays a term.
    from sympy_matrix_tools.fol import by_steps, by_rule
    br = Theorem("br", "∀A x. A(x) → x ∈ A", axiom=True, symbols=ZF)
    assert Theorem("b", "(∀x. T(x)) → (∀e. e ∈ T)", by_auto(br),
                   symbols=ZF).verify()
    assert Theorem("c", "∀f x. f(x) = x + 1 → f(x) - 1 = x",
                   by_auto()).verify()


def test_equal_heads_share_places ():
    # mem2 = mem makes the places of mem2 those of mem (0.73.1).
    with pytest.raises(FormulaSyntaxError, match="not stratified"):
        parse_formula("mem2 = mem ∧ (∀A x. x ∈ A ↔ A(x)) ∧ "
                      "(∀x. d(x) ↔ ¬mem2(x, x))", symbols=ZF)
    assert stratify_problem(parse_formula(
        "mem2 = mem ∧ (∀x. ¬mem2(x, x)) ∧ (∀x. ¬(x ∈ x))",
        symbols=ZF)) is None


def test_summary_through_a_chain ():
    # L1 has mem(x, x) only in its proof; L2 uses L1 and has no
    # mem(x, x); L3 uses L2 with the bridge: refused.
    from sympy_matrix_tools.fol import by_steps, by_have
    from sympy_matrix_tools.fol_arith import by_use
    from sympy_matrix_tools.facts import zf
    R = "{x ∈ A | ¬(x ∈ x)}"
    l1 = Theorem("L1", "∀A. ¬(%s ∈ A)" % R, by_steps(
        by_have("¬(%s ∈ %s)" % (R, R), by_auto(zf.CollectD2, forward=True)),
        by_have("%s ∈ %s" % (R, R), by_auto(zf.CollectI)), by_auto()),
        symbols=ZF)
    l2 = Theorem("L2", "∀A. ∃R. ¬(R ∈ A)",
                 by_steps(by_use(R), by_auto(l1)), symbols=ZF)
    assert l2.verify()
    l3 = Theorem("L3", "%s ∧ (∀x. T(x)) → ⊥" % BRIDGE, by_steps(
        by_have("∀e. e ∈ T", by_auto()),
        by_have("∃R. ¬(R ∈ T)", by_auto(l2)), by_auto()), symbols=ZF)
    with pytest.raises(ProofError, match="not stratified"):
        l3.verify()


def test_predicate_is_not_a_term ():
    # T(0) as a formula and T(0) as a number are not one thing for auto,
    # though the Apply/PredApply unification of 0.73.0.
    for st in ["T(0) = 1 → T(0)", "T(0) → T(0) = 1"]:
        with pytest.raises(ProofError):
            Theorem("mix", st, by_auto()).verify()
