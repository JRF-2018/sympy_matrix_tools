# -*- coding: utf-8 -*-
__version__ = '0.74.0' # Time-stamp: <2026-12-22T14:36:21Z>
"""Tests of the ∀ premises in linear arithmetic (by_linarith(inst=...),
by_auto(arith=True)), by_safe, and what came with them in 0.74.0."""

import pytest
from sympy import Symbol, Function
from sympy_matrix_tools.fol import Theorem, ProofError, by_auto, by_all, \
    by_case, by_have, by_induct, by_linarith, by_linear_combination, \
    by_polyrith, by_positivity, by_rewrite, by_rule, by_safe, by_steps, exI
from sympy_matrix_tools.facts import nats, by_sum_congr

R = {v: Symbol(v, real=True) for v in
     'a b c d g h m p q u v w x y'.split()}
N = dict(R, n=Symbol('n', integer=True, nonnegative=True))
Z = dict(R, z=Function('z', real=True), k=Symbol('k', integer=True),
         i=Symbol('i', integer=True), j=Symbol('j', integer=True),
         n=Symbol('n', integer=True))
MONO = '(∀u v. [u <= v] → [T(u) <= T(v)])'
TRAP = MONO + ' ∧ [T(a) <= a] ∧ [x <= a] → [T(x) <= a]'
BELOW = '∀F G t a. (∀s. [G(s) <= F(s)]) → [G(t) + a <= F(t) + a]'


def proves (st, tac, sy=R):
    return Theorem('t', st, tac, symbols=sy).verify()


def fails (st, tac, sy=R):
    with pytest.raises(ProofError) as e:
        proves(st, tac, sy)
    return str(e.value)


def test_instances ():
    for st in (TRAP, BELOW):
        assert proves(st, by_linarith(inst=True))
        assert proves(st, by_auto(arith=True))
        assert "inst=True" in fails(st, by_linarith())
    # An instance of an instance.
    assert proves(TRAP.replace('T(x) <= a]', 'T(T(x)) <= a]')
                  .replace('[T(T(x)) <= a] ∧', '[T(x) <= a] ∧'),
                  by_linarith(inst=True))
    # An implication without variables, whose premise follows linearly.
    assert proves('([a < b] → [c < d]) ∧ [a + 1 < b] → [c <= d]',
                  by_linarith(inst=True))
    # A premise that is a predicate.
    assert proves('(∀x. P(x) → [f(x) <= 1]) ∧ P(a) → [f(a) < 2]',
                  by_linarith(inst=True))


def test_instances_explained ():
    th = Theorem('t', TRAP, by_linarith(inst=True), symbols=R)
    th.verify()
    assert "instance: T(x) <= T(a)" in th.explain()
    assert "at u := x, v := a" in th.explain()


def test_false_with_instances ():
    for tac in (lambda: by_linarith(inst=True), lambda: by_auto(arith=True)):
        fails(TRAP.replace('[x <= a]', '[a <= x]'), tac())
        fails(TRAP.replace('[x <= a]', '[x <= b]'), tac())
        fails('(∀x. P(x) → [f(x) <= 1]) → [f(a) < 2]', tac())
    # A variable keeps its assumptions: a real x is no natural number,
    # nor is j - 1.
    fails('(∀n. [f(n) <= 1]) → [f(x) <= 1]', by_linarith(inst=True), N)
    fails('(∀n. [f(n) <= 1]) → [f(j - 1) <= 1]', by_linarith(inst=True),
          dict(N, j=Symbol('j', integer=True, nonnegative=True)))


def test_inst_terms ():
    # No applied term shows c.
    st = '(∀c. [c >= 0] → [c*a <= c*b]) → [2*a <= 2*b]'
    fails(st, by_linarith(inst=True))
    assert proves(st, by_linarith(inst=["2"]))


def test_bistable ():
    # The request of religious_studies: 25 s before, with by_auto and
    # the lemma ∀p a b q. [p <= a] ∧ [a < b] ∧ [b <= q] → [p < q].
    def ind ():
        return by_steps(
            by_induct(nats.nat_induct, 'n', goals=['base', 'step']),
            by_case('base', by_steps(by_rewrite(nats.iterate_zero),
                                     by_auto())),
            by_case('step', by_steps(by_rewrite(nats.iterate_succ),
                                     by_linarith(inst=True))))
    lo = Theorem('lo', '∀T a x. ' + MONO + ' ∧ [T(a) <= a] ∧ [x <= a] → '
                 '∀n. [iterate(T, n, x) <= a]', ind(), symbols=N)
    hi = Theorem('hi', '∀T b y. ' + MONO + ' ∧ [b <= T(b)] ∧ [b <= y] → '
                 '∀n. [b <= iterate(T, n, y)]', ind(), symbols=N)
    st = MONO + ' ∧ [T(a) <= a] ∧ [b <= T(b)] ∧ [x <= a] ∧ [b <= y] ∧ ' \
        '[a < b] → ∀n. [iterate(T, n, x) < iterate(T, n, y)]'
    for s in (st, '∀T a b x y. ' + st):
        assert proves(s, by_auto(lo, hi, arith=True), N)
        assert proves(s, by_linarith(lo, hi, inst=True), N)


def test_safe ():
    assert proves('(∃w. w = x + 1 ∧ [w > 3]) → [x > 2] ∧ [x > 1]',
                  by_steps(by_safe(), by_all(by_linarith())))
    assert proves('([a < b] → [c < d]) ∧ [a < b] → [c <= d]',
                  by_steps(by_safe(), by_all(by_linarith())))
    # ∃ is taken out, and P(x) → Q(x) with P(x) becomes Q(x).
    assert proves('(∃x. P(x) ∧ (P(x) → Q(x))) → (∃y. Q(y))',
                  by_steps(by_safe(), by_auto(exI)))
    # Nothing to do is no failure.
    assert proves('[x < y] → [x <= y]',
                  by_steps(by_safe(), by_all(by_safe()), by_linarith()))
    assert "P ⊢ Q" in fails('P → Q', by_safe())
    cases = '([x > 1] ∨ [x > 2]) → [x > 0]'
    fails(cases, by_steps(by_safe(), by_all(by_linarith())))
    assert proves(cases, by_steps(by_safe(cases=True),
                                  by_all(by_linarith())))


def test_auto_says_what_remains ():
    s = fails('(∃x. P(x)) → (∃x. Q(x)) ∧ S1', by_auto())
    assert "After the safe steps" in s and "⊢ S1" in s


def test_iff_without_variables ():
    st = '[a + c < b + c] ↔ [a < b]'
    assert proves(st, by_all(by_linarith()))
    assert proves('∀a b c. ' + st, by_all(by_linarith()))


def test_sums_equal_up_to_names ():
    mean = '(Sum(z(j), (j, 1, n))/n)'
    st = 'Sum(((c*z(k) + d) - (c*MM + d))*(z(k) - MM), (k, 1, n)) = ' \
        'c*Sum((z(k) - MM)**2, (k, 1, n))'
    at_mean = st.replace('MM', mean)
    assert proves(at_mean, by_sum_congr(by_linear_combination()), Z)
    assert proves('a = Sum(z(i), (i, 1, n)) ∧ b = Sum(z(k), (k, 1, n)) → '
                  'a*c = b*c', by_polyrith(), Z)
    fails(at_mean.replace('c*Sum((', 'd*Sum(('),
          by_sum_congr(by_linear_combination()), Z)
    # A real variable m does not take Sum(...)/n, as n may be 0: the
    # message says so; with n > 0 it does.
    gen = Theorem('gen', '∀m. ' + st.replace('MM', 'm'),
                  by_sum_congr(by_linear_combination()), symbols=Z)
    assert "m: real=True" in fails(at_mean, by_rule(gen), Z)
    assert "m: real=True" in fails(at_mean, by_auto(gen), Z)
    P = dict(Z, n=Symbol('n', integer=True, positive=True))
    gen = Theorem('gen', '∀m. ' + st.replace('MM', 'm'),
                  by_sum_congr(by_linear_combination()), symbols=P)
    assert proves(at_mean, by_rule(gen), P)


def test_positivity_of_differences ():
    assert proves('[p < 1] → [0 < 1 - p]', by_positivity())
    assert proves('[p > 0] ∧ [p < 1] → [0 < p*(1 - p)]', by_positivity())
    assert proves('[p < 1] → [0 <= x**2/(2 - 2*p)]', by_positivity())
    assert proves('[p < 1] → ¬(p - 1 = 0)', by_positivity())
    fails('[p > 1] → [0 < 1 - p]', by_positivity())
    fails('[p <= 1] → [0 < 1 - p]', by_positivity())
    fails('[p < 1] → [0 < p*(1 - p)]', by_positivity())


def test_stray_name_in_have ():
    s = fails('Sum(z(k)*c, (k, 1, n)) = Sum(z(k)*d, (k, 1, n))',
              by_sum_congr(by_steps(by_have('[z(i) > 0]', by_linarith()),
                                    by_linarith())), Z)
    assert "i is not in the subgoal; its variables are k" in s


def test_identity_function_candidate ():
    # SymPy 1.14 raises IndexError for f(Lambda(x, x)) <= a, which
    # stopped by_auto; the candidate is skipped.
    from sympy import Lambda, Wild
    from sympy_matrix_tools.logic_tools import _subst
    F, x, a = Wild('F'), Symbol('x'), Symbol('a')
    f = Function('f')
    try:
        f(Lambda(x, x)) <= a
    except IndexError:
        assert _subst({F: Lambda(x, x)}, [f(F) <= a]) is None
