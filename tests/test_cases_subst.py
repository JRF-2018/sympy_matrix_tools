# -*- coding: utf-8 -*-
__version__ = '0.79.1' # Time-stamp: <2026-12-26T09:31:39Z>
"""Tests of 0.79.0: by_cases, by_subst, equations times terms in
by_linarith(products=True), the negated conclusion in inst=True, and
the advice of by_auto when it fails."""

import warnings
import pytest
import sympy as sp
from sympy import Symbol, MatrixSymbol
from sympy_matrix_tools.fol import Theorem, Proof, ProofError, SAFE, \
    by_auto, by_steps, by_rule, by_have, by_all, by_case, by_linarith, \
    by_safe, by_cases, by_subst, by_simp_only, by_tauto, by_rewrite_asm, \
    disjI1, disjI2

R = {n: Symbol(n, real=True) for n in 'g S y z u t a b c x'.split()}
IFF = '([g <= S] → y = 1) ∧ ([S < g] → y = 0) → (y = 1 ↔ [g <= S])'
CORE = '([t <= a] → [u <= a]) ∧ ([a < t] → [u <= a]) → [u <= a]'
LOSES = ('(∀a. [t <= a] → r(a) = t) ∧ (∀a. [a < t] → r(a) = 0) → '
         '∀a. [0 <= a] → [r(a) <= a]')


def T (f, by, **kw):
    return Theorem('t', f, by, symbols=R, **kw)


@pytest.mark.parametrize("f,c", [
    (IFF, '[g <= S]'), (IFF, '[S < g]'), (IFF, '[g > S]'),
    (CORE, '[t <= a]'), (LOSES, '[t <= a]')])
def test_by_cases_order (f, c):
    th = T(f, by_steps(by_cases(c), by_all(by_auto(arith=True, safe=SAFE))))
    assert th.verify()
    assert "cases: " in th.explain() and "ccontr" in th.explain()


def test_by_cases_then_safe_and_linarith ():
    assert T(IFF, by_steps(by_cases('[g <= S]'), by_safe(cases=True),
                           by_all(by_linarith()))).verify()


@pytest.mark.parametrize("f,c", [
    ('(P(a) → Q(b)) ∧ (¬P(a) → Q(b)) → Q(b)', 'P(a)'),
    ('(P(a) → Q(b)) ∧ (¬P(a) → Q(b)) → Q(b)', '¬P(a)'),
    ('(x = y → Q(b)) ∧ (¬(x = y) → Q(b)) → Q(b)', 'x = y')])
def test_by_cases_formulas (f, c):
    assert T(f, by_steps(by_cases(c), by_all(by_auto()))).verify()


def test_by_cases_names ():
    th = T(CORE, by_steps(by_cases('[t <= a]', name="h", goals=["le", "gt"]),
                          by_case("le", by_auto("h")),
                          by_case("gt", by_auto("h"))))
    assert th.verify()
    f = 'P(1) ∧ (¬(x = 1) → P(x)) → P(x)'
    assert T(f, by_steps(by_cases('x = 1', name=["e", "ne"],
                                  goals=["eq", "ne"]),
                         by_case("eq", by_steps(by_subst("e"), by_auto())),
                         by_case("ne", by_auto("ne")))).verify()


def test_by_cases_does_not_prove_too_much ():
    for f in ('([t <= a] → [u <= a]) → [u <= a]',
              '([t <= a] → [u <= a]) ∧ ([a < t] → [u <= b]) → [u <= a]'):
        with pytest.raises(ProofError):
            T(f, by_steps(by_cases('[t <= a]'),
                          by_all(by_auto(arith=True, safe=SAFE)))).verify()


def test_by_cases_errors ():
    for c, why in (('[a <= a]', "computes it to True"),
                   ('[c <= a]', "c is not in the subgoal")):
        with pytest.raises(ProofError, match=why):
            T(CORE, by_cases(c)).verify()
    with pytest.raises(ValueError, match="2 cases"):
        by_cases('[a <= b]', goals=["a", "b", "c"])


def test_have_warns_when_it_adds_nothing ():
    with pytest.warns(UserWarning, match="adds no premise; .* by_cases"):
        with pytest.raises(ProofError):
            T(CORE, by_steps(by_have('[t <= a] ∨ [a < t]', by_linarith()),
                             by_safe(cases=True))).verify()


@pytest.mark.parametrize("f", [
    'z = u → S*z = S*u', 'z = u ∧ [S*z < g] → [S*u < g]',
    'z = u ∧ [z**2 < g] → [u**2 < g]',
    'z = u + 1 ∧ [S*z < g] → [S*u + S < g]'])
def test_linarith_products_of_equations (f):
    th = T(f, by_linarith(products=True))
    assert th.verify()
    assert "z = u" in th.explain()


def test_linarith_products_stay_sound ():
    for f in ('[z <= u] ∧ [S*z < g] → [S*u < g]',
              'z = u ∧ [S*z < g] → [S*u < g - 1]',
              'S*z = S*u → z = u'):
        with pytest.raises(ProofError):
            T(f, by_linarith(products=True)).verify()


def test_linarith_inst_uses_the_negated_conclusion ():
    f = 'y = 1 ∧ ([S < g] → y = 0) → [g <= S]'
    assert T(f, by_linarith(inst=True)).verify()
    assert T(IFF, by_auto(arith=True)).verify()
    with pytest.raises(ProofError):
        T('y = 0 ∧ ([S < g] → y = 0) → [g <= S]',
          by_linarith(inst=True)).verify()


@pytest.mark.parametrize("eq", ["z = u", "h1", 0, "_ = _"])
def test_by_subst (eq):
    assert T('z = u ∧ [S*z < g] → [S*u < g]',
             by_steps(by_subst(eq), by_auto())).verify()


def test_by_subst_more ():
    # The variable on the right; bound variables; a term.
    assert T('∀z. u + 1 = z ∧ P(z) → P(u + 1)',
             by_steps(by_subst("h1"), by_auto())).verify()
    # Matrices.
    A, B, C = (MatrixSymbol(n, 2, 2) for n in 'ABC')
    assert Theorem('m', 'A = B*C ∧ P(A*A) → P((B*C)**2)',
                   by_steps(by_subst("h1"), by_auto()),
                   symbols=dict(A=A, B=B, C=C)).verify()
    for f, why in (('x + 1 = y + 1 + a → P(x)', "neither side"),
                   ('z = z**2 → P(z)', "neither side"),
                   ('[z <= u] → P(z)', "not an equation")):
        with pytest.raises(ProofError, match=why):
            T(f, by_subst(0)).verify()


def test_by_subst_does_not_capture ():
    # z := x under ∀x must not be captured.
    with pytest.raises(ProofError):
        T('∀z x. z = x ∧ (∀x. Q(z, x)) → (∀y. Q(y, y))',
          by_steps(by_subst(0), by_auto())).verify()


def test_auto_advice ():
    for f, why in (('P(a) → P(a) ∨ Q(b)', "give disjI1 and disjI2"),
                   ('P(a) ∧ ¬P(a) → P(b)', "give botE"),
                   ('P(a) ∨ Q(a) → P(b)', "give safe=SAFE"),
                   (LOSES, r"by_cases\('\[t <= a\]'\)"),
                   (CORE, r"by_cases\('\[t <= a\]'\)")):
        with pytest.raises(ProofError, match=why):
            T(f, by_auto()).verify()
    with pytest.raises(ProofError) as e:
        T('P(a) → P(b)', by_auto()).verify()
    assert "give" not in str(e.value) and "by_cases" not in str(e.value)


def test_auto_warns_when_it_takes_long ():
    from sympy_matrix_tools.logic_tools import _Budget
    b = _Budget(10, seconds=-1)
    with pytest.warns(UserWarning, match="1 of max_nodes=10"):
        b.spend()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        b.spend()
    assert b.n == 8


def test_simp_star_larger_left_sides_first ():
    for f in ('T(x) = a ∧ F(T(x)) = b → F(T(x)) = b',
              'T(T(0)) = 1 ∧ T(1) = 1 ∧ k(T(T(0))) = 1 → T(k(T(T(0)))) = 1'):
        assert T(f, by_simp_only('*')).verify()


def test_theorems_as_one_conjunction ():
    # The advice of the report: n theorems made into one.
    ths = [Theorem('i%d' % k, s, axiom=True, symbols=R)
           for k, s in enumerate(['P(a)', 'Q(a)', 'P(b)'])]
    assert T('P(a) ∧ Q(a) ∧ P(b)', by_auto(*ths)).verify()


def test_conjunction_of_existentials ():
    # The names that the normal form gives to the bound variables
    # depended on the order of the parts, and the proof was refused as
    # one of another statement.
    N = 'a b c x y'.split()
    ps = ['a = 1', '[0 < b]', '[c <= x]', '[x < 1]', '[y <= a*b]',
          '[b < 1]', '[x <= y]', '[c < 1]']
    ss = ['∃%s. ¬%s ∧ %s' % (' '.join(N), p, ' ∧ '.join(
        q for q in ps if q != p)) for p in ps]
    ths = [Theorem('i%d' % k, s, axiom=True, symbols=R)
           for k, s in enumerate(ss)]
    al = ' ∧ '.join('(%s)' % s for s in ss)
    assert T(al, by_steps(*[by_rule(th) for th in ths])).verify()


def test_is_statement ():
    from sympy_matrix_tools.fol import _is_statement
    from sympy_matrix_tools.logic_parser import parse_formula as p
    N = Symbol('x', integer=True)
    assert _is_statement(p('∃x. P(x, y)'), p('∃z. P(z, y)'))
    assert not _is_statement(p('∃x. P(x, y)'), p('∃z. P(y, z)'))
    assert not _is_statement(p('∃x. P(x, y)'), p('∃x. P(x, z)'))
    assert not _is_statement(p('∀x. ∃y. P(x, y)'), p('∀x. ∃y. P(y, x)'))
    assert not _is_statement(p('∃x. P(x)'), p('∃x. P(x)',
                                              symbols={'x': N}))


def _village (broken, extra=""):
    # ∃ of many variables over a long ∧, with one part negated.
    N = ['x%d' % i for i in range(12)]
    ps = ['[x0 <= x1*x2]', '[x3 < 1]', '[x4*x5 < x6]', '[x7 <= x8]',
          '[x9 < x10]', '[x11*x1 <= x2*x3]']
    return '∃%s. %s ∧ %s%s' % (
        ' '.join(N), ' ∧ '.join('[0 <= %s]' % v for v in N),
        ' ∧ '.join('¬' + p if i == broken else p
                   for i, p in enumerate(ps)), extra)


@pytest.mark.parametrize("order", [(0, 1), (1, 0), (4, 0, 2, 5)])
def test_by_rule_long_conjunctions (order):
    # The unify of SymPy tried all the orders of the ∧ of the subgoal
    # that does not match (did not end in 0.79.0).
    ss = [_village(k) for k in order]
    ths = [Theorem('v%d' % k, s, axiom=True, symbols=R)
           for k, s in enumerate(ss)]
    assert T(' ∧ '.join('(%s)' % s for s in ss),
             by_steps(*[by_rule(th) for th in ths])).verify()


def test_by_rule_long_conjunction_with_metavariable ():
    th = Theorem('v', '∀z. ' + _village(0, ' ∧ P(z)'), axiom=True,
                 symbols=R)
    assert T(_village(0, ' ∧ P(3)'), by_rule(th)).verify()
    with pytest.raises(ProofError):
        T(_village(1, ' ∧ P(3)'), by_rule(th)).verify()
    # The order of the ∧ depends on the names (z and b).
    ex = '∃%s. ' % ' '.join('x%d' % i for i in range(7))
    ps = ' ∧ '.join(['[0 < x%d]' % i for i in range(7)] + ['[x1 < 1]'])
    th = Theorem('w', '∀z. ' + ex + ps + ' ∧ [x0 <= z]', axiom=True,
                 symbols=R)
    assert T(ex + ps + ' ∧ [x0 <= b]', by_rule(th)).verify()
    with pytest.raises(ProofError):
        T(ex + ps + ' ∧ [b <= x0]', by_rule(th)).verify()
