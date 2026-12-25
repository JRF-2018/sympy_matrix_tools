# -*- coding: utf-8 -*-
__version__ = '0.78.1' # Time-stamp: <2026-12-25T14:00:10Z>
"""Tests of 0.78.0: by_simp("*") with relations among the premises,
polyrith with denominators, by_field_simp(asm=), and the integer index
of the pack sums."""

import pytest
import sympy as sp
from sympy import Symbol
from sympy_matrix_tools.fol import Theorem, Proof, ProofError, by_auto, \
    by_steps, by_rule, by_have, by_all, by_case, by_linarith, by_polyrith, \
    by_linear_combination, by_field_simp, by_simp, by_simp_only, \
    by_rewrite_asm
from sympy_matrix_tools.facts import sums, reals

R = {n: Symbol(n, real=True) for n in 'L V d m s x y u G D q a b c'.split()}


@pytest.mark.parametrize("f", [
    's = 1 - m → d*s = d*(1 - m)',
    '[0 < L] ∧ s = 1 - m → d*s = d*(1 - m)',
    's = 1 - m ∧ [0 < L] → d*s = d*(1 - m)',
    '[0 < L] → s = 1 - m → d*s = d*(1 - m)',
    '[0 < L] ∧ T(1) = 1 → V*(1 - T(1)) = 0',
    '[0 < L] ∧ [m < d] ∧ x = y ∧ s = x → d*s = d*y'])
def test_simp_star_with_relations (f):
    assert Theorem('t', f, by_simp_only('*'), symbols=R).verify()
    assert Theorem('t', f, by_simp('*'), symbols=R).verify()


def test_simp_star_names_the_equation_used ():
    # The number of a premise was taken for that of an equation, so
    # that another equation rewrote than the one shown.
    th = Theorem('t', '[0 < L] ∧ a = 2*b ∧ c = 3*d → P(c)',
                 by_simp_only('*'), symbols=R)
    with pytest.raises(ProofError, match=r"P\(3\*d\)"):
        th.verify()
    th = Theorem('t', '[0 < L] ∧ a = 2*b ∧ c = 3*d ∧ P(3*d) → P(c)',
                 by_simp_only('*'), symbols=R)
    assert th.verify()
    e = th.explain()
    assert "c = 3*d ×1" in e and "a = 2*b ×" not in e


@pytest.mark.parametrize("f", [
    's = m/L → d*s = d*(m/L)', 's = m/L → s**2 = m**2/L**2',
    's = m + x → s + y = m + x + y'])
def test_rewritten_products_are_flat (f):
    assert Theorem('t', f, by_simp_only('*'), symbols=R).verify()


@pytest.mark.parametrize("deg", [2, 3])
def test_polyrith_denominators (deg):
    for f in ('[0 < d] ∧ [0 < L] ∧ [0 < u] ∧ s = 1 - m/L → '
              'd*((1 - s*u)*L) = d*(u*m + (1 - u)*L)',
              '[0 < L] ∧ s = 1 - m/L → u*L*s = u*(L - m)',
              '[0 < L] ∧ y = 1/(1 + L) → y*L = 1 - y'):
        th = Theorem('t', f, by_polyrith(max_degree=deg), symbols=R)
        assert th.verify()
        assert "taking" not in th.explain()


def test_polyrith_call_shown_works ():
    f = '[0 < L] ∧ s = 1 - m/L → u*L*s = u*(L - m)'
    th = Theorem('t', f, by_polyrith(), symbols=R)
    th.verify()
    call = th.explain().split("write by_linear_combination('")[1]
    assert Theorem('t', f, by_linear_combination(call.split("')")[0]),
                   symbols=R).verify()


def test_polyrith_says_what_it_cancels ():
    th = Theorem('t', 's = 1 - m/L → u*L*s = u*(L - m)', by_polyrith(),
                 symbols=R)
    assert th.verify()
    assert "SymPy cancels L, taking L ≠ 0" in th.explain()


def test_linear_combination_says_what_it_cancels ():
    f = 's = 1 - m/L → u*L*s = u*(L - m)'
    note = "SymPy cancels L, taking L ≠ 0"
    for g, e, shown in ((f, 'L*u*h1', True),
                        ('[0 < L] ∧ ' + f, 'L*u*h2', False),
                        ('¬(L = 0) ∧ ' + f, 'L*u*h2', False),
                        # Nothing is cancelled.
                        ('s = 1 - m/L → u*s = u*(1 - m/L)', 'u*h1', False),
                        ('x = y → u*x = u*y', 'u*h1', False)):
        th = Theorem('t', g, by_linear_combination(e), symbols=R)
        assert th.verify()
        assert (note in th.explain()) == shown, g


def test_polyrith_failures ():
    for f, why in (('[0 < L] → x = y', "no equation among the premises"),
                   ('s = 1 - m/L → s = m', "no combination")):
        with pytest.raises(ProofError, match=why):
            Theorem('t', f, by_polyrith(), symbols=R).verify()


FS = '[0 < G] ∧ [0 < D] ∧ [G/(G + D) <= q] → [G <= q*(G + D)]'


@pytest.mark.parametrize("asm", ["h3", "[_/_ <= _]", "[G/(G + D) <= q]"])
def test_field_simp_asm (asm):
    th = Theorem('t', FS, by_steps(by_field_simp(asm=asm), by_linarith()),
                 symbols=R)
    assert th.verify()
    assert "D + G > 0 by positivity" in th.explain()


def test_field_simp_asm_in_a_proof ():
    P = Proof('t', FS, symbols=R)
    th = P.show(by_steps(by_field_simp(asm="h3"), by_linarith()))
    assert th.verify()


def test_field_simp_asm_equation ():
    f = 'x/y = a → x = a*y'
    # y ≠ 0 remains: with x/0 = 0 of Lean, it is false for y = 0.
    with pytest.raises(ProofError, match="y = 0"):
        Theorem('t', f, by_steps(by_field_simp(asm="h1"), by_auto()),
                symbols=R).verify()
    assert Theorem('t', '[y > 0] ∧ ' + f, by_steps(
        by_field_simp(asm="h2"), by_linarith()), symbols=R).verify()


def test_field_simp_asm_failures ():
    for f, asm, why in (
            ('[x/y <= a] → [x <= a*y]', "h1", "sign of the denominator"),
            ('[x <= a] → [x <= a + 1]', "h1", "has no denominator"),
            ('P(x) → [x <= a + 1]', "h1", "not a relation"),
            ('[x <= a] → [x <= a + 1]', 3, "no premise")):
        with pytest.raises(ProofError, match=why):
            Theorem('t', f, by_field_simp(asm=asm), symbols=R).verify()


@pytest.mark.parametrize("kw", [dict(integer=True), dict(real=True), {},
                                dict(integer=True, nonnegative=True)])
def test_sum_le_sum_index (kw):
    # The index of the subgoal is an integer, so a premise about the
    # integers i applies (it did not in 0.75.0-0.77.0).
    S = {'n': Symbol('n', integer=True), 'M': Symbol('M', real=True),
         'x': sp.Function('x', real=True), 'i': Symbol('i', **kw)}
    th = Theorem('t', '[n >= 1] ∧ (∀i. [1 <= i] ∧ [i <= n] → [x(i) <= M]) '
                 '→ [Sum(x(i), (i, 1, n)) <= Sum(M, (i, 1, n))]',
                 by_steps(by_rule(sums.sum_le_sum),
                          by_all(by_auto(arith=True))), symbols=S)
    assert th.verify()


def test_sums_indices_are_integers ():
    from sympy_matrix_tools.logic_tools import get_syms_prems_concl
    n = 0
    for th in sums:
        for p in get_syms_prems_concl(th.statement)[1]:
            vs = get_syms_prems_concl(p)[0]
            assert all(v.is_integer for v in vs), th.name
            n += len(vs)
    assert n >= 7
