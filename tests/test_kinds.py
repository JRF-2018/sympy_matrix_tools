# -*- coding: utf-8 -*-
__version__ = '0.75.0' # Time-stamp: <2026-12-22T14:53:51Z>
"""Tests of the kinds of variables (0.75.0): a theorem about the natural
numbers (Symbol("n", integer=True, nonnegative=True)) is used only for
terms known to be so, by their assumptions or by a premise x ∈
S.Naturals0 (also as mem of ZF)."""

import pytest
from sympy import Symbol, Rational, Range
from sympy_matrix_tools.fol import Theorem, ProofError, SAFE, by_auto, \
    by_have, by_induct, by_linarith, by_rewrite, by_rewrite_asm, by_safe, \
    by_steps, by_tauto, by_use, disjI1, exI
from sympy_matrix_tools.facts import nats
from sympy_matrix_tools.facts.zf_facts import ZF, by_mem_unfold

K = dict(n=Symbol('n', integer=True, nonnegative=True),
         i=Symbol('i', integer=True), x=Symbol('x', real=True),
         p=Symbol('p', positive=True), w=Symbol('w'), Range=Range)


def ax (name, st):
    return Theorem(name, st, axiom=True, symbols=K)


P_n, f_n = ax('P_n', '∀n. P(n)'), ax('f_n', '∀n. f(n) = 0')
P_p, f_p = ax('P_p', '∀p. P(p)'), ax('f_p', '∀p. f(p) = 0')


def ind (v):
    return by_steps(by_induct(nats.nat_induct, v), by_auto())


def proves (st, tac, sy=K):
    assert Theorem('t', st, tac, symbols=sy).verify()


def fails (st, tac, sy=K):
    with pytest.raises(ProofError) as e:
        Theorem('t', st, tac, symbols=sy).verify()
    return str(e.value)


STEP = 'P(0) ∧ (∀{0}. P({0}) → P({0} + 1)) → '


def test_induction_is_on_natural_numbers ():
    proves(STEP.format('n') + '(∀n. P(n))', ind('n'))
    for v in 'xwi':
        s = fails(STEP.format(v) + '(∀%s. P(%s))' % (v, v), ind(v))
        assert "S.Naturals0" in s
        # ... or on the elements of ℕ.
        proves(STEP.format(v) + '(∀{0}. {0} ∈ S.Naturals0 → P({0}))'
               .format(v), ind(v))
    fails(STEP.format('w') + '(∀w. w ∈ S.Integers → P(w))', ind('w'))
    # It proved ⊥ from true premises (P: to be a natural number).
    fails('P(0) ∧ (∀x. P(x) → P(x + 1)) ∧ ¬P(1/2) → ⊥',
          by_steps(by_have('∀x. P(x)', ind('x')), by_auto()))


def test_induction_in_zf ():
    closed = '∀A. 0 ∈ A ∧ (∀w. w ∈ A → w + 1 ∈ A) → '
    proves(closed + '(∀w. w ∈ S.Naturals0 → w ∈ A)', ind('w'), ZF)
    proves(closed + 'S.Naturals0 ⊆ A', by_steps(
        by_mem_unfold(), by_induct(nats.nat_induct, 'x'), by_auto()), ZF)
    proves('∀A. 0 ∈ A ∧ (∀w. w ∈ S.Naturals0 ∧ w ∈ A → w + 1 ∈ A) → '
           '(∀w. w ∈ S.Naturals0 → w ∈ A)', ind('w'), ZF)
    fails(closed + '(∀w. w ∈ S.Integers → w ∈ A)', ind('w'), ZF)
    # The premise may be made on the way.
    proves('∀A. A ⊆ S.Naturals0 → (∀w. w ∈ A → P(w))', by_steps(
        by_mem_unfold(), by_have('w ∈ S.Naturals0', by_auto()),
        by_auto(P_n)), ZF)
    fails('∀A w. w ∈ A → P(w)', by_auto(P_n), ZF)


def test_use_of_a_theorem ():
    for v in 'xwi':
        fails('∀%s. P(%s)' % (v, v), by_auto(P_n))
        fails('P(%s)' % v, by_auto(P_n))
        fails('f(%s) = 0' % v, by_rewrite(f_n))
        fails('(∀n. P(n)) → (∀%s. P(%s))' % (v, v), by_auto())
        fails('(∀n. f(n) = 0) → f(%s) = 0' % v, by_rewrite_asm(0))
        proves('∀{0}. {0} ∈ S.Naturals0 → P({0})'.format(v), by_auto(P_n))
        proves('∀{0}. {0} ∈ S.Naturals0 → f({0}) = 0'.format(v),
               by_rewrite(f_n))
    proves('(∀n. P(n)) ∧ x ∈ S.Naturals0 → P(x)', by_auto())
    fails('∀x w. w ∈ S.Naturals0 → P(x)', by_auto(P_n))
    # Through a step that leaves a metavariable.
    fails('∀w. Q(w)', by_auto(P_n, ax('PQ', '∀w. P(w) → Q(w)')))


def test_kinds_from_premises ():
    for s in ('x ∈ S.Naturals0 → P(x + 1)', 'x ∈ S.Naturals → P(x - 1)',
              'x ∈ {0, 3} → P(x)', 'x ∈ Range(0, 5) → P(x)',
              'x ∈ S.Integers ∧ [x >= 0] → P(x)'):
        proves('∀x. ' + s, by_auto(P_n))
    for s in ('x ∈ S.Naturals0 → P(x - 1)', 'x ∈ {0, 1/2} → P(x)',
              'x ∈ Range(-1, 5) → P(x)', '[x >= 0] → P(x)',
              'x ∈ S.Integers → P(x)'):
        fails('∀x. ' + s, by_auto(P_n))
    proves('∀x. [x > 0] → P(x)', by_auto(P_p))
    proves('∀x. [x > 0] → f(x) = 0', by_rewrite(f_p))
    fails('∀x. [x >= 0] → P(x)', by_auto(P_p))
    st = '∀x. (∀n. [g(n) <= 1]) ∧ x ∈ %s → [g(x) <= 1]'
    proves(st % 'S.Naturals0', by_linarith(inst=True))
    fails(st % 'S.Integers', by_linarith(inst=True))


def test_exists ():
    proves('P(2) → (∃n. P(n))', by_auto(exI))
    proves('P(2) → (∃n. P(n))', by_steps(by_use('2'), by_auto()))
    proves('P(w) ∧ w ∈ S.Naturals0 → (∃n. P(n))', by_auto(exI))
    proves('P(w) ∧ w ∈ S.Naturals0 → (∃n. P(n))',
           by_steps(by_use('w'), by_auto()))
    proves('(∃n. P(n)) → (∃w. P(w))', by_auto(exI, safe=SAFE))
    # The witness taken out is a natural number.
    proves('(∃n. P(n)) ∧ (∀n. P(n) → R0) → R0', by_auto(safe=SAFE))
    proves('(∃n. P(n)) → (∃n. P(n) ∨ Q(n))',
           by_auto(exI, disjI1, safe=SAFE))
    for v in ('1/2', 'w'):
        fails('P(%s) → (∃n. P(n))' % v, by_auto(exI))
        fails('P(%s) → (∃n. P(n))' % v, by_steps(by_use(v), by_auto()))
    fails('(∃x. P(x)) → (∃n. P(n))', by_auto(exI, safe=SAFE))
    fails('(∃x. P(x)) → (∃n. P(n))', by_safe())


def test_quantifiers_of_two_kinds_differ ():
    st = '((∀x. P(x)) → R0) ∧ (∀n. P(n)) → R0'
    for tac in (by_auto(), by_safe(), by_tauto()):
        fails(st, tac)
    fails('((∀x. P(x)) → [w > 0]) ∧ (∀n. P(n)) → [w > 0]',
          by_linarith(inst=True))


def test_instance ():
    n, x = K['n'], K['x']
    assert str(P_n.instance(n=n + 1)).endswith('∀n. P(n + 1)')
    # What is not known becomes a premise.
    i = P_n.instance(n=x)
    assert 'Contains(x, Naturals0) → P(x)' in str(i)
    proves('∀x. x ∈ S.Naturals0 → P(x)', by_auto(i))
    fails('∀x. P(x)', by_auto(i))
    assert '[x > 0] → P(x)' in str(P_p.instance(p=x)).replace(
        'x > 0 →', '[x > 0] →')
    for v in (Rational(1, 2), -1):
        with pytest.raises(ValueError):
            P_n.instance(n=v)
