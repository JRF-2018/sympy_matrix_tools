# -*- coding: utf-8 -*-
__version__ = '0.76.0' # Time-stamp: <2026-12-22T15:34:14Z>
"""Tests of by_sum_congr (Finset.sum_congr), the pack nats (induction
and iterates of a function) and what came with them (0.68.0)."""

import pytest
import sympy as sp
from sympy import Symbol, Function
from sympy_matrix_tools.fol import Theorem, ProofError, SAFE, by_auto, \
    by_steps, by_rewrite, by_have, by_linarith, by_induct, by_case, \
    by_linear_combination, by_positivity, by_all, by_rule
from sympy_matrix_tools.facts import sums, nats, by_sum_congr, \
    check_numerically
from sympy_matrix_tools.logic_parser import parse_formula
from sympy_matrix_tools.apply import Apply

R = {n: Symbol(n, real=True) for n in ('c', 'd', 'zb', 'a', 'x')}
R.update(z=Function('z', real=True), n=Symbol('n', integer=True),
         k=Symbol('k', integer=True))

COV = ('Sum((c*z(k) + d - (c*zb + d))*(z(k) - zb), (k, 1, n)) = '
       'c*Sum((z(k) - zb)**2, (k, 1, n))')


def test_sum_congr_equation ():
    th = Theorem('cov_sum', COV, by_sum_congr(by_linear_combination()),
                 symbols=R)
    assert th.verify()
    e = th.explain()
    assert "sum_congr" in e and "mul_sum" in e


def test_sum_congr_leaves_the_summands ():
    th = Theorem('cov_sum', COV,
                 by_steps(by_sum_congr(), by_linear_combination()),
                 symbols=R)
    assert th.verify()


def test_sum_le_sum_on_with_positivity ():
    cov = Theorem('cov_sum', COV, by_sum_congr(by_linear_combination()),
                  symbols=R)
    th = Theorem('thm2', '[n >= 0] ∧ [c >= 0] → [0 <= Sum((c*z(k) + d '
                 '- (c*zb + d))*(z(k) - zb), (k, 1, n))]',
                 by_steps(by_rewrite(cov), by_sum_congr(by_positivity())),
                 symbols=R)
    assert th.verify()
    assert "sum_le_sum_on" in th.explain()


def test_sum_congr_range_condition_remains ():
    # Without n >= 0, m <= n + 1 is left: SymPy's sums are not empty
    # for n < m - 1.
    th = Theorem('nb', '[c >= 0] → [0 <= c*Sum((z(k) - zb)**2, '
                 '(k, 1, n))]', by_sum_congr(by_positivity()), symbols=R)
    with pytest.raises(ProofError, match="1 <= n \\+ 1"):
        th.verify()


def test_sum_congr_different_ranges ():
    th = Theorem('w', 'Sum(z(k), (k, 1, n)) = Sum(z(k), (k, 0, n))',
                 by_sum_congr(), symbols=R)
    with pytest.raises(ProofError, match="different ranges"):
        th.verify()


@pytest.mark.parametrize("name", ["sum_congr", "sum_congr_on",
                                  "sum_le_sum_on"])
def test_new_sum_entries_numerically (name):
    bad, good = check_numerically(getattr(sums, name))
    assert not bad and good >= 10


def test_check_numerically_skips_false_premises ():
    # Without m <= n + 1, the checker finds counterexamples (before
    # 0.68.0, a false premise made the whole formula True).
    I = {'m': Symbol('m', integer=True), 'n': Symbol('n', integer=True)}
    th = Theorem('w', '∀f g m n. (∀i. [m <= i] ∧ [i <= n] → [f(i) <= '
                 'g(i)]) → [Sum(f(i), (i, m, n)) <= Sum(g(i), (i, m, n))]',
                 axiom=True, symbols=I)
    assert check_numerically(th)[0]


N = dict(R, n=Symbol('n', integer=True, nonnegative=True))
MONO = '(∀u v. [u <= v] → [T(u) <= T(v)])'


def _trap (above, name):
    # auto matches relations as written: write <= on both sides (a <=
    # T(a), not T(a) >= a) to use the monotonicity u <= v → ....
    le = (lambda l, r: '[%s <= %s]' % (r, l)) if above \
        else (lambda l, r: '[%s <= %s]' % (l, r))
    return Theorem(name, '%s ∧ %s ∧ %s → ∀n. %s'
                   % (MONO, le('T(a)', 'a'), le('x', 'a'),
                      le('iterate(T, n, x)', 'a')),
                   # The variable of the step is n, the one of nat_induct.
                   by_steps(by_induct(nats.nat_induct, "n",
                                      goals=["base", "step"]),
                            by_case("base", by_steps(
                                by_rewrite(nats.iterate_zero), by_auto())),
                            by_case("step", by_steps(
                                by_rewrite(nats.iterate_succ),
                                by_have(le('T(iterate(T, n, x))', 'T(a)'),
                                        by_auto()),
                                by_linarith()))),
                   symbols=N)


def test_trap_below_and_above ():
    for above, name in ((False, "trap_below"), (True, "trap_above")):
        th = _trap(above, name)
        assert th.verify()
        assert "iterate_succ" in th.explain()


def test_iterate_succ_apply ():
    th = nats.iterate_succ_apply
    assert th.verify()
    assert "nat_induct" in th.explain()


def test_function_variable_applied_and_bare ():
    # T(a) beside iterate(T, n, x): the same T (Apply), not SymPy's
    # function T.
    f = parse_formula('[T(a) <= a] ∧ [iterate(T, 0, x) <= a]')
    ts = f.atoms(Apply)
    assert ts and all(t.function == Symbol('T') for t in ts)
    g = parse_formula('f(a) = a')
    assert not g.atoms(Apply)


def test_auto_hint_for_free_rule ():
    ax = Theorem('ax', '∀x. P(x) ∧ Q(x) → ⊥', axiom=True)
    core = Theorem('core', 'P(a) ∧ Q(a) → ⊥', by_auto(ax))
    th = Theorem('t', '(∃y. P(y) ∧ Q(y)) → ⊥', by_auto(core, safe=SAFE))
    with pytest.raises(ProofError, match="free symbols a"):
        th.verify()
    core2 = Theorem('core2', '∀a. P(a) ∧ Q(a) → ⊥', axiom=True)
    assert Theorem('t2', '(∃y. P(y) ∧ Q(y)) → ⊥',
                   by_auto(core2, safe=SAFE)).verify()


def test_cited_fixed_points ():
    # Knaster–Tarski on [0, 1] by cited axioms (no lattice vocabulary).
    INTO = '(∀u. [0 <= u] ∧ [u <= 1] → [0 <= T(u)] ∧ [T(u) <= 1])'
    H = MONO + ' ∧ ' + INTO
    ax = lambda nm, s, c: Theorem(nm, s, axiom=True, cite=c)
    axs = [ax('map_lfp', '∀T. %s → T(lfp(T)) = lfp(T)' % H,
              'Mathlib: OrderHom.map_lfp'),
           ax('map_gfp', '∀T. %s → T(gfp(T)) = gfp(T)' % H,
              'Mathlib: OrderHom.map_gfp'),
           ax('lfp_le_fixed', '∀T y. %s ∧ T(y) = y → [lfp(T) <= y]' % H,
              'Mathlib: OrderHom.lfp_le_fixed'),
           ax('le_gfp', '∀T y. %s ∧ T(y) = y → [y <= gfp(T)]' % H,
              'Mathlib: OrderHom.le_gfp')]
    th = Theorem('tarski', '%s → T(lfp(T)) = lfp(T) ∧ T(gfp(T)) = gfp(T) '
                 '∧ (∀y. T(y) = y → [lfp(T) <= y] ∧ [y <= gfp(T)])' % H,
                 # auto for each subgoal (on the whole, it searches long).
                 by_all(by_auto(*axs), close=True))
    assert th.verify()
    assert "OrderHom.map_lfp" in th.explain()


def test_function_variable_bare_and_applied_in_a_rule ():
    # ∀T. with M(T) and T(y) under ∀y: λu. ?T(u, y) for the bare T
    # (before 0.68.0, ?T(y), of another arity, and the rule failed).
    ax = Theorem('a', '∀T y. M(T) ∧ T(y) = y → [lfp(T) <= y]', axiom=True)
    g = 'M(T) → (∀y. T(y) = y → [lfp(T) <= y])'
    assert Theorem('t', g, by_auto(ax)).verify()
    th = Theorem('t2', g, by_rule(ax))
    with pytest.raises(ProofError) as e:
        th.verify()
    assert "⊢ M(T)" in str(e.value)       # η-reduced, not M(λu. T(u))


def test_function_in_symbols_written_bare ():
    # T = Function("T") in symbols cannot be an argument (0.71.1): a
    # clear error that says to leave T out of symbols.
    from sympy_matrix_tools.logic_parser import FormulaSyntaxError
    from sympy_matrix_tools.facts import iterate
    with pytest.raises(FormulaSyntaxError, match="leave T out of symbols"):
        parse_formula("∀n x. iterate(T, n, x) = T(x)",
                      symbols={"T": Function("T", real=True),
                               "iterate": iterate})
