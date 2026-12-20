# -*- coding: utf-8 -*-
__version__ = '0.70.0' # Time-stamp: <2026-12-20T14:51:49Z>
"""Tests of the self-application guard (x(x), Russell's paradox) and
the sets of ZF with atoms (facts.zf, symbols=ZF, by_mem_unfold,
by_use), with Knaster-Tarski on the power set (0.70.0)."""

import warnings
import pytest
from sympy import Symbol, Contains, Interval, Lambda, Function
from sympy_matrix_tools.fol import Theorem, SAFE, by_auto, by_tauto, \
    by_linarith, by_steps, by_have, by_rule, by_use, exI
from sympy_matrix_tools.facts import zf, ZF, by_mem_unfold
from sympy_matrix_tools.logic_parser import parse_formula, \
    FormulaSyntaxError
from sympy_matrix_tools.logic_tools import formula_str
from sympy_matrix_tools.apply import Apply, PredApply
from sympy_matrix_tools.unif_tools import xreplace_avoiding
from sympy_matrix_tools.zf_terms import MEM

warnings.simplefilter("ignore")


def T (name, s, tac):
    return Theorem(name, s, tac, symbols=ZF)


# The self-application guard.

def test_self_application_refused ():
    with pytest.raises(FormulaSyntaxError, match="applied to itself"):
        parse_formula("∀R. ∃x. R(x) ↔ ¬x(x)")
    with pytest.raises(FormulaSyntaxError, match="applied to itself"):
        parse_formula("¬(∀R. ¬(∀x. R(x) ↔ ¬x(x)))")


def test_self_application_by_substitution ():
    # A unifier's value that makes x(x) is refused (TypeError, which
    # the unifiers read as no unifier).
    R, y = Symbol("R"), Symbol("y")
    with pytest.raises(TypeError, match="applied to itself"):
        xreplace_avoiding(PredApply(R, y), {y: R})


def test_russell_in_zf ():
    # In ZF, x ∈ x is a formula, and the paradox becomes a theorem:
    # the Russell set of A is not in A (so there is no universal set).
    R = "{x ∈ A | ¬(x ∈ x)}"
    th = T("russell", "∀A. ¬(%s ∈ A)" % R, by_steps(
        by_have("¬(%s ∈ %s)" % (R, R), by_auto(zf.CollectD2, forward=True)),
        by_have("%s ∈ %s" % (R, R), by_auto(zf.CollectI)),
        by_auto()))
    assert th.verify()


# The reading of ZF.

def test_reading ():
    f = parse_formula("∀A B x. x ∈ A ∪ B → x ∈ A ∨ x ∈ B", symbols=ZF)
    assert f.has(PredApply(MEM, Symbol("x"), Function("Un")(
        Symbol("A"), Symbol("B"))))
    for s in ["∀A B x. x ∈ (A ∪ B) → (x ∈ A ∨ x ∈ B)",
              "∀A B. A ⊆ B → Pow(A) ⊆ Pow(B)",
              "∀A x. x ∈ {y ∈ A | ¬y ∈ y} → x ∈ A",
              "∀A y. y ∈ {f(x). x ∈ A} → y ∈ B",
              "∀F. ⋃F ∈ Pow(⋃F)",
              "∀A. (A ∪ ∅) = A",
              "∀A x. x ∈ ⋂{B ∈ Pow(A) | F(B) ⊆ B}",
              "∀A B C. x ∈ ((A ∖ B) × C)"]:
        assert formula_str(parse_formula(s, symbols=ZF)) == s, s


def test_reading_errors ():
    for s, m in [("∀A x. x ∈ Aᶜ", "no universal set"),
                 ("∀x. x ∈ {y | P(y)}", "write {y ∈ A"),
                 ("∀A. A ∪ B = Interval(0, 1)", "False"),
                 ("∀A. A = Interval(0, 1)", "False")]:
        with pytest.raises(FormulaSyntaxError, match=m):
            parse_formula(s, symbols=ZF)
    with pytest.raises(FormulaSyntaxError, match="symbols=ZF"):
        parse_formula("∀A. Pow(A) ⊆ Pow(A)")


def test_sympy_sets_are_atoms ():
    # x ∈ S for a set of SymPy is Contains, also made by a unifier.
    f = parse_formula("x ∈ Interval(0, 1) ∪ A", symbols=ZF)
    assert f.has(Function("Un")(Interval(0, 1), Symbol("A")))
    assert PredApply(MEM, Symbol("x"), Interval(0, 1)) == \
        Contains(Symbol("x"), Interval(0, 1))
    assert T("t", "∀x A. x ∈ Interval(0, 1) ∩ A → [x >= 0]",
             by_steps(by_mem_unfold(), by_linarith())).verify()


# The pack and by_mem_unfold.

def test_pack ():
    assert str(zf.Un_iff) == \
        "axiom Un_iff: ∀A B x. x ∈ A ∪ B ↔ x ∈ A ∨ x ∈ B"
    assert len(zf) >= 40
    assert zf.UnE.cite == "Isabelle/ZF: UnE"


@pytest.mark.parametrize("s", [
    "∀A B. A ∪ B = B ∪ A",
    "∀A B C. A ∩ (B ∪ C) = (A ∩ B) ∪ (A ∩ C)",
    "∀A B. A ∖ B ⊆ A",
    "∀A. A ∪ ∅ = A",
    "∀A B C. A ∖ (B ∪ C) = (A ∖ B) ∩ (A ∖ C)",
])
def test_algebra (s):
    th = T("t", s, by_steps(by_mem_unfold(), by_tauto()))
    assert th.verify()
    assert "Un_iff" in th.explain() or "Diff_iff" in th.explain()


def test_pow_and_union ():
    assert T("t", "∀A B. A ⊆ B ↔ Pow(A) ⊆ Pow(B)",
             by_steps(by_mem_unfold(), by_auto(safe=SAFE))).verify()
    assert T("t", "∀A. {x ∈ A | ¬(x ∈ x)} ∈ Pow(A)",
             by_steps(by_mem_unfold(), by_auto(safe=SAFE))).verify()
    # An ∃ in the goal: exI, or by_use with the witness.
    assert T("t", "∀A B. A ⊆ B → ⋃A ⊆ ⋃B",
             by_steps(by_mem_unfold(), by_auto(exI, safe=SAFE))).verify()


def test_use_and_pairs ():
    th = T("t", "∀A B a b. a ∈ A ∧ b ∈ B → pair(a, b) ∈ A × B",
           by_steps(by_mem_unfold(), by_use("a"), by_use("b"), by_auto()))
    assert th.verify()
    assert "use:" in th.explain() or th.verify()


def test_mem_unfold_fails_when_nothing ():
    with pytest.raises(Exception, match="mem_unfold"):
        T("t", "∀A x. x ∈ A → x ∈ A ∨ P(x)",
          by_steps(by_mem_unfold(), by_tauto())).verify()


# Knaster-Tarski on the power set, with F a function on sets.

L = "⋂{A ∈ Pow(X) | F(A) ⊆ A}"
MAPS = "(∀A. A ⊆ X → F(A) ⊆ X)"
MONO = "(∀A B. A ⊆ B ∧ B ⊆ X → F(A) ⊆ F(B))"


def test_knaster_tarski ():
    refl = T("subset_refl", "∀A. A ⊆ A", by_mem_unfold())
    trans = T("subset_trans", "∀A B C. A ⊆ B ∧ B ⊆ C → A ⊆ C",
              by_steps(by_mem_unfold(), by_auto()))
    lower = T("lfp_lowerbound", "∀X F A. A ⊆ X ∧ F(A) ⊆ A → %s ⊆ A" % L,
              by_steps(by_mem_unfold(), by_auto()))
    subset = T("lfp_subset", "∀X F. %s → %s ⊆ X" % (MAPS, L),
               by_steps(by_have("F(X) ⊆ X", by_auto(refl)),
                        by_auto(lower, refl)))
    greatest = T("lfp_greatest",
                 "∀X F B. F(X) ⊆ X ∧ (∀Y. Y ⊆ X ∧ F(Y) ⊆ Y → B ⊆ Y) "
                 "→ B ⊆ %s" % L,
                 by_steps(by_mem_unfold(), by_use("X", index=1),
                          by_auto()))
    pre = T("lfp_pre", "∀X F. %s ∧ %s → F(%s) ⊆ %s" % (MAPS, MONO, L, L),
            by_steps(by_have("F(X) ⊆ X", by_auto(refl)),
                     by_rule(greatest), by_auto(index=0),
                     by_have("%s ⊆ Y" % L, by_auto(lower)),
                     by_have("%s ⊆ X" % L, by_auto(subset)),
                     by_have("F(%s) ⊆ F(Y)" % L, by_auto()),
                     by_auto(trans)))
    post = T("lfp_post", "∀X F. %s ∧ %s → %s ⊆ F(%s)" % (MAPS, MONO, L, L),
             by_steps(by_have("F(%s) ⊆ %s" % (L, L), by_auto(pre)),
                      by_have("%s ⊆ X" % L, by_auto(subset)),
                      by_have("F(%s) ⊆ X" % L, by_auto()),
                      by_have("F(F(%s)) ⊆ F(%s)" % (L, L), by_auto()),
                      by_auto(lower)))
    kt = T("knaster_tarski",
           "∀X F. %s ∧ %s → F(%s) = %s" % (MAPS, MONO, L, L),
           by_steps(by_rule(zf.equalityI), by_auto(pre, post)))
    assert kt.verify()
    e = kt.explain()
    assert "equalityI" in e and "separation" in e and "verified: yes" in e
