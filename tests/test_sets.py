# -*- coding: utf-8 -*-
__version__ = '0.69.0' # Time-stamp: <2026-12-20T13:36:33Z>
"""Tests of the sets read in membership (x ∈ A ∪ B is A(x) ∨ B(x)),
by_tauto, the pack sets, and intervals in by_linarith (0.69.0)."""

import warnings
import pytest
import sympy as sp
from sympy import Symbol, Contains, Interval
from sympy_matrix_tools.fol import Theorem, ProofError, SAFE, by_auto, \
    by_tauto, by_linarith, by_steps, by_have
from sympy_matrix_tools.facts import sets, check_numerically
from sympy_matrix_tools.logic_parser import parse_formula
from sympy_matrix_tools.logic_tools import formula_str
from sympy_matrix_tools.apply import PredApply

R = {v: Symbol(v, real=True) for v in "abxy"}


def test_reading_in_membership ():
    assert formula_str(parse_formula("∀A B x. x ∈ A ∩ B → x ∈ A")) == \
        "∀A B x. (A(x) ∧ B(x)) → A(x)"
    f = parse_formula("∀A B C. A ⊆ B ∧ B ⊆ C → A ⊆ C")
    assert formula_str(f) == "∀A B C. ((∀x. A(x) → B(x)) ∧ " \
        "(∀x. B(x) → C(x))) → (∀x. A(x) → C(x))"
    f = parse_formula("∀f B. image(f, preimage(f, B)) ⊆ B")
    assert "∃" in formula_str(f) and "B(f(" in formula_str(f)
    f = parse_formula("∀A x. x ∈ {y ∈ A | [y > 0]} → x ∈ A")
    assert formula_str(f) == "∀A x. (A(x) ∧ x > 0) → A(x)"
    f = parse_formula("∀A B x. x ∈ A ∖ ∅ → x ∈ B ∩ univ")
    assert formula_str(f) == "∀A B x. A(x) → B(x)"


def test_sympy_sets_stay_contains ():
    f = parse_formula("x ∈ {0, 1} → [x >= 0]")
    assert f.atoms(Contains) and not f.atoms(PredApply)
    f = parse_formula("x ∈ Interval(0, 1) ∪ A")
    assert f.atoms(Contains) and f.atoms(PredApply)


@pytest.mark.parametrize("s", [
    "∀A B. (A ∪ B)ᶜ = Aᶜ ∩ Bᶜ", "∀A B. (A ∩ B)ᶜ = Aᶜ ∪ Bᶜ",
    "∀A B C. A ∩ (B ∪ C) = (A ∩ B) ∪ (A ∩ C)", "∀A. A ∪ ∅ = A",
    "∀A B. Aᶜᶜ ∖ B = A ∩ Bᶜ",
    "∀f A B. preimage(f, A ∩ B) = preimage(f, A) ∩ preimage(f, B)"])
def test_tauto_algebra_of_sets (s):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        th = Theorem("t", s, by_tauto())
        assert th.verify()


def test_tauto_fails_on_non_tautology ():
    th = Theorem("t", "∀A B. A ∪ B = A", by_tauto())
    # A ↔ is two subgoals: the one that is not a tautology remains.
    with pytest.raises(ProofError, match="subgoal remains"):
        th.verify()
    th = Theorem("t", "∀A B x. x ∈ A ∪ B → x ∈ A", by_tauto())
    with pytest.raises(ProofError, match="not a propositional tautology"):
        th.verify()
    # A ∀ premise is an atom: transitivity is not propositional.
    th = Theorem("t", "∀A B C. A ⊆ B ∧ B ⊆ C → A ⊆ C", by_tauto())
    with pytest.raises(ProofError):
        th.verify()


def test_pack_lemmas_in_use ():
    th = Theorem("t", "∀A B C D. A ⊆ B ∧ B ⊆ C ∧ C ⊆ D → A ⊆ D",
                 by_auto(sets.subset_trans))
    assert th.verify()
    th = Theorem("t2", "∀f A B. A ⊆ B → image(f, A) ⊆ image(f, B ∪ A)",
                 by_auto(sets.image_subset, sets.subset_trans,
                         sets.subset_union_left))
    assert th.verify()
    # With safe=SAFE: image_subset has no elimination form (its premise
    # has an ∃; before 0.69.0, by_auto failed on it).
    th = Theorem("t3", "∀f A B. A ⊆ B → image(f, A) ⊆ image(f, B)",
                 by_auto(sets.image_subset, safe=SAFE))
    assert th.verify()


@pytest.mark.parametrize("name", ["mem_Icc_of", "mem_Ico_of",
                                  "mem_Ioc_of", "mem_Ioo_of"])
def test_interval_entries_numerically (name):
    bad, good = check_numerically(getattr(sets, name))
    assert not bad and good >= 10


def test_wrong_interval_entry_is_found ():
    th = Theorem("w", "∀a b x. [a <= x] → x ∈ Interval(a, b)",
                 axiom=True, symbols=R)
    assert check_numerically(th)[0]


def test_linarith_reads_intervals ():
    th = Theorem("t", "x ∈ Interval(0, 1) ∧ y ∈ Interval(0, 1) → "
                 "[x + y <= 2]", by_linarith(), symbols=R)
    assert th.verify()
    assert Theorem("t", "x ∈ Interval.open(a, b) → [a < b]",
                   by_linarith(), symbols=R).verify()
    assert Theorem("t", "x ∈ Interval(0, 1) → [x*(1 - x) >= 0]",
                   by_linarith(products=True), symbols=R).verify()
    with pytest.raises(ProofError):
        Theorem("t", "x ∈ Interval(0, 1) → [x > 1]", by_linarith(),
                symbols=R).verify()


def test_interval_conclusion ():
    th = Theorem("t", "[0 <= x] ∧ [x <= 1] → x**2 ∈ Interval(0, 1)",
                 by_auto(sets.mem_Icc_of), symbols=R)
    with pytest.raises(ProofError):
        th.verify()          # x**2 <= 1 is not a premise
    th = Theorem("t", "[0 <= x] ∧ [x <= 1] → x ∈ Interval(0, 1)",
                 by_auto(sets.mem_Icc_of), symbols=R)
    assert th.verify()
