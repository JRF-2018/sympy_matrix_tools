# -*- coding: utf-8 -*-
__version__ = '0.71.0' # Time-stamp: <2026-12-20T15:08:34Z>
"""Tests of the sets of numbers of SymPy (S.Naturals0, S.Integers,
Range, finite sets) in by_linarith and by_omega, and their inclusions
in the packs sets and zf (0.71.0)."""

import warnings
import pytest
from sympy_matrix_tools.fol import Theorem, ProofError, by_auto, \
    by_linarith, by_omega, by_steps, by_have
from sympy_matrix_tools.facts import sets, zf, ZF, by_mem_unfold, \
    check_numerically

warnings.simplefilter("ignore")


@pytest.mark.parametrize("s, tac", [
    ("∀x. x ∈ S.Naturals0 → [x >= 0]", by_linarith()),
    ("∀x. x ∈ S.Naturals → [x > 0]", by_linarith()),
    ("∀n. n ∈ Range(0, 5) → [n <= 4]", by_linarith()),
    ("∀n. n ∈ {1, 3} → [n >= 1]", by_linarith()),
    ("∀n. n ∈ S.Integers ∧ [n > 0] → [n >= 1]", by_omega()),
    ("∀n. n ∈ S.Naturals0 ∧ [n < 1] → n = 0", by_omega()),
    ("∀n. n ∈ Range(0, 5) ∧ [n > 3] → n = 4", by_omega()),
    ("∀n. n ∈ {0, 1} ∧ [n > 0] → n = 1", by_omega()),
    # Conclusions x ∈ S.
    ("∀n. n ∈ S.Integers ∧ [n >= 0] → n ∈ S.Naturals0", by_omega()),
    ("∀n. n ∈ S.Naturals0 → n ∈ S.Integers", by_omega()),
    ("∀n. n ∈ Range(0, 10) ∧ [n >= 3] ∧ [n <= 5] → n ∈ {3, 4, 5}",
     by_omega()),
])
def test_proved (s, tac):
    assert Theorem("t", s, tac).verify()


@pytest.mark.parametrize("s", [
    "∀n. n ∈ S.Integers ∧ [n >= 3] ∧ [n <= 5] → n ∈ {3, 5}",
    "∀n. n ∈ S.Integers ∧ [n >= 0] ∧ [n <= 4] → n ∈ Range(0, 5, 2)",
    "∀x. [x >= 0] → x ∈ S.Naturals0",
    "∀x. [x > 0] → [x >= 1]",
])
def test_not_proved (s):
    with pytest.raises(ProofError):
        Theorem("t", s, by_omega()).verify()


def test_explain_integers ():
    th = Theorem("t", "∀n. n ∈ S.Integers ∧ [n > 0] → [n >= 1]",
                 by_omega())
    assert th.verify()
    assert "integers by the premises: n" in th.explain()


def test_pack_sets ():
    for n in ["mem_nat0_of_mem_nat", "mem_int_of_mem_nat0",
              "mem_nat0_of_int_nonneg", "mem_nat_of_int_pos",
              "mem_rat_of_mem_int", "mem_real_of_mem_rat",
              "mem_real_of_mem_int"]:
        th = getattr(sets, n)
        assert th.cite
        bad, n_checked = check_numerically(th)
        assert not bad
    assert Theorem("t", "∀x. x ∈ S.Naturals → x ∈ S.Reals", by_auto(
        sets.mem_nat0_of_mem_nat, sets.mem_int_of_mem_nat0,
        sets.mem_real_of_mem_int)).verify()


def test_zf ():
    assert str(zf.Nat0_subset_Int) == \
        "theorem Nat0_subset_Int: S.Naturals0 ⊆ S.Integers"
    T = lambda s, tac: Theorem("t", s, tac, symbols=ZF)
    assert T("∀A x. A ∈ Pow(S.Naturals0) ∧ x ∈ A → [x >= 0]", by_steps(
        by_mem_unfold(), by_have("x ∈ S.Naturals0", by_auto()),
        by_linarith())).verify()
    assert T("∀x. x ∈ {n ∈ S.Naturals0 | [n < 2]} → x ∈ {0, 1}",
             by_steps(by_mem_unfold(), by_omega())).verify()
    assert T("∀A. A ⊆ S.Naturals0 → A ⊆ S.Integers",
             by_steps(by_mem_unfold(),
                      by_auto(sets.mem_int_of_mem_nat0))).verify()
