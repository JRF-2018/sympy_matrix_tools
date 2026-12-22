# -*- coding: utf-8 -*-
__version__ = '0.77.0' # Time-stamp: <2026-12-22T16:57:37Z>
"""Tests of a Theorem given as cite=, a fact stated again and checked
both ways (0.77.0; same_as= in 0.76.0), and of the advice of by_auto
about free symbols (0.76.0)."""

import pytest
from sympy import Symbol, symbols
from sympy_matrix_tools.fol import Theorem, ProofError, SAFE, by_auto, \
    by_cas, by_induct, by_linarith, by_rewrite, by_rewrite_asm, by_steps, \
    botE, ccontr
from sympy_matrix_tools.facts import nats, reals

K = {"k": Symbol("k", integer=True, nonnegative=True)}
IND = "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)"
R = dict(zip("strc", symbols("s t r c", real=True)))


def differs (st, lib, sy, **kw):
    with pytest.raises(ProofError) as e:
        Theorem("mine", st, cite=lib, symbols=sy, **kw)
    s = str(e.value)
    assert "could not be shown to be the same" in s
    return s


def test_same_as_a_fact_of_a_pack ():
    own = Theorem("nat_induct", IND, cite=nats.nat_induct, symbols=K)
    assert own.kind == "theorem" and own.is_verified()
    s = own.explain()
    assert "restates: nats.nat_induct (checked both ways)" in s
    assert "cited: nat_induct [" in s and "axioms:" not in s
    a = Theorem("a", "P(0)", axiom=True)
    b = Theorem("b", "∀k. P(k) → P(k + 1)", axiom=True, symbols=K)
    th = Theorem("all", "∀k. P(k)",
                 by_steps(by_induct(own, "k"), by_auto(a, b)), symbols=K)
    assert th.verify()
    s = th.explain()
    assert "cited: nat_induct [" in s and "theorems:" not in s
    # Under another name it is shown.
    ind = Theorem("ind", IND, cite=nats.nat_induct, symbols=K)
    th = Theorem("all", "∀k. P(k)",
                 by_steps(by_induct(ind, "k"), by_auto(a, b)), symbols=K)
    assert th.verify()
    assert "theorems: ind (restates nats.nat_induct)" in th.explain()


def test_what_differs ():
    s = differs("∀Phi k. (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
                nats.nat_induct, K)
    assert "it may say more" in s
    for v in (Symbol("k", real=True), Symbol("k")):
        s = differs(IND, nats.nat_induct, {"k": v})
        assert "differ in kind: no assumptions here" in s
    s = differs("∀s t. [s <= t] ∧ [t <= s] ∧ P(s) → s = t",
                Theorem("anti", "∀s t. [s <= t] ∧ [t <= s] → s = t",
                        axiom=True, symbols=R), R)
    assert "it may say less" in s
    differs("∀s t. [s <= t] → [s <= t + 1]", reals.le_trans, R)


def test_direction_of_inequalities ():
    for st in ("∀s t r. [s <= t] ∧ [t <= r] → [s <= r]",
               "∀s t r. [s >= t] ∧ [t >= r] → [s >= r]",
               # ... and the order of the premises.
               "∀s t r. [t <= r] ∧ [s <= t] → [s <= r]",
               "∀s t r. [t >= s] ∧ [t <= r] → [s <= r]"):
        assert Theorem("tr", st, cite=reals.le_trans,
                       symbols=R).is_verified()
    differs("∀s t r. [s >= t] ∧ [t >= r] → [s <= r]", reals.le_trans, R)
    differs("∀s t r. [s > t] ∧ [t >= r] → [s >= r]", reals.le_trans, R)


def test_given_proofs ():
    lib = Theorem("lib", "∀s t. [s < t] → [0 < t - s]", axiom=True,
                  symbols=R)
    st = "∀s t. [2*s < 2*t] → [0 < t - s]"
    lt = Theorem("half", "∀s t. [2*s < 2*t] → [s < t]", by_linarith(),
                 symbols=R)
    dbl = Theorem("double", "∀s t. [s < t] → [2*s < 2*t]", by_linarith(),
                  symbols=R)
    th = Theorem("mine", st, by_auto(lib, lt), cite=lib, symbols=R,
                 converse=lambda mine: by_auto(mine, dbl))
    assert th.is_verified() and lib in th.uses and dbl not in th.uses
    # The converse may not rest on the fact itself, nor on a
    # restatement of it.
    for u in (lib, th):
        with pytest.raises(ValueError, match="itself"):
            Theorem("mine", st, by_auto(lib, lt), cite=lib, symbols=R,
                    converse=lambda mine: by_auto(u))
    s = differs(st, lib, R, proof=by_auto(botE),
                converse=lambda mine: by_auto(botE))
    assert "proof=:" in s and "converse=:" in s


def test_wrong_use ():
    with pytest.raises(ValueError, match="axiom=True"):
        Theorem("m", IND, axiom=True, cite=nats.nat_induct, symbols=K)
    # A wrong statement does not get a source as an axiom.
    with pytest.raises(ValueError, match="axiom=True"):
        Theorem("m", "∀Phi k. (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
                axiom=True, cite=nats.nat_induct, symbols=K)
    with pytest.raises(TypeError):
        Theorem("m", IND, axiom=True, cite=3, symbols=K)
    # A string is a source, which nothing checks.
    assert Theorem("m", IND, axiom=True, cite="Lean: Nat.rec",
                   symbols=K).kind == "axiom"
    with pytest.raises(ValueError, match="converse"):
        Theorem("m", IND, axiom=True, converse=by_auto, symbols=K)


def hint (st, tac, **kw):
    with pytest.raises(ProofError) as e:
        Theorem("t", st, tac, **kw).verify()
    return "free symbols" in str(e.value)


def test_no_advice_about_constants ():
    # ⊥, the unit e of a group, a predicate that an axiom defines.
    assert not hint("(A → B) → (B → A)", by_auto(ccontr, botE,
                                                 max_nodes=100))
    id_l = Theorem("id_l", "∀a. m(e, a) = a", axiom=True)
    alone = Theorem("alone", "P(a) ∧ Q(a) → ⊥", axiom=True)
    assert not hint("∀a b. m(a, b) = m(b, a)", by_auto(id_l))
    assert not hint("(∃y. P(y) ∧ Q(y)) → ⊥", by_auto(alone, safe=SAFE))
    # A lemma about e, proved from its axiom.
    idee = Theorem("idee", "m(e, e) = e", by_auto(id_l))
    assert idee.verify()
    assert not hint("∀a b. m(a, b) = m(b, a)", by_auto(idee))
    # A lemma about a predicate.
    lem = Theorem("lem", "∀x. psd(x) ∧ R(x) → psd(x) ∨ R(x)", by_auto())
    assert not hint("∀x. T(x)", by_auto(lem))
