# -*- coding: utf-8 -*-
"""Induction on the natural numbers, and iterates of a function.

The natural numbers are Symbol("n", integer=True, nonnegative=True)
(ℕ of Lean); a goal's variable must have these assumptions for
nat_induct to apply.  iterate(T, n, x) is T applied n times to x (T^[n]
x of Lean, Function.iterate): SymPy has no notation for it, so it is an
undefined function with the axioms iterate_zero and iterate_succ.

>>> from sympy_matrix_tools.facts import nats
>>> nats.iterate_succ
axiom iterate_succ: ∀T n x. iterate(T, n + 1, x) = T(iterate(T, n, x))
"""

__version__ = '0.68.0' # Time-stamp: <2026-12-20T13:07:23Z>

from sympy import Symbol, Function
from . import Pack

nats = Pack("nats")

iterate = Function("iterate")

_NAT = {k: Symbol(k, integer=True, nonnegative=True)
        for k in ("n", "m", "k")}


def _A (name, statement, cite, tags=()):
    return nats.axiom(name, statement, cite, tags=tags, symbols=_NAT)


_A("nat_induct", "∀Phi n. Phi(0) ∧ (∀n. Phi(n) → Phi(n + 1)) → Phi(n)",
   "Lean: Nat.rec (induction n)")
_A("nat_induct_from", "∀Phi m n. [m <= n] ∧ Phi(m) ∧ "
   "(∀k. [m <= k] ∧ Phi(k) → Phi(k + 1)) → Phi(n)",
   "Mathlib: Nat.le_induction")
_A("iterate_zero", "∀T x. iterate(T, 0, x) = x",
   "Mathlib: Function.iterate_zero_apply")
_A("iterate_succ", "∀T n x. iterate(T, n + 1, x) = T(iterate(T, n, x))",
   "Mathlib: Function.iterate_succ_apply'")


def _lemmas ():
    from ..fol import by_steps, by_induct, by_rewrite, by_case, by_auto, \
        by_rewrite_asm
    # T^[n + 1] x = T^[n] (T x), by induction on n for all x.
    nats.lemma("iterate_succ_apply",
               "∀n T x. iterate(T, n + 1, x) = iterate(T, n, T(x))",
               by_steps(by_induct(nats.nat_induct, "n",
                                  goals=["base", "step"]),
                        by_case("base", by_steps(
                            by_rewrite(nats.iterate_succ),
                            by_rewrite(nats.iterate_zero,
                                       occurrence="any"))),
                        by_case("step", by_steps(
                            by_rewrite(nats.iterate_succ,
                                       occurrence="any"),
                            by_rewrite_asm(0)))),
               symbols=_NAT)


_lemmas()
