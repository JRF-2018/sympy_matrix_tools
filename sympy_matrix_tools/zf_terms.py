# -*- coding: utf-8 -*-
"""The terms of the sets of ZF (facts.zf): membership mem(x, A), shown
x ∈ A, inclusion subset(A, B), shown A ⊆ B, and the operations as undefined functions, Un(A, B) (A ∪ B),
Int (∩), Diff (∖), Sigma (×), Powset (Pow(A)), Union_ (⋃F), Inter_
(⋂F), Collect(A, λx. φ) ({x ∈ A | φ}), RepFun(A, λx. t) ({t. x ∈ A}),
pair(a, b), and the empty set ∅.  The names follow Isabelle/ZF; those
that SymPy uses (Pow, Union) have another name here."""

__version__ = '0.70.0' # Time-stamp: <2026-12-20T14:51:49Z>

from sympy import Symbol, Function

MEM = Symbol("mem")
SUBSET = Symbol("subset")
EMPTY = Symbol("∅")

ZF_FUNCTIONS = {n: Function(n) for n in (
    "Un", "Int", "Diff", "Sigma", "Powset", "Union_", "Inter_",
    "Collect", "RepFun", "pair")}

# symbols= for a formula about the sets of ZF: x ∈ A is mem(x, A), and
# the names Un, Int, ... can be written in the arguments of functions,
# F(Un(A, B)), where the infix A ∪ B is not read.
ZF = dict(ZF_FUNCTIONS)
ZF["__sets__"] = "zf"
ZF["mem"] = MEM
ZF["subset"] = SUBSET
