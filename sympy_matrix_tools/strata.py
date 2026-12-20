# -*- coding: utf-8 -*-
"""Levels (strata) of the variables of a formula, the guard against
Russell's and Curry's paradoxes without types.

smt has no types: a variable may be applied (T(x)), be an argument
(iterate(T, n, x)), or be equal to a term (y = T).  With no other
rule, x(x) can be made, directly or through an instance, a rewriting
or a unification, and then Russell's paradox (∃R. ∀x. R(x) ↔ ¬x(x)) or
Curry's.  The check here gives each variable a level, from its uses,
as a simple type theory would:

  * an application h(a1, ..., an) of a variable h has level 0 (an
    individual or a truth value), and h is above every ai (and above
    0);
  * the two sides of an equation have the same level;
  * a term that is not a variable, a number or an application of a
    constant (iterate(T, n, x), Un(A, B), x + 1, exp(x)), has level 0,
    whatever its arguments are (a constant takes any level: iterate
    takes the function T);
  * a λ-term λx. t is above x and above t.

A formula is stratified if such levels exist.  x(x) is not (x above
x), nor iterate(T, 0, T) = T with T applied (T is equal to a term of
level 0 and above 0).  The check is made on every formula that
parse_formula reads, every statement of a Theorem (instances, cut,
discharge) and every proofstate after a step of a proof, so it holds
whatever rule made the formula (since 0.72.0).

In ZF (facts.zf), sets are individuals and x ∈ x is the constant
predicate mem(x, x), which is stratified.
"""

__version__ = '0.72.0' # Time-stamp: <2026-12-20T15:54:36Z>

from sympy import Basic, Lambda, Symbol, Eq, Tuple
from sympy.core.relational import Equality
from sympy.assumptions import AppliedPredicate


class StratificationError (TypeError):
    """A formula whose variables have no levels (x(x), ...)."""


def _quantifier (e):
    return isinstance(e, AppliedPredicate) and \
        str(e.function) in ("Q.ForAll", "Q.Exists") and \
        e.arguments and isinstance(e.arguments[0], Lambda)


def stratify_problem (f):
    """None if f is stratified (see the module), else a short text
    that says why not (a cycle of variables)."""
    from .apply import Apply
    if not isinstance(f, Basic):
        return None
    parent = {}
    names = {}

    def find (a):
        while parent.get(a, a) != a:
            parent[a] = parent.get(parent[a], parent[a])
            a = parent[a]
        return a

    def union (a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[a] = b

    ZERO = ("0",)
    names[ZERO] = "an individual (level 0)"
    above = []                          # (h, a): level(h) > level(a)
    count = [0]

    def node (v, env):
        if v in env:
            return env[v]
        k = ("free", v)
        names.setdefault(k, str(v))
        return k

    def fresh (v):
        count[0] += 1
        k = ("bound", count[0])
        names[k] = str(v)
        return k

    def term (t, env):
        # The node of the level of the term t (adding the constraints of
        # its parts).
        if isinstance(t, Symbol) or (getattr(t, 'is_Symbol', False)
                                     and not t.args):
            return node(t, env)
        if getattr(t, 'is_Matrix', False) and not t.args:
            return node(t, env)
        if isinstance(t, Lambda):
            env2 = dict(env)
            vs = [fresh(v) for v in t.signature]
            for v, k in zip(t.signature, vs):
                env2[v] = k
            lam = fresh("λ")
            for k in vs:
                above.append((lam, k))
            above.append((lam, term(t.expr, env2)))
            return lam
        if _quantifier(t):
            lam = t.arguments[0]
            env2 = dict(env)
            for v in lam.signature:
                env2[v] = fresh(v)
            term(lam.expr, env2)
            return ZERO
        if isinstance(t, Apply):
            h = t.function
            if isinstance(h, Symbol) or getattr(h, 'is_Symbol', False):
                hn = node(h, env)
                above.append((hn, ZERO))
                for a in t.arguments:
                    above.append((hn, term(a, env)))
                return ZERO
            # A λ-term or another head: its parts.
            term(h, env)
            for a in t.arguments:
                term(a, env)
            return ZERO
        if isinstance(t, Equality):
            union(term(t.lhs, env), term(t.rhs, env))
            return ZERO
        for a in t.args:
            if isinstance(a, Basic) and not isinstance(a, Tuple):
                term(a, env)
            elif isinstance(a, Tuple):
                for b in a:
                    if isinstance(b, Basic):
                        term(b, env)
        return ZERO

    term(f, {})
    # Cycles of > among the classes of =.
    edges = {}
    for h, a in above:
        edges.setdefault(find(h), set()).add(find(a))
    members = {}
    for k in list(names):
        members.setdefault(find(k), []).append(names[k])
    WHITE, GREY, BLACK = 0, 1, 2
    color = {}
    stack = []

    def label (c):
        ms = [m for m in members.get(c, []) if m != "λ"]
        if not ms:
            return "a λ-term"
        return " = ".join(sorted(set(ms)))

    def dfs (u):
        color[u] = GREY
        stack.append(u)
        for v in edges.get(u, ()):
            if color.get(v, WHITE) == GREY:
                cyc = stack[stack.index(v):] + [v]
                return cyc
            if color.get(v, WHITE) == WHITE:
                r = dfs(v)
                if r:
                    return r
        stack.pop()
        color[u] = BLACK
        return None

    import sys
    old = sys.getrecursionlimit()
    sys.setrecursionlimit(max(old, 10000))
    try:
        for u in list(edges):
            if color.get(u, WHITE) == WHITE:
                cyc = dfs(u)
                if cyc:
                    return " above ".join(label(c) for c in cyc)
    finally:
        sys.setrecursionlimit(old)
    return None


def check_stratified (f, what="formula"):
    """Raise StratificationError if f is not stratified."""
    p = stratify_problem(f)
    if p is not None:
        raise StratificationError(
            "%s is not stratified: %s (a variable would be applied to "
            "itself, directly or through equations: Russell's paradox; "
            "smt has no types).  For sets of sets, use the sets of "
            "facts.zf (x ∈ x is a formula there)." % (what, p))
