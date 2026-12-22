# -*- coding: utf-8 -*-
"""Instances of ∀ premises at the terms of a goal (E-matching).

by_linarith(inst=True) and by_auto(arith=True) use the premises (and
the theorems given) of the form ∀ws. H1 ∧ ... → Q, such as ∀u v.
[u <= v] → [T(u) <= T(v)], at the terms that occur in the subgoal: the
applied terms of the rule that have its variables (T(u), T(v)) are
matched with those of the subgoal (T(x), T(a)), as the triggers of an
SMT solver or grind of Lean.  Only which instances are tried is
decided here; an instance of a true ∀ is true, whatever was matched.
"""

__version__ = '0.74.0' # Time-stamp: <2026-12-22T14:36:21Z>

import itertools
from sympy import Add, Mul, MatrixSymbol, Lambda
from sympy.logic.boolalg import Boolean
from sympy.core.function import Function
from .apply import Apply
from .logic_tools import _subterms, alpha_key, get_syms_prems_concl, \
    _split_concl, _SUBST_ERRORS, is_symbol_boolean
from .unif_tools import xreplace_avoiding, binder_parts


# Assumptions of a variable that a value must be known to satisfy
# (∀k with nonnegative=True is not used at j - 1).  The others (real,
# finite, ...) only refuse a value known to break them: the terms of
# the relations are taken as real numbers, as in by_linarith.
_STRICT = frozenset(["positive", "negative", "nonnegative", "nonpositive",
                     "nonzero", "zero", "integer", "noninteger", "even",
                     "odd", "rational", "irrational", "prime",
                     "composite"])


def _is_applied (t):
    return isinstance(t, (Function, Apply))


def rule_parts (f):
    """The parts [(ws, hs, q)] of a formula ∀ws. hs → q (several for a
    conclusion ∧ or ↔)."""
    sp = _split_concl(f)
    if sp is not None:
        return [p for g in sp for p in rule_parts(g)]
    ws, hs, q = get_syms_prems_concl(f)
    return [(tuple(ws), list(hs), q)]


def ground_terms (exprs):
    """The applied subterms of the formulas (none with a variable
    bound inside), without repetition, in order."""
    r = {}
    for e in exprs:
        for t in _subterms(e):
            if _is_applied(t):
                r.setdefault(t)
    return list(r)


def _fits (w, v):
    """Whether v may be the value of the variable w."""
    if isinstance(w, MatrixSymbol) or getattr(v, 'is_Matrix', False):
        return isinstance(w, MatrixSymbol) \
            and getattr(v, 'is_Matrix', False) \
            and tuple(w.shape) == tuple(v.shape)
    if is_symbol_boolean(w) and not isinstance(v, Boolean):
        return False
    for k, val in w.assumptions0.items():
        if k == 'commutative':
            continue
        b = getattr(v, 'is_' + k, None)
        if b != val and (b is not None or (k in _STRICT and val)):
            return False
    return True


def match (p, g, d, ws):
    """Yield the extensions of d {variable of ws: term} for which the
    pattern p is the term g."""
    if p in ws:
        if p in d:
            if d[p] == g or alpha_key(d[p]) == alpha_key(g):
                yield d
        elif _fits(p, g):
            yield {**d, p: g}
        return
    if not (p.free_symbols & ws):
        if p == g or alpha_key(p) == alpha_key(g):
            yield d
        return
    if binder_parts(p) is not None or isinstance(p, Lambda):
        return
    if isinstance(p, Add) and not getattr(g, 'is_Matrix', False) \
       and not isinstance(g, Lambda):
        # w + c and a term t: w := t - c.
        c, w = p.as_coeff_Add()
        if w in ws and c != 0:
            yield from match(w, g - c, d, ws)
            return
    if type(p) != type(g) or len(p.args) != len(g.args) or not p.args:
        return
    orders = [g.args]
    if isinstance(p, (Add, Mul)):
        if len(g.args) > 4:
            return
        orders = itertools.permutations(g.args)
    for args in orders:
        ds = [d]
        for a, b in zip(p.args, args):
            ds = [e for x in ds for e in match(a, b, x, ws)]
            if not ds:
                break
        yield from ds


def _function_variables (f, ws):
    return {t.function for t in _subterms(f)
            if isinstance(t, Apply) and t.function in ws}


def substitutions (part, grounds, extra=(), limit=200):
    """The dicts {w: term} for all the variables ws of the part (ws,
    hs, q) found by matching its applied terms with the grounds; a
    variable may also be one of the terms extra (not a function
    variable).  At most limit."""
    ws, hs, q = part
    if not ws:
        return [{}]
    W = frozenset(ws)
    fvs = set()
    trigs = {}
    for f in [q] + list(hs):
        fvs |= _function_variables(f, W)
        for t in _subterms(f):
            if _is_applied(t) and t.free_symbols & W:
                trigs.setdefault(t)
    by = {}
    for g in grounds:
        by.setdefault((type(g), len(g.args)), []).append(g)
    found, seen = [], set()

    def go (d):
        if len(found) >= limit or len(seen) > 20*limit:
            return
        key = frozenset(d.items())
        if key in seen:
            return
        seen.add(key)
        left = [w for w in ws if w not in d]
        if not left:
            found.append(d)
            return
        ts = [t for t in trigs if t.free_symbols & W - set(d)]
        # A term headed by a function variable not known yet matches
        # everything: only when there is no other.
        rigid = [t for t in ts if not (isinstance(t, Apply)
                                       and t.function in left)]
        ts = rigid or ts
        # Those for one variable, by every term that has it.
        w = next((w for w in left if any(w in t.free_symbols
                                         for t in ts)), None)
        for t in ts:
            if w not in t.free_symbols:
                continue
            for g in by.get((type(t), len(t.args)), ()):
                for e in match(t, g, d, W):
                    go(e)
        w = left[0] if w is None else w
        if w not in fvs:
            for v in extra:
                if _fits(w, v):
                    go({**d, w: v})
    go({})
    return found


def instantiate (part, d):
    """(hs, q) of the part at d (without capture), or None when SymPy
    refuses it or it says nothing (q or a premise computed so)."""
    ws, hs, q = part
    if not d:
        return list(hs), q
    try:
        q = xreplace_avoiding(q, d)
        hs = [xreplace_avoiding(h, d) for h in hs]
    except _SUBST_ERRORS:
        return None
    if q == True or any(h == False for h in hs):
        return None
    return [h for h in hs if h != True], q
