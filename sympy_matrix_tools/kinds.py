# -*- coding: utf-8 -*-
"""The kinds of variables: what values a variable with assumptions takes.

smt has no types, but a variable of SymPy may have assumptions, and
∀n. P(n) with Symbol("n", integer=True, nonnegative=True) is about the
natural numbers only.  So n may be replaced only by a term that is a
natural number: by its own assumptions, or by the premises of the
subgoal, x ∈ S.Naturals0 (also mem of ZF), x ∈ {0, 1}, x ∈ Range(5),
[x > 0], ... (since 0.75.0).

Only the sign and being an integer (STRICT) are asked for so.  That a
term is real, finite, ... is taken for granted unless SymPy knows that
it is not, as in the arithmetic tactics (Trace(x.T*A*x) for a real t).
"""

__version__ = '0.75.0' # Time-stamp: <2026-12-22T14:53:51Z>

import functools
from sympy import Contains, Dummy, S, Symbol, Lambda, And, Tuple
from sympy.assumptions.assume import AppliedPredicate
from sympy.core.relational import Relational, Equality, Unequality


STRICT = ("positive", "negative", "nonnegative", "nonpositive", "nonzero",
          "integer", "rational", "even", "odd", "prime", "composite")


def kind (v):
    """The assumptions of STRICT that are true of the symbol v, as a
    tuple of names (empty for a plain or a real symbol)."""
    a = getattr(v, 'assumptions0', None) or {}
    return tuple(k for k in STRICT if a.get(k))


def is_quantifier (e):
    return isinstance(e, AppliedPredicate) and len(e.arguments) == 1 \
        and isinstance(e.arguments[0], Lambda) \
        and str(getattr(e.function, 'name', '')) in ("ForAll", "Exists")


def _number_kinds (t, lo, hi, los=False, his=False):
    # The assumptions of lo <= t <= hi (< with los, his).
    d = {}
    if lo is not None and lo.is_number:
        if lo.is_positive or lo.is_zero and los:
            d["positive"] = True
        elif lo.is_zero:
            d["nonnegative"] = True
    if hi is not None and hi.is_number:
        if hi.is_negative or hi.is_zero and his:
            d["negative"] = True
        elif hi.is_zero:
            d["nonpositive"] = True
    return d


@functools.lru_cache(maxsize=2000)
def fact_kinds (prems):
    """{term: assumptions} that the premises (a tuple) give: from x ∈ S
    for a set of numbers of SymPy, inequalities with a number, and
    ¬(x = 0)."""
    from .linarith import relation_hyps, set_bounds, is_integer_set
    from .logic_tools import _bot
    from sympy import Implies
    r = {}

    def add (t, d):
        if d and not t.is_number and not getattr(t, 'is_Matrix', False):
            r.setdefault(t, {}).update(d)

    for p in prems:
        if isinstance(p, Contains):
            t, s = p.args
            b = set_bounds(s)
            if b is not None:
                d = _number_kinds(t, *b)
                if is_integer_set(s):
                    d["integer"] = True
                elif s == S.Rationals:
                    d["rational"] = True
                add(t, d)
                continue
        if isinstance(p, Unequality) and p.rhs == 0:
            add(p.lhs, {"nonzero": True})
        elif isinstance(p, Implies) and p.args[1] == _bot() \
                and isinstance(p.args[0], Equality) and p.args[0].rhs == 0:
            add(p.args[0].lhs, {"nonzero": True})
        elif isinstance(p, (Relational, Contains)) \
                and not isinstance(p, (Equality, Unequality)):
            for h in relation_hyps(p) or []:
                # c + a > 0: a > -c, or for a = -t, t < c.
                c, a = h.expr.as_coeff_Add()
                k, t = a.as_coeff_Mul()
                if not (k.is_number and k.is_nonzero and c.is_number):
                    continue
                s = h.kind == ">"
                if k.is_positive:
                    add(t, _number_kinds(t, -c / k, None, los=s))
                else:
                    add(t, _number_kinds(t, None, -c / k, his=s))
    return r


# The kinds given by the premises of the subgoals being resolved,
# innermost last ({term: assumptions}).
_known = [{}]


def with_facts (kinds, it):
    """The items of the iterator it, each computed with the kinds
    {term: assumptions} known (it may be left at any time)."""
    it = iter(it)
    while True:
        _known.append(kinds)
        try:
            x = next(it)
        except StopIteration:
            return
        finally:
            _known.pop()
        yield x


def known ():
    return _known[-1]


def with_kinds (v, kinds=None):
    """v with the terms of which the premises give a kind replaced by
    symbols with it, and ?k(x) with a metavariable ?k by a symbol of
    the assumptions of ?k, for the assumptions of v."""
    from .apply import Apply
    from sympy import Wild
    d = {}
    for t, a in (known() if kinds is None else kinds).items():
        if not v.has(t):
            continue
        # With what SymPy knows of t itself.
        a = dict(a)
        for k in STRICT + ("real",):
            if getattr(t, 'is_' + k, None):
                a.setdefault(k, True)
        try:
            d[t] = Dummy("k", **a)
        except Exception:       # contradictory premises
            continue
    for m in v.atoms(Apply):
        f = getattr(m, 'function', None)
        if isinstance(f, Wild) and kind(f) and not m.is_Matrix:
            d[m] = Dummy("k", **{k: True for k in kind(f)})
    try:
        return v.xreplace(d) if d else v
    except Exception:
        return v


def takes (w, v, strict=False, kinds=None, loose=False):
    """Whether the variable w (a Symbol or a Wild, not of a matrix or a
    formula) may be the term v: v is known to have the assumptions of
    w in STRICT, and is not known to break the others.  With strict,
    v must be known to have all of them; with loose, v must only not be
    known to break them."""
    req = [(k, b) for k, b in (getattr(w, 'assumptions0', None)
                               or {}).items() if k != 'commutative']
    if not req:
        return True

    def ok (v):
        for k, b in req:
            c = getattr(v, 'is_' + k, None)
            if c != b and (c is not None or strict
                           or b and k in STRICT and not loose):
                return False
        return True
    if ok(v):
        return True
    u = with_kinds(v, kinds)
    return u is not v and ok(u)


def guards (w, t):
    """The formulas that say that the term t is of the kind of the
    variable w ([t ∈ S.Naturals0]; [t > 0]), or None if there is no
    formula for it."""
    from .fol import neg
    from sympy import Eq
    ks = set(kind(w))
    r = []
    if "integer" in ks:
        if "positive" in ks:
            r.append(Contains(t, S.Naturals))
        elif "nonnegative" in ks:
            r.append(Contains(t, S.Naturals0))
        else:
            r.append(Contains(t, S.Integers))
    elif "rational" in ks:
        r.append(Contains(t, S.Rationals))
    if ks & {"even", "odd", "prime", "composite"}:
        return None
    if not ("integer" in ks and ks & {"positive", "nonnegative"}):
        if "positive" in ks:
            r.append(t > 0)
        elif "negative" in ks:
            r.append(t < 0)
        elif "nonnegative" in ks:
            r.append(t >= 0)
        elif "nonpositive" in ks:
            r.append(t <= 0)
    if "nonzero" in ks and not ks & {"positive", "negative"}:
        r.append(neg(Eq(t, 0)))
    return [f for f in r if f != True]


def quantifier_kinds (e):
    """The kinds (assumptions, not empty) of the variables of the
    quantifiers in e, as symbols, one for each kind."""
    r = {}
    for q in e.atoms(AppliedPredicate):
        if is_quantifier(q):
            for v in q.arguments[0].signature:
                if kind(v) and not getattr(v, 'is_Matrix', False):
                    r.setdefault(kind(v), v)
    return list(r.values())


def at_kind (z, sample):
    """The rules made from z, a rule about any domain such as exI: ∀P
    x. P(x) → (∃y. P(y)), for the domain of the variable sample (the
    natural numbers): its variables x, y get the assumptions of
    sample.  Only variables without a kind that occur nowhere but as
    arguments of predicate variables are changed, together with those
    at the same places, so that the rule says nothing about the domain
    and holds for any (∀P. P(0) ∧ (∀n. P(n) → P(n + 1)) → ... is not
    such a rule)."""
    from .apply import PredApply
    from .logic_tools import get_forall_symbols, _subterms
    from .unif_tools import renamed_symbol
    vs, body = get_forall_symbols(z)
    preds = {a.function for a in body.atoms(PredApply)} & set(vs)
    if not preds:
        return []
    starts = [v for q in body.atoms(AppliedPredicate) if is_quantifier(q)
              and str(q.function.name) == "Exists"
              for v in q.arguments[0].signature]
    places = {}
    for a in body.atoms(PredApply):
        if a.function in preds:
            for i, t in enumerate(a.arguments):
                places.setdefault((a.function, i), set()).add(t)
    apps = [a for a in body.atoms(PredApply) if a.function in preds]
    r = []
    for v in starts:
        group, changed = {v}, True
        while changed:
            changed = False
            for ts in places.values():
                if ts & group and not ts <= group:
                    group |= ts
                    changed = True
        if v not in set().union(*places.values()) or not all(
                isinstance(t, Symbol) and not kind(t) and t not in preds
                for t in group):
            continue
        # Elsewhere than as arguments of the predicate variables?
        hole = {a: Dummy("a", boolean=True) for a in apps}
        rest = body.xreplace(hole)
        def free_use (e):
            if isinstance(e, Lambda):
                return free_use(e.expr)
            if e in group:
                return True
            return any(free_use(a) for a in e.args)
        if free_use(rest):
            continue
        d = {t: Symbol(t.name, **{k: b for k, b
                                  in sample.assumptions0.items()})
             for t in group}
        z1 = z.xreplace(d)
        if z1 != z and z1 not in r:
            r.append(z1)
    return r
