# -*- coding: utf-8 -*-
"""Rewriting and reasoning with unification.

rewriterules_from_eqs, apply_rewriterules, rewrite_subterm,
try_rewriterule, resolve_mp, rename_bound_symbols_uniquely and
conditional_apply.

See docs/logic.md.
"""
__version__ = '0.70.0' # Time-stamp: <2026-12-20T14:51:49Z>

import re
from sympy import preorder_traversal, Eq, Equivalent, And, Implies
from sympy import Sum, Product, ITE, Piecewise, Not, Lambda, Basic, Subs
from sympy.unify import unify, rewriterule
from sympy import Symbol, MatrixSymbol, Wild, Dummy, ImmutableDenseMatrix
from sympy.unify.usympy import basic_new_legal, eval_false_legal, illegal


def apply_rewriterules (rules, z):
    l = []
    for x in preorder_traversal(z):
        for r in rules:
            for y in r(x):
                l.append((x, y))
                break
    return z.xreplace(dict(l))


def rewrite_subterm (dest, from_term, to_term, **kwargs):
    l = []
    rl = rewriterule(from_term, to_term, **kwargs)
    for x in preorder_traversal(dest):
        for y in rl(x):
            l.append((x, y))
            break
    return dest.xreplace(dict(l))


def rewriterules_from_eqs (eqs, variables=(), **kwargs):
    l = []
    vs = []
    vd = []
    for x in eqs:
        if isinstance(x, Eq) or isinstance(x, Equivalent):
            p = x.args[len(x.args) - 1]
            for q in x.args[0:len(x.args) - 1]:
                l.append(rewriterule(q, p, variables=variables, **kwargs))
        else:
            raise ValueError("%s is not Eq or Equivalent" % str(x))
    return l


def try_rewriterule (source, target, variables=(),
                     condition=None, assume=None):
    rl = rewriterule(source, target, variables=variables,
                     condition=condition, assume=assume)
    def apply_rl (z):
        for x in rl(z):
            return x
        return z
    return apply_rl


## resolve modus ponens.
def resolve_mp (impl, conds, variables=(), complete=False, simplify=False):
    if simplify is None:
        simplify = lambda x: x
    elif not simplify:
        simplify = lambda x: x.doit(deep=True)
    elif simplify == True:
        simplify = lambda x: x.simplify()
    
    cs = sum([(list(a.args) if isinstance(a, And) else [a]) for a in conds], [])
    il = impl
    prems = []
    while isinstance(il, Implies):
        prems.extend(il.args[0:len(il.args) - 1])
        il = il.args[len(il.args) - 1]
    prems = sum([(list(a.args) if isinstance(a, And) else [a]) for a in prems], [])
    while prems and cs:
        c = cs.pop(0)
        u = None
        for p in prems:
            for x in unify(c, p, variables=variables):
                u = x
                break
        if u is not None:
            new_prems = []
            c = simplify(c.subs(u))
            il = simplify(il.subs(u))
            cs = [simplify(x.subs(u)) for x in cs]
            cs = [x for x in cs if x != True]
            for p in prems:
                q = p.subs(u)
                if q != c and q != True:
                    new_prems.append(q)
            prems = new_prems
    if complete and prems:
        raise ValueError("Unresolved Premises: %s" % str(prems))
    if prems:
        return Implies(And(*prems), il)
    return il


def _reshape (m, d):
    # The matrix symbol m with the scalars of d replaced in its shape.
    if not isinstance(m, MatrixSymbol) or not d:
        return m
    sd = {k: v for k, v in d.items() if not isinstance(k, MatrixSymbol)}
    if sd and any(Basic.has(n, *sd) for n in m.shape
                  if isinstance(n, Basic)):
        return m.xreplace(sd)
    return m


def renamed_symbol (z, new_name):
    if z.is_Dummy:
        if hasattr(z, 'as_symbol'):
            return z.as_symbol(new_name)
        elif isinstance(z, MatrixSymbol):
            return MatrixSymbol(new_name, *z.shape)
        else:
            return Symbol(new_name, **z.assumptions0)
    elif hasattr(z, 'renamed'):
        return z.renamed(new_name)
    elif isinstance(z, MatrixSymbol):
        return MatrixSymbol(new_name, *z.shape)
    elif isinstance(z, Wild):
        return z.func(new_name, z.exclude, z.properties, **z.assumptions0)
    elif isinstance(z, Symbol):
        return z.func(new_name, **z.assumptions0)
    else:
        raise TypeError("%s is not a Symbol." % str(z))


def _numbered_name (prefix='x', start=0, exclude=()):
    exclude = set(exclude or [])
    while True:
        if start == 0 and prefix != "":
            name = prefix
        else:
            name = '%s%s' % (prefix, start)
        if name not in exclude:
            yield name
        start += 1


def clean_addressed_symbols (z, exclude=()):
    if isinstance(z, list) or isinstance(z, tuple):
        zl = z
        ret = 1
    else:
        zl = [z]
        ret = 0
    a = set()
    for z in zl:
        a = a | z.atoms(Symbol) | z.atoms(MatrixSymbol)

    names = {x.name for x in a} | {x.name for x in exclude}
    q = re.compile(r'(.*)@\[([01-9,]*)\]@([01-9]+)$')
    d = {}
    dl = []
    for x in a:
        m = q.match(x.name)
        if m:
            n = m.group(1)
            l = [int(y) for y in m.group(2).split(',')]
            r = int(m.group(3))
            d[x] = (n, '[%s]@%s' % (','.join([str(i) for i in l]),
                                    str(r)))
    l = sorted(sorted(d.keys(), key=lambda x: d[x][1]),
               key=lambda x: len(d[x][1]))
    l = sorted(l, key=lambda x: isinstance(x, MatrixSymbol))
    for x in l:
        n = d[x][0]
        nn = _numbered_name(n)
        y = next(nn)
        while y in names:
            y = next(nn)
        names.add(y)
        y = _reshape(renamed_symbol(x, y), dict(dl))
        dl.append((x, y))

    r = [z.xreplace(dict(dl)) for z in zl]
    if ret == 1:
        return r
    else:
        return r[0]


def construct_term (func, *args):
    if issubclass(func, ImmutableDenseMatrix):
        # An explicit matrix, a MatrixExpr whose args are its shape
        # and the Tuple of its entries.
        return func(*args)
    if any(issubclass(func, cls) for cls in eval_false_legal):
        return func(*args, evaluate=False)
    elif any(issubclass(func, cls) for cls in basic_new_legal):
        return Basic.__new__(func, *args)
    else:
        return func(*args)


def binder_parts (e):
    """The parts of a term e that binds variables, or None: (vs,
    items, rebuild), where vs are the bound variables, items are pairs
    (term, k) of the parts of e, each in the scope of the first k
    variables of vs, and rebuild(vs, terms) makes the term again from
    new variables and parts.  The binders: Sum, Product, Integral
    (definite: every limit (x, a, b)), ArrayComprehension (the bounds
    of a later index may have the earlier ones), Limit, ConditionSet,
    and Lambda (with ImageSet, FunctionMatrix, ... through it).  Subs
    is not here: SymPy compares it up to its names by itself."""
    from sympy import Integral, Limit, ConditionSet
    from sympy.tensor.array import ArrayComprehension
    if isinstance(e, (Sum, Product, Integral, ArrayComprehension)):
        lims = e.limits
        if not all(len(l) == 3 and l[0].is_Symbol for l in lims):
            return None
        vs = tuple(l[0] for l in lims)
        items = []
        for k, l in enumerate(lims):
            items += [(l[1], k), (l[2], k)]
        items.append((e.function, len(vs)))
        func = e.func
        def rebuild (nvs, ts):
            ls = [(v, ts[2 * k], ts[2 * k + 1]) for k, v in enumerate(nvs)]
            return func(ts[-1], *ls)
        return vs, items, rebuild
    if isinstance(e, Limit):
        ex, z, z0, d = e.args
        if not z.is_Symbol:
            return None
        return (z,), [(z0, 0), (ex, 1)], \
            lambda nvs, ts: Limit(ts[1], nvs[0], ts[0], str(d))
    if isinstance(e, ConditionSet):
        sym, cond, base = e.args
        if not sym.is_Symbol:
            return None
        return (sym,), [(base, 0), (cond, 1)], \
            lambda nvs, ts: ConditionSet(nvs[0], ts[1], ts[0])
    if isinstance(e, Lambda):
        vs = e.signature
        if not all(_is_var(v) for v in vs):
            return None
        return tuple(vs), [(e.expr, len(vs))], \
            lambda nvs, ts: Lambda(tuple(nvs), ts[0])
    if isinstance(e, Subs):
        vs = e.variables
        if not all(_is_var(v) for v in vs):
            return None
        return tuple(vs), [(p, 0) for p in e.point] + [(e.expr, len(vs))], \
            lambda nvs, ts: Subs(ts[-1], tuple(nvs), tuple(ts[:-1]))
    return None


def _is_var (v):
    return getattr(v, 'is_Symbol', False) or isinstance(v, MatrixSymbol)


def _fresh_var (v, avoid):
    # A variable like v (its kind, assumptions and shape) whose name is
    # not among avoid (names).
    k = 1
    m = re.match(r'(.*[^01-9])?([01-9]+)$', v.name)
    base = (m.group(1) or "") if m else v.name
    while "%s%d" % (base, k) in avoid:
        k += 1
    return renamed_symbol(v, "%s%d" % (base, k))


def _names (e):
    return {getattr(a, 'name', None) for a in e.atoms(Symbol, MatrixSymbol)}


def xreplace_avoiding (t, d):
    """t.xreplace(d) without capture: a variable that a binder of t
    binds (unif_tools.binder_parts) and that occurs free in a value of
    d is renamed first.  Derivative(e, x) and the indefinite
    Integral(e, x) are functions of x evaluated at x; when a value
    brings x into e, they are opened as Subs(Derivative(e', x'), x',
    x) first, as SymPy's subs does."""
    if not d:
        return t
    fv = set()
    for v in d.values():
        fv |= getattr(v, 'free_symbols', set())
    if not fv or not _may_capture(t, fv):
        r = t.xreplace(d)
    else:
        avoid = set().union(*[_names(v) for v in d.values()
                              if isinstance(v, Basic)]) | _names(t)
        r = _xr(t, d, fv, avoid)
    r = eta_reduce(r) if isinstance(r, Basic) and r.has(Lambda) else r
    if isinstance(r, Basic) and r != t and self_applications(r) \
       and not self_applications(t):
        # A substitution that would make x(x) (y := x in x(y)).
        raise TypeError("self-application %s: a variable applied to "
                        "itself is not allowed (Russell's paradox)"
                        % self_applications(r)[0])
    return r


def self_applications (t):
    """The applications x(..., x, ...) in t: a predicate or function
    variable applied to itself.  smt has no types; this is what makes
    Russell's paradox (R(x) ↔ ¬x(x)), and it is refused since 0.70.0
    (in Lean or HOL, x(x) is ill-typed)."""
    from .apply import Apply, PredApply
    if not isinstance(t, Basic):
        return []
    r = []
    for a in t.atoms(Apply, PredApply):
        h = a.function
        if h.is_Symbol and any(b == h for b in a.arguments):
            r.append(a)
    return r


def eta_reduce (t):
    """t with each λxs. F(xs) (Apply, F without xs) made F: a function
    variable instantiated by a lifted rule (since 0.68.0)."""
    from .apply import Apply
    def go (e):
        if e.is_Atom:
            return e
        if isinstance(e, Lambda):
            b = e.expr
            xs = tuple(e.signature)
            # A term (not PredApply: ∃y. P(y) keeps its Lambda).
            if type(b) is Apply and tuple(b.arguments) == xs \
               and b.function.is_Symbol \
               and not b.function.free_symbols & set(xs):
                return b.function
        args = [go(a) for a in e.args]
        if all(a is b for a, b in zip(args, e.args)):
            return e
        try:
            return e.func(*args)
        except Exception:
            return e
    return go(t)


def _point_vars (e):
    # The variables of a Derivative or of an indefinite Integral, which
    # are both bound (in e) and free (the point): None for others.
    from sympy import Derivative, Integral
    if isinstance(e, Derivative):
        return list(dict.fromkeys(e.variables))
    if isinstance(e, Integral) and binder_parts(e) is None:
        return list(dict.fromkeys(l[0] for l in e.limits))
    return None


def _may_capture (t, fv):
    for e in preorder_traversal(t):
        bp = binder_parts(e)
        if bp is not None and set(bp[0]) & fv:
            return True
        pv = _point_vars(e)
        if pv and set(pv) & fv:
            return True
    return False


def _xr (t, d, fv, avoid):
    if t in d:
        return d[t]
    if t.is_Atom:
        return t
    pv = _point_vars(t)
    if pv:
        # The values of the keys inside t that bring a variable of t.
        brought = set()
        for k, x in d.items():
            if t.has(k):
                brought |= getattr(x, 'free_symbols', set())
        clash = [v for v in pv if v in brought]
        if clash:
            ren = {}
            for v in clash:
                w = _fresh_var(v, avoid)
                avoid.add(w.name)
                ren[v] = w
            opened = Subs(t.xreplace(ren), tuple(ren.values()),
                          tuple(ren.keys()))
            return _xr(opened, d, fv, avoid)
    bp = binder_parts(t)
    if bp is not None:
        vs, items, rebuild = bp
        ren = {}
        nvs = []
        for v in vs:
            # Dependent shapes: the shape of a later matrix variable
            # may have an earlier variable.
            v1 = v.xreplace(ren) if isinstance(v, MatrixSymbol) else v
            if v in fv:
                w = _fresh_var(v1, avoid)
                avoid.add(w.name)
            else:
                w = v1
            if w != v:
                ren[v] = w
            nvs.append(w)
        # A key of d that is bound here is not replaced inside.
        dd = {k: x for k, x in d.items() if k not in vs}
        ts = []
        for p, k in items:
            p = p.xreplace({v: ren[v] for v in vs[:k] if v in ren})
            ts.append(_xr(p, dd, fv, avoid))
        return rebuild(nvs, ts)
    args = [_xr(a, d, fv, avoid) for a in t.args]
    if all(a is b for a, b in zip(args, t.args)):
        return t
    return t.func(*args)


def bound_symbols_of (term):
    """The variables that term binds: SymPy's bound_symbols, and the
    variable of a Limit (which SymPy does not list)."""
    from sympy import Limit
    if isinstance(term, Limit):
        return (term.args[1],) if term.args[1].is_Symbol else ()
    return tuple(getattr(term, 'bound_symbols', ()))


def _rename_bound_symbols_uniquely (term, addr, unif, exclude=()):
    if term in unif:
        return unif[term]
    if term.is_Atom:
        return term
    inv = {}
    if bound_symbols_of(term):
        b = bound_symbols_of(term)
        f = term.free_symbols & set(b)
        if unif is None:
            orig_unif = {}
            unif = {}
        else:
            orig_unif = unif
            unif = unif.copy()
        ba = set()
        # Scalars first: a matrix whose shape has a bound variable gets
        # the new name of it in its shape (dependent shapes).
        order = sorted(range(len(b)),
                       key=lambda i: isinstance(b[i], MatrixSymbol))
        for i in order:
            x = b[i]
            if x in ba:
                continue
            if x in exclude:
                continue
            ba.add(x)
            m = re.match(r'(.*[^01-9])?([01-9]+)$', x.name)
            if m:
                xr = m.group(1) or ""
            else:
                xr = x.name
            y = renamed_symbol(x, "%s@[%s]@%s" %
                               (xr,
                                ",".join([str(j) for j in addr]),
                                str(i)))
            unif[x] = _reshape(y, unif)
            y = unif[x]
            if x in f:
                inv[y] = x if x not in orig_unif else orig_unif[x]
    return \
        construct_term(term.func,
                       *[_rename_bound_symbols_uniquely(
                           a, addr + [i], unif, exclude=exclude)
                         for i, a in enumerate(term.args)]).subs(inv)


def rename_bound_symbols_uniquely (term_or_list_of_list,
                                   free_wild=True, free_dummy=True,
                                   exclude=()):
    """
    Return a term, a list of terms or a list of lists of terms whose
    bound symbols are renamed uniquely.

    Elements of the outer list don't share free symbols.  Elements of
    inner lists share free symbols.

    Parameters
    ==========

    term_or_list_of_list : term or list pf terms or list of lists of terms.

    free_wild: True when handling free wild symbols like bound symbols.

    free_dummy: True when handling free dummy symbols like bound symbols.

    exclude: excluding symbols of renaming.

    Examples
    ========

    >>> from sympy import Symbol, Function, Lambda
    >>> from sympy_matrix_tools import rename_bound_symbols_uniquely

    >>> x = Symbol("x")
    >>> x1 = Symbol("x1")
    >>> f = Function("f")
    >>> rename_bound_symbols_uniquely(x + x1 + f(Lambda(x1, x1 + 1)))
    x + x1 + f(Lambda(x2, x2 + 1))

    """
    l = term_or_list_of_list
    if l == [] or l == [[]]:
        return l
    if not (isinstance(l, list) or isinstance(l, tuple)):
        l = [[l]]
        ret = 0
    elif len(l) < 1 or not (isinstance(l[0], list) or isinstance(l, tuple)):
        l = [[z] for z in l]
        ret = 1
    else:
        ret = 2

    l = [[clean_addressed_symbols(z, exclude=exclude) for z in l1] for l1 in l]
    r = []
    for i1, l1 in enumerate(l):
        a = set()
        for z in l1:
            a = a | z.free_symbols
        a1 = set()
        if free_wild:
            a1 = a1 | {x for x in a if x.is_Wild}
        if free_dummy:
            a1 = a1 | {x for x in a if x.is_Dummy}
        a1 = sorted(list(a1), key=lambda x: x.dummy_index if x.is_Dummy else 0)
        a1 = sorted(a1, key=lambda x: x.name)
        a1 = sorted(a1, key=lambda x: 0 if x.is_Wild else 1)
        unif = {}
        a1 = sorted(a1, key=lambda x: isinstance(x, MatrixSymbol))
        for i, x in enumerate(a1):
            if x in exclude:
                continue
            m = re.match(r'(.*[^01-9])?([01-9]+)$', x.name)
            if m:
                xr = m.group(1) or ""
            else:
                xr = x.name
            y = renamed_symbol(x, "%s@[%s]@%s" % (xr, str(i1), str(i)))
            unif[x] = _reshape(y, unif)
        r1 = []
        for i2, z in enumerate(l1):
            r2 = _rename_bound_symbols_uniquely(
                z, [i1, i2], unif, exclude=exclude)
            r1.append(r2)
        r.append(r1)

    l = r
    r = []
    exclude = set(exclude)
    for l1 in l:
        r1 = clean_addressed_symbols(l1, exclude)
        for r2 in r1:
            exclude = exclude | r2.atoms(Symbol) | r2.atoms(MatrixSymbol)
        r.append(r1)

    if ret == 2:
        return r
    elif ret == 1:
        return [x[0] for x in r]
    else:
        return r[0][0]


def _remove_conds (conds, vs):
    if isinstance(conds, set):
        return conds - vs
    else:
        conds = conds.copy()
        while conds and conds[0] in vs:
            conds.pop(0)
        return conds


def conditional_apply (z, func, conds, match=None):
    if not conds:
        if match is None:
            return func(z)
        if callable(match) and not isinstance(match, Basic):
            if match(z):
                return func(z)
        if z.match(match) is not None:
            return func(z)
        if z.is_Atom:
            return z
        return construct_term(z.func,
                              *[conditional_apply(x, func, conds,
                                                  match=match)
                                for x in z.args])
    if z.is_Atom:
        return z
    
    if isinstance(z, Sum) or isinstance(z, Product):
        b = set(z.bound_symbols)
        c = _remove_conds(conds, b)
        return construct_term(z.func,
                              conditional_apply(z.function, func, c,
                                                match=match),
                              *[conditional_apply(x, func, conds,
                                                  match=match)
                                for x in z.limits])
    if isinstance(z, Lambda):
        b = set(z.bound_symbols)
        c = _remove_conds(conds, b)
        return construct_term(z.func,
                              conditional_apply(z.args[0], func, conds,
                                                match=match),
                              conditional_apply(z.args[1], func, c,
                                                match=match))

    if isinstance(z, ITE):
        a, b, c = z.args
        c1 = _remove_conds(conds, {a})
        c2 = _remove_conds(conds, {Not(a)})
        return construct_term(z.func,
                              conditional_apply(a, func, conds,
                                                match=match),
                              conditional_apply(b, func, c1,
                                                match=match),
                              conditional_apply(c, func, c2,
                                                match=match))
    if isinstance(z, Piecewise):
        l = []
        orig_conds = conds
        for a, b in z.args:
            c = _remove_conds(conds, {b})
            l.append((conditional_apply(a, func, c, match=match),
                      conditional_apply(b, func, orig_conds, match=match)))
            conds = _remove_conds(conds, {Not(b)})
        return construct_term(z.func, *l)

    if isinstance(z, Implies):
        prems = z.args[0:len(z.args) - 1]
        x = z.args[len(z.args) - 1]
        prems = sum([(list(a.args) if isinstance(a, And) else [a]) \
                     for a in prems], [])

        c = _remove_conds(conds, set(prems))
        return construct_term(z.func,
                              *[conditional_apply(y, func, conds,
                                                  match=match)
                                for y in z.args[0:len(z.args) - 1]],
                              conditional_apply(x, func, c, match=match))

    if hasattr(z, 'bound_symbols'):
        b = set(z.bound_symbols)
        c = _remove_conds(conds, b)
        return construct_term(z.func,
                              *[conditional_apply(x, func, c,
                                                  match=match)
                                for x in z.args])

    return construct_term(z.func,
                          *[conditional_apply(x, func, conds,
                                              match=match)
                            for x in z.args])
