# -*- coding: utf-8 -*-
"""Linear arithmetic over the ordered field (linarith of Lean).

A set of hypotheses e_i > 0, e_i >= 0, e_i = 0 (from SymPy relations
a < b, a <= b, a = b, ...) is contradictory if there are rational
numbers l_i (l_i >= 0 for the inequalities) such that

  sum_i l_i * e_i  expands to a constant c

with c < 0, or c = 0 and l_i > 0 for some strict e_i > 0: the left side
is >= 0 (> 0) by the hypotheses.  The l_i are a Farkas certificate.
They are searched for by Fourier-Motzkin elimination with exact
fractions (farkas_certificate), whose result is not trusted: it is
checked by expanding the sum with SymPy (check_certificate).  The
terms that are not linear (x*y, exp(x), f(x), Trace(A)) are atoms.

With products=True the pairwise products of the hypotheses (e_i*e_j >=
0, > 0 if both are strict) and the squares of hint terms (t**2 >= 0)
are added before the search, as nlinarith of Lean (a Positivstellensatz
certificate of degree 2).  A product is cancelled when that makes it a
polynomial: (u - x)*(1 - (u - y)/(u - x)) is y - x.
"""

__version__ = '0.79.0' # Time-stamp: <2026-12-26T08:43:36Z>

from fractions import Fraction
import itertools
from sympy import Add, Mul, Pow, Rational, Integer, S, expand, sympify, cancel, \
    preorder_traversal, \
    fraction
from sympy.core.relational import Relational, Equality, \
    StrictGreaterThan, GreaterThan, StrictLessThan, LessThan
from sympy.matrices.expressions.matexpr import MatrixExpr
from sympy.core.function import AppliedUndef


class Hyp:
    """A hypothesis expr > 0 (kind ">"), expr >= 0 (">=") or expr = 0
    ("="), with what it came from (a relation, a note), for the
    explanation."""
    def __init__ (self, expr, kind, source):
        self.expr = expr
        self.kind = kind
        self.source = source

    def __repr__ (self):
        return "Hyp(%s %s 0, %s)" % (self.expr, self.kind, self.source)


def _scalar (e):
    e = sympify(e)
    return not isinstance(e, MatrixExpr) and not e.has(MatrixExpr) \
        or e.is_commutative and not isinstance(e, MatrixExpr)


def relation_hyps (r, negate=False, source=None):
    """The Hyp's of a relation r (of its negation with negate=True), or
    None if r is not a scalar relation <, <=, >, >= or = (the negation
    of = is not linear: None).  A relation a > b is b - a < 0 ...: the
    expressions are e.g. a - b > 0.  A premise x ∈ Interval(a, b)
    (Contains) is its bounds (since 0.69.0), a <= x and x <= b (< for
    an open end, none for an infinite one); its negation is not
    linear (None)."""
    from sympy import Contains, Interval, And
    if isinstance(r, Contains) and not isinstance(r.args[1], Interval):
        # x ∈ S.Naturals0, S.Naturals, S.Integers, Range(a, b, k), a
        # finite set of numbers (since 0.71.0): the bounds of S (x >= 0,
        # x >= 1, none, a <= x <= last, min <= x <= max); that x is an
        # integer is integer_members (for by_omega).
        if negate:
            return None
        b = set_bounds(r.args[1])
        if b is None:
            return None
        x = r.args[0]
        src = r if source is None else source
        lo, hi = b
        hs = []
        if lo is not None:
            hs.append(Hyp(x - lo, ">=", src))
        if hi is not None:
            hs.append(Hyp(hi - x, ">=", src))
        return hs
    if isinstance(r, Contains) and isinstance(r.args[1], Interval):
        if negate:
            return None
        src = r if source is None else source
        hs = []
        for q in And.make_args(r.args[1].as_relational(r.args[0])):
            if q.has(S.Infinity, S.NegativeInfinity):
                continue
            h = relation_hyps(q, source=src)
            if h is None:
                return None
            hs += h
        return hs
    if not isinstance(r, Relational):
        return None
    if isinstance(r.lhs, MatrixExpr) or isinstance(r.rhs, MatrixExpr):
        return None
    if r.lhs.has(S.ImaginaryUnit) or r.rhs.has(S.ImaginaryUnit):
        return None
    src = r if source is None else source
    a, b = r.lhs, r.rhs
    if isinstance(r, Equality):
        if negate:
            return None
        return [Hyp(a - b, "=", src)]
    if isinstance(r, StrictGreaterThan):
        e, k = a - b, ">"
    elif isinstance(r, GreaterThan):
        e, k = a - b, ">="
    elif isinstance(r, StrictLessThan):
        e, k = b - a, ">"
    elif isinstance(r, LessThan):
        e, k = b - a, ">="
    else:
        return None
    if negate:
        # not (e > 0) is -e >= 0; not (e >= 0) is -e > 0.
        e, k = -e, (">=" if k == ">" else ">")
    return [Hyp(e, k, src)]


def set_bounds (S_):
    """(lower, upper) bounds of a set of numbers of SymPy, None for no
    bound, or None if it is not one of S.Naturals0, S.Naturals,
    S.Integers, S.Rationals, S.Reals, a Range or a finite set of real
    numbers."""
    from sympy import Range, FiniteSet
    if S_ == S.Naturals0:
        return S.Zero, None
    if S_ == S.Naturals:
        return S.One, None
    if S_ in (S.Integers, S.Rationals, S.Reals):
        return None, None
    if isinstance(S_, Range):
        if not S_:
            return None
        lo, hi = S_.inf, S_.sup
        return (lo if lo.is_finite else None,
                hi if hi.is_finite else None)
    if isinstance(S_, FiniteSet) and S_ and all(
            a.is_number and a.is_extended_real for a in S_.args):
        return S_.inf, S_.sup
    return None


def is_integer_set (S_):
    """Whether every element of the set of SymPy S_ is an integer."""
    from sympy import Range, FiniteSet
    if S_ in (S.Naturals0, S.Naturals, S.Integers):
        return True
    if isinstance(S_, Range):
        return S_.start.is_integer is True and (
            S_.step.is_integer is True)
    if isinstance(S_, FiniteSet):
        return all(a.is_integer is True for a in S_.args)
    return False


def integer_members (exprs):
    """The terms x of the premises x ∈ S (Contains) with S a set of
    integers (S.Naturals0, S.Integers, Range, {0, 1}): integers for
    by_omega, as Symbol("n", integer=True) is."""
    from sympy import Contains
    r = set()
    for e in exprs:
        if isinstance(e, Contains) and is_integer_set(e.args[1]):
            r.add(e.args[0])
    return r


# The terms known to be integers by the premises (integer_members),
# for the duration of a by_omega.
known_integers = set()


def linear_form (e):
    """(coefficients {atom: Fraction}, constant Fraction) of the
    expanded e, or None if a coefficient is not rational (a Float)."""
    e = expand(e)
    coef = {}
    const = Fraction(0)
    for t in Add.make_args(e):
        c, rest = t.as_coeff_Mul()
        if not c.is_Rational:
            return None
        c = Fraction(int(c.p), int(c.q))
        if rest == 1:
            const += c
        else:
            coef[rest] = coef.get(rest, Fraction(0)) + c
    return {k: v for k, v in coef.items() if v != 0}, const


def _combine (cs):
    # A linear combination of rows [(l, (coef, const, kind, prov))].
    coef, const, strict, prov = {}, Fraction(0), False, {}
    for l, (c, k0, kind, p) in cs:
        if l == 0:
            continue
        for a, v in c.items():
            coef[a] = coef.get(a, Fraction(0)) + l * v
        const += l * k0
        if kind == ">" and l > 0:
            strict = True
        for i, v in p.items():
            prov[i] = prov.get(i, Fraction(0)) + l * v
    coef = {a: v for a, v in coef.items() if v != 0}
    prov = {i: v for i, v in prov.items() if v != 0}
    return coef, const, strict, prov


def _contradiction (row):
    coef, const, kind, prov = row
    if coef:
        return False
    return const < 0 or (const == 0 and kind == ">")


def _key (row):
    # Rows that are positive multiples of each other are one.
    coef, const, kind, prov = row
    vals = list(coef.values()) + [const]
    m = max(abs(v) for v in vals) or Fraction(1)
    return (tuple(sorted(((str(a), v / m) for a, v in coef.items()))),
            const / m, kind)


def farkas_certificate (hyps, max_rows=4000):
    """A list of Fraction multipliers l_i for the Hyp's (>= 0 for the
    inequalities) whose combination is a contradiction (see the module
    docstring), or None.  By Gaussian elimination of the equations and
    Fourier-Motzkin elimination of the atoms; None also if the rows
    grow over max_rows.  The result is to be checked by
    check_certificate."""
    rows = []
    for i, h in enumerate(hyps):
        lf = linear_form(h.expr)
        if lf is None:
            continue
        rows.append((lf[0], lf[1], h.kind, {i: Fraction(1)}))

    def done (row):
        return [row[3].get(i, Fraction(0)) for i in range(len(hyps))]

    for r in rows:
        if r[2] != "=" and _contradiction(r):
            return done(r)
    # Equations: eliminate an atom of each from the other rows.
    eqs = [r for r in rows if r[2] == "="]
    ineqs = [r for r in rows if r[2] != "="]
    while eqs:
        e = eqs.pop()
        if not e[0]:
            if e[1] != 0:
                # c = 0 with c != 0: c*sign is the combination.
                l = Fraction(-1) if e[1] > 0 else Fraction(1)
                coef, const, strict, prov = _combine([(l, e)])
                return [prov.get(i, Fraction(0)) for i in range(len(hyps))]
            continue
        a = min(e[0], key=str)
        ae = e[0][a]

        def elim (r):
            b = r[0].get(a)
            if not b:
                return r
            coef, const, strict, prov = _combine([(Fraction(1), r),
                                                  (-b / ae, e)])
            return (coef, const, r[2], prov)
        eqs = [elim(r) for r in eqs]
        ineqs = [elim(r) for r in ineqs]
    for r in ineqs:
        if _contradiction(r):
            return done(r)
    # Fourier-Motzkin.
    seen = {}
    for r in ineqs:
        seen.setdefault(_key(r), r)
    ineqs = list(seen.values())
    while True:
        atoms = set()
        for r in ineqs:
            atoms |= set(r[0])
        if not atoms:
            return None
        def cost (a):
            p = sum(1 for r in ineqs if r[0].get(a, 0) > 0)
            n = sum(1 for r in ineqs if r[0].get(a, 0) < 0)
            return (p * n - p - n, str(a))
        a = min(atoms, key=cost)
        pos = [r for r in ineqs if r[0].get(a, 0) > 0]
        neg = [r for r in ineqs if r[0].get(a, 0) < 0]
        new = [r for r in ineqs if r[0].get(a, 0) == 0]
        for p, n in itertools.product(pos, neg):
            coef, const, strict, prov = _combine([(-n[0][a], p),
                                                  (p[0][a], n)])
            r = (coef, const, ">" if strict else ">=", prov)
            if _contradiction(r):
                return done(r)
            new.append(r)
        seen = {}
        for r in new:
            seen.setdefault(_key(r), r)
        ineqs = list(seen.values())
        if len(ineqs) > max_rows:
            return None


def check_certificate (hyps, cert):
    """Whether the multipliers cert prove that the Hyp's are
    contradictory: those of the inequalities are >= 0, and the sum of
    l_i*e_i expands (by SymPy) to a constant c < 0, or 0 with a
    positive multiplier of a strict hypothesis.  Returns c or None."""
    if cert is None or len(cert) != len(hyps):
        return None
    total = Integer(0)
    strict = False
    for h, l in zip(hyps, cert):
        if l == 0:
            continue
        if h.kind != "=" and l < 0:
            return None
        if h.kind == ">":
            strict = True
        total += Rational(l.numerator, l.denominator) * h.expr
    c = expand(total)
    if not c.is_Rational:
        return None
    if c < 0 or (c == 0 and strict):
        return c
    return None


def _cancelled (e):
    # e with the common factors of its fractions cancelled when that
    # makes it a polynomial, e.g. (u - x)*(1 - (u - y)/(u - x)) is
    # y - x (expand does not cancel u - x).  This is x/x = 1 of SymPy:
    # the terms of the hypotheses are taken to be defined.
    try:
        c = cancel(e)
    except Exception:
        return e
    if fraction(c)[1].is_number:
        return c
    return e


def product_hyps (hyps, hints=()):
    """The pairwise products of the inequalities among hyps (including
    squares), and the squares of the hint terms, as Hyp's (sources are
    ("product", h1, h2) and ("square", t))."""
    r = []
    ineqs = [h for h in hyps if h.kind != "="]
    for h1, h2 in itertools.combinations_with_replacement(ineqs, 2):
        k = ">" if h1.kind == ">" and h2.kind == ">" else ">="
        r.append(Hyp(_cancelled(h1.expr * h2.expr), k, ("product", h1, h2)))
    for t in hints:
        t = sympify(t)
        r.append(Hyp(t ** 2, ">=", ("square", t)))
    return r


def equation_products (hyps, rounds=2, limit=80):
    """The equations L = 0 among hyps times the terms m that turn an
    atom of them into a product that occurs in hyps (S for z - u = 0
    and S*z), as Hyp's with the source ("product", h, m)."""
    eqs = [h for h in hyps if h.kind == "="]
    r, seen = [], set()
    todo = list(hyps)
    for n in range(rounds if eqs else 0):
        terms = set()
        for h in todo:
            lf = linear_form(h.expr)
            if lf is not None:
                terms |= {t for t in lf[0] if isinstance(t, (Mul, Pow))}
        todo = []
        for k, h in enumerate(eqs):
            lf = linear_form(h.expr)
            if lf is None:
                continue
            for a in sorted(lf[0], key=str):
                for t in sorted(terms, key=str):
                    m = t / a
                    if a == t or a not in Mul.make_args(t) and not (
                            isinstance(t, Pow) and t.base == a
                            and t.exp.is_Integer and t.exp > 1) and not any(
                            isinstance(f, Pow) and f.base == a
                            and f.exp.is_Integer and f.exp > 1
                            for f in Mul.make_args(t)):
                        continue
                    if (k, m) in seen or len(r) >= limit:
                        continue
                    seen.add((k, m))
                    todo.append(Hyp(expand(m * h.expr), "=", (
                        "product", h, Hyp(m, None, str(m)))))
                    r.append(todo[-1])
    return r


def assumption_hyps (exprs):
    """Hyp's from the assumptions of SymPy of the atoms in exprs (x > 0
    for a positive x, exp(t) > 0, ...)."""
    r = []
    atoms = set()
    for e in exprs:
        lf = linear_form(e)
        if lf is not None:
            atoms |= set(lf[0])
    for a in sorted(atoms, key=str):
        if a.is_positive:
            r.append(Hyp(a, ">", "%s is positive (assumption)" % (a,)))
        elif a.is_nonnegative:
            r.append(Hyp(a, ">=", "%s is nonnegative (assumption)" % (a,)))
        elif a.is_negative:
            r.append(Hyp(-a, ">", "%s is negative (assumption)" % (a,)))
        elif a.is_nonpositive:
            r.append(Hyp(-a, ">=", "%s is nonpositive (assumption)" % (a,)))
    return r


def alpha_canonical (hyps):
    """The Hyp's with the terms that bind variables (sums, integrals,
    ...) equal up to the names of their bound variables made the same
    term (the first one met), so that they are one atom:
    Sum(f(i1), (i1, 1, n)) and Sum(f(i2), (i2, 1, n)).  Sound: such
    terms have the same value."""
    from .unif_tools import binder_parts
    from .logic_tools import alpha_key
    seen, ren = {}, {}
    for h in hyps:
        for e in preorder_traversal(h.expr):
            if e in ren or binder_parts(e) is None:
                continue
            k = alpha_key(e)
            if k not in seen:
                seen[k] = e
            elif seen[k] != e:
                ren[e] = seen[k]
    if not ren:
        return list(hyps)
    return [Hyp(h.expr.xreplace(ren), h.kind, h.source) for h in hyps]


def alpha_canonical_exprs (exprs):
    """The expressions with their binding terms equal up to the names
    of the bound variables made the same, as alpha_canonical."""
    hs = alpha_canonical([Hyp(sympify(e), "=", None) for e in exprs])
    return [h.expr for h in hs]


def symbol_sign_hyps (exprs, known=()):
    """Hyp's from the assumptions of SymPy of the symbols and the
    applied functions in exprs that have a sign (t > 0 for a positive
    t), other than those of known (Hyp's): the factors for the
    products (t·(L - a/t) >= 0 from a/t <= L)."""
    have = {h.expr for h in known}
    r = []
    terms = set()
    for e in exprs:
        terms |= e.free_symbols
        terms |= {a for a in e.atoms(AppliedUndef)}
    for a in sorted(terms, key=str):
        if a.is_positive and a not in have:
            r.append(Hyp(a, ">", "%s is positive (assumption)" % (a,)))
        elif a.is_nonnegative and not a.is_positive and a not in have:
            r.append(Hyp(a, ">=", "%s is nonnegative (assumption)" % (a,)))
        elif a.is_negative and -a not in have:
            r.append(Hyp(-a, ">", "%s is negative (assumption)" % (a,)))
        elif a.is_nonpositive and not a.is_negative and -a not in have:
            r.append(Hyp(-a, ">=", "%s is nonpositive (assumption)" % (a,)))
    return r


def linarith_refute (hyps, products=False, hints=(), max_rows=4000):
    """A checked refutation of the Hyp's: (certificate, hyps used,
    constant) where hyps used includes the assumptions and products
    added, or None.  See the module docstring."""
    hs = alpha_canonical(hyps)
    hs = hs + assumption_hyps([h.expr for h in hs])
    tries = [hs]
    if products or hints:
        if products:
            # The signs of the symbols are factors too.
            hs = hs + symbol_sign_hyps([h.expr for h in hs], hs)
        tries.append(hs + product_hyps(hs if products else [], hints))
        if products:
            es = equation_products(tries[-1])
            if es:
                tries.append(tries[-1] + es)
    for t in tries:
        cert = farkas_certificate(t, max_rows=max_rows)
        c = check_certificate(t, cert)
        if c is not None:
            return cert, t, c
    return None


def source_str (h, show=str):
    """What the Hyp h came from, as text (show shows a relation)."""
    s = h.source
    if isinstance(s, tuple) and s and s[0] == "product":
        return "(%s)·(%s)" % (source_str(s[1], show), source_str(s[2], show))
    if isinstance(s, tuple) and s and s[0] == "square":
        return "(%s)**2 >= 0" % (s[1],)
    if isinstance(s, tuple) and s and s[0] == "negated":
        return "%s [negated conclusion]" % show(s[1])
    if isinstance(s, str):
        return s
    return show(s)


def certificate_str (cert, hyps, show=str):
    """The certificate as l1·(H1) + l2·(H2) - ..."""
    r = ""
    for l, h in zip(cert, hyps):
        if l == 0:
            continue
        if r:
            r += " - " if l < 0 else " + "
        elif l < 0:
            r += "-"
        r += "%s·(%s)" % (abs(l), source_str(h, show))
    return r


# Integer linear arithmetic (omega of Lean, without its dark shadow).
#
# When every atom of a relation is an integer (as SymPy knows it:
# Symbol("n", integer=True), ...), it can be tightened: E > 0 is E >= 1,
# and with E = g*F + c (F with coprime integer coefficients) E >= 0 is
# F >= ceil(-c/g).  The search is Fourier-Motzkin as above, with every
# row tightened when it can be; it finds n > 0 ⊢ n >= 1 and 2*n = 1 ⊢ ⊥,
# but it is not complete for the integers.  Its result is a derivation,
# a list of steps ("hyp", i), ("comb", [(l, j), ...]) and ("tighten",
# j), which check_derivation recomputes with SymPy.

def _integer_atoms (coef):
    return all(a.is_integer is True or a in known_integers for a in coef)


def tighten (expr, kind):
    """The tightened relation (expr', ">=") of expr > 0 or expr >= 0
    when all its atoms are integers, or None (also when it would not
    change)."""
    lf = linear_form(expr)
    if lf is None:
        return None
    coef, const = lf
    if not coef or not _integer_atoms(coef):
        return None
    from math import gcd, lcm
    m = 1
    for v in coef.values():
        m = lcm(m, v.denominator)
    ints = {a: int(v * m) for a, v in coef.items()}
    g = 0
    for v in ints.values():
        g = gcd(g, abs(v))
    c = const * m
    # E*m = g*F + c >= 0 (or > 0): F >= -c/g (or > -c/g).
    b = -c / g
    if kind == ">=":
        bound = -((-b.numerator) // b.denominator)  # ceil
    else:
        bound = b.numerator // b.denominator + 1    # floor + 1
    F = Add(*[Integer(v // g) * a for a, v in ints.items()])
    new = F - Integer(bound)
    if kind == ">=" and g == 1 and m == 1 and bound == -c:
        return None
    return expand(new), ">="


def _row (expr, kind):
    lf = linear_form(expr)
    if lf is None:
        return None
    return lf[0], lf[1], kind


def omega_refute (hyps, max_rows=4000):
    """A derivation of a contradiction from the Hyp's with integer
    tightening (see above), or None.  Equations are used as two
    inequalities."""
    steps = []
    exprs = []

    def add (step, expr, kind):
        steps.append(step)
        exprs.append((expr, kind))
        return len(steps) - 1

    rows = []

    def push (j):
        expr, kind = exprs[j]
        t = tighten(expr, kind)
        if t is not None:
            j = add(("tighten", j), t[0], t[1])
            expr, kind = t
        r = _row(expr, kind)
        if r is None:
            return None
        rows.append((r, j))
        coef, const, kind = r
        if not coef and (const < 0 or (const == 0 and kind == ">")):
            return j
        return None

    for i, h in enumerate(hyps):
        if linear_form(h.expr) is None:
            continue
        if h.kind == "=":
            for k, e in enumerate((h.expr, -h.expr)):
                j = add(("hyp", i, k), e, ">=")
                r = push(j)
                if r is not None:
                    return steps[:r + 1]
        else:
            j = add(("hyp", i, 0), h.expr, h.kind)
            r = push(j)
            if r is not None:
                return steps[:r + 1]

    def key (r):
        coef, const, kind = r
        return (tuple(sorted((str(a), v) for a, v in coef.items())),
                const, kind)

    while True:
        seen = {}
        for r, j in rows:
            seen.setdefault(key(r), (r, j))
        cur = list(seen.values())
        atoms = set()
        for (coef, const, kind), j in cur:
            atoms |= set(coef)
        if not atoms:
            return None
        def cost (a):
            p = sum(1 for (c, k0, kd), j in cur if c.get(a, 0) > 0)
            n = sum(1 for (c, k0, kd), j in cur if c.get(a, 0) < 0)
            return (p * n - p - n, str(a))
        a = min(atoms, key=cost)
        pos = [(r, j) for r, j in cur if r[0].get(a, 0) > 0]
        neg = [(r, j) for r, j in cur if r[0].get(a, 0) < 0]
        rows = [(r, j) for r, j in cur if r[0].get(a, 0) == 0]
        for (rp, jp), (rn, jn) in itertools.product(pos, neg):
            lp, ln = -rn[0][a], rp[0][a]
            e = expand(Rational(lp.numerator, lp.denominator)
                       * exprs[jp][0]
                       + Rational(ln.numerator, ln.denominator)
                       * exprs[jn][0])
            kind = ">" if ">" in (exprs[jp][1], exprs[jn][1]) else ">="
            j = add(("comb", [(lp, jp), (ln, jn)]), e, kind)
            r = push(j)
            if r is not None:
                return _used(steps, r)
        if len(rows) > max_rows:
            return None


def _used (steps, last):
    # The steps that the last one rests on, renumbered.
    need = set()
    stack = [last]
    while stack:
        j = stack.pop()
        if j in need:
            continue
        need.add(j)
        s = steps[j]
        if s[0] == "comb":
            stack += [k for l, k in s[1]]
        elif s[0] == "tighten":
            stack.append(s[1])
    order = sorted(need)
    new = {j: n for n, j in enumerate(order)}
    r = []
    for j in order:
        s = steps[j]
        if s[0] == "comb":
            r.append(("comb", [(l, new[k]) for l, k in s[1]]))
        elif s[0] == "tighten":
            r.append(("tighten", new[s[1]]))
        else:
            r.append(s)
    return r


def check_derivation (hyps, steps):
    """Recompute a derivation of omega_refute with SymPy; the list of
    the relations (expr, kind) of its steps if its last one is a
    contradiction, or None."""
    if not steps:
        return None
    vals = []
    for s in steps:
        if s[0] == "hyp":
            i, k = s[1], s[2]
            h = hyps[i]
            if h.kind == "=":
                vals.append((h.expr if k == 0 else -h.expr, ">="))
            elif k == 0:
                vals.append((h.expr, h.kind))
            else:
                return None
        elif s[0] == "comb":
            total = Integer(0)
            kind = ">="
            for l, j in s[1]:
                if l < 0 or j >= len(vals):
                    return None
                if l > 0 and vals[j][1] == ">":
                    kind = ">"
                total += Rational(l.numerator, l.denominator) * vals[j][0]
            vals.append((expand(total), kind))
        elif s[0] == "tighten":
            if s[1] >= len(vals):
                return None
            t = tighten(*vals[s[1]])
            if t is None:
                return None
            vals.append(t)
        else:
            return None
    c, kind = vals[-1]
    c = expand(c)
    if c.is_Rational and (c < 0 or (c == 0 and kind == ">")):
        return vals
    return None
