# -*- coding: utf-8 -*-
"""Fact packs: named collections of facts for fol, with their sources.

A pack (Pack) holds axioms cited from the literature (cite=, e.g. the
name of the theorem of Mathlib) and lemmas proved from them.  Each
entry may have tags, as the attributes of Lean:

  "auto"        safe for by_auto (every variable of its premises is in
                its conclusion, so the search invents no term)
  "simp"        a rewrite for by_simp (an equation whose right side is
                not larger than its left side, and which SymPy does not
                turn back)
  "gcongr", "positivity"   facts of monotonicity and of signs (the
                tactics by_gcongr and by_positivity have the same rules
                built in; these entries name them)

The tags are checked when an entry is added.  pack.simp, pack.auto,
... are the lists of the entries with the tag, e.g. by_auto(*reals.auto)
and by_simp(*reals.simp); pack.find("exp(_) <= exp(_)") finds entries
by a pattern of their statements.  check_numerically(th) checks an
entry with random values: a wrong direction or a missing condition is
found so (tests run it on every entry).

The terms are real numbers, as for by_linarith.  The packs:

  facts.reals   order, exp, log, sqrt, abs, squares
  facts.sums    finite sums Sum(f(i), (i, 1, n)): linearity, bounds,
                the last term; sums.by_formula() proves a closed form
"""

__version__ = '0.77.0' # Time-stamp: <2026-12-22T16:57:37Z>

import random
from sympy import Symbol, Lambda, Rational, Integer, Sum, Product, \
    Equality, Implies, And, Or, Not, preorder_traversal, sympify, N, true, \
    false
from sympy.core.relational import Relational
from ..fol import Theorem, ForAll
from ..apply import Apply
from ..logic_tools import get_syms_prems_concl, formula_str, is_ForAll
from ..logic_parser import match_pattern


TAGS = ("auto", "simp", "gcongr", "positivity")


def _size (e):
    # The number of operations (SymPy's count_ops), then of nodes.
    from sympy import count_ops
    return (count_ops(e), sum(1 for _ in preorder_traversal(e)) - 1)


def _grows (l, r):
    # Whether r is larger than l: more operations, or as many and more
    # nodes than one more (-x for Abs(x) is not larger).
    (ol, nl), (orr, nr) = _size(l), _size(r)
    return orr > ol or (orr == ol and nr > nl + 1)


class Pack:
    """A named collection of facts (see the module docstring)."""

    def __init__ (self, name, normal_form=None):
        self.name = name
        self.normal_form = normal_form
        self.entries = {}

    def _add (self, th, tags):
        for t in tags:
            if t not in TAGS:
                raise ValueError("%s: unknown tag %r." % (th.name, t))
        if "simp" in tags:
            _check_simp(th, self.normal_form)
        if "auto" in tags:
            _check_auto(th)
        th.tags = tuple(tags)
        th.pack = self.name
        self.entries[th.name] = th
        return th

    def axiom (self, name, statement, cite, tags=(), symbols=None):
        """Add an axiom cited from cite (a source, e.g. "Mathlib:
        Real.exp_pos")."""
        if not cite or not isinstance(cite, str):
            raise ValueError("%s: an axiom of a pack needs cite=, its "
                             "source as a string." % name)
        return self._add(Theorem(name, statement, axiom=True, cite=cite,
                                 symbols=symbols), tags)

    def lemma (self, name, statement, proof, tags=(), symbols=None,
               cite=None):
        """Add a lemma proved by proof (verified at once); cite, if
        given, names the same theorem in a library (e.g. "Mathlib:
        Set.Subset.trans")."""
        th = Theorem(name, statement, proof, symbols=symbols, cite=cite)
        th.verify()
        return self._add(th, tags)

    def __getattr__ (self, name):
        entries = self.__dict__.get('entries', {})
        if name in entries:
            return entries[name]
        if name in TAGS:
            return self.tagged(name)
        raise AttributeError("%s has no entry %s." % (
            self.__dict__.get('name', 'pack'), name))

    def __iter__ (self):
        return iter(self.entries.values())

    def __len__ (self):
        return len(self.entries)

    def tagged (self, tag):
        return [th for th in self.entries.values() if tag in th.tags]

    def find (self, pattern, symbols=None):
        """The entries whose statement (or a part of it, the
        conclusion or a premise) matches the pattern, e.g.
        "exp(_) <= exp(_)" (see the patterns of docs/fol.md)."""
        # A relation may be written without the brackets of the
        # formulas: "exp(_) <= exp(_)" is "[exp(_) <= exp(_)]".
        pats = [pattern]
        if not pattern.lstrip().startswith("["):
            pats.append("[%s]" % pattern)
        r = []
        for th in self.entries.values():
            vs, prems, concl = get_syms_prems_concl(th.statement)
            parts = [th.statement, concl] + list(prems)
            if any(_matches(q, p, symbols) for q in pats for p in parts):
                r.append(th)
        return r

    def table (self):
        """The entries as lines: name, tags, statement, source."""
        return "\n".join("%s [%s]: %s%s" % (
            th.name, ", ".join(th.tags), th.source or formula_str(th.given),
            " (%s)" % th.cite if th.cite else "")
            for th in self.entries.values())

    def __repr__ (self):
        return "<Pack %s: %d entries>" % (self.name, len(self.entries))


def _matches (pattern, f, symbols):
    try:
        return bool(match_pattern(pattern, f, symbols=symbols))
    except Exception:
        return False


def _parts (th):
    st = th.statement
    if st == True:
        raise ValueError("%s: SymPy computes it to True; it says nothing "
                         "(SymPy does it by itself)." % th.name)
    return get_syms_prems_concl(st)


def _check_simp (th, normal_form):
    vs, prems, concl = _parts(th)
    if not isinstance(concl, Equality):
        raise ValueError("%s: a simp entry must be an equation." % th.name)
    l, r = concl.lhs, concl.rhs
    if _grows(l, r):
        raise ValueError("%s: the right side %s is larger than the left "
                         "side %s; a simp rewrite must not grow."
                         % (th.name, r, l))
    if sympify(r) == l:
        raise ValueError("%s: SymPy turns the right side back into the "
                         "left side." % th.name)
    if normal_form is not None and normal_form(l) != l:
        raise ValueError("%s: the left side %s is not in the normal form "
                         "of the pack (%s); write it so, or it never "
                         "matches." % (th.name, l, normal_form(l)))


def _check_auto (th):
    vs, prems, concl = _parts(th)
    inc = concl.free_symbols if hasattr(concl, 'free_symbols') else set()
    for p in prems:
        extra = (p.free_symbols & set(vs)) - inc
        if extra:
            raise ValueError("%s: the premise %s has %s, which is not in "
                             "the conclusion; by_auto would have to "
                             "invent it, so it cannot be tagged auto."
                             % (th.name, formula_str(p), ", ".join(
                                 str(v) for v in extra)))


# Numerical checks ----------------------------------------------------

def _kinds (vs, st):
    # "function", "integer" or "real" for each variable.
    funcs = {a.function for a in st.atoms(Apply)}
    ints = set()
    # The arguments of the function variables are indices.
    for a in st.atoms(Apply):
        if a.function in vs:
            for b in a.args[1:]:
                ints |= b.free_symbols
    for s in st.atoms(Sum, Product):
        for l in s.limits:
            for b in l[1:]:
                ints |= b.free_symbols
    r = {}
    for v in vs:
        if v in funcs:
            r[v] = "function"
        elif v in ints or v.is_integer:
            r[v] = "integer"
        else:
            r[v] = "real"
    return r


def _sample (kind, rng):
    if kind == "function":
        x = Symbol("x")
        cs = [Rational(rng.randint(-20, 20), rng.randint(1, 5))
              for _ in range(3)]
        return Lambda(x, cs[0] + cs[1] * x + cs[2] * x ** 2)
    if kind == "integer":
        # Negative ones too: a sum to n < 1 is not empty in SymPy
        # (Karr's convention), so a fact about sums may need n >= 0.
        return Integer(rng.randint(-3, 5))
    return Rational(rng.randint(-40, 40), rng.randint(1, 8))


def _truth (f, tol=1e-9):
    """True, False or None (not decided) of a closed formula, computed
    numerically; a premise ∀i. C → P is computed for the integers i in
    -6..8 (enough for the sums of the checks, whose bounds are in
    -3..5)."""
    if f is true or f == True:
        return True
    if f is false or f == False:
        return False
    if is_ForAll(f):
        lam = f.arguments[0]
        vs = lam.signature
        if len(vs) != 1:
            return None
        for k in range(-6, 9):
            t = _truth(lam.expr.xreplace({vs[0]: Integer(k)}), tol)
            if t is not True:
                return t
        return True
    if isinstance(f, Implies):
        a = _truth(And(*f.args[:-1]), tol)
        if a is False:
            return True
        b = _truth(f.args[-1], tol)
        if a is True:
            return b
        return True if b is True else None
    if isinstance(f, And):
        ts = [_truth(a, tol) for a in f.args]
        if False in ts:
            return False
        return None if None in ts else True
    if isinstance(f, Or):
        ts = [_truth(a, tol) for a in f.args]
        if True in ts:
            return True
        return None if None in ts else False
    if isinstance(f, Not):
        t = _truth(f.args[0], tol)
        return None if t is None else not t
    if isinstance(f, Relational):
        try:
            d = N((f.lhs - f.rhs).doit(), 30)
        except Exception:
            return None
        if not d.is_number or d.has(Symbol) or not d.is_real:
            return None
        d = float(d)
        op = f.rel_op
        if op == "==":
            return abs(d) < tol
        if op == "!=":
            return abs(d) >= tol
        if op in (">", ">="):
            return d > -tol if op == ">=" else d > tol
        return d < tol if op == "<=" else d < -tol
    return None


def check_numerically (th, trials=40, seed=0, return_values=None):
    """Check a theorem ∀vs. P → C with random values (rational reals,
    small integers for the bounds of sums, quadratic functions for the
    functions): a list of the values for which P holds and C fails
    (empty if none), and the number of values for which P held.  A
    check, not a proof."""
    rng = random.Random(seed)
    vs, prems, concl = get_syms_prems_concl(th.statement)
    kinds = _kinds(vs, th.statement)
    bad = []
    good = 0
    for _ in range(trials * 5):
        if good >= trials:
            break
        vals = {v: _sample(kinds[v], rng) for v in vs}
        # Sometimes a function the same as an earlier one, for premises
        # such as ∀i. f(i) = g(i) (sum_congr).
        fs = [v for v in vs if kinds[v] == "function"]
        for j in range(1, len(fs)):
            if rng.random() < 0.3:
                vals[fs[j]] = vals[fs[rng.randrange(j)]]
        body = th.statement
        if is_ForAll(body):
            lam = body.arguments[0]
            body = lam.expr
        # The premises apart before the values: a false premise would
        # make P → C True as a whole, counted as a check (before
        # 0.68.0).
        parts = [body]
        if isinstance(body, Implies):
            parts = list(body.args)
            parts = sum([list(p.args) if isinstance(p, And) else [p]
                         for p in parts[:-1]], []) + [parts[-1]]
        # By name: the variables inside a quantified premise may be
        # other Symbol's of the same name.
        byname = {str(v.name): t for v, t in vals.items()}
        try:
            parts = [_beta(q.xreplace({a: byname[str(a.name)]
                                       for a in q.atoms(Symbol)
                                       if str(a.name) in byname}))
                     for q in parts]
        except Exception:
            continue
        ps, c = parts[:-1], parts[-1]
        pt = [_truth(p) for p in ps]
        if not all(t is True for t in pt):
            continue
        if return_values is not None:
            return_values.append(vals)
        ct = _truth(c)
        if ct is None:
            continue
        good += 1
        if ct is False:
            bad.append(vals)
    return bad, good


def _beta (f):
    # Apply(Lambda, args) to its body.
    def go (e):
        if e.is_Atom:
            return e
        args = [go(a) for a in e.args]
        if isinstance(e, Apply) and isinstance(args[0], Lambda):
            return args[0](*args[1:])
        if isinstance(e, Lambda):
            return e
        try:
            return e.func(*args)
        except Exception:
            return e
    return go(f)


# The packs (after Pack, which they use).
from .real_facts import reals
from .sum_facts import sums, by_formula, by_sum_congr
from .nat_facts import nats, iterate
from .set_facts import sets
from .zf_facts import zf, ZF, by_mem_unfold
