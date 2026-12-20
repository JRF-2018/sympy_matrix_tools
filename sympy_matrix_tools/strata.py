# -*- coding: utf-8 -*-
"""Levels (strata) of the variables of a formula, the guard against
Russell's and Curry's paradoxes without types.

smt has no types: a variable may be applied (T(x)), be an argument
(iterate(T, n, x)), or be equal to a term (y = T).  With no other
rule, x(x) can be made, directly or through an instance, a rewriting
or a unification, and then Russell's paradox (∃R. ∀x. R(x) ↔ ¬x(x)) or
Curry's.  The check here gives each variable a level, from its uses,
as a simple type theory would, with one level for each argument place
and for the value of each function (a rank):

  * an application h(a1, ..., an) puts ai at the level of the i-th
    place of h, and its value at the level of the value of h; a
    variable h is above its places and its value (a predicate's value,
    a truth value, is at level 0);
  * a constant (an undefined function of SymPy: iterate, Un, f, ...;
    or a free symbol applied, such as mem of facts.zf) has the same
    levels at every use in a proof: it is monomorphic (since 0.73.0;
    before, a constant took any level, and a "bridge" ∀A x. x ∈ A ↔
    A(x) with ZF gave ⊥);
  * the two sides of an equation have the same level, at each equation
    (= is not one constant);
  * arithmetic (x + 1, exp(x), Sum, ...) has level 0;
  * a λ-term λx. t is above x and above t; each binder (∀, ∃, λ, Sum,
    ...) has its own variables.

A formula is stratified if such levels exist.  x(x) is not (x above
x).  The check is made on every formula that parse_formula reads,
every statement of a Theorem, and in a proof, on the statement, the
theorems it uses and every proofstate after a step, together: each
verified theorem keeps a summary of the levels that its statement and
its proof put on the constants (Strata.summary), which the proofs that
use it add to theirs.  So it holds whatever rule made a formula, and
across theorems (since 0.72.0; across theorems since 0.73.0).

In ZF (facts.zf), sets are individuals and x ∈ x is mem(x, x), which
is stratified; mem then takes sets in both places, and an axiom that
makes its second place a predicate (A(x)) is refused with it.
"""

__version__ = '0.73.1' # Time-stamp: <2026-12-20T16:47:38Z>

from itertools import count as _count
from sympy import Basic, Lambda, Symbol, Tuple
from sympy.core.relational import Equality
from sympy.core.function import UndefinedFunction
from sympy.assumptions import AppliedPredicate


class StratificationError (TypeError):
    """A formula whose variables have no levels (x(x), ...)."""


def _quantifier (e):
    return isinstance(e, AppliedPredicate) and \
        str(e.function) in ("Q.ForAll", "Q.Exists") and \
        e.arguments and isinstance(e.arguments[0], Lambda)


ZERO = ("0",)
_bound_ids = _count()


def _global (k):
    # Keys that mean the same thing in every formula: free symbols,
    # the places and values of constants and of free heads, and 0.
    if k == ZERO:
        return True
    if k[0] == "free":
        return True
    if k[0] in ("pos", "ret"):
        return _global(k[1])
    if k[0] == "const":
        return True
    return False


class Strata:
    """A set of constraints on levels: equalities (union-find) and
    "above" pairs, over keys for free symbols, bound variables, the
    places and values of heads, and 0."""

    def __init__ (self):
        self.parent = {}
        self.above = set()
        self.names = {ZERO: "an individual (level 0)"}
        self._summary = None

    def copy (self):
        r = Strata()
        r.parent = dict(self.parent)
        r.above = set(self.above)
        r.names = dict(self.names)
        return r

    def find (self, a):
        p = self.parent
        while p.get(a, a) != a:
            p[a] = p.get(p[a], p[a])
            a = p[a]
        return a

    def union (self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.parent[a] = b

    def gt (self, a, b):
        self.above.add((a, b))

    # Building --------------------------------------------------------

    def add (self, f):
        """Add the constraints of the formula f."""
        self._summary = None
        if isinstance(f, Basic):
            self._term(f, {})
        return self

    def _node (self, v, env):
        if v in env:
            return env[v]
        k = ("free", v)
        self.names.setdefault(k, str(v))
        return k

    def _fresh (self, v):
        k = ("bound", next(_bound_ids))
        self.names[k] = str(v)
        return k

    def _head_key (self, h, env):
        if isinstance(h, UndefinedFunction):
            k = ("const", h.__name__)
            self.names.setdefault(k, h.__name__)
            return k, False
        return self._node(h, env), True

    def _apply (self, hk, is_var, args, env, formula):
        for i, a in enumerate(args):
            pk = ("pos", hk, i)
            self.names.setdefault(pk, "place %d of %s" % (
                i + 1, self.names.get(hk, "?")))
            self.union(pk, self._term(a, env))
            if is_var:
                self.gt(hk, pk)
        if formula:
            if is_var:
                self.gt(hk, ZERO)
            return ZERO
        rk = ("ret", hk)
        self.names.setdefault(rk, "the value of %s" % self.names.get(hk,
                                                                     "?"))
        if is_var:
            self.gt(hk, rk)
        return rk

    def _term (self, t, env):
        from .apply import Apply, PredApply
        from .unif_tools import binder_parts
        if isinstance(t, Symbol) or (getattr(t, 'is_Symbol', False)
                                     and not t.args):
            return self._node(t, env)
        if getattr(t, 'is_Matrix', False) and not t.args:
            return self._node(t, env)
        if isinstance(t, Lambda):
            env2 = dict(env)
            lam = self._fresh("λ")
            for v in t.signature:
                k = self._fresh(v)
                env2[v] = k
                self.gt(lam, k)
            self.gt(lam, self._term(t.expr, env2))
            return lam
        if _quantifier(t):
            lam = t.arguments[0]
            env2 = dict(env)
            for v in lam.signature:
                env2[v] = self._fresh(v)
            self._term(lam.expr, env2)
            return ZERO
        if isinstance(t, Apply):
            h = t.function
            if isinstance(h, Symbol) or getattr(h, 'is_Symbol', False):
                hk, is_var = self._head_key(h, env)
                return self._apply(hk, is_var, t.arguments, env,
                                   isinstance(t, PredApply))
            self._term(h, env)
            for a in t.arguments:
                self._term(a, env)
            return ZERO
        if isinstance(type(t), UndefinedFunction):
            hk, _ = self._head_key(type(t), env)
            return self._apply(hk, False, t.args, env, False)
        if isinstance(t, Equality):
            self.union(self._term(t.lhs, env), self._term(t.rhs, env))
            return ZERO
        try:
            bp = binder_parts(t)
        except Exception:
            bp = None
        if bp is not None:
            vs, items, _ = bp
            env2 = dict(env)
            for v in vs:
                env2[v] = self._fresh(v)
            for a, k in items:
                if isinstance(a, Basic):
                    self._term(a, env2)
            return ZERO
        for a in t.args:
            if isinstance(a, Basic):
                self._term(a, env)
        return ZERO

    # Checking --------------------------------------------------------

    def _close (self):
        # Heads at one level have the same places and value: from f = g
        # (mem2 = mem), the places of f and g are one (congruence;
        # since 0.73.1).  Repeat until nothing changes.
        keys = set(self.names) | set(self.parent) \
            | {a for p in self.above for a in p}
        while True:
            seen = {}
            changed = False
            for k in keys:
                if k[0] == "pos":
                    sig = ("pos", self.find(k[1]), k[2])
                elif k[0] == "ret":
                    sig = ("ret", self.find(k[1]))
                else:
                    continue
                if sig in seen:
                    if self.find(seen[sig]) != self.find(k):
                        self.union(seen[sig], k)
                        changed = True
                else:
                    seen[sig] = k
            if not changed:
                return

    def _graph (self):
        self._close()
        edges = {}
        for h, a in self.above:
            edges.setdefault(self.find(h), set()).add(self.find(a))
        return edges

    def _label (self, c):
        ks = [k for k in set(self.names) | set(self.parent)
              if self.find(k) == c]
        def rank (k):
            # Free symbols, then the places of constants, then the
            # others (bound variables), for the explanation.
            if k[0] == "free":
                return 0
            if k[0] in ("pos", "ret") and _global(k):
                return 1
            return 2
        ks = sorted(ks, key=lambda k: (rank(k), self.names.get(k, "?")))
        ms = []
        for k in ks:
            m = self.names.get(k, "?")
            if m != "λ" and m not in ms:
                ms.append(m)
        if not ms:
            return "a λ-term"
        return " = ".join(ms[:2])

    def problem (self):
        """None if the constraints have a solution, else a short text
        (a cycle: "T above T")."""
        edges = self._graph()
        color = {}
        stack = []

        def dfs (u):
            color[u] = 1
            stack.append(u)
            for v in edges.get(u, ()):
                if color.get(v, 0) == 1:
                    return stack[stack.index(v):] + [v]
                if color.get(v, 0) == 0:
                    r = dfs(v)
                    if r:
                        return r
            stack.pop()
            color[u] = 2
            return None

        import sys
        old = sys.getrecursionlimit()
        sys.setrecursionlimit(max(old, 20000))
        try:
            for u in list(edges):
                if color.get(u, 0) == 0:
                    cyc = dfs(u)
                    if cyc:
                        return " above ".join(self._label(c) for c in cyc)
        finally:
            sys.setrecursionlimit(old)
        return None

    # Summaries -------------------------------------------------------

    def summary (self):
        """The constraints on the global keys (free symbols, constants,
        0) that follow from these: equalities and "above" (through any
        path), as a frozenset of ("eq", a, b) and ("gt", a, b)."""
        if self._summary is not None:
            return self._summary
        self._close()
        keys = [k for k in set(self.names) | set(self.parent)
                | {a for p in self.above for a in p} if _global(k)]
        cls = {}
        for k in keys:
            cls.setdefault(self.find(k), []).append(k)
        r = set()
        for c, ks in cls.items():
            for k in ks[1:]:
                r.add(("eq", ks[0], k))
        edges = self._graph()
        for c, ks in cls.items():
            seen = set()
            todo = list(edges.get(c, ()))
            while todo:
                u = todo.pop()
                if u in seen:
                    continue
                seen.add(u)
                todo.extend(edges.get(u, ()))
            for u in seen:
                if u in cls:
                    r.add(("gt", ks[0], cls[u][0]))
        names = {k: self.names.get(k, str(k)) for k in keys}
        self._summary = (frozenset(r), names)
        return self._summary

    def merge (self, summary):
        """Add a summary (of another Strata)."""
        self._summary = None
        cons, names = summary
        for k, v in names.items():
            self.names.setdefault(k, v)
        for kind, a, b in cons:
            if kind == "eq":
                self.union(a, b)
            else:
                self.gt(a, b)
        return self

    @classmethod
    def from_summary (cls, summary):
        return cls().merge(summary)


def stratify_problem (f):
    """None if f is stratified (see the module), else a short text
    that says why not (a cycle of variables)."""
    if not isinstance(f, Basic):
        return None
    return Strata().add(f).problem()


def check_stratified (f, what="formula"):
    """Raise StratificationError if f is not stratified."""
    p = stratify_problem(f)
    if p is not None:
        raise StratificationError(_message(what, p))


def _message (what, p):
    return ("%s is not stratified: %s (a variable would be applied to "
            "itself, directly or through equations or a constant used at "
            "two levels: Russell's paradox; smt has no types).  For sets "
            "of sets, use the sets of facts.zf (x ∈ x is a formula there),"
            " and do not mix them with sets as predicates (A(x))."
            % (what, p))


# The Strata of the proofs being verified (Theorem.verify), innermost
# last, for the steps and for auto.
current = []


def candidate_problem (f):
    """For auto: None if f is stratified with the proof being verified
    (its summary), else why not."""
    if not current:
        return stratify_problem(f)
    st = Strata.from_summary(current[-1].summary())
    st.add(f)
    return st.problem()
