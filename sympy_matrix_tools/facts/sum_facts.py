# -*- coding: utf-8 -*-
"""Facts about finite sums Sum(f(i), (i, 1, n)), and by_formula, which
proves a closed form of a sum.

The sums are those of SymPy.  For n < 1, SymPy's Sum(f(i), (i, 1, n))
is not empty but follows Karr's convention (Sum(f(i), (i, 1, n)) =
-Sum(f(i), (i, n + 1, 0))), under which the linearity and sum_succ hold
for every integer n; the bounds need n >= 0.  The index of a sum may
have any name: sums equal up to the names of their indices are equal
(since 0.65.0).

>>> from sympy_matrix_tools.facts import sums
>>> sums.sum_succ
axiom sum_succ: ∀f n. Sum(f(i), (i, 1, n + 1)) = Sum(f(i), (i, 1, n)) + f(n + 1)
"""

__version__ = '0.78.0' # Time-stamp: <2026-12-25T13:58:01Z>

from sympy import Sum, Equality, expand, cancel, Integer, Symbol
from . import Pack

sums = Pack("sums")

# The bounds n and k are integers (n : ℕ in Mathlib): a goal's n must be
# Symbol("n", integer=True) for the lemmas to apply (as for
# by_formula), and n*exp(x) is not taken for Sum(c, (i, 1, n)).  So is
# the index i (since 0.78.0): the subgoal ∀i. f(i) <= g(i) is about the
# integers i, and a premise about them applies to it.
_INT = {v: Symbol(v, integer=True) for v in ("n", "k", "m", "i")}


def _A (name, statement, cite, tags=()):
    return sums.axiom(name, statement, cite, tags=tags, symbols=_INT)


# The linearity holds for any bounds m and n (Karr's convention).
_A("sum_add", "∀f g m n. Sum(f(i) + g(i), (i, m, n)) = "
   "Sum(f(i), (i, m, n)) + Sum(g(i), (i, m, n))",
   "Mathlib: Finset.sum_add_distrib")
_A("sum_sub", "∀f g m n. Sum(f(i) - g(i), (i, m, n)) = "
   "Sum(f(i), (i, m, n)) - Sum(g(i), (i, m, n))",
   "Mathlib: Finset.sum_sub_distrib")
_A("mul_sum", "∀c f m n. Sum(c*f(i), (i, m, n)) = c*Sum(f(i), (i, m, n))",
   "Mathlib: Finset.mul_sum (←)", tags=("simp",))
_A("sum_const", "∀c n. Sum(c, (i, 1, n)) = n*c",
   "Mathlib: Finset.sum_const, card_range", tags=("simp",))
_A("sum_succ", "∀f n. Sum(f(i), (i, 1, n + 1)) = "
   "Sum(f(i), (i, 1, n)) + f(n + 1)", "Mathlib: Finset.sum_range_succ")
_A("sum_le_sum", "∀f g n. [n >= 0] ∧ (∀i. [1 <= i] ∧ [i <= n] → "
   "[f(i) <= g(i)]) → [Sum(f(i), (i, 1, n)) <= Sum(g(i), (i, 1, n))]",
   "Mathlib: Finset.sum_le_sum", tags=("gcongr",))
_A("sum_nonneg", "∀f n. [n >= 0] ∧ (∀i. [1 <= i] ∧ [i <= n] → "
   "[f(i) >= 0]) → [Sum(f(i), (i, 1, n)) >= 0]",
   "Mathlib: Finset.sum_nonneg", tags=("auto", "positivity"))
_A("single_le_sum", "∀f n k. (∀i. [1 <= i] ∧ [i <= n] → [f(i) >= 0]) "
   "∧ [1 <= k] ∧ [k <= n] → [f(k) <= Sum(f(i), (i, 1, n))]",
   "Mathlib: Finset.single_le_sum")
_A("sum_lt_sum", "∀f g n k. (∀i. [1 <= i] ∧ [i <= n] → [f(i) <= g(i)]) "
   "∧ [1 <= k] ∧ [k <= n] ∧ [f(k) < g(k)] → "
   "[Sum(f(i), (i, 1, n)) < Sum(g(i), (i, 1, n))]",
   "Mathlib: Finset.sum_lt_sum")


# Sums that agree term by term (Finset.sum_congr); see by_sum_congr.
# On a range m..n, m <= n + 1 is needed: for n < m - 1, SymPy's sum is
# minus the sum over n + 1..m - 1 (Karr's convention), outside m..n.
_A("sum_congr", "∀f g m n. (∀i. f(i) = g(i)) → "
   "Sum(f(i), (i, m, n)) = Sum(g(i), (i, m, n))",
   "Mathlib: Finset.sum_congr")
_A("sum_congr_on", "∀f g m n. [m <= n + 1] ∧ (∀i. [m <= i] ∧ [i <= n] → "
   "f(i) = g(i)) → Sum(f(i), (i, m, n)) = Sum(g(i), (i, m, n))",
   "Mathlib: Finset.sum_congr")
_A("sum_le_sum_on", "∀f g m n. [m <= n + 1] ∧ (∀i. [m <= i] ∧ "
   "[i <= n] → [f(i) <= g(i)]) → "
   "[Sum(f(i), (i, m, n)) <= Sum(g(i), (i, m, n))]",
   "Mathlib: Finset.sum_le_sum")


def _formula_parts (concl):
    # (Sum, F) of Sum(f, (i, a, n)) = F (either side), or None.
    if not isinstance(concl, Equality):
        return None
    for s, F in ((concl.lhs, concl.rhs), (concl.rhs, concl.lhs)):
        if isinstance(s, Sum) and len(s.limits) == 1:
            return s, F
    return None


def _zero (e):
    e = expand(e)
    return e == 0 or cancel(e) == 0


def formula_holds (s, F):
    """Whether Sum s = F for every integer n, s = Sum(f, (i, a, n)) with
    a variable n not in f or a: F(a - 1) = 0 and F(n + 1) - F(n) =
    f(n + 1), by SymPy's expansion (then both sides agree at a - 1 and
    change alike, by induction up and down; SymPy's sums follow Karr's
    convention below a).  n must be an integer, which the caller
    checks.  Returns the reason as text or None."""
    i, a, n = s.limits[0]
    f = s.function
    if not n.is_Symbol or n in f.free_symbols or n in a.free_symbols:
        return None
    if not _zero(F.xreplace({n: a - 1})):
        return None
    if not _zero(F.xreplace({n: n + 1}) - F - f.xreplace({i: n + 1})):
        return None
    return "F(%s) = 0 and F(%s + 1) - F(%s) = %s" % (
        a - 1, n, n, f.xreplace({i: n + 1}))


def by_formula (index=None):
    """A step that proves a closed form Sum(f(i), (i, a, n)) = F(n) of
    a sum (also F(n) = Sum(...)), where n is a variable, by induction
    on n: F(a - 1) = 0 and F(n + 1) - F(n) = f(n + 1), checked by
    SymPy's expansion.  n must be an integer as SymPy knows it
    (Symbol("n", integer=True)), or have a premise n >= ... (then the
    variable stands for an integer by the convention of the sums).
    It rests on sum_succ and induction (explain() lists sum_succ)."""
    from ..fol_arith import _closer
    from ..fol import _failure
    from ..logic_tools import get_syms_prems_concl, formula_str

    def prove (z, k, x):
        lvs, xprems, concl = get_syms_prems_concl(x)
        p = _formula_parts(concl)
        if p is None:
            return None
        s, F = p
        n = s.limits[0][2]
        if n.is_integer is not True:
            _failure[0] = "sum formula: %s is not known to be an integer " \
                "(give Symbol(%r, integer=True) in symbols)." % (n, str(n))
            return None
        why = formula_holds(s, F)
        if why is None:
            _failure[0] = "sum formula: %s is not a closed form of %s " \
                "(by F(a - 1) = 0 and F(n + 1) - F(n) = f(n + 1))." % (
                    F, s)
            return None
        return ["sum formula: %s, by induction on %s: %s, by SymPy's "
                "expansion" % (formula_str(x, turnstile=True), n, why)]
    return _closer("sum_formula", prove, index, [], [sums.sum_succ],
                   "sum formula failed.")


def _sum_terms (side, k):
    """The terms of side, a sum of c*Sum(f(i), (i, m, n)) (or 0), as
    (c*f(k), (m, n)) with the index renamed to k; None if a term has
    no sum, or more than one."""
    from sympy import Add, Mul
    r = []
    for t in Add.make_args(side):
        if t == 0:
            continue
        fs = Mul.make_args(t)
        ss = [f for f in fs if isinstance(f, Sum)]
        if len(ss) != 1 or len(ss[0].limits) != 1 \
           or len(ss[0].limits[0]) != 3:
            return None
        s = ss[0]
        c = Mul(*[f for f in fs if f is not s])
        i, m, n = s.limits[0]
        r.append((c * s.function.xreplace({i: k}), (m, n)))
    return r


def by_sum_congr (by=None, index=0, on=False):
    """A step for an equation or inequality between sums of the same
    range (Finset.sum_congr of Lean): each side is a sum of terms
    c*Sum(f(i), (i, m, n)) (or 0), with the same m and n.  The constant
    factors are moved in (mul_sum) and the sums added (sum_add), and
    the subgoal becomes the relation of the summands at a new integer
    index k: for an equation, ∀k. F(k) = G(k) (sum_congr), and with
    on=True or for <= and >=, ∀k. [m <= k] ∧ [k <= n] → F(k) <= G(k)
    with the subgoal m <= n + 1 (sum_congr_on, sum_le_sum_on; SymPy's
    sums are not empty for n < m - 1).  by, a tactic (e.g.
    by_linear_combination()), proves the summands' relation at once;
    m <= n + 1 is tried by linarith.  It rests on the axioms of sums
    (explain() lists those used)."""
    from sympy import Add, Le, Ge, Eq, And, Implies, Lambda
    from sympy.core.relational import Relational
    from ..fol import ForAll, _failure, _pick, _tactic, _notes, _solves, \
        _index_opt, by_linarith, by_omega
    from .. import fol as _fol
    from ..fol_arith import _replace, _first
    from ..logic_tools import get_syms_prems_concl, formula_str

    def fresh_k (x):
        used = {str(v.name) for v in x.atoms(Symbol)}
        j = 0
        while ("k" if j == 0 else "k%d" % j) in used:
            j += 1
        return Symbol("k" if j == 0 else "k%d" % j, integer=True)

    def proof (z):
        i = _pick(z, index)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        lvs, xprems, c = get_syms_prems_concl(x)
        if not isinstance(c, Relational) or c.rel_op not in (
                "==", "<=", ">="):
            _failure[0] = "sum_congr: the conclusion %s is not an " \
                "equation, <= or >= (for < see sum_lt_sum)." % c
            return None
        k = fresh_k(x)
        ls, rs = _sum_terms(c.lhs, k), _sum_terms(c.rhs, k)
        if ls is None or rs is None:
            _failure[0] = "sum_congr: each side must be a sum of terms " \
                "c*Sum(f(i), (i, m, n)) (or 0): %s." % formula_str(c)
            return None
        bounds = {b for _, b in ls + rs}
        if len(bounds) != 1:
            _failure[0] = "sum_congr: the sums have different ranges: " \
                "%s." % ", ".join("%s..%s" % b for b in bounds)
            return None
        m, n = bounds.pop()
        F = Add(*[t for t, _ in ls])
        G = Add(*[t for t, _ in rs])
        rel = c.func(F, G)
        ranged = on or c.rel_op != "=="
        if ranged:
            point = ForAll(Lambda(k, Implies(And(Le(m, k), Le(k, n)), rel)))
            side = Le(m, n + 1)
            used = sums.sum_le_sum_on if c.rel_op != "==" \
                else sums.sum_congr_on
        else:
            point = ForAll(Lambda(k, rel)) if rel != True else rel
            side = None
            used = sums.sum_congr
        new = []
        notes = ["sum_congr: %s, as the summands at %s: %s (%s)" % (
            formula_str(x, turnstile=True), k, formula_str(point),
            used.name)]
        def body (f):
            r = Implies(And(*xprems), f) if xprems else f
            return ForAll(Lambda(lvs, r)) if lvs else r
        if by is not None and point != True:
            _failure[0] = None
            if not _solves(by, body(point)):
                why = " " + _failure[0] if _failure[0] else ""
                _failure[0] = "sum_congr: %s did not prove %s.%s" % (
                    getattr(by, 'desc', '?'), formula_str(point), why)
                return None
            notes.append("  the summands by %s" % getattr(by, 'desc', '?'))
        elif point != True:
            new.append(((), point))
        if side is not None:
            if side == True or _solves(_first([by_linarith(), by_omega()]),
                                       body(side)):
                notes.append("  %s by linarith" % formula_str(side))
            else:
                new.insert(0, ((), side))
        _notes.extend(notes)
        # The linearity used: sums added, factors moved in.
        if len(ls) > 1 or len(rs) > 1:
            _fol._used_now.append(sums.sum_add)
        if any(not isinstance(t, Sum) for t in
               Add.make_args(c.lhs) + Add.make_args(c.rhs) if t != 0):
            _fol._used_now.append(sums.mul_sum)
        _fol._used_now.append(used)
        return _replace(z, i, new)

    opts = []
    if by is not None:
        opts.append(getattr(by, 'desc', '?'))
    if on:
        opts.append("on=True")
    t = _tactic(proof, "sum_congr(%s%s)" % (", ".join(opts),
                                            _index_opt(index)),
                list(getattr(by, 'uses', ())), index)
    return t
