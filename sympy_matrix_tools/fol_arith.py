# -*- coding: utf-8 -*-
"""Arithmetic tactics of fol beyond linarith, after Lean's:

  by_positivity          positivity     0 < e, 0 <= e, e ≠ 0 from the form of e
  by_linear_combination  linear_combination   an equation as a
                         combination of equations, checked by expand
  by_polyrith            polyrith       finds the coefficients of it
  by_field_simp          field_simp     clears denominators, leaving
                         their conditions b ≠ 0 as subgoals
  by_gcongr              gcongr         f(a) <= f(b) from a <= b by
                         monotonicity
  by_omega               omega          integer linear arithmetic

Each searches without being trusted where it can and checks what it
found with SymPy; explain() shows what it rests on.  Terms are taken
as real numbers (as in an ordered field), as in by_linarith.  The
tactics are also in fol (from sympy_matrix_tools.fol import
by_positivity, ...).
"""

__version__ = '0.64.0' # Time-stamp: <2026-12-18T04:22:23Z>

import itertools
import re
from sympy import Add, Mul, Pow, Symbol, Dummy, Integer, Rational, \
    Equality, Implies, And, Lambda, Abs, Max, Min, exp, log, cosh, \
    factorial, expand, cancel, together, fraction, sympify, Poly, \
    linsolve, symbols as _symbols, Eq, Le, Lt, Ge, Gt
from sympy.core.relational import Relational
from sympy.matrices.expressions.matexpr import MatrixExpr
from sympy.parsing.sympy_parser import parse_expr
from . import fol as _fol
from .fol import Theorem, ForAll, Bot, _tactic, _pick, _failure, _notes, \
    _named_premise, _NoPremise, _is_premise_name, _names_now, \
    _match_premise, _symbols_now, _index_str, _index_opt, _base_name, \
    _linarith_facts, _negated_runs, _goal_str
from .logic_tools import get_syms_prems_concl, and_implication_normal_form, \
    formula_str, separate_cond_num, formula_match, get_prems_index
from .matrix_symbol import occurring_symbols
from .linarith import relation_hyps, assumption_hyps, omega_refute, \
    check_derivation, linear_form


POS = frozenset(["pos", "nonneg", "nonzero"])
NONNEG = frozenset(["nonneg"])
NONZERO = frozenset(["nonzero"])


# Helpers -------------------------------------------------------------

def _replace (z, i, concls):
    """z with its subgoal i, ∀lvs. H → C, replaced by ∀lvs. H ∧ extra
    → c for each (extra, c) in concls (none: the subgoal is proved)."""
    gvs, prems, il = get_syms_prems_concl(z)
    lvs, xprems, xil = get_syms_prems_concl(prems[i])
    new = []
    for extra, c in concls:
        hs = list(xprems) + list(extra)
        body = Implies(And(*hs), c) if hs else c
        vs = tuple(v for v in lvs if v in occurring_symbols(body))
        new.append(ForAll(Lambda(vs, body)) if vs else body)
    nprems = list(prems[:i]) + new + list(prems[i + 1:])
    r = Implies(And(*nprems), il) if nprems else il
    if gvs:
        r = ForAll(Lambda(gvs, r))
    return and_implication_normal_form(r, free_dummy=False)


def _targets (z, index):
    # The numbers of the subgoals that a closing tactic tries: all with
    # index None, else as by_enum and by_linarith.
    prems = get_syms_prems_concl(z)[1]
    m, n = separate_cond_num(index)
    if index is None:
        return list(range(len(prems)))
    if n is not None:
        i = _pick(z, index)
        return [] if i is None else [i]
    return [i for i, x in enumerate(prems) if formula_match(m, x)]


def _closer (name, prove, index, opts, uses, why):
    """A tactic that proves the subgoals (all that it can with index
    None, else those chosen) by prove(z, i, x), which returns the notes
    for explain() or None."""
    def proof (z):
        _failure[0] = None
        prems = get_syms_prems_concl(z)[1]
        done = []
        for i in _targets(z, index):
            if prems[i].has(_fol.Wild):
                continue
            r = prove(z, i, prems[i])
            if r is not None:
                done.append(i)
                _notes.extend(r)
        if not done:
            if _failure[0] is None:
                _failure[0] = why
            return None
        y = z
        for i in sorted(done, reverse=True):
            y = _replace(y, i, [])
        return y
    if index is not None:
        opts = list(opts) + ["index=%s" % _index_str(index)]
    return _tactic(proof, "%s(%s)" % (name, ", ".join(opts)), uses, index)


def _premise_hyps (xprems):
    hs = []
    for p in xprems:
        hs += relation_hyps(p) or []
    return hs


def _ne_premises (xprems):
    # a - b for each premise ¬(a = b) (a = b → ⊥).
    r = []
    for p in xprems:
        if isinstance(p, Implies) and p.args[1] == Bot \
           and isinstance(p.args[0], Equality):
            r.append(p.args[0].lhs - p.args[0].rhs)
    return r


def _rel_str (e, props):
    if "pos" in props:
        return "%s > 0" % (e,)
    if "nonneg" in props:
        return "%s >= 0" % (e,)
    return "%s ≠ 0" % (e,)


# Positivity ----------------------------------------------------------

class _Facts:
    """What the premises say about the signs of terms: e > 0, e >= 0
    (also from e > c with c >= 0 ...) and e ≠ 0."""
    def __init__ (self, xprems):
        self.d = {}
        for h in _premise_hyps(xprems):
            if h.kind == "=":
                continue
            c, a = h.expr.as_coeff_Add()
            # a + c > 0 with c <= 0: a > 0; a + c >= 0 with c < 0: a > 0.
            if h.kind == ">" and c <= 0 or h.kind == ">=" and c < 0:
                self.add(a, POS, h.source)
            elif h.kind == ">=" and c == 0:
                self.add(a, NONNEG, h.source)
        for e in _ne_premises(xprems):
            self.add(e, NONZERO, None)
            self.add(-e, NONZERO, None)

    def add (self, e, props, source):
        old = self.d.get(e, (frozenset(), None))
        self.d[e] = (old[0] | props,
                     source if source is not None else old[1])

    def get (self, e):
        return self.d.get(e)


def positivity (e, facts):
    """(props, leaves): props is a subset of {"pos", "nonneg",
    "nonzero"} that the form of e shows (with the facts of the
    premises), and leaves are the reasons as text.  Terms are real."""
    leaves = []

    def leaf (e, props, why):
        leaves.append("%s (%s)" % (_rel_str(e, props), why))
        return props

    def go (e):
        f = facts.get(e) if facts is not None else None
        if f is not None and ("pos" in f[0] or "nonneg" in f[0]):
            src = formula_str(f[1]) if f[1] is not None else "premise"
            return leaf(e, f[0], "from %s" % src if f[1] is not None
                        else "premise")
        base = f[0] if f is not None else frozenset()
        if e.is_number:
            if e.is_positive:
                return leaf(e, POS, "number")
            if e.is_zero:
                return leaf(e, NONNEG, "number")
            if e.is_nonzero:
                return leaf(e, NONZERO, "number")
            return frozenset()
        if e.is_positive:
            return leaf(e, POS, "assumption")
        if isinstance(e, Add):
            rs = [go(a) for a in e.args]
            if all("nonneg" in r for r in rs):
                return (POS if any("pos" in r for r in rs) else NONNEG) \
                    | base
            return base
        if isinstance(e, Mul):
            c, rest = e.as_coeff_Mul()
            if c < 0:
                return base
            rs = [go(a) for a in Mul.make_args(rest)]
            r = set(base)
            if all("pos" in x for x in rs):
                r |= POS
            elif all("nonneg" in x for x in rs):
                r |= NONNEG
            if all("nonzero" in x for x in rs):
                r |= NONZERO
            return frozenset(r)
        if isinstance(e, Pow):
            b, n = e.args
            if n.is_even:
                rb = go(b)
                if "nonzero" in rb:
                    return leaf(e, POS, "even power of a nonzero term")
                return leaf(e, NONNEG, "even power") | base
            rb = go(b)
            r = set(base)
            if "pos" in rb:
                r |= POS
            elif "nonneg" in rb and n.is_positive:
                r |= NONNEG
            if n.is_integer and "nonzero" in rb:
                r |= NONZERO
            return frozenset(r)
        if isinstance(e, exp):
            return leaf(e, POS, "exp")
        if isinstance(e, cosh):
            return leaf(e, POS, "cosh")
        if isinstance(e, factorial):
            return leaf(e, POS, "factorial")
        if isinstance(e, Abs):
            r = go(e.args[0])
            return leaf(e, POS if "nonzero" in r else NONNEG, "abs")
        if isinstance(e, Max):
            rs = [go(a) for a in e.args]
            if any("pos" in x for x in rs):
                return POS
            if any("nonneg" in x for x in rs):
                return NONNEG
            return base
        if isinstance(e, Min):
            rs = [go(a) for a in e.args]
            if all("pos" in x for x in rs):
                return POS
            if all("nonneg" in x for x in rs):
                return NONNEG
            return base
        if e.is_nonnegative:
            return leaf(e, NONNEG, "assumption")
        if f is not None:
            return leaf(e, f[0], "premise")
        if e.is_nonzero:
            return leaf(e, NONZERO, "assumption")
        return base

    return go(sympify(e)), leaves


def _positivity_goal (xprems, concl):
    """(term, needed props, the premises used as facts) of a subgoal
    for positivity, or None: a relation a > b (needs b - a ... > 0), a
    >= b, or ⊥ with a premise a = b (needs a - b ≠ 0)."""
    if isinstance(concl, Relational) and not isinstance(concl, Equality):
        hs = relation_hyps(concl)
        if hs is None:
            return None
        h = hs[0]
        return [(h.expr, "pos" if h.kind == ">" else "nonneg",
                 list(xprems))]
    if concl == Bot:
        r = []
        for k, p in enumerate(xprems):
            if isinstance(p, Equality) and relation_hyps(p) is not None:
                rest = list(xprems[:k]) + list(xprems[k + 1:])
                r.append((p.lhs - p.rhs, "nonzero", rest))
        return r or None
    return None


def prove_positivity (xprems, concl):
    """The reasons (text) of a proof of the subgoal ∀vs. xprems → concl
    by positivity, or None."""
    gs = _positivity_goal(xprems, concl)
    if gs is None:
        return None
    for e, need, ps in gs:
        props, leaves = positivity(e, _Facts(ps))
        if need in props:
            return e, need, leaves
    return None


def by_positivity (index=None):
    """A step that proves a subgoal 0 < e, 0 <= e (a < b as 0 < b - a)
    or e ≠ 0 (⊥ with a premise e = 0) from the form of e, as positivity
    of Lean: a sum of nonnegative terms one of which is positive,
    products and powers of positive terms, even powers, exp, abs,
    numbers, the assumptions of symbols (positive=True), and premises
    such as x > 0, x >= 0, x > 1, x ≠ 0.  A negative coefficient
    fails.  Terms are real numbers.  With index None, every subgoal
    that it proves is removed; explain() shows the reasons."""
    def prove (z, i, x):
        lvs, xprems, concl = get_syms_prems_concl(x)
        r = prove_positivity(xprems, concl)
        if r is None:
            return None
        e, need, leaves = r
        return ["positivity: %s, as %s from %s" % (
            formula_str(x, turnstile=True),
            _rel_str(e, POS if need == "pos" else
                     NONNEG if need == "nonneg" else NONZERO),
            ", ".join(dict.fromkeys(leaves)) or "its form")]
    return _closer("positivity", prove, index, [], [],
                   "the form of the term does not show its sign "
                   "(positivity proves 0 < e, 0 <= e and e ≠ 0).")


# Linear combinations of equations ------------------------------------

def _scalar_eq (p):
    return isinstance(p, Equality) and not isinstance(p.lhs, MatrixExpr) \
        and not isinstance(p.rhs, MatrixExpr) and relation_hyps(p) \
        is not None


def _check_combination (goal, combo, eqs):
    """Whether goal (lhs = rhs) is combo, an expression in placeholders
    for the equations eqs {placeholder: (L = R)}: combo vanishes when
    the placeholders are 0, and lhs - rhs - combo[L - R] expands (or
    cancels) to 0."""
    zero = expand(combo.xreplace({p: Integer(0) for p in eqs}))
    if zero != 0 and cancel(zero) != 0:
        return False
    d = goal.lhs - goal.rhs - combo.xreplace(
        {p: e.lhs - e.rhs for p, e in eqs.items()})
    d = expand(d)
    return d == 0 or cancel(d) == 0


def _premise_name (z, i, p):
    # A name of the premise p of the subgoal i (h1, a fact of a Proof,
    # name= of by_have), or None.
    x = get_syms_prems_concl(z)[1][i]
    lvs, xprems, xil = get_syms_prems_concl(x)
    for a, l in _names_now().items():
        for f, vs in reversed(l):
            if _match_premise(f, vs, xprems, lvs) == p:
                return a
    return None


def _term_names (z, i, text, facts):
    # The names in text: premises and facts as placeholders, the
    # bound variables of the subgoal (x for x1 as by_have), the
    # symbols of the theorem.
    x = get_syms_prems_concl(z)[1][i]
    lvs, xprems, xil = get_syms_prems_concl(x)
    names = dict(_symbols_now[-1]) if _symbols_now else {}
    bases = {}
    for v in lvs:
        bases.setdefault(_base_name(str(v.name)), []).append(v)
    for b, vs in bases.items():
        if b and len(vs) == 1:
            names[b] = vs[0]
    for v in lvs:
        names[str(v.name)] = v
    eqs = {}
    for w in set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", text)):
        f = None
        if w in facts:
            f = facts[w]
        elif _is_premise_name(w):
            save = _failure[0]
            f = _named_premise(z, i, w)
            _failure[0] = save
            if f is _NoPremise:
                f = None
        if f is None:
            continue
        if not _scalar_eq(f):
            raise ValueError("linear_combination: %s is not an equation "
                             "of numbers (%s)." % (w, formula_str(f)))
        p = Dummy(w)
        names[w] = p
        eqs[p] = f
    return names, eqs


def _fact_eqs (facts):
    r = {}
    for th in facts:
        for name, ps, rel in _linarith_facts([th]):
            if ps or not isinstance(rel, Equality):
                raise ValueError("linear_combination: %s is not an "
                                 "equation without premises." % name)
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name):
                raise ValueError("linear_combination: the name %s of a "
                                 "fact is not an identifier; give "
                                 "Theorem(..., name) one." % name)
            r[name] = rel
    return r


def by_linear_combination (expr="0", *facts, index=0):
    """A step that proves an equation lhs = rhs as a combination of
    equations (linear_combination of Lean): expr is a term in the
    names of the premises of the subgoal (h1, h2 of a Theorem, the
    facts of a Proof, name= of by_have) and of facts (equations
    without variables or premises, e.g. an instance with over=[]),
    each standing for L - R of its equation L = R; the coefficients
    may be any terms, e.g. "x*h1 - 2*h2".  It checks that lhs - rhs -
    expr expands (or cancels) to 0, and that expr is 0 when the
    equations hold.  expr="0" proves an identity (ring of Lean).
    by_polyrith finds expr."""
    fq = _fact_eqs(facts)
    def prove (z, i, x):
        lvs, xprems, concl = get_syms_prems_concl(x)
        if not _scalar_eq(concl):
            _failure[0] = "linear_combination: the conclusion is not an " \
                "equation of numbers."
            return None
        names, eqs = _term_names(z, i, expr, fq)
        combo = sympify(parse_expr(expr, local_dict=names))
        if not _check_combination(concl, combo, eqs):
            _failure[0] = "linear_combination: lhs - rhs - (%s) is not " \
                "0." % expr
            return None
        return ["linear_combination: %s, as lhs - rhs = %s with %s, by "
                "SymPy's expansion" % (
                    formula_str(x, turnstile=True), expr,
                    ", ".join("%s: %s" % (str(p.name), formula_str(e))
                              for p, e in eqs.items()) or "no premises")]
    return _closer("linear_combination", prove, index,
                   [repr(expr)] + [th.name for th in facts], list(facts),
                   "linear_combination failed.")


def _monomials (gens, d):
    r = [Integer(1)]
    for k in range(1, d + 1):
        for c in itertools.combinations_with_replacement(gens, k):
            r.append(Mul(*c))
    return r


def find_combination (goal, eqs, max_degree=2):
    """Polynomial coefficients {placeholder: c} with lhs - rhs = Σ c_p
    (L_p - R_p) for the goal lhs = rhs and the equations eqs, by
    solving for the coefficients of the monomials up to max_degree in
    the atoms (an ansatz; a Gröbner basis does not give the
    coefficients in SymPy), or None."""
    g = expand(goal.lhs - goal.rhs)
    if g == 0:
        return {}
    ps = {p: expand(e.lhs - e.rhs) for p, e in eqs.items()}
    if not ps:
        return None
    try:
        polys = Poly(g + sum(ps.values()) + Symbol("_one_"))
    except Exception:
        return None
    gens = [a for a in polys.gens if a != Symbol("_one_")]
    for d in range(0, max_degree + 1):
        mons = _monomials(gens, d)
        cs = {}
        total = Integer(0)
        for p, e in ps.items():
            for m in mons:
                c = Dummy("c")
                cs[(p, m)] = c
                total += c * m * e
        try:
            eq = Poly(expand(g - total), *gens)
        except Exception:
            return None
        sol = linsolve(eq.coeffs(), list(cs.values()))
        if not sol:
            continue
        s = next(iter(sol))
        free = set().union(*[v.free_symbols for v in s]) & set(cs.values())
        vals = [v.xreplace({f: 0 for f in free}) for v in s]
        res = {}
        for (p, m), v in zip(cs, vals):
            if v != 0:
                res[p] = res.get(p, Integer(0)) + v * m
        return res
    return None


def by_polyrith (*facts, index=0, max_degree=2):
    """A step that proves an equation from the equations among the
    premises (and the facts) by finding the coefficients of a
    linear_combination (polyrith of Lean): monomials up to max_degree
    in the atoms, by linear algebra.  The combination is checked as by
    by_linear_combination, and explain() shows it with the call to
    write instead (by_linear_combination("...")) when the premises
    have names."""
    fq = _fact_eqs(facts)
    def prove (z, i, x):
        lvs, xprems, concl = get_syms_prems_concl(x)
        if not _scalar_eq(concl):
            _failure[0] = "polyrith: the conclusion is not an equation of " \
                "numbers."
            return None
        eqs = {}
        names = {}
        for p in xprems:
            if _scalar_eq(p):
                a = _premise_name(z, i, p)
                d = Dummy(a or "e")
                eqs[d] = p
                names[d] = a
        for a, e in fq.items():
            d = Dummy(a)
            eqs[d] = e
            names[d] = a
        cs = find_combination(concl, eqs, max_degree)
        if cs is None:
            _failure[0] = "polyrith: no combination of the equations " \
                "with coefficients of degree <= %d." % max_degree
            return None
        combo = Add(*[c * p for p, c in cs.items()])
        if not _check_combination(concl, combo, eqs):
            return None
        if all(names[p] for p in cs):
            call = "; write by_linear_combination(%r)" % str(
                combo.xreplace({p: Symbol(names[p]) for p in cs}))
        else:
            call = ""
        return ["polyrith: %s, as lhs - rhs = %s, by SymPy's expansion%s"
                % (formula_str(x, turnstile=True),
                   " + ".join("(%s)·(%s)" % (c, formula_str(eqs[p]))
                              for p, c in cs.items()) or "0", call)]
    return _closer("polyrith", prove, index,
                   [th.name for th in facts], list(facts),
                   "polyrith failed.")


# Clearing denominators -----------------------------------------------

def _denominators (e):
    """The bases b of the negative powers b**(-n) in e."""
    r = []
    for s in _preorder(e):
        if isinstance(s, Pow) and s.exp.is_negative and \
           not s.base.is_number and s.base not in r:
            r.append(s.base)
    return r


def _preorder (e):
    from sympy import preorder_traversal
    return preorder_traversal(e)


def _split_sides (num):
    # num = 0 as P = N with the positive and negative terms.
    pos, neg = [], []
    for t in Add.make_args(expand(num)):
        c, _ = t.as_coeff_Mul()
        (neg if c < 0 else pos).append(t)
    return Add(*pos), -Add(*neg)


def by_field_simp (index=0):
    """A step that clears the denominators of the conclusion of a
    subgoal (field_simp of Lean): an equation lhs = rhs becomes N = M
    with lhs - rhs = (N - M)/D, and a relation a < b (<=, >, >=)
    becomes one without denominators when D is positive (by
    by_positivity).  Each denominator b (of b**-1, b**-2, ... in the
    conclusion) adds the subgoal b ≠ 0, unless by_positivity proves
    it from the premises.  SymPy's together and expand are trusted."""
    def proof (z):
        i = _pick(z, index)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        if x.has(_fol.Wild):
            return None
        lvs, xprems, concl = get_syms_prems_concl(x)
        if not isinstance(concl, Relational) \
           or relation_hyps(concl) is None:
            _failure[0] = "field_simp: the conclusion is not a relation " \
                "of numbers."
            return None
        bases = _denominators(concl.lhs) + [
            b for b in _denominators(concl.rhs)
            if b not in _denominators(concl.lhs)]
        if not bases:
            _failure[0] = "field_simp: the conclusion has no denominator."
            return None
        num, den = fraction(together(concl.lhs - concl.rhs))
        # The denominator must be made of the bases.
        for f in Mul.make_args(den):
            b = f.base if isinstance(f, Pow) else f
            if not (f.is_number or b in bases):
                _failure[0] = "field_simp: the denominator %s is not made " \
                    "of %s." % (den, bases)
                return None
        notes = []
        if isinstance(concl, Equality):
            n, m = _split_sides(num)
            main = Eq(n, m)
        else:
            r = prove_positivity(xprems, Gt(den, 0))
            if r is None:
                _failure[0] = "field_simp: the sign of the denominator %s " \
                    "is not known (positivity)." % den
                return None
            notes.append("denominator %s > 0 by positivity (%s)"
                         % (den, ", ".join(r[2])))
            h = relation_hyps(concl)[0]
            # concl is e > 0 or e >= 0 with e = lhs - rhs or rhs - lhs.
            sign = 1 if expand(h.expr - (concl.lhs - concl.rhs)) == 0 \
                else -1
            n, m = _split_sides(sign * num)
            main = Gt(n, m) if h.kind == ">" else Ge(n, m)
        if main == True:
            new = []
        elif main == False:
            _failure[0] = "field_simp: %s is false." % formula_str(main)
            return None
        else:
            new = [([], main)]
        for b in bases:
            if Eq(b, 0) == False:
                notes.append("%s ≠ 0 by SymPy" % b)
                continue
            r = prove_positivity(list(xprems) + [Eq(b, 0)], Bot)
            if r is not None:
                notes.append("%s ≠ 0 by positivity" % b)
            else:
                new.append(([Eq(b, 0)], Bot))
        _notes.append("field_simp: %s to %s%s" % (
            formula_str(concl), formula_str(main),
            "; " + "; ".join(notes) if notes else ""))
        return _replace(z, i, new)
    return _tactic(proof, "field_simp(%s)" % _index_opt(index).lstrip(", "),
                   [], index)


# Monotonicity --------------------------------------------------------

def _gc (a, b, strict, rules):
    """The decomposition of a < b (strict) or a <= b by monotonicity:
    (goals, sides) where goals are the relations (p, q, strict) left
    and sides the terms (e, "pos" or "nonneg") whose signs are needed,
    or None if no rule applies at the top."""
    if a == b:
        return None if strict else ([], [])

    def sub (p, q, s):
        r = _gc(p, q, s, rules)
        return r if r is not None else ([(p, q, s)], [])

    def join (parts):
        gs, ss = [], []
        for g, s in parts:
            gs += g
            ss += s
        return gs, ss

    if isinstance(a, Add) or isinstance(b, Add):
        ta, tb = list(Add.make_args(a)), list(Add.make_args(b))
        common = []
        for t in list(ta):
            if t in tb:
                ta.remove(t)
                tb.remove(t)
                common.append(t)
        if common or (len(ta) == len(tb) and len(ta) > 1):
            rules.append("+")
            if len(ta) == len(tb) and ta:
                pairs = list(zip(ta, tb))
            else:
                pairs = [(Add(*ta), Add(*tb))]
            return join(sub(p, q, strict and k == 0)
                        for k, (p, q) in enumerate(pairs))
    ca, A = a.as_coeff_Mul()
    cb, B = b.as_coeff_Mul()
    if ca == cb and ca != 1 and ca != 0:
        rules.append("·%s" % ca)
        return sub(A, B, strict) if ca > 0 else sub(B, A, strict)
    if isinstance(a, Mul) or isinstance(b, Mul):
        fa, fb = list(Mul.make_args(a)), list(Mul.make_args(b))
        common = []
        for t in list(fa):
            if t in fb:
                fa.remove(t)
                fb.remove(t)
                common.append(t)
        if common:
            rules.append("·")
            g, s = sub(Mul(*fa), Mul(*fb), strict)
            return g, s + [(Mul(*common), "pos" if strict else "nonneg")]
    if isinstance(a, Pow) and isinstance(b, Pow):
        (ba, ea), (bb, eb) = a.args, b.args
        if ea == eb and ea.is_number and ea.is_real:
            n = ea
            if n.is_positive:
                rules.append("**%s" % n)
                if n.is_integer and n.is_odd:
                    return sub(ba, bb, strict)
                g, s = sub(ba, bb, strict)
                return g, s + [(ba, "nonneg")]
            if n.is_negative:
                rules.append("**%s" % n)
                g, s = sub(bb, ba, strict)
                return g, s + [(bb, "pos")]
        if ba == bb and ba.is_number and ba.is_real:
            if ba > 1:
                rules.append("%s**" % ba)
                return sub(ea, eb, strict)
            if 0 < ba < 1:
                rules.append("%s**" % ba)
                return sub(eb, ea, strict)
    if isinstance(a, exp) and isinstance(b, exp):
        rules.append("exp")
        return sub(a.args[0], b.args[0], strict)
    if isinstance(a, log) and isinstance(b, log):
        rules.append("log")
        g, s = sub(a.args[0], b.args[0], strict)
        return g, s + [(a.args[0], "pos")]
    return None


def _holds_by_premise (xprems, p, q, strict):
    want = relation_hyps(Lt(p, q) if strict else Le(p, q))
    if want is None:
        return False
    w = expand(want[0].expr)
    for h in _premise_hyps(xprems):
        if expand(h.expr - w) == 0 and (h.kind == ">" or not strict
                                        or h.kind == want[0].kind):
            return True
        if h.kind == "=" and (expand(h.expr - w) == 0
                              or expand(h.expr + w) == 0) and not strict:
            return True
    return False


def by_gcongr (index=0):
    """A step that reduces a relation f(a) < f(b) (<=, >, >=) to a < b
    by the monotonicity of its form (gcongr of Lean): sums with common
    terms, products with common factors (whose signs are needed),
    positive and negative numeric factors, powers (x**n, c**x), exp
    and log.  The differing parts become subgoals, unless a premise
    is one of them; the conditions on signs are proved by
    by_positivity, or else become subgoals (0 <= c).  explain() shows
    the rules used.  The monotonicity of these functions on the real
    numbers is trusted."""
    def proof (z):
        i = _pick(z, index)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        if x.has(_fol.Wild):
            return None
        lvs, xprems, concl = get_syms_prems_concl(x)
        if not isinstance(concl, Relational) \
           or isinstance(concl, Equality) or relation_hyps(concl) is None:
            _failure[0] = "gcongr: the conclusion is not an inequality."
            return None
        if concl.rel_op in ("<", "<="):
            a, b = concl.lhs, concl.rhs
        else:
            a, b = concl.rhs, concl.lhs
        strict = concl.rel_op in ("<", ">")
        rules = []
        r = _gc(a, b, strict, rules)
        if r is None or not rules:
            _failure[0] = "gcongr: the two sides %s and %s have no common " \
                "form to compare." % (a, b)
            return None
        goals, sides = r
        new, done = [], []
        for p, q, s in goals:
            rel = Lt(p, q) if s else Le(p, q)
            if rel == True:
                continue
            if rel == False:
                _failure[0] = "gcongr: it leaves %s, which is false." % (
                    formula_str(Lt(p, q) if s else Le(p, q)))
                return None
            if _holds_by_premise(xprems, p, q, s):
                done.append("%s by a premise" % formula_str(rel))
            else:
                new.append(([], rel))
        for e, need in sides:
            rel = Gt(e, 0) if need == "pos" else Ge(e, 0)
            if rel == True:
                continue
            if prove_positivity(xprems, rel) is not None:
                done.append("%s by positivity" % formula_str(rel))
            else:
                new.append(([], rel))
        _notes.append("gcongr: %s by monotonicity (%s)%s%s" % (
            formula_str(concl), ", ".join(dict.fromkeys(rules)),
            ", leaving " + ", ".join(formula_str(c) for _, c in new)
            if new else "", "; " + "; ".join(done) if done else ""))
        return _replace(z, i, new)
    return _tactic(proof, "gcongr(%s)" % _index_opt(index).lstrip(", "),
                   [], index)


# Integer linear arithmetic -------------------------------------------

def _omega_note (label, hyps, vals, steps):
    from .linarith import source_str
    used = sorted({s[1] for s in steps if s[0] == "hyp"})
    tight = [vals[j] for j, s in enumerate(steps) if s[0] == "tighten"]
    return "omega: %s, from %s%s: a contradiction by Fourier-Motzkin " \
        "(%d steps, checked by SymPy)" % (
            label, ", ".join(source_str(hyps[k], formula_str) for k in used),
            "; integer rounding to " + ", ".join(
                "%s >= 0" % (e,) for e, k in tight) if tight else "",
            len(steps))


def by_omega (*facts, index=None, max_rows=4000):
    """A step that proves a subgoal by linear arithmetic over the
    integers (omega of Lean): as by_linarith, but a relation whose
    atoms are all integers (as SymPy knows: Symbol("n", integer=True),
    nonnegative=True for natural numbers) is rounded, e.g. n > 0 to n
    >= 1 and 2*n >= 1 to n >= 1, also at each step of the elimination.
    It proves n > 0 ⊢ n >= 1, which by_linarith does not.  It is not
    complete for the integers (no dark shadow).  The derivation is
    checked again with SymPy; explain() shows the roundings."""
    parts = []
    def prove (z, i, x):
        if not parts:
            parts.append(_linarith_facts(facts))
        lvs, xprems, concl = get_syms_prems_concl(x)
        hyps = _premise_hyps(xprems)
        for name, ps, rel in parts[0]:
            if not ps:
                hyps += relation_hyps(rel)
        runs = _negated_runs(concl)
        if runs is None:
            return None
        notes = []
        label = formula_str(x, turnstile=True)
        for extra in runs:
            hs = hyps + extra
            hs = hs + assumption_hyps([h.expr for h in hs])
            steps = omega_refute(hs, max_rows=max_rows)
            vals = check_derivation(hs, steps) if steps else None
            if vals is None:
                return None
            notes.append(_omega_note(label, hs, vals, steps))
        return notes
    return _closer("omega", prove, index, [th.name for th in facts],
                   list(facts), "no contradiction by linear arithmetic "
                   "with integer rounding.")
