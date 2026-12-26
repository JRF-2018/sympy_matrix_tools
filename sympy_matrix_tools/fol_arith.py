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

__version__ = '0.79.0' # Time-stamp: <2026-12-26T08:43:36Z>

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
    _match_premise, _symbols_now, _index_str, _index_opt, _asm_opt, _base_name, \
    _linarith_facts, _negated_runs, _goal_str
from .logic_tools import get_syms_prems_concl, and_implication_normal_form, \
    formula_str, separate_cond_num, formula_match, get_prems_index, \
    make_proofstate, pattern_cond
from .matrix_symbol import occurring_symbols
from .kinds import takes, kind, fact_kinds
from .linarith import relation_hyps, assumption_hyps, omega_refute, \
    alpha_canonical, alpha_canonical_exprs, linarith_refute, \
    certificate_str, Hyp, \
    check_derivation, linear_form


POS = frozenset(["pos", "nonneg", "nonzero"])
NONNEG = frozenset(["nonneg"])
NONZERO = frozenset(["nonzero"])


# Helpers -------------------------------------------------------------

def _replace (z, i, concls):
    """z with its subgoal i, ∀lvs. H → C, replaced by ∀lvs. H ∧ extra
    → c for each (extra, c) in concls (none: the subgoal is proved);
    (extra, c, p) leaves the premise p out of H."""
    gvs, prems, il = get_syms_prems_concl(z)
    lvs, xprems, xil = get_syms_prems_concl(prems[i])
    new = []
    for extra, c, *out in concls:
        hs = [p for p in xprems if p not in out] + list(extra)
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


def _propositional (f, atoms):
    """f as a formula of SymPy's propositional logic: ∧ ∨ → ↔ ¬ ⊥ are
    kept, the rest (P(x), x > 0, ∃y. ..., a ∀ in a premise) are atoms,
    one Symbol for each up to the names of bound variables."""
    from sympy import Or, Not, Equivalent
    from sympy.logic.boolalg import BooleanTrue, BooleanFalse, \
        true, false
    from .logic_tools import alpha_key
    if f is Bot or f == Bot:
        return false
    if isinstance(f, (BooleanTrue, BooleanFalse)):
        return f
    if isinstance(f, And):
        return And(*[_propositional(a, atoms) for a in f.args])
    if isinstance(f, Or):
        return Or(*[_propositional(a, atoms) for a in f.args])
    if isinstance(f, Not):
        return Not(_propositional(f.args[0], atoms))
    if isinstance(f, Implies):
        *ps, c = f.args
        return Implies(And(*[_propositional(a, atoms) for a in ps]),
                       _propositional(c, atoms))
    if isinstance(f, Equivalent):
        return Equivalent(*[_propositional(a, atoms) for a in f.args])
    k = alpha_key(f)
    if k not in atoms:
        atoms[k] = (Symbol("_p%d" % len(atoms)), f)
    return atoms[k][0]


def by_use (witness, index=0, symbols=None):
    """A step for a subgoal whose conclusion is ∃v. φ(v) (use of Lean,
    exI with the witness given): it becomes φ(witness).  witness is a
    term or a string, read with the names of the subgoal's variables
    (as by_have)."""
    from .fol import _have_formula, Exists
    from .unif_tools import xreplace_avoiding
    from sympy.assumptions import AppliedPredicate
    cond = pattern_cond(index, symbols)

    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        lvs, xprems, c = get_syms_prems_concl(x)
        if not (isinstance(c, AppliedPredicate)
                and str(getattr(c.function, 'name', '')) == "Exists"):
            _failure[0] = "use: the conclusion %s is not ∃." % \
                formula_str(c)
            return None
        lam = c.arguments[0]
        if isinstance(witness, str):
            # Read as a term (in the formula "w = w"), with the names of
            # the subgoal's variables (X for X1 if only one), as by_have.
            from sympy import Dummy as _D
            e = _have_formula("%s = __w" % witness, lvs,
                              dict(symbols or {}, __w=_D("w")), x)
            w = e.lhs if hasattr(e, 'lhs') else None
            if w is None:
                _failure[0] = "use: cannot read the witness %r." % witness
                return None
        else:
            w = witness
        v = lam.signature[0]
        if not getattr(v, 'is_Matrix', False) \
           and not getattr(w, 'is_Matrix', False) \
           and not takes(v, sympify(w), kinds=fact_kinds(tuple(xprems))):
            _failure[0] = "use: %s is not known to be %s, as the variable " \
                "%s of %s is (a premise such as %s ∈ S.Naturals0 or [%s > " \
                "0] shows it)." % (w, ", ".join(kind(v)) or "so", v,
                                   formula_str(c), w, w)
            return None
        body = xreplace_avoiding(lam.expr, {v: w})
        if len(lam.signature) > 1:
            body = Exists(Lambda(lam.signature[1:], body))
        _notes.append("use: %s, with the witness %s" % (
            formula_str(c), w))
        return _replace(z, i, [((), body)])
    return _tactic(proof, "use(%r%s)" % (witness, _index_opt(index)), [],
                   index)


def by_tauto (index=None):
    """A step that proves subgoals that are propositional tautologies
    (tauto of Lean): ∀xs. H → C where H → C holds for every truth
    value of its atoms (P(x), x > 0, ∃y. ..., kept whole and compared
    up to the names of bound variables), with ∧ ∨ → ↔ ¬ ⊥.  A ∀ in
    the conclusion is taken off first (its variable is arbitrary).  It
    is decided by SymPy's satisfiable on the negation, classically
    (¬¬A → A, De Morgan).  For sets read in membership, A ∪ B = B ∪ A
    or (A ∩ B)ᶜ = Aᶜ ∪ Bᶜ are such."""
    from sympy import Not
    from sympy.logic.inference import satisfiable
    from .logic_tools import is_ForAll

    def prove (z, i, x):
        lvs, xprems, c = get_syms_prems_concl(x)
        while is_ForAll(c):
            c = c.arguments[0].expr
        atoms = {}
        f = Implies(And(*[_propositional(p, atoms) for p in xprems]),
                    _propositional(c, atoms))
        if len(atoms) > 20:
            _failure[0] = "tauto: %d atoms, too many." % len(atoms)
            return None
        if satisfiable(Not(f)) is not False:
            _failure[0] = "tauto: %s is not a propositional tautology " \
                "(atoms: %s)." % (formula_str(x, turnstile=True), ", ".join(
                    formula_str(a) for _, a in atoms.values()))
            return None
        return ["tauto: %s, a tautology in %d atoms (SymPy's "
                "satisfiable)" % (formula_str(x, turnstile=True),
                                  len(atoms))]
    return _closer("tauto", prove, index, [], [],
                   "tauto: no subgoal is a propositional tautology.")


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
        self.signs = {}
        self.hyps = _premise_hyps(xprems)
        for h in self.hyps:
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

    def linear (self, e):
        """(props, why) of a sum e whose sign follows from the premises
        by linear arithmetic (1 - p > 0 from p < 1; since 0.74.0), by
        a checked certificate, or None."""
        if not self.hyps:
            return None
        if e not in self.signs:
            self.signs[e] = None
            atoms = e.free_symbols
            if any(h.expr.free_symbols & atoms for h in self.hyps):
                # The negation of e > 0, of e >= 0 and of e < 0.
                for props, neg in ((POS, Hyp(-e, ">=", "%s <= 0" % (e,))),
                                   (NONNEG, Hyp(-e, ">", "%s < 0" % (e,))),
                                   (NONZERO, Hyp(e, ">=", "%s >= 0"
                                                 % (e,)))):
                    r = linarith_refute(self.hyps + [neg], max_rows=300)
                    if r is not None:
                        cert, hyps, c = r
                        self.signs[e] = props, "linarith, %s" % \
                            certificate_str(cert, hyps, formula_str)
                        break
        return self.signs[e]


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
            n0 = len(leaves)
            rs = [go(a) for a in e.args]
            if all("nonneg" in r for r in rs):
                return (POS if any("pos" in r for r in rs) else NONNEG) \
                    | base
            l = facts.linear(e) if facts is not None else None
            if l is not None:
                # What the terms showed is not needed.
                del leaves[n0:]
                return leaf(e, l[0], l[1]) | base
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
    fails, but a sum whose sign follows from the premises by linear
    arithmetic is accepted, also inside (1 - p > 0 from p < 1, and p*(1
    - p) > 0; since 0.74.0).  Terms are real numbers.  With index None, every subgoal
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
    # Sums equal up to the names of their indices are one term (since
    # 0.74.0), made so first, so that they cancel in the expansion.
    ps = list(eqs)
    l, r, combo, *ds = alpha_canonical_exprs(
        [goal.lhs, goal.rhs, combo] + [eqs[p].lhs for p in ps]
        + [eqs[p].rhs for p in ps])
    d = l - r - combo.xreplace(
        {p: a - b for p, a, b in zip(ps, ds, ds[len(ps):])})
    d, = alpha_canonical_exprs([expand(d)])
    return d == 0 or cancel(d) == 0


def _cancelled (combo, eqs, xprems):
    """A note naming the denominators b of the equations that the
    coefficients of combo cancel, when b ≠ 0 does not follow from the
    premises by positivity (SymPy takes b/b = 1), or ""."""
    r = []
    zero = {p: Integer(0) for p in eqs}
    for p, e in eqs.items():
        d = e.lhs - e.rhs
        bs = _denominators(d)
        if not bs:
            continue
        den = fraction(cancel(combo.diff(p).xreplace(zero) * d))[1]
        for b in bs:
            # b is cancelled if it does not divide the denominator now.
            if b not in r \
               and not fraction(cancel(den / b))[1].is_number \
               and prove_positivity(list(xprems) + [Eq(b, 0)],
                                    Bot) is None:
                r.append(b)
    return "; SymPy cancels %s, taking %s" % (
        ", ".join(str(b) for b in r),
        " and ".join("%s ≠ 0" % b for b in r)) if r else ""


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
    explain() says when a coefficient cancels a denominator L of an
    equation and the premises do not show L ≠ 0 (since 0.78.1).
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
                "SymPy's expansion%s" % (
                    formula_str(x, turnstile=True), expr,
                    ", ".join("%s: %s" % (str(p.name), formula_str(e))
                              for p, e in eqs.items()) or "no premises",
                    _cancelled(combo, eqs, xprems))]
    return _closer("linear_combination", prove, index,
                   [repr(expr)] + [th.name for th in facts], list(facts),
                   "linear_combination failed.")


def _monomials (gens, d):
    r = [Integer(1)]
    for k in range(1, d + 1):
        for c in itertools.combinations_with_replacement(gens, k):
            m = Mul(*c)
            # L*(1/L) is 1 again; each monomial is one unknown.
            if m not in r:
                r.append(m)
    return r


def _cleared (goal, eqs):
    # goal and eqs {p: lhs - rhs} without denominators: (numerator of
    # goal, numerators, {p: factor that turns a coefficient of a
    # numerator into one of the equation}), or None if there are none.
    g, dg = fraction(together(goal))
    parts = {p: fraction(together(e)) for p, e in eqs.items()}
    if all(d.is_number for d in [dg] + [d for n, d in parts.values()]):
        return None
    return expand(g), {p: expand(n) for p, (n, d) in parts.items()}, \
        {p: d / dg for p, (n, d) in parts.items()}


def find_combination (goal, eqs, max_degree=2):
    """Polynomial coefficients {placeholder: c} with lhs - rhs = Σ c_p
    (L_p - R_p) for the goal lhs = rhs and the equations eqs, by
    solving for the coefficients of the monomials up to max_degree in
    the atoms (an ansatz; a Gröbner basis does not give the
    coefficients in SymPy), or None.  With denominators, it is tried
    also for the equations multiplied by them (N = 0 for N/D = 0;
    since 0.78.0), where max_degree is that of the coefficients of
    the N; the coefficients returned are those of the equations as
    given."""
    # (Sums equal up to the names of their indices are one atom.)
    qs = list(eqs)
    g, *es = [expand(e) for e in alpha_canonical_exprs(
        [goal.lhs - goal.rhs] + [eqs[p].lhs - eqs[p].rhs for p in qs])]
    if g == 0:
        return {}
    ps = dict(zip(qs, es))
    if not ps:
        return None
    r = _find_coefficients(g, ps, max_degree)
    if r is None:
        c = _cleared(g, ps)
        if c is not None:
            r = _find_coefficients(c[0], c[1], max_degree)
            if r is not None:
                r = {p: cancel(v * c[2][p]) for p, v in r.items()}
    return r


def _find_coefficients (g, ps, max_degree):
    # Polynomials {p: c} with g = Σ c*ps[p], of degree <= max_degree.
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
    in the atoms, by linear algebra, also after clearing the
    denominators of the equations.  The combination is checked as by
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
                "with coefficients of degree <= %d%s." % (
                    max_degree, "" if eqs else " (there is no equation "
                    "among the premises)")
            return None
        combo = Add(*[c * p for p, c in cs.items()])
        if not _check_combination(concl, combo, eqs):
            _failure[0] = "polyrith: found lhs - rhs = %s, but SymPy " \
                "does not expand or cancel the difference to 0." % combo
            return None
        if all(names[p] for p in cs):
            call = "; write by_linear_combination(%r)" % str(
                combo.xreplace({p: Symbol(names[p]) for p in cs}))
        else:
            call = ""
        return ["polyrith: %s, as lhs - rhs = %s, by SymPy's expansion%s%s"
                % (formula_str(x, turnstile=True),
                   " + ".join("(%s)·(%s)" % (c, formula_str(eqs[p]))
                              for p, c in cs.items()) or "0",
                   _cancelled(combo, eqs, xprems), call)]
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


def _clear_relation (rel, xprems, what):
    """The relation rel (called what in the reasons) without its
    denominators: (relation, bases b whose b ≠ 0 is to be shown,
    notes), or a str, the reason why not.  The relations are
    equivalent when the bases are not 0."""
    if not isinstance(rel, Relational) or relation_hyps(rel) is None:
        return "%s is not a relation of numbers" % what
    bases = _denominators(rel.lhs) + [
        b for b in _denominators(rel.rhs)
        if b not in _denominators(rel.lhs)]
    if not bases:
        return "%s has no denominator" % what
    num, den = fraction(together(rel.lhs - rel.rhs))
    # The denominator must be made of the bases.
    for f in Mul.make_args(den):
        b = f.base if isinstance(f, Pow) else f
        if not (f.is_number or b in bases):
            return "the denominator %s of %s is not made of %s" % (
                den, what, bases)
    notes = []
    if isinstance(rel, Equality):
        n, m = _split_sides(num)
        main = Eq(n, m)
    else:
        r = prove_positivity(xprems, Gt(den, 0))
        if r is None:
            return "the sign of the denominator %s is not known " \
                "(positivity)" % den
        notes.append("denominator %s > 0 by positivity (%s)"
                     % (den, ", ".join(r[2])))
        h = relation_hyps(rel)[0]
        # rel is e > 0 or e >= 0 with e = lhs - rhs or rhs - lhs.
        sign = 1 if expand(h.expr - (rel.lhs - rel.rhs)) == 0 else -1
        n, m = _split_sides(sign * num)
        main = Gt(n, m) if h.kind == ">" else Ge(n, m)
    left = []
    for b in bases:
        if Eq(b, 0) == False:
            notes.append("%s ≠ 0 by SymPy" % b)
        elif prove_positivity(list(xprems) + [Eq(b, 0)], Bot) is not None:
            notes.append("%s ≠ 0 by positivity" % b)
        else:
            left.append(b)
    return main, left, notes


def by_field_simp (index=0, asm=None):
    """A step that clears the denominators of the conclusion of a
    subgoal (field_simp of Lean): an equation lhs = rhs becomes N = M
    with lhs - rhs = (N - M)/D, and a relation a < b (<=, >, >=)
    becomes one without denominators when D is positive (by
    by_positivity).  Each denominator b (of b**-1, b**-2, ... in the
    conclusion) adds the subgoal b ≠ 0, unless by_positivity proves
    it from the premises.  asm clears those of a premise instead
    (field_simp at h; since 0.78.0): its name, its number or a pattern
    (e.g. asm="h1", asm="[_/_ <= _]").  SymPy's together and expand
    are trusted."""
    cell = [asm]
    def resolve (facts):
        if isinstance(asm, str) and asm in facts:
            cell[0] = facts[asm]
    def proof (z):
        i = _pick(z, index)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        if x.has(_fol.Wild):
            return None
        lvs, xprems, concl = get_syms_prems_concl(x)
        a = None
        if asm is not None:
            a = _named_premise(z, i, cell[0])
            if a is _NoPremise:
                return None
            if a not in xprems:
                k = get_prems_index(list(xprems), pattern_cond(a))
                if k is None:
                    _failure[0] = "field_simp: no premise %r in the " \
                        "subgoal %s." % (asm, _goal_str(x))
                    return None
                a = xprems[k]
        rel = concl if a is None else a
        r = _clear_relation(rel, xprems, "the conclusion" if a is None
                            else "the premise %s" % formula_str(a))
        if isinstance(r, str):
            _failure[0] = "field_simp: %s." % r
            return None
        main, left, notes = r
        if a is not None:
            if main == True:
                _failure[0] = "field_simp: the premise %s says nothing " \
                    "without its denominators." % formula_str(a)
                return None
            new = [([Bot if main == False else main], concl, a)]
        elif main == True:
            new = []
        elif main == False:
            _failure[0] = "field_simp: %s is false." % formula_str(main)
            return None
        else:
            new = [([], main)]
        new += [([Eq(b, 0)], Bot) for b in left]
        _notes.append("field_simp: %s to %s%s" % (
            formula_str(rel), formula_str(main),
            "; " + "; ".join(notes) if notes else ""))
        return _replace(z, i, new)
    t = _tactic(proof, "field_simp(%s)" % (
        _index_opt(index) + _asm_opt(None, asm)).lstrip(", "), [], index)
    t.resolve = resolve
    return t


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


def _member_runs (concl, ints):
    """The runs (lists of Hyp's) of the negation of a conclusion x ∈ S
    with S a set of integers of SymPy and x an integer (by SymPy or by
    the premises, ints), or None (since 0.71.0): x < 0 for S.Naturals0,
    x < 1 for S.Naturals, nothing for S.Integers; for a finite set (or
    Range) of e1 < ... < ek, x < e1, x > ek and e_i < x < e_{i+1} for
    each gap of more than 1 (a gap of 1 has no integer)."""
    from sympy import S, Contains, Range, FiniteSet, StrictLessThan, \
        StrictGreaterThan
    from .linarith import Hyp, is_integer_set
    if not isinstance(concl, Contains):
        return None
    x, S_ = concl.args
    if not is_integer_set(S_) or not (x.is_integer is True or x in ints):
        return None
    def lt (a, b):
        return Hyp(b - a, ">", ("negated", StrictLessThan(a, b)))
    if S_ == S.Naturals0:
        return [[lt(x, 0)]]
    if S_ == S.Naturals:
        return [[lt(x, 1)]]
    if S_ == S.Integers:
        return []
    if isinstance(S_, Range) and not S_.size.is_finite:
        return None
    es = sorted(S_.args if isinstance(S_, FiniteSet) else list(S_))
    if not es or len(es) > 1000:
        return None
    runs = [[lt(x, es[0])], [lt(es[-1], x)]]
    for a, b in zip(es, es[1:]):
        if b - a > 1:
            runs.append([lt(a, x), lt(x, b)])
    return runs


def by_omega (*facts, index=None, max_rows=4000):
    """A step that proves a subgoal by linear arithmetic over the
    integers (omega of Lean): as by_linarith, but a relation whose
    atoms are all integers (as SymPy knows: Symbol("n", integer=True),
    nonnegative=True for natural numbers) is rounded, e.g. n > 0 to n
    >= 1 and 2*n >= 1 to n >= 1, also at each step of the elimination.
    It proves n > 0 ⊢ n >= 1, which by_linarith does not.  It is not
    complete for the integers (no dark shadow).  The derivation is
    checked again with SymPy; explain() shows the roundings.

    A premise x ∈ S with S.Naturals0, S.Naturals, S.Integers, a Range or
    a finite set of integers makes x an integer and gives its bounds,
    and a conclusion x ∈ S of such an S (x an integer) is proved by
    refuting each part of its complement (since 0.71.0)."""
    parts = []
    def prove (z, i, x):
        if not parts:
            parts.append(_linarith_facts(facts))
        lvs, xprems, concl = get_syms_prems_concl(x)
        hyps = _premise_hyps(xprems)
        for name, ps, rel in parts[0]:
            if not ps:
                hyps += relation_hyps(rel)
        from . import linarith as _la
        ints = _la.integer_members(xprems)
        runs = _member_runs(concl, ints)
        if runs is None:
            runs = _negated_runs(concl)
        if runs is None:
            return None
        notes = []
        label = formula_str(x, turnstile=True)
        save = set(_la.known_integers)
        _la.known_integers |= ints
        try:
            for extra in runs:
                hs = hyps + extra
                hs = hs + assumption_hyps([h.expr for h in hs])
                hs = alpha_canonical(hs)
                steps = omega_refute(hs, max_rows=max_rows)
                vals = check_derivation(hs, steps) if steps else None
                if vals is None:
                    return None
                notes.append(_omega_note(label, hs, vals, steps))
        finally:
            _la.known_integers.clear()
            _la.known_integers |= save
        if ints:
            notes.append("omega: integers by the premises: %s" % ", ".join(
                sorted(str(a) for a in ints)))
        return notes
    return _closer("omega", prove, index, [th.name for th in facts],
                   list(facts), "no contradiction by linear arithmetic "
                   "with integer rounding.")


# Simplification -------------------------------------------------------

def _first (tactics):
    """A tactic that proves a subgoal by the first of tactics that
    proves it completely (the discharger of by_simp)."""
    def tac (z):
        for t in tactics:
            save = len(_notes)
            try:
                y = t(z)
            except Exception:
                y = None
            if y is not None and not get_syms_prems_concl(y)[1]:
                return y
            del _notes[save:]
        return None
    tac.desc = "first(%s)" % ", ".join(getattr(t, 'desc', '?')
                                       for t in tactics)
    tac.uses = sum([list(getattr(t, 'uses', ())) for t in tactics], [])
    return tac


def default_discharger ():
    """The premises, positivity and linarith, in this order."""
    from .fol import by_auto, by_linarith
    return _first([by_auto(depth=2, max_nodes=40), by_positivity(),
                   by_linarith()])


def default_simp_set ():
    """The entries tagged simp of the fact packs (reals, sums)."""
    from .facts import reals, sums
    return reals.simp + sums.simp


def _replace_formulas (z, i, new):
    gvs, prems, il = get_syms_prems_concl(z)
    nprems = list(prems[:i]) + list(new) + list(prems[i + 1:])
    r = Implies(And(*nprems), il) if nprems else il
    if gvs:
        r = ForAll(Lambda(gvs, r))
    return and_implication_normal_form(r, free_dummy=False)


def by_simp (*rules, only=False, cas=None, asm=None, index=0,
             discharger=None, max_steps=100):
    """A step that simplifies a subgoal by rewriting with equations
    until nothing changes (simp of Lean and Isabelle), with SymPy's
    computation cas (e.g. "expand") after each round.

    rules are equation theorems (∀ws. C → l = r; also conditional), and
    names of premises of the subgoal (h1, the facts of a Proof, name=
    of by_have) that are equations; "*" is all the equations among the
    premises (simp [*]).  Without only=True, the entries tagged simp of
    the fact packs (facts.reals, facts.sums) are used too; by_simp_only
    uses the rules alone (simp only).  A rewrite whose conditions C the
    discharger (default: the premises, by_positivity, by_linarith, in
    this order) does not prove is not done (by_rewrite with side=
    would leave them as subgoals).  The premises are always there for
    the conditions, whether named or not.

    The subgoal is proved if it becomes True (e.g. a = a), or follows
    from its premises at once; otherwise it is replaced by the
    simplified one.  It fails if nothing changes.  asm simplifies a
    premise instead (simp at h): its number, a pattern, or a name.
    explain() shows the rewrites used, how many times, and the
    computations.  The rules (cited or proved) and cas are what it
    rests on."""
    from .fol import by_rewrite, by_rewrite_asm, by_cas, by_auto, _solves
    from .facts import Pack
    rs = []
    for r in rules:
        if isinstance(r, Pack):
            rs += r.simp
        elif isinstance(r, (list, tuple)):
            rs += list(r)
        else:
            rs.append(r)
    for r in rs:
        if not isinstance(r, (Theorem, str)):
            raise TypeError("by_simp: %r is not a theorem or the name of "
                            "a premise." % (r,))
    cell = {}

    def rule_set ():
        if "rules" not in cell:
            extra = [] if only else [r for r in default_simp_set()
                                     if r not in rs]
            cell["rules"] = rs + extra
        return cell["rules"]

    def proof (z):
        i = _pick(z, index)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        if x.has(_fol.Wild):
            _failure[0] = "simp: the subgoal has metavariables."
            return None
        disch = discharger if discharger is not None \
            else default_discharger()
        zz = make_proofstate(x)
        a = None
        if asm is not None:
            a = _named_premise(z, i, asm)
            if a is _NoPremise:
                return None
            lvs, xprems, xil = get_syms_prems_concl(x)
            if a not in xprems:
                # A number or a pattern of the premise.
                k = get_prems_index(list(xprems), pattern_cond(a))
                if k is None:
                    _failure[0] = "simp: no premise %r in the subgoal %s." \
                        % (asm, formula_str(x, turnstile=True))
                    return None
                a = xprems[k]
        names = []
        for r in rule_set():
            if r == "*":
                lvs, xprems, xil = get_syms_prems_concl(x)
                eqs = []
                for k, p in enumerate(xprems):
                    if _scalar_eq(p) or isinstance(p, Equality):
                        eqs.append(("premise", k, p))
                # The larger left sides first: T(0) = 1 would rewrite
                # inside F(T(0)) = b, which then matches nothing.
                eqs.sort(key=lambda e: -sum(
                    1 for u in _preorder(e[2].lhs)))
                names += eqs
            else:
                names.append(("rule", r, None))
        used = {}
        comps = {}
        seen = {zz}
        start = zz
        steps = 0
        changed = True
        while changed and steps < max_steps:
            changed = False
            for kind, r, p in names:
                if steps >= max_steps:
                    break
                if kind == "premise":
                    lvs, xprems, xil = get_syms_prems_concl(
                        get_syms_prems_concl(zz)[1][0])
                    if p not in xprems:
                        continue
                    if a is not None and p == a:
                        continue
                    # By the premise itself: a number counts only the
                    # equations.
                    t = by_rewrite_asm(p, index=0, occurrence="any",
                                       side=disch, asm=a)
                    label = formula_str(p)
                elif isinstance(r, str):
                    if a is not None and _named_premise(zz, 0, r) == a:
                        continue
                    t = by_rewrite_asm(r, index=0, occurrence="any",
                                       side=disch, asm=a)
                    label = r
                else:
                    t = by_rewrite(r, index=0, occurrence="any",
                                   side=disch, asm=a)
                    label = r.name
                save = len(_notes)
                fsave = _failure[0]
                try:
                    y = t(zz)
                except (ValueError, TypeError):
                    y = None
                _failure[0] = fsave
                if y is None or y in seen \
                   or len(get_syms_prems_concl(y)[1]) > 1:
                    del _notes[save:]
                    continue
                if a is not None:
                    a = _follow_premise(zz, y, a)
                seen.add(y)
                zz = y
                used[label] = used.get(label, 0) + 1
                if isinstance(r, Theorem):
                    # The default rules that rewrote are among the
                    # theorems used (Theorem.verify adds them).
                    _fol._used_now.append(r)
                steps += 1
                changed = True
                if not get_syms_prems_concl(zz)[1]:
                    break
            if not get_syms_prems_concl(zz)[1]:
                break
            if cas is not None:
                fsave = _failure[0]
                try:
                    y = by_cas(cas, index=0, asm=a)(zz)
                except (ValueError, TypeError):
                    y = None
                _failure[0] = fsave
                if y is not None and y not in seen:
                    if a is not None:
                        a = _follow_premise(zz, y, a)
                    seen.add(y)
                    zz = y
                    comps[cas] = comps.get(cas, 0) + 1
                    changed = True
        left = get_syms_prems_concl(zz)[1]
        if zz == start:
            # The conditional rules that match but whose conditions the
            # discharger did not prove.
            cond = []
            for r in rule_set():
                if not isinstance(r, Theorem):
                    continue
                try:
                    y = by_rewrite(r, index=0, asm=a)(start)
                except (ValueError, TypeError):
                    y = None
                if y is not None and len(get_syms_prems_concl(y)[1]) > 1:
                    cs = get_syms_prems_concl(y)[1][:-1]
                    cond.append("%s (needs %s)" % (r.name, ", ".join(
                        formula_str(get_syms_prems_concl(c)[2])
                        for c in cs)))
            _failure[0] = "simp made no progress (rules: %s)." % ", ".join(
                (r if isinstance(r, str) else r.name)
                for r in rule_set()) if rule_set() else "simp: no rules."
            if cond:
                _failure[0] += "  These match, but their conditions were " \
                    "not proved: %s; give them as premises, or use " \
                    "by_rewrite(..., side=...) to leave them as " \
                    "subgoals." % "; ".join(cond)
            return None
        closed = not left
        if not closed and _solves(by_auto(depth=1, max_nodes=20), left[0]):
            closed = True
        how = ", ".join("%s ×%d" % (k, v) for k, v in used.items())
        if comps:
            how += "; " + ", ".join("%s ×%d" % (k, v)
                                    for k, v in comps.items())
        _notes.append("simp: %s %s by %s" % (
            formula_str(x, turnstile=True),
            "proved" if closed else
            "to " + formula_str(left[0], turnstile=True), how))
        if closed:
            return _replace_formulas(z, i, [])
        return _replace_formulas(z, i, [left[0]])

    opts = [(r if isinstance(r, str) else r.name) for r in rs]
    if only:
        opts.append("only")
    if cas is not None:
        opts.append("cas=%r" % (cas,))
    if asm is not None:
        opts.append("asm=%r" % (asm,))
    if index != 0:
        opts.append("index=%s" % _index_str(index))
    # uses: the rules given, and those of the default set that
    # rewrote (added when the proof runs).
    t = _tactic(proof, "simp(%s)" % ", ".join(opts),
                [r for r in rs if isinstance(r, Theorem)], index)
    return t


def _follow_premise (z, y, a):
    # The premise that a became after the step from z to y: the new
    # premise of the subgoal (None if it is gone).
    old = set(get_syms_prems_concl(get_syms_prems_concl(z)[1][0])[1])
    ys = get_syms_prems_concl(y)[1]
    if not ys:
        return None
    new = [p for p in get_syms_prems_concl(ys[0])[1] if p not in old]
    return new[0] if len(new) == 1 else (a if a in
                                         get_syms_prems_concl(ys[0])[1]
                                         else None)


def by_simp_only (*rules, **kw):
    """by_simp with the rules alone (simp only of Lean)."""
    return by_simp(*rules, only=True, **kw)
