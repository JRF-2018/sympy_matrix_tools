# -*- coding: utf-8 -*-
"""The sets of ZF with atoms (ZFA), as Isabelle/ZF: sets are terms, and
x ∈ A is the predicate mem(x, A).

Give symbols=ZF (from sympy_matrix_tools.facts import ZF, or
dict(ZF, ...)) to read a formula so:

  * x ∈ A is mem(x, A), shown x ∈ A; A ⊆ B is subset(A, B), shown
    A ⊆ B (subsetI, subsetD; by_mem_unfold reads it as ∀x. x ∈ A →
    x ∈ B);
  * A ∪ B, A ∩ B, A ∖ B, A × B, Pow(A), ⋃F, ⋂F, ∅, {x ∈ A | φ(x)}
    (separation) and {t(x). x ∈ A} (replacement), image(f, A), are
    terms: Un(A, B), Int, Diff, Sigma, Powset, Union_, Inter_, ∅,
    Collect(A, λx. φ), RepFun(A, λx. t); in an argument of a function,
    write the names, F(Un(A, B));
  * A = B of such terms is an equation (equalityI gives it from ⊆
    both ways); an equation with a set of SymPy is refused (SymPy
    computes it to False);
  * the sets of SymPy (Interval(0, 1), {0, 1}, S.Reals, S.Naturals)
    are sets of atoms: x ∈ S is Contains(x, S), also when a unifier
    puts S in mem(x, ?A).

There is no universal set, no complement and no {x | φ} without a
bound set (they would give Russell's paradox).  A set may have sets
as its elements (Pow(A), ⋃F), and functions on sets are function
variables, F(A).

The pack zf has the rules of Isabelle/ZF for each operation (UnI1,
UnE, CollectI, ...) and the iff forms (Un_iff, ...), which
by_mem_unfold() uses to read x ∈ A ∪ B as x ∈ A ∨ x ∈ B and so on;
then by_tauto() or by_auto() finishes.

>>> from sympy_matrix_tools.facts import zf, ZF
>>> zf.Un_iff
axiom Un_iff: ∀A B x. x ∈ A ∪ B ↔ x ∈ A ∨ x ∈ B
"""

__version__ = '0.71.0' # Time-stamp: <2026-12-20T15:08:34Z>

from sympy import Symbol, Lambda, Implies, And, Or, Equivalent, Eq, \
    Basic, Set
from . import Pack
from ..zf_terms import ZF, MEM, SUBSET, EMPTY, ZF_FUNCTIONS

zf = Pack("zf")


def _A (name, statement, cite=None):
    return zf.axiom(name, statement, "Isabelle/ZF: " + (cite or name),
                    symbols=ZF)


# Inclusion (A ⊆ B is the predicate subset(A, B)).
_A("subsetI", "∀A B. (∀x. x ∈ A → x ∈ B) → A ⊆ B")
_A("subsetD", "∀A B x. A ⊆ B ∧ x ∈ A → x ∈ B")
_A("subset_iff", "∀A B. A ⊆ B ↔ (∀x. x ∈ A → x ∈ B)", "subset_def")
# Extensionality and foundation.
_A("equalityI", "∀A B. A ⊆ B ∧ B ⊆ A → A = B")
_A("equalityD1", "∀A B. A = B → A ⊆ B")
_A("mem_irrefl", "∀x. ¬(x ∈ x)")
_A("emptyE", "∀x. ¬(x ∈ ∅)")
# The operations: introduction and elimination rules.
_A("UnI1", "∀A B x. x ∈ A → x ∈ A ∪ B")
_A("UnI2", "∀A B x. x ∈ B → x ∈ A ∪ B")
_A("UnE", "∀A B x. x ∈ A ∪ B → x ∈ A ∨ x ∈ B")
_A("IntI", "∀A B x. x ∈ A ∧ x ∈ B → x ∈ A ∩ B")
_A("IntD1", "∀A B x. x ∈ A ∩ B → x ∈ A")
_A("IntD2", "∀A B x. x ∈ A ∩ B → x ∈ B")
_A("DiffI", "∀A B x. x ∈ A ∧ ¬(x ∈ B) → x ∈ A ∖ B")
_A("DiffD1", "∀A B x. x ∈ A ∖ B → x ∈ A")
_A("DiffD2", "∀A B x. x ∈ A ∖ B → ¬(x ∈ B)")
_A("PowI", "∀A B. A ⊆ B → A ∈ Pow(B)")
_A("PowD", "∀A B. A ∈ Pow(B) → A ⊆ B")
_A("CollectI", "∀A P x. x ∈ A ∧ P(x) → x ∈ {y ∈ A | P(y)}")
_A("CollectD1", "∀A P x. x ∈ {y ∈ A | P(y)} → x ∈ A")
_A("CollectD2", "∀A P x. x ∈ {y ∈ A | P(y)} → P(x)")
_A("RepFunI", "∀A f x. x ∈ A → f(x) ∈ {f(y). y ∈ A}")
_A("RepFunE", "∀A f z. z ∈ {f(y). y ∈ A} → (∃x. x ∈ A ∧ z = f(x))")
_A("UnionI", "∀F X x. X ∈ F ∧ x ∈ X → x ∈ ⋃F")
_A("UnionE", "∀F x. x ∈ ⋃F → (∃X. X ∈ F ∧ x ∈ X)")
_A("InterI", "∀F X x. X ∈ F ∧ (∀Y. Y ∈ F → x ∈ Y) → x ∈ ⋂F")
_A("InterD", "∀F X x. x ∈ ⋂F ∧ X ∈ F → x ∈ X")
_A("SigmaI", "∀A B a b. a ∈ A ∧ b ∈ B → pair(a, b) ∈ A × B")
_A("SigmaE", "∀A B z. z ∈ A × B → "
   "(∃a b. a ∈ A ∧ b ∈ B ∧ z = pair(a, b))")
_A("Pair_inject", "∀a b c d. pair(a, b) = pair(c, d) → a = c ∧ b = d")
# The iff forms, for by_mem_unfold.
_A("Un_iff", "∀A B x. x ∈ A ∪ B ↔ x ∈ A ∨ x ∈ B")
_A("Int_iff", "∀A B x. x ∈ A ∩ B ↔ x ∈ A ∧ x ∈ B")
_A("Diff_iff", "∀A B x. x ∈ A ∖ B ↔ x ∈ A ∧ ¬(x ∈ B)")
_A("Pow_iff", "∀A B. A ∈ Pow(B) ↔ A ⊆ B")
_A("separation", "∀A P x. x ∈ {y ∈ A | P(y)} ↔ x ∈ A ∧ P(x)")
_A("RepFun_iff", "∀A f z. z ∈ {f(y). y ∈ A} ↔ (∃x. x ∈ A ∧ z = f(x))")
_A("Union_iff", "∀F x. x ∈ ⋃F ↔ (∃X. X ∈ F ∧ x ∈ X)")
_A("Inter_iff", "∀F x. x ∈ ⋂F ↔ (∃X. X ∈ F) ∧ (∀X. X ∈ F → x ∈ X)")
_A("Sigma_iff", "∀A B z. z ∈ A × B ↔ "
   "(∃a b. a ∈ A ∧ b ∈ B ∧ z = pair(a, b))")
_A("extension", "∀A B. A = B ↔ A ⊆ B ∧ B ⊆ A")


def _number_sets ():
    # The sets of numbers of SymPy (sets of atoms) as subsets, ⊆ folded
    # (from the memberships of the pack sets; since 0.71.0).
    from ..fol import by_steps, by_auto
    from .set_facts import sets
    for name, a, b, rules in [
            ("Nat_subset_Nat0", "S.Naturals", "S.Naturals0",
             [sets.mem_nat0_of_mem_nat]),
            ("Nat0_subset_Int", "S.Naturals0", "S.Integers",
             [sets.mem_int_of_mem_nat0]),
            ("Int_subset_Rat", "S.Integers", "S.Rationals",
             [sets.mem_rat_of_mem_int]),
            ("Rat_subset_Real", "S.Rationals", "S.Reals",
             [sets.mem_real_of_mem_rat]),
            ("Int_subset_Real", "S.Integers", "S.Reals",
             [sets.mem_real_of_mem_int])]:
        zf.lemma(name, "%s ⊆ %s" % (a, b),
                 by_steps(by_mem_unfold(), by_auto(*rules)), symbols=ZF,
                 cite="SymPy: %s.is_subset(%s)" % (a, b))


def _is_zf_set (t):
    # A compound set term of ZF (Un(A, B), ..., ∅).
    return t == EMPTY or (getattr(t, 'func', None) in ZF_FUNCTIONS.values()
                          and type(t).__name__ != "pair")


def _unfold (f, used, fresh):
    """f with the memberships of compound sets read by the iff rules
    (Un_iff, ...) and the equations of such sets by extension, as far
    as they go; used collects the names of the rules."""
    from sympy import Not
    from ..apply import PredApply, Apply
    from ..fol import Exists, Bot, neg
    from ..logic_tools import is_ForAll
    from ..unif_tools import xreplace_avoiding
    go = lambda g: _unfold(g, used, fresh)
    mem = lambda x, a: PredApply(MEM, x, a)
    from sympy.assumptions import AppliedPredicate
    if is_ForAll(f) or (isinstance(f, AppliedPredicate)
                        and not isinstance(f, PredApply)
                        and str(getattr(f.function, 'name', '')) ==
                        "Exists"):
        lam = f.arguments[0]
        return type(f)(f.function, Lambda(lam.signature, go(lam.expr)))
    if isinstance(f, (And, Or, Implies, Equivalent, Not)):
        return f.func(*[go(a) for a in f.args])
    if isinstance(f, Eq) and (_is_zf_set(f.lhs) or _is_zf_set(f.rhs)):
        used.append("extension")
        l, r = f.lhs, f.rhs
        return go(And(PredApply(SUBSET, l, r), PredApply(SUBSET, r, l)))
    if isinstance(f, PredApply) and f.function == SUBSET \
       and len(f.arguments) == 2:
        used.append("subset_iff")
        z = fresh()
        a, b = f.arguments
        return go(ForAll_(z, Implies(mem(z, a), mem(z, b))))
    if not (isinstance(f, PredApply) and f.function == MEM
            and len(f.arguments) == 2):
        return f
    x, a = f.arguments
    if x.has(a):
        # R ∈ R with R = {x ∈ A | ¬(x ∈ x)}: read once, not again in
        # what it gives (which has R ∈ R).
        go = lambda g: g
    if a == EMPTY:
        used.append("emptyE")
        return Bot
    if not _is_zf_set(a):
        return f
    n = type(a).__name__
    args = a.args
    if n == "Un":
        used.append("Un_iff")
        return go(Or(mem(x, args[0]), mem(x, args[1])))
    if n == "Int":
        used.append("Int_iff")
        return go(And(mem(x, args[0]), mem(x, args[1])))
    if n == "Diff":
        used.append("Diff_iff")
        return go(And(mem(x, args[0]), neg(mem(x, args[1]))))
    if n == "Powset":
        used.append("Pow_iff")
        return go(PredApply(SUBSET, x, args[0]))
    if n == "Collect":
        used.append("separation")
        lam = args[1]
        body = xreplace_avoiding(lam.expr, {lam.signature[0]: x}) \
            if isinstance(lam, Lambda) else PredApply(lam, x)
        return go(And(mem(x, args[0]), body))
    if n == "RepFun":
        used.append("RepFun_iff")
        y = fresh()
        lam = args[1]
        fy = xreplace_avoiding(lam.expr, {lam.signature[0]: y}) \
            if isinstance(lam, Lambda) else Apply(lam, y)
        return go(Exists(Lambda(y, And(mem(y, args[0]), Eq(x, fy)))))
    if n == "Union_":
        used.append("Union_iff")
        X = fresh()
        return go(Exists(Lambda(X, And(mem(X, args[0]), mem(x, X)))))
    if n == "Inter_":
        used.append("Inter_iff")
        X, Y = fresh(), fresh()
        return go(And(Exists(Lambda(X, mem(X, args[0]))),
                      ForAll_(Y, Implies(mem(Y, args[0]), mem(x, Y)))))
    if n == "Sigma":
        used.append("Sigma_iff")
        p, q = fresh(), fresh()
        return go(Exists(Lambda(p, Exists(Lambda(q, And(
            mem(p, args[0]), mem(q, args[1]),
            Eq(x, ZF_FUNCTIONS["pair"](p, q))))))))
    return f


def ForAll_ (v, body):
    from ..logic_tools import ForAll
    return ForAll(Lambda(v, body))


def by_mem_unfold (index=None):
    """A step that reads the memberships of the compound sets of ZF in
    the subgoals (all, or those chosen by index) by the iff rules of
    zf: x ∈ A ∪ B is x ∈ A ∨ x ∈ B (Un_iff), x ∈ {y ∈ A | φ(y)} is x ∈
    A ∧ φ(x) (separation), A ∈ Pow(B) is A ⊆ B (Pow_iff), x ∈ {f(y). y
    ∈ A} is ∃y. y ∈ A ∧ x = f(y) (RepFun_iff), ⋃, ⋂, ×, x ∈ ∅ (⊥), A
    ⊆ B is ∀x. x ∈ A → x ∈ B (subset_iff), and an equation of such
    sets A = B is A ⊆ B ∧ B ⊆ A (extension).  Then
    by_tauto() or by_auto() goes on.  It fails if nothing changes."""
    from ..fol import _tactic, _pick, _failure, _notes
    from .. import fol as _fol
    from ..fol_arith import _targets
    from ..logic_tools import get_syms_prems_concl, formula_str, \
        and_implication_normal_form, ForAll, is_ForAll
    from sympy.assumptions import AppliedPredicate

    def proof (z):
        gvs, prems, il = get_syms_prems_concl(z)
        new = list(prems)
        changed = []
        used = []
        for i in _targets(z, index):
            x = prems[i]
            names = {str(s.name) for s in x.atoms(Symbol)}
            def fresh ():
                j = 1
                while "x%d" % j in names:
                    j += 1
                names.add("x%d" % j)
                return Symbol("x%d" % j)
            u = []
            y = _unfold(x, u, fresh)
            if y != x:
                new[i] = y
                changed.append(i)
                used += u
        if not changed:
            _failure[0] = "mem_unfold: no membership of a compound set " \
                "of ZF to read (⊆, Un, Int, Diff, Pow, Collect, " \
                "RepFun, ⋃, ⋂, ×, ∅)."
            return None
        names = list(dict.fromkeys(used))
        _notes.append("mem_unfold: by %s" % ", ".join(names))
        for nm in names:
            _fol._used_now.append(getattr(zf, nm))
        r = Implies(And(*new), il) if new else il
        if gvs:
            r = ForAll(Lambda(gvs, r))
        r = and_implication_normal_form(r, free_dummy=False)
        # The subgoals that became True (SymPy computes x ∈ A ∨ x ∈ B →
        # x ∈ B ∨ x ∈ A so) are proved.
        gvs, prems, il = get_syms_prems_concl(r)
        def true (x):
            while isinstance(x, AppliedPredicate) and is_ForAll(x):
                x = x.arguments[0].expr
            return x == True
        keep = [x for x in prems if not true(x)]
        if len(keep) != len(prems):
            r = Implies(And(*keep), il) if keep else il
            if gvs:
                r = ForAll(Lambda(gvs, r))
        return r
    return _tactic(proof, "mem_unfold(%s)" % (
        "" if index is None else "index=%r" % (index,)), [], index)


_number_sets()
