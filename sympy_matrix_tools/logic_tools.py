# -*- coding: utf-8 -*-
"""Isabelle-style proofstates on a minimal core (ForAll, Implies, And).

A proofstate is an implication whose premises are subgoals and whose
conclusion is the goal (FrozenGoal).  Wild symbols are metavariables.
make_proofstate, resolve_implications, eresolve_implications,
remove_trivial_assumptions, split_goals and melt_theorem make proofs;
auto searches proofs.  formula_str and print_proofstate show formulas
in the logical notation.

See docs/logic.md and docs/fol.md.
"""
__version__ = '0.79.1' # Time-stamp: <2026-12-26T09:31:39Z>

import re
import functools
import itertools
import operator
import time
import warnings
from sympy.printing.str import StrPrinter
from sympy import And, Implies, Predicate, Lambda, AppliedPredicate, Wild,\
    sympify, Basic, Symbol, MatrixSymbol, Equivalent, Or, Not, Equality, \
    MatMul, MatAdd, Transpose, Mul, Trace, GreaterThan, LessThan, \
    StrictGreaterThan, StrictLessThan, Tuple, block_collapse, MatrixExpr, \
    ZeroMatrix, MatrixBase, Add, Pow, S, cancel
from sympy.core.parameters import evaluate
from sympy.logic.boolalg import BooleanFunction, Boolean
from sympy.unify import unify
from .matrix_symbol import make_dummy, make_wild, fresh_symbols, \
    reshape, occurring_symbols
from .unif_tools import rename_bound_symbols_uniquely, construct_term, \
    xreplace_avoiding, renamed_symbol
from .apply import Apply, MatApply, PredApply
from .hounif import ho_unify, eval_matrix_ops, _keeps_assumptions, \
    MAX_AC_ARGS
from .kinds import fact_kinds, with_facts, takes, kind, is_quantifier, \
    quantifier_kinds, at_kind


ForAll = Predicate("ForAll")


def is_ForAll (z):
    return isinstance(z, AppliedPredicate) and z.function == ForAll


class FrozenGoal (BooleanFunction):
    """Semantically be an identity (lambda x: x)"""
    @classmethod
    def eval (cls, arg, dummy=()):
        pass

    def to_nnf (self, simplify=True):
        return self

    def to_anf (self, deep=True):
        return self

    def wild_dummy (self):
        if len(self.args) < 2:
            return ()
        return self.args[1]

    def melt (self):
        return self.args[0]


def is_symbol_boolean (z):
    try:
        return z.is_boolean
    except:
        pass
    try:
        return z.is_bool
    except:
        pass
    try:
        return z._assumptions["boolean"]
    except:
        pass
    try:
        return z._assumptions["bool"]
    except:
        pass
    return None


_eval_matrix = eval_matrix_ops


_INEQS = (GreaterThan, LessThan, StrictGreaterThan, StrictLessThan)


def _is_ineq (z):
    return isinstance(z, _INEQS)


def _neg_normal (z, premise=False):
    # Negations in the form of this library: SymPy's Not(X) (e.g. from
    # Implies(X, false)) is X -> Bot.  A premise ¬R with an inequality
    # R is the complementary inequality, ¬(a <= b) is a > b, as SymPy's
    # Not makes it (and SymPy makes a > b & a <= b False); not
    # elsewhere, so that ccontr (¬¬R -> R) gives the premise ¬R.
    bot = _bot()
    if premise and isinstance(z, Implies) and len(z.args) == 2 \
       and z.args[1] == bot and _is_ineq(z.args[0]):
        return z.args[0].negated
    if not z.has(Not):
        return z
    def rec (z):
        if isinstance(z, Not):
            a = rec(z.args[0])
            return a.negated if _is_ineq(a) else Implies(a, bot)
        if isinstance(z, Implies):
            args = [rec(a) for a in z.args]
            return z if args == list(z.args) else Implies(*args)
        if isinstance(z, (And, Or, Equivalent)):
            args = [rec(a) for a in z.args]
            return z if args == list(z.args) else z.func(*args)
        if isinstance(z, AppliedPredicate) and len(z.arguments) == 1 \
           and isinstance(z.arguments[0], Lambda):
            lam = z.arguments[0]
            e = rec(lam.expr)
            return z if e == lam.expr else \
                z.function(Lambda(lam.signature, e))
        return z
    return rec(z)


def and_implication_normal_form (il, free_wild=True, free_dummy=True,
                                 premise=False):
    il = _neg_normal(_eval_matrix(il), premise)
    if not isinstance(il, Implies) and not is_ForAll(il):
        return rename_bound_symbols_uniquely(il, free_wild=free_wild,
                                             free_dummy=free_dummy)
    prems = []
    vs = []
    while True:
        if isinstance(il, Implies):
            prems.extend(il.args[0:len(il.args) - 1])
            il = il.args[len(il.args) - 1]
        elif is_ForAll(il) \
             and len(il.arguments) == 1 \
             and isinstance(il.arguments[0], Lambda):
            lam = il.arguments[0]
            lvs = lam.signature
            larg = lam.expr
            # (A matrix whose shape has a bound variable gets the
            # shape of its dummy; xreplace replaces it as a whole.)
            rd = fresh_symbols(lvs, lambda x, o: make_dummy(x, o.name))
            vs.extend(rd[x] for x in lvs)
            il = larg.xreplace(rd)
        else:
            break
    prems = sum([(list(a.args) if isinstance(a, And) else [a])
                 for a in prems], [])
    prems = [and_implication_normal_form(x, free_wild=False,
                                         free_dummy=False, premise=True)
             for x in prems]
    # A premise ForAll x. (H -> A & B) is split into ForAll x. (H -> A)
    # and ForAll x. (H -> B).
    l = []
    while prems:
        x = prems.pop(0)
        # A subgoal A <-> B (a premise of the FrozenGoal) is split as
        # ForAll x. (A <-> B) is, also without variables (since 0.74.0).
        sp = _split_concl(x) if isinstance(x, (Implies, AppliedPredicate)) \
            or isinstance(x, Equivalent) and isinstance(il, FrozenGoal) \
            else None
        if sp is None:
            l.append(x)
        else:
            prems = [and_implication_normal_form(y, free_wild=False,
                                                 free_dummy=False)
                     for y in sp] + prems
    prems = l

    r = Implies(And(*prems), il)
    vs = [x for x in vs if x in occurring_symbols(r)]
    if vs:
        vs = sorted(vs, key=lambda x: x.name)
        r = ForAll(Lambda(tuple(vs), r))

    r = alpha_trivial(r)
    return rename_bound_symbols_uniquely(r, free_wild=free_wild,
                                         free_dummy=free_dummy)


from sympy.logic.boolalg import true


def _term_binders (e):
    # Whether e has a term that binds variables (unif_tools.binder_parts)
    # other than the Lambda of a quantifier (∀x. ..., whose names the
    # normal form makes unique by itself).
    from sympy import Sum, Product, Integral, Limit, ConditionSet
    from sympy.tensor.array import ArrayComprehension
    if e.has(Sum, Product, Integral, Limit, ConditionSet,
             ArrayComprehension):
        return True
    def go (e, under_q):
        if isinstance(e, Lambda) and not under_q:
            return True
        if e.is_Atom:
            return False
        # The Lambda of a quantifier ∀x. ... or ∃x. ...
        q = isinstance(e, AppliedPredicate) and str(e.function) in (
            "Q.ForAll", "Q.Exists")
        return any(go(a, q) for a in e.args)
    return e.has(Lambda) and go(e, False)


def alpha_key (e, all_binders=False):
    """e with the variables of its binders (sums, products, integrals,
    limits, Lambda, ...: unif_tools.binder_parts) renamed by their
    depth, so that terms equal up to the names of the bound variables
    have the same key: Sum(a(i), (i, 1, n)) and Sum(a(k), (k, 1,
    n)).  A formula whose only binders are quantifiers is returned as
    it is (the normal form names them), except with all_binders."""
    from .unif_tools import binder_parts
    def go (e, depth, quantified=False):
        if e.is_Atom:
            return e
        bp = binder_parts(e)
        if bp is not None:
            vs, items, rebuild = bp
            # A matrix variable keeps its kind and shape (which may
            # have an earlier variable).  The assumptions of a scalar
            # variable are not compared (Sum(f(i), (i, 1, n)) with an
            # integer i is Sum(f(j), (j, 1, n))), as in the unification.
            ws, ren = [], {}
            for k, v in enumerate(vs):
                name = "_alpha%d" % (depth + k)
                # (Those of a quantifier are: ∃n. P(n) of the natural
                # numbers is not ∃x. P(x).)
                w = renamed_symbol(v.xreplace(ren), name) \
                    if isinstance(v, MatrixSymbol) else Symbol(
                        name, **({k: True for k in kind(v)}
                                 if quantified else {}))
                ren[v] = w
                ws.append(w)
            try:
                ts = [go(t.xreplace({v: ren[v] for v in vs[:k]}),
                         depth + k) for t, k in items]
                return rebuild(ws, ts)
            except Exception:
                return e
        q = is_quantifier(e)
        args = [go(a, depth, q) for a in e.args]
        try:
            return construct_term(e.func, *args)
        except Exception:
            return e
    if not all_binders and not _term_binders(e):
        return e
    return go(e, 0)


def alpha_trivial (f):
    """f with True for its equations whose sides are equal up to the
    names of the indices of sums (alpha_key), and for its implications
    whose conclusion is one of the premises so; sound anywhere."""
    if not _term_binders(f):
        return f
    def go (f):
        if isinstance(f, Equality):
            if f.lhs != f.rhs and alpha_key(f.lhs) == alpha_key(f.rhs):
                return true
            return f
        if isinstance(f, Implies):
            args = [go(a) for a in f.args]
            c = args[-1]
            ps = []
            for a in args[:-1]:
                ps += list(a.args) if isinstance(a, And) else [a]
            if _term_binders(c) and alpha_key(c) in \
               [alpha_key(p) for p in ps]:
                return true
            return Implies(*args)
        if isinstance(f, (And, Or)):
            return f.func(*[go(a) for a in f.args])
        if is_ForAll(f) and isinstance(f.arguments[0], Lambda):
            lam = f.arguments[0]
            b = go(lam.expr)
            if b == true:
                return true
            return f if b == lam.expr else ForAll(Lambda(lam.signature, b))
        return f
    return go(f)


def make_outer_forall_wild (z):
    if not is_ForAll(z):
        return z
    if not len(z.arguments) == 1 or not isinstance(z.arguments[0], Lambda):
        return z
    lvs = z.arguments[0].signature
    larg = z.arguments[0].expr
    d = fresh_symbols(lvs, lambda x, o: make_wild(x, o.name))
    return larg.xreplace(d)


def _is_quantifier (z):
    return isinstance(z, AppliedPredicate) \
        and str(z.function.name) in ("ForAll", "Exists")


def make_bound_symbols_wild (z, unif=None, quant=True):
    # Only the variables of quantifiers (quant: z is the Lambda of
    # one) become Wild's; a Lambda in a term, e.g. of a
    # FunctionMatrix, or a Sum keeps its variables (they would remain
    # as metavariables in the subgoals).
    if unif is None:
        unif = {}
    if z in unif:
        return unif[z]
    if z.is_Atom:
        return z
    inv = {}
    if hasattr(z, 'bound_symbols') and not quant:
        b = set(z.bound_symbols)
        unif = {x: y for x, y in unif.items() if x not in b}
    elif hasattr(z, 'bound_symbols'):
        b = set(z.bound_symbols)
        f = z.free_symbols & b
        orig_unif = unif
        unif = unif.copy()
        for x in sorted(b, key=lambda x: isinstance(x, MatrixSymbol)):
            y = make_wild(reshape(x, unif), x.name)
            unif[x] = y
            if x in f:
                inv[y] = x if x not in orig_unif else orig_unif[x]
    return \
        construct_term(z.func,
                       *[make_bound_symbols_wild(a, unif,
                                                 _is_quantifier(z))
                         for a in z.args]).subs(inv)


def get_forall_symbols (z):
    vs = []
    while is_ForAll(z) and isinstance(z.arguments[0], Lambda):
        vs.extend(list(z.arguments[0].signature))
        z = z.arguments[0].expr
    return tuple(vs), z


def get_syms_prems_concl (z):
    """Get ForAll symbols and premises and conclusion."""
    vs = []
    while is_ForAll(z) and isinstance(z.arguments[0], Lambda):
        vs.extend(list(z.arguments[0].signature))
        z = z.arguments[0].expr
    if not isinstance(z, Implies):
        return tuple(vs), [], z
    il = z
    prems = []
    while isinstance(il, Implies):
        prems.extend(il.args[0:len(il.args) - 1])
        il = il.args[len(il.args) - 1]
    prems = sum([(list(a.args) if isinstance(a, And) else [a])
                 for a in prems], [])
    return tuple(vs), prems, il


def get_numbered_premise (z, num):
    syms, prems, il = get_syms_prems_concl(z)
    if not prems:
        return None
    if num < len(prems):
        return prems[num]
    return None


def bound_symbols_for_free (z, quant=False):
    # The variables bound around each free symbol (a metavariable must
    # not take them).  The binders of terms (sums, integrals, limits,
    # the Lambda of a FunctionMatrix, ...: unif_tools.binder_parts) are
    # left out: the substitutions rename them apart
    # (unif_tools.xreplace_avoiding), so a value with a free symbol of
    # the same name is no capture.  quant: z is the Lambda of ∀ or ∃.
    from .unif_tools import binder_parts
    b = set()
    if hasattr(z, 'bound_symbols') and (quant or binder_parts(z) is None):
        b = set(z.bound_symbols)
    d = {}
    if b:
        for v in z.free_symbols:
            d[v] = b
    q = isinstance(z, AppliedPredicate) and str(z.function) in (
        "Q.ForAll", "Q.Exists")
    for x in z.args:
        d1 = bound_symbols_for_free(x, q)
        for k, v in d1.items():
            if k not in d:
                d[k] = set()
            d[k] = d[k] | v
    return d


def simple_match (m, z):
    if m == z:
        return True
    if isinstance(m, Predicate):
        return m in z.atoms(Predicate)
    if isinstance(m, type):
        return not not z.atoms(m)
    if isinstance(m, Basic):
        # A pattern with Wild's: higher-order unification (which
        # knows matrices and Apply), then SymPy's match.
        ws = m.atoms(Wild)
        if ws:
            try:
                for d in ho_unify(m, z):
                    if set(d) <= ws:
                        return True
            except Exception:
                pass
        try:
            return m.match(z) is not None
        except Exception:
            return False
    if isinstance(m, str):
        return pattern_match(m, z)
    return False


def name_match (m, z):
    # z has a variable named m, or m with a number (b for b3).
    vs = z.atoms(Symbol) | z.atoms(MatrixSymbol)
    names = {v.name for v in vs}
    if m in names:
        return True
    names = {re.sub(r'(.*[^01-9])([01-9]+)$', r'\1', s)
             for s in names}
    return m in names


def subterm_match (m, z):
    if formula_match(m, z):
        return True
    if z.is_Atom:
        return False
    return any([formula_match(m, a) for a in z.args])


def prem_match (m, z):
    vs, prems, concl = get_syms_prems_concl(z)
    cond, num = separate_cond_num(m)
    if num is None:
        return any([formula_match(cond, a) for a in prems])
    if num < len(prems):
        return formula_match(cond, prems[num])
    return False


def concl_match (m, z):
    vs, prems, concl = get_syms_prems_concl(z)
    return formula_match(m, concl)


def premnum_match (m, z):
    vs, prems, concl = get_syms_prems_concl(z)
    n = len(prems)
    if isinstance(m, int):
        return n == m
    rel, m = m
    if rel == "==":
        return n == m
    if rel == ">=":
        return n >= m
    if rel == ">":
        return n > m
    if rel == "<=":
        return n <= m
    if rel == "<":
        return n < m
    if rel == "!=":
        return n != m
    raise ValueError("%s is not a valid relation" % str(rel))


def _pattern_pred (text, symbols=None, context=None):
    # The predicate "matches the pattern text" (in the logical
    # notation, e.g. "G(_) → _ = _"; see logic_parser.match_pattern): a
    # formula by match_pattern, a term by term_matcher with the names
    # of context (or of the term itself).  With context, every
    # subterm or subformula is matched by region_matcher (the regions
    # of at=).
    from .logic_parser import match_pattern, term_matcher, region_matcher
    cell = []
    def pred (z):
        if context is None:
            # A name of subgoals (fol.by_name_goal) comes before the
            # pattern.
            h = goal_name_hook[0]
            r = None if h is None else h(text, z)
            if r is not None:
                return r
        if context is None and _is_formula(z):
            return match_pattern(text, z, symbols)
        if context is None:
            return term_matcher(text, z, symbols)(z)
        if not cell:
            cell.append(region_matcher(text, context, symbols))
        return cell[0](z)
    return pred


def pattern_match (m, z):
    # m is a pattern in the logical notation, e.g. "G(_) → _ = _"; see
    # logic_parser.match_pattern.
    return _pattern_pred(m)(z)


def pred_match (m, z):
    # m is a function of z (a compiled pattern).
    return bool(m(z))


# Set by fol: a function (name, z) -> whether z is a subgoal named name
# (fol.by_name_goal), or None if name is not a name of subgoals.
goal_name_hook = [None]


def goal_match (m, z):
    # ("goal", "g1"): z is a subgoal named g1 (or comes from one).
    h = goal_name_hook[0]
    return bool(h is not None and h(m, z))


def not_match (m, z):
    return not formula_match(m, z)


def or_match (m, z):
    return any([formula_match(a, z) for a in m])


_formula_match_table = {
    "prem": prem_match,
    "premnum": premnum_match,
    "sub": subterm_match,
    "concl": concl_match,
    "not": not_match,
    "or": or_match,
    "match": pattern_match,
    "name": name_match,
    "goal": goal_match,
    "pred": pred_match,
    "simple": simple_match
}


def _map_patterns (m, f):
    # The condition m of formula_match with every pattern string s in
    # it replaced by ("pred", f(s)).
    if isinstance(m, str):
        return ("pred", f(m))
    if isinstance(m, tuple) and len(m) == 2 \
       and m[0] in _formula_match_table:
        k, a = m
        if k in ("match", "simple") and isinstance(a, str):
            return ("pred", f(a))
        if k in ("name", "goal", "premnum", "pred", "match", "simple"):
            return m
        if k == "or":
            return ("or", [_map_patterns(b, f) for b in a])
        return (k, _map_patterns(a, f))
    if isinstance(m, list):
        return [_map_patterns(a, f) for a in m]
    if isinstance(m, tuple):
        return tuple(_map_patterns(a, f) for a in m)
    return m


def pattern_cond (m, symbols=None, context=None):
    """The condition m of formula_match (an index) with its pattern
    strings read with the names symbols (a dict, in addition to those
    of the formula), and as terms with the names of the formula
    context if given (for the subterms of it)."""
    if not symbols and context is None:
        return m
    return _map_patterns(m, lambda s: _pattern_pred(s, symbols, context))

def formula_match (m, z):
    if isinstance(m, tuple):
        if len(m) == 2 and m[0] in _formula_match_table:
            m = [m]
        else:
            m = list(m)
    elif not isinstance(m, list):
        m = [m]
    for m1 in m:
        if isinstance(m1, tuple):
            r = False
            if m1[0] in _formula_match_table:
                r = _formula_match_table[m1[0]](m1[1], z)
            if not r:
                return False
        elif not simple_match(m1, z):
            return False
    return True


def separate_cond_num (num):
    if num is None:
        return None, None
    if isinstance(num, int):
        return None, num
    m = num
    if isinstance(m, tuple):
        if len(m) == 2 and m[0] in _formula_match_table:
            m = [m]
        else:
            m = list(m)
    elif not isinstance(m, list):
        m = [m]
    ints = [i for i in m if isinstance(i, int)]
    m = [a for a in m if not isinstance(a, int)]
    i = None
    if ints:
        i = ints[0]
    return m, i


def get_prems_index (prems, index):
    """The index of the premise (subgoal) chosen by index: a number
    (negative from the end), or a condition of formula_match, with a
    number in a list for the n-th match (from 0, negative from the
    end), e.g. ("concl", Equality) or [("concl", Equality), -1].  A
    string is a pattern in the logical notation (see
    logic_parser.match_pattern), e.g. "G(_) → _ = _" or ["G(_)", -1];
    ("name", "b") is a subgoal with a variable named b (or b3), and
    ("goal", "g1") a subgoal named g1 by fol.by_name_goal (a string
    that is such a name is the name, not a pattern).
    None if there is none."""
    m, i = separate_cond_num(index)
    if m is None and i is None:
        return None
    if m is None and isinstance(i, int):
        if i < 0:
            i += len(prems)
        return i if 0 <= i < len(prems) else None
    if i is None:
        i = 0
    l = []
    for j, x in enumerate(prems):
        if formula_match(m, x):
            l.append(j)
    if -len(l) <= i < len(l):
        return l[i]
    return None


def _contract_double_lift (z, exclude=()):
    exclude = set(exclude)
    
    if isinstance(z, Apply) and isinstance(z.function, Apply) \
       and z.function.function.is_Symbol and z.function.function.is_Wild \
       and z not in exclude:
        symbols = z.function.arguments
        if isinstance(z, MatApply):
            return MatApply(*z.shape, z.function.function,
                            *(tuple(z.arguments) + tuple(symbols)))
        return z.func(z.function.function,
                      *(tuple(z.arguments) + tuple(symbols)))
    if z.is_Atom:
        return z
    return \
        construct_term(z.func,
                       *[_contract_double_lift(a, exclude=exclude)
                         for a in z.args])


def _wild_arities (z):
    # The number of arguments of the metavariables applied in z (?T of
    # ?T(u)), for their bare occurrences (M(?T)).
    r = {}
    for a in z.atoms(Apply):
        f = a.function
        if isinstance(f, Wild) and not isinstance(a, MatApply):
            r.setdefault(f, len(a.arguments))
    return r


def _lift_wild (z, symbols, exclude=(), arities=None):
    exclude = set(exclude)
    if arities is None:
        arities = _wild_arities(z) if symbols else {}
    
    if isinstance(z, Apply) and z.function.is_Symbol and z.function.is_Wild \
       and z.function not in exclude:
        args = tuple([_lift_wild(x, symbols, exclude=exclude,
                                 arities=arities)
                      for x in z.arguments]) + tuple(symbols)
        if isinstance(z, MatApply):
            return MatApply(*z.shape, z.function, *args)
        return z.func(z.function, *args)
    if z.is_Symbol and z.is_Wild and z not in exclude:
        if z.is_Matrix:
            # The metavariables in its shape are lifted too (?M of shape
            # (?k + 1)×(?k + 1) is ?M(x) of shape (?k(x) + 1)×...).
            shape = [_lift_wild(sympify(n), symbols, exclude=exclude,
                                arities=arities)
                     for n in z.shape]
            return MatApply(*shape, Wild(z.name, exclude=z.exclude),
                            *symbols)
        if is_symbol_boolean(z):
            return PredApply(Wild(z.name, exclude=z.exclude), *symbols)
        if arities.get(z):
            # A function variable bare, M(?T), where ?T(u) is ?T(u, x):
            # λu. ?T(u, x) (since 0.68.0; it was ?T(x), of another
            # arity).
            from sympy import Dummy
            us = tuple(Dummy("u%d" % j) for j in range(arities[z]))
            return Lambda(us, Apply(Wild(z.name, exclude=z.exclude,
                                         **z.assumptions0),
                                    *(us + tuple(symbols))))
        # It keeps the assumptions (?k(x) of a nonnegative k).
        return Apply(Wild(z.name, exclude=z.exclude, **z.assumptions0),
                     *symbols)
    if z.is_Atom:
        return z
    inv = {}
    if hasattr(z, 'bound_symbols'):
        # A bound matrix whose shape has a metavariable (∀M. ... with M
        # of shape (?k + 1)×(?k + 1)) has the lifted shape.
        ren = {}
        b = set(z.bound_symbols)
        for x in z.bound_symbols:
            if isinstance(x, MatrixSymbol):
                ws = [w for w in Tuple(*x.shape).free_symbols
                      if w.is_Wild and w not in exclude and w not in b]
                if ws:
                    ren[x] = reshape(x, {w: _lift_wild(w, symbols, exclude,
                                                       arities)
                                         for w in ws})
        if ren:
            # Without evaluation: Eq(M, ZeroMatrix(?k + 1, ...)) would
            # be False until the ZeroMatrix is lifted too (below).
            with evaluate(False):
                z = z.xreplace(ren)
        b = set(z.bound_symbols)
        f = z.free_symbols & b
        for x in f:
            inv[x] = _lift_wild(x, symbols, exclude, arities)
        exclude = exclude | b
    return \
        construct_term(z.func,
                       *[_lift_wild(a, symbols, exclude, arities)
                         for a in z.args]).subs(inv)


def lift_wild (z, symbols, exclude=()):
    return _contract_double_lift(_lift_wild(z, symbols, exclude=exclude),
                                 exclude=exclude)



def make_proofstate (z, split_prems=False):
    if split_prems:
        z = rename_bound_symbols_uniquely(z, free_dummy=False)
        f = z.free_symbols
        gvs, prems, il = get_syms_prems_concl(z)
        f = f | set(gvs)
        f = [v for v in f if v.is_Wild]
        f = sorted(f, key=lambda x: x.name)
        d = fresh_symbols(f, lambda v, o: make_dummy(v, o.name))
        df = [d[v] for v in f]
        z = z.xreplace(d)
        prems = [y.xreplace(d) for y in prems]
        il = il.xreplace(d)
        return prems, \
            and_implication_normal_form(Implies(il, FrozenGoal(z,\
                                                               tuple(df))),
                                        free_dummy=False)
    return and_implication_normal_form(Implies(z, FrozenGoal(z)),
                                       free_dummy=False)


# SymPy may refuse an instance, e.g. zoo > 0 (TypeError) for [1/x > 0]
# with x := 0.  Such a candidate of a proof step is skipped.  (IndexError:
# a bug of SymPy 1.14 for f(Lambda(x, x)) <= a.)
_SUBST_ERRORS = (TypeError, ValueError, ZeroDivisionError, IndexError)


def _subst (d, *parts):
    """Apply the unifier d to each part (an expression or a list of
    them).  Return the list of the results, or None if SymPy refuses
    one of them."""
    try:
        return [[xreplace_avoiding(y, d) for y in p] if isinstance(p, list)
                else xreplace_avoiding(p, d) for p in parts]
    except _SUBST_ERRORS:
        return None


def _unif_replace (d, inv):
    r = {}
    for k, v in d.items():
        r[k] = v.xreplace(inv)
    return r


def _shapes_agree (r, terms, subst):
    # The fallback methods see neither the shapes nor the assumptions:
    # the value of a matrix metavariable must have its shape (?N of
    # shape (?k + 2)×(?k + 2) does not take a 1×1 B with ?k left
    # unbound), and a metavariable of a nonnegative k does not take -1.
    for w, v in r.items():
        if isinstance(w, Wild) and not _keeps_assumptions(w, v):
            return False
        if not (getattr(w, 'is_Matrix', False) and hasattr(w, 'shape')) \
           or isinstance(v, Lambda) or not hasattr(v, 'shape'):
            continue
        for a, b in zip(w.shape, v.shape):
            if (sympify(a).xreplace(r) - b).expand() != 0:
                return False
    for z in terms:
        for m in z.atoms(Apply):
            # ?k(x): λx. x has lost the assumptions of x.
            if isinstance(m, (MatApply, PredApply)) \
               or not isinstance(m.function, Wild) or m.function not in r \
               or is_symbol_boolean(m.function):
                continue
            v = subst(m, r)
            if not getattr(v, 'is_Matrix', False) \
               and not (isinstance(v, Boolean) and not v.is_Symbol) \
               and not takes(m.function, v):
                return False
        for m in z.atoms(MatApply):
            if m.function not in r:
                continue
            v = subst(m, r)
            if not hasattr(v, 'shape'):
                continue
            for a, b in zip(m.shape, v.shape):
                if (subst(sympify(a), r) - b).expand() != 0:
                    return False
    return True


def _match_or_unify (z1, z2, exclude=(), prems=()):
    # prems are the premises of the subgoal, which may say of what kind
    # a term is (x ∈ S.Naturals0); see the module kinds.
    d = fresh_symbols(list(set(exclude)),
                      lambda v, o: make_dummy(v, o.name))
    kinds = {t.xreplace(d): a for t, a in fact_kinds(tuple(prems)).items()}
    return with_facts(kinds, _match_or_unify_in(z1, z2, d))


def _match_or_unify_in (z1, z2, d):
    inv = {y: v for v, y in d.items()}
    z1 = z1.xreplace(d)
    z2 = z2.xreplace(d)
    seen = []
    def candidates ():
        # Higher-order pattern unification first, and then the old
        # methods of SymPy as fallback.
        yield from ho_unify(z1, z2)
        # The old methods may raise errors on matrix expressions.
        for a, b in ((z1, z2), (z2, z1)):
            try:
                r = a.match(b)
            except Exception:
                r = None
            if r is not None:
                yield r
        w = z1.atoms(Wild) | z2.atoms(Wild)
        # The unify of SymPy tries all the orders of a ∧ or ∨.
        if any(len(a.args) > MAX_AC_ARGS for z in (z1, z2)
               for a in z.atoms(And, Or)):
            return
        try:
            yield from unify(z1, z2, variables=w)
        except Exception:
            pass
    # Wild's in binder positions of Lambda are bound variables, not
    # metavariables.
    binders = set()
    for lam in z1.atoms(Lambda) | z2.atoms(Lambda):
        binders |= set(lam.signature)
    if not (z1.atoms(Wild) | z2.atoms(Wild)) - binders:
        # No metavariable: z1 and z2 are the same formula up to the
        # names of the bound variables, or there is no unifier.  The
        # unify of SymPy would try all the orders of the parts of a ∧
        # (n! of them; since 0.79.1).
        if next(ho_unify(z1, z2), None) == {} \
           or alpha_key(z1, all_binders=True) \
           == alpha_key(z2, all_binders=True):
            yield {}
        return
    def subst (z, r):
        for i in range(10):
            z2 = eval_matrix_ops(xreplace_avoiding(z, r))
            if z2 == z:
                break
            z = z2
        return z
    cands = candidates()
    while True:
        try:
            r = next(cands)
        except StopIteration:
            return
        except _SUBST_ERRORS:
            # An instance refused by SymPy during the unification.
            return
        if set(r.keys()) & binders:
            continue
        # The fallback methods may return a non-unifier, e.g. Or(A_, B_)
        # for Implies(A, B).
        try:
            a, b = subst(z1, r), subst(z2, r)
            if a != b and next(ho_unify(a, b), None) != {}:
                continue
            if not _shapes_agree(r, (z1, z2), subst):
                continue
            r = _unif_replace(r, inv)
        except _SUBST_ERRORS:
            continue
        if r not in seen:
            seen.append(r)
            yield r


def _resolve_implications (x, z, bounded=None, fw=(), gvs=()):
    if bounded is None:
        bounded = {}
    lvs, xprems, xil = get_syms_prems_concl(x)
    z = lift_wild(z, gvs + lvs)
    zvs, zprems, zil = get_syms_prems_concl(z)
    assert not zvs

    for d in _match_or_unify(xil, zil, exclude=fw + gvs + lvs,
                             prems=xprems):
        done = True
        for k, v in d.items():
            if k in bounded and bounded[k] & v.free_symbols:
                done = False
                break
        if done:
            u = _subst(d, xprems, zprems)
            if u is None:
                continue
            nxprems, nzprems = u
            if nxprems:
                nzprems = [Implies(And(*nxprems), y) for y in nzprems]
            if lvs:
                nzprems = [ForAll(Lambda(lvs, y)) for y in nzprems]
            yield nzprems, d


def iter_resolve_implications (proofstate, z, index=None, num=0,
                               resolver=_resolve_implications, **kwargs):

    """
    Return the next proofstate which is resolved by proofstate and z.

    I referred to the generic proof assistant Isabelle.

    Parameters
    ==========

    proofstate : an implication whose premises are subgoals and
    conclusion is the goal. Each proofstate is an ordinary theorem
    itself. You can resolve a usual theorem that does not use
    FrozenGoal.

    z : a theorem to be applied to the proofstate.

    index : specifies the subgoal (premise) to have z applied. It may
    be a number or condition to match.

    num: specifies a number to be selected or condition to match.

    Examples
    ========

    >>> from sympy import Symbol, Function, Predicate, Lambda
    >>> from sympy_matrix_tools import ForAll, resolve_implications,\\
    ... print_proofstate

    >>> x = Symbol("x")
    >>> f = Function("f")
    >>> P = Predicate("P")
    >>> Q = Predicate("Q")
    >>> p1 = ForAll(Lambda(x, P(x)))
    >>> p2 = ForAll(Lambda(x, Implies(P(x), Q(f(x)))))
    >>> g3 = ForAll(Lambda(x, Q(f(x))))  # goal

    >>> # At first, make proofstate with specifying a goal.
    >>> z = make_proofstate(g3)
    >>> z
    Implies(Q.ForAll(Lambda(x, Q.Q(f(x)))), FrozenGoal(Q.ForAll(Lambda(x1, Q.Q(f(x1))))))
    >>> # FrozenGoal is semantically an identity (lambda x: x).
    >>> # When printing, it is marked by "*".
    >>> print_proofstate(z)  # Each prem is a subgoal.
    prem 0: Q.ForAll(Lambda(x, Q.Q(f(x))))
    gl*: Q.ForAll(Lambda(x1, Q.Q(f(x1))))
    >>> z = resolve_implications(z, p2)
    >>> print_proofstate(z)
    prem 0: Q.ForAll(Lambda(x, Q.P(x)))
    gl*: Q.ForAll(Lambda(x1, Q.Q(f(x1))))
    >>> z = resolve_implications(z, p1)
    >>> print_proofstate(z)
    gl*: Q.ForAll(Lambda(x, Q.Q(f(x))))
    >>> # To end the proof, melt the FrozenGoal.
    >>> z = melt_theorem(z)
    >>> print_proofstate(z)
    ForAll: x
    gl: Q.Q(f(x))
    >>> z
    Q.ForAll(Lambda(x, Q.Q(f(x))))

    In this framework, Wild symbols behave like meta variables in
    Isabelle. You need to specify boolean=True when creating Wild or
    Symbol as boolean.

    >>> U = Wild("U", boolean=True)
    >>> V = Wild("V", boolean=True)
    >>> W = Wild("W", boolean=True)
    >>> impE = Implies(And(Implies(U, V), U, Implies(V, W)), W)
    >>> impE
    Implies(U_ & (Implies(U_, V_)) & (Implies(V_, W_)), W_)

    """

    yield from _iter_resolve(proofstate, z, index, num, resolver, **kwargs)
    # A rule about any domain (exI, exE) for the kinds of variables in
    # the proofstate, e.g. ∃n. P(n) of the natural numbers.
    if z.has(PredApply):
        for v in quantifier_kinds(proofstate):
            for z1 in at_kind(z, v):
                yield from _iter_resolve(proofstate, z1, index, num,
                                         resolver, **kwargs)


def _iter_resolve (proofstate, z, index, num, resolver, **kwargs):
    gvs = ()
    proofstate, z = rename_bound_symbols_uniquely([proofstate, z],
                                                  free_dummy=False)
    z = make_outer_forall_wild(z)
    z = make_bound_symbols_wild(z)

    fw = set()
    for g in proofstate.atoms(FrozenGoal):
        fw = fw | g.atoms(Wild)
    fw = tuple(fw)
    
    bounded = bound_symbols_for_free(z)
    b1 = bound_symbols_for_free(proofstate)
    for k, v in b1.items():
        if k not in bounded:
            bounded[k] = set()
        bounded[k] = bounded[k] | v

    gvs, prems, il = get_syms_prems_concl(proofstate)

    icond, index = separate_cond_num(index)
    if index is not None and index < 0:
        index += len(prems)     # from the end, as in Python
    if index is not None and not 0 <= index < len(prems):
        # raise ValueError("No premise of the index.")
        return
    econd, num = separate_cond_num(num)
    if econd is not None and num is None:
        num = 0

    for i, x in enumerate(prems):
        if icond is None or formula_match(icond, x):
            if isinstance(index, int):
                if index != 0:
                    index -= 1
                    continue
        for r, d in resolver(x, z, bounded=bounded, fw=fw, gvs=gvs, **kwargs):
            u = _subst(d, prems, il)
            if u is None:
                continue
            nprems, nil = u
            nprems = nprems[0:i] + r + nprems[i+1:]
            if nprems:
                r = Implies(And(*nprems), nil)
            else:
                r = nil
            if gvs:
                r = ForAll(Lambda(gvs, r))
            r = and_implication_normal_form(r, free_dummy=False)
            if econd is None or formula_match(econd, r):
                if isinstance(num, int):
                    if num != 0:
                        num -= 1
                        continue
                yield r


def resolve_implications (proofstate, z, index=None, num=0,
                          resolver=_resolve_implications, **kwargs):
    for z1 in iter_resolve_implications(proofstate, z, index=index, num=num,
                                        resolver=resolver,
                                        **kwargs):
        return z1
    return None


def _same_head (u, major):
    # u has the logical form of major (e.g. both are Exists), not a
    # metavariable that may be unified with it.
    if isinstance(major, AppliedPredicate):
        return isinstance(u, AppliedPredicate) \
            and u.function == major.function
    return type(u) == type(major)


def _eresolve_implications (x, z, bounded=None, fw=(), gvs=(), elim_index=0,
                            elim=True, rigid=False):
    if bounded is None:
        bounded = {}
    lvs, xprems, xil = get_syms_prems_concl(x)
    z = lift_wild(z, gvs + lvs)
    zvs, zprems, zil = get_syms_prems_concl(z)
    assert not zvs
    elim_index = get_prems_index(zprems, elim_index)
    if elim_index is None:
        return

    for i, u in enumerate(xprems):
        if rigid and not _same_head(u, zprems[elim_index]):
            continue
        for d1 in _match_or_unify(u, zprems[elim_index],
                                  exclude=fw + gvs + lvs, prems=xprems):
            w = _subst(d1, xprems, zprems, xil, zil)
            if w is None:
                continue
            nxprems, nzprems, nxil, nzil = w
            for d2 in _match_or_unify(nxil, nzil, exclude=fw + gvs + lvs,
                                      prems=nxprems):
                w = _subst(d2, nxprems, nzprems)
                if w is None:
                    continue
                mxprems, mzprems = w
                mzprems.pop(elim_index)
                if elim:
                    mxprems = mxprems[0:i] + mxprems[i+1:]
                if mxprems:
                    mzprems = [Implies(And(*mxprems), y) for y in mzprems]
                if lvs:
                    mzprems = [ForAll(Lambda(lvs, y)) for y in mzprems]
                d = d2.copy()
                d.update(d1)
                done = True
                for k, v in d.items():
                    if k in bounded and bounded[k] & v.free_symbols:
                        done = False
                        break
                if done:
                    yield mzprems, d


def iter_eresolve_implications (proofstate, z, index=None, num=0,
                                elim_index=0, elim=True, rigid=False):
    for z1 in iter_resolve_implications(proofstate, z, index=index, num=num,
                                        resolver=_eresolve_implications,
                                        elim_index=elim_index,
                                        elim=elim, rigid=rigid):
        yield z1


def eresolve_implications (proofstate, z, index=None, num=0,
                           elim_index=0, elim=True, rigid=False):
    """Eliminate an assumption by the elimination rule z (erule of
    Isabelle).  With rigid=True, only an assumption of the same
    logical form as the major premise of z (e.g. an Exists) is
    eliminated, not one whose head is a metavariable."""
    return resolve_implications(proofstate, z, index=index, num=num,
                                resolver=_eresolve_implications,
                                elim_index=elim_index,
                                elim=elim, rigid=rigid)


def _forall_eresolve_implications (x, z, bounded=None, fw=(), gvs=(),
                                   forall_index=None, elim=True):
    if bounded is None:
        bounded = {}
    lvs, xprems, xil = get_syms_prems_concl(x)

    if forall_index is not None:
        m = forall_index
        if isinstance(m, tuple):
            if len(m) == 2 and m[0] in _formula_match_table:
                m = [m]
            else:
                m = list(m)
        elif not isinstance(m, list):
            m = [m]
        m = [ForAll] + m
        forall_index = get_prems_index(xprems, m)
        if forall_index is None:
            return

    for i, u in enumerate(xprems):
        if forall_index is not None and i != forall_index:
            continue
        if is_ForAll(u):
            z = u
            f = z.free_symbols
            z = make_outer_forall_wild(z)
            z = make_bound_symbols_wild(z)
            z = lift_wild(z, gvs + lvs, exclude=f)
            nxprems = xprems.copy()
            nx = xil
            if elim:
                nxprems = nxprems[0:i] + nxprems[i+1:]
            if nxprems:
                nx = Implies(And(*(nxprems + [z])), nx)
            else:
                nx = Implies(z, nx)
            if lvs:
                nx = ForAll(Lambda(lvs, nx))
            yield [nx], {}


def iter_forall_eresolve_implications (proofstate, index=None, num=0,
                                  forall_index=None, elim=True):
    for z1 in iter_resolve_implications(proofstate, sympify(True),
                                        index=index, num=num,
                                        resolver=_forall_eresolve_implications,
                                        forall_index=forall_index,
                                        elim=elim):
        yield z1


def forall_eresolve_implications (proofstate, index=None, num=0,
                                  forall_index=None, elim=True):
    return resolve_implications(proofstate, sympify(True),
                                index=index, num=num,
                                resolver=_forall_eresolve_implications,
                                forall_index=forall_index,
                                elim=elim)


def _dresolve_implications (x, z, bounded=None, fw=(), gvs=(), elim_index=0,
                            elim=True):
    if bounded is None:
        bounded = {}
    lvs, xprems, xil = get_syms_prems_concl(x)
    z = lift_wild(z, gvs + lvs)
    zvs, zprems, zil = get_syms_prems_concl(z)
    assert not zvs
    elim_index = get_prems_index(zprems, elim_index)
    if elim_index is None:
        return

    for i, u in enumerate(xprems):
        for d1 in _match_or_unify(u, zprems[elim_index],
                                  exclude=fw + gvs + lvs, prems=xprems):
            w = _subst(d1, xprems, zprems, xil, zil)
            if w is None:
                continue
            nxprems, nzprems, nxil, nzil = w
            nzprems.pop(elim_index)
            nx = nxil
            if elim:
                nxprems = nxprems[0:i] + nxprems[i+1:]
            if nxprems:
                nzprems = [Implies(And(*nxprems), y) for y in nzprems]
                nx = Implies(And(*(nxprems + [nzil])), nx)
            else:
                nx = Implies(nzil, nx)
            if lvs:
                nzprems = [ForAll(Lambda(lvs, y)) for y in nzprems]
                nx = ForAll(Lambda(lvs, nx))
            nzprems = nzprems + [nx]
            done = True
            for k, v in d1.items():
                if k in bounded and bounded[k] & v.free_symbols:
                    done = False
                    break
            if done:
                yield nzprems, d1


def iter_dresolve_implications (proofstate, z, index=None, num=0,
                           elim_index=0, elim=True):
    for z1 in iter_resolve_implications(proofstate, z, index=index, num=num,
                                        resolver=_dresolve_implications,
                                        elim_index=elim_index,
                                        elim=elim):
        yield z1


def dresolve_implications (proofstate, z, index=None, num=0,
                           elim_index=0, elim=True):
    return resolve_implications(proofstate, z, index=index, num=num,
                                resolver=_dresolve_implications,
                                elim_index=elim_index,
                                elim=elim)


def _sresolve_implications (x, z, bounded=None, fw=(), gvs=()):
    if bounded is None:
        bounded = {}
    lvs, xprems, xil = get_syms_prems_concl(x)
    z = lift_wild(z, gvs + lvs)
    zvs, zprems, zil = get_syms_prems_concl(z)
    assert not zvs

    nxprems = xprems
    nzprems = zprems
    nxil = xil
    nzil = zil
    nx = nxil
    if nxprems:
        nzprems = [Implies(And(*nxprems), y) for y in nzprems]
        nx = Implies(And(*(nxprems + [nzil])), nx)
    else:
        nx = Implies(nzil, nx)
    if lvs:
        nzprems = [ForAll(Lambda(lvs, y)) for y in nzprems]
        nx = ForAll(Lambda(lvs, nx))
    nzprems = nzprems + [nx]
    yield nzprems, {}


def iter_sresolve_implications (proofstate, z, index=None, num=0):
    """subgoal_tac"""
    for z1 in iter_resolve_implications(proofstate, z, index=index, num=num,
                                        resolver=_sresolve_implications):
        yield z1


def sresolve_implications (proofstate, z, index=None, num=0):
    """subgoal_tac"""
    return resolve_implications(proofstate, z, index=index, num=num,
                                resolver=_sresolve_implications)


def check_most_trivial (z):
    if z == True:
        return True
    if z == False:
        return False
    lvs, zprems, zil = get_syms_prems_concl(z)
    return any(y == zil for y in zprems)


def _remove_trivial_assumptions (x, bounded=None, fw=(), gvs=()):
    if bounded is None:
        bounded = {}
    lvs, xprems, xil = get_syms_prems_concl(x)

    for i, z in enumerate(xprems):
        f = z.free_symbols
        z = make_outer_forall_wild(z)
        z = make_bound_symbols_wild(z)
        z = lift_wild(z, gvs + lvs, exclude=f)
        for d in _match_or_unify(xil, z, exclude=fw + gvs + lvs,
                                 prems=xprems):
            done = True
            for k, v in d.items():
                if k in bounded and bounded[k] & v.free_symbols:
                    done = False
                    break
            if done:
                yield [], d
        zvs, zprems, zil = get_syms_prems_concl(z)
        assert not zvs
        if zprems:
            for d in _match_or_unify(xil, zil, exclude=fw + gvs + lvs,
                                     prems=xprems):
                done = True
                for k, v in d.items():
                    if k in bounded and bounded[k] & v.free_symbols:
                        done = False
                        break
                if not done:
                    continue
                w = _subst(d, zprems, xprems)
                if w is None:
                    continue
                nzprems, nxprems = w
                if nxprems:
                    nzprems = [Implies(And(*nxprems), y) for y in nzprems]
                # Without this, the bound variables lvs become free and
                # can be unified with outer metavariables (unsound).
                if lvs:
                    nzprems = [ForAll(Lambda(lvs, y)) for y in nzprems]
                yield nzprems, d


def iter_forward_rule (proofstate, rule):
    """Yield the proofstates where a premise h of a subgoal ∀xs. H → C
    instantiates the rule ∀ws. P1 ∧ ... → Q by matching one of its
    premises Pi, with all of ws, and the subgoal becomes ∀xs. H ∧ Q' →
    C, with the other premises Pj' as new subgoals ∀xs. H → Pj'
    (frule of Isabelle), for the first subgoal and a premise Pi that
    applies a predicate.  This uses a definition forward when the
    conclusion Q' does not show its variables, e.g. inside(A,
    sqrt(u)*x) gives Trace(u*x.T*A*x) <= 1 by ∀M y. inside(M, y) →
    Trace(y.T*M*y) <= 1."""
    ws, rprems, rconcl = get_syms_prems_concl(rule)
    if not rprems or not ws:
        return
    d0 = fresh_symbols(ws, lambda w, o: make_wild(w, "_fw_" + str(o.name)))
    W = set(d0.values())
    rprems = [p.xreplace(d0) for p in rprems]
    rconcl = rconcl.xreplace(d0)
    gvs, prems, il = get_syms_prems_concl(proofstate)
    seen = []
    # The first subgoal, and premises that apply the same predicate
    # (as definitions do), to keep the search small.
    heads = [(k, p) for k, p in enumerate(rprems)
             if isinstance(p, PredApply) and not isinstance(p.function, Wild)]
    if not heads:
        return
    for i, x in enumerate(prems[:1]):
        lvs, xprems, xil = get_syms_prems_concl(x)
        for h in xprems:
            if not isinstance(h, PredApply) or h.has(Wild):
                continue
            for k, rp in heads:
                if rp.function != h.function \
                   or len(rp.arguments) != len(h.arguments):
                    continue
                for d in itertools.islice(with_facts(fact_kinds(tuple(
                        xprems)), ho_unify(rp, h)), 1):
                    if not W <= set(d):
                        continue
                    try:
                        q = xreplace_avoiding(rconcl, d)
                        others = [xreplace_avoiding(p, d) for j, p in
                                  enumerate(rprems) if j != k]
                    except _SUBST_ERRORS:
                        continue
                    if q == True or q in xprems:
                        continue
                    main = Implies(And(*xprems, q), xil)
                    new = [main] + [Implies(And(*xprems), o) for o in others
                                    if o not in xprems]
                    if lvs:
                        new = [ForAll(Lambda(lvs, y)) for y in new]
                    nprems = prems[0:i] + new + prems[i + 1:]
                    r = Implies(And(*nprems), il)
                    if gvs:
                        r = ForAll(Lambda(gvs, r))
                    r = and_implication_normal_form(r, free_dummy=False)
                    if r not in seen:
                        seen.append(r)
                        yield r


def iter_ineq_contradictions (proofstate):
    """Yield the proofstates where a subgoal ∀xs. H → ⊥ with an
    inequality R among H becomes ∀xs. H → R' with the complementary
    inequality R' (a <= b for a > b): R and R' are False together, as
    SymPy computes, so they prove ⊥.  With ccontr, this is proof by
    contradiction about inequalities."""
    bot = _bot()
    gvs, prems, il = get_syms_prems_concl(proofstate)
    for i, x in enumerate(prems):
        lvs, xprems, xil = get_syms_prems_concl(x)
        if xil != bot:
            continue
        for p in xprems:
            if not _is_ineq(p):
                continue
            y = Implies(And(*xprems), p.negated)
            if lvs:
                y = ForAll(Lambda(lvs, y))
            nprems = prems[0:i] + [y] + prems[i + 1:]
            r = Implies(And(*nprems), il)
            if gvs:
                r = ForAll(Lambda(gvs, r))
            yield and_implication_normal_form(r, free_dummy=False)


def _expand_eq (e):
    from .matrix_tools import mat_expand
    if isinstance(e, MatrixExpr):
        return mat_expand(e)
    return e.expand()


def _is_zero (e):
    if isinstance(e, MatrixExpr):
        return e.is_ZeroMatrix or e == ZeroMatrix(*e.shape) \
            or (isinstance(e, MatrixBase) and e.is_zero_matrix)
    return e == 0


def _coefficients (e):
    # Numeric coefficients of the terms of e (for the multiple).
    terms = e.args if isinstance(e, (Add, MatAdd)) else (e,)
    cs = []
    for t in terms:
        if isinstance(t, MatrixExpr):
            c, _ = t.as_coeff_mmul()
        else:
            c, _ = t.as_coeff_Mul()
        cs.append(c)
    return cs


_linear_cache = {}


def linear_multiple (goal, premise):
    """The nonzero number c such that A - B = c*(L - R), by SymPy's
    expansion (mat_expand for matrices), for the equations goal A = B
    and premise L = R, or None.  Then the premise proves the goal
    (moving terms across =, transposition).  Only a number is a
    multiple: a*(b - c) = 0 does not give a*b = a*c, as a may be 0.

    >>> from sympy import symbols, Eq
    >>> x, y = symbols("x y")
    >>> linear_multiple(Eq(x, y), Eq(x - y, 0))
    1
    >>> linear_multiple(Eq(2*y, 2*x), Eq(x - y, 0))
    -2
    """
    if not (isinstance(goal, Equality) and isinstance(premise, Equality)):
        return None
    key = (goal, premise)
    if key in _linear_cache:
        return _linear_cache[key]
    _linear_cache[key] = None
    if len(_linear_cache) > 10000:
        _linear_cache.clear()
    if goal.has(Wild) or premise.has(Wild):
        return None
    a, b = goal.args
    l, r = premise.args
    mats = [isinstance(u, MatrixExpr) for u in (a, b, l, r)]
    if any(mats) != all(mats):
        return None
    try:
        if all(mats):
            if not (a.shape == b.shape == l.shape == r.shape):
                return None
            d1 = _expand_eq(MatAdd(a, -b).doit())
            d2 = _expand_eq(MatAdd(l, -r).doit())
        else:
            d1 = _expand_eq(a - b)
            d2 = _expand_eq(l - r)
        if _is_zero(d2) or _is_zero(d1):
            return None
        cands = []
        if not all(mats):
            q = cancel(d1 / d2)
            if q.is_number:
                cands.append(q)
        else:
            c1, c2 = _coefficients(d1), _coefficients(d2)
            cands += [u / v for u in c1[:1] for v in c2 if v != 0]
        cands += [S.One, S.NegativeOne]
        for c in cands:
            if not (c.is_number and c.is_nonzero and c.is_finite):
                continue
            if all(mats):
                z = _expand_eq(MatAdd(d1, -c*d2).doit())
            else:
                z = _expand_eq(d1 - c*d2)
            if _is_zero(z):
                _linear_cache[key] = c
                return c
    except _SUBST_ERRORS + (NotImplementedError, AttributeError):
        return None
    return None


def iter_linear_equations (proofstate):
    """Yield (proofstate, (goal, premise, c)) where a subgoal ∀xs. H →
    A = B with an equation L = R among H is removed because A - B =
    c*(L - R) for a nonzero number c, as SymPy's expansion computes
    (see linear_multiple): moving terms across = and multiplying by a
    number, e.g. X.T*(y - X*bh) = 0 proves X.T*X*bh = X.T*y.  The
    trusted base includes SymPy, as with cas_goal."""
    gvs, prems, il = get_syms_prems_concl(proofstate)
    for i, x in enumerate(prems):
        lvs, xprems, xil = get_syms_prems_concl(x)
        if not isinstance(xil, Equality) or xil in xprems:
            continue            # (an assumption proves it as it is)
        for p in xprems:
            c = linear_multiple(xil, p)
            if c is None:
                continue
            nprems = prems[0:i] + prems[i + 1:]
            r = Implies(And(*nprems), il) if nprems else il
            if gvs:
                r = ForAll(Lambda(gvs, r))
            yield and_implication_normal_form(r, free_dummy=False), \
                (xil, p, c)
            break


def iter_remove_trivial_assumptions (proofstate, index=None, num=None):

    gvs, prems, il = get_syms_prems_concl(proofstate)

    fw = set()
    for g in proofstate.atoms(FrozenGoal):
        fw = fw | g.atoms(Wild)
    fw = tuple(fw)

    bounded = bound_symbols_for_free(proofstate)
    if not prems:
        yield il
        return
    icond, index = separate_cond_num(index)
    if index is not None and index < 0:
        index += len(prems)     # from the end, as in Python
    if index is not None and not 0 <= index < len(prems):
        # raise ValueError("No premise of the index.")
        return
    econd, num = separate_cond_num(num)
    for i, x in enumerate(prems):
        if icond is None or formula_match(icond, x):
            if isinstance(index, int):
                if index != 0:
                    index -= 1
                    continue
        for r, d in _remove_trivial_assumptions(x, bounded=bounded,
                                                fw=fw, gvs=gvs):
            w = _subst(d, prems, il)
            if w is None:
                continue
            nprems, nil = w
            nprems = nprems[0:i] + r + nprems[i+1:]
            nprems = [y for y in nprems if not check_most_trivial(y)]
            if nprems:
                r = Implies(And(*nprems), nil)
            else:
                r = nil
            if gvs:
                r = ForAll(Lambda(gvs, r))
            r = and_implication_normal_form(r, free_dummy=False)
            if econd is None or formula_match(econd, r):
                if isinstance(num, int):
                    if num != 0:
                        num -= 1
                        continue
                yield r


def remove_trivial_assumptions (proofstate, index=None, num=None):
    l = []
    for r in iter_remove_trivial_assumptions(proofstate,
                                             index=index, num=num):
        l.append(r)

    if not l:
        return None

    def prems_num (x):
        _, prems, _ = get_syms_prems_concl(x)
        if prems is None:
            return 0
        return len(prems)

    return sorted(l, key=prems_num)[0]

    

def try_remove_trivial_assumptions (proofstate, index=None, num=None):
    z = proofstate
    while True:
        z = remove_trivial_assumptions(proofstate, index, num)
        if z is None or z == proofstate:
            return proofstate
        proofstate = z


def _split_concl (x):
    vs, prems, il = get_syms_prems_concl(x)
    if isinstance(il, And):
        cs = list(il.args)
    elif isinstance(il, Equivalent) and len(il.args) == 2:
        cs = [Implies(il.args[0], il.args[1]),
              Implies(il.args[1], il.args[0])]
    else:
        return None
    r = []
    for c in cs:
        y = Implies(And(*prems), c) if prems else c
        if vs:
            y = ForAll(Lambda(vs, y))
        r.append(y)
    return r


def split_goals (proofstate):
    """Split each subgoal whose conclusion is And or Equivalent into
    subgoals.  Return None if nothing is split."""
    gvs, prems, il = get_syms_prems_concl(proofstate)
    nprems = []
    done = False
    for x in prems:
        r = _split_concl(x)
        if r is None:
            nprems.append(x)
        else:
            nprems.extend(r)
            done = True
    if not done:
        return None
    r = Implies(And(*nprems), il)
    if gvs:
        r = ForAll(Lambda(gvs, r))
    return and_implication_normal_form(r, free_dummy=False)


def _subterms (z, bound=frozenset()):
    # Preorder.  Subterms with symbols bound inside z are skipped.
    if not (z.free_symbols & bound):
        yield z
    if z.is_Atom:
        return
    if hasattr(z, 'bound_symbols'):
        bound = bound | set(z.bound_symbols)
    for a in z.args:
        yield from _subterms(a, bound)


def _replace_occurrence (z, u, new, n):
    # Replace the n-th occurrence (from 0, in preorder) of u in z.
    count = [0]
    def rec (z):
        if z == u:
            count[0] += 1
            return new if count[0] - 1 == n else z
        if z.is_Atom or count[0] > n:
            return z
        args = [rec(a) for a in z.args]
        if all(a is b for a, b in zip(args, z.args)):
            return z
        return construct_term(z.func, *args)
    return rec(z)


def _unproved (conds, side):
    # The conditions that side does not prove.  A condition with
    # metavariables (shared with other subgoals) is kept.
    if side is None:
        return list(conds)
    return [c for c in conds if c.has(Wild) or not side(c)]


# Why the last rewrite with at= failed (fol adds it to the message of
# Theorem.verify).
_rewrite_failure = [None]


def _choose (occurrence, n):
    # The numbers (from 0) chosen by occurrence (a number, negative
    # from the end, or a list) among n, or None if one is out of range.
    ks = occurrence if isinstance(occurrence, (list, tuple)) \
        else [occurrence]
    r = []
    for k in ks:
        if not isinstance(k, int):
            raise ValueError("occurrence: %r" % (occurrence,))
        k2 = k + n if k < 0 else k
        if not 0 <= k2 < n:
            return None
        r.append(k2)
    return sorted(set(r))


def _positions (t, bound=frozenset(), path=()):
    # The subterms of t with their paths and the variables bound
    # around them, in preorder; also under binders.
    yield path, t, bound
    if t.is_Atom:
        return
    if isinstance(t, Lambda):
        yield from _positions(t.expr, bound | set(t.variables), path + (1,))
        return
    for i, a in enumerate(t.args):
        yield from _positions(a, bound, path + (i,))


def _rewrite_places (target, paths, rewrite):
    # Rewrite the subterms of target at paths (from the inside out:
    # an outer place sees its inner places rewritten) by rewrite(u,
    # bound), which returns (term, conditions) or a reason of failure.
    # Return (new target, conditions, failures, paths rewritten).
    paths = set(paths)
    conds, fails, done = [], [], []
    def rec (t, path, bound):
        node = t
        if not t.is_Atom:
            if isinstance(t, Lambda):
                e = rec(t.expr, path + (1,), bound | set(t.variables))
                if e is not t.expr:
                    node = Lambda(t.signature, e)
            else:
                args = [rec(a, path + (i,), bound)
                        for i, a in enumerate(t.args)]
                if any(a is not b for a, b in zip(args, t.args)):
                    if isinstance(t, (Add, Mul, Pow)) and any(
                            isinstance(a, (Add, Mul, Pow))
                            and a is not b for a, b in zip(args, t.args)):
                        # d*(m/L) is d*m/L, as SymPy writes it (since
                        # 0.78.0; else it is not equal to it).
                        node = t.func(*args)
                    else:
                        node = construct_term(t.func, *args)
        if path in paths:
            r = rewrite(node, bound)
            if isinstance(r, str):
                fails.append(r)
            else:
                node, cs = r
                conds.extend(cs)
                done.append(path)
        return node
    return rec(target, (), frozenset()), conds, fails, done


def _region_rewrite (target, at, x, occurrence, l, r, conds, ws, lift,
                     ok=lambda u: True, symbols=None, regions=None):
    # Rewrite target by l = r inside the regions that the pattern at
    # chooses (see _at_regions; the whole target if at is None):
    # (new target, conditions) or None, with the reason in
    # _rewrite_failure.  occurrence is "one" (or None): the first
    # instance of l in the regions, at all its occurrences there, or
    # at those of the numbers given (Coq's rewrite at n); "any": every
    # subterm that is an instance, each by its own instance of the
    # equation, from the inside out; "all": the same, but every place
    # and every region must be rewritten.
    where = "at=%r" % (at,) if at is not None else "the rewrite"
    if regions is not None:
        pass
    elif at is None:
        regions = [()]
    else:
        regions = _at_regions(at, x, target, symbols)
        if not regions:
            _rewrite_failure[0] = "%s matches no place." % where
            return None
    def inside (p):
        return any(p[:len(q)] == q for q in regions)
    poss = [(p, u, b) for p, u, b in _positions(target)
            if inside(p) and ok(u)]

    def inst (u, bound):
        # The instance of the equation for u: (term, conditions), or
        # the reason why there is none.
        if u.free_symbols & bound:
            return "%s contains %s, bound inside (eliminate the ∀ " \
                "first)" % (_term_str(u), ", ".join(
                    sorted(str(v) for v in u.free_symbols & bound)))
        try:
            for d in with_facts(fact_kinds(tuple(
                    get_syms_prems_concl(x)[1])), ho_unify(l, u)):
                if not set(d.keys()) <= ws:
                    continue
                try:
                    t = lift(xreplace_avoiding(r, d))
                    cs = [lift(xreplace_avoiding(c, d)) for c in conds]
                except _SUBST_ERRORS:
                    continue
                if t != u:
                    return t, cs
        except Exception:
            pass
        return "the equation does not match %s" % _term_str(u)

    def fail (why):
        _rewrite_failure[0] = "%s: %s." % (where, why)
        return None

    if occurrence is None or occurrence == "one" \
       or not isinstance(occurrence, str):
        first = None
        bound_why = []
        for p, u, b in poss:
            if u.free_symbols & b:
                if not isinstance(inst(u, frozenset()), str):
                    bound_why.append(inst(u, b))
                continue
            i = inst(u, b)
            if not isinstance(i, str):
                first = (u, i)
                break
        if first is None and not bound_why:
            # As consecutive factors of a MatMul in a region (X.T*(y -
            # X*bh) in b.T*X.T*(y - X*bh)), the first one found.
            at_bound = {p: b for p, u, b in _positions(target)}
            for q in regions:
                R, bq = _at_path(target, q), at_bound.get(q, frozenset())
                for u in _subproducts(R):
                    if u.free_symbols & bq:
                        continue
                    i = inst(u, bq)
                    if isinstance(i, str):
                        continue
                    newR = _replace_subproduct(R, u, i[0])
                    if newR == R:
                        continue
                    new = _rewrite_places(target, [q],
                                          lambda v, b: (newR, []))[0]
                    return new, i[1]
        if first is None:
            return fail(bound_why[0] if bound_why
                        else "the equation matches nothing")
        u, (t, cs) = first
        occ = [p for p, v, b in poss if v == u and not (v.free_symbols & b)]
        if occurrence is None or occurrence == "one":
            chosen = occ
        else:
            ks = _choose(occurrence, len(occ))
            if ks is None:
                return fail("no occurrence %r of %s (there are %d)"
                            % (occurrence, _term_str(u), len(occ)))
            chosen = [occ[k] for k in ks]
        new = _rewrite_places(target, chosen, lambda v, b: (t, []))[0]
        return new, cs
    if occurrence not in ("any", "all"):
        raise ValueError("occurrence: %r" % (occurrence,))
    sites = [p for p, u, b in poss
             if (u.free_symbols & b) or not isinstance(inst(u, b), str)]
    if not sites:
        return fail("the equation matches nothing")
    new, cs, fails, done = _rewrite_places(target, sites, inst)
    if occurrence == "all":
        if fails:
            return fail("; ".join(fails))
        empty = [q for q in regions
                 if not any(p[:len(q)] == q for p in done)]
        if empty:
            return fail("nothing to rewrite in %s" % ", ".join(
                _term_str(_at_path(target, q)) for q in empty))
    if not done or new == target:
        return fail("; ".join(fails) if fails else "nothing changes")
    return new, cs


def _at_path (t, path):
    for i in path:
        t = t.expr if isinstance(t, Lambda) else t.args[i]
    return t


def _replace_occurrences (z, u, new, occurrence):
    # Replace the occurrences of u in z chosen by occurrence (a
    # number, a list, or "one" or None for all of them).
    if occurrence is None or occurrence == "one":
        return z.xreplace({u: new})
    n = len([v for v in _subterms(z) if v == u])
    ks = _choose(occurrence, n)
    if ks is None:
        return z
    for k in sorted(ks, reverse=True):
        z = _replace_occurrence(z, u, new, k)
    return z


def _at_regions (at, x, target, symbols=None):
    # The paths of the subterms of target (in the subgoal x) chosen by
    # at, as the subgoals by an index (see get_prems_index): a pattern
    # of the terms in the notation of parse_formula with _ for any
    # term (e.g. "F(_ + 3)"), a term with Wild's, a condition of
    # formula_match, with a number in a list or a tuple for the n-th
    # of them in preorder (e.g. ["F(_)", 1]), a function from the
    # subterm to bool, or ("in", outer, inner) for the regions of inner
    # inside those of outer (each of them given in these ways).
    if isinstance(at, tuple) and len(at) == 3 and at[0] == "in":
        # ("in", outer, inner): inside each region of outer, the
        # regions of inner (counted there), as [X in P _] of SSReflect.
        l = []
        for p in _at_regions(at[1], x, target, symbols):
            u = target
            for i in p:
                u = u.args[i]
            for q in _at_regions(at[2], x, u, symbols):
                if p + q not in l:
                    l.append(p + q)
        return l
    poss = [(p, u) for p, u, b in _positions(target)]
    if callable(at) and not isinstance(at, Basic):
        return [p for p, u in poss if at(u)]
    m, i = separate_cond_num(pattern_cond(at, symbols, context=x))
    if m is None:
        raise ValueError("at=%r: a number needs a pattern." % (at,))
    l = [p for p, u in poss if formula_match(m, u)]
    if i is None:
        return l
    return [l[i]] if -len(l) <= i < len(l) else []


_TURNSTILE = re.compile(r'⊢|\|-')


def at_by_shape (at):
    """Whether at= chooses by the shape of the subgoal (its outer
    pattern has ⊢), and so its regions are the written sides: "⊢ C"
    the conclusion, "X ⊢" the premises that match X, "X ⊢ C" both;
    asm= may not be given then."""
    if isinstance(at, tuple) and len(at) == 3 and at[0] == "in":
        return at_by_shape(at[1])
    if isinstance(at, str):
        return bool(_TURNSTILE.search(at))
    if isinstance(at, list):
        return any(isinstance(a, str) and _TURNSTILE.search(a)
                   for a in at)
    return False


def _shape_regions (at, x, t, top, symbols=None):
    # The regions (paths in t = Tuple(*premises, conclusion), top) of a
    # pattern with ⊢: its written sides, "⊢ C" the conclusion, "X ⊢"
    # the premises that match X, "X ⊢ C" both (see
    # logic_parser.sequent_regions), if the subgoal x matches it.
    from .logic_parser import sequent_regions
    if not top:
        raise ValueError("at=%r: ⊢ is the arrow of the subgoal; only "
                         "the outer pattern of at= may have it." % (at,))
    if isinstance(at, str):
        text, i = at, None
    else:
        texts = [a for a in at if isinstance(a, str)
                 and _TURNSTILE.search(a)]
        nums = [a for a in at if isinstance(a, int)]
        rest = [a for a in at if a not in texts and a not in nums]
        if len(texts) != 1 or len(nums) > 1 or rest:
            raise ValueError("at=%r: a pattern with ⊢ takes a number "
                             "only (use (\"in\", ...) for more)." % (at,))
        text, i = texts[0], (nums[0] if nums else None)
    ks = sequent_regions(text, x, symbols) or []
    l = [(k,) for k in ks]
    if i is None:
        return l
    return [l[i]] if -len(l) <= i < len(l) else []


def _regions_in (at, x, t, top, symbols=None):
    # The regions of at in t (paths): t is Tuple(*premises,
    # conclusion) of the subgoal x if top, or a part of it.  A pattern
    # with ⊢ chooses the subgoal by its shape (_shape_regions);
    # others are as _at_regions; ("in", outer, inner) nests them.
    if isinstance(at, tuple) and len(at) == 3 and at[0] == "in":
        l = []
        for p in _regions_in(at[1], x, t, top, symbols):
            sub = _at_path(t, p)
            for q in _regions_in(at[2], x, sub, top and p == (), symbols):
                if p + q not in l:
                    l.append(p + q)
        return l
    if at_by_shape(at):
        return _shape_regions(at, x, t, top, symbols)
    return _at_regions(at, x, t, symbols)


def _whole_regions (at, x, xprems, xil, symbols=None, skip=None):
    # (Tuple(*xprems, xil), the regions of at in it) for an at= by
    # shape without asm=; the premise of the number skip (the
    # equation of rewrite_goal_by_assumption) is left out.
    t = Tuple(*xprems, xil)
    regions = _regions_in(at, x, t, True, symbols)
    if skip is not None:
        l = []
        for p in regions:
            if p == ():
                l.extend((k,) for k in range(len(t.args)) if k != skip)
            elif p[0] != skip:
                l.append(p)
        regions = l
    return t, regions


def at_subgoal (proofstate, at, symbols=None):
    """The number of the first subgoal of proofstate where at= (by
    shape, see at_by_shape) chooses a region, or None: the subgoal of
    a rewrite with at= by shape and no index."""
    prems = get_syms_prems_concl(proofstate)[1]
    for i, x in enumerate(prems):
        lvs, xprems, xil = get_syms_prems_concl(x)
        if _whole_regions(at, x, xprems, xil, symbols)[1]:
            return i
    return None


def _rewritten_whole (lvs, xprems, xil, new, conds, side):
    # The subgoals that replace ∀lvs. xprems → xil when Tuple(*xprems,
    # xil) becomes new (premises and conclusion rewritten), and the
    # conditions under the original premises.
    nps, nil = list(new.args[:-1]), new.args[-1]
    main = Implies(And(*nps), nil) if nps else nil
    cs = [Implies(And(*xprems), c) for c in conds] if xprems \
        else list(conds)
    cs = _unproved([ForAll(Lambda(lvs, c)) if lvs else c for c in cs],
                   side)
    return [ForAll(Lambda(lvs, main)) if lvs else main] + cs


def _premise_index (asm, xprems, symbols=None):
    # The number of the premise chosen by asm among xprems: a formula
    # (up to the names of bound variables), or as the subgoals by an
    # index (see get_prems_index): a number (negative from the end), a
    # pattern (see logic_parser.match_pattern), a condition, ...
    if asm is None:
        return None
    if at_by_shape(asm if not isinstance(asm, tuple) else list(asm)):
        raise ValueError("asm=%r: ⊢ is the arrow of the subgoal, not "
                         "for a premise." % (asm,))
    if not isinstance(asm, Basic) or asm.has(Wild):
        return get_prems_index(xprems, pattern_cond(asm, symbols))
    f = and_implication_normal_form(asm, free_dummy=False)
    for j, p in enumerate(xprems):
        if p == f or any(d == {} for d in ho_unify(p, f)):
            return j
    return None


def _rewritten_subgoal (lvs, xprems, xil, asm, new, conds, side):
    # The subgoals that replace ∀lvs. xprems → xil when the premise asm
    # (or the conclusion if asm is None) becomes new: the rewritten
    # one, and the conditions under the original premises.
    if asm is None:
        main = Implies(And(*xprems), new) if xprems else new
    else:
        ps = list(xprems[:asm]) + [new] + list(xprems[asm + 1:])
        main = Implies(And(*ps), xil)
    cs = [Implies(And(*xprems), c) for c in conds] if xprems \
        else list(conds)
    cs = _unproved([ForAll(Lambda(lvs, c)) if lvs else c for c in cs],
                   side)
    return [ForAll(Lambda(lvs, main)) if lvs else main] + cs


def _matmul_splits (v):
    # The ways to write the MatMul v as c * A1 * ... * An with c a
    # scalar and Ai matrices: (c, [A1, ..., An], i), as SymPy stores
    # it (i is None), and with -1 taken out of the sum factor Ai
    # (SymPy makes -(A - B)*C into (-A + B)*C).
    scal = [a for a in v.args if not a.is_Matrix]
    mats = [a for a in v.args if a.is_Matrix]
    c = Mul(*scal)
    yield c, mats, None
    for i, f in enumerate(mats):
        if isinstance(f, MatAdd):
            nf = MatAdd(*[-a for a in f.args], evaluate=True)
            yield -c, mats[:i] + [nf] + mats[i + 1:], i


def _product (c, fs):
    return functools.reduce(operator.mul, fs, c) if c != 1 \
        else functools.reduce(operator.mul, fs)


def _subproducts (target):
    # The products of consecutive matrix factors of the MatMul's in
    # target that are not subterms themselves (e.g. x.T*M*y in
    # 2*x.T*M*y, or (x.T - y.T)*M in -(x.T - y.T)*M*(x - y)), in
    # preorder.
    seen = set(_subterms(target))
    for v in list(_subterms(target)):
        if not isinstance(v, MatMul):
            continue
        for c, mats, _ in _matmul_splits(v):
            n = len(mats)
            for k in range(n, 0, -1):
                for i in range(n - k + 1):
                    u = _product(1, mats[i:i + k])
                    if u not in seen:
                        seen.add(u)
                        yield u


def _replace_subproduct (z, u, new):
    # Replace the occurrences of u in z, also as consecutive factors
    # of a MatMul (see _subproducts).
    us = list(u.args) if isinstance(u, MatMul) else [u]
    if any(not a.is_Matrix for a in us):
        return z
    k = len(us)
    def rec (z):
        if z == u:
            return new
        if z.is_Atom:
            return z
        if isinstance(z, MatMul):
            c0, mats0, _ = next(_matmul_splits(z))
            for c, mats, neg in _matmul_splits(z):
                for i in range(len(mats) - k + 1):
                    if mats[i:i + k] == us:
                        if neg is not None and not i <= neg < i + k:
                            c, mats = c0, mats0     # As it was there.
                        return _product(c, [rec(a) for a in mats[:i]]
                                        + [new]
                                        + [rec(a) for a in mats[i + k:]])
        args = [rec(a) for a in z.args]
        if all(a is b for a, b in zip(args, z.args)):
            return z
        return construct_term(z.func, *args)
    return rec(z)


def iter_rewrite_goal (proofstate, eq, index=0, reverse=False,
                       occurrence=None, side=None, at=None, asm=None,
                       symbols=None):
    """Yield the proofstates where the conclusion of the subgoal of
    the index is rewritten by the equation eq.

    eq is a theorem ForAll ws. (C1 & ... -> Eq(l, r)) whose bound
    variables ws are pattern variables.  The first subterm (in
    preorder) of the conclusion that is an instance of l is replaced
    by the instance of r; all of its occurrences are replaced, or only
    the occurrence of the number occurrence (from 0, in preorder).
    The conditions C1, ... become new subgoals, except those for
    which side (a function from a formula to bool, if given) says
    that they are proved.  With reverse=True, r is rewritten to l.

    at restricts the rewrite to regions: the subterms chosen as the
    subgoals by an index (see get_prems_index), e.g. a term pattern in
    the notation of parse_formula with _ for any term ("F(_)"), with a
    number for the n-th of them in preorder (["F(_)", 1]), a term with
    Wild's, or a function from the subterm to bool; the rewrite is
    inside them (they included).  occurrence
    is "one" (the default, also None): the first instance of l, at
    all its occurrences (in the regions), or a number or a list: those
    occurrences of the first instance (rewrite at n of Coq); "any":
    every subterm that is an instance, each by its own instance of
    eq, from the inside out; "all": the same, but every such subterm
    and every region must be rewritten.  A subterm with a variable
    bound inside the formula is not rewritten (eliminate the ∀ first).
    asm rewrites a premise of the subgoal instead of its conclusion
    (rw ... at h of Lean): the premise itself, or chosen as the
    subgoals by an index (its number, a pattern such as "G(_)", ...).
    symbols are names for the patterns (a dict), in addition to those
    of the subgoal.

    The step is an instance of the substitution of equals
    s = t & P(t) -> P(s), with P made by abstracting the occurrences
    of the subterm, and of eq itself.
    """
    proofstate, eq = rename_bound_symbols_uniquely([proofstate, eq],
                                                   free_dummy=False)
    eq = and_implication_normal_form(eq, free_dummy=False)
    ws, _, _ = get_syms_prems_concl(eq)
    eq = make_outer_forall_wild(eq)
    ws = set(eq.atoms(Wild)) - set(proofstate.atoms(Wild))
    _, conds, e = get_syms_prems_concl(eq)
    if not isinstance(e, Equality):
        raise ValueError("Not an equation: %s" % e)
    l, r = (e.rhs, e.lhs) if reverse else (e.lhs, e.rhs)
    fw = set(proofstate.atoms(Wild))

    gvs, prems, il = get_syms_prems_concl(proofstate)
    if index < 0:
        index += len(prems)     # from the end, as in Python
    if not 0 <= index < len(prems):
        return
    x = prems[index]
    lvs, xprems, xil = get_syms_prems_concl(x)
    j = _premise_index(asm, xprems, symbols)
    if asm is not None and j is None:
        return
    target = xil if j is None else xprems[j]
    if at is not None or occurrence in ("any", "all"):
        whole = asm is None and at_by_shape(at)
        regions = None
        if whole:
            target, regions = _whole_regions(at, x, xprems, xil, symbols)
            if not regions:
                _rewrite_failure[0] = "at=%r matches no place." % (at,)
                return
        r_ = _region_rewrite(
            target, at, x, occurrence, l, r, conds, ws,
            lambda e: lift_wild(e, gvs + lvs, exclude=fw),
            lambda u: not (u.is_Boolean and not isinstance(u, Equality)
                           and not isinstance(l, Boolean))
            and not isinstance(u, Tuple), symbols, regions)
        if r_ is None:
            return
        if whole:
            new = _rewritten_whole(lvs, xprems, xil, r_[0], r_[1], side)
        else:
            new = _rewritten_subgoal(lvs, xprems, xil, j, r_[0], r_[1],
                                     side)
        nprems = prems[0:index] + new + prems[index + 1:]
        rs = Implies(And(*nprems), il) if nprems else il
        if gvs:
            rs = ForAll(Lambda(gvs, rs))
        yield and_implication_normal_form(rs, free_dummy=False)
        return
    kinds = fact_kinds(tuple(xprems))
    seen = []
    for u in _subterms(target):
        if u.is_Boolean and not isinstance(u, Equality):
            if not isinstance(l, Boolean):
                continue
        for d in with_facts(kinds, ho_unify(l, u)):
            if not set(d.keys()) <= ws:
                continue
            t = lift_wild(xreplace_avoiding(r, d), gvs + lvs, exclude=fw)
            cs = [lift_wild(xreplace_avoiding(c, d), gvs + lvs, exclude=fw)
                  for c in conds]
            z = make_dummy(u, "u")
            body = _replace_occurrences(target, u, z, occurrence)
            if body == target:
                continue
            if body.xreplace({z: u}) != target:
                continue
            new = _rewritten_subgoal(lvs, xprems, xil, j,
                                     body.xreplace({z: t}), cs, side)
            nprems = prems[0:index] + new + prems[index + 1:]
            rs = Implies(And(*nprems), il) if nprems else il
            if gvs:
                rs = ForAll(Lambda(gvs, rs))
            rs = and_implication_normal_form(rs, free_dummy=False)
            if rs not in seen:
                seen.append(rs)
                yield rs
    if seen or occurrence not in (None, "one") or isinstance(l, Wild):
        return
    # Nothing matched: try the products of consecutive factors inside
    # a MatMul, which SymPy flattens (x.T*M*y in 2*x.T*M*y).
    for u in _subproducts(target):
        for d in with_facts(kinds, ho_unify(l, u)):
            if not set(d.keys()) <= ws:
                continue
            try:
                t = lift_wild(xreplace_avoiding(r, d), gvs + lvs, exclude=fw)
                cs = [lift_wild(xreplace_avoiding(c, d), gvs + lvs, exclude=fw)
                      for c in conds]
                body = _replace_subproduct(target, u, t)
            except _SUBST_ERRORS:
                continue
            if body == target:
                continue
            new = _rewritten_subgoal(lvs, xprems, xil, j, body, cs, side)
            nprems = prems[0:index] + new + prems[index + 1:]
            rs = Implies(And(*nprems), il) if nprems else il
            if gvs:
                rs = ForAll(Lambda(gvs, rs))
            rs = and_implication_normal_form(rs, free_dummy=False)
            if rs not in seen:
                seen.append(rs)
                yield rs


def rewrite_goal (proofstate, eq, index=0, reverse=False, num=0,
                  occurrence=None, side=None, at=None, asm=None,
                  symbols=None):
    """Rewrite the conclusion of a subgoal by an equation; see
    iter_rewrite_goal.  num selects the result.  Return None if eq
    does not match.

    >>> from sympy import Symbol, Lambda, Eq, Function
    >>> from sympy_matrix_tools import PredApply
    >>> x, y = Symbol("x"), Symbol("y")
    >>> f = Function("f")
    >>> P = Symbol("P")
    >>> double = ForAll(Lambda(x, Eq(f(x), 2 * x)))
    >>> z = make_proofstate(ForAll(Lambda(y, PredApply(P, f(y) + 1))))
    >>> print_proofstate(rewrite_goal(z, double), pretty=True)
    prem 0: ∀y. P(2*y + 1)
    gl*: ∀y1. P(f(y1) + 1)
    >>> z = make_proofstate(ForAll(Lambda(y, Implies(PredApply(P, 2 * y),
    ...                                              PredApply(P, f(y))))))
    >>> print_proofstate(rewrite_goal(z, double), pretty=True)
    gl*: ∀y. P(2*y) → P(f(y))
    """
    for i, z in enumerate(iter_rewrite_goal(proofstate, eq, index=index,
                                            reverse=reverse,
                                            occurrence=occurrence,
                                            side=side, at=at, asm=asm,
                                            symbols=symbols)):
        if i == num:
            return z
    return None


def _equation_premise (p):
    # p as (ws, conditions, equation) if p is an equation, possibly
    # with ForAll ws and conditions (ForAll ws. C1 & ... -> l = r);
    # otherwise None.
    if isinstance(p, Equality):
        return (), [], p
    ws, conds, e = get_syms_prems_concl(p)
    if (ws or conds) and isinstance(e, Equality):
        return ws, conds, e
    return None


def _is_formula (z):
    # A Symbol is a Boolean in SymPy, but it is a term unless it is
    # boolean.
    if isinstance(z, Symbol):
        return bool(is_symbol_boolean(z))
    return isinstance(z, Boolean)


def rewrite_goal_by_assumption (proofstate, index=0, num=0, reverse=False,
                                occurrence=None, side=None, at=None,
                                asm=None, symbols=None):
    """Rewrite the conclusion of the subgoal of the index by its own
    premise l = r, the num-th equation among its premises (from 0),
    e.g. an induction hypothesis.  num may also be the premise itself
    (a formula, compared up to the names of its bound variables), as
    the order of the premises is that of the normal form.  All occurrences of l are replaced by
    r (r by l if reverse), or only the occurrence of the number
    occurrence.  Return None if nothing changes.

    The premise may also be a quantified or conditional equation
    ForAll ws. C1 & ... -> l = r (e.g. an axiom assumed as a premise);
    then it is used as rewrite_goal uses a theorem: ws are pattern
    variables, the first subterm (in preorder) that is an instance of
    l is rewritten, and the instances of C1, ... become new subgoals
    under the same premises (except those that side proves; see
    iter_rewrite_goal).  at and asm are as in iter_rewrite_goal; the
    premise asm is rewritten by another premise.

    >>> from sympy import Symbol, Function, Lambda, Eq, Implies
    >>> from sympy_matrix_tools import PredApply
    >>> x = Symbol("x")
    >>> f = Function("f")
    >>> P = Symbol("P")
    >>> z = make_proofstate(ForAll(Lambda(x, Implies(Eq(f(x), x**2),
    ...                                              PredApply(P, f(x) + 1)))))
    >>> print_proofstate(rewrite_goal_by_assumption(z), pretty=True)
    prem 0: ∀x. f(x) = x**2 ⊢ P(x**2 + 1)
    gl*: ∀x1. f(x1) = x1**2 → P(f(x1) + 1)
    >>> y, a = Symbol("y"), Symbol("a")
    >>> z = make_proofstate(ForAll(Lambda(a, Implies(
    ...     ForAll(Lambda(y, Eq(f(y), 2 * y))), PredApply(P, f(a + 1))))))
    >>> print_proofstate(rewrite_goal_by_assumption(z), pretty=True)
    prem 0: ∀a. (∀y. f(y) = 2*y) ⊢ P(2*a + 2)
    gl*: ∀a1. (∀y1. f(y1) = 2*y1) → P(f(a1 + 1))
    """
    gvs, prems, il = get_syms_prems_concl(proofstate)
    if index < 0:
        index += len(prems)     # from the end, as in Python
    if not 0 <= index < len(prems):
        return None
    x = prems[index]
    lvs, xprems, xil = get_syms_prems_concl(x)
    j = _premise_index(asm, xprems, symbols)
    if asm is not None and j is None:
        return None
    target = xil if j is None else xprems[j]
    # The equation is another premise than the target.
    others = [p for k, p in enumerate(xprems) if k != j]
    if isinstance(num, Boolean):
        f = and_implication_normal_form(num, free_dummy=False)
        eqs = [(p, _equation_premise(p)) for p in others
               if p == f or any(d == {} for d in ho_unify(p, f))]
        eqs = [q for q in eqs if q[1] is not None]
        if not eqs:
            return None
        ep, (ws, conds, e) = eqs[0]
    else:
        eqs = [(p, q) for p, q in ((p, _equation_premise(p))
                                   for p in others) if q is not None]
        if num >= len(eqs):
            return None
        ep, (ws, conds, e) = eqs[num]
    l, r = (e.rhs, e.lhs) if reverse else (e.lhs, e.rhs)
    whole = asm is None and at is not None and at_by_shape(at)
    regions = None
    if whole:
        # The premises and the conclusion, but not the equation used.
        target, regions = _whole_regions(at, x, xprems, xil, symbols,
                                         skip=list(xprems).index(ep))
        if not regions:
            _rewrite_failure[0] = "at=%r matches no place." % (at,)
            return None

    def rebuild (new):
        if whole:
            new = _rewritten_whole(lvs, xprems, xil, new[0], new[1:], side)
            nprems = prems[0:index] + new + prems[index + 1:]
            rs = Implies(And(*nprems), il) if nprems else il
            if gvs:
                rs = ForAll(Lambda(gvs, rs))
            return and_implication_normal_form(rs, free_dummy=False)
        new = _rewritten_subgoal(lvs, xprems, xil, j, new[0], new[1:], side)
        nprems = prems[0:index] + new + prems[index + 1:]
        rs = Implies(And(*nprems), il) if nprems else il
        if gvs:
            rs = ForAll(Lambda(gvs, rs))
        return and_implication_normal_form(rs, free_dummy=False)

    fw = set(proofstate.atoms(Wild))
    if not ws:
        if at is not None or occurrence in ("any", "all"):
            r_ = _region_rewrite(target, at, x, occurrence, l, r, conds,
                                 set(), lambda e: e, symbols=symbols,
                                 ok=lambda u: not isinstance(u, Tuple),
                                 regions=regions)
            return None if r_ is None else rebuild([r_[0]] + r_[1])
        nil = _replace_occurrences(target, l, r, occurrence)
        if nil == target and occurrence in (None, "one"):
            # As consecutive factors of a MatMul (x.T*M*y in 2*x.T*M*y).
            nil = _replace_subproduct(target, l, r)
        if nil == target:
            return None
        return rebuild([nil] + list(conds))

    # ws become pattern variables, with names new in the proofstate.
    names = set(str(w.name) for w in fw)
    wn = {}
    for w in ws:
        n, k = str(w.name), 0
        while "%s_%d" % (n, k) in names:
            k += 1
        names.add("%s_%d" % (n, k))
        wn[w] = "%s_%d" % (n, k)
    d0 = fresh_symbols(ws, lambda w, o: make_wild(w, wn[o]))
    l, r = l.xreplace(d0), r.xreplace(d0)
    conds = [c.xreplace(d0) for c in conds]
    pws = set(d0.values())
    heads = {a.args[0] for a in target.atoms(Apply)}
    if at is not None or occurrence in ("any", "all"):
        r_ = _region_rewrite(
            target, at, x, occurrence, l, r, conds, pws,
            lambda e: lift_wild(e, gvs + lvs, exclude=fw),
            lambda u: _is_formula(u) == _is_formula(l) and u not in heads
            and not isinstance(u, Tuple), symbols, regions)
        return None if r_ is None else rebuild([r_[0]] + r_[1])
    kinds = fact_kinds(tuple(xprems))
    for u in _subterms(target):
        # A term (e.g. a pattern variable) rewrites no formula and no
        # function symbol of an application.
        if _is_formula(u) != _is_formula(l) or u in heads:
            continue
        for d in with_facts(kinds, ho_unify(l, u)):
            if not set(d.keys()) <= pws:
                continue
            try:
                t = lift_wild(xreplace_avoiding(r, d), gvs + lvs, exclude=fw)
                cs = [lift_wild(xreplace_avoiding(c, d), gvs + lvs, exclude=fw)
                      for c in conds]
            except _SUBST_ERRORS:
                continue
            if t == u:
                continue
            nil = _replace_occurrences(target, u, t, occurrence)
            if nil == target:
                continue
            return rebuild([nil] + cs)
    if occurrence not in (None, "one") or isinstance(l, Wild):
        return None
    # As consecutive factors of a MatMul (x.T*M*y in 2*x.T*M*y).
    for u in _subproducts(target):
        for d in with_facts(kinds, ho_unify(l, u)):
            if not set(d.keys()) <= pws:
                continue
            try:
                t = lift_wild(xreplace_avoiding(r, d), gvs + lvs, exclude=fw)
                cs = [lift_wild(xreplace_avoiding(c, d), gvs + lvs, exclude=fw)
                      for c in conds]
                if t == u:
                    continue
                nil = _replace_subproduct(target, u, t)
            except _SUBST_ERRORS:
                continue
            if nil != target:
                return rebuild([nil] + cs)
    return None


def _map_terms (z, func):
    # Apply func to the maximal subterms of the formula z that are not
    # formulas.
    if isinstance(z, Lambda):
        return Lambda(z.signature, _map_terms(z.expr, func))
    if isinstance(z, Boolean) and not z.is_Atom:
        return construct_term(z.func, *[_map_terms(a, func)
                                        for a in z.args])
    if isinstance(z, Boolean):
        return z
    if isinstance(z, Basic):
        return func(z)
    return z


def trace_entry (e):
    """The trace of each 1×1 matrix in e as its only entry, computed
    (X[0, 0].doit()): e.g. Trace(e(i).T*M*e(j)) for unit vectors e(i)
    given as FunctionMatrix becomes M[i, j] (as a Piecewise on the
    range of i and j).  SymPy's Trace(X).doit() does not do it for a
    product.  by_cas("entry") applies it."""
    return e.replace(
        lambda u: isinstance(u, Trace) and getattr(u.arg, 'shape', None)
        == (1, 1),
        lambda u: u.arg[0, 0].doit())


# The computations that cas_goal (by_cas) knows by name, besides the
# methods of the terms (e.g. "doit", "expand").
CAS_FUNCTIONS = {"entry": trace_entry,
                 "block_collapse": block_collapse}


def cas_goal (proofstate, func="doit", index=0, asm=None, symbols=None):
    """Apply a computation of SymPy to the terms in the conclusion of
    the subgoal of the index, e.g. "doit" turns x.T*0*x into 0.  func
    is a function or the name of a method.  The trusted base includes
    SymPy, as with its automatic evaluation.  asm applies it to a
    premise of the subgoal instead (chosen as in rewrite_goal: the
    formula, its number, a pattern, ...; symbols are names for the
    pattern).  Return None if nothing changes.

    >>> from sympy import Symbol, Lambda
    >>> from sympy_matrix_tools import PredApply
    >>> x = Symbol("x")
    >>> P = Symbol("P")
    >>> z = make_proofstate(PredApply(P, (x + 1)**2 - x**2))
    >>> print_proofstate(cas_goal(z, "expand"), pretty=True)
    prem 0: P(2*x + 1)
    gl*: P(-x**2 + (x + 1)**2)
    """
    if isinstance(func, str) and func in CAS_FUNCTIONS:
        f = CAS_FUNCTIONS[func]
    elif isinstance(func, str):
        f = lambda e: getattr(e, func)()
    else:
        f = func
    gvs, prems, il = get_syms_prems_concl(proofstate)
    if index < 0:
        index += len(prems)     # from the end, as in Python
    if not 0 <= index < len(prems):
        return None
    lvs, xprems, xil = get_syms_prems_concl(prems[index])
    j = _premise_index(asm, xprems, symbols)
    if asm is not None and j is None:
        return None
    if j is not None:
        np = _map_terms(xprems[j], f)
        if np == xprems[j]:
            return None
        xprems = list(xprems[:j]) + [np] + list(xprems[j + 1:])
        nil = xil
    else:
        nil = _map_terms(xil, f)
        if nil == xil:
            return None
    x = Implies(And(*xprems), nil) if xprems else nil
    if lvs:
        x = ForAll(Lambda(lvs, x))
    nprems = prems[0:index] + [x] + prems[index + 1:]
    r = Implies(And(*nprems), il)
    if gvs:
        r = ForAll(Lambda(gvs, r))
    return and_implication_normal_form(r, free_dummy=False)


def collapsed (before, after):
    """Whether a step from the proofstate before made a subgoal False:
    the proofstate after has lost its goal (FrozenGoal), because SymPy
    evaluates (False & ...) -> G to True.  Such a step does not prove
    anything; it shows that the subgoal is false."""
    return after is not None and before.has(FrozenGoal) \
        and not after.has(FrozenGoal)


def _subgoals (proofstate):
    gvs, prems, il = get_syms_prems_concl(proofstate)
    return prems


class _Budget:
    """The number n of proofstates left to a search, which warns once
    when it takes long (it would look as if it hung)."""
    def __init__ (self, n, seconds=30):
        self.n = self.max = n
        self.seconds = seconds
        self.start = time.monotonic()

    def spend (self):
        self.n -= 1
        if self.seconds is not None \
           and time.monotonic() - self.start > self.seconds:
            warnings.warn(
                "auto is still searching after %d s (%d of max_nodes=%d "
                "proofstates).  A smaller max_nodes= fails sooner; to "
                "split into cases, by_cases(...) before it is faster "
                "than disjE among the rules."
                % (self.seconds, self.max - self.n, self.max),
                stacklevel=2)
            self.seconds = None


def _safe_step (proofstate, safe):
    r = split_goals(proofstate)
    if r is not None:
        return r
    for rule, elim_index in safe:
        # Rigid: eliminating ?P(x) as an Exists would not end.
        r = eresolve_implications(proofstate, rule, elim_index=elim_index,
                                  rigid=True)
        if r is not None:
            return r
    return None


def _forall_instances (proofstate, safe):
    # Instantiate (allE, keeping the premise) a premise ForAll xs. B of
    # the first subgoal, where B can be eliminated by a safe rule, e.g.
    # ForAll x. Exists y. L(x, y) to Exists y. L(?x, y).
    if not safe:
        return
    subgoals = _subgoals(proofstate)
    if not subgoals:
        return
    lvs, xprems, xil = get_syms_prems_concl(subgoals[0])
    k = 0
    for u in xprems:
        if not is_ForAll(u):
            continue
        b = u
        while is_ForAll(b) and isinstance(b.arguments[0], Lambda):
            b = b.arguments[0].expr
        if any(get_prems_index([b], kind) is not None
               for rule, kind in safe):
            yield from iter_forall_eresolve_implications(
                proofstate, index=0, forall_index=k, elim=False)
        k += 1


def _iter_auto (proofstate, rules, depth, seen, budget, path=(), safe=(),
                forward=False, closer=None):
    path = path + (proofstate,)
    if not _subgoals(proofstate):
        yield path
        return
    if depth <= 0 or budget.n <= 0:
        return
    budget.spend()
    r = _safe_step(proofstate, safe)
    if r is not None:
        from .strata import candidate_problem
        if candidate_problem(r) is not None:
            return
        # Safe steps need no backtracking.
        yield from _iter_auto(r, rules, depth, seen, budget, path, safe,
                              forward, closer)
        return
    if closer is not None:
        r = closer(proofstate)
        if r is not None:
            # Subgoals proved whole: no backtracking.
            yield from _iter_auto(r, rules, depth, seen, budget, path,
                                  safe, forward, closer)
            return
    cands = []
    for r in iter_remove_trivial_assumptions(proofstate):
        cands.append(r)
    for rule in rules:
        for r in iter_resolve_implications(proofstate, rule):
            cands.append(r)
    for r in _forall_instances(proofstate, safe):
        cands.append(r)
    for r in iter_ineq_contradictions(proofstate):
        cands.append(r)
    for r, _ in iter_linear_equations(proofstate):
        cands.append(r)
    if forward:
        for rule in rules:
            for r in iter_forward_rule(proofstate, rule):
                cands.append(r)
    l = []
    from .strata import candidate_problem
    for r in cands:
        # A step whose instance is not stratified (x(x) through a
        # unifier, since 0.72.0) is not taken.
        if r is not None and r not in seen and r not in l \
           and not collapsed(proofstate, r) \
           and candidate_problem(r) is None:
            l.append(r)
    l = sorted(l, key=lambda x: len(_subgoals(x)))
    for r in l:
        yield from _iter_auto(r, rules, depth - 1, seen | {proofstate},
                              budget, path, safe, forward, closer)


def iter_auto (proofstate, rules=(), depth=6, max_nodes=2000,
               trace=False, safe=(), forward=False, closer=None):
    """Search proofs by backtracking with iterative deepening.

    Each step removes a trivial assumption or resolves a subgoal by
    one of rules.  Yield proofstates with no subgoals (or the lists of
    proofstates from the start if trace is True).  The search stops
    after expanding max_nodes proofstates.

    safe is a list of (rule, elim_index) of elimination rules that are
    applied by eresolve_implications without backtracking, e.g. the
    elimination of Exists or Or in assumptions.  An assumption
    ForAll xs. B, where B can be eliminated by a safe rule (e.g.
    ForAll x. Exists y. L(x, y)), may also be instantiated with new
    metavariables (allE of Isabelle, keeping the assumption) as a
    step.  With forward=True, a rule may also be used forward, from a
    premise of a subgoal (see iter_forward_rule).  closer is a function
    that removes the subgoals that it proves from a proofstate, or
    returns None (e.g. linear arithmetic, for by_auto(arith=True)); it
    is tried at each node first.
    """
    budget = _Budget(max_nodes)
    for d in range(1, depth + 1):
        for path in _iter_auto(proofstate, rules, d, frozenset(), budget,
                               safe=safe, forward=forward,
                               closer=closer):
            yield list(path) if trace else path[-1]
        if budget.n <= 0:
            return


def auto (proofstate, rules=(), depth=6, max_nodes=2000, trace=False,
          safe=(), forward=False, closer=None):
    """Return the first result of iter_auto, or None.  With
    forward=True, the search without rules used forward comes first,
    and if it fails, the search with them (see iter_forward_rule)."""
    modes = [False, True] if forward and rules else [False]
    for fw in modes:
        for r in iter_auto(proofstate, rules=rules, depth=depth,
                           max_nodes=max_nodes, trace=trace, safe=safe,
                           forward=fw, closer=closer):
            return r
    return None


def melt_theorem (z, exclude=()):
    if isinstance(z, FrozenGoal):
        exclude = set(exclude)
        wd = set(z.wild_dummy())
        z = z.melt()
        prev_dummy = set([v for v in z.free_symbols if v.is_Dummy]) - wd
        z = rename_bound_symbols_uniquely(z, free_dummy=False,
                                          exclude=exclude)
        d = fresh_symbols([v for v in wd if v.is_Dummy
                           and v not in exclude],
                          lambda v, o: make_wild(v, o.name))
        z = z.xreplace(d)
        z = rename_bound_symbols_uniquely(z, exclude=exclude | prev_dummy)
        return z
    if z.atoms(FrozenGoal):
        raise ValueError("There remain subgoals.")
    if z == True:
        raise ValueError("Not a proofstate (True): a step made a subgoal"
                         " False, e.g. 0 = 1, and the proofstate"
                         " collapsed.")
    raise ValueError("Already melted.")


def _binder_str (sym, lam):
    vs = " ".join(_term_str(v) for v in lam.signature)
    return "%s%s. %s" % (sym, vs, formula_str(lam.expr))


class _TermPrinter (StrPrinter):
    # Terms in the logical notation: ?x for a Wild, f(a, b) for an
    # applied function variable (Apply, MatApply), and an explicit
    # matrix in one line.
    def _print_Wild (self, expr):
        return "?" + expr.name

    def _print_Apply (self, expr):
        f = expr.function
        fs = self._print(f) if isinstance(f, (Wild, Symbol)) \
            else "(%s)" % self._print(f)
        return "%s(%s)" % (fs, ", ".join(self._print(a)
                                          for a in expr.arguments))

    _print_MatApply = _print_Apply
    _print_PredApply = _print_Apply

    def _print_Function (self, expr):
        # The terms of facts.zf in their notation.
        n = type(expr).__name__
        a = expr.args
        infix = {"Un": "∪", "Int": "∩", "Diff": "∖", "Sigma": "×"}
        if n in infix and len(a) == 2:
            return "(%s %s %s)" % (self._print(a[0]), infix[n],
                                   self._print(a[1]))
        if n == "Powset" and len(a) == 1:
            return "Pow(%s)" % self._print(a[0])
        if n in ("Union_", "Inter_") and len(a) == 1:
            return ("⋃" if n == "Union_" else "⋂") + self._print(a[0])
        if n in ("Collect", "RepFun") and len(a) == 2 \
           and isinstance(a[1], Lambda) and len(a[1].signature) == 1:
            v = self._print(a[1].signature[0])
            if n == "Collect":
                return "{%s ∈ %s | %s}" % (v, self._print(a[0]),
                                          formula_str(a[1].expr))
            return "{%s. %s ∈ %s}" % (self._print(a[1].expr), v,
                                       self._print(a[0]))
        return super()._print_Function(expr)

    def _print_MatrixBase (self, expr):
        return "Matrix(%s)" % self._print(expr.tolist())

    _print_ImmutableDenseMatrix = _print_MatrixBase
    _print_MutableDenseMatrix = _print_MatrixBase


def _term_str (z):
    return _TermPrinter().doprint(z)


def _paren (z):
    s = formula_str(z)
    if isinstance(z, (Implies, And, Or, Equivalent)) or is_ForAll(z) \
       or (isinstance(z, AppliedPredicate)
           and str(z.function.name) == "Exists"):
        if not (isinstance(z, Implies) and z.args[-1] == _bot()):
            return "(%s)" % s
    return s


def _bot ():
    return Symbol("Bot", boolean=True)


def formula_str (z, turnstile=False):
    """Show a formula in the logical notation.  With turnstile=True,
    z is shown as a subgoal ∀vs. P1 ∧ ... ∧ Pn ⊢ C, with ⊢ for its
    arrow (as in the patterns of index; parse_formula reads it as
    →).

    >>> from sympy import Symbol, Lambda, Implies, And, Wild
    >>> from sympy_matrix_tools import PredApply
    >>> x = Symbol("x")
    >>> P = Symbol("P")
    >>> Q = Symbol("Q")
    >>> R = Wild("R")
    >>> formula_str(ForAll(Lambda(x, Implies(And(PredApply(P, x),
    ...                                          PredApply(R, x)),
    ...                                      PredApply(Q, x)))))
    '∀x. (P(x) ∧ ?R(x)) → Q(x)'
    >>> formula_str(ForAll(Lambda(x, Implies(Implies(PredApply(P, x),
    ...                                              PredApply(R, x)),
    ...                                      PredApply(Q, x)))),
    ...             turnstile=True)
    '∀x. (P(x) → ?R(x)) ⊢ Q(x)'
    """
    if turnstile:
        return _sequent_str(z)
    if is_ForAll(z) and isinstance(z.arguments[0], Lambda):
        return _binder_str("∀", z.arguments[0])
    if isinstance(z, AppliedPredicate) and str(z.function.name) == "Exists" \
       and isinstance(z.arguments[0], Lambda):
        return _binder_str("∃", z.arguments[0])
    if isinstance(z, FrozenGoal):
        return "*" + _paren(z.args[0])
    if isinstance(z, Implies):
        if z.args[-1] == _bot():
            return "¬" + _paren(z.args[0])
        return " → ".join(_paren(a) for a in z.args)
    if isinstance(z, And):
        return " ∧ ".join(_paren(a) for a in z.args)
    if isinstance(z, Or):
        return " ∨ ".join(_paren(a) for a in z.args)
    if isinstance(z, Equivalent):
        return " ↔ ".join(_paren(a) for a in z.args)
    if isinstance(z, Equality):
        return "%s = %s" % (_term_str(z.lhs), _term_str(z.rhs))
    if isinstance(z, Not):
        return "¬" + _paren(z.args[0])
    if z == _bot():
        return "⊥"
    if isinstance(z, PredApply) and z.function == Symbol("mem") \
       and len(z.arguments) == 2:
        return "%s ∈ %s" % tuple(_term_str(a) for a in z.arguments)
    if isinstance(z, PredApply) and z.function == Symbol("subset") \
       and len(z.arguments) == 2:
        return "%s ⊆ %s" % tuple(_term_str(a) for a in z.arguments)
    if isinstance(z, AppliedPredicate) and not isinstance(z, PredApply):
        return "%s(%s)" % (str(z.function.name),
                           ", ".join(_term_str(a) for a in z.arguments))
    return _term_str(z)


def _sequent_str (z):
    # A subgoal as ∀vs. P1 ∧ ... ∧ Pn ⊢ C (∀vs. C with no premise).
    if isinstance(z, FrozenGoal):
        return "*(%s)" % _sequent_str(z.args[0])
    vs, prems, concl = get_syms_prems_concl(z)
    head = "∀%s. " % " ".join(_term_str(v) for v in vs) if vs else ""
    left = " ∧ ".join(_paren(p) for p in prems)
    # With no premise, no arrow (C, not ⊢ C).
    return "%s%s%s" % (head, left + " ⊢ " if left else "",
                       formula_str(concl))


def proofstate_str (z, pretty=True, turnstile=True):
    """A proofstate as text, the lines that print_proofstate prints
    (by formula_str if pretty: each subgoal, a prem, as ∀vs. P1 ∧ ...
    ∧ Pn ⊢ C, with ⊢ for its arrow, unless turnstile=False; gl, the
    statement, with →)."""
    show = formula_str if pretty else (lambda x: x)
    sub = (lambda x: formula_str(x, turnstile=turnstile)) if pretty \
        else show
    gvs, prems, il = get_syms_prems_concl(z)
    lines = []
    if gvs:
        lines.append(" ".join(["ForAll:"] + [str(v) for v in gvs]))
    for i, x in enumerate(prems):
        lines.append("prem %d: %s" % (i, sub(x)))
    if isinstance(il, FrozenGoal):
        lines.append("gl*: %s" % show(il.args[0]))
    else:
        lines.append("gl: %s" % show(il))
    return "\n".join(lines)


def print_proofstate (z, pretty=False, turnstile=True):
    """Print a proofstate.  If pretty is True, formulas are shown by
    formula_str, the subgoals with ⊢ for their arrow (unless
    turnstile=False)."""
    print(proofstate_str(z, pretty=pretty, turnstile=turnstile))
