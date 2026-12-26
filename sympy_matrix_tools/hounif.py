# -*- coding: utf-8 -*-
"""Higher-order pattern unification for SymPy terms.

Wild's are metavariables.  Bound variables of Lambda are compared up
to alpha-equivalence.  A metavariable applied to distinct bound
variables (or other symbols), e.g. PredApply(F_, x, y), is a pattern
in the sense of Miller, and it is solved by abstraction:
F_ := Lambda((x, y), t).

Arguments of commutative operators (And, Or, Add, Mul, MatAdd,
Equivalent) are tried in all permutations, so ho_unify() may yield
more than one unifier.  For associative operators (And, Or, Add, Mul, MatAdd and
MatMul), a metavariable may stand for several arguments, e.g. ?M + ?N
unifies with A + B + C.
"""
__version__ = '0.79.1' # Time-stamp: <2026-12-26T09:31:39Z>

from itertools import permutations, combinations
from sympy import Wild, Lambda, Dummy, And, Or, Add, Mul, Equivalent, \
    MatrixSymbol, MatAdd, MatMul, Transpose, Trace, ZeroMatrix, Identity, sympify
from sympy.logic.boolalg import Boolean
from .apply import Apply, PredApply
from .matrix_symbol import make_dummy, fresh_symbols, reshape
from .unif_tools import construct_term
from .kinds import takes, kind, is_quantifier
from sympy.functions.elementary.miscellaneous import IdentityFunction


_COMMUTATIVE = (And, Or, Equivalent)
MAX_PERMUTATION_ARGS = 5
MAX_AC_ARGS = 8
MAX_COMMUTATIVE_STEPS = 4000


def eval_matrix_ops (z):
    """Evaluate MatMul, MatAdd and Transpose in z as their operators
    (*, +, .T) do.  Substitutions (xreplace) leave them unevaluated,
    e.g. MatMul(x.T, MatMul(P.T, M, P), x)."""
    if z.is_Atom:
        return z
    args = [eval_matrix_ops(a) for a in z.args]
    if isinstance(z, (MatMul, MatAdd, Transpose)):
        try:
            return z.func(*args).doit(deep=False)
        except Exception:
            pass
    if isinstance(z, Trace) and isinstance(args[0], (ZeroMatrix, Identity)):
        # The trace of a constant: Trace(0) >= 0 (Trace(x.T*M*x) >= 0 at
        # x = 0) is 0 >= 0.
        return Trace(args[0]).doit()
    if all(a is b for a, b in zip(args, z.args)):
        return z
    return construct_term(z.func, *args)


def _is_boolean_wild (w):
    # Same as logic_tools.is_symbol_boolean.
    for f in (lambda: w.is_boolean, lambda: w.is_bool,
              lambda: w._assumptions["boolean"],
              lambda: w._assumptions["bool"]):
        try:
            return f()
        except (AttributeError, KeyError):
            pass
    return None


def _is_commutative_op (t):
    if isinstance(t, _COMMUTATIVE):
        return True
    if isinstance(t, (Add, Mul)) and t.is_commutative:
        return True
    if isinstance(t, MatAdd):
        return True
    return False


def _is_ac_op (t):
    # Associative and commutative.
    if isinstance(t, (And, Or, MatAdd)):
        return True
    return isinstance(t, (Add, Mul)) and t.is_commutative


def _subst (t, sigma):
    if not sigma:
        return t
    return eval_matrix_ops(xreplace_avoiding(t, sigma))


def _is_symbol (a):
    # MatrixSymbol.is_Symbol is False.
    return a.is_Symbol or isinstance(a, MatrixSymbol)


def _is_pattern (t):
    if not isinstance(t, Apply) or not isinstance(t.function, Wild):
        return False
    args = t.arguments
    return len(set(args)) == len(args) \
        and all(_is_symbol(a) and not isinstance(a, Wild) for a in args)


def _ok_value (w, v, local):
    if v.has(w):
        return False                    # occurs check
    if v.free_symbols & local:
        return False                    # a bound variable escapes
    if any(v.has(e) for e in w.exclude):
        return False
    if not all(f(v) for f in w.properties):
        return False
    if _is_boolean_wild(w) and not isinstance(v, Boolean):
        return False
    if w.is_Matrix != getattr(v, 'is_Matrix', False) \
       and not isinstance(v, Lambda):
        return False
    if w.is_Matrix and isinstance(v, Lambda):
        return False                    # ?M is a matrix, not a function
    if w.is_Matrix and not isinstance(v, Lambda) \
       and not _same_shape(w, v):
        return False
    if not _keeps_assumptions(w, v):
        return False
    return True


def _same_shape (w, v):
    # The value v of the matrix metavariable w has its shape (an n×n
    # ?M is not x.T, 1×n); a dimension with a Wild takes any.
    try:
        vs = v.shape
    except Exception:
        return True
    for a, b in zip(w.shape, vs):
        if a != b and not a.has(Wild):
            return False
    return True


def _keeps_assumptions (w, v, strict=None):
    # A metavariable made from a variable with assumptions, e.g. k
    # with integer=True, nonnegative=True, takes only the values that
    # SymPy knows to satisfy them: k + 1 but not -1 or j - 1.  A lifted
    # ?k(x) (a value x ↦ t) only refuses a t that SymPy knows to
    # break them (-1, but Trace(x.T*A*x) for a real one), unless
    # strict (in a shape).
    #
    # In both, the value must be known to have the sign of w and to be
    # an integer if w is, by its assumptions or by the premises of the
    # subgoal (x ∈ S.Naturals0), see the module kinds (since 0.75.0;
    # before, ?k(x) took any symbol, so that induction on the natural
    # numbers proved statements about the real ones).
    if w.is_Matrix or _is_boolean_wild(w):
        return True
    if isinstance(v, Lambda):
        if isinstance(v, IdentityFunction):
            return True
        v = v.expr
        if getattr(v, 'is_Matrix', False) \
           or isinstance(v, Boolean) and not v.is_Symbol:
            return True
        # The variables of a Lambda are new symbols (of λx. x without
        # assumptions), of which the premises say nothing: the terms
        # themselves are looked at in _solve_pattern and in
        # logic_tools._shapes_agree.
        return takes(w, v, loose=True)
    return takes(w, v, strict=strict is not False)


def _offset (s, t):
    # s = ?a + c with a number c and t = u + d with a number d (or t a
    # number): the value t - c of ?a, e.g. k + 1 for ?a + 2 and k + 3,
    # or 0 for ?a + 2 and 2.  Otherwise None.
    if not isinstance(s, Add) or len(s.args) != 2:
        return None
    c, a = s.as_coeff_Add()
    if not isinstance(a, Wild) or not c.is_Number or c == 0:
        return None
    if getattr(t, 'is_Matrix', False) or isinstance(t, Boolean) \
       or not t.is_commutative:
        return None
    d, u = t.as_coeff_Add()
    if not d.is_Number or (d == 0 and not t.is_Number):
        return None
    return a, t - c


def _bind (w, v, sigma, local):
    v = _subst(v, sigma)
    if v == w:
        return sigma
    if not _ok_value(w, v, local):
        return None
    r = {k: _subst(x, {w: v}) for k, x in sigma.items()}
    r[w] = v
    if w.is_Matrix and not isinstance(v, Lambda):
        # The metavariables in the shape of w (?M of shape (?k + 1)×
        # (?k + 1)) are determined by the shape of v.
        return _bind_shape(w.shape, v.shape, r, local)
    return r


def _bind_shape (ws, vs, sigma, local):
    # Unify the shape ws (of a metavariable, e.g. (?k + 1, ?k + 1), or
    # (?k(x) + 1, ...) when lifted) with the shape vs of its value.
    for a, b in zip(ws, vs):
        a = _subst(sympify(a), sigma)
        b = sympify(b)
        if a == b:
            continue
        if not a.has(Wild):
            if (a - b).expand() == 0:
                continue
            return None
        c, rest = a.as_coeff_Add()      # ?k + 1: ?k := b - 1
        r = next(iter(_unify(rest, b - c, sigma, local)), None)
        if r is None:
            return None
        sigma = r
        if (_subst(a, sigma) - b).expand() != 0:
            return None
        # The size variable keeps its assumptions strictly: ?k + 2 for
        # a nonnegative k does not take 1 or j + 1.
        for w in a.atoms(Wild):
            if w in sigma and not _keeps_assumptions(w, sigma[w],
                                                     strict=True):
                return None
    return sigma


def _solve_pattern (p, t, sigma, local):
    # p = F(a1, ..., an) with distinct symbols ai.
    if not getattr(p, 'is_Matrix', False) \
       and not getattr(t, 'is_Matrix', False) \
       and not (isinstance(t, Boolean) and not t.is_Symbol) \
       and not _is_boolean_wild(p.function) \
       and not takes(p.function, t):
        return None
    dx = fresh_symbols(p.arguments, lambda a, o: make_dummy(
        a, o.name if hasattr(o, 'name') else 'x'))
    xs = tuple(dx[a] for a in p.arguments)
    body = t.xreplace(dx)
    value = Lambda(xs, body)
    # η: λxs. F(xs) is F (since 0.68.0), so that ?T(c) and T(c) give
    # ?T := T, the T of M(T) elsewhere.  With no arguments, ?T() (a
    # bare function variable ?T, lifted over nothing) is t itself, so
    # that ?T(y) elsewhere is t(y) (λ(). T applied to y was an error).
    if not xs and not getattr(p, 'is_Matrix', False):
        value = t
    elif isinstance(body, Apply) and tuple(body.arguments) == xs \
       and not body.function.free_symbols & set(xs) \
       and not getattr(p, 'is_Matrix', False):
        value = body.function
    # Symbols in local but not in the arguments must not appear.
    r = _bind(p.function, value, sigma, local - set(p.arguments))
    if r is not None and getattr(p, 'is_Matrix', False) \
       and getattr(t, 'is_Matrix', False):
        # ?M(x) of shape (?k(x) + 1)×...: the shape of the value.
        r = _bind_shape(p.shape, t.shape, r, local)
    return r


from sympy import Limit
from .unif_tools import binder_parts, xreplace_avoiding


def _unify (s, t, sigma, local):
    s = _subst(s, sigma)
    t = _subst(t, sigma)
    if s == t:
        yield sigma
        return

    if isinstance(s, Wild) and not isinstance(t, Wild):
        r = _bind(s, t, sigma, local)
        if r is not None:
            yield r
        return
    if isinstance(t, Wild):
        r = _bind(t, s, sigma, local)
        if r is None and isinstance(s, Wild):
            # ?x := ?n for a ?n that is a natural number.
            r = _bind(s, t, sigma, local)
        if r is not None:
            yield r
        return

    if _is_pattern(s) and not (isinstance(t, Apply)
                               and t.function == s.function):
        r = _solve_pattern(s, t, sigma, local)
        if r is not None:
            yield r
            return
    if _is_pattern(t) and not (isinstance(s, Apply)
                               and s.function == t.function):
        r = _solve_pattern(t, s, sigma, local)
        if r is not None:
            yield r
            return

    if isinstance(s, Lambda) or isinstance(t, Lambda):
        if not (isinstance(s, Lambda) and isinstance(t, Lambda)):
            # η: a function F is λxs. F(xs) (a function variable bare,
            # M(T), against λu. ?T(u, x) of a lifted rule).
            a, b = (s, t) if isinstance(s, Lambda) else (t, s)
            if b.is_Symbol and not isinstance(b, Wild) \
               and not getattr(b, 'is_Matrix', False) \
               and not b.is_Boolean:
                # The bodies at fresh variables (a Lambda λxs. b(xs)
                # would be η-reduced back to b by _subst).
                sd = fresh_symbols(a.signature, lambda v, o: make_dummy(
                    v, getattr(o, 'name', 'u')))
                ds = tuple(sd[v] for v in a.signature)
                try:
                    ab = a.expr.xreplace(sd)
                except TypeError:
                    return
                yield from _unify(ab, Apply(b, *ds), sigma,
                                  local | set(ds))
            return
        # Not args, because Lambda(x, x) is IdentityFunction with no args.
        sv, tv = s.signature, t.signature
        if len(sv) != len(tv):
            return
        # A matrix variable is bound only to a matrix variable (∀A B x.
        # ... and ∀s t r. [s <= t] differ) of its shape, which may have
        # the other variables (∀k M. with M of shape (k + 1)×(k + 1)).
        if any(getattr(u, 'is_Matrix', False)
               != getattr(v, 'is_Matrix', False) for u, v in zip(sv, tv)):
            return
        sd = fresh_symbols(sv, lambda v, o: make_dummy(
            v, getattr(o, 'name', 'b')))
        ds = tuple(sd[v] for v in sv)
        td = {v: d for v, d in zip(tv, ds)}
        for u, v, d in zip(sv, tv, ds):
            if getattr(u, 'is_Matrix', False):
                w = reshape(v, td)
                if not (_same_shape(d, w) or _same_shape(w, d)):
                    return
        try:
            sb = s.expr.xreplace(sd)
            tb = t.expr.xreplace(td)
        except TypeError:
            # SymPy refuses the term (e.g. a comparison of a matrix).
            return
        yield from _unify(sb, tb, sigma, local | set(ds))
        return

    # Sums, products, integrals, limits, ... bind variables: compared
    # up to their names, as Lambda (Sum(f(i), (i, 1, n)) and
    # Sum(?F(k), (k, 1, ?n))); see unif_tools.binder_parts.
    bs, bt = binder_parts(s), binder_parts(t)
    if bs is not None or bt is not None:
        if bs is None or bt is None or type(s) != type(t):
            return
        if isinstance(s, Limit) and s.args[3] != t.args[3]:
            return
        (sv, sitems, _), (tv, titems, _) = bs, bt
        if len(sv) != len(tv) or len(sitems) != len(titems):
            return
        sd = fresh_symbols(sv, lambda v, o: make_dummy(
            v, getattr(o, 'name', 'i')))
        ds = tuple(sd[v] for v in sv)
        td = dict(zip(tv, ds))
        sargs = [a.xreplace({v: sd[v] for v in sv[:k]})
                 for a, k in sitems]
        targs = [a.xreplace({v: td[v] for v in tv[:k]})
                 for a, k in titems]
        yield from _unify_args(sargs, targs, sigma, local | set(ds))
        return

    # ?x.T and t: ?x is t.T, when SymPy computes the transpose of t,
    # e.g. a block row [p.T, 0] for ?x.T is the block column [p; 0].
    for a, b in ((s, t), (t, s)):
        if isinstance(a, Transpose) and getattr(b, 'is_Matrix', False) \
           and not isinstance(b, Transpose) \
           and (isinstance(a.arg, Wild) or _is_pattern(a.arg)):
            try:
                bt = b.T
            except Exception:
                continue
            if not isinstance(bt, Transpose):
                yield from _unify(a.arg, bt, sigma, local)
                return

    # Offsets of indices, e.g. ?k + 2 and k + 3 (or 2), which are
    # equal as numbers but not as terms.
    off = _offset(s, t) or _offset(t, s)
    if off is not None:
        seen = []
        for r in _unify_struct(s, t, sigma, local):
            seen.append(r)
            yield r
        r = _bind(off[0], off[1], sigma, local)
        if r is not None and r not in seen:
            yield r
        return
    seen = []
    for r in _unify_struct(s, t, sigma, local):
        seen.append(r)
        yield r
    # A metavariable applied to terms that are not distinct bound
    # variables, ?T(L, F1, X1) of a lifted function variable against
    # F1(L): the projections of Huet (since 0.70.0).
    for a, b in ((s, t), (t, s)):
        if _is_flex(a) and not _is_pattern(a) and not _is_flex(b) \
           and not isinstance(b, Wild):
            for r in _project(a, b, sigma, local):
                if r not in seen:
                    seen.append(r)
                    yield r


def _is_flex (t):
    return type(t) is Apply and isinstance(t.function, Wild) \
        and not getattr(t.function, 'is_Matrix', False)


_project_depth = [0]
_project_count = [0]


def _project (a, b, sigma, local):
    """The projections of a = ?T(a1, ..., an) for b (Huet): ?T := λvs.
    vk(?G1(vs), ..., ?Gm(vs)) when b is h(b1, ..., bm) with h the
    argument ak, and ?T := λvs. vk, then the unification of the
    result with b."""
    if _project_depth[0] > 8:
        return
    w = a.function
    args = a.arguments
    vs = tuple(Dummy("v%d" % i) for i in range(len(args)))
    tries = []
    if type(b) is Apply and b.function in args and b.arguments:
        k = list(args).index(b.function)
        gs = []
        for j in range(len(b.arguments)):
            _project_count[0] += 1
            gs.append(Apply(Wild("G%d" % _project_count[0]), *vs))
        tries.append(Lambda(vs, Apply(vs[k], *gs)))
    for k, x in enumerate(args):
        if not isinstance(x, Wild):
            tries.append(Lambda(vs, vs[k]))
    _project_depth[0] += 1
    try:
        for value in tries:
            r = _bind(w, value, sigma, local)
            if r is None:
                continue
            yield from _unify(a, b, r, local)
    finally:
        _project_depth[0] -= 1


def _unify_struct (s, t, sigma, local):
    if s.is_Atom or t.is_Atom:
        return
    if {type(s), type(t)} == {Apply, PredApply}:
        # T(e) as a term (a function variable lifted bare, λu. ?T(u))
        # and as a formula are one application (since 0.72.0).
        yield from _unify_args(s.args, t.args, sigma, local)
        return
    if type(s) != type(t):
        return
    if is_quantifier(s) and is_quantifier(t):
        # ∃n. P(n) of the natural numbers is not ∃x. P(x) of the real
        # ones (since 0.75.0).
        ls, lt = s.arguments[0], t.arguments[0]
        if [kind(v) for v in ls.signature] \
           != [kind(v) for v in lt.signature]:
            return
    if isinstance(s, MatMul):
        # The scalar coefficient is split into its factors, so that
        # -?M unifies with (-s2)*A*A.T by ?M := s2*A*A.T.
        sargs, targs = _matmul_args(s), _matmul_args(t)
        if len(sargs) == len(targs):
            yield from _unify_args(sargs, targs, sigma, local)
        else:
            if len(sargs) > len(targs):
                s, t, sargs, targs = t, s, targs, sargs
            if len(targs) <= MAX_AC_ARGS:
                yield from _unify_assoc(sargs, targs, t, sigma, local)
        return
    if len(s.args) != len(t.args):
        # A metavariable may stand for several arguments, e.g.
        # ?M + ?N and A + B + C, or P.T*?M*P and P.T*A*B*P.
        if len(s.args) > len(t.args):
            s, t = t, s
        if len(t.args) > MAX_AC_ARGS:
            return
        if _is_ac_op(s):
            seen = []
            for r in _unify_ac(s, t, sigma, local):
                if r not in seen:
                    seen.append(r)
                    yield r
        return

    if _is_commutative_op(s) and len(t.args) <= MAX_PERMUTATION_ARGS:
        seen = []
        for targs in permutations(t.args):
            for r in _unify_args(s.args, targs, sigma, local):
                if r not in seen:
                    seen.append(r)
                    yield r
        return
    if _is_commutative_op(s):
        seen = []
        for g in (_unify_args(s.args, t.args, sigma, local),
                  _unify_commutative(s.args, t.args, sigma, local)):
            for r in g:
                if r not in seen:
                    seen.append(r)
                    yield r
        return
    yield from _unify_args(s.args, t.args, sigma, local)


def _unify_commutative (sargs, targs, sigma, local):
    # The arguments of a long ∧ in any order (since 0.79.1; their order
    # depends on the names of the variables): those that unify with
    # the fewest arguments of the other side first, in a bounded number
    # of steps.
    l = []
    for a in sargs:
        js = [j for j, b in enumerate(targs)
              if next(_unify(a, b, sigma, local), None) is not None]
        if not js:
            return
        l.append((a, js))
    l.sort(key=lambda p: len(p[1]))
    steps = [MAX_COMMUTATIVE_STEPS]

    def go (i, used, sigma):
        if i == len(l):
            yield sigma
            return
        a, js = l[i]
        for j in js:
            if j in used:
                continue
            steps[0] -= 1
            if steps[0] < 0:
                return
            for r in _unify(a, targs[j], sigma, local):
                yield from go(i + 1, used | {j}, r)

    yield from go(0, frozenset(), sigma)


def _is_var (a):
    return isinstance(a, Wild) or _is_pattern(a)


def _group (t, args):
    if len(args) == 1:
        return args[0]
    if isinstance(t, MatMul) and not any(a.is_Matrix for a in args):
        return Mul(*args)
    return eval_matrix_ops(construct_term(t.func, *args))


def _matmul_args (t):
    # The factors of a MatMul with its coefficient split, e.g.
    # (-1, s2, A, A.T) for (-s2)*A*A.T.
    l = []
    for a in t.args:
        if a.is_Matrix:
            l.append(a)
        else:
            l.extend(Mul.make_args(a))
    return tuple(l)


def _unify_ac (s, t, sigma, local):
    # s has fewer arguments than t.  Each argument of s that is not a
    # metavariable takes one argument of t, and the metavariables take
    # the rest, at least one each.
    vs = [a for a in s.args if _is_var(a)]
    fixed = [a for a in s.args if not _is_var(a)]
    if not vs:
        return

    def match_fixed (fixed, rest, sigma):
        if not fixed:
            yield rest, sigma
            return
        for i, b in enumerate(rest):
            for r in _unify(fixed[0], b, sigma, local):
                yield from match_fixed(fixed[1:], rest[:i] + rest[i + 1:], r)

    def assign (vs, rest, sigma):
        if len(vs) == 1:
            yield from _unify(vs[0], _group(t, rest), sigma, local)
            return
        n = len(rest)
        for k in range(1, n - len(vs) + 2):
            for idx in combinations(range(n), k):
                g = [rest[i] for i in idx]
                others = [rest[i] for i in range(n) if i not in idx]
                for r in _unify(vs[0], _group(t, g), sigma, local):
                    yield from assign(vs[1:], others, r)

    for rest, r in match_fixed(fixed, list(t.args), sigma):
        if len(rest) >= len(vs):
            yield from assign(vs, rest, r)


def _unify_assoc (sargs, targs, t, sigma, local):
    # sargs has fewer factors than targs (the factors of t).  A
    # metavariable of sargs may take a contiguous segment of targs.

    def go (i, j, sigma):
        if i == len(sargs):
            if j == len(targs):
                yield sigma
            return
        a = sargs[i]
        if _is_var(a):
            for k in range(j + 1, len(targs) - (len(sargs) - i - 1) + 1):
                for r in _unify(a, _group(t, targs[j:k]), sigma, local):
                    yield from go(i + 1, k, r)
        elif j < len(targs):
            for r in _unify(a, targs[j], sigma, local):
                yield from go(i + 1, j + 1, r)

    yield from go(0, 0, sigma)


def _unify_args (sargs, targs, sigma, local):
    if not sargs:
        yield sigma
        return
    for r in _unify(sargs[0], targs[0], sigma, local):
        yield from _unify_args(sargs[1:], targs[1:], r, local)


def ho_unify (s, t, sigma=None):
    """Yield unifiers of s and t as dicts from Wild's to terms.

    >>> from sympy import Symbol, Wild, Lambda
    >>> from sympy_matrix_tools import Apply
    >>> x = Symbol("x")
    >>> F = Wild("F")
    >>> f = Symbol("f")
    >>> list(ho_unify(Lambda(x, Apply(F, x)), Lambda(x, Apply(f, x + 1))))
    [{F_: Lambda(_x, Apply(f, _x + 1))}]
    """
    if sigma is None:
        sigma = {}
    yield from _unify(s, t, sigma, frozenset())
