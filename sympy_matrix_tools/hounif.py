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
__version__ = '0.33.0' # Time-stamp: <2026-12-06T13:26:42Z>

from itertools import permutations, combinations
from sympy import Wild, Lambda, Dummy, And, Or, Add, Mul, Equivalent, \
    MatrixSymbol, MatAdd, MatMul, Transpose, Trace, ZeroMatrix, Identity
from sympy.logic.boolalg import Boolean
from .apply import Apply
from .matrix_symbol import make_dummy
from .unif_tools import construct_term


_COMMUTATIVE = (And, Or, Equivalent)
MAX_PERMUTATION_ARGS = 5
MAX_AC_ARGS = 8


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
    return eval_matrix_ops(t.xreplace(sigma))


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


def _keeps_assumptions (w, v):
    # A metavariable made from a variable with assumptions, e.g. k
    # with integer=True, nonnegative=True, takes only the values that
    # SymPy knows to satisfy them: k + 1 but not -1 or j - 1.
    if isinstance(v, Lambda) or w.is_Matrix or _is_boolean_wild(w):
        return True
    for key, val in w.assumptions0.items():
        if key == 'commutative':
            continue
        if getattr(v, 'is_' + key, None) != val:
            return False
    return True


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
    return r


def _solve_pattern (p, t, sigma, local):
    # p = F(a1, ..., an) with distinct symbols ai.
    xs = tuple(make_dummy(a, a.name if hasattr(a, 'name') else 'x')
               for a in p.arguments)
    body = t.xreplace(dict(zip(p.arguments, xs)))
    # Symbols in local but not in the arguments must not appear.
    return _bind(p.function, Lambda(xs, body), sigma,
                 local - set(p.arguments))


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
            return
        # Not args, because Lambda(x, x) is IdentityFunction with no args.
        sv, tv = s.signature, t.signature
        if len(sv) != len(tv):
            return
        # A matrix variable is bound only to a matrix variable of its
        # shape (∀A B x. ... and ∀s t r. [s <= t] differ).
        if any(getattr(u, 'is_Matrix', False)
               != getattr(v, 'is_Matrix', False)
               or (getattr(u, 'is_Matrix', False)
                   and not (_same_shape(u, v) or _same_shape(v, u)))
               for u, v in zip(sv, tv)):
            return
        ds = tuple(make_dummy(v, getattr(v, 'name', 'b')) for v in sv)
        try:
            sb = s.expr.xreplace(dict(zip(sv, ds)))
            tb = t.expr.xreplace(dict(zip(tv, ds)))
        except TypeError:
            # SymPy refuses the term (e.g. a comparison of a matrix).
            return
        yield from _unify(sb, tb, sigma, local | set(ds))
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
    yield from _unify_struct(s, t, sigma, local)


def _unify_struct (s, t, sigma, local):
    if s.is_Atom or t.is_Atom:
        return
    if type(s) != type(t):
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
    yield from _unify_args(s.args, t.args, sigma, local)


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
