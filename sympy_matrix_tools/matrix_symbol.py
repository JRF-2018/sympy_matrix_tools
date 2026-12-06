# -*- coding: utf-8 -*-
"""Wild and dummy matrix symbols.

MatrixWild, MatrixDummy, WildMatrixFunction, make_dummy, make_wild and
fix_Basic_MatrixSymbol_about_dummy.

See docs/wild_apply.md.
"""
__version__ = '0.37.0' # Time-stamp: <2026-12-07T15:33:32Z>

from sympy import MatrixSymbol, Wild, Dummy, sympify, \
    MatrixExpr, WildFunction, Symbol, Tuple
from sympy.core.basic import Basic, Atom
from sympy.core.operations import AssocOp
from sympy.core.assumptions import StdFactKB
from sympy.matrices.kind import MatrixKind
from sympy.printing.str import StrPrinter
from sympy.printing.repr import ReprPrinter
from .matrix_function import MatrixFunction, AppliedMatrixUndef


def _new_Basic_dummy_eq (self, other, symbol=None):
    s = self.as_dummy()
    o = sympify(other) # changed
    o = o.as_dummy()

    dummy_symbols = [i for i in s.free_symbols if i.is_Dummy]

    if len(dummy_symbols) == 1:
        dummy = dummy_symbols.pop()
    else:
        return s == o

    if symbol is None:
        symbols = o.free_symbols

        if len(symbols) == 1:
            symbol = symbols.pop()
        else:
            return s == o

    tmp = dummy.as_dummy() # changed

    return s.xreplace({dummy: tmp}) == o.xreplace({symbol: tmp})

def _new_Basic_as_dummy (self):
    def can (x):
        # mask free that shadow bound
        free = x.free_symbols
        bound = set(x.bound_symbols)
        d = {i: i.as_dummy() for i in bound & free} # changed
        x = x.subs(d)
        # replace bound with canonical names
        x = x.xreplace(x.canonical_variables)
        # return after undoing masking
        return x.xreplace({v: k for k, v in d.items()})
    if not self.has(Symbol) and not self.has(MatrixSymbol): # changed
        return self
    return self.replace(
        lambda x: hasattr(x, 'bound_symbols'),
        can,
        simultaneous=False)

def numbered_name (prefix='x', start=0, exclude=()):
    exclude = set(exclude or [])
    while True:
        name = '%s%s' % (prefix, start)
        if name not in exclude:
            yield name
        start += 1

def _new_Basic_canonical_variables (self):
    if not hasattr(self, 'bound_symbols'):
        return {}
    bound = self.bound_symbols
    names = {i.name for i in self.free_symbols - set(bound)}
    dums = numbered_name('_', exclude=names)
    reps = {}
    for b in bound:
        dn = next(dums)
        if hasattr(b, 'as_symbol'):
            d = b.as_symbol(dn)
        else:
            d = Symbol(dn)
        reps[b] = d
    return reps

def _new_MatrixSymbol_as_dummy (self):
    return MatrixDummy(self.name, *self.shape)

def _new_MatrixSymbol_as_symbol (self, name=None):
    if name is None:
        name = self.name
    return MatrixSymbol(name, *self.shape)

def fix_Basic_MatrixSymbol_about_dummy ():
    Basic.dummy_eq = _new_Basic_dummy_eq
    Basic.as_dummy = _new_Basic_as_dummy
    Basic.canonical_variables = property(_new_Basic_canonical_variables)
    MatrixSymbol.as_dummy = _new_MatrixSymbol_as_dummy
    MatrixSymbol.as_symbol = _new_MatrixSymbol_as_symbol


# ## fix_AssocOp__matches_commutative was needed for MatrixWild.  However, it seems not to be needed now.

# _orig_AssocOp__matches_commutative = None
# def _new_AssocOp__matches_commutative (self, expr, repl_dict=None, old=False):
#     try:
#         return _orig_AssocOp__matches_commutative(self, expr, repl_dict, old)
#     except TypeError:
#         return None

# def fix_AssocOp__matches_commutative ():
#     global _orig_AssocOp__matches_commutative
#     if _orig_AssocOp__matches_commutative is None:
#         _orig_AssocOp__matches_commutative = AssocOp._matches_commutative
#     AssocOp._matches_commutative = _new_AssocOp__matches_commutative


def fresh_symbols (vs, make):
    """A dict {v: make(v', v)} for the symbols vs, where v' is v with the
    new symbols of the scalars in its shape: a matrix whose shape has
    a bound variable, e.g. M of shape (k + 1)x(k + 1) in ForAll k M. ...,
    gets the shape of the new k (dependent shapes).  make(v', v) makes the
    new symbol (e.g. a Dummy or a Wild) from v' (and v, e.g. for its
    name).  Use the dict with xreplace,
    which replaces M as a whole before its shape (subs does not)."""
    d = {}
    scalars = [v for v in vs if not isinstance(v, MatrixSymbol)]
    matrices = [v for v in vs if isinstance(v, MatrixSymbol)]
    for v in scalars:
        d[v] = make(v, v)
    for v in matrices:
        w = v
        if d and any(sympify(n).has(*d) for n in v.shape):
            w = v.xreplace(d)
        d[v] = make(w, v)
    return d


def reshape (m, d):
    """The matrix symbol m with the substitution d done in its shape
    (d of scalars), or m itself."""
    if isinstance(m, MatrixSymbol) and d \
       and any(sympify(n).has(*d) for n in m.shape):
        return m.xreplace({k: v for k, v in d.items()
                           if not isinstance(k, MatrixSymbol)})
    return m


def make_dummy (expr, name="x", dummy_index=None):
    if expr.is_Symbol:
        if expr.is_Matrix:
            return MatrixDummy(name, *expr.shape, dummy_index)
        else:
            return Dummy(name, dummy_index, **expr.assumptions0)
    if expr.is_Matrix:
        return MatrixDummy(name, *expr.shape, dummy_index)
    return Dummy(name, dummy_index)


def make_wild (z, name="x", exclude=(), properties=()):
    if hasattr(z, 'as_wild'):
        return z.as_wild(name, exclude, properties)
    # MatrixSymbol.is_Symbol is False.
    if isinstance(z, MatrixSymbol):
        return MatrixWild(name, *z.shape, exclude, properties)
    if not z.is_Symbol:
        raise TypeError("%s is not a Symbol." % str(z))
    if isinstance(z, Wild):
        return z.func(name, exclude=z.exclude + tuple(exclude),
                      properties=z.properties + tuple(properties),
                      **z.assumptions0)
    else:
        return Wild(name, exclude=exclude, properties=properties,
                    **z.assumptions0)


def _set_assumptions (obj, assumptions):
    # Same as Symbol.__xnew__ of SymPy >= 1.12.
    kb = StdFactKB(assumptions)
    obj._assumptions = kb
    obj._assumptions_orig = assumptions.copy()
    obj._assumptions0 = tuple(sorted(dict(kb).items()))


class MatrixDummy (Dummy, MatrixSymbol):
    is_Dummy = True
    is_commutative = False
    kind: MatrixKind = MatrixKind()

    def __new__ (cls, name=None, n=None, m=None, dummy_index=None, **assumptions):
        if dummy_index is not None:
            assert name is not None, "If you specify a dummy_index, you must also provide a name"

        if name is None:
            name = "Dummy_" + str(Dummy._count)

        if dummy_index is None:
            dummy_index = Dummy._base_dummy_index + Dummy._count
            Dummy._count += 1

        cls._sanitize(assumptions, cls)
        obj = MatrixSymbol.__new__(cls, name, n, m)
        obj.dummy_index = dummy_index
        _set_assumptions(obj, assumptions)

        return obj
    
    def __getnewargs_ex__ (self):
        return ((self.name, *self.shape, self.dummy_index), self.assumptions0)

    @property
    def name (self):
        return self.args[0].name

    @property
    def args (self):
        return super().args + (sympify(self.dummy_index),)

    def matches (self, expr, repl_dict=None, old=False):
        return Basic\
            .matches(self, expr, repl_dict=repl_dict, old=old)

    def xreplace (self, rule):
        return super(Atom, self).xreplace(rule)

    def _hashable_content (self):
        return MatrixSymbol._hashable_content(self) \
            + (self.dummy_index,) \
            + tuple(sorted(self.assumptions0.items()))

    def as_dummy (self):
        return MatrixDummy(self.name, *self.shape)

    def as_symbol (self, name=None):
        if name is None:
            name = self.name
        return MatrixSymbol(name, *self.shape)

    def renamed (self, name):
        return self.func(name, *self.shape, **self.assumptions0)

    def as_wild (self, name=None, exclude=(), properties=()):
        if name is None:
            name = self.name
        return MatrixWild(name, *self.shape, exclude, properties,
                          **self.assumptions0)
    

class MatrixWild (Wild, MatrixSymbol):
    is_Wild = True
    is_commutative = False
    kind: MatrixKind = MatrixKind()

    def __new__ (cls, name, n, m, exclude=(), properties=(), **assumptions):
        obj = MatrixSymbol.__new__(cls, name, n, m)
        obj.exclude = tuple([_sympify(x) for x in exclude])
        obj.properties = tuple(properties)

        cls._sanitize(assumptions, cls)
        _set_assumptions(obj, assumptions)
        
        return obj

    def __getnewargs_ex__ (self):
        return ((self.name, *self.shape, self.exclude, self.properties),
                self.assumptions0)

    @property
    def name (self):
        return self.args[0].name

    def _hashable_content (self):
        return MatrixSymbol._hashable_content(self) \
            + (self.exclude, self.properties) \
            + tuple(sorted(self.assumptions0.items()))

    def xreplace (self, rule):
        return super(Atom, self).xreplace(rule)

    def matches (self, expr, repl_dict=None, old=False):
        if self.is_Matrix and not expr.is_Matrix:
            return None
        if any(expr.has(x) for x in self.exclude):
            return None
        if not all(f(expr) for f in self.properties):
            return None

        if repl_dict is None:
            repl_dict = dict()
        else:
            repl_dict = repl_dict.copy()

        d = repl_dict
        for arg, other_arg in zip(self.shape, expr.shape):
            if arg == other_arg:
                continue
            if arg.is_Relational:
                try:
                    d = arg.xreplace(d).matches(other_arg, d, old=old)
                except TypeError:
                    d = None
            else:
                d = arg.xreplace(d).matches(other_arg, d, old=old)
            if d is None:
                return None

        d[self] = expr
        return d

    def as_dummy (self):
        return MatrixDummy(self.name, *self.shape)

    def renamed (self, name):
        return self.func(name, *self.shape, self.exclude, self.properties,
                         **self.assumptions0)

    def as_wild (self, name=None, exclude=(), properties=()):
        if name is None:
            name = self.name
        return self.func(name, *self.shape,
                         exclude=self.exclude+tuple(exclude),
                         properties=self.properties+tuple(properties),
                         **self.assumptions0)


class WildMatrixFunction (WildFunction, MatrixFunction):  # type: ignore
    def __init__ (cls, name, n, m, **assumptions):
        WildFunction.__init__(cls, name, **assumptions)
        MatrixFunction.__init__(cls)

    @property
    def shape (self):
        return (sympify(self.args[1]), sympify(self.args[2]))

    def matches (self, expr, repl_dict=None, old=False):
        if isinstance(expr, (AppliedMatrixUndef, MatrixFunction)):
            if len(expr.args) not in self.nargs:
                return None
        # elif isinstance(expr, type) \
        #      and issubclass(expr, (AppliedMatrixUndef, MatrixFunction)):
        #     pass
        else:
            return None

        try:
            eshape = expr.shape
        except:
            return None

        if repl_dict is None:
            repl_dict = dict()
        else:
            repl_dict = repl_dict.copy()

        d = repl_dict
        for arg, other_arg in zip(self.shape, eshape):
            if arg == other_arg:
                continue
            if arg.is_Relational:
                try:
                    d = arg.xreplace(d).matches(other_arg, d, old=old)
                except TypeError:
                    d = None
            else:
                d = arg.xreplace(d).matches(other_arg, d, old=old)
            if d is None:
                return None

        d[self] = expr
        return d


def _ReprPrinter__print_WildMatrixFunction (self, expr):
    return self._print_WildFunction(expr)

ReprPrinter._print_WildMatrixFunction = _ReprPrinter__print_WildMatrixFunction

def _StrPrinter__print_WildMatrixFunction (self, expr):
    return self._print_WildFunction(expr)

StrPrinter._print_WildMatrixFunction = _StrPrinter__print_WildMatrixFunction


def occurring_symbols (e):
    """The free symbols of e, with the symbols in the shapes of its
    matrix symbols (SymPy leaves them out of free_symbols)."""
    e = sympify(e)
    if isinstance(e, MatrixSymbol):
        return {e} | Tuple(*e.shape).free_symbols
    if e.is_Atom:
        return set(e.free_symbols)
    r = set().union(*[occurring_symbols(a) for a in e.args]) \
        if e.args else set()
    if hasattr(e, 'bound_symbols'):
        r -= set(e.bound_symbols)
    return r
