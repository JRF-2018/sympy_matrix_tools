# -*- coding: utf-8 -*-
"""Application of a (possibly unknown) function to arguments.

Apply, MatApply and PredApply apply a symbol to arguments; they are
beta-reduced when the symbol is replaced by a Lambda.  PredApply is
used for predicates with any number of arguments.

See docs/wild_apply.md.
"""
__version__ = '0.70.0' # Time-stamp: <2026-12-20T14:51:49Z>

from sympy import Expr, MatrixExpr, AppliedPredicate, Lambda,\
    sympify, Wild, Dummy
from sympy.logic.boolalg import Boolean
from sympy.printing.str import StrPrinter
from sympy.printing.repr import ReprPrinter
from sympy.printing.latex import LatexPrinter, latex_escape
from .matrix_symbol import MatrixDummy, make_dummy


class Apply (Expr):
    def __new__ (cls, lmd, *args, **kwargs):
        lmd = sympify(lmd)
        if isinstance(lmd, Lambda) or callable(lmd):
            return lmd(*args, **kwargs)
        # A lifted metavariable with no parameters, ?T(), given a
        # value that is not a Lambda (η, hounif): the value itself.
        if not args and not isinstance(lmd, Wild):
            return lmd
        return Expr.__new__(cls, lmd, *args, **kwargs)

    def _eval_is_commutative (self):
        # A scalar function applied to arguments (e.g. a lifted Wild
        # s2 in s2*D*D.T) is a commutative scalar unless its symbol is
        # not; otherwise MatMul thinks it a noncommutative scalar.
        f = self.function
        return False if getattr(f, 'is_commutative', None) is False \
            else True

    @property
    def function (self):
        return self.args[0]

    @property
    def arguments (self):
        return self.args[1:]

    def doit (self, **kwargs):
        deep = kwargs.get('deep', True)
        if deep:
            args = [arg.doit(**kwargs) for arg in self.args]
        else:
            args = self.args
        return self.func(*self.args)


    def matches (self, expr, repl_dict=None, old=False):
        d = super().matches(expr, repl_dict=repl_dict, old=old)
        if d is not None:
            return d
        if not isinstance(self.function, Wild):
            return None

        if repl_dict is None:
            repl_dict = dict()
        else:
            repl_dict = repl_dict.copy()

        d = repl_dict
        
        s = {}
        xs = []
        for a in self.arguments:
            x = make_dummy(a)
            xs.append(x)
            if a not in s:
                s[a] = x

        d[self.function] = Lambda(tuple(xs), expr.subs(s))
        return d


class MatApply (Apply, MatrixExpr):
    is_Matrix = True
    
    def __new__ (cls, m, n, lmd, *args, **kwargs):
        lmd = sympify(lmd)
        if isinstance(lmd, Lambda) or callable(lmd):
            return lmd(*args, **kwargs)
        return MatrixExpr.__new__(cls, m, n, lmd, *args, **kwargs)

    @property
    def shape (self):
        return (self.args[0], self.args[1])

    @property
    def function (self):
        return self.args[2]

    @property
    def arguments (self):
        return self.args[3:]

    def could_extract_minus_sign (self):
        return False

    def matches (self, expr, repl_dict=None, old=False):
        d = super().matches(expr, repl_dict=repl_dict, old=old)
        if d is None:
            return None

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
        return d


from sympy import Symbol as _Symbol
_MEM = _Symbol("mem")


class PredApply (Apply, AppliedPredicate):
    def _eval_is_commutative (self):
        return None

    def __new__ (cls, lmd, *args, **kwargs):
        lmd = sympify(lmd)
        if isinstance(lmd, Lambda) or callable(lmd):
            return lmd(*args, **kwargs)
        args = list(map(sympify, args))
        # mem(x, S) of facts.zf with a set S of SymPy is Contains(x, S)
        # (since 0.70.0), also when a unifier makes it.
        if len(args) == 2 and lmd == _MEM:
            from sympy import Set, Contains
            if isinstance(args[1], Set):
                return Contains(*args)
        return Boolean.__new__(cls, lmd, *args, **kwargs)
    
    @property
    def function (self):
        return self.args[0]

    @property
    def arguments (self):
        return self.args[1:]


def _LatexPrinter__print_PredApply (self, expr):
    pred = expr.__class__.__name__
    args = expr.args
    pred_latex = r"\operatorname{{Q}}_{{\text{{{}}}}}"\
        .format(latex_escape(pred))
    args_latex = ', '.join([self._print(a) for a in args])
    return '%s(%s)' % (pred_latex, args_latex)

LatexPrinter._print_PredApply = _LatexPrinter__print_PredApply

def _ReprPrinter__print_PredApply (self, expr):
    args = expr._args
    return "%s(%s)" % (expr.__class__.__name__, self.reprify(args, ", "))

ReprPrinter._print_PredApply = _ReprPrinter__print_PredApply

def _StrPrinter__print_PredApply (self, expr):
    return '%s(%s)' % (
        expr.__class__.__name__, self.stringify(expr.args, ", "))

StrPrinter._print_PredApply = _StrPrinter__print_PredApply
