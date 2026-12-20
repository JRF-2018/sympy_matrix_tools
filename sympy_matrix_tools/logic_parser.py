# -*- coding: utf-8 -*-
"""Parse formulas written in the logical notation.

parse_formula reads the notation that formula_str and
print_proofstate(..., pretty=True) print, e.g.
"∀x. P(x) → (∃y. P(y))", and returns the formula of logic_tools and
fol (ForAll, Exists, Implies, And, Or, Bot, PredApply, Wild).

See docs/fol.md.
"""
__version__ = '0.72.0' # Time-stamp: <2026-12-20T15:54:36Z>

import re
import itertools
from sympy import Symbol, Wild, Lambda, Implies, And, Or, Equivalent, \
    sympify, Eq, MatrixSymbol, Not, Dummy, preorder_traversal, Function, \
    Basic, Add, Mul, Contains, FiniteSet, MatrixExpr, MatMul, MatAdd
from sympy.core.function import AppliedUndef
from sympy.core.relational import Equality
from sympy.assumptions import AppliedPredicate
from sympy.logic.boolalg import BooleanAtom, true
from sympy.parsing.sympy_parser import parse_expr
from .apply import Apply, PredApply, MatApply
from sympy.logic.boolalg import Boolean
from .logic_tools import ForAll, FrozenGoal, is_symbol_boolean
from .hounif import ho_unify
from .fol import Exists, Bot, neg


_TOKENS = [
    ('FORALL', r'∀|\bALL\b|\bforall\b'),
    ('EXISTS', r'∃|\bEX\b|\bexists\b'),
    ('IFF', r'↔|<->'),
    ('IMP', r'→|->'),
    ('AND', r'∧|&'),
    ('TURNSTILE', r'⊢|\|-'),
    ('OR', r'∨|\|'),
    ('NOT', r'¬|~'),
    ('FROZEN', r'\*'),
    ('BOT', r'⊥|\bBot\b'),
    ('LPAREN', r'\('),
    ('RPAREN', r'\)'),
    ('SOME', r'…|\.\.\.'),
    ('DOT', r'\.'),
    ('COMMA', r','),
    ('META', r'\?[A-Za-z_][A-Za-z0-9_]*'),
    ('NAME', r'[A-Za-z_][A-Za-z0-9_]*'),
    ('LBRACKET', r'\['),
]
_TOKEN_RE = re.compile('|'.join('(?P<%s>%s)' % t for t in _TOKENS))


class FormulaSyntaxError (ValueError):
    pass


class _Parser:
    """A recursive-descent parser into a small tree of tuples."""

    def __init__ (self, text):
        self.text = text
        self.pos = 0

    def error (self, msg):
        raise FormulaSyntaxError("%s at %d: %r" % (msg, self.pos,
                                                  self.text[self.pos:]))

    def skip (self):
        while self.pos < len(self.text) and self.text[self.pos].isspace():
            self.pos += 1

    def peek (self):
        self.skip()
        m = _TOKEN_RE.match(self.text, self.pos)
        if m is None:
            return None, None
        return m.lastgroup, m.group()

    def take (self, kind=None):
        k, v = self.peek()
        if k is None or (kind is not None and k != kind):
            self.error("Expected %s" % (kind or "a token"))
        self.pos += len(v)
        return v

    def raw_until_close (self, open_c, close_c):
        # The position is just after open_c.  Return the text until the
        # matching close_c, split at the commas of the top level.
        depth = 1
        start = self.pos
        args = []
        while self.pos < len(self.text):
            c = self.text[self.pos]
            if c in "([{":
                depth += 1
            elif c in ")]}":
                depth -= 1
                if depth == 0:
                    args.append(self.text[start:self.pos])
                    self.pos += 1
                    return args
            elif c == "," and depth == 1 and close_c == ")":
                args.append(self.text[start:self.pos])
                start = self.pos + 1
            self.pos += 1
        self.error("Unbalanced %s" % open_c)

    def parse (self):
        r = self.sequent()
        self.skip()
        if self.pos != len(self.text):
            self.error("Unexpected text")
        return r

    def sequent (self):
        # The whole formula: as formula, but with ⊢ (or |-), the arrow
        # of a subgoal, once at the top (after ∀x y.): ∀x. X ⊢ C is
        # ∀x. X → C, and ⊢ C is C.
        k, v = self.peek()
        if k == 'FORALL':
            self.take()
            return ('forall', self.binder_vars(), self.sequent())
        if k == 'TURNSTILE':
            self.take()
            return self.formula()
        a = self.formula()
        if self.peek()[0] == 'TURNSTILE':
            self.take()
            return ('imp', a, self.formula())
        return a

    def binder_vars (self):
        vs = []
        while True:
            k2, v2 = self.peek()
            if k2 == 'NAME':
                vs.append(self.take())
            elif k2 == 'COMMA':
                self.take()
            elif k2 == 'DOT':
                self.take()
                break
            else:
                self.error("Expected a variable or '.'")
        if not vs:
            self.error("No variable")
        return vs

    def formula (self):
        k, v = self.peek()
        if k in ('FORALL', 'EXISTS'):
            self.take()
            vs = self.binder_vars()
            return ('forall' if k == 'FORALL' else 'exists', vs,
                    self.formula())
        return self.iff()

    def iff (self):
        a = self.imp()
        if self.peek()[0] == 'IFF':
            self.take()
            return ('iff', a, self.imp())
        return a

    def imp (self):
        a = self.disj()
        if self.peek()[0] == 'IMP':
            self.take()
            return ('imp', a, self.imp_rhs())
        return a

    def imp_rhs (self):
        # A binder may follow an operator: "A → ∀x. P(x)".
        if self.peek()[0] in ('FORALL', 'EXISTS'):
            return self.formula()
        return self.imp()

    def disj (self):
        l = [self.conj()]
        while self.peek()[0] == 'OR':
            self.take()
            l.append(self.conj())
        return l[0] if len(l) == 1 else ('or', l)

    def conj (self):
        l = [self.unary()]
        while self.peek()[0] == 'AND':
            self.take()
            l.append(self.unary())
        return l[0] if len(l) == 1 else ('and', l)

    def unary (self):
        k, v = self.peek()
        if k == 'NOT':
            self.take()
            return ('not', self.unary())
        if k == 'FROZEN':
            self.take()
            return ('frozen', self.unary())
        if k in ('FORALL', 'EXISTS'):
            return self.formula()
        return self.atom()

    def equation (self):
        # "s = t" (or s ≠ t, s != t, s ∈ S, s ∉ S): the text up to a
        # connective at the top level must contain the relation at the
        # top level.
        self.skip()
        text = self.text
        i = self.pos
        depth = 0
        rel = None
        while i < len(text):
            c = text[i]
            if c in '([{':
                depth += 1
            elif c in ')]}':
                if depth == 0:
                    break
                depth -= 1
            elif depth == 0:
                if text.startswith(('→', '↔', '∧', '∨', '->', '<->', '&',
                                    '|', ','), i):
                    break
                if rel is None:
                    if c == '=' \
                       and text[i - 1:i] not in ('<', '>', '!', '=') \
                       and text[i + 1:i + 2] != '=':
                        rel = (i, 1, 'eq')
                    elif text.startswith('!=', i):
                        rel = (i, 2, 'ne')
                    elif c in '≠∈∉⊆':
                        rel = (i, 1, {'≠': 'ne', '∈': 'in', '∉': 'notin',
                                      '⊆': 'subset'}[c])
            i += 1
        if rel is None:
            return None
        k, w, kind = rel
        lhs, rhs = text[self.pos:k].strip(), text[k + w:i].strip()
        if not lhs or not rhs:
            self.error("Expected a term")
        self.pos = i
        return (kind, lhs, rhs)

    def atom (self):
        r = self.equation()
        if r is not None:
            return r
        k, v = self.peek()
        if k == 'SOME':
            # …(p) of a pattern: p somewhere in the formula, and
            # …(p, q, ...) all of them at distinct places.  Each is a
            # formula or a term; the text is kept to read it as a term.
            self.take()
            self.take('LPAREN')
            raws = self.raw_until_close('(', ')')
            trees = []
            for raw in raws:
                try:
                    trees.append(_Parser(raw).parse())
                except FormulaSyntaxError:
                    trees.append(None)
            return ('some', raws, trees)
        if k == 'LPAREN':
            self.take()
            r = self.formula()
            self.take('RPAREN')
            return r
        if k == 'BOT':
            self.take()
            return ('bot',)
        if k == 'LBRACKET':
            self.take()
            return ('sympy', self.raw_until_close('[', ']')[0])
        if k in ('NAME', 'META'):
            self.take()
            meta = k == 'META'
            name = v[1:] if meta else v
            if self.text.startswith('(', self.pos):
                self.pos += 1
                return ('pred', name, meta, self.raw_until_close('(', ')'))
            return ('prop', name, meta)
        self.error("Expected a formula")


def _matrix_inequality_error (text, local):
    # text "l >= r" (or <=, >, <) with a 1×1 matrix expression l or r
    # (x.T*M*x >= 0): the message of the TypeError, which says to
    # compare its only entry, Trace(l), as SymPy does not take a 1×1
    # matrix for a scalar (0.31.0; 0.28.0 to 0.30.0 read it so
    # silently).  None if text is not such.
    depth, ops = 0, []
    i = 0
    while i < len(text):
        ch = text[i]
        if ch in '([{':
            depth += 1
        elif ch in ')]}':
            depth -= 1
        elif ch in '<>' and depth == 0:
            op = text[i:i + 2] if text[i + 1:i + 2] == '=' else ch
            ops.append((i, op))
            i += len(op)
            continue
        i += 1
    if len(ops) != 1:
        return None
    i, op = ops[0]
    sides, one = [], None
    for t in (text[:i], text[i + len(op):]):
        try:
            e = sympify(parse_expr(t, local_dict=local))
        except Exception:
            return None
        t = t.strip()
        if getattr(e, 'is_Matrix', False):
            if e.shape != (1, 1):
                return None
            one = one or t
            t = "Trace(%s)" % t
        sides.append(t)
    if one is None:
        return None
    return ("%s is a 1×1 matrix, which SymPy does not compare (a 1×1 "
            "matrix is not a scalar); compare its only entry with "
            "Trace: [%s %s %s]" % (one, sides[0], op, sides[1]))


def _closing (text, k):
    # The index of the bracket that closes the one at k.
    depth = 0
    for i in range(k, len(text)):
        if text[i] in '([{':
            depth += 1
        elif text[i] in ')]}':
            depth -= 1
            if depth == 0:
                return i
    return None


def _split_top (text):
    # text split at the commas at the top level.
    parts, depth, start = [], 0, 0
    for i, c in enumerate(text):
        if c in '([{':
            depth += 1
        elif c in ')]}':
            depth -= 1
        elif c == ',' and depth == 0:
            parts.append(text[start:i])
            start = i + 1
    parts.append(text[start:])
    return parts


# Sets (since 0.68.1... 0.69.0): a set variable A is a predicate, x ∈ A
# is A(x), as Set α = α → Prop of Lean, and the operations of sets are
# read in membership: x ∈ A ∪ B is A(x) ∨ B(x).  The concrete sets of
# SymPy (Interval(0, 1), {0, 1}, S.Reals) stay Contains.

_SET_OPS = ('∪', '∩', '∖', '\\')


def _set_tree (text):
    """The tree of a set expression: ('union'|'inter'|'diff', a, b),
    ('compl', a), ('builder', var, inside, formula), ('image', f, a),
    ('preimage', f, a), ('empty',), ('univ',) or ('leaf', text)."""
    text = text.strip()
    # The binary operators at the top level, the loosest first, left
    # associative: split at the last one.
    for ops, kind in ((('∪',), 'union'), (('∩',), 'inter'),
                      (('∖', '\\'), 'diff'), (('×',), 'times')):
        depth, k = 0, None
        for i, c in enumerate(text):
            if c in '([{':
                depth += 1
            elif c in ')]}':
                depth -= 1
            elif depth == 0 and c in ops:
                k = i
        if k is not None:
            return (kind, _set_tree(text[:k]), _set_tree(text[k + 1:]))
    if text.endswith('ᶜ'):
        return ('compl', _set_tree(text[:-1]))
    if text[:1] in ('⋃', '⋂'):
        return ('bigunion' if text[0] == '⋃' else 'biginter',
                _set_tree(text[1:]))
    if text in ('∅', 'EmptySet', 'S.EmptySet'):
        return ('empty',)
    if text in ('univ', 'UNIV'):
        return ('univ',)
    if text.startswith('(') and _closing(text, 0) == len(text) - 1:
        return _set_tree(text[1:-1])
    if text.startswith('{') and _closing(text, 0) == len(text) - 1:
        inner = text[1:-1]
        depth = 0
        for i, c in enumerate(inner):
            if c in '([{':
                depth += 1
            elif c in ')]}':
                depth -= 1
            elif depth == 0 and c == '|':
                head, body = inner[:i].strip(), inner[i + 1:]
                dom = None
                if '∈' in head:
                    head, dom = [t.strip() for t in head.split('∈', 1)]
                if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*', head):
                    raise FormulaSyntaxError(
                        "{x | φ} needs a variable before |: %r" % text)
                return ('builder', head,
                        None if dom is None else _set_tree(dom), body)
        # {t. x ∈ A}: the values of t for x in A (RepFun of Isabelle/ZF).
        depth = 0
        for i, c in enumerate(inner):
            if c in '([{':
                depth += 1
            elif c in ')]}':
                depth -= 1
            elif depth == 0 and c == '.':
                m = re.fullmatch(r'\s+([A-Za-z_][A-Za-z0-9_]*)\s*∈(.*)',
                                 inner[i + 1:], re.S)
                if m:
                    return ('repfun', inner[:i].strip(), m.group(1),
                            _set_tree(m.group(2)))
        return ('leaf', text)
    m = re.fullmatch(r'Pow\s*\((.*)\)', text, re.S)
    if m and _closing(text, text.index('(')) == len(text) - 1:
        return ('pow', _set_tree(m.group(1)))
    m = re.fullmatch(r'(image|preimage)\s*\((.*)\)', text, re.S)
    if m and _closing(text, text.index('(')) == len(text) - 1:
        parts = _split_top(m.group(2))
        if len(parts) != 2:
            raise FormulaSyntaxError("%s(f, A) has two arguments: %r"
                                     % (m.group(1), text))
        return (m.group(1), parts[0].strip(), _set_tree(parts[1]))
    return ('leaf', text)


def _set_leaves (tree):
    if tree[0] == 'leaf':
        return [tree[1]]
    if tree[0] == 'builder':
        return [] if tree[2] is None else _set_leaves(tree[2])
    if tree[0] == 'repfun':
        return _set_leaves(tree[3])
    return sum([_set_leaves(a) for a in tree[1:] if isinstance(a, tuple)],
               [])


def _set_vars_of (node):
    """The names of the set variables of a formula tree: the names (a
    leaf that is a name) used as sets, on the right of ∈ or ∉, on either
    side of ⊆, or in an operation of sets."""
    t = node[0]
    r = set()
    def leaves (text, always):
        tree = _set_tree(text)
        if always or tree[0] != 'leaf':
            for l in _set_leaves(tree):
                if re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*', l):
                    r.add(l)
    if t in ('in', 'notin'):
        leaves(node[2], True)
    elif t == 'subset':
        leaves(node[1], True)
        leaves(node[2], True)
    elif t in ('eq', 'ne'):
        leaves(node[1], False)
        leaves(node[2], False)
    elif t in ('forall', 'exists', 'not', 'frozen'):
        r |= _set_vars_of(node[2] if t in ('forall', 'exists')
                          else node[1])
    elif t in ('imp', 'iff'):
        r |= _set_vars_of(node[1]) | _set_vars_of(node[2])
    elif t in ('and', 'or'):
        for a in node[1]:
            r |= _set_vars_of(a)
    return r


def _props (node):
    """The names used as propositions (not as predicates or terms)."""
    t = node[0]
    if t == 'prop':
        return {node[1]}
    if t in ('forall', 'exists'):
        return _props(node[2]) - set(node[1])
    if t in ('imp', 'iff'):
        return _props(node[1]) | _props(node[2])
    if t in ('and', 'or'):
        return set().union(*[_props(a) for a in node[1]])
    if t in ('not', 'frozen'):
        return _props(node[1])
    if t == 'some':
        return set().union(*[_props(a) for a in node[2] if a is not None])
    return set()


class Somewhere (Function):
    """…(p) in a term of a pattern: a term that contains an instance of
    p, and …(p, q, ...) instances of all of them at distinct places
    (see match_pattern)."""


class MatrixSomewhere (MatrixExpr):
    """…(p) where a matrix is (in the reading of a pattern with matrix
    _'s): a matrix that contains an instance of p, e.g. Trace(…(X.T*_))
    or a factor of a product, (…(bh))*X.T*_."""
    is_square = None

    def __new__ (cls, *ps):
        return Basic.__new__(cls, *[sympify(a) for a in ps])

    @property
    def shape (self):
        return (Symbol("_some_rows"), Symbol("_some_cols"))



class EqHead (Basic):
    """= in …(=) of a pattern: the head of an equation, a place of its
    own beside its sides (as the predicate Q of Q(a) is)."""
    def __new__ (cls):
        return Basic.__new__(cls)


class SomewhereFormula (Boolean):
    """…(p) in a pattern where a formula is: a formula that contains
    an instance of p (a formula or a term; see match_pattern), and
    …(p, q, ...) instances of all of them at distinct places."""
    def __new__ (cls, *ps):
        return Basic.__new__(cls, *ps)


_SOMES = (Somewhere, SomewhereFormula, MatrixSomewhere)


_Q_CALL = re.compile(r'(?<![A-Za-z0-9_.])Q\s*\(')
_SOME = re.compile(r'(…|\.\.\.)\s*\(')


_NAME = re.compile(r'(?<![A-Za-z0-9_?.])([A-Za-z_][A-Za-z0-9_]*)(?![A-Za-z0-9_])')


def _base_name (name):
    # The name without the number at its end: x for x1 and x11.
    return re.sub(r'(.*[^0-9])([0-9]+)$', r'\1', name)


class _Builder:
    def __init__ (self, symbols, predicates, pattern=False):
        self.symbols = dict(symbols or {})
        self.predicates = dict(predicates or {})
        self.wilds = {}
        # In a pattern, _ is a new Wild at each occurrence, and the
        # names of the Wild's are new (not those of the metavariables
        # of a proofstate).
        self.pattern = pattern
        self.anon = 0
        # Equations with symbols that SymPy computed to True or False.
        self.evaluated = []
        # In a pattern, a name x without a number at its end is any of
        # the symbols x, x1, x11, ... of the formula (families), each
        # occurrence anew: a Wild whose value must be one of them
        # (restrict).
        self.families = {}
        self.restrict = {}
        # The names of the set variables (predicates, x ∈ A is A(x)).
        self.set_vars = set()
        # The sets of ZF (facts.zf): x ∈ A is mem(x, A), A a term.
        self.zf = self.symbols.get("__sets__") == "zf"
        # _ and ?x are matrices (see wild).
        self.matrix_wild = False

    def wild (self, name, boolean):
        key = (name, boolean)
        if key not in self.wilds:
            n = "_pat_" + name if self.pattern else name
            if boolean:
                w = Wild(n, boolean=True)
            elif self.matrix_wild:
                # A matrix of any shape (the reading of a pattern
                # where _ and ?x are matrices, e.g. Trace(_), X.T*_).
                from .matrix_symbol import MatrixWild
                w = MatrixWild(n, Wild(n + "_rows"), Wild(n + "_cols"))
            else:
                w = Wild(n)
            self.wilds[key] = w
        return self.wilds[key]

    def fresh (self, boolean):
        self.anon += 1
        return self.wild("_%d" % self.anon, boolean)

    def is_formula_node (self, tree, env):
        # Whether the tree inside …() is a formula rather than a term:
        # inv(_) and b are terms; G(_), a = b and A are formulas.
        t = tree[0]
        if t == 'pred' and not tree[2]:
            h = env.get(tree[1], self.symbols.get(tree[1]))
            if h is None and tree[1] not in self.families:
                # A class of SymPy, e.g. Trace(_) or Transpose(_).
                import sympy
                h = getattr(sympy, tree[1], None)
            if isinstance(h, type) and not issubclass(h, Boolean):
                return False                # a function, e.g. inv
            return True
        if t == 'prop' and not tree[2]:
            name = tree[1]
            if name == "_":
                return False
            h = env.get(name, self.symbols.get(name))
            if h is not None:
                return bool(is_symbol_boolean(h)) if isinstance(h, Symbol) \
                    else isinstance(h, Boolean)
            cands = self.families.get(name)
            if cands:
                return bool(is_symbol_boolean(cands[0]))
            return True
        return True

    def is_anon (self, name, meta):
        return self.pattern and not meta and name == "_"

    def family (self, name, boolean):
        # The Wild for an occurrence of the name in a pattern, or None
        # if the name is that of one symbol (or of none).
        if not self.pattern or _base_name(name) != name:
            return None
        cands = self.families.get(name)
        if not cands or len(cands) == 1 and cands[0].name == name:
            return None
        self.anon += 1
        w = self.wild("_%s%d" % (name, self.anon), boolean)
        self.restrict[w] = set(cands)
        return w

    def bound (self, name, prop):
        # A bound variable given in symbols, e.g. a MatrixSymbol, is
        # used as it is.
        s = self.symbols.get(name)
        if isinstance(s, (Symbol, MatrixSymbol)) \
           and not isinstance(s, Wild) \
           and bool(prop) == bool(is_symbol_boolean(s)):
            return s
        return Symbol(name, boolean=True) if prop else Symbol(name)

    def term (self, text, env):
        # ?F(a, b) is Apply(Wild("F"), a, b), and ?x is Wild("x").
        local = {}
        local.update(self.symbols)
        local.update(env)
        if self.zf and _ZF_SET_TEXT.search(text):
            # Set expressions of ZF in the arguments, F(A ∪ B): each is
            # read by zf_term and put in by a name.
            places = {}
            text = self.zf_args(text, env, places)
            local.update(places)
        if _SOME.search(text):
            if not self.pattern:
                raise FormulaSyntaxError("…() is for patterns: %r" % text)
            text = _SOME.sub("__some(", text)
            local['__some'] = MatrixSomewhere if self.matrix_wild \
                else Somewhere
            # = alone as an argument of …(): the head of an equation.
            text = re.sub(r'(?<=[(,])\s*=\s*(?=[,)])', "__eqhead", text)
            local['__eqhead'] = EqHead()
        if self.pattern:
            def name (m):
                n = m.group(1)
                if n == "_":
                    self.anon += 1
                    return "?_%d" % self.anon
                # Not a function, nor a bound variable of the pattern.
                if n in env or re.match(r'\s*\(', text[m.end():]):
                    return n
                w = self.family(n, False)
                if w is None:
                    return n
                key = str(w.name)[len("_pat_"):]
                return "?" + key
            text = _NAME.sub(name, text)

        def meta (m):
            name = "__meta_" + m.group(1)
            local[name] = self.wild(m.group(1), False)
            if m.group(2):
                return "__apply(%s, " % name
            return name
        text = re.sub(r'\?([A-Za-z_][A-Za-z0-9_]*)(\()?', meta, text)
        # A Symbol applied, e.g. m(a, b) in ∀m. ..., is Apply(m, a, b)
        # (a function variable).
        fvs = [n for n, v in local.items()
               if isinstance(v, Symbol) and not isinstance(v, Wild)]
        if fvs:
            text = re.sub(r'(?<![A-Za-z0-9_.])(%s)\s*\('
                          % "|".join(re.escape(n) for n in fvs),
                          lambda m: "__apply(%s, " % m.group(1), text)
        local['__apply'] = lambda f, *a: Apply(f, *a)
        # Q(...) is a function named Q, unless symbols say otherwise:
        # SymPy's Q (of Q.positive(x)) cannot be applied.
        if 'Q' not in local and _Q_CALL.search(text):
            text = _Q_CALL.sub("__Q(", text)
            local['__Q'] = Function("Q")
        r = parse_expr(text, local_dict=local)
        if not self.pattern:
            self.note_vanished(text, r, local)
        return r

    def note_vanished (self, text, r, local):
        # A term where SymPy's evaluation removed a variable, e.g. x/x
        # is 1 (for the warning of a statement that is True).
        try:
            u = parse_expr(text, local_dict=dict(local), evaluate=False)
            lost = set(u.free_symbols) - set(r.free_symbols)
        except Exception:
            return
        if lost:
            self.evaluated.append("%s is %s" % (" ".join(text.split()), r))

    def is_set_vars_name (self, name, env):
        return name in self.set_vars

    def is_set_expr (self, tree, env, strict=False):
        """Whether the set expression tree needs the reading by
        membership: it has a set variable, {x | φ}, image, preimage,
        ∅, univ or a complement.  With strict (for =), a bare name
        must be a set variable."""
        if self.zf:
            return tree[0] != 'leaf' or not strict \
                or tree[1] in self.set_vars
        if tree[0] == 'leaf':
            return tree[1] in self.set_vars
        if tree[0] in ('builder', 'image', 'preimage', 'empty', 'univ',
                       'compl', 'repfun', 'pow', 'times', 'bigunion',
                       'biginter'):
            return True
        return any(self.is_set_expr(a, env) for a in tree[1:])

    def fresh_element (self, env, node=None):
        # A new bound variable for the elements (x, or x1, ... if x is
        # used).
        used = set(env) | set(self.symbols) | self.set_vars
        used |= set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', repr(node)))
        name, j = "x", 0
        while name in used:
            j += 1
            name = "x%d" % j
        z = Symbol(name)
        env2 = dict(env)
        env2[name] = z
        return z, env2

    def member (self, tree, x, env):
        """x ∈ tree as a formula."""
        if self.zf:
            return zf_mem(x, self.zf_term(tree, env))
        k = tree[0]
        if k in ('repfun', 'pow', 'times', 'bigunion', 'biginter'):
            raise FormulaSyntaxError(
                "%s is for the sets of facts.zf (symbols=ZF); here sets "
                "are predicates." % {'repfun': '{f(x). x ∈ A}',
                                     'pow': 'Pow(A)', 'times': 'A × B',
                                     'bigunion': '⋃F',
                                     'biginter': '⋂F'}[k])
        if k == 'union':
            return Or(self.member(tree[1], x, env),
                      self.member(tree[2], x, env))
        if k == 'inter':
            return And(self.member(tree[1], x, env),
                       self.member(tree[2], x, env))
        if k == 'diff':
            return And(self.member(tree[1], x, env),
                       neg(self.member(tree[2], x, env)))
        if k == 'compl':
            return neg(self.member(tree[1], x, env))
        if k == 'empty':
            return Bot
        if k == 'univ':
            return true
        if k == 'builder':
            var, dom, body = tree[1], tree[2], tree[3]
            d = Symbol(var)
            env2 = dict(env)
            env2[var] = d
            f = self.build(_Parser(body).parse(), env2)
            from .unif_tools import xreplace_avoiding
            f = xreplace_avoiding(f, {d: x})
            if dom is not None:
                f = And(self.member(dom, x, env), f)
            return f
        if k == 'image':
            # x ∈ f '' A is ∃y. y ∈ A ∧ f(y) = x.
            y, env2 = self.fresh_element(env, (tree, str(x)))
            fy = self.term("%s(%s)" % (tree[1], y.name), env2)
            return Exists(Lambda(y, And(self.member(tree[2], y, env2),
                                        Eq(fy, x))))
        if k == 'preimage':
            # x ∈ f ⁻¹' A is f(x) ∈ A.
            y, env2 = self.fresh_element(env, (tree, str(x)))
            fy = self.term("%s(%s)" % (tree[1], y.name), env2)
            return self.member(tree[2], fy.xreplace({y: x}), env)
        text = tree[1]
        if text in self.set_vars:
            head = env.get(text) or self.symbols.get(text) or Symbol(text)
            return PredApply(head, x)
        return Contains(x, self.set_term(text, env))

    def zf_args (self, text, env, places):
        """text with each argument that is a set expression of ZF
        replaced by a new name, bound in places to its term."""
        out, i = [], 0
        while i < len(text):
            c = text[i]
            if c == '(' and i > 0 and (text[i - 1].isalnum()
                                       or text[i - 1] == '_'):
                k = _closing(text, i)
                if k is None:
                    break
                parts = []
                for a in _split_top(text[i + 1:k]):
                    if _ZF_SET_TEXT.search(a) \
                       and _set_tree(a)[0] != 'leaf':
                        name = "__zf%d" % len(places)
                        places[name] = self.zf_term(_set_tree(a), env)
                        parts.append(name)
                    else:
                        parts.append(self.zf_args(a, env, places))
                out.append("(" + ",".join(parts) + ")")
                i = k + 1
                continue
            out.append(c)
            i += 1
        return "".join(out)

    def zf_term (self, tree, env):
        """A set expression as a term of ZF (facts.zf): Un(A, B),
        Collect(A, λx. φ), RepFun(A, λx. t), ..."""
        from .zf_terms import ZF_FUNCTIONS as Z, EMPTY
        k = tree[0]
        sub = lambda t: self.zf_term(t, env)
        if k in ('union', 'inter', 'diff', 'times'):
            f = {'union': 'Un', 'inter': 'Int', 'diff': 'Diff',
                 'times': 'Sigma'}[k]
            return Z[f](sub(tree[1]), sub(tree[2]))
        if k == 'pow':
            return Z['Powset'](sub(tree[1]))
        if k in ('bigunion', 'biginter'):
            return Z['Union_' if k == 'bigunion' else 'Inter_'](
                sub(tree[1]))
        if k == 'empty':
            return EMPTY
        if k == 'builder':
            var, dom, body = tree[1], tree[2], tree[3]
            if dom is None:
                raise FormulaSyntaxError(
                    "{%s | ...} is not a set in ZF: write {%s ∈ A | ...}"
                    % (var, var))
            d = Symbol(var)
            env2 = dict(env)
            env2[var] = d
            f = self.build(_Parser(body).parse(), env2)
            return Z['Collect'](sub(dom), Lambda(d, f))
        if k == 'repfun':
            t, var, dom = tree[1], tree[2], tree[3]
            d = Symbol(var)
            env2 = dict(env)
            env2[var] = d
            return Z['RepFun'](sub(dom), Lambda(d, self.term(t, env2)))
        if k == 'image':
            y, env2 = self.fresh_element(env, (tree,))
            fy = self.term("%s(%s)" % (tree[1], y.name), env2)
            return Z['RepFun'](sub(tree[2]), Lambda(y, fy))
        if k in ('compl', 'univ', 'preimage'):
            raise FormulaSyntaxError(
                "%s is not a set in ZF (there is no universal set): use "
                "A ∖ B, or {x ∈ A | f(x) ∈ B} for a preimage."
                % {'compl': 'Aᶜ', 'univ': 'univ',
                   'preimage': 'preimage(f, B)'}[k])
        return self.set_term(tree[1], env)

    def set_term (self, text, env):
        # {a, b, c} is FiniteSet(a, b, c) (and {} the empty set);
        # otherwise a term, e.g. Range(12).
        text = text.strip()
        if text.startswith('{') and text.endswith('}') \
           and _closing(text, 0) == len(text) - 1:
            parts = [p for p in _split_top(text[1:-1]) if p.strip()]
            return FiniteSet(*[self.term(p, env) for p in parts])
        return self.term(text, env)

    def build (self, node, env):
        t = node[0]
        if t in ('forall', 'exists'):
            props = _props(node[2])
            vs = [self.bound(v, v in props) for v in node[1]]
            env2 = dict(env)
            env2.update(zip(node[1], vs))
            body = self.build(node[2], env2)
            if t == 'forall':
                return ForAll(Lambda(tuple(vs), body))
            for v in reversed(vs):
                body = Exists(Lambda(v, body))
            return body
        if t == 'imp':
            return Implies(self.build(node[1], env), self.build(node[2], env))
        if t == 'iff':
            return Equivalent(self.build(node[1], env),
                              self.build(node[2], env))
        if t == 'and':
            return And(*[self.build(a, env) for a in node[1]])
        if t == 'or':
            return Or(*[self.build(a, env) for a in node[1]])
        if t == 'not':
            return neg(self.build(node[1], env))
        if t == 'frozen':
            return FrozenGoal(self.build(node[1], env))
        if t == 'bot':
            return Bot
        if t in ('eq', 'ne'):
            a, b = _set_tree(node[1]), _set_tree(node[2])
            if self.zf and (a[0] != 'leaf' or b[0] != 'leaf'
                            or _ZF_SYMPY_SET.search(node[1] + node[2])):
                from sympy import Set
                l, r = self.zf_term(a, env), self.zf_term(b, env)
                if isinstance(l, Set) or isinstance(r, Set):
                    raise FormulaSyntaxError(
                        "%s = %s: SymPy computes an equation with a set "
                        "of SymPy to False; write ⊆ both ways." % (l, r))
                e = Eq(l, r)
                return e if t == 'eq' else neg(e)
            if not self.zf and (self.is_set_expr(a, env, True)
                                or self.is_set_expr(b, env, True)):
                # A = B of sets is ∀x. x ∈ A ↔ x ∈ B (Set.ext).
                z, env2 = self.fresh_element(env, node)
                e = ForAll(Lambda(z, Equivalent(self.member(a, z, env2),
                                                self.member(b, z, env2))))
                return e if t == 'eq' else neg(e)
            l, r = self.term(node[1], env), self.term(node[2], env)
            e = _matrix_eq(l, r)
            if isinstance(e, BooleanAtom) and (
                    getattr(l, 'free_symbols', None)
                    or getattr(r, 'free_symbols', None)):
                self.evaluated.append("%s = %s is %s" % (l, r, e))
            # s ≠ t is ¬(s = t), as written with ¬.
            return e if t == 'eq' else neg(e)
        if t in ('in', 'notin'):
            tree = _set_tree(node[2])
            if self.is_set_expr(tree, env):
                lt = _set_tree(node[1]) if self.zf else ('leaf',)
                x = self.zf_term(lt, env) if lt[0] != 'leaf' \
                    else self.term(node[1], env)
                r = self.member(tree, x, env)
            else:
                r = Contains(self.term(node[1], env),
                             self.set_term(node[2], env))
            return r if t == 'in' else neg(r)
        if t == 'subset':
            a, b = _set_tree(node[1]), _set_tree(node[2])
            if self.zf:
                # A ⊆ B of ZF is subset(A, B) (subsetI, subsetD of
                # facts.zf; by_mem_unfold reads it as ∀x. x ∈ A → x ∈ B).
                from .zf_terms import SUBSET
                st = lambda u, txt: self.zf_term(u, env) \
                    if u[0] != 'leaf' else self.term(txt, env)
                return PredApply(SUBSET, st(a, node[1]), st(b, node[2]))
            # A ⊆ B is ∀x. x ∈ A → x ∈ B.
            z, env2 = self.fresh_element(env, node)
            return ForAll(Lambda(z, Implies(self.member(a, z, env2),
                                            self.member(b, z, env2))))
        if t == 'some':
            if not self.pattern:
                raise FormulaSyntaxError("…() is for patterns: %r" % node[1])
            ps = []
            for k, (raw, tree) in enumerate(zip(node[1], node[2])):
                if raw.strip() == "=":
                    ps.append(EqHead())
                    continue
                if tree is not None and tree[0] == 'prop' and tree[2]:
                    # A bare ?x is the term ?x if ?x is a term elsewhere,
                    # e.g. …(m(?x, _), ?x).
                    others = node[1][:k] + node[1][k + 1:]
                    if (tree[1], False) in self.wilds or any(
                            re.search(r'\?%s\b' % re.escape(tree[1]), o)
                            for o in others):
                        ps.append(self.term(raw, env))
                        continue
                if tree is not None and self.is_formula_node(tree, env):
                    ps.append(self.build(tree, env))
                else:
                    ps.append(self.term(raw, env))
            return SomewhereFormula(*ps)
        if t == 'sympy':
            local = dict(self.symbols)
            local.update(env)
            try:
                if self.pattern:
                    # _ and ?x in [_ >= 0], as in the other terms.
                    return sympify(self.term(node[1], env))
                # A function variable applied, e.g. [f(i) <= g(i)] in
                # ∀f g. ..., is Apply(f, i) as in the other terms.
                fvs = [k for k, v in local.items()
                       if isinstance(v, Symbol) and not isinstance(v, Wild)]
                if fvs and re.search(r'(?<![A-Za-z0-9_.])(%s)\s*\('
                                     % "|".join(re.escape(k) for k in fvs),
                                     node[1]):
                    return sympify(self.term(node[1], env))
                return sympify(parse_expr(node[1], local_dict=local))
            except TypeError:
                # SymPy does not compare a 1×1 matrix (x.T*M*x >= 0).
                msg = _matrix_inequality_error(node[1], local)
                if msg is None:
                    raise
                raise TypeError(msg) from None
        if t == 'prop':
            name, meta = node[1], node[2]
            if self.is_anon(name, meta):
                return self.fresh(True)
            if meta:
                return self.wild(name, True)
            if name not in env:
                w = self.family(name, True)
                if w is not None:
                    return w
            if name in env:
                return env[name]
            if name in self.symbols:
                return self.symbols[name]
            if name == 'False':
                return Bot              # not a proposition named False
            if name == 'True':
                return true
            return Symbol(name, boolean=True)
        if t == 'pred':
            name, meta, args = node[1], node[2], node[3]
            args = [self.term(a, env) for a in args if a.strip()]
            if self.is_anon(name, meta):
                return PredApply(self.fresh(False), *args)
            if meta:
                return PredApply(self.wild(name, False), *args)
            if name not in env and name in self.predicates:
                return self.predicates[name](*args)
            # A SymPy Boolean class in symbols, e.g. Contains or Ne.
            h = self.symbols.get(name)
            if name not in env and isinstance(h, type) \
               and issubclass(h, Boolean):
                return h(*args)
            # Contains(x, S) written in the text, as x ∈ S.
            if name == 'Contains' and name not in env \
               and name not in self.symbols and len(args) == 2:
                return Contains(*args)
            head = env.get(name) or self.symbols.get(name) or Symbol(name)
            return PredApply(head, *args)
        raise ValueError(node)


def parse_formula (text, symbols=None, predicates=None):
    """Parse a formula written in the logical notation.

    The notation is that of formula_str, with ASCII alternatives:

      * ∀x y. φ (ALL x y. φ), ∃x. φ (EX x. φ): binders extend as far
        to the right as possible;
      * φ ↔ ψ (<->), φ → ψ (->, right associative), φ ∨ ψ (|),
        φ ∧ ψ (&), ¬φ (~), ⊥ (Bot), in this order of precedence;
      * P(t, ...) is PredApply(P, t, ...), where the arguments are
        SymPy expressions; a bare name A is a proposition
        Symbol("A", boolean=True);
      * s = t is Eq(s, t) for SymPy expressions s and t;
      * ?x is a metavariable (Wild), ?P(x) is PredApply(Wild("P"), x),
        and ?f(x) in a term is Apply(Wild("f"), x);
      * [expr] is any SymPy expression, e.g. [x < 3];
      * x ∈ A of a set variable A is A(x), and x ∈ A ∪ B, A ∩ B, A ∖ B,
        Aᶜ, {y | φ}, image(f, A), preimage(f, A), ∅, univ, A ⊆ B and
        A = B of sets are read in membership (see facts.set_facts);
        x ∈ S of a set of SymPy is Contains(x, S);
      * *φ is FrozenGoal(φ), the goal of a proofstate.

    ¬φ is neg(φ) = Implies(φ, Bot), and ∃ is fol.Exists.  A bound
    variable is a Symbol, with boolean=True if it is used as a
    proposition.  symbols maps names to the objects to use for the
    names; a bound variable whose name is in symbols is that object,
    e.g. a MatrixSymbol.  predicates maps names to functions (e.g.
    SymPy Predicate's) to apply instead of PredApply; so does symbols
    for a SymPy Boolean class such as Contains or Ne.  Otherwise
    Contains(a, Range(12)) is a predicate variable named Contains.
    In a term, Q(t) is a function named Q (not SymPy's Q, which
    cannot be applied; [Q.positive(x)] is SymPy's).  Other names of
    SymPy, such as I, E, S and N, keep their meanings; give symbols,
    e.g. {"N": Function("N")}, for a function of yours.

    >>> from sympy_matrix_tools import formula_str
    >>> f = parse_formula("ALL x. P(x) -> (EX y. Q(f(x), y))")
    >>> f
    Q.ForAll(Lambda(x, Implies(PredApply(P, x), Q.Exists(Lambda(y, PredApply(Q, f(x), y))))))
    >>> formula_str(f)
    '∀x. P(x) → (∃y. Q(f(x), y))'
    >>> parse_formula(formula_str(f)) == f
    True
    >>> parse_formula("∀A. ¬¬A → A")
    Q.ForAll(Lambda(A, Implies(Implies(Implies(A, Bot), Bot), A)))
    """
    tree = _Parser(text).parse()
    symbols = _with_function_variables(text, symbols, predicates)
    b = _Builder(symbols, predicates)
    b.set_vars = set() if b.zf else _set_vars_of(tree) - _sympy_sets(symbols)
    f = b.build(tree, {})
    _last_evaluated[:] = b.evaluated
    from .unif_tools import self_applications
    sa = self_applications(f)
    if sa:
        raise FormulaSyntaxError(
            "%s: a variable applied to itself is not allowed (it would "
            "give Russell's paradox; smt has no types).  For sets of "
            "sets, use the sets of facts.zf (x ∈ x is a formula there)."
            % sa[0])
    from .strata import stratify_problem
    p = stratify_problem(f)
    if p is not None:
        raise FormulaSyntaxError(
            "the formula is not stratified: %s (a variable would be "
            "applied to itself through equations: Russell's paradox; smt "
            "has no types).  For sets of sets, use the sets of facts.zf."
            % p)
    return f


# Text that may have a set of SymPy.
_ZF_SYMPY_SET = re.compile(r'Interval|FiniteSet|S\.\w|Range\s*\(|'
                           r'EmptySet|Reals|Naturals|Integers')
# Text that may have a set expression of ZF.
_ZF_SET_TEXT = re.compile(r'[∪∩∖×⋃⋂∅]|\{|Pow\s*\(')


def zf_mem (x, a):
    # x ∈ a of ZF: Contains for a set of SymPy (its meaning in ZFA,
    # the numbers being atoms), mem(x, a) otherwise.
    from sympy import Set
    if isinstance(a, Set):
        return Contains(x, a)
    from .zf_terms import MEM
    return PredApply(MEM, x, a)


def _sympy_sets (symbols):
    # The names in symbols that are SymPy's sets (Interval, S.Reals).
    from sympy import Set
    return {k for k, v in (symbols or {}).items() if isinstance(v, Set)}


def _with_function_variables (text, symbols, predicates):
    """symbols with Symbol(name) for each free name of text that is
    both applied, T(a), and written bare, iterate(T, n, x): as when it
    is bound (∀T. ...), T(a) is then Apply(T, a), the same T as the
    bare one.  Before 0.68.0, T(a) was SymPy's function T, another
    thing than the Symbol T.  Names that SymPy knows (exp, Sum, ...)
    are left alone."""
    import sympy
    names = set(re.findall(r'(?<![\w.?])([A-Za-z_][A-Za-z0-9_]*)', text))
    add = {}
    from sympy.core.function import UndefinedFunction
    for n in names:
        if symbols and isinstance(symbols.get(n), UndefinedFunction) \
           and re.search(r'(?<![\w.?])%s\b(?!\s*\()' % re.escape(n), text):
            # T = Function("T") of symbols written bare, iterate(T, n, x):
            # SymPy refuses a function as an argument (since 0.71.1).
            raise FormulaSyntaxError(
                "%s is written bare (as an argument, e.g. iterate(%s, n, x)) "
                "but symbols has %s = Function(%r), which SymPy does not "
                "take as an argument.  For a function variable, leave %s "
                "out of symbols: a name both applied and bare is a "
                "function variable, %s(a) is Apply(%s, a)." % (
                    n, n, n, n, n, n, n))
        if (symbols and n in symbols) or (predicates and n in predicates) \
           or hasattr(sympy, n) or n in ('Bot', 'True', 'False', 'Q',
                                         'ALL', 'EX'):
            continue
        applied = re.search(r'(?<![\w.?])%s\s*\(' % re.escape(n), text)
        bare = re.search(r'(?<![\w.?])%s\b(?!\s*\()' % re.escape(n), text)
        if applied and bare:
            add[n] = Symbol(n)
    if not add:
        return symbols
    r = dict(symbols or {})
    r.update(add)
    return r


# The equations of the last parse_formula that SymPy computed to True
# or False (Theorem warns about them).
_last_evaluated = []


def _matrix_eq (l, r):
    """Eq(l, r), where 0 beside a matrix is the zero matrix of its shape
    (M = 0 is M = ZeroMatrix): SymPy makes an equation of a matrix and
    a scalar False, which would make the formula say nothing.  Other
    equations of a matrix and a scalar, or of matrices of different
    shapes, are an error."""
    from sympy import ZeroMatrix
    lm = bool(getattr(l, 'is_Matrix', False))
    rm = bool(getattr(r, 'is_Matrix', False))
    if lm != rm:
        m, z = (l, r) if lm else (r, l)
        if z == 0:
            zm = ZeroMatrix(*m.shape)
            return Eq(m, zm) if lm else Eq(zm, m)
        raise FormulaSyntaxError(
            "%s = %s is an equation of a matrix and a scalar, which SymPy "
            "makes False." % (l, r))
    if lm and rm:
        try:
            same = tuple(l.shape) == tuple(r.shape)
        except Exception:
            same = True
        if same is False:
            raise FormulaSyntaxError(
                "%s = %s: the shapes %s and %s differ." % (
                    l, r, tuple(l.shape), tuple(r.shape)))
    return Eq(l, r)


def written_premises (text, symbols=None):
    """The premises of the formula text (∀xs. H1 ∧ H2 → H3 → C) in
    the order written, each parsed with symbols (which must give the
    bound variables xs), or None if text has no premise.  SymPy sorts
    the arguments of And, so the statement does not keep the order.
    """
    tree = _Parser(text).parse()
    nodes = []
    while True:
        if tree[0] == 'forall':
            tree = tree[2]
        elif tree[0] == 'imp':
            stack = [tree[1]]
            while stack:
                a = stack.pop(0)
                if a[0] == 'and':
                    stack = list(a[1]) + stack
                else:
                    nodes.append(a)
            tree = tree[2]
        else:
            break
    if not nodes:
        return None
    b = _Builder(symbols, None)
    return [b.build(a, {}) for a in nodes]


# Patterns: index=, at= and asm= of the tactics of fol.

def _pattern_symbols (z):
    # The names in z for a pattern: symbols, functions (including
    # MatrixFunction's) and SymPy Boolean classes such as Contains.
    d = {}
    syms = sorted(z.atoms(Symbol, MatrixSymbol),
                  key=lambda a: (isinstance(a, Dummy), str(a)))
    for a in syms:
        if not isinstance(a, Wild):
            d.setdefault(a.name, a)
    for a in z.atoms(AppliedUndef):
        d.setdefault(a.func.__name__, a.func)
    for a in preorder_traversal(z):
        if isinstance(a, Boolean) and not isinstance(
                a, (And, Or, Implies, Not, Equivalent, Equality,
                    AppliedPredicate, Symbol, BooleanAtom)) \
           and not isinstance(a, PredApply):
            d.setdefault(type(a).__name__, type(a))
    return d


def _pattern_builder (z, symbols, matrix_wild=False):
    names = _pattern_symbols(z)
    names.update(symbols or {})
    b = _Builder(names, None, pattern=True)
    b.matrix_wild = matrix_wild
    for a in z.atoms(Symbol, MatrixSymbol):
        if not isinstance(a, Wild):
            b.families.setdefault(_base_name(a.name), []).append(a)
    return b


def _imp_parts (node):
    # A pattern tree as (premises, conclusion): P1 ∧ P2 → Q → C has
    # the premises P1, P2, Q.
    prems = []
    while node[0] == 'imp':
        l = node[1]
        prems.extend(l[1] if l[0] == 'and' else [l])
        node = node[2]
    return prems, node


_pattern_cache = {}


# ⊢ (or |-) in a pattern is the arrow of the subgoal: X ⊢ C, ⊢ C,
# X ⊢ and ∀x y. X ⊢ C.
_TURNSTILE = re.compile(r'⊢|\|-')
_LEADING_FORALL = re.compile(
    r'\s*(?:∀|\bALL\b|\bforall\b)[\sA-Za-z0-9_,]*\.')
_EDGE_IMP = re.compile(r'^\s*(→|->)|(→|(?<!<)->)\s*$')


def _parse_pattern (text):
    # A pattern with ⊢ is ('seq', names, premises, conclusion): names
    # the bound variables (or None), premises a list of trees and
    # conclusion a tree (or None for any).  Others are trees.
    tree = _pattern_cache.get(text)
    if tree is not None:
        return tree
    parts = _TURNSTILE.split(text)
    if len(parts) > 2:
        raise FormulaSyntaxError("%r: one ⊢ at most." % text)
    if len(parts) == 2:
        left, right = parts
        m = _LEADING_FORALL.match(left)
        pre = m.group(0) if m else ""
        left = left[len(pre):]
        names = _Parser(pre + " _").parse()[1] if pre else None
        prems = []
        if left.strip():
            t = _Parser(left).parse()
            prems = list(t[1]) if t[0] == 'and' else [t]
        concl = _Parser(right).parse() if right.strip() else None
        tree = ('seq', names, prems, concl)
    else:
        m = _LEADING_FORALL.match(text)
        body = text[len(m.group(0)):] if m else text
        if _EDGE_IMP.search(body):
            raise FormulaSyntaxError(
                "%r: the arrow of the subgoal is ⊢ (or |-): ⊢ C for the "
                "conclusion, X ⊢ for a premise." % text)
        tree = _Parser(text).parse()
    _pattern_cache[text] = tree
    return tree


def _unifiers (p, t, sigma, ws, restrict=None):
    try:
        for d in ho_unify(p, t, sigma):
            if set(d) <= ws and all(
                    d[w] in c for w, c in (restrict or {}).items()
                    if w in d):
                yield d
    except Exception:
        return


def _has_some (p):
    return p.has(*_SOMES)


def _subterms_bound (t, bound):
    # The subterms of t (preorder) with the variables bound around
    # them.
    yield t, bound
    if isinstance(t, Lambda):
        b = bound | frozenset(t.variables)
        yield from _subterms_bound(t.expr, b)
        return
    if t.is_Atom:
        return
    for a in t.args:
        yield from _subterms_bound(a, bound)


def _head_len (e):
    # The number of the arguments of the application e before those
    # it is applied to (the predicate or function, and the shape of a
    # MatApply), or None if e is not an application.
    if isinstance(e, MatApply):
        return 3
    if isinstance(e, Apply):
        return 1
    if isinstance(e, AppliedUndef):
        return 0
    return None


def _subterms_bound_path (t, bound, path=()):
    # _subterms_bound with the path of each subterm, and for an
    # equation its head (EqHead) at a place of its own.
    yield t, bound, path
    if isinstance(t, Equality):
        yield EqHead(), bound, path + (-1,)
    if isinstance(t, Lambda):
        b = bound | frozenset(t.variables)
        yield from _subterms_bound_path(t.expr, b, path + (1,))
        return
    if t.is_Atom:
        return
    for i, a in enumerate(t.args):
        yield from _subterms_bound_path(a, bound, path + (i,))


def _pm_apart (qs, places, used, sigma, ws, restrict):
    # The unifiers of the patterns qs with subterms among places at
    # distinct places: none of them inside another (or the same).
    if not qs:
        yield sigma
        return
    for u, b, path in places:
        # The head of an equation is only for = of …(=).
        if isinstance(u, EqHead) != isinstance(qs[0], EqHead):
            continue
        if any(path[:len(v)] == v or v[:len(path)] == path for v in used):
            continue
        for d in _pm(qs[0], u, sigma, ws, restrict, b):
            yield from _pm_apart(qs[1:], places, used + [path], d, ws,
                                 restrict)


def _scope_ok (d, bound):
    # A metavariable ?x (the same at each occurrence) may not take a
    # term with a variable bound inside the formula: it would leave
    # its scope.  _ and the names (each occurrence anew) may.
    if not bound:
        return True
    for w, v in d.items():
        if not str(w.name).startswith("_pat__") \
           and getattr(v, 'free_symbols', set()) & bound:
            return False
    return True


def _pm (p, t, sigma, ws, restrict, bound=frozenset()):
    # Yield the unifiers of the pattern p (which may have …()) with t.
    if isinstance(p, EqHead):
        if isinstance(t, EqHead):
            yield sigma
        return
    if not _has_some(p):
        found = False
        for d in _unifiers(p, t, sigma, ws, restrict):
            if _scope_ok(d, bound):
                found = True
                yield d
        if not found:
            # A product of matrices matches consecutive factors of a
            # longer product: X.T*_ in b.T*X.T*(y - X*bh).
            for u in _sub_products(p, t):
                for d in _unifiers(p, u, sigma, ws, restrict):
                    if _scope_ok(d, bound):
                        yield d
        return
    if isinstance(p, _SOMES):
        if len(p.args) == 1 and not isinstance(p.args[0], EqHead):
            q = p.args[0]
            for u, b in _subterms_bound(t, bound):
                yield from _pm(q, u, sigma, ws, restrict, b)
            return
        places = list(_subterms_bound_path(t, bound))
        yield from _pm_apart(list(p.args), places, [], sigma, ws,
                             restrict)
        return
    if isinstance(p, Lambda):
        if not isinstance(t, Lambda) \
           or len(p.variables) != len(t.variables):
            return
        q = p.expr.xreplace(dict(zip(p.variables, t.variables)))
        yield from _pm(q, t.expr, sigma, ws, restrict,
                       bound | frozenset(t.variables))
        return
    h = _head_len(p)
    if h is not None and p.func == t.func and len(p.args) == h + 1 \
       and isinstance(p.args[h], _SOMES) \
       and len(t.args) >= h:
        # Q(…(a)): the arguments of Q, however many, contain a (and
        # Q(…(a, b)) a and b at distinct places).
        for d in _pm_args(list(p.args[:h]), list(t.args[:h]), sigma, ws,
                          restrict, bound):
            places = [(u, b, (i,) + q) for i, a in enumerate(t.args[h:])
                      for u, b, q in _subterms_bound_path(a, bound)]
            yield from _pm_apart(list(p.args[h].args), places, [], d, ws,
                                 restrict)
        return
    if isinstance(p, MatMul) and isinstance(t, MatMul):
        # The factors in order, also as consecutive factors of a longer
        # product: (…(bh))*X.T*_ in b.T*X.T*(y - X*bh) + ...
        pc, pm = p.as_coeff_matrices()
        tc, tm = t.as_coeff_matrices()
        if pc == 1 and len(pm) <= len(tm):
            k = len(pm)
            for i in range(len(tm) - k + 1):
                yield from _pm_args(list(pm), list(tm[i:i + k]), sigma,
                                    ws, restrict, bound)
            return
    if p.func != t.func or len(p.args) != len(t.args):
        return
    if p.func in (Add, MatAdd, Mul, And, Or) and len(t.args) <= 5:
        orders = itertools.permutations(t.args)
    else:
        orders = [t.args]
    for ta in orders:
        yield from _pm_args(list(p.args), list(ta), sigma, ws, restrict,
                            bound)


def _sub_products (p, t):
    # The products of consecutive matrix factors of t (a MatMul) with
    # as many factors as the pattern p (a MatMul without a number),
    # other than t itself.
    from sympy import MatMul
    if not (isinstance(p, MatMul) and isinstance(t, MatMul)):
        return
    pc, pm = p.as_coeff_matrices()
    if pc != 1:
        return
    tc, tm = t.as_coeff_matrices()
    k = len(pm)
    if len(tm) <= k and tc == 1:
        return
    for i in range(len(tm) - k + 1):
        if tc == 1 and k == len(tm):
            continue
        try:
            yield MatMul(*tm[i:i + k])
        except Exception:
            continue


def _pm_args (ps, ts, sigma, ws, restrict, bound):
    if not ps:
        yield sigma
        return
    for d in _pm(ps[0], ts[0], sigma, ws, restrict, bound):
        yield from _pm_args(ps[1:], ts[1:], d, ws, restrict, bound)


def match_pattern (text, z, symbols=None):
    """Whether the formula z (a subgoal, or a premise of one) matches
    the pattern text, in the notation of parse_formula, where _ is
    any formula or term (each _ anew) and ?x is a metavariable (the
    same at each occurrence).  The names in the pattern are those of
    z (its symbols, functions and predicates; also symbols).  As the
    proofstate renames bound variables, a name x without a number at
    its end is any of the symbols x, x1, x11, ... of z (each
    occurrence anew, as _ is); x1 is x1 itself.

    …(p) (or ...(p)) is a formula or a term that contains an instance
    of p somewhere (context of Coq's Ltac); it may be nested, e.g.
    …(G(…(inv(_)))).  It looks also under binders, but a metavariable
    ?x may not take a term with a variable bound there.  …(p, q, ...)
    contains instances of all of them at distinct places (none inside
    another), with the same values for the metavariables; …(=) is
    the head of an equation, a place of its own beside its sides (as
    Q of Q(a)), so …(=, a) matches a = e.  An
    application whose only argument is …(), as Q(…(a)), is Q applied
    to arguments, however many, that contain a (Q(c, m(a)) too).

    z is taken as ∀vs. P1 ∧ ... ∧ Pn → C, whose arrow is written ⊢
    (or |-) in a pattern.  A pattern Q1 ∧ ... ∧ Qm ⊢ D matches if D
    matches C and Q1, ..., Qm match distinct premises among P1, ...,
    Pn (in any order; the others are ignored), with the same values for
    the metavariables; ⊢ D is about C alone, and Q1 ⊢ about the
    premises alone.  A pattern without ⊢ matches if it matches C, one
    of the premises, or (if it is an implication Q1 ∧ ... ∧ Qm → D)
    the subgoal as Q1 ∧ ... ∧ Qm ⊢ D.  A pattern that begins with ∀x
    y. names the bound variables vs of z (all of them, in order) x and
    y, e.g. ∀x y. ⊢ D.

    >>> from sympy_matrix_tools import parse_formula
    >>> z = parse_formula("∀a b. G(a) ∧ G(b) ∧ m(a, b) = e → b = inv(a)")
    >>> match_pattern("_ = inv(_)", z), match_pattern("_ = e", z)
    (True, True)
    >>> match_pattern("⊢ _ = inv(_)", z), match_pattern("|- _ = e", z)
    (True, False)
    >>> match_pattern("m(?x, ?y) = _ ∧ G(?y) ⊢", z)
    True
    >>> match_pattern("m(?x, ?y) = _ ∧ G(?x) ∧ G(?x) ⊢", z)
    False
    >>> w = parse_formula("(P(a) → Q(b)) → R(c)")
    >>> match_pattern("P(_) → _", w), match_pattern("P(_) ⊢", w)
    (True, False)
    >>> match_pattern("(P(_) → Q(_)) ⊢ R(_)", w)
    True
    >>> z = parse_formula("∀x1 x11. P(x1) ∧ Q(x11) → R(x1, x11)")
    >>> match_pattern("P(x) ∧ Q(x) → R(x, x)", z)
    True
    >>> match_pattern("P(x1) → R(x1, _)", z), match_pattern("P(x11) → _", z)
    (True, False)
    >>> z = parse_formula("∀a. G(a) → a = e ∨ P(inv(a))")
    >>> match_pattern("_ = _", z), match_pattern("…(_ = _)", z)
    (False, True)
    >>> match_pattern("…(P(…(inv(_))))", z), match_pattern("…(inv(e))", z)
    (True, False)
    >>> match_pattern("…(?x = e, P(inv(?x)))", z), match_pattern("…(e, e)", z)
    (True, False)
    """
    tree = _parse_pattern(text)
    err = None
    for mw in (False, True):
        # _ and ?x as scalars, or else as matrices (see _any_reading);
        # a reading that SymPy refuses is left out.
        try:
            if _match_tree(tree, z, symbols, mw):
                return True
            err = False
        except FormulaSyntaxError:
            if not mw:
                raise
        except (TypeError, ValueError, AttributeError,
                NotImplementedError) as e:
            if err is None:
                err = e
    if err:
        raise err
    return False


def _match_tree (tree, z, symbols, matrix_wild):
    from .logic_tools import get_syms_prems_concl
    b = _pattern_builder(z, symbols, matrix_wild=matrix_wild)
    vs, prems, concl = get_syms_prems_concl(z)
    env = {}

    def bind (names):
        if names is None:
            return True
        if len(names) != len(vs):
            return False
        env.update(zip(names, vs))
        return True
    if tree[0] == 'seq':
        if not bind(tree[1]):
            return False
        pnodes, cnode, whole = tree[2], tree[3], True
    else:
        if tree[0] == 'forall':
            if not bind(tree[1]):
                return False
            tree = tree[2]
        pnodes, cnode = _imp_parts(tree)
        whole = bool(pnodes)
    pps = [b.build(n, env) for n in pnodes]
    pc = b.build(cnode, env) if cnode is not None else None
    ws = set().union(*[p.atoms(Wild) for p in pps + [pc]
                       if p is not None])

    def go (k, sigma, used):
        if k == len(pps):
            return True
        for j, p in enumerate(prems):
            if j in used:
                continue
            for d in _pm(pps[k], p, sigma, ws, b.restrict):
                if go(k + 1, d, used | {j}):
                    return True
        return False
    if whole and len(pps) <= len(prems):
        # As the subgoal: its premises and its conclusion.
        if pc is None:
            if go(0, {}, frozenset()):
                return True
        else:
            for d in _pm(pc, concl, {}, ws, b.restrict):
                if go(0, d, frozenset()):
                    return True
    if tree[0] != 'seq':
        # Without ⊢: the conclusion or a premise (an implication too).
        pat = b.build(tree, env) if pnodes else pc
        ws2 = ws | pat.atoms(Wild)
        for p in [concl] + list(prems):
            if next(_pm(pat, p, {}, ws2, b.restrict), None) is not None:
                return True
    return False


def sequent_regions (text, z, symbols=None):
    """For a pattern text with ⊢ and a subgoal z (∀vs. P1 ∧ ... ∧ Pn
    → C): None if z does not match it (see match_pattern), or the
    numbers of the parts that its written sides choose, the regions of
    at=: k for a premise Pk that matches one of the premises of the
    pattern, and n for C if the pattern has a conclusion.  So "⊢ D" is
    C, "Q ⊢" the premises that match Q, and "Q ⊢ D" both.

    >>> from sympy_matrix_tools import parse_formula
    >>> z = parse_formula("(P(a) → Q(b)) ∧ S(c) → R(c)")
    >>> sequent_regions("⊢ _", z), sequent_regions("_ ⊢", z)
    ([2], [0, 1])
    >>> sequent_regions("(P(_) → _) ⊢ R(_)", z), sequent_regions("⊢ P(_)", z)
    ([1, 2], None)
    """
    from .logic_tools import get_syms_prems_concl
    tree = _parse_pattern(text)
    if tree[0] != 'seq':
        raise FormulaSyntaxError("%r has no ⊢." % text)
    if not match_pattern(text, z, symbols):
        return None
    b = _pattern_builder(z, symbols)
    vs, prems, concl = get_syms_prems_concl(z)
    env = dict(zip(tree[1], vs)) if tree[1] is not None else {}
    pps = [b.build(n, env) for n in tree[2]]
    l = []
    for k, p in enumerate(prems):
        for pp in pps:
            if next(_pm(pp, p, {}, set(pp.atoms(Wild)), b.restrict),
                    None) is not None:
                l.append(k)
                break
    if tree[3] is not None:
        l.append(len(prems))
    return l


def term_pattern (text, z, symbols=None):
    """The term pattern text (e.g. "F(_ + 3)") with the names of the
    formula z, where _ is any term; a term with Wild's.  A name x
    without a number at its end is a Wild if z has x1, x11, ...; see
    term_matcher.

    >>> from sympy_matrix_tools import parse_formula
    >>> z = parse_formula("∀k. F(k + 3) = F(k + 2) + F(k + 1)")
    >>> term_pattern("F(_ + 3)", z)
    F(_pat__1_ + 3)
    """
    return _pattern_builder(z, symbols).term(text, {})


def region_matcher (text, z, symbols=None):
    """The predicate "a subterm or a subformula matches the pattern
    text", for the regions of at= in the formula z: a formula pattern
    (e.g. "P(_)", "P(_) → _", "_ = e", "…(P(_))") matches a subformula
    of that form, and a term pattern (e.g. "F(k + 2)") is as in
    term_matcher.

    >>> from sympy_matrix_tools import parse_formula
    >>> z = parse_formula("P(f(a)) → Q(f(b))")
    >>> f = region_matcher("P(_)", z)
    >>> [f(u) for u in (z, z.args[0], z.args[1])]
    [False, True, False]
    """
    if _TURNSTILE.search(text):
        raise FormulaSyntaxError(
            "at=%r: ⊢ is the arrow of the subgoal; only the outer "
            "pattern of at= may have it." % text)
    m = _LEADING_FORALL.match(text)
    if _EDGE_IMP.search(text[len(m.group(0)):] if m else text):
        _parse_pattern(text)        # FormulaSyntaxError
    b = _pattern_builder(z, symbols)
    try:
        tree = _parse_pattern(text)
        formula = b.is_formula_node(tree, {})
    except FormulaSyntaxError:
        formula = False
    if not formula:
        return term_matcher(text, z, symbols)
    return _any_reading(lambda b: b.build(tree, {}), z, symbols)


def _any_reading (make, z, symbols):
    # The predicate "u matches the pattern made by make(builder)" with
    # _ and ?x read as scalars, or else as matrices of any shape (so
    # that Trace(_) and X.T*_ work with matrices).  A reading that
    # SymPy refuses (e.g. Trace of a scalar) is left out.
    pats = []
    for mw in (False, True):
        b = _pattern_builder(z, symbols, matrix_wild=mw)
        try:
            pat = make(b)
        except FormulaSyntaxError:
            if not mw:
                raise
            continue
        except (TypeError, ValueError, AttributeError,
                NotImplementedError) as e:
            err = e
            continue
        if not pat.atoms(Wild) and pats:
            continue            # the same pattern, without _ or ?x
        pats.append((pat, pat.atoms(Wild), b.restrict))
    if not pats:
        raise err
    def pred (u):
        return any(u == pat or next(_pm(pat, u, {}, ws, r), None)
                   is not None for pat, ws, r in pats)
    return pred


def term_matcher (text, z, symbols=None):
    """The predicate "a term matches the term pattern text" (as in
    match_pattern, with the names of the formula z).

    >>> from sympy import Symbol, Function
    >>> from sympy_matrix_tools import parse_formula
    >>> z = parse_formula("∀k1. F(k1 + 3) = F(k1 + 2) + F(k1 + 1)")
    >>> k1, F = Symbol("k1"), Function("F")
    >>> f = term_matcher("F(k + 2)", z)
    >>> f(F(k1 + 2)), f(F(Symbol("j") + 2))
    (True, False)
    """
    return _any_reading(lambda b: b.term(text, {}), z, symbols)
