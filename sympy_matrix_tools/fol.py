# -*- coding: utf-8 -*-
"""First-order logic on the minimal core of logic_tools.

The core of logic_tools has only ForAll, Implies and And (as the
meta-level of Isabelle).  Here the other connectives are defined
impredicatively as in higher-order logic:

  Exists(Lambda(x, P(x)))  ==  ForAll R. (ForAll x. P(x) -> R) -> R
  A | B                    ==  ForAll R. (A -> R) & (B -> R) -> R
  Bot                      ==  ForAll R. R
  neg(A)                   ==  A -> Bot

Each definition is given as a pair of axioms (fold and unfold).  The
classical logic is given by the axiom ccontr: ((A -> Bot) -> Bot) ->
A.  The other rules are theorems proved from them.

SymPy's own false and Not are not used for Bot and neg, because SymPy
evaluates Implies(A, false) to ~A at once.  SymPy's Or is used for
disjunction; its automatic simplification (commutativity etc.) is
classically sound.

Predicates are Symbol's applied by PredApply; use PredApply(P, x, y)
for a binary predicate.

Theorem's are proved by tactics: by_auto (proof search), by_rule,
by_rewrite (by an equation), by_cas (a computation of SymPy) and
by_steps, or forward by a structured Proof (have ... show).  The
statements may be about matrices, and Derivation.theorem turns the
facts of a derivation ledger into Theorem's.  explain() shows what a
theorem rests on.  See docs/fol.md.
"""
__version__ = '0.79.0' # Time-stamp: <2026-12-26T08:43:36Z>

import itertools
import re
import warnings
from sympy import Symbol, Lambda, Implies, And, Or, Predicate, \
    MatrixSymbol, Wild, Dummy, sympify, Not, Equivalent, Eq, S, Equality, \
    Basic, Tuple
from sympy.assumptions.assume import AppliedPredicate
from sympy.core.function import AppliedUndef, UndefinedFunction
from sympy import preorder_traversal
from .apply import PredApply, Apply, MatApply
from .matrix_symbol import fix_Basic_MatrixSymbol_about_dummy, reshape, \
    occurring_symbols
from .unif_tools import rename_bound_symbols_uniquely, renamed_symbol
from .logic_tools import ForAll, is_ForAll, make_proofstate, \
    melt_theorem, auto, and_implication_normal_form, formula_str, \
    get_forall_symbols, get_syms_prems_concl, resolve_implications, \
    iter_resolve_implications, iter_remove_trivial_assumptions, \
    rewrite_goal, rewrite_goal_by_assumption, cas_goal, \
    _split_concl, _map_terms, is_symbol_boolean, collapsed, _term_str, \
    _SUBST_ERRORS, FrozenGoal, get_prems_index, separate_cond_num, \
    formula_match, pattern_cond, proofstate_str, at_by_shape, at_subgoal, \
    iter_linear_equations, _premise_index, split_goals, \
    fact_kinds, with_facts, takes, kind, \
    eresolve_implications
from .hounif import eval_matrix_ops, ho_unify
from .unif_tools import construct_term, xreplace_avoiding
from sympy import Contains, FiniteSet, Range, MatrixBase, MatrixExpr, \
    ImmutableMatrix, Integer
from sympy.logic.boolalg import Boolean, true, false
from sympy.core.relational import Relational, LessThan, GreaterThan, \
    StrictGreaterThan, StrictLessThan, Unequality
from .kinds import is_quantifier
from sympy.parsing.sympy_parser import parse_expr
from .linarith import relation_hyps, linarith_refute, certificate_str
from .kinds import guards


# Formulas that bind matrices (e.g. ForAll M. psd(M)) need MatrixDummy
# in the canonical forms of SymPy.
fix_Basic_MatrixSymbol_about_dummy()


Exists = Predicate("Exists")
Bot = Symbol("Bot", boolean=True)


def neg (a):
    """Negation as an abbreviation: neg(A) = Implies(A, Bot)."""
    return Implies(a, Bot)


_x = Symbol("x")
_y = Symbol("y")
_P = Symbol("P")
_A = Symbol("A", boolean=True)
_B = Symbol("B", boolean=True)
_C = Symbol("C", boolean=True)
_R = Symbol("R", boolean=True)


def _ex (P, v=_y):
    return Exists(Lambda(v, PredApply(P, v)))


def _shape_symbols (exprs):
    # The symbols in the dimensions of matrices, and the predicates and
    # functions applied by PredApply and Apply.
    s = set()
    for e in exprs:
        for m in preorder_traversal(e):
            if getattr(m, 'is_Matrix', False) and hasattr(m, 'shape'):
                for d in m.shape:
                    s |= sympify(d).free_symbols
            if isinstance(m, Apply):
                s.add(m.function)
    return s


def _variables (exprs, exclude=()):
    # Free Symbol's and MatrixSymbol's, without dimensions, predicates,
    # Wild's and Dummy's, sorted by name.
    exclude = set(exclude) | _shape_symbols(exprs)
    vs = set()
    for e in exprs:
        vs |= {v for v in e.free_symbols | e.atoms(MatrixSymbol)
               if isinstance(v, (Symbol, MatrixSymbol))
               and not isinstance(v, (Wild, Dummy))
               and v not in exclude and v in e.free_symbols}
    return sorted(vs, key=lambda v: str(v.name))


def _base_name (name):
    m = re.match(r'(.*[^0-9])?([0-9]+)$', name)
    return (m.group(1) or "") if m else name


def _outer_variables (statement):
    # The outer bound variables of a statement before
    # and_implication_normal_form, in its order (sorted by name).
    vs, parts, z = [], [], statement
    while True:
        if isinstance(z, Implies):
            parts.extend(z.args[:-1])
            z = z.args[-1]
        elif is_ForAll(z) and len(z.arguments) == 1 \
             and isinstance(z.arguments[0], Lambda):
            vs.extend(z.arguments[0].signature)
            z = z.arguments[0].expr
        else:
            break
    parts.append(z)
    free = set().union(*[sympify(a).free_symbols for a in parts])
    return sorted([v for v in vs if v in free], key=lambda v: v.name)


def _display_statement (statement, normal):
    # The normal form renames the bound variables, e.g. s2 to s (the
    # digits are dropped so that the forms can be compared).  Give the
    # outer ones their names back for printing and instance().
    orig = _outer_variables(statement)
    vs, body = get_forall_symbols(normal)
    if len(orig) != len(vs) or len({v.name for v in orig}) != len(orig):
        return normal
    d = {}
    for o, v in zip(orig, vs):
        if o.name == v.name:
            continue
        if _base_name(o.name) != _base_name(v.name):
            return normal
        d[v] = o.name
    if not d:
        return normal
    others = {a.name for a in normal.atoms(Symbol, MatrixSymbol)
              if a not in d}
    if others & set(d.values()):
        return normal
    return normal.xreplace({v: renamed_symbol(v, n) for v, n in d.items()})


def _no_turnstile (text):
    # A statement (of a Theorem or a Proof) is a proposition, written
    # with →; ⊢ (|-) is the arrow of a subgoal, for have and patterns.
    from .logic_parser import _TURNSTILE
    if _TURNSTILE.search(text):
        raise ValueError(
            "%r: a statement is written with →; ⊢ (|-) is the arrow of "
            "a subgoal (for Proof.have and patterns)." % text)


def _goal_str (g):
    # A subgoal, with ⊢ for its arrow.
    return formula_str(g, turnstile=True)


class ProofError (ValueError):
    """A proof that failed or is not finished (see Theorem.verify).
    theorem is the name of the theorem, step the number of the step in
    by_steps ("3", or "2.1" inside a nested by_steps; "" if the proof
    is one tactic), tactic its description, and proofstate the
    proofstate before the failed tactic, or the one that remains."""

    def __init__ (self, msg, theorem=None, step=None, tactic=None,
                  proofstate=None):
        super().__init__(msg)
        self.theorem = theorem
        self.step = step
        self.tactic = tactic
        self.proofstate = proofstate


def _run_steps (tactic, z, path, verbose, last):
    # Apply tactic to z, stepping into by_steps (for the place where a
    # proof stops): (the proofstate, None), or (None, (path, tactic,
    # the proofstate before it)) if it fails.
    steps = getattr(tactic, 'steps', None)
    if steps is not None:
        for i, t in enumerate(steps):
            if not get_syms_prems_concl(z)[1]:
                # Proved already, e.g. by SymPy's evaluation after a
                # rewrite: the rest of the steps are not needed.
                if verbose:
                    print("%s: not needed (no subgoals remain)"
                          % _step_name(path + (i + 1,), t))
                continue
            y, stuck = _run_steps(t, z, path + (i + 1,), verbose, last)
            if y is None:
                return None, stuck
            z = y
        return z, None
    _failure[0] = None
    y = tactic(z)
    if y is not None:
        # Whatever the tactic did, its result must be stratified (no
        # x(x), also through an instance or a rewriting; since 0.72.0).
        from . import strata as _st
        if _st.current:
            # With the statement, the theorems used and the steps
            # before (since 0.73.0).
            s_ = _st.current[-1]
            for u in _used_now:
                s_.merge(u.strata_summary())
            s_.add(y)
            sp_ = s_.problem()
        else:
            sp_ = _st.stratify_problem(y)
        if sp_ is not None:
            _failure[0] = "%s made a formula that is not stratified: %s " \
                "(a variable applied to itself, Russell's paradox)." % (
                    getattr(tactic, 'desc', '?'), sp_)
            y = None
    if y is not None and collapsed(z, y):
        _failure[0] = "%s made a subgoal False." % getattr(tactic, 'desc',
                                                          '?')
        y = None
    if y is None:
        return None, (path, tactic, z)
    last[0] = (path, tactic)
    if verbose:
        print(_step_name(path, tactic))
        if get_syms_prems_concl(y)[1]:
            print(_indent(proofstate_str(y, turnstile=True)))
            gn = goal_names(y)
            if gn:
                print(_indent("goal names: " + ", ".join(
                    "%s → %s" % (a, ", ".join(str(i) for i in l) or "none")
                    for a, l in gn.items())))
        else:
            print("  no subgoals remain")
    return y, None


def _step_name (path, tactic):
    desc = getattr(tactic, 'desc', '?')
    if not path:
        return desc
    return "step %s, %s" % (".".join(str(i) for i in path), desc)


def _indent (text):
    return "\n".join("  " + l for l in text.split("\n"))


def _check_bound_shapes (name, statement):
    """ValueError if a bound variable is in the shape of a matrix that
    is not bound inside its scope, e.g. ∀k. P(M) with a free M of shape
    (k + 1)×(k + 1): M would not follow k when k is renamed or
    instantiated.  A matrix bound there, as in ∀k M. ... or ∀k. (∀M.
    ...), has a dependent shape, which follows k (since 0.37.0)."""
    for lam in preorder_traversal(statement):
        if not isinstance(lam, Lambda):
            continue
        sig = set(lam.signature)
        bound = {v for l2 in preorder_traversal(lam)
                 if isinstance(l2, Lambda) for v in l2.signature}
        for m in lam.atoms(MatrixSymbol):
            vs = sig & Tuple(*m.shape).free_symbols
            if vs and m not in bound:
                v = sorted(vs, key=str)[0]
                raise ValueError(
                    "%s: the bound variable %s is in the shape of the "
                    "matrix %s %s, which is not bound with it: write "
                    "∀%s %s. ... (or bind %s inside), so that its shape "
                    "follows %s." % (name, v, m.name, tuple(m.shape), v,
                                     m.name, m.name, v))


class Theorem:
    """A named statement with its proof.

    statement is a formula, or a string in the logical notation (see
    logic_parser.parse_formula, to which symbols is given).  proof is
    a function (a tactic such as by_auto) that takes the initial
    proofstate and returns a proofstate with no subgoals.  An axiom
    has no proof.

    kind is "axiom", "theorem", "instance" (made by instance()) or
    "ledger" (a fact of a Derivation, made by Derivation.theorem()).
    uses are the theorems that the proof uses; they are taken from the
    tactic.  dependencies() and explain() show what a theorem rests
    on.

    The statement is kept as written (given, and source if it is a
    string), which is printed, and in
    a normal form (statement, by and_implication_normal_form), which
    is proved and used by the tactics.  display is the normal form
    with the names of the outer variables given by the user; it is
    used by variables(), instance() and cas().  explain() shows the
    normal form if it is printed differently.

    cite is the source of an axiom, a string that explain() shows and
    nothing checks (e.g. "Mathlib: le_trans"), or a Theorem, e.g. an
    entry of a fact pack, that this one states in its own words and
    names (since 0.77.0; same_as= in 0.76.0).  Then the statement is
    proved from the cited one, by by_auto or the given proof, and
    rests on it, so it is no new axiom; and the cited one is proved
    from it, by
    by_auto or by converse(mine), a function from this statement (as
    an axiom) to a tactic.  Both are done at once, and ProofError is
    raised if one fails.

    >>> contra = Theorem("contra", "(A → B) → (¬B → ¬A)", by_auto())
    >>> contra
    theorem contra: (A → B) → (¬B → ¬A)
    >>> contra.verify()
    True
    >>> print(contra.explain())
    theorem contra: (A → B) → (¬B → ¬A)
      normal form: ¬(A ∧ (A → B) ∧ ¬B)
      proof: auto()
      verified: yes
    """

    def __init__ (self, name, statement, proof=None, axiom=False,
                  symbols=None, kind=None, uses=(), assume=None,
                  cite=None, converse=None):
        # The Theorem that this one restates, or None.
        self.restates = None
        if cite is not None and not isinstance(cite, (str, Theorem)):
            raise TypeError("%s: cite= is a string (a source) or a "
                            "Theorem (e.g. nats.nat_induct), not %r."
                            % (name, cite))
        if isinstance(cite, Theorem):
            lib = self.restates = cite
            if axiom or kind not in (None, "theorem"):
                raise ValueError(
                    "%s: with cite=%s, a Theorem, this is a theorem that "
                    "is checked against it; leave out axiom=True (or "
                    "give the source as a string)."
                    % (name, _pack_name(lib)))
            given = proof is not None
            if not given:
                proof = _same_proof(lib)
            cite = lib.cite
        elif converse is not None:
            raise ValueError("%s: converse= is for a Theorem as cite=." % name)
        # The string as written (with the spaces normalized), which is
        # printed: SymPy sorts the arguments of And and Or.
        self.source = None
        # Where an axiom comes from (e.g. "Mathlib: Real.exp_pos"), for
        # explain(); see the fact packs (sympy_matrix_tools.facts).
        self.cite = cite
        self._symbols = symbols
        evaluated = []
        if isinstance(statement, str):
            # e.g. "∀x. P(x) → (∃y. P(y))"; see parse_formula.
            from .logic_parser import parse_formula, _last_evaluated
            _no_turnstile(statement)
            self.source = " ".join(statement.split())
            from .logic_parser import FormulaSyntaxError
            try:
                statement = parse_formula(statement, symbols=symbols)
            except FormulaSyntaxError as e:
                raise FormulaSyntaxError("%s: %s" % (name, e)) from None
            evaluated = list(_last_evaluated)
        self.name = name
        _check_bound_shapes(name, statement)
        # The statement as written, for printing.
        self.given = statement
        from .strata import check_stratified
        check_stratified(statement, "the statement of %s" % name)
        self.statement = and_implication_normal_form(statement)
        # The statement with the names of the outer variables given by
        # the user (self.statement may rename s2 to s).
        self.display = _display_statement(statement, self.statement)
        self.proof = proof
        self.axiom = axiom or kind == "axiom"
        self.kind = kind or ("axiom" if axiom else "theorem")
        self.uses = list(uses) + [u for u in getattr(proof, 'uses', ())
                                  if isinstance(u, Theorem)]
        self.verified = self.axiom
        self.ledger = None      # (Derivation, fact name) for "ledger"
        # The names of the premises for the tactics (h1, h2, ... in the
        # order written, or assume), as in a Proof.
        self._names = {}
        if self.kind == "theorem":
            self._names = self._premise_names(statement, symbols, assume)
        if self.kind == "axiom":
            # SymPy computes some equations, e.g. P(0) = 5 for a
            # matrix P(0), or det(A*B) = det(A)*det(B).
            if self.statement == False:
                raise ValueError(
                    "%s: the axiom is False as SymPy computes it (%s); "
                    "check the shapes of matrices and the scalars, or "
                    "write it with unevaluated forms (e.g. Determinant "
                    "for det)." % (name, formula_str(self.given)))
            if self.statement == True:
                warnings.warn(
                    "%s: the axiom is True as SymPy computes it, so it "
                    "says nothing (e.g. det is computed; use Determinant "
                    "to keep the form)." % name, stacklevel=2)
        elif self.kind == "theorem" and self.statement == True:
            # E.g. a premise that SymPy made False, which makes the
            # statement True whatever the conclusion, x/x = 1, or A → A
            # (SymPy's logic).
            why = " (%s)" % ", ".join(evaluated) if evaluated else ""
            warnings.warn(
                "%s: the statement is True as SymPy computes it%s, "
                "so its proof shows nothing." % (name, why),
                stacklevel=_user_stacklevel())
        if self.restates is not None:
            self._check_same(converse, given)

    def _check_same (self, converse, given):
        # That self and the cited theorem follow from each other.  The converse
        # is only a check: nothing of it goes to uses.
        lib = self.restates
        def tried (th):
            try:
                return th.verify(), None
            except ValueError as e:
                return False, e
        ok, why = tried(self)
        if converse is None:
            tac = _same_proof(self.statement)
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                tac = converse(Theorem(self.name, self.given, axiom=True))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            back = Theorem(lib.name, lib.given, tac)
        if self.statement == True and lib.statement != True:
            bok, bwhy = False, None
        else:
            bok, bwhy = tried(back)
        deps = back.dependencies()
        if any(u is lib or u.restates is lib for u in deps):
            raise ValueError("%s: the proof of converse= uses %s itself."
                             % (self.name, lib.name))
        self._converse_uses = [
            u.name for u in deps if u.kind in ("axiom", "ledger")
            and not (u.name == self.name and u.given == self.given)]
        if ok and bok:
            return
        lines = ["%s: could not be shown to be the same as %s."
                 % (self.name, _pack_name(lib))]
        a, b = _bound_kinds(self.statement), _bound_kinds(lib.statement)
        if a != b:
            lines.append(
                "  The variables differ in kind: %s here, %s in %s (give "
                "them the same assumptions by symbols=)." % (
                    ", ".join(a) or "no assumptions",
                    ", ".join(b) or "no assumptions", _pack_name(lib)))
        ln = _pack_name(lib)
        if bok:
            lines.append("  This was not proved from %s, only the converse: "
                         "it may say more (is a premise missing?)." % ln)
        elif ok:
            lines.append("  This was proved from %s, but not the converse: "
                         "it may say less (is a premise too many?)." % ln)
        else:
            lines.append("  Neither was proved from the other: another "
                         "statement, or auto does not find the proofs "
                         "(give them by proof= and converse=).")
        lines.append("  here: %s" % (self.source
                                     or formula_str(self.given)))
        lines.append("  %s: %s" % (ln, lib.source
                                   or formula_str(lib.given)))
        # The failure of a proof that the user gave.
        if why is not None and given:
            lines.append("  proof=: %s" % why)
        if bwhy is not None and converse is not None:
            lines.append("  converse=: %s" % bwhy)
        raise ProofError("\n".join(lines), self.name, "", "cite", None)

    def _premise_names (self, statement, symbols, assume):
        fixed, prems, concl = _peel(statement)
        if self.source is not None:
            syms = dict(symbols or {})
            for v in fixed:
                syms[str(v.name)] = v
            prems = _written_order(prems, self.source, syms)
        if assume is not None:
            if len(assume) != len(prems):
                raise ValueError("%s: the statement has %d assumptions."
                                 % (self.name, len(prems)))
            names = list(assume)
        else:
            names = ["h%d" % (i + 1) for i in range(len(prems))]
        return {a: [(p, tuple(fixed))] for a, p in zip(names, prems)}

    def premise_names (self):
        """The names of the premises (h1, h2, ... in the order written,
        or those of assume) and the premises, which tactics such as
        by_rewrite_asm("h1") and by_have(..., using=["h1"]) use."""
        return {a: l[0][0] for a, l in self._names.items()}

    def verify (self, verbose=False):
        """Run the proof (once) and check that it proves the
        statement.  The theorems used are verified first.  Raise
        ProofError (a ValueError) if the proof fails or is not
        finished, with the step where it stopped (in by_steps) and the
        proofstate there.  With verbose=True, print each step and the
        proofstate after it (and run the proof even if it is verified
        already), for finding a proof by hand."""
        if self.verified and not (verbose and self.proof is not None
                                  and self.kind == "theorem"):
            return True
        for u in self.uses:
            u.verify()
        if self.kind == "instance":
            self.verified = True
            return True
        if self.kind == "ledger":
            d, name = self.ledger
            ok, msg = d._fact_status(name)
            if not ok:
                raise ValueError("%s: %s" % (self.name, msg))
            self.verified = True
            return True
        _failure[0] = None
        del _notes[:]
        del _used_now[:]
        if self.statement == True and self.kind == "theorem":
            # SymPy computes the statement to True (warned when it was
            # made): nothing is left to prove, whatever the proof.
            self.notes = ["SymPy computes the statement to True; the "
                          "proof was not run"]
            self.verified = True
            return True
        z0 = make_proofstate(self.statement)
        if verbose:
            print("%s: %s" % (self.name, formula_str(self.statement)))
            print(_indent(proofstate_str(z0, turnstile=True)))
        # The levels of the statement and the theorems used, to which
        # each step adds its proofstate (strata; since 0.73.0).
        from . import strata as _st
        st = _st.Strata().add(self.statement)
        for u in self.uses:
            st.merge(u.strata_summary())
        sp_ = st.problem()
        if sp_ is not None:
            raise ProofError(_st._message(
                "%s, with the theorems it uses," % self.name, sp_),
                self.name, "", "statement", z0)
        last = [None]
        _named.append({a: list(l) for a, l in self._names.items()})
        _symbols_now.append(self._symbols or {})
        _goals.append(_new_goal_state())
        _st.current.append(st)
        try:
            z, stuck = _run_steps(self.proof, z0, (), verbose, last)
        finally:
            _named.pop()
            _symbols_now.pop()
            _goals.pop()
            _st.current.pop()
        self._strata = st.summary()
        if z is None:
            path, t, before = stuck
            why = " " + _failure[0] if _failure[0] else ""
            step = ".".join(str(i) for i in path)
            at = " at %s" % _step_name(path, t)
            # The proofstate before a step of by_steps (before the
            # whole proof, it is only the statement).
            ps = "\nThe proofstate before it:\n%s" % proofstate_str(
                before, turnstile=True) \
                if path else ""
            if not path and getattr(self, 'lemma_of', None):
                # A hypothesis of instance(given=...) or a bridge of
                # cut: show what it had to prove.
                ps = "\nThe goal:\n%s" % proofstate_str(before,
                                                        turnstile=True)
            raise ProofError(
                "%s: the proof failed%s.%s%s" % (self.name, at, why, ps),
                self.name, step, getattr(t, 'desc', '?'), before)
        if get_syms_prems_concl(z)[1]:
            n = len(get_syms_prems_concl(z)[1])
            path, t = last[0]
            raise ProofError(
                "%s: the proof is not finished; %d subgoal%s remain%s "
                "after %s:\n%s"
                % (self.name, n, "s" if n > 1 else "",
                   "" if n > 1 else "s", _step_name(path, t),
                   proofstate_str(z, turnstile=True)),
                self.name, ".".join(str(i) for i in path),
                getattr(t, 'desc', '?'), z)
        z = melt_theorem(z)
        if not _is_statement(z, self.statement):
            raise ValueError("%s: the proof proved %s." % (self.name, z))
        self.notes = list(dict.fromkeys(_notes))
        # The theorems that the tactics chose while proving (e.g. the
        # simp rules of the fact packs that rewrote).
        for u in _used_now:
            if not any(u is v for v in self.uses):
                self.uses.append(u)
        self.verified = True
        if _st.current:
            # A lemma proved inside another proof (by_have, given=):
            # its levels go to that proof.
            _st.current[-1].merge(self._strata)
        return True

    def strata_summary (self):
        """The levels that this theorem puts on the constants (free
        symbols, undefined functions): from its statement, the
        theorems it uses, and its proof once verified (see
        sympy_matrix_tools.strata)."""
        s = getattr(self, '_strata', None)
        if s is not None:
            return s
        from . import strata as _st
        st = _st.Strata().add(self.statement)
        self._strata = st.summary()     # against cycles of uses
        for u in self.uses:
            st.merge(u.strata_summary())
        self._strata = st.summary()
        return self._strata

    def is_verified (self):
        """Whether the theorem is verified, without running a proof.
        An instance (also of discharge or cut) is verified when the
        theorems it is made from are."""
        if not self.verified and self.kind == "instance" and self.uses \
           and all(u.is_verified() for u in self.uses):
            self.verified = True
        return self.verified

    def variables (self):
        """The outer bound variables of the statement."""
        return get_forall_symbols(self.display)[0]

    def instance (self, name=None, over=None, given=None, **subs):
        """The instance where the bound variables named by the keys
        of subs are replaced by the values (forall elimination).

        given discharges the hypotheses that remain after the values
        are put in (those that SymPy does not compute to True), by
        modus ponens: the result is the theorem of the conclusion
        alone.  The hypotheses are those of a theorem made by
        discharge(), or else the premises of the outermost → (∀xs. H1
        ∧ H2 → C).  given is a dict from the hypotheses to a theorem
        that gives the hypothesis (its statement, or one from which
        by_auto derives it) or a tactic that proves it on the spot;
        or one theorem or tactic for all the hypotheses that remain.
        A hypothesis is named by its axiom (or the axiom's name), its
        number (0, 1, ... in the order written) or a pattern that
        matches it before the values are put in (see match_pattern).
        The proofs run when the result is verified.

        The new free symbols of the values are bound again by ForAll
        (forall introduction), unless over gives the symbols to bind.
        A value that is not known to have the sign of the variable, or
        to be an integer when the variable is, gives a premise: ∀n.
        P(n) of the natural numbers at a real x is x ∈ S.Naturals0 →
        P(x) (since 0.75.0).

        An instance is useful when unification cannot find the terms,
        e.g. ForAll x. phi(x) instantiated with x := P*x.

        >>> x, y = Symbol("x"), Symbol("y")
        >>> P = Symbol("P")
        >>> th = Theorem("all_P", ForAll(Lambda(x, PredApply(P, x))),
        ...              axiom=True)
        >>> th.instance(x=2*y)
        instance all_P[x := 2*y]: ∀y. P(2*y)
        """
        vs, body = get_forall_symbols(self.display)
        byname = {str(v.name): v for v in vs}
        d, guard = {}, []
        for k, t in subs.items():
            if k not in byname:
                raise ValueError("%s has no variable %s; the variables "
                                 "are %s." % (self.name, k,
                                              ", ".join(byname)))
            v = byname[k]
            t = sympify(t)
            if getattr(v, 'is_Matrix', False) \
               != bool(getattr(t, 'is_Matrix', False)) \
               or (getattr(v, 'is_Matrix', False)
                   and tuple(v.shape) != tuple(t.shape)):
                raise ValueError("%s := %s: the shapes differ."
                                 % (k, t))
            # A Symbol is a Boolean in SymPy; see its assumption.
            if is_symbol_boolean(v) and not (
                    isinstance(t, Boolean)
                    and (not t.is_Symbol or is_symbol_boolean(t))):
                raise ValueError("%s := %s: %s is a formula." % (k, t, k))
            if not v.is_Matrix and not is_symbol_boolean(v) \
               and not isinstance(t, Lambda) and not takes(v, t, kinds={}):
                # Not known to be of the kind of v (a natural number):
                # that it is becomes a premise (since 0.75.0).
                g = None if any(getattr(t, 'is_' + a, None) is False
                                for a in kind(v)) else guards(v, t)
                if not g or any(f == False for f in g):
                    raise ValueError(
                        "%s := %s: %s is not known to be %s, as %s is."
                        % (k, t, t, ", ".join(kind(v)) or "so", k))
                guard += g
            d[v] = t
        # The other variables follow the values in their shapes (M of
        # shape (k + 1)×(k + 1) with k := 0).
        rest = tuple(reshape(v, d) for v in vs if v not in d)
        # Rename the other outer variables away from the new terms, so
        # that ∀x y. P(x, y) with x := y is ∀y y1. P(y, y1).
        fv = set().union(*[t.free_symbols for t in d.values()])
        used = {a.name for a in body.atoms(Symbol, MatrixSymbol)} \
            | {a.name for a in fv}
        ren = {}
        for v in rest:
            if v in fv:
                base, k = _base_name(v.name), 1
                while "%s%d" % (base, k) in used:
                    k += 1
                used.add("%s%d" % (base, k))
                ren[v] = renamed_symbol(v, "%s%d" % (base, k))
        if ren:
            body = body.xreplace(ren)
            rest = tuple(ren.get(v, v) for v in rest)
        # Rename the inner bound symbols away from the new terms.
        body = rename_bound_symbols_uniquely([[body] + list(d.values())],
                                             free_wild=False,
                                             free_dummy=False)[0][0]
        body = body.xreplace(d)
        if guard:
            body = Implies(And(*guard), body)
        if over is None:
            over = _variables(list(d.values()),
                              exclude=self.display.free_symbols)
        over = [v for v in over if v not in rest]
        bound = rest + tuple(over)
        st = ForAll(Lambda(bound, body)) if bound else body
        rname, name = (name, None) if given is not None else (None, name)
        if name is None and not d:
            name = self.name
        if name is None:
            name = "%s[%s]" % (self.name, ", ".join(
                "%s := %s" % (str(v.name), _term_str(t))
                for v, t in d.items()))
        th = Theorem(name, st, kind="instance", uses=[self])
        # Made from the normal form; print it in the normal form.  An
        # instance of a discharged theorem keeps its written form
        # (axioms) → (∀a b. ...), if it has the same normal form.
        th.given = th.display
        th._symbols = self._symbols
        rest_names = [str(v.name) for v in vs if v not in d]
        if not guard and (getattr(self, 'discharged', None) is not None
                          or getattr(self, '_written', False)):
            g = self._given_instance(subs, rest_names, over, ren)
            if g is not None and and_implication_normal_form(g) \
               == th.statement:
                th.given = g
                th._written = True
        # The hypotheses and the conclusion, for given.
        hc = None if guard else self._hyp_parts()
        if hc is not None:
            hyps, concl = hc
            r = self._given_instance(
                subs, rest_names, over, ren,
                parts=[h for a, o, h in hyps] + [concl])
            if r is not None:
                th._bound = r[0]
                th._hyps = [(a, o, h) for (a, o, _), h
                            in zip(hyps, r[1][:-1])]
                th._concl = r[1][-1]
        if given is not None:
            return self._instance_given(th, given, rname)
        return th

    def _given_instance (self, subs, rest, over, ren, parts=None):
        # The instance of the written form, or None.  rest are the
        # names of the remaining variables, renamed by ren.
        # The normal form may have more outer variables (it takes
        # them out of the conclusion), but the substituted ones must
        # be outer variables of the written form.  With parts
        # (formulas under the outer ∀ of the written form), return
        # the bound variables and their instances instead.
        gvs, gbody = get_forall_symbols(self.given)
        gby = {str(v.name): v for v in gvs}
        if len(gby) != len(gvs) or not set(subs) <= set(gby):
            return None
        d = {gby[k]: sympify(t) for k, t in subs.items()}
        gren = {gby[str(v.name)]: w for v, w in ren.items()
                if str(v.name) in gby}
        grest = tuple(gren.get(gby[n], gby[n]) for n in rest if n in gby)
        bound = grest + tuple(over)

        def inst (gbody):
            gbody = gbody.xreplace(gren)
            fv = {v.name for t in d.values() for v in t.free_symbols}
            bv = {v.name for lam in gbody.atoms(Lambda)
                  for v in lam.signature}
            if fv & bv:
                gbody = rename_bound_symbols_uniquely(
                    [[gbody] + list(d.values())], free_wild=False,
                    free_dummy=False)[0][0]
            gbody = eval_matrix_ops(gbody.xreplace(d))
            # ∀a. True, e.g. an axiom that SymPy computes to be true.
            return gbody.replace(
                lambda a: is_ForAll(a) and isinstance(a.arguments[0], Lambda)
                and a.arguments[0].expr == True, lambda a: true)

        try:
            if parts is not None:
                return bound, [inst(p) for p in parts]
            gbody = inst(gbody)
        except _SUBST_ERRORS:
            return None
        return ForAll(Lambda(bound, gbody)) if bound else gbody

    def _hyp_parts (self):
        # The hypotheses [(key, original, hypothesis)] and the
        # conclusion under the outer ∀ of the written form, or None:
        # those of discharge() (key: the axiom), or the premises of
        # the outermost → (key: the number in the order written).
        if getattr(self, '_hyps', None) is not None:
            return self._hyps, self._concl
        gvs, body = get_forall_symbols(self.given)
        prems = []
        while isinstance(body, Implies):
            a, body = body.args
            prems.extend(a.args if isinstance(a, And) else [a])
        if not prems:
            return None
        if self.source is not None:
            # SymPy sorts And.
            syms = dict(getattr(self, '_symbols', None) or {})
            syms.update({str(v.name): v for v in gvs})
            prems = _written_order(prems, self.source, syms)
        return [(i, p, p) for i, p in enumerate(prems)], body

    def _instance_given (self, th, given, name):
        # The theorem of the instance th with the hypotheses (of a
        # discharged theorem, or the premises written) and the axioms
        # that it rests on given by given (see instance()): modus
        # ponens with th for the hypotheses, then cut for the axioms.
        from .logic_parser import match_pattern
        hyps = getattr(th, '_hyps', None) or []
        name = name or "%s.given" % th.name

        def label (a):
            return a.name if isinstance(a, Theorem) else str(a)

        left = [e for e in hyps if e[2] != True]
        gone = [label(e[0]) for e in hyps if e[2] == True]
        axioms = [u for u in th.dependencies() if u.kind == "axiom"]

        def lemma (n, goal, v):
            # The theorem that gives goal by v.
            if isinstance(v, Theorem):
                if v.statement == and_implication_normal_form(goal):
                    return v
                # Quick: the theorem as a rule, and the assumptions (no
                # search by auto unless the given says by_auto(v)).
                proof = by_steps(by_each(by_rule(v)), by_auto())
            elif callable(v):
                proof = v
            else:
                raise ValueError("%s: the given for %s is not a theorem "
                                 "or a tactic." % (name, n))
            b = Theorem("%s.given.%s" % (name, n), goal, proof)
            b.lemma_of = name
            return b

        hyp_lemmas, ax_lemmas = [], []   # [(label, lemma)], [(axiom, lemma)]
        if isinstance(given, dict):
            byname, byax = {}, []
            for k, v in given.items():
                if isinstance(k, Theorem):
                    es = [e for e in hyps if e[0] is k]
                    ax = [a for a in axioms if a is k]
                elif isinstance(k, bool):
                    es, ax = [], []
                elif isinstance(k, int):
                    es = [hyps[k]] if -len(hyps) <= k < len(hyps) else []
                    ax = []
                elif isinstance(k, str):
                    es = [e for e in hyps if isinstance(e[0], Theorem)
                          and e[0].name == k]
                    ax = [] if es else [a for a in axioms if a.name == k]
                    if not es and not ax:
                        # A pattern (see match_pattern), e.g. "_ = _ + 1".
                        es = [e for e in hyps
                              if match_pattern(k, e[1], th._symbols)]
                else:
                    es, ax = [], []
                if not es and not ax:
                    raise ValueError(
                        "%s: %r is not a hypothesis of %s or an axiom that "
                        "it rests on; the hypotheses are %s; the axioms "
                        "are %s." % (name, label(k), th.name, ", ".join(
                            "%s: %s" % (label(a), formula_str(o))
                            for a, o, h in hyps) or "none", ", ".join(
                            a.name for a in axioms) or "none"))
                for e in es:
                    n = label(e[0])
                    if n in byname:
                        raise ValueError("%s: %s is given twice."
                                         % (name, n))
                    byname[n] = v
                for a in ax:
                    if any(b is a for b, w in byax):
                        raise ValueError("%s: %s is given twice."
                                         % (name, a.name))
                    byax.append((a, v))
            for n in byname:
                if n in gone:
                    warnings.warn(
                        "%s: the hypothesis %s is True as SymPy computes "
                        "it; its given is not used." % (name, n),
                        stacklevel=3)
            rest = []
            for a, o, h in left:
                n = label(a)
                if n in byname:
                    hyp_lemmas.append((n, lemma(n, self._closed(th, h),
                                                byname[n])))
                else:
                    rest.append(h)
            ax_lemmas = [(a, lemma(a.name, a.given, v)) for a, v in byax]
        else:
            # Try it on every hypothesis and every axiom (except those
            # that it rests on itself); keep those that it proves.
            if isinstance(given, Theorem):
                own = [given] + given.dependencies()
            else:
                own = list(getattr(given, 'uses', ()))
                own += [w for u in own if isinstance(u, Theorem)
                        for w in u.dependencies()]

            def tried (n, goal):
                b = lemma(n, goal, given)
                try:
                    b.verify()
                except Exception:
                    return None
                return b

            rest = []
            for a, o, h in left:
                n = label(a)
                if any(a is u for u in own):
                    rest.append(h)
                    continue
                b = tried(n, self._closed(th, h))
                if b is None:
                    rest.append(h)
                else:
                    hyp_lemmas.append((n, b))
            for a in axioms:
                if not any(a is u for u in own):
                    b = tried(a.name, a.given)
                    if b is not None:
                        ax_lemmas.append((a, b))
            if not hyp_lemmas and not ax_lemmas:
                if not gone:
                    raise ValueError(
                        "%s: the given proves none of the hypotheses (%s) "
                        "and the axioms (%s)." % (name, ", ".join(
                            formula_str(self._closed(th, h))
                            for a, o, h in left) or "none", ", ".join(
                            a.name for a in axioms
                            if not any(a is u for u in own)) or "none"))
                warnings.warn(
                    "%s: the given proves nothing; only the hypotheses "
                    "that SymPy computes to be True (%s) are gone."
                    % (name, ", ".join(gone)), stacklevel=3)
        # Modus ponens for the hypotheses; those not given remain.
        concl = th._concl if hyps else None
        if concl is None or (not hyp_lemmas and ax_lemmas):
            r = th
        else:
            body = Implies(And(*rest), concl) if rest else concl
            st = self._closed(th, body)
            mname = "%s.mp" % name if ax_lemmas else name
            ls = [l for n, l in hyp_lemmas]
            proof = _mp_proof(and_implication_normal_form(st), th, ls) \
                if ls else by_auto(th)
            r = Theorem(mname, st, proof)
            r.given_how = "mp(%s, %s)" % (th.name, ", ".join(
                l.name for l in ls)) if ls else "auto(%s)" % th.name
            if ax_lemmas:
                r.lemma_of = name
        # Cut for the axioms.
        if ax_lemmas:
            how = getattr(r, 'given_how', None)
            r = r.cut(dict(ax_lemmas), name=name)
            r.given_how = "%scut(%s)" % (
                how + "; " if how else "%s; " % th.name,
                ", ".join("%s := %s" % (a.name, l.name)
                          for a, l in ax_lemmas))
        r.given_lemmas = hyp_lemmas + [(a.name, l) for a, l in ax_lemmas]
        hyp_ax = {label(a): a for a, o, h in hyps}
        r._circular = _circular(name, [(hyp_ax[n], n, l)
                                       for n, l in hyp_lemmas]) \
            + list(getattr(r, '_circular', ()) if ax_lemmas else ())
        return r

    @staticmethod
    def _closed (th, f):
        # ∀vs. f with the bound variables of th that f mentions.
        vs = tuple(v for v in getattr(th, '_bound', ())
                   if v in f.free_symbols)
        if not vs:
            return f
        # ∀c a. rather than ∀c. ∀a.
        ws, body = get_forall_symbols(f)
        if ws and not {v.name for v in vs} & {w.name for w in ws}:
            return ForAll(Lambda(vs + tuple(ws), body))
        return ForAll(Lambda(vs, f))

    def cas (self, func="doit", name=None):
        """The theorem whose terms are computed by SymPy (a function or
        a method name such as "doit" or "expand"), like simplified of
        Isabelle.  The trusted base includes SymPy.

        >>> x, y = Symbol("x"), Symbol("y")
        >>> P = Symbol("P")
        >>> th = Theorem("all_P", ForAll(Lambda(x, PredApply(P, x))),
        ...              axiom=True)
        >>> th.instance(x=(y + 1)**2 - y**2).cas("expand")
        instance all_P[x := -y**2 + (y + 1)**2].expand: ∀y. P(2*y + 1)
        """
        f = (lambda e: getattr(e, func)()) if isinstance(func, str) \
            else func
        fname = func if isinstance(func, str) \
            else getattr(func, '__name__', 'cas')
        st = _map_terms(self.display, f)
        th = Theorem(name or "%s.%s" % (self.name, fname), st,
                     kind="instance", uses=[self])
        th.given = th.display
        return th

    def discharge (self, axioms, over, name=None):
        """The theorem ForAll over. (A1 & ... & An) -> self, where
        A1, ..., An are the statements of the theorems axioms (usually
        axioms) that self rests on, and over are symbols (or their
        names) that they mention: constants and function symbols
        (SymPy Functions such as m of m(a, b), which become bound
        variables applied by Apply).  The deduction theorem and forall
        introduction: the proof of self treats the symbols of over as
        uninterpreted, so it proves the theorem for any values of
        them that satisfy the axioms.  Then instance() puts values
        (e.g. Lambda((x, y), x + y)) in it.

        ValueError is raised if self rests on another axiom (or ledger
        fact) that mentions a symbol of over, or if a symbol of over
        has assumptions (e.g. positive=True), which SymPy may use.

        >>> from sympy import Function
        >>> f = Function("f")
        >>> fix = Theorem("fix", "∀x. f(x) = x", axiom=True,
        ...               symbols={"f": f})
        >>> ff = Theorem("ff", "∀a. f(f(a)) = a", by_steps(by_rewrite(fix),
        ...              by_rewrite(fix), by_auto()), symbols={"f": f})
        >>> g = ff.discharge([fix], over=["f"])
        >>> g
        instance ff.discharged: ∀f. (∀x. f(x) = x) → (∀a. f(f(a)) = a)
        >>> x = Symbol("x")
        >>> g.instance(f=Lambda(x, 2 * x))
        instance ff.discharged[f := Lambda(x, 2*x)]: (∀x. 2*x = x) → (∀a. 4*a = a)
        """
        axioms = list(axioms)
        names = [o if isinstance(o, str)
                 else getattr(o, '__name__', None) or str(o) for o in over]
        if len(set(names)) != len(names):
            raise ValueError("over has the same name twice.")
        parts = [self.given] + [a.given for a in axioms]

        def mentions (t):
            g = t.given
            fs = {str(v) for v in g.free_symbols} \
                | {a.func.__name__ for a in g.atoms(AppliedUndef)}
            return [n for n in names if n in fs]

        # The axioms that self rests on, not through those of axioms.
        for u in self._dependencies(axioms):
            if u.kind in ("axiom", "ledger") and mentions(u):
                raise ValueError(
                    "%s rests on %s, which mentions %s; give it in "
                    "axioms." % (self.name, u.name, ", ".join(mentions(u))))
        # The symbols of over become bound variables.
        d, funcs, vs = {}, {}, []
        for n in names:
            syms = [v for p in parts for v in p.free_symbols
                    if str(v) == n]
            fns = [a.func for p in parts for a in p.atoms(AppliedUndef)
                   if a.func.__name__ == n]
            if not syms and not fns:
                raise ValueError("%s is not in %s or axioms."
                                 % (n, self.name))
            for v in set(syms):
                if v.assumptions0 not in ({}, {'commutative': True}) \
                   and not is_symbol_boolean(v):
                    raise ValueError("%s has assumptions %s." % (n,
                                     v.assumptions0))
            v = syms[0] if syms else Symbol(n)
            if any(w != v for w in syms):
                raise ValueError("%s is two different symbols." % n)
            for fn in set(fns):
                if getattr(fn, '_kwargs', None):
                    raise ValueError("%s has assumptions %s." % (n,
                                     fn._kwargs))
                funcs[fn] = v
            vs.append(v)

        def app (a):
            # A matrix function (MatrixFunction("m", 2, 2)) keeps its
            # shape; otherwise m(a, E) = a would be an equation of a
            # scalar and a matrix, which SymPy makes False.
            if getattr(a, 'is_Matrix', False):
                return MatApply(a.shape[0], a.shape[1], funcs[a.func],
                                *a.args)
            return Apply(funcs[a.func], *a.args)

        def conv (e):
            if funcs:
                e = e.replace(lambda a: isinstance(a, AppliedUndef)
                              and a.func in funcs, app)
            return e

        # SymPy must not evaluate a part away (e.g. an equation to
        # False), which would leave a theorem without content.
        for t in [self] + axioms:
            g = t.given
            c = conv(g)
            if c in (true, false) and g not in (true, false) \
               or len(c.atoms(Equality)) < len(g.atoms(Equality)):
                raise ValueError(
                    "%s becomes %s with %s as variables; SymPy evaluated "
                    "a part of it." % (t.name, formula_str(c),
                                       ", ".join(names)))
        hyps = [conv(a.given) for a in axioms]
        body = Implies(And(*hyps), conv(self.given)) if hyps \
            else conv(self.given)
        # With no symbols over, the theorem is the implication itself
        # (not an empty ∀).
        th = Theorem(name or "%s.discharged" % self.name,
                     ForAll(Lambda(tuple(vs), body)) if vs else body,
                     kind="instance", uses=[self])
        th.discharged = axioms
        # The hypotheses and the conclusion, for instance(given=...).
        th._hyps = [(a, h, h) for a, h in zip(axioms, hyps)]
        th._concl = conv(self.given)
        return th

    def cut (self, axiom, proved=None, name=None):
        """The theorem self with the axiom replaced by the theorem
        proved (the cut rule): th.cut(ext, ext_e), or several at once
        th.cut({ext: ext_e, ...}).  The statement is that of self, and
        it rests on proved instead of the axiom.

        It is made of self.discharge(axioms, over=[]), which is
        (A1 & ... & An) -> self, and modus ponens.  Each proved must
        give the statement of its axiom: the same statement, or one
        from which by_auto derives it (e.g. a more general one); this
        is checked when the result is verified.  Use discharge with
        over, and instance, to satisfy the axioms by values instead
        (a model).

        >>> base = Theorem("base", "P(a)", axiom=True)
        >>> step = Theorem("step", "Q(a) → P(a)", by_auto(base))
        >>> pa = Theorem("pa", "R(a) ∧ (R(a) → P(a))", axiom=True)
        >>> pa_thm = Theorem("pa_thm", "P(a)", by_auto(pa))
        >>> q = step.cut(base, pa_thm)
        >>> q.verify()
        True
        >>> [u.name for u in q.dependencies() if u.kind == "axiom"]
        ['pa']
        """
        if isinstance(axiom, dict):
            if proved is not None:
                raise ValueError("cut: give a dict or an axiom and the "
                                 "theorem proved, not both.")
            pairs = list(axiom.items())
        else:
            if proved is None:
                raise ValueError("cut: the theorem proved that replaces "
                                 "%s is missing." % axiom.name)
            pairs = [(axiom, proved)]
        if not pairs:
            raise ValueError("cut: no axiom is given.")
        name = name or "%s.cut" % self.name
        for a, p in pairs:
            if a is p:
                raise ValueError("cut: %s replaces itself." % a.name)
        d = self.discharge([a for a, p in pairs], over=[],
                           name="%s.discharged" % name)
        # A proved theorem whose statement is not that of its axiom is
        # bridged by a lemma (proved by by_auto from it).
        bridges = []
        for a, p in pairs:
            if p.statement == a.statement:
                bridges.append(p)
            else:
                b = Theorem("%s.%s" % (name, a.name), a.given, by_auto(p))
                b.lemma_of = name
                bridges.append(b)
        if d.statement == true:
            # SymPy has made (A1 & ... & An) -> self True: self is one
            # of the axioms (or their conjunction).
            proof = by_auto(*bridges)
        else:
            proof = _mp_proof(self.statement, d, bridges)
        th = Theorem(name, self.given, proof)
        th.source = self.source
        th.display = self.display
        th.cut_of = (self, [(a.name, p.name) for a, p in pairs])
        th._circular = _circular(name, [(a, a.name, b) for (a, p), b
                                        in zip(pairs, bridges)])
        return th

    def dependencies (self):
        """All the theorems that this theorem rests on, the used ones
        first.  The axioms that a theorem made by discharge() has
        made assumptions are not counted under it."""
        return self._dependencies(())

    def _dependencies (self, stop):
        # A theorem may be reached under different stops (e.g. through
        # a discharged theorem, where its axiom is stopped, and through
        # a proof that replaces that axiom by cut, where it is not), so
        # it is visited once for each set of stops.
        seen, done = [], set()
        def visit (t):
            st = list(stop) + list(getattr(t, 'discharged', ()))
            for u in t.uses:
                visit_under(u, st)
        def visit_under (u, stop):
            if any(u is s for s in stop):
                return
            stop = list(stop) + list(getattr(u, 'discharged', ()))
            key = (id(u), frozenset(id(s) for s in stop))
            if key in done:
                return
            done.add(key)
            for w in u.uses:
                visit_under(w, stop)
            if not any(u is v for v in seen):
                seen.append(u)
        visit(self)
        return seen

    def explain (self):
        """A text that shows the statement, how it is proved, and the
        axioms and ledger facts that it rests on."""
        lines = [repr(self)]
        normal = formula_str(self.display)
        if normal != formula_str(self.given):
            lines.append("  normal form: %s" % normal)
        if self.kind == "theorem":
            how = getattr(self.proof, 'desc', None)
            cut = getattr(self, 'cut_of', None)
            if cut:
                how = "cut(%s, %s)" % (cut[0].name, ", ".join(
                    "%s := %s" % ap for ap in cut[1]))
            how = getattr(self, 'given_how', None) or how
            if how:
                lines.append("  proof: %s" % how)
            for n in getattr(self, 'notes', ()):
                lines.append("    %s" % n)
            for l in self.uses_lemmas():
                for n in getattr(l, 'notes', ()):
                    lines.append("    %s (in %s)"
                                 % (n, l.name.split(".", 1)[-1]))
            for a, b in getattr(self, '_circular', ()):
                lines.append("  circular: %s := %s, which rests on %s"
                             % (a, b, a))
            for a, l in getattr(self, 'given_lemmas', ()):
                lines.append("  given %s: %s" % (a, l.name))
                if getattr(l, 'lemma_of', None) == self.name:
                    lines.append("    %s" % formula_str(l.given))
                    lp = getattr(l.proof, 'desc', None)
                    if lp:
                        lines.append("    proof: %s" % lp)
            if self.restates is not None:
                more = getattr(self, '_converse_uses', ())
                lines.append("  restates: %s (checked both ways%s)" % (
                    _pack_name(self.restates), ", the converse with %s"
                    % ", ".join(more) if more else ""))
        if self.kind == "ledger":
            d, name = self.ledger
            lines.append("  by %s" % d._fact_status(name)[1])
        deps = self.dependencies()
        for kind, label in (("axiom", "axioms"),
                            ("ledger", "ledger facts")):
            l = [u for u in deps if u.kind == kind
                 and getattr(u, 'cite', None) is None]
            if l:
                lines.append("  %s: %s" % (label,
                                           ", ".join(u.name for u in l)))
        l = [u for u in deps if u.kind == "axiom"
             and getattr(u, 'cite', None) is not None]
        if l:
            lines.append("  cited: %s" % ", ".join(
                "%s [%s]" % (u.name, u.cite) for u in l))
        l = [u for u in deps if u.kind == "theorem"
             and getattr(u, 'lemma_of', None) is None
             # A restatement under the same name is shown once.
             and not (u.restates is not None
                      and u.restates.name == u.name)]
        if l:
            lines.append("  theorems: %s" % ", ".join(
                u.name if u.restates is None else "%s (restates %s)"
                % (u.name, _pack_name(u.restates)) for u in l))
        lines.append("  verified: %s" % ("yes" if self.is_verified()
                                         else "no"))
        return "\n".join(lines)

    def uses_lemmas (self):
        # The lemmas of the structured proof of this theorem.
        return [u for u in getattr(self.proof, 'uses', ())
                if isinstance(u, Theorem)
                and getattr(u, 'lemma_of', None) == self.name
                and u.kind == "theorem"]

    def __repr__ (self):
        return "%s %s: %s" % (self.kind, self.name,
                              self.source or formula_str(self.given))


def _pack_name (th):
    # nats.nat_induct for an entry of a fact pack.
    p = getattr(th, 'pack', None)
    return "%s.%s" % (p, th.name) if p else th.name


def _mp_proof (statement, d, lemmas):
    """The proof of statement by modus ponens with d, (A1 & ... & An)
    -> statement, and the lemmas that give A1, ..., An."""
    # Each subgoal (the conclusion may be split, an And) is resolved
    # with d.  When resolution does not apply (e.g. a variable of d
    # only in its premises, as in A -> (∀x. R(x) -> B)), auto does
    # it.
    step = by_each(by_rule(d))
    try:
        ok = step(make_proofstate(statement)) is not None
    except Exception:
        ok = False
    if ok:
        return by_steps(step, by_each(by_auto(*lemmas)))
    return by_auto(d, *lemmas)


def _circular (name, items):
    # [(axiom name, theorem name)] of the items (axiom, label, theorem)
    # where the theorem that replaces (or gives) the axiom rests on it,
    # with a warning: the proof is right, but the axiom stays.
    l = [(n, b.name) for a, n, b in items
         if isinstance(a, Theorem)
         and any(a is u for u in [b] + b.dependencies())]
    for n, bn in l:
        warnings.warn("%s: %s is replaced by %s, which itself rests on %s; "
                      "%s remains an axiom." % (name, n, bn, n, n),
                      stacklevel=_user_stacklevel())
    return l


def _user_stacklevel ():
    # The stacklevel of warnings.warn (called by the caller of this)
    # that points at the first frame outside this package.
    import os
    import sys
    here = os.path.dirname(os.path.abspath(__file__))
    f, level = sys._getframe(2), 2
    while f is not None and os.path.dirname(
            os.path.abspath(f.f_code.co_filename)) == here:
        f, level = f.f_back, level + 1
    return level


def _st (r):
    return getattr(r, 'statement', r)


def _name (r):
    return r.name if isinstance(r, Theorem) else formula_str(r)


def _rules (rules):
    # A theorem whose conclusion is an And or an Equivalent is used as
    # its parts.
    l = []
    for r in rules:
        s = _st(r)
        sp = _split_concl(s)
        if sp is None:
            l.append(s)
        else:
            l.extend(and_implication_normal_form(x) for x in sp)
    return l


# Why the last tactic failed, if it made a subgoal False (see
# _tactic); Theorem.verify adds it to its message.
_failure = [None]


# The names of premises while a proof runs (a stack, one per verify):
# name -> [(formula, variables)], where the variables of the formula
# are those of the subgoal where it was named (the ∀ variables of the
# statement for h1, h2, ... of a Theorem, the fixed variables in a
# Proof, those of the subgoal for by_have(..., name=...)).  A name
# finds the premise of a subgoal that is its formula up to the names of
# those variables, which renaming changes (x to x1).
_named = []
_named_outside = {}     # tactics run by hand, outside verify
# The symbols of the Theorem (or Proof) being verified, for formulas in
# tactics such as by_have.
_symbols_now = []


# The number of names given so far: a step that only names a premise
# (by_name, or by_have of a premise) changes no proofstate, but works.
_name_events = [0]


def _names_now ():
    return _named[-1] if _named else _named_outside


# The names of subgoals (by_name_goal) while a proof runs (a stack, one
# per verify): "names" maps a name to the subgoals it was given to, and
# "edges" are the steps of the subgoals since then, (old subgoal, the
# subgoals that replaced it).  A name names the subgoals that it was
# given to and those that come from them: a step that replaces one
# subgoal by others (a rule, a rewrite, by_focus, ...) passes the names
# of the subgoal to all of them, and by_each and by_focus record their
# subgoal alone.  The proofstate itself carries no names; a subgoal is
# found up to the names of its bound variables, which the normal form
# changes.  A step that changes several subgoals at once with nothing
# to tell which came from which (e.g. by_cas on all of them) loses
# them.
# A name given again (in a later definition) replaces the subgoals it
# named before ("defs" maps a name to its definition): one definition
# is one by_name_goal, or the goals= of one step, or all of the naming
# done in one by_each or by_all.
_goals = []
_goals_outside = {"names": {}, "edges": [], "cache": {}, "pending": [],
                  "defs": {}}

# The definition that the names given now belong to (fixed while
# by_each or by_all runs; otherwise each naming is a new one).
_def_group = [None]
_def_count = [0]


def _new_definition ():
    if _def_group[0] is not None:
        return _def_group[0]
    _def_count[0] += 1
    return _def_count[0]


class _one_definition:
    # The names given inside (by by_each or by_all) are one definition.
    def __enter__ (self):
        self.outer = _def_group[0]
        if self.outer is None:
            _def_count[0] += 1
            _def_group[0] = _def_count[0]
    def __exit__ (self, *exc):
        _def_group[0] = self.outer
        return False


def _goal_state ():
    return _goals[-1] if _goals else _goals_outside


def _new_goal_state ():
    return {"names": {}, "edges": [], "cache": {}, "pending": [],
            "defs": {}}


def _add_goal_name (name, x, d):
    # Name the subgoal x (of the proofstate after the step that runs).
    # The name takes effect after the step is recorded (_log_goals), so
    # that the edges of the step itself do not apply to x: a
    # metavariable renamed by the step may make x look like a subgoal
    # before it.  d is the definition (_new_definition) it belongs to.
    _goal_state()["pending"].append((name, x, d))


_shape_keys = {}


def _shape_key (f):
    # The kinds of the nodes of f with their numbers, which renaming
    # the bound variables keeps (a quick test before ho_unify).
    k = _shape_keys.get(f)
    if k is None:
        c = {}
        for a in preorder_traversal(f):
            n = type(a).__name__
            c[n] = c.get(n, 0) + 1
        k = tuple(sorted(c.items()))
        if len(_shape_keys) > 10000:
            _shape_keys.clear()
        _shape_keys[f] = k
    return k


def _same_goal (p, q):
    if p == q:
        return True
    if _shape_key(p) != _shape_key(q):
        return False
    try:
        return _same_up_to_bound(p, q)
    except _SUBST_ERRORS:
        return False


def _is_instance (p, q, ws):
    # q is p with its metavariables ws replaced (up to the names of the
    # bound variables).
    try:
        for d in itertools.islice(ho_unify(p, q), 5):
            if set(d) <= ws:
                return True
    except _SUBST_ERRORS:
        pass
    return False


def _step_edges (z, y, focus=None):
    # The steps of the subgoals from z to y: a list of (j, the
    # subgoal j of z, the subgoals of y that replaced it).  A subgoal
    # that stays (maybe renamed) is replaced by itself; if one subgoal
    # is gone, the new ones come from it.  focus is the number of the
    # subgoal that the step worked on, if known: it is replaced (even
    # by a subgoal that looks the same, as a metavariable may be
    # renamed), and the other subgoals that changed are instances of
    # themselves (by a metavariable that the step instantiated).
    if y is None or y == z:
        return []
    zp = list(get_syms_prems_concl(z)[1])
    if focus is not None and not 0 <= focus < len(zp):
        focus = None
    rest = list(get_syms_prems_concl(y)[1])
    gone = []
    for j, p in enumerate(zp):
        if j != focus and p in rest:
            rest.remove(p)
        else:
            gone.append(j)
    edges = []
    left = []
    for j in gone:
        p = zp[j]
        q = None if j == focus else next(
            (q for q in rest if _same_goal(p, q)), None)
        if q is None:
            left.append(j)
        else:
            edges.append((j, p, [q]))
            rest.remove(q)
    if len(left) > 1:
        left2 = []
        for j in left:
            p = zp[j]
            ws = p.atoms(Wild)
            q = None if j == focus or not ws else next(
                (q for q in rest if _is_instance(p, q, ws)), None)
            if q is None:
                left2.append(j)
            else:
                edges.append((j, p, [q]))
                rest.remove(q)
        left = left2
    if len(left) == 1:
        edges.append((left[0], zp[left[0]], rest))
    return edges


def _log_goals (z, y, focus=None):
    # Record the step z -> y of the subgoals (see _goals and
    # _step_edges).
    st = _goal_state()
    if st["names"] and y is not None:
        edges = [(p, l) for j, p, l in _step_edges(z, y, focus)]
        if edges:
            st["edges"].extend(edges)
            st["cache"].clear()
    if st["pending"]:
        t = len(st["edges"])
        for name, x, d in st["pending"]:
            if st["defs"].get(name) != d:
                st["names"][name] = []      # a name given again
                st["defs"][name] = d
            st["names"][name].append((x, t))
        st["pending"] = []
        st["cache"].clear()


def _goal_nodes (name):
    # The subgoals named name and those that come from them (see
    # _goals), or None if name is not a name of subgoals.
    st = _goal_state()
    roots = st["names"].get(name)
    if roots is None:
        return None
    nodes = st["cache"].get(name)
    if nodes is not None:
        return nodes
    # A node is (subgoal, time): only the edges recorded after the time
    # apply to it.
    todo = list(roots)
    edges = st["edges"]
    used = [False] * len(edges)
    nodes = []
    k = 0
    while k < len(todo):
        n, t = todo[k]
        k += 1
        nodes.append(n)
        for j in range(t, len(edges)):
            old, new = edges[j]
            if not used[j] and _same_goal(old, n):
                used[j] = True
                todo.extend((q, j + 1) for q in new)
    st["cache"][name] = nodes
    return nodes


def _goal_hook (name, z):
    # Whether z is a subgoal named name, or None if name is not a name
    # of subgoals (logic_tools.goal_name_hook).
    if not isinstance(name, str):
        return None
    nodes = _goal_nodes(name)
    if nodes is None:
        return None
    return any(_same_goal(z, n) for n in nodes)


from . import logic_tools as _logic_tools
_logic_tools.goal_name_hook[0] = _goal_hook


def _goal_list (goals, what):
    # goals= of a tactic: a list of names of subgoals (None for none).
    if goals is None:
        return None
    if isinstance(goals, str) or not isinstance(goals, (list, tuple)):
        raise ValueError("%s: goals is a list of names, e.g. "
                         "goals=[\"base\", \"step\"]." % what)
    return list(goals)


def _name_new_goals (z, i, y, groups):
    # Name the subgoals of y made of the subgoal i of z: groups is a
    # list of (name, subgoals), where the subgoals are what the step
    # makes of one premise of its rule (by the rule cut to it).  A new
    # subgoal that is one of them (up to the names of the bound
    # variables, or an instance by their metavariables) gets the name;
    # the groups that fit fewer subgoals choose first, each as many as
    # it has.
    new = _new_subgoals(z, i, y)
    d = _new_definition()
    fits = []
    for name, cs in groups:
        fits.append([q for q in new if any(
            _same_goal(c, q) or _is_instance(c, q, c.atoms(Wild))
            for c in cs)])
    order = sorted(range(len(groups)), key=lambda k: len(fits[k]))
    taken = []
    for k in order:
        name, cs = groups[k]
        l = [q for q in fits[k] if not any(q is t for t in taken)]
        l = l[:len(cs)]
        taken.extend(l)
        if name is not None and l:
            for q in l:
                _add_goal_name(name, q, d)


def _new_subgoals (z, i, y):
    # The subgoals of y that replaced the subgoal i of z (or the
    # subgoals of a list i together).
    if isinstance(i, list):
        if len(i) != 1:
            if y is None:
                return []
            zp = get_syms_prems_concl(z)[1]
            old = [p for j, p in enumerate(zp) if j not in i]
            return [q for q in get_syms_prems_concl(y)[1]
                    if not any(_same_goal(p, q) for p in old)]
        i = i[0]
    if y is not None and y == z:
        return [get_syms_prems_concl(z)[1][i]]    # the same subgoal
    for j, p, l in _step_edges(z, y, i):
        if j == i:
            return l
    return []


def _rule_premises (th):
    # The variables, the premises (in the order written, for a Theorem
    # given as a string) and the conclusion of a rule.
    f = th.given if isinstance(th, Theorem) else sympify(th)
    fixed, prems, concl = _peel(f)
    if isinstance(th, Theorem) and th.source is not None:
        syms = dict(th._symbols or {})
        for v in fixed:
            syms[str(v.name)] = v
        prems = _written_order(prems, th.source, syms)
    return fixed, prems, concl


def _rule_cases (th, goals, what):
    # The rules of th cut to each premise (one rule for each name of
    # goals), for finding which new subgoal comes from which premise.
    fixed, prems, concl = _rule_premises(th)
    if len(goals) > len(prems):
        raise ValueError("%s: goals has %d names, but %s has %d premises."
                         % (what, len(goals), _name(th), len(prems)))
    cases = []
    for p in prems[:len(goals)]:
        r = Implies(p, concl)
        if fixed:
            r = ForAll(Lambda(tuple(fixed), r))
        cases.append(r)
    return cases


def _goal_names_in (index):
    # The names of subgoals that index uses.
    if isinstance(index, str):
        return [index] if index in _goal_state()["names"] else []
    if isinstance(index, tuple) and len(index) == 2 and index[0] == "goal":
        return [index[1]]
    if isinstance(index, (list, tuple)):
        return sum([_goal_names_in(a) for a in index], [])
    return []


def goal_names (proofstate=None):
    """The names of subgoals (by_name_goal) given so far in the proof
    that runs (or outside a proof, by tactics applied by hand), and
    with a proofstate, the numbers of its subgoals that each names."""
    names = list(_goal_state()["names"])
    if proofstate is None:
        return names
    prems = get_syms_prems_concl(proofstate)[1]
    return {a: [i for i, x in enumerate(prems) if _goal_hook(a, x)]
            for a in names}


def _add_name (name, f, lvs):
    _names_now().setdefault(name, []).append((f, tuple(lvs)))
    _name_events[0] += 1


def _is_premise_name (spec):
    return isinstance(spec, str) and spec in _names_now()


def _match_premise (f, vs, xprems, lvs):
    # The premise among xprems that is f up to the variables vs (as
    # variables lvs of the subgoal, one to one), or None.
    from .matrix_symbol import make_wild, fresh_symbols
    f = and_implication_normal_form(f, free_dummy=False)
    for p in xprems:
        if p == f:
            return p
    vs = [v for v in vs if v in occurring_symbols(f)]
    d0 = fresh_symbols(vs, lambda w, o: make_wild(w, "_nm_" + str(o.name)))
    pat = f.xreplace(d0)
    ws = set(d0.values())
    ok = set(lvs) | set(vs)
    for p in xprems:
        for d in itertools.islice(ho_unify(pat, p), 5):
            vals = [d[w] for w in ws if w in d]
            if all(v in ok for v in vals) and len(set(vals)) == len(vals):
                return p
    return None


class _NoPremise:
    pass


def _named_premise (z, i, spec):
    # spec itself unless it is a name of a premise; then the premise of
    # the subgoal i that it names, or _NoPremise (with _failure).
    if not _is_premise_name(spec):
        return spec
    x = get_syms_prems_concl(z)[1][i]
    lvs, xprems, xil = get_syms_prems_concl(x)
    for f, vs in reversed(_names_now()[spec]):
        p = _match_premise(f, vs, xprems, lvs)
        if p is not None:
            return p
    _failure[0] = "%s is not a premise of the subgoal %d (%s); was it " \
        "rewritten, or named in another subgoal?" % (spec, i, _goal_str(x))
    return _NoPremise


def _tactic (f, desc, uses, index=None):
    """The tactic f with its description and the theorems it uses.  A
    step that makes a subgoal False (e.g. rewriting s(0) = 1 to 0 = 1)
    fails: SymPy would turn the proofstate into True, which looks
    proved."""
    def tactic (z):
        focus = None
        if index is not None and _goal_state()["names"]:
            focus = get_prems_index(get_syms_prems_concl(z)[1], index)
        y = f(z)
        _log_goals(z, y, focus)
        if collapsed(z, y):
            prems = get_syms_prems_concl(z)[1]
            i = None if index is None else get_prems_index(prems, index)
            if i is not None:
                which = "the subgoal %d (%s)" % (i, _goal_str(prems[i]))
            else:
                which = "a subgoal"
            _failure[0] = "%s made %s False." % (desc, which)
            return None
        return y
    tactic.desc = desc
    tactic.uses = list(uses)
    return tactic


def _elim_rule (th, safe):
    """The elimination form of a theorem th whose conclusion is an
    Exists or an Or, e.g. ∀e C. pos(e) ∧ (∀N. ge(N, 1/e) → C) → C of
    ∀e. pos(e) → (∃N. ge(N, 1/e)) (obtain of Isabelle).  It is a
    Theorem proved from th and the safe rule (exE or disjE), or None."""
    if not isinstance(th, Theorem):
        return None
    cache = th.__dict__.setdefault('_elim_rules', {})
    vs, prems, concl = get_syms_prems_concl(th.statement)
    if isinstance(concl, AppliedPredicate) and concl.function == Exists \
       and isinstance(concl.arguments[0], Lambda):
        kind = Exists
    elif isinstance(concl, Or):
        kind = Or
    else:
        return None
    # Not for a flex conclusion, e.g. ∃y. P(y) of exI with a variable
    # P, whose elimination form would apply to every goal.
    body = [concl.arguments[0].expr] if kind == Exists else concl.args
    for u in body:
        h = u.function if isinstance(u, PredApply) else u
        if h in vs:
            return None
    # Not when a premise has an ∃ (image_subset of facts.sets, ∀x.
    # (∃y. ...) → (∃y. ...)): the proof below does not take it apart,
    # and before 0.69.0 its failure failed the whole by_auto.
    if any(p.has(Exists) for p in prems):
        return None
    srule = [r for r, k in safe if k == kind and isinstance(r, Theorem)]
    if not srule:
        return None
    srule = srule[0]
    if (kind, srule.name) in cache:
        return cache[(kind, srule.name)]
    names = {a.name for a in th.statement.atoms(Symbol, MatrixSymbol)}
    c = "C"
    while c in names:
        c += "_"
    C = Symbol(c, boolean=True)
    if kind == Exists:
        lam = concl.arguments[0]
        minors = [ForAll(Lambda(lam.variables, Implies(lam.expr, C)))]
    else:
        minors = [Implies(a, C) for a in concl.args]
    st = ForAll(Lambda(tuple(vs) + (C,),
                       Implies(And(*(list(prems) + minors)), C)))

    def proof (z):
        # Resolve the goal C by srule, its major premise by th, and the
        # other premises by assumption.
        for z1 in iter_resolve_implications(z, srule.statement):
            for i in range(len(get_syms_prems_concl(z1)[1])):
                for z2 in iter_resolve_implications(z1, th.statement,
                                                    index=i):
                    r = auto(z2, [], depth=len(minors) + 2)
                    if r is not None:
                        return r
        return None
    proof = _tactic(proof, "elim(%s, %s)" % (th.name, srule.name),
                    [th, srule])
    r = Theorem("%s.elim" % th.name, st, proof)
    cache[(kind, srule.name)] = r
    return r


def _solves (tactic, x):
    """Whether the tactic proves the formula x by itself (from the
    proofstate of x to one with no subgoals)."""
    y = tactic(make_proofstate(x))
    if y is None:
        return False
    gvs, prems, il = get_syms_prems_concl(y)
    return not prems and isinstance(il, FrozenGoal)


def _pick (z, index):
    # The number of the subgoal of z chosen by index (see
    # logic_tools.get_prems_index), or None.
    i = get_prems_index(get_syms_prems_concl(z)[1], index)
    if i is None:
        for a in _goal_names_in(index):
            if a not in _goal_state()["names"]:
                _failure[0] = "%s is not a name of subgoals (by_name_goal)." \
                    % a
            elif not any(_goal_hook(a, x)
                         for x in get_syms_prems_concl(z)[1]):
                _failure[0] = "no subgoal is named %s now: those named " \
                    "so are proved, or a step that changed several " \
                    "subgoals at once lost them." % a
            break
    return i


def _pick_at (z, cond, index, at, asm, symbols=None):
    # The subgoal of a rewrite: by index if given; else, for an at=
    # by shape without asm=, the first subgoal where it applies (or
    # the first subgoal).
    if index is None and asm is None and at is not None \
       and at_by_shape(at):
        i = at_subgoal(z, at, symbols)
        if i is not None:
            return i
    return _pick(z, cond)


def _index_str (c):
    # An index (a number or a condition of formula_match) as text.
    if isinstance(c, type):
        return c.__name__
    if isinstance(c, str):
        return repr(c)
    if isinstance(c, tuple) and len(c) == 2 and isinstance(c[0], str):
        return "(%r, %s)" % (c[0], _index_str(c[1]))
    if isinstance(c, (list, tuple)):
        return "[%s]" % ", ".join(_index_str(a) for a in c)
    if isinstance(c, Basic):
        return formula_str(c) if isinstance(c, Boolean) else _term_str(c)
    return str(c)


def _index_opt (index, default=0):
    # ", index=..." for a description, only for a condition (a number
    # is not shown, as before).
    if index is None or isinstance(index, int):
        return ""
    return ", index=%s" % _index_str(index)


def _asm_opt (at, asm):
    opt = ""
    if at is not None:
        opt += ", at=%s" % (repr(at) if isinstance(at, str)
                            else _index_str(at))
    if asm is not None:
        opt += ", asm=%s" % (repr(asm) if isinstance(asm, str)
                             else _index_str(asm))
    return opt


def _forward (t, tactic):
    # Let the wrapper t resolve the names of facts for tactic (in a
    # Proof).
    if hasattr(tactic, 'resolve'):
        t.resolve = tactic.resolve
    t.fact_names = list(getattr(tactic, 'fact_names', ()))
    t.defined_names = list(getattr(tactic, 'defined_names', ()))
    return t


def _focus_step (tactic, z, i, close=None, shown=None):
    # The tactic applied to the subgoal i of z alone: its proofstate
    # replaces the subgoal by the subgoals that remain (the subgoal
    # follows from them), and None if it fails, changes nothing or
    # leaves metavariables (which other subgoals might share).  With
    # close (a description of the step), the tactic must prove the
    # subgoal: None (with _failure) if subgoals remain.  shown is the
    # number of the subgoal in the messages (i by default).
    shown = i if shown is None else shown
    gvs, prems, il = get_syms_prems_concl(z)
    x = prems[i]
    if x.has(Wild):
        if close is not None:
            _failure[0] = "%s: the subgoal %d (%s) has metavariables." % (
                close, shown, _goal_str(x))
        return None
    z0 = make_proofstate(x)
    named = _name_events[0]
    y = tactic(z0)
    if close is not None and y is not None \
       and get_syms_prems_concl(y)[1]:
        _failure[0] = "%s: %s did not prove the subgoal %d (%s); " \
            "subgoals remain:\n%s" % (
                close, getattr(tactic, 'desc', '?'), shown, _goal_str(x),
                proofstate_str(y, turnstile=True))
        return None
    if y is not None and y == z0 and _name_events[0] != named:
        return z               # it only named a premise
    if y is None or y == z0 or y.has(Wild):
        return None
    ygvs, yprems, yil = get_syms_prems_concl(y)
    # The goal must be x (up to the names of its bound variables).
    if ygvs or not isinstance(yil, FrozenGoal):
        return None
    g = yil.args[0]
    if g != x and not any(d == {} for d in itertools.islice(
            ho_unify(g, x), 10)):
        return None
    new = prems[:i] + list(yprems) + prems[i + 1:]
    rs = Implies(And(*new), il) if new else il
    if gvs:
        rs = ForAll(Lambda(gvs, rs))
    return and_implication_normal_form(rs, free_dummy=False)


def by_focus (tactic, index=0):
    """The tactic applied to one subgoal alone, chosen by index (a
    number, a pattern such as "_ = inv(_)", or a condition such as
    ("concl", Equality); see "Choosing subgoals" of docs/fol.md), like
    on_goal of Lean.  The subgoals that the tactic leaves take its
    place; e.g. by_focus(by_steps(...), -1) works on the last subgoal
    while the others stay as they are.
    """
    def proof (z):
        i = _pick(z, index)
        return None if i is None else _focus_step(tactic, z, i)
    return _forward(_tactic(proof, "focus(%s, %s)" % (
        getattr(tactic, 'desc', '?'), _index_str(index)),
        getattr(tactic, 'uses', ()), index), tactic)


def by_case (index, tactic, rename=None):
    """The tactic applied to one subgoal alone, chosen by index (a
    name of subgoals such as "step", given by by_name_goal or goals=,
    or a number, a pattern or a condition, as in by_focus), which it
    must prove, like case of Lean: by_case("step", by_steps(...)).  It
    fails, saying which subgoals remain, if the tactic leaves any.
    rename renames variables of the subgoal first, as by_rename (e.g.
    rename={"k1": "n"}, as case succ n ih of Lean)."""
    t = tactic if rename is None \
        else by_steps(by_rename(rename), tactic)
    label = "case(%s)" % _index_str(index)
    def proof (z):
        i = _pick(z, index)
        if i is None:
            if not _failure[0]:
                _failure[0] = "%s: no subgoal is chosen." % label
            return None
        _failure[0] = None
        y = _focus_step(t, z, i, close=label)
        if y is None and not _failure[0]:
            _failure[0] = "%s: %s failed on the subgoal %d (%s)." % (
                label, getattr(tactic, 'desc', '?'), i,
                _goal_str(get_syms_prems_concl(z)[1][i]))
        return y
    opt = "" if rename is None else ", rename=%s" % ", ".join(
        "%s → %s" % p for p in rename.items())
    return _forward(_tactic(proof, "case(%s, %s%s)" % (
        _index_str(index), getattr(tactic, 'desc', '?'), opt),
        getattr(tactic, 'uses', ()), index), tactic)


def by_all (tactic, index=None, close=False):
    """The tactic applied to every subgoal alone (or to every one
    chosen by index, e.g. a name of subgoals or a pattern), which must
    work on each of them, like all_goals of Lean; it fails, saying
    where, if the tactic fails on one.  With close=True, it must also
    prove each of them (all_goals (tac; done) of Lean).  by_each is
    the one that applies the tactic only where it works."""
    label = "all(%s)" % getattr(tactic, 'desc', '?')
    def proof (z):
        prems = get_syms_prems_concl(z)[1]
        m, n = separate_cond_num(index)
        # (number in z, subgoal)
        if index is None:
            targets = list(enumerate(prems))
        elif n is not None:
            i = get_prems_index(prems, index)
            targets = [] if i is None else [(i, prems[i])]
        else:
            targets = [(j, x) for j, x in enumerate(prems)
                       if formula_match(m, x)]
        if not targets:
            _failure[0] = "%s: no subgoal is chosen by %s." % (
                label, _index_str(index))
            return None
        with _one_definition():
            for j, x in targets:
                i = _find_subgoal(z, x)
                if i is None:
                    continue    # proved with another (the same) subgoal
                _failure[0] = None
                y = _focus_step(tactic, z, i,
                                close=label if close else None, shown=j)
                if y is None:
                    if not (close and _failure[0]):
                        why = " " + _failure[0] if _failure[0] else ""
                        _failure[0] = "%s failed on the subgoal %d" \
                            " (%s).%s" % (label, j, _goal_str(x), why)
                    return None
                z = y
        return z
    opt = ("" if index is None else ", %s" % _index_str(index)) \
        + (", close=True" if close else "")
    return _forward(_tactic(proof, "all(%s%s)" % (
        getattr(tactic, 'desc', '?'), opt),
        getattr(tactic, 'uses', ())), tactic)


def _have_formula (formula, lvs, symbols, x=None):
    # formula of by_have, where the names of the bound variables of the
    # subgoal (x1, or x for x1 when only one is x...) are those
    # variables, and the names of its free symbols those symbols (T of
    # T(iterate(T, k, x)), a Symbol applied, not a SymPy function T).
    if not isinstance(formula, str):
        return sympify(formula)
    from .logic_parser import parse_formula
    names = {}
    if x is not None:
        for v in x.free_symbols:
            if isinstance(v, (Symbol, MatrixSymbol)) \
               and not isinstance(v, (Wild, Dummy)):
                names[str(v.name)] = v
    names.update(dict(_symbols_now[-1]) if _symbols_now else {})
    names.update(symbols or {})
    bases = {}
    for v in lvs:
        bases.setdefault(_base_name(str(v.name)), []).append(v)
    for b, vs in bases.items():
        if b and len(vs) == 1:
            names[b] = vs[0]
    for v in lvs:
        names[str(v.name)] = v
    return parse_formula(formula, symbols=names)


def _stray_names (f, x, lvs):
    # For a formula f of by_have that was not proved: its free symbols
    # that are not in the subgoal x, e.g. i of z(i) for the k of
    # by_sum_congr.
    here = {v for v in occurring_symbols(x) | set(lvs)
            if not isinstance(v, Wild)}
    names = {str(v) for v in here}
    stray = sorted({str(v) for v in f.free_symbols} - names)
    if not stray:
        return ""
    return "  (%s %s not in the subgoal; its variables are %s%s.)" % (
        ", ".join(stray), "is" if len(stray) == 1 else "are",
        ", ".join(str(v) for v in lvs) or "none",
        "".join(", and its other symbols " + s for s in [", ".join(sorted(
            str(v) for v in here - set(lvs)))] if s))


def by_have (formula, by=None, index=0, symbols=None, name=None,
             using=None, goals=None):
    """A step that adds formula as a premise of the subgoal of the
    index (subgoal_tac of Isabelle, have of Lean): ∀xs. H → C becomes
    ∀xs. H ∧ formula → C, and formula must follow from H.  With by (a
    tactic), formula is proved from H by it at once, e.g.
    by_have("X.T*y = X.T*X*bh", by_auto()); otherwise ∀xs. H →
    formula is a new subgoal before it, for the next steps.  formula
    may be a string (parsed with symbols, where the names of the
    variables of the subgoal, as x1 or as x for the only x..., are
    those variables) or a formula.  index chooses the subgoal as in
    by_focus.  The proof by by is part of the proof (its theorems
    are used); explain() shows it in the proof line.

    name names the new premise for the later steps, e.g.
    by_rewrite_asm("ne") (as h1, h2, ... name the premises of a
    Theorem; in by_each, the premise of each subgoal).  using is a
    list of the premises that formula follows from (names, numbers,
    patterns, as asm of by_rewrite); then only they are the premises
    of ∀xs. ... → formula (all of them otherwise).

    goals names the subgoals that remain (see by_name_goal): goals=[a,
    b] names a the subgoal ∀xs. H → formula (without by; None with by)
    and b the subgoal ∀xs. H ∧ formula → C.  (name is the name of the
    premise formula, not of a subgoal.)"""
    cond = pattern_cond(index, symbols)
    text = formula if isinstance(formula, str) else formula_str(formula)
    goals = _goal_list(goals, "have(%s)" % text)
    if goals is not None:
        if len(goals) > 2:
            raise ValueError("have(%s): goals has %d names, but at most 2 "
                             "subgoals remain." % (text, len(goals)))
        if by is not None and goals and goals[0] is not None:
            raise ValueError("have(%s): with by, formula leaves no "
                             "subgoal; give goals=[None, name]." % text)
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        gvs, prems, il = get_syms_prems_concl(z)
        x = prems[i]
        if x.has(Wild):
            _failure[0] = "have(%s): the subgoal has metavariables." % text
            return None
        lvs, xprems, xil = get_syms_prems_concl(x)
        f = _have_formula(formula, lvs, symbols, x)
        if f == True and re.search(r"∨|\\/|\|", text):
            warnings.warn("have(%s): SymPy computes it to True, so it adds "
                          "no premise; to split into its cases, use "
                          "by_cases." % text, stacklevel=2)
        def close (body):
            vs = tuple(v for v in lvs if v in occurring_symbols(body))
            return ForAll(Lambda(vs, body)) if vs else body
        sel = xprems
        if using is not None:
            sel = []
            for u in using:
                a = _named_premise(z, i, u)
                if a is _NoPremise:
                    return None
                j = _premise_index(a, xprems, symbols)
                if j is None:
                    _failure[0] = "have(%s): using %r is not a premise " \
                        "of the subgoal %d (%s)." % (text, u, i,
                                                      _goal_str(x))
                    return None
                if xprems[j] not in sel:
                    sel.append(xprems[j])
        lem = close(Implies(And(*sel), f) if sel else f)
        new = [lem]
        if by is not None:
            st = and_implication_normal_form(lem)
            if st != True:
                z0 = make_proofstate(st)
                _failure[0] = None
                y = by(z0)
                if y is None or get_syms_prems_concl(y)[1]:
                    why = " " + _failure[0] if _failure[0] else ""
                    left = "" if y is None else " (subgoals remain:\n%s)" \
                        % proofstate_str(y, turnstile=True)
                    _failure[0] = "have(%s): %s did not prove %s%s.%s%s" \
                        % (text, getattr(by, 'desc', '?'),
                           formula_str(st, turnstile=True), left,
                           _stray_names(f, x, lvs), why)
                    return None
                if not _is_statement(melt_theorem(y), st):
                    _failure[0] = "have(%s): %s proved %s." % (
                        text, getattr(by, 'desc', '?'),
                        formula_str(melt_theorem(y)))
                    return None
            new = []
        main = close(Implies(And(*xprems, f), xil))
        nprems = prems[:i] + new + [main] + prems[i + 1:]
        r = Implies(And(*nprems), il)
        if gvs:
            r = ForAll(Lambda(gvs, r))
        if name is not None:
            _add_name(name, f, lvs)
        y = and_implication_normal_form(r, free_dummy=False)
        if goals:
            parts = [get_syms_prems_concl(make_proofstate(g))[1]
                     for g in new + [main]]
            if not new:
                parts = [[]] + parts
            _name_new_goals(z, i, y, list(zip(goals, parts)))
        return y
    opts = ([", name=%s" % name] if name is not None else []) \
        + ([", using=[%s]" % ", ".join(str(u) for u in using)]
           if using is not None else []) \
        + ([", goals=%s" % _index_str(goals)] if goals else [])
    desc = "have(%s%s%s%s)" % (text, "" if by is None
                               else ", " + getattr(by, 'desc', '?'),
                               "".join(opts), _index_opt(index))
    t = _tactic(proof, desc, getattr(by, 'uses', ()) if by is not None
                else (), cond)
    if by is not None:
        t = _forward(t, by)
    if name is not None:
        t.defined_names = list(getattr(t, 'defined_names', ())) + [name]
    return t


def _complement (f):
    """The other case of the formula f: b < a for a <= b (the order of
    the real numbers is linear), A for ¬A, and ¬f otherwise."""
    if isinstance(f, Relational) and relation_hyps(f) is not None:
        for c, d in ((LessThan, lambda a, b: StrictLessThan(b, a)),
                     (GreaterThan, StrictLessThan),
                     (StrictLessThan, lambda a, b: LessThan(b, a)),
                     (StrictGreaterThan, LessThan)):
            if isinstance(f, c):
                return d(f.lhs, f.rhs)
    if isinstance(f, Unequality):
        return Equality(f.lhs, f.rhs)
    if isinstance(f, Implies) and f.args[1] == Bot:
        return f.args[0]
    if isinstance(f, Not):
        return f.args[0]
    return neg(f)


def by_cases (formula, name=None, index=0, symbols=None, goals=None):
    """A step that splits the subgoal of the index into the cases of
    formula (by_cases of Lean; rcases le_or_gt a b for a relation;
    since 0.79.0): ∀xs. H → C becomes ∀xs. H ∧ formula → C and ∀xs. H ∧
    ¬formula → C, in this order.  For a relation, the other case is
    written with < or <=: by_cases("[t <= a]") gives t <= a and a < t.
    formula may be any formula, e.g. "P(x)" or "x = y", a string being
    read as in by_have.

        by_steps(by_cases("[t <= a]"), by_all(by_auto(arith=True)))

    name names the new premise, in both cases (or [n1, n2], one for
    each).  goals names the two subgoals (see by_name_goal), e.g.
    goals=["le", "gt"] for by_case("le", ...).  It rests on
    excluded_middle, so on the axiom ccontr."""
    cond = pattern_cond(index, symbols)
    text = formula if isinstance(formula, str) else formula_str(formula)
    goals = _goal_list(goals, "cases(%s)" % text)
    if goals is not None and len(goals) > 2:
        raise ValueError("cases(%s): there are 2 cases, but goals has %d "
                         "names." % (text, len(goals)))
    names = [name, name] if name is None or isinstance(name, str) \
        else list(name)
    if len(names) != 2:
        raise ValueError("cases(%s): name is a name or a list of 2 names."
                         % text)
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        gvs, prems, il = get_syms_prems_concl(z)
        x = prems[i]
        if x.has(Wild):
            _failure[0] = "cases(%s): the subgoal has metavariables." % text
            return None
        lvs, xprems, xil = get_syms_prems_concl(x)
        f = _have_formula(formula, lvs, symbols, x)
        if f == True or f == False:
            _failure[0] = "cases(%s): SymPy computes it to %s, so there " \
                "are no two cases." % (text, f)
            return None
        stray = _stray_names(f, x, lvs)
        if stray:
            _failure[0] = "cases(%s): %s" % (text, stray.strip(" ()"))
            return None
        fs = [f, _complement(f)]
        new = []
        for g in fs:
            body = Implies(And(*xprems, g), xil)
            vs = tuple(v for v in lvs if v in occurring_symbols(body))
            new.append(ForAll(Lambda(vs, body)) if vs else body)
        nprems = prems[:i] + new + prems[i + 1:]
        r = Implies(And(*nprems), il)
        if gvs:
            r = ForAll(Lambda(gvs, r))
        for n, g in zip(names, fs):
            if n is not None:
                _add_name(n, g, lvs)
        y = and_implication_normal_form(r, free_dummy=False)
        if goals:
            _name_new_goals(z, i, y, list(zip(goals, [
                get_syms_prems_concl(make_proofstate(g))[1] for g in new])))
        _notes.append("cases: %s, or %s" % tuple(
            formula_str(g) for g in fs))
        return y
    opts = ([", name=%s" % (name if isinstance(name, str)
                            else _index_str(names))]
            if name is not None else []) \
        + ([", goals=%s" % _index_str(goals)] if goals else [])
    t = _tactic(proof, "cases(%s%s%s)" % (text, "".join(opts),
                                          _index_opt(index)),
                [excluded_middle], cond)
    ds = [n for n in dict.fromkeys(names) if n is not None]
    if ds:
        t.defined_names = ds
    return t


def by_subst (eq, index=0, symbols=None):
    """A step that eliminates a variable by an equation among the
    premises of the subgoal (subst of Lean; since 0.79.0): with z = u
    (or u = z), z a variable that does not occur in u, z is replaced by
    u in the whole subgoal and the equation is dropped.  eq chooses the
    premise: its name, its number, a pattern or the equation, e.g.
    by_subst("z = u").  If both sides are variables, the left one is
    replaced."""
    cond = pattern_cond(index, symbols)
    text = eq if isinstance(eq, (str, int)) else formula_str(eq)
    cell = [eq]
    def resolve (facts):
        if isinstance(eq, str) and eq in facts:
            cell[0] = facts[eq]
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        gvs, prems, il = get_syms_prems_concl(z)
        x = prems[i]
        if x.has(Wild):
            _failure[0] = "subst(%s): the subgoal has metavariables." % text
            return None
        lvs, xprems, xil = get_syms_prems_concl(x)
        a = _named_premise(z, i, cell[0])
        if a is _NoPremise:
            return None
        if isinstance(a, str) and not _is_name(a):
            # The equation itself first, then as a pattern.
            try:
                f = _have_formula(a, lvs, symbols, x)
            except Exception:
                f = None
            if f in xprems:
                a = f
        j = _premise_index(a, xprems, symbols)
        if j is None:
            _failure[0] = "subst(%s): no such premise in the subgoal %d " \
                "(%s)." % (text, i, _goal_str(x))
            return None
        e = xprems[j]
        def var (l, r):
            return isinstance(l, (Symbol, MatrixSymbol)) \
                and not isinstance(l, Wild) and l not in occurring_symbols(r) \
                and l not in _shape_symbols([p for p in xprems + [xil]])
        if not isinstance(e, Equality) or isinstance(e.lhs, Boolean) \
                and not isinstance(e.lhs, Symbol):
            _failure[0] = "subst(%s): the premise %s is not an equation." \
                % (text, formula_str(e))
            return None
        if var(e.lhs, e.rhs):
            v, t = e.lhs, e.rhs
        elif var(e.rhs, e.lhs):
            v, t = e.rhs, e.lhs
        else:
            _failure[0] = "subst(%s): neither side of %s is a variable " \
                "that does not occur in the other (rewrite with " \
                "by_rewrite_asm)." % (text, formula_str(e))
            return None
        rest = xprems[:j] + xprems[j + 1:]
        new = xreplace_avoiding(Implies(And(*rest), xil) if rest else xil,
                                {v: t})
        vs = tuple(w for w in lvs if w in occurring_symbols(new))
        new = ForAll(Lambda(vs, new)) if vs else new
        nprems = prems[:i] + [new] + prems[i + 1:]
        r = Implies(And(*nprems), il)
        if gvs:
            r = ForAll(Lambda(gvs, r))
        return and_implication_normal_form(r, free_dummy=False)
    t = _tactic(proof, "subst(%s%s)" % (text, _index_opt(index)), [], cond)
    t.resolve = resolve
    return t


def by_name (name, asm, index=0, symbols=None):
    """A step that names a premise of the subgoal of the index, for the
    later steps (e.g. by_rewrite_asm("d"), using=["d"] of by_have),
    and changes nothing else.  asm chooses the premise as asm of
    by_rewrite: a number, a pattern (e.g. "_ - _ = 0"), a formula or a
    name.  by_each(by_name("d", "_ - _ = 0")) names the premise of
    that form in every subgoal that has one."""
    cond = pattern_cond(index, symbols)
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        lvs, xprems, xil = get_syms_prems_concl(x)
        a = _named_premise(z, i, asm)
        if a is _NoPremise:
            return None
        j = _premise_index(a, xprems, symbols)
        if j is None:
            _failure[0] = "name(%s, %s): no premise of the subgoal %d " \
                "(%s) is so." % (name, asm, i, _goal_str(x))
            return None
        _add_name(name, xprems[j], lvs)
        return z
    return _tactic(proof, "name(%s, %s%s)" % (
        name, asm if isinstance(asm, (str, int)) else formula_str(asm),
        _index_opt(index)), (), cond)


def by_name_goal (name, index=0, symbols=None):
    """A step that names the subgoal of the index (a number, a pattern,
    a condition, or a name of subgoals) for the later steps, and
    changes nothing else (as the tags of the goals of Lean, case names
    of Isabelle).  The name follows the subgoal: the subgoals that a
    later step makes of it (by a rule, a rewrite, by_have, by_focus,
    by_each, ...) are named so too.  index=("goal", "g1") chooses the
    (first) subgoal named g1, and so does index="g1", where a name of
    subgoals comes before a pattern; ["g1", -1] chooses the last one,
    and by_each(tactic, "g1") all of them.  by_each(by_name_goal("s",
    "G(_)")) names every subgoal of that form (the naming in one
    by_each or by_all is one definition).  A name given again in a
    later step replaces the subgoals it named before: to keep them,
    give the new ones another name.  The names are those of the proof
    that runs (verify), and are found up to the names of the bound
    variables; goal_names(z) shows which subgoals of a proofstate z
    each names."""
    cond = pattern_cond(index, symbols)
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        x = get_syms_prems_concl(z)[1][i]
        _add_goal_name(name, x, _new_definition())
        _name_events[0] += 1
        return z
    return _tactic(proof, "name_goal(%s%s)" % (
        name, "" if index == 0 else ", %s" % _index_str(index)), (), cond)


def _rename_target (lvs, old):
    for v in lvs:
        if str(v.name) == old:
            return v
    l = [v for v in lvs if _base_name(str(v.name)) == old]
    return l[0] if len(l) == 1 else None


def by_rename (old, new=None, index=0, symbols=None):
    """A step that renames variables of the subgoal of the index
    (rename_tac of Isabelle): by_rename("x1", "y"), or several at
    once by a dict, by_rename({"x1": "y", "y1": "z"}).  old is the
    name of a variable of the subgoal (∀x1 ... ⊢ ...), or x for the
    only variable x, x1, ...  If the new name is used in the
    proofstate already, a number is added (y1, y2, ...), as the names
    of the variables of a proofstate are all distinct.  The names of
    premises (by_name, h1, ...) still find them."""
    pairs = list(old.items()) if isinstance(old, dict) else [(old, new)]
    cond = pattern_cond(index, symbols)
    def proof (z):
        from .unif_tools import renamed_symbol
        from .matrix_symbol import fresh_symbols
        i = _pick(z, cond)
        if i is None:
            return None
        gvs, prems, il = get_syms_prems_concl(z)
        x = prems[i]
        lvs, xprems, xil = get_syms_prems_concl(x)
        used = {str(a.name) for a in z.atoms(Symbol, MatrixSymbol)}
        newname = {}
        for o, n in pairs:
            v = _rename_target(lvs, o)
            if v is None:
                _failure[0] = "rename: the subgoal %d (%s) has no variable" \
                    " %s." % (i, _goal_str(x), o)
                return None
            cand, k = n, 0
            while cand in used - {str(v.name)} or cand in newname.values():
                k += 1
                cand = "%s%d" % (n, k)
            newname[v] = cand
        used_after = used - {str(v.name) for v in newname}
        if any(c in used_after for c in newname.values()):
            return None
        d = fresh_symbols(list(lvs), lambda w, v: renamed_symbol(
            w, newname[v]) if v in newname else w)
        body = Implies(And(*xprems), xil) if xprems else xil
        nx = ForAll(Lambda(tuple(d[v] for v in lvs), body.xreplace(d)))
        nprems = prems[:i] + [nx] + prems[i + 1:]
        r = Implies(And(*nprems), il)
        if gvs:
            r = ForAll(Lambda(gvs, r))
        return and_implication_normal_form(r, free_dummy=False)
    desc = ", ".join("%s → %s" % p for p in pairs)
    return _tactic(proof, "rename(%s%s)" % (desc, _index_opt(index)), (),
                   cond)


def by_each (tactic, index=None):
    """The tactic applied to every subgoal alone (or to every one
    that matches index, a pattern or a condition), where it works,
    like any_goals of Lean; it fails if it works nowhere.  E.g.
    by_each(by_auto(clos, e_in)) proves the side conditions that it
    can, by_each(by_auto(clos), "G(_)") those of the form G(...), and
    by_each(by_rewrite(id_l)) rewrites every subgoal where id_l
    applies.  An index with a number chooses one subgoal."""
    def proof (z):
        prems = get_syms_prems_concl(z)[1]
        m, n = separate_cond_num(index)
        if index is None:
            targets = list(prems)
        elif n is not None:
            i = get_prems_index(prems, index)
            targets = [] if i is None else [prems[i]]
        else:
            targets = [x for x in prems if formula_match(m, x)]
        done = False
        with _one_definition():
            for x in targets:
                i = _find_subgoal(z, x)
                if i is None:
                    continue
                y = _focus_step(tactic, z, i)
                if y is not None:
                    z, done = y, True
        return z if done else None
    opt = "" if index is None else ", %s" % _index_str(index)
    return _forward(_tactic(proof, "each(%s%s)" % (
        getattr(tactic, 'desc', '?'), opt),
        getattr(tactic, 'uses', ())), tactic)


def _side (side):
    # The predicate "side proves the condition" for the rewrites.
    if side is None:
        return None
    return lambda c: _solves(side, c)


def _side_desc (side):
    return "" if side is None else ", side=%s" % getattr(side, 'desc', '?')


def by_auto (*rules, depth=6, max_nodes=2000, safe=(), index=None,
             forward=False, arith=False):
    """A proof by the auto tactic with rules (Theorem's or formulas).

    A rule whose conclusion is an And or an Equivalent (a definition
    A <-> B) is used as its parts.  safe is a list of (rule,
    elim_index) given to auto.  Use SAFE for the eliminations of
    Exists and Or in assumptions.  With safe, a Theorem among rules
    whose conclusion is an Exists or an Or is also used in its
    elimination form (see _elim_rule), which is proved from it, so
    that its conclusion can be used forward (obtain of Isabelle).  A
    proof must use only theorems proved before (no circularity).

    With index, only the subgoal of the index is proved (and removed);
    the others remain, e.g. the main subgoal after the conditions of
    a rewrite.  Otherwise all the subgoals must be proved.  index may
    be a pattern, e.g. index="G(_)" (see "Choosing subgoals" of
    docs/fol.md).

    With forward=True, if the search fails, it is tried again with the
    rules also used forward: a premise P(t) of a subgoal instantiates
    a rule ∀ws. P(ws) ∧ ... → Q, whose instance Q' becomes a premise
    (frule of Isabelle), e.g. inside(A, sqrt(u)*x) gives
    Trace(u*x.T*A*x) <= 1 by ∀M y. inside(M, y) ↔ [Trace(y.T*M*y) <= 1],
    whose conclusion does not show y.

    With arith=True (since 0.74.0), at each step of the search the
    subgoals that by_linarith(inst=True) proves are removed: linear
    arithmetic from the premises, with the ∀ premises and the rules
    at the terms of the subgoal (as grind of Lean, or auto of
    Isabelle with its arithmetic).

    A goal ⊥ with a premise that is an inequality is always
    tried as the complementary inequality (a <= b for a > b).
    """
    # In a Proof, a name of a fact (by_auto("h1")) adds the fact to
    # the facts used, as a premise (see Proof.have).
    names = [r for r in rules if isinstance(r, str) and _is_name(r)]
    rules = tuple(r for r in rules if r not in names)
    elims = [e for e in (_elim_rule(r, safe) for r in rules)
             if e is not None]
    resolved = [False]
    def proof (z):
        missing = [u for u in names if not resolved[0]
                   and not _is_premise_name(u)]
        if missing:
            raise ValueError("by_auto(%s): no fact or premise is named so "
                             "(names are those of a Proof, h1, h2, ... of "
                             "a Theorem, or by_have(..., name=...))."
                             % ", ".join(repr(u) for u in missing))
        # A rule that is the subgoal itself (e.g. one with function
        # variables, which resolution lifts badly).
        for r in rules:
            y = _close_by(z, _st(r))
            if y is not None and not get_syms_prems_concl(y)[1]:
                return y
        closer = _ArithCloser(rules) if arith else None
        path = auto(z, _rules(list(rules) + elims), depth=depth,
                    max_nodes=max_nodes, trace=True,
                    safe=[(_st(r), i) for r, i in safe], forward=forward,
                    closer=closer)
        if path is None:
            _free_rule_hint(z, list(rules) + [r for r, i in safe])
            if _failure[0] is None:
                _failure[0] = _auto_progress(z, rules, safe)
            return None
        if closer is not None:
            closer.note(path)
        _note_linear(path)
        return path[-1]
    fopt = (["forward=True"] if forward else []) \
        + (["arith=True"] if arith else [])
    desc = "auto(%s)" % ", ".join(names + [_name(r) for r in rules] + fopt)
    cond = index
    if cond is not None:
        whole = proof
        def proof (z):
            i = _pick(z, cond)
            return None if i is None else _focus_step(whole, z, i)
        desc = "auto(%s)" % ", ".join(names + [_name(r) for r in rules]
                                      + fopt
                                      + ["index=%s" % _index_str(index)])
    t = _tactic(proof, desc, list(rules) + [r for r, i in safe] + elims,
                cond)
    t.fact_names = names
    def resolve (facts):
        resolved[0] = True
    t.resolve = resolve
    return t


def _free_rule_hint (z, rules):
    # A lemma whose variables are free (∀a b. forgotten) applies only
    # to those very symbols: say so when they are not in the subgoal.
    # The advice to write ∀a. is right only if the lemma was proved
    # for any a: not for an axiom (e is the unit of the group, psd a
    # predicate that the axioms define), nor for a symbol that is free
    # in an axiom or a ledger fact that the lemma rests on.
    zs = {str(v.name) for v in z.free_symbols}
    hints = []
    for r in rules:
        if not isinstance(r, Theorem) or r.kind not in ("theorem",
                                                        "instance"):
            continue
        f = _st(r)
        if not isinstance(f, Basic):
            continue
        fixed = {Bot} | {a.function for a in f.atoms(Apply, PredApply)}
        for u in r.dependencies():
            if u.kind in ("axiom", "ledger"):
                fixed |= _st(u).free_symbols
        fixed = {str(v) for v in fixed}
        fs = sorted({str(v.name) for v in f.free_symbols
                     if isinstance(v, (Symbol, MatrixSymbol))
                     and not isinstance(v, (Wild, Dummy))} - zs - fixed)
        if fs:
            hints.append("%s has the free symbols %s, which are not in "
                         "the subgoal: it holds only for them (write "
                         "∀%s. to use it for other terms)"
                         % (_name(r), ", ".join(fs), " ".join(fs)))
    if hints:
        _failure[0] = "auto found no proof; " + "; ".join(hints) + "."


def _less_form (f):
    # f with a >= b and a > b written b <= a and b < a.
    return f.xreplace({r: r.reversed for r in f.atoms(
        GreaterThan, StrictGreaterThan)}) if isinstance(f, Basic) else f


def _same_proof (rule):
    """The proof of a statement from rule, a Theorem or a formula that
    says the same (a Theorem given as cite=): by_auto, with the
    inequalities of both turned to <= and <.  The search is short: the
    rule is applied once or twice, and with a rule like le_trans a
    long one takes minutes to fail."""
    whole = by_auto(rule, max_nodes=30)
    def proof (z):
        gvs, prems, il = get_syms_prems_concl(z)
        nprems = [_less_form(p) for p in prems]
        f = _less_form(_st(rule))
        if nprems == prems and f == _st(rule):
            return whole(z)
        r = Implies(And(*nprems), il) if nprems else il
        if gvs:
            r = ForAll(Lambda(gvs, r))
        y = by_auto(f, max_nodes=30)(
            and_implication_normal_form(r, free_dummy=False))
        if y is not None:
            _notes.append("a >= b was read as b <= a (and > as <)")
        return y
    return _tactic(proof, whole.desc, [rule])


def _bound_kinds (f):
    # The kinds of the bound variables of f, e.g. ["integer
    # nonnegative"], for the message of a cite= that
    # does not fit.
    return sorted({" ".join(sorted(
        k for k in kind(v) if not (k == "rational" and v.is_integer)))
        for q in f.atoms(AppliedPredicate) if is_quantifier(q)
        for v in q.arguments[0].signature if kind(v)})


def _auto_advice (x, rules, safe):
    # What by_auto(*rules, safe=safe) lacks for the subgoal x: it uses
    # only the rules given.
    lvs, prems, concl = get_syms_prems_concl(x)
    given = {r.name for r in rules if isinstance(r, Theorem)}
    r = []
    if isinstance(concl, Or) and not given & {"disjI1", "disjI2"}:
        r.append("by_auto uses only the rules given: for the ∨ of the "
                 "conclusion give disjI1 and disjI2 (or use by_tauto()).")
    if any(isinstance(p, Or) for p in prems) and not safe:
        r.append("To split the ∨ among the premises, give safe=SAFE.")
    for p in prems:
        if isinstance(p, Implies) and p.args[1] == Bot and all(
                _known(a, prems) for a in And.make_args(p.args[0])) \
                and concl != Bot and "botE" not in given:
            r.append("The premises contradict each other; give botE (or "
                     "use by_tauto()).")
            break
    # Also under ∀, with the names as written (a for a2).
    def open_ (p):
        if not is_ForAll(p):
            return p
        vs, body = get_forall_symbols(p)
        return body.xreplace({v: Symbol(
            _base_name(str(v.name)), **v.assumptions0) for v in vs
            if isinstance(v, Symbol) and not isinstance(v, Dummy)
            and _base_name(str(v.name))})
    prems = [open_(p) for p in prems]
    for p in prems:
        if isinstance(p, Implies) and p.args[1] != Bot:
            a = p.args[0]
            b = _complement(a)
            if any(isinstance(q, Implies) and q != p
                   and _known(b, And.make_args(q.args[0])) for q in prems):
                r.append("To split into the cases %s and %s, use "
                         "by_cases(%r) before." % (
                             formula_str(a), formula_str(b),
                             formula_str(a) if not isinstance(a, Relational)
                             else "[%s]" % formula_str(a)))
                break
    return r


def _auto_progress (z, rules, safe=()):
    # What by_auto says when it fails: a rule that would apply without
    # the assumptions of its variables, and the subgoals that the safe
    # steps leave (since 0.74.0), or None.
    why = []
    try:
        if len(rules) <= 10:
            for r in rules:
                for f in _rules([r]):
                    if resolve_implications(z, f, index=0) is None:
                        h = _assumption_hint(f, lambda g:
                            resolve_implications(z, g, index=0)
                            is not None, _name(r))
                        if h is not None:
                            why.append(h)
        y, used = _safe_steps(z, False)
        for x in get_syms_prems_concl(y)[1] or get_syms_prems_concl(z)[1]:
            for h in _auto_advice(x, rules, safe):
                if h not in why:
                    why.append(h)
        if y != z and get_syms_prems_concl(y)[1]:
            why.append("After the safe steps (by_safe) there remain:\n%s"
                       % proofstate_str(y, turnstile=True))
    except Exception:
        pass
    return "auto found no proof.  " + "  ".join(why) if why else None


def _same_formula (p, q):
    return p == q or type(p) == type(q) and _same_up_to_bound(p, q)


def _known (f, fs):
    # a > b and b < a are the same.
    f = _less_form(f)
    return any(_same_formula(f, _less_form(g)) for g in fs)


def _safe_premises (z):
    # One step on the premises of a subgoal: it is proved when its
    # conclusion or ⊥ is one of them; A → B (or A <-> B) with A among
    # them becomes B.  None if there is nothing to do.
    gvs, prems, il = get_syms_prems_concl(z)
    for i, x in enumerate(prems):
        lvs, xprems, xil = get_syms_prems_concl(x)
        new = None
        if Bot in xprems or _known(xil, xprems):
            new = []
        else:
            for k, p in enumerate(xprems):
                rest = xprems[:k] + xprems[k + 1:]
                q = None
                if isinstance(p, Implies):
                    *hs, c = p.args
                    hs = [a for h in hs for a in And.make_args(h)]
                    if all(_known(h, rest) for h in hs):
                        q = c
                elif isinstance(p, Equivalent) and len(p.args) == 2:
                    a, b = p.args
                    q = b if _known(a, rest) else a if _known(b, rest) \
                        else None
                if q is not None:
                    y = Implies(And(*rest, q), xil)
                    new = [ForAll(Lambda(lvs, y)) if lvs else y]
                    break
        if new is None:
            continue
        nprems = prems[:i] + new + prems[i + 1:]
        r = Implies(And(*nprems), il) if nprems else il
        if gvs:
            r = ForAll(Lambda(gvs, r))
        return and_implication_normal_form(r, free_dummy=False)
    return None


def _safe_steps (z, cases, max_steps=200):
    # (the proofstate after the safe steps, the theorems used).
    used = []
    rules = [(r, k) for r, k in SAFE if cases or k == Exists]
    for n in range(max_steps):
        y = split_goals(z)
        if y is None:
            y = _safe_premises(z)
        if y is None:
            for r, k in rules:
                y = eresolve_implications(z, r.statement, elim_index=k,
                                          rigid=True)
                if y is not None:
                    if r not in used:
                        used.append(r)
                    break
        if y is None or y == z or collapsed(z, y):
            break
        z = y
    return z, used


def by_safe (index=None, cases=False):
    """A step that takes the subgoals apart by the safe rules only and
    leaves what remains (clarify of Isabelle; since 0.74.0): → and ∀ of
    the conclusion and ∧ of the premises (which the normal form does),
    ∧ and <-> of the conclusion (a subgoal for each part), an ∃ among
    the premises (its witness becomes a variable), a premise A → B (or
    A <-> B) with A among the premises (it becomes B); a subgoal whose
    conclusion, or ⊥, is a premise is proved.  With cases=True, also ∨
    among the premises (a subgoal for each case; safe of Isabelle).
    Nothing that may lose the proof is done: no ∀ premise is
    instantiated, and no witness or side of ∨ is chosen.

    It works on all the subgoals, or on the one chosen by index, and
    does not fail when there is nothing to do, so that the next step
    can be by_all(by_linarith()).  With verify(verbose=True) the
    subgoals that remain are shown."""
    def steps (z):
        y, used = _safe_steps(z, cases)
        _used_now.extend(u for u in used if u not in _used_now)
        if y == z:
            # Not a failure (also in by_all): as a step that only names.
            _name_events[0] += 1
        return y
    proof = steps
    if index is not None:
        def proof (z):
            i = _pick(z, index)
            return None if i is None else _focus_step(steps, z, i)
    opts = ([_index_str(index)] if index is not None else []) \
        + (["cases=True"] if cases else [])
    return _tactic(proof, "safe(%s)" % ", ".join(opts), [], index)


def _is_name (text):
    return re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.]*", text) is not None


# The steps closed by linear_multiple (moving terms across =) in the
# last verify, for explain.
_notes = []
# The theorems used in the last verify that the tactics did not name
# beforehand (by_simp's default rules), added to the uses of the theorem.
_used_now = []


def _note_linear (path):
    for p, q in zip(path, path[1:]):
        for r, (g, h, c) in iter_linear_equations(p):
            if r == q:
                _notes.append("linear: %s from %s, as A - B = %s*(L - R)"
                              " by SymPy's expansion"
                              % (formula_str(g), formula_str(h), c))
                break


def by_rule (th, index=0, num=0, goals=None):
    """A step that resolves the subgoal of the index with the theorem
    th (backward reasoning, rule of Isabelle).  It may leave subgoals,
    so use it in by_steps.  index may be a pattern of the subgoal (see
    "Choosing subgoals" of docs/fol.md).

    goals names the subgoals made of the premises of th, in the order
    written (see by_name_goal): e.g. goals=["ab", "bc"] for ∀a b c.
    L(a, b) ∧ L(b, c) → L(a, c); None in it names none."""
    cond = index
    goals = _goal_list(goals, "rule(%s)" % _name(th))
    def apply (z, i, rule):
        for r in _rules([rule]):
            y = resolve_implications(z, r, index=i, num=num)
            if y is not None:
                return y
        return None
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        y = apply(z, i, th)
        if y is None and _failure[0] is None:
            _failure[0] = _assumption_hint(
                and_implication_normal_form(_st(th)),
                lambda g: apply(z, i, g) is not None, "rule(%s)" % _name(th))
        if y is not None and goals:
            cases = _rule_cases(th, goals, "rule(%s)" % _name(th))
            _name_new_goals(z, i, y, [
                (g, _new_subgoals(z, i, apply(z, i, c)))
                for g, c in zip(goals, cases)])
        return y
    opt = "" if not goals else ", goals=%s" % _index_str(goals)
    return _tactic(proof, "rule(%s%s%s)" % (_name(th), _index_opt(index),
                                            opt), [th], cond)


def by_rewrite (eq, index=None, reverse=False, num=0, occurrence=None,
                side=None, at=None, asm=None, symbols=None):
    """A step that rewrites the conclusion of the subgoal of the index
    by the equation theorem eq (see logic_tools.rewrite_goal).  All
    occurrences of the first subterm that matches are rewritten, or
    those chosen by occurrence (a number from 0, or a list).  It may
    leave subgoals, so use it in by_steps.

    The conditions of a conditional eq (∀ws. C → l = r) become
    subgoals before the rewritten one.  side is a tactic (e.g.
    by_auto(clos)) that tries to prove each of them on the spot; the
    ones that it does not prove remain.  A negative index counts from
    the end.

    index may be a pattern of the subgoal, e.g. "_ = inv(_)" (see
    "Choosing subgoals" of docs/fol.md).  at is the region to rewrite
    in, chosen among the subterms as the subgoal by index: a pattern
    of the terms, with _ for any term, e.g. at="F(_)", with a number
    for the n-th of them, e.g. at=["F(_)", 1], a condition, or a term
    with Wild's.  occurrence is "one" (the default): the first instance of
    the equation, at all its occurrences, or a number or a list of
    them; "any": every instance, each by its own instance of eq;
    "all": the same, but all must be rewritten.  asm
    rewrites a premise of the subgoal instead of its conclusion (rw
    ... at h of Lean): chosen as the subgoal by index (its number, a
    pattern of it, e.g. asm="G(_)", ...), the formula, or in a Proof
    the name of a fact (e.g. asm="h3").  symbols are names for the
    patterns (of index, at and asm) in addition to those of the
    subgoal.

    An at= whose outer pattern has ⊢ (or |-), the arrow of the
    subgoal ("⊢ C", "X ⊢", "X ⊢ C", or ("in", that, inner)), chooses
    by the shape of the subgoal, as index does, and its regions are
    the sides written: "⊢ C" the conclusion, "X ⊢" the premises that
    match X (rewritten without asm=), "X ⊢ C" both ("_ ⊢ _" the
    whole).  E.g. at=("in", "(P(_) → _) ⊢", "P(_)") is P(…) in a
    premise P(…) → ….  Without index, such an at= chooses the first
    subgoal where it applies."""
    cond = pattern_cond(0 if index is None else index, symbols)
    cell = [asm]
    def resolve (facts):
        if isinstance(asm, str) and asm in facts:
            cell[0] = facts[asm]
    def attempt (z, i, a, st=None):
        return rewrite_goal(z, _st(eq) if st is None else st, index=i,
                            reverse=reverse, num=num,
                            occurrence=occurrence, side=_side(side),
                            at=at, asm=a, symbols=symbols)
    def proof (z):
        i = _pick_at(z, cond, index, at, cell[0], symbols)
        if i is None:
            return None
        a = _named_premise(z, i, cell[0])
        if a is _NoPremise:
            return None
        y = _why(attempt(z, i, a), at)
        if y is None and _failure[0] is None:
            _failure[0] = _rewrite_hint(z, i, attempt, _name(eq),
                                        _st(eq), a)
        return y
    opt = _occ_opt(occurrence)
    opt += _index_opt(index) + _asm_opt(at, asm)
    t = _tactic(proof, "rewrite%s(%s%s%s)" % (
        "_rev" if reverse else "", _name(eq), opt, _side_desc(side)),
        [eq] + list(getattr(side, 'uses', ())), cond)
    t.resolve = resolve
    return t


def by_rewrite_asm (num=0, index=None, reverse=False, occurrence=None,
                    symbols=None, side=None, at=None, asm=None):
    """A step that rewrites the conclusion of the subgoal of the index
    by its own premise, the num-th equation among its premises, e.g.
    an induction hypothesis (see
    logic_tools.rewrite_goal_by_assumption).  The premise may be
    quantified or conditional (ForAll ws. C -> l = r, e.g. an axiom
    assumed in a Proof); then it rewrites as by_rewrite does.  num may
    also be the premise itself (the premises are numbered in the
    order of the normal form): a formula, or a string, which is the
    name of a fact in a Proof (e.g. "h6") or else a formula parsed
    with symbols.  side, at and asm are as in by_rewrite; with
    asm, the premise asm is rewritten by another premise (and num
    counts the equations among the others).  An at= by shape (see
    by_rewrite) rewrites the other premises too, and without index
    chooses the subgoal."""
    if isinstance(num, Theorem):
        raise TypeError(
            "by_rewrite_asm rewrites by a premise of the subgoal, but %s "
            "is a theorem; to rewrite a premise by a theorem, use "
            "by_rewrite(%s, asm=...)." % (num.name, num.name))
    cond = pattern_cond(0 if index is None else index, symbols)
    cell = [num, asm]
    def resolve (facts):
        if isinstance(num, str) and num in facts:
            cell[0] = facts[num]
        if isinstance(asm, str) and asm in facts:
            cell[1] = facts[asm]
    def proof (z):
        i = _pick_at(z, cond, index, at, cell[1], symbols)
        if i is None:
            return None
        n = _named_premise(z, i, cell[0])
        a = _named_premise(z, i, cell[1])
        if n is _NoPremise or a is _NoPremise:
            return None
        if isinstance(n, str):
            from .logic_parser import parse_formula
            if _is_name(n) and n not in (symbols or {}):
                _failure[0] = "No premise is named %s (names are those " \
                    "of a Proof, h1, h2, ... of a Theorem, or " \
                    "by_have(..., name=...))." % n
                return None
            n = parse_formula(n, symbols=symbols)
        return _why(rewrite_goal_by_assumption(z, index=i, num=n,
                                               reverse=reverse,
                                               occurrence=occurrence,
                                               side=_side(side),
                                               at=at, asm=a,
                                               symbols=symbols),
                    at)
    arg = num if isinstance(num, (int, str)) else formula_str(num)
    t = _tactic(proof, "rewrite%s_asm(%s%s%s%s%s)" % (
        "_rev" if reverse else "", arg, _occ_opt(occurrence),
        _index_opt(index),
        _asm_opt(at, asm), _side_desc(side)),
        list(getattr(side, 'uses', ())), cond)
    t.resolve = resolve
    return t


def _occ_opt (occurrence):
    if occurrence is None:
        return ""
    return ", occurrence=%r" % (occurrence,)


def _rewrite_hint (z, i, attempt, name, st, asm):
    # Why rewrite(name) did not apply to the conclusion of the subgoal
    # i (or to its premise asm): where it does apply (a premise, or
    # another subgoal), or that it would without the assumptions of
    # its variables (e.g. a real=True variable and M[i, j], which is
    # not known to be real).
    try:
        prems = get_syms_prems_concl(z)[1]
        sub = prems[i]
        inner = get_syms_prems_concl(sub)[1]
        if asm is None:
            for k, p in enumerate(inner):
                if attempt(z, i, k) is not None:
                    return ("rewrite(%s) does not apply to the "
                            "conclusion of the subgoal %d (%s), but to "
                            "its premise %s; rewrite it with asm=%d (or "
                            "a pattern of it)." % (
                                name, i, _goal_str(sub),
                                formula_str(p), k))
            for j in range(len(prems)):
                if j != i and attempt(z, j, None) is not None:
                    return ("rewrite(%s) does not apply to the subgoal "
                            "%d (%s), but to the subgoal %d (%s); choose "
                            "it with index= (or by_each)."
                            % (name, i, _goal_str(sub), j,
                               _goal_str(prems[j])))
        return _assumption_hint(
            st, lambda g: attempt(z, i, asm, g) is not None,
            "rewrite(%s)" % name)
    except Exception:
        pass
    return None


def _assumption_hint (st, works_with, label):
    # That the step label with the theorem st would work without the
    # assumptions of its variables, or None; works_with(formula) tells
    # whether it works with another formula.
    try:
        vs = get_syms_prems_concl(st)[0]
        assumed = [v for v in vs if isinstance(v, Symbol)
                   and not isinstance(v, Wild)
                   and any(val for k, val in v.assumptions0.items()
                           if k != "commutative")]
        if not assumed:
            return None
        def works (drop):
            plain = st.xreplace({v: Symbol(v.name) for v in drop})
            return works_with(and_implication_normal_form(plain))
        if not works(assumed):
            return None
        # Keep the assumptions that do not matter.
        drop = list(assumed)
        for v in assumed:
            if works([w for w in drop if w != v]):
                drop.remove(v)
        def orig (v):
            # The main assumptions (the others follow).
            d = v.assumptions0
            ks = [k for k in ("integer", "positive", "negative",
                              "nonnegative", "nonpositive",
                              "nonzero", "real") if d.get(k)]
            if "integer" in ks or len(ks) > 1:
                ks = [k for k in ks if k != "real"]
            return ", ".join("%s=True" % k for k in ks) or "assumptions"
        # A natural number etc. is a condition of the theorem, not to be
        # dropped; that a term is real is only not known to SymPy.
        if any(kind(v) for v in drop):
            what = "give the variable there the same assumptions, or add " \
                "what it is as a premise (n ∈ S.Naturals0, [x > 0])"
        else:
            what = "(e.g. an entry M[i, j] is not known to be real, nor " \
                "is 1/n for an integer n that may be 0).  Write such " \
                "variables of the theorem without assumptions, give the " \
                "term its assumptions (n with positive=True), or give " \
                "the value by instance(...)"
        return ("%s would apply if %s %s had no assumptions (%s): a term "
                "there is not known to satisfy them%s%s." % (
                    label, "its variable" if len(drop) == 1
                    else "its variables",
                    " ".join(str(v) for v in drop),
                    "; ".join("%s: %s" % (v, orig(v)) for v in drop),
                    " " if what.startswith("(") else "; ", what))
    except Exception:
        pass
    return None


def _why (y, at):
    # The reason why a rewrite with at= failed, for Theorem.verify.
    from . import logic_tools
    if y is None and at is not None and logic_tools._rewrite_failure[0]:
        _failure[0] = logic_tools._rewrite_failure[0]
    logic_tools._rewrite_failure[0] = None
    return y


def _find_subgoal (z, x):
    # The index of the subgoal x of z, up to the names of the bound
    # variables, or None.
    from .hounif import ho_unify
    for i, p in enumerate(get_syms_prems_concl(z)[1]):
        if p == x or any(d == {} for d in itertools.islice(ho_unify(p, x),
                                                           10)):
            return i
    return None


def by_induct (rule, var, index=0, joint=None, goals=None):
    """A step of induction on the bound variable named var of the
    subgoal of the index, like induct of Isabelle.

    rule is an induction theorem (usually an axiom of your own) with
    one predicate variable, e.g.

      nat_induct: ∀Phi k. Phi(0) ∧ (∀j. Phi(j) → Phi(j + 1)) → Phi(k)

    The variable is the one named var, or else the one whose name is
    var with a number (k1, as the proofstate renames), or else the only
    bound variable.  The predicate variable is instantiated with
    Lambda(var, C), where C
    is the conclusion of the subgoal (with the premises that contain
    var), and the subgoal is resolved with the instance.  The subgoals
    of the base case and of the step remain.

    index chooses the subgoal as in the other tactics (a number, a
    pattern or a condition; see "Choosing subgoals").  joint is
    instead a list of subgoals (each chosen as by index), which are
    proved by one induction on the conjunction of them, e.g. [0, 1]
    for ∀k. A(k) ∧ B(k), which the proofstate splits into the subgoals
    ∀k. A(k) and ∀k1. B(k1) (a loop invariant whose step needs both).
    The variable of each of them is the one named var, or else the
    one whose name is var with a number (k1), or else its only bound
    variable.  (index=[0, 1], a list of numbers only, is the
    older way to write joint=[0, 1].)

    goals names the subgoals made of the premises of rule, in the
    order written (see by_name_goal): e.g. goals=["base", "step"] for
    nat_induct above.  Nothing is named otherwise.
    """
    if not isinstance(rule, Theorem):
        rule = Theorem("induction", rule, axiom=True)
    pvs = [v for v in rule.variables()
           if any(a.function == v for a in rule.statement.atoms(PredApply))]
    if len(pvs) != 1:
        raise ValueError("%s must have one predicate variable." % rule.name)
    if isinstance(index, list) and index \
       and all(isinstance(i, int) for i in index):
        warnings.warn("by_induct(index=%r) is deprecated; use joint=%r."
                      % (index, index), DeprecationWarning, stacklevel=2)
        if joint is not None:
            raise ValueError("by_induct: index and joint are both lists.")
        index, joint = 0, index
    if joint is not None and index != 0:
        raise ValueError("by_induct: give index or joint, not both.")
    joined = joint is not None
    if joined and not isinstance(joint, (list, tuple)):
        raise ValueError("by_induct: joint is a list of subgoals.")
    idxs = list(joint) if joined else [index]
    if all(isinstance(i, int) for i in idxs) and len(set(idxs)) != len(idxs):
        raise ValueError("index has the same subgoal twice.")
    def variable (lvs, first):
        # A matrix is never the variable of the induction (on a number).
        lvs = [v for v in lvs if not isinstance(v, MatrixSymbol)]
        ks = [v for v in lvs if str(v.name) == var]
        if not ks:
            ks = [v for v in lvs if _base_name(str(v.name)) == var] \
                or (list(lvs) if len(lvs) == 1 else [])
        return ks[0] if len(ks) == 1 else None
    goals = _goal_list(goals, "induct(%s)" % rule.name)
    def proof (z):
        y = run(z, rule)
        if y is not None and goals:
            ii = [get_prems_index(get_syms_prems_concl(z)[1], i)
                  for i in idxs]
            cases = [Theorem(rule.name, c, axiom=True) for c in
                     _rule_cases(rule, goals, "induct(%s)" % rule.name)]
            _name_new_goals(z, ii, y, [(g, _new_subgoals(z, ii, run(z, c)))
                                       for g, c in zip(goals, cases)])
        return y
    def run (z, rule):
        gvs, prems, il = get_syms_prems_concl(z)
        ii = [get_prems_index(prems, i) for i in idxs]
        if None in ii or len(set(ii)) < len(ii):
            return None
        bodies = []
        k = None
        for n, i in enumerate(ii):
            lvs, xprems, xil = get_syms_prems_concl(prems[i])
            ki = variable(lvs, n == 0)
            if ki is None:
                return None
            if k is None:
                k = ki
            elif ki != k:
                if ki.assumptions0 != k.assumptions0:
                    return None
                xprems = [p.xreplace({ki: k}) for p in xprems]
                xil = xil.xreplace({ki: k})
            dep = [p for p in xprems if p.has(k)]
            body = Implies(And(*dep), xil) if dep else xil
            # The variables whose shapes have k (M of shape (k + 1)×
            # (k + 1)) are bound inside: Phi(k) is ∀M. ... .
            inner = tuple(v for v in lvs if v != k
                          and isinstance(v, MatrixSymbol)
                          and Tuple(*v.shape).has(k) and body.has(v))
            if inner:
                body = ForAll(Lambda(inner, body))
            bodies.append(body)
        inst = rule.instance(**{str(pvs[0].name): Lambda(k, And(*bodies))})
        if not joined:
            y = resolve_implications(z, inst.statement, index=ii[0])
            if y is None:
                _failure[0] = _assumption_hint(
                    inst.statement, lambda g: resolve_implications(
                        z, g, index=ii[0]) is not None,
                    "induct(%s)" % rule.name)
            return y
        # The instance is used as its parts, one for each subgoal; the
        # base case and the step of the parts are the same subgoals.
        # Resolution may move and rename the subgoals, so they are
        # found again (up to the names of the bound variables).
        parts = _rules([inst])
        for x in [prems[i] for i in ii]:
            i = _find_subgoal(z, x)
            if i is None:
                return None
            for r in parts:
                y = resolve_implications(z, r, index=i)
                if y is not None and _find_subgoal(y, x) is None:
                    z = y
                    break
            else:
                return None
        return z
    return _tactic(proof, "induct(%s, %s%s%s)"
                   % (rule.name, var,
                      ", joint=%s" % _index_str(idxs) if joined
                      else _index_opt(index),
                      "" if not goals else ", goals=%s"
                      % _index_str(goals)), [rule],
                   None if joined else index)


def _finite_domain (v, prems):
    # The elements of a finite set S of a premise Contains(v, S), or
    # None.
    for p in prems:
        if isinstance(p, Contains) and p.args[0] == v:
            S = p.args[1]
            if not S.free_symbols and isinstance(S, (FiniteSet, Range)) \
               and S.is_finite_set:
                return list(S)
    return None


def _evaluate (e, sub=None):
    """e with the values sub of its symbols, computed by SymPy bottom
    up: constructors evaluate, and a closed matrix expression (e.g.
    Identity(2), P*Q or P**-1 of explicit matrices) becomes an
    explicit matrix before it is compared with others."""
    if sub and e in sub:
        return sub[e]
    if e == Bot:
        return false        # ⊥ (¬A is A → ⊥)
    if e.is_Atom or isinstance(e, MatrixBase):
        return e
    if sub and not (e.free_symbols & set(sub)) \
       and not any(isinstance(k, MatrixSymbol) and e.has(k) for k in sub):
        sub = None
    args = [_evaluate(a, sub) for a in e.args]
    try:
        r = e.func(*args)
    except _SUBST_ERRORS:
        raise
    except Exception:
        r = construct_term(e.func, *args)
    if isinstance(r, MatrixExpr) and not r.free_symbols \
       and all(isinstance(n, (int, Integer)) for n in r.shape):
        r = ImmutableMatrix(r.doit().as_explicit())
    return r


def _enum_proves (x, max_cases):
    # Whether x (∀vs. H1 ∧ ... → C), where each variable v has a
    # premise Contains(v, S) with a finite set S, is true for every
    # element, as SymPy computes it.  None if x is not of the form.
    lvs, prems, concl = get_syms_prems_concl(x)
    # The variables in an order that completes the premises that
    # relate them (e.g. a*b = I) early, so that they cut early.
    rel = [p.free_symbols & set(lvs) for p in prems
           if not isinstance(p, Contains)]
    order = []
    while len(order) < len(lvs):
        done = set(order)
        order.append(max([v for v in lvs if v not in done], key=lambda v: (
            sum(1 for r in rel if v in r and r <= done | {v}),
            sum(1 for r in rel if v in r))))
    lvs = order
    doms = []
    for v in lvs:
        d = _finite_domain(v, prems)
        if d is None:
            return None
        doms.append(d)
    n = 1
    for d in doms:
        n *= len(d)
    if n > max_cases:
        raise ValueError("%d cases (more than max_cases)." % n)
    # Backtracking: a premise is computed as soon as its variables
    # have values, and a false one cuts the cases off.  The premises
    # Contains(v, S) of the domains are true by construction.
    # (Only the first such premise of each variable, which gave its
    # domain; another one, e.g. ¬... or a second set, is computed.)
    doms_p = []
    for v in lvs:
        for p in prems:
            if isinstance(p, Contains) and p.args[0] == v \
               and _finite_domain(v, [p]) is not None:
                doms_p.append(p)
                break
    others = [p for p in prems if p not in doms_p]
    when = [[p for p in others if p.free_symbols & set(lvs)
             and max(lvs.index(w) for w in p.free_symbols & set(lvs)) == k]
            for k in range(len(lvs))]
    closed = [p for p in others if not p.free_symbols & set(lvs)]

    cache = {}

    def ev (f, sub):
        # The same instance comes again with other values of the
        # variables that it does not have.
        key = (f, tuple(sorted(((str(k), v) for k, v in sub.items()
                                if f.has(k)), key=lambda kv: kv[0])))
        if key not in cache:
            cache[key] = _evaluate(f, sub)
        return cache[key]

    def holds (fs, sub):
        # True if all are true, False if one is false, else None.
        r = True
        for f in fs:
            v = ev(f, sub)
            if v == False:
                return False
            if v != True:
                r = None
        return r

    def go (k, sub, sure):
        if k == len(lvs):
            return ev(concl, sub) == True
        for val in doms[k]:
            sub2 = dict(sub)
            sub2[lvs[k]] = val
            h = holds(when[k], sub2)
            if h == False:
                continue
            if not go(k + 1, sub2, sure and h):
                return False
        return True

    try:
        h = holds(closed, {})
        return h == False or go(0, {}, h)
    except _SUBST_ERRORS:
        return False


def by_enum (index=None, max_cases=100000):
    """A step that proves a subgoal ∀vs. (Contains(v, S) ∧ ... ∧ H) → C
    over finite sets S (FiniteSet, Range) by computing it with SymPy
    for every element of the sets (a finite conjunction).  A subgoal
    with no variables is computed as it is.  With index None, every
    subgoal that it proves is removed, and it fails if there is none;
    otherwise only the subgoal of the index, or with a pattern or a
    condition without a number, the subgoals that match it.

    It proves the axioms of a finite model, e.g. those left by an
    instance of a discharged theorem (see discharge).  SymPy's
    computation (Mod, products of explicit matrices, Contains) is in
    the trusted base, as with by_cas."""
    def proof (z):
        gvs, prems, il = get_syms_prems_concl(z)
        m, n = separate_cond_num(index)
        if index is None:
            idx = range(len(prems))
        elif n is None:
            idx = [i for i, x in enumerate(prems) if formula_match(m, x)]
        else:
            i = get_prems_index(prems, index)
            if i is None:
                return None
            idx = [i]
        done = [i for i in idx if not prems[i].has(Wild)
                and _enum_proves(prems[i], max_cases)]
        if not done:
            return None
        rest = [p for i, p in enumerate(prems) if i not in done]
        rs = Implies(And(*rest), il) if rest else il
        if gvs:
            rs = ForAll(Lambda(gvs, rs))
        return and_implication_normal_form(rs, free_dummy=False)
    opt = "" if index is None else "index=%s" % _index_str(index)
    return _tactic(proof, "enum(%s)" % opt, [], index)


def _linarith_facts (facts):
    # The parts (name, premises, relation) of the theorems given to
    # by_linarith.
    parts = []
    for th in facts:
        if not isinstance(th, Theorem):
            raise TypeError("by_linarith: %r is not a Theorem (a fact must "
                            "be proved, or an axiom)." % (th,))
        st = th.statement
        for u in (st.args if isinstance(st, And) else (st,)):
            vs, prems, concl = get_syms_prems_concl(u)
            if vs:
                raise ValueError(
                    "by_linarith: %s has variables (%s); give an instance "
                    "at the terms of the subgoal with over=[], e.g. "
                    "th.instance(a=t, over=[]) (without over=[], the "
                    "symbols of t are bound again)."
                    % (th.name, formula_str(th.statement)))
            for r in list(prems) + [concl]:
                if relation_hyps(r) is None:
                    raise ValueError(
                        "by_linarith: %s is not made of relations (a < b, "
                        "a <= b, a = b, ...): %s."
                        % (th.name, formula_str(r)))
            parts.append((th.name, list(prems), concl))
    return parts


def _negated_runs (concl):
    # The lists of Hyp's of the negation of a conclusion, one list for
    # each refutation needed (two for a = b), or None.
    if isinstance(concl, Equality):
        if relation_hyps(concl) is None:
            return None
        runs = []
        for r in (LessThan(concl.lhs, concl.rhs),
                  GreaterThan(concl.lhs, concl.rhs)):
            # SymPy may compute a half (k >= 0 of a nonnegative k).
            if r == True:
                continue
            if r == False:
                return None
            runs.append(relation_hyps(r, negate=True,
                                      source=("negated", r.negated)))
        return runs
    if isinstance(concl, Relational):
        hs = relation_hyps(concl, negate=True,
                           source=("negated", concl.negated))
        return None if hs is None else [hs]
    if isinstance(concl, Or):
        hs = []
        for a in concl.args:
            hs += relation_hyps(a, negate=True,
                                source=("negated", a.negated)) or []
        return [hs]
    return [[]]


def _refute_all (hyps, runs, products, hints, max_rows):
    r = []
    for extra in runs:
        res = linarith_refute(hyps + extra, products=products, hints=hints,
                              max_rows=max_rows)
        if res is None:
            return None
        r.append(res)
    return r


def _linarith_proves (x, facts, products, hints, max_rows):
    """For a subgoal x (∀vs. H1 ∧ ... → C), the checked refutations
    of its relations H_i (and the facts) with the negation of C, one
    for each part of C (two for a = b), as [(label, refutation)], or
    None.  C may be a relation, an Or (its relations are negated, the
    rest dropped), ⊥ or anything else (then the premises must be
    contradictory).  A fact P1 ∧ ... → R adds R when each P_i is
    proved so first."""
    if x.has(Wild):
        return None
    lvs, prems, concl = get_syms_prems_concl(x)
    hyps = []
    for p in prems:
        hyps += relation_hyps(p) or []
    notes = []
    waiting = []
    for name, ps, r in facts:
        if ps:
            waiting.append((name, ps, r))
        else:
            hyps += relation_hyps(r)
    changed = True
    while waiting and changed:
        changed = False
        for f in list(waiting):
            name, ps, r = f
            side = []
            for p in ps:
                res = _refute_all(hyps, _negated_runs(p), products, hints,
                                  max_rows)
                if res is None:
                    break
                side += [("the premise %s of %s" % (formula_str(p), name),
                          u) for u in res]
            else:
                hyps += relation_hyps(r)
                notes += side
                waiting.remove(f)
                changed = True
    runs = _negated_runs(concl)
    if runs is None:
        return None
    res = _refute_all(hyps, runs, products, hints, max_rows)
    if res is None:
        return None
    label = formula_str(x, turnstile=True)
    return notes + [(label, u) for u in res]


def _used_sources (res):
    # The sources (relations) of the hypotheses in a refutation.
    cert, hyps, c = res
    r, todo = [], [h for l, h in zip(cert, hyps) if l != 0]
    while todo:
        h = todo.pop()
        if isinstance(h.source, tuple) and h.source[0] == "product":
            todo += h.source[1:]
        elif isinstance(h.source, Basic):
            r.append(h.source)
    return r


def _linarith_instances (x, rules, extra, products, hints, max_rows,
                         rounds=3, max_instances=150):
    """For a subgoal x, as _linarith_proves, with the ∀ and →
    premises and the rules [(name, formula)] at the terms of x (see
    the module instances): an instance H1 ∧ ... → Q adds Q when each
    H_i is a premise or is proved by linear arithmetic.  Q may bring
    new terms, for a few rounds.  Returns (notes as text, instances
    used), or None."""
    from . import instances as _in
    from .linarith import Hyp
    if x.has(Wild):
        return None
    lvs, prems, concl = get_syms_prems_concl(x)
    runs = _negated_runs(concl)
    if runs is None:
        return None
    parts = []
    def add_rule (name, f):
        for part in _in.rule_parts(f):
            ws, hs, q = part
            if (ws or hs or name is not None) and not (
                    q in ws or isinstance(q, Apply) and q.function in ws):
                parts.append((name, f, part))
    hyps = []
    known = list(prems)
    for p in prems:
        hs = relation_hyps(p)
        if hs is not None:
            hyps += hs
        elif is_ForAll(p) or isinstance(p, (Implies, Equivalent)):
            add_rule(None, p)
    for name, f in rules:
        add_rule(name, f)
    label = formula_str(x, turnstile=True)
    records = {}        # q -> (text, instance, [(hypothesis, proofs)])

    def finish (rs):
        notes, used, seen = [], [], set()
        def walk (q):
            if q in seen or q not in records:
                return
            seen.add(q)
            text, inst, sides = records[q]
            for h, proofs in sides:
                walk(h)
                for res in proofs:
                    for s in _used_sources(res):
                        walk(s)
            notes.append(text)
            used.append(inst)
            for h, proofs in sides:
                for res in proofs:
                    notes.append("  " + _linarith_note(
                        "its premise %s" % formula_str(h), res))
        for res in rs:
            for s in _used_sources(res):
                walk(s)
        return notes + [_linarith_note(label, res) for res in rs], used

    rs = _refute_all(hyps, runs, products, hints, max_rows)
    if rs is not None:
        return finish(rs)
    # Last, the negated conclusion is used also for the premises of
    # the instances: S < g → y = 0 and y = 1 give g <= S.
    negated = []
    pending, tried, count = [], set(), 0
    for n in range(rounds + 1):
        grounds = _in.ground_terms(known + [concl])
        for k, (name, f, part) in enumerate(parts):
            for d in _in.substitutions(part, grounds, extra, known=known):
                key = (k, frozenset(d.items()))
                if key in tried or count >= max_instances:
                    continue
                tried.add(key)
                r = _in.instantiate(part, d)
                if r is None or _known(r[1], known):
                    continue
                count += 1
                pending.append((name, f, d) + r)
        new, changed = False, True
        while changed:
            changed = False
            for t in list(pending):
                name, f, d, hs, q = t
                sides = []
                for h in hs:
                    g = next((p for p in known if _same_formula(h, p)),
                             None)
                    if g is not None:
                        sides.append((g, []))
                        continue
                    res = _refute_all(hyps + negated, _negated_runs(h) or [],
                                      products, hints, min(max_rows, 500)) \
                        if isinstance(h, Relational) \
                        and relation_hyps(h, negate=not isinstance(
                            h, Equality)) is not None else None
                    if not res:
                        break
                    sides.append((h, res))
                else:
                    pending.remove(t)
                    if q in records or _known(q, known):
                        continue
                    changed = new = True
                    records[q] = (
                        "instance: %s, by %s%s" % (
                            formula_str(q), name or formula_str(f),
                            " at " + ", ".join(
                                "%s := %s" % (w, _term_str(v))
                                for w, v in sorted(d.items(), key=str))
                            if d else ""),
                        Implies(And(*hs), q) if hs else q, sides)
                    known.append(q)
                    if q == Bot or q == False:
                        hyps.append(Hyp(Integer(-1), ">=", q))
                    else:
                        hyps += relation_hyps(q) or []
        if new:
            rs = _refute_all(hyps, runs, products, hints, max_rows)
            if rs is not None:
                return finish(rs)
        elif negated or not pending or len(runs) != 1 or not runs[0]:
            return None
        else:
            negated = runs[0]
    return None


def _stratified_instances (used):
    # Whether the instances used are stratified with the proof: they
    # are in no proofstate, so nothing else checks them (_add_levels
    # adds them to its levels when they are used).
    from . import strata as _strata
    if not used:
        return True
    p = _strata.candidate_problem(And(*used, evaluate=False))
    if p is not None:
        _failure[0] = "an instance is not stratified: %s." % p
        return False
    return True


def _add_levels (used):
    from . import strata as _strata
    if _strata.current:
        for u in used:
            _strata.current[-1].add(u)


class _ArithCloser:
    """For by_auto(arith=True): removes from a proofstate the subgoals
    that _linarith_instances proves with the rules."""
    def __init__ (self, rules, max_tries=300):
        self.rules = [(_name(r), f) for r in rules for f in _rules([r])]
        self.cache = {}
        self.tries = max_tries

    def prove (self, x):
        if x not in self.cache:
            if x.has(Wild) or self.tries <= 0:
                return None
            self.tries -= 1
            r = _linarith_instances(x, self.rules, (), False, (), 1000)
            if r is not None and not _stratified_instances(r[1]):
                r = None
            self.cache[x] = r
        return self.cache[x]

    def __call__ (self, z):
        prems = get_syms_prems_concl(z)[1]
        done = [i for i, x in enumerate(prems)
                if self.prove(x) is not None]
        return _without(z, done) if done else None

    def note (self, path):
        # The notes and the levels of the subgoals removed on the path.
        for p, q in zip(path, path[1:]):
            prems = get_syms_prems_concl(p)[1]
            done = [i for i, x in enumerate(prems)
                    if self.cache.get(x) is not None]
            if done and _without(p, done) == q:
                for i in done:
                    notes, used = self.cache[prems[i]]
                    _notes.extend(notes)
                    _add_levels(used)


def _without (z, done):
    # The proofstate z without the subgoals of the numbers done.
    gvs, prems, il = get_syms_prems_concl(z)
    rest = [p for i, p in enumerate(prems) if i not in done]
    rs = Implies(And(*rest), il) if rest else il
    if gvs:
        rs = ForAll(Lambda(gvs, rs))
    return and_implication_normal_form(rs, free_dummy=False)


def _read_term (text, lvs, symbols, x):
    # A term written with the names of the variables of the subgoal x,
    # as by_have reads a formula, or None.
    e = _have_formula("%s = __w" % text, lvs,
                      dict(symbols or {}, __w=Dummy("w")), x)
    return getattr(e, 'lhs', None)


def _linarith_note (label, res):
    cert, hyps, c = res
    why = "%s < 0" % c if c < 0 else "0, but the strict ones make it > 0"
    return "linarith: %s, as %s: the sum of the sides expands to %s " \
        "(Farkas certificate, checked by SymPy's expansion)" \
        % (label, certificate_str(cert, hyps, formula_str), why)


def by_linarith (*facts, index=None, products=False, hints=(),
                 max_rows=4000, inst=False):
    """A step that proves a subgoal by linear arithmetic over an
    ordered field (linarith of Lean): the relations among its premises
    (a < b, a <= b, a = b, ...; with rational coefficients, other terms
    such as x*y or exp(x) being atoms) together with the negation of
    its conclusion are contradictory.  The conclusion may be a relation,
    an equation (proved as <= and >=), a disjunction of relations, or
    ⊥ (or anything, if the premises alone are contradictory).

    The multipliers of the contradiction (a Farkas certificate) are
    searched for by Fourier-Motzkin elimination and then checked by
    expanding the combination with SymPy; only this check is trusted
    (see the module linarith).  explain() shows the certificate.  The
    assumptions of the atoms (Symbol("x", positive=True), exp(t)) are
    used as x > 0 etc.

    facts are Theorem's without variables made of relations: a
    relation R (or a conjunction) is added to the premises, and P1 ∧
    ... → R is added when each P_i is proved first by linear
    arithmetic (e.g. an instance of ∀a b. [a <= b] → [exp(a) <=
    exp(b)]).  A theorem with variables is instantiated at the terms
    of the subgoal first, with over=[] so that their symbols stay
    free: by_linarith(exp_le.instance(a=t, b=u, over=[])).  With
    products=True the pairwise products of the premises and the
    negated conclusion are also used (nlinarith of Lean), and hints
    are terms t whose squares t**2 >= 0 are used, e.g. hints=["a - b"]
    (strings are read with the symbols of the theorem).

    With inst=True (since 0.74.0), the premises ∀ws. H1 ∧ ... → Q (and
    H → Q) are used too, at the terms of the subgoal: their applied
    terms are matched with those of the subgoal, e.g. ∀u v. [u <= v] →
    [T(u) <= T(v)] at T(x) and T(a), and Q is added when each H_i is a
    premise or follows by linear arithmetic.  The facts may then have
    variables as well.  inst=[t, ...] also gives the terms t (strings
    are read as in by_have) as values, for variables that no applied
    term shows.  explain() shows the instances used.  It finds the
    usual instances, not all: otherwise give one by by_have.

    With index None, every subgoal that it proves is removed, and it
    fails if there is none; otherwise only the subgoal of the index
    (a number, a pattern, or a name of by_name_goal), or with a
    pattern or condition without a number, the subgoals that match
    it."""
    cell = [None]
    def rels ():
        if cell[0] is None:
            cell[0] = _linarith_facts(facts)
        return cell[0]
    def hint_terms ():
        syms = _symbols_now[-1] if _symbols_now else {}
        return [parse_expr(t, local_dict=dict(syms)) if isinstance(t, str)
                else t for t in hints]
    def proof (z):
        gvs, prems, il = get_syms_prems_concl(z)
        m, n = separate_cond_num(index)
        if index is None:
            idx = range(len(prems))
        elif n is not None:
            i = _pick(z, index)
            if i is None:
                return None
            idx = [i]
        else:
            idx = [i for i, x in enumerate(prems) if formula_match(m, x)]
        hs = hint_terms()
        done = []
        if inst:
            rules = [(_name(th), f) for th in facts for f in _rules([th])]
        for i in idx:
            if inst:
                extra = []
                if inst is not True:
                    lvs = get_syms_prems_concl(prems[i])[0]
                    extra = [_read_term(t, lvs, None, prems[i])
                             if isinstance(t, str) else sympify(t)
                             for t in inst]
                r = _linarith_instances(
                    prems[i], rules, [t for t in extra if t is not None],
                    products, hs, max_rows)
                if r is not None and _stratified_instances(r[1]):
                    done.append(i)
                    _notes.extend(r[0])
                    _add_levels(r[1])
                continue
            r = _linarith_proves(prems[i], rels(), products, hs, max_rows)
            if r is not None:
                done.append(i)
                for label, res in r:
                    _notes.append(_linarith_note(label, res))
        if not done:
            tips = [] if products else ["products=True or hints="]
            if not inst and any(
                    is_ForAll(p) or isinstance(p, Implies) and p.args[1] != Bot
                    for i in idx for p in get_syms_prems_concl(prems[i])[1]):
                tips.append("inst=True to use the ∀ and → premises")
            if _failure[0] is not None and "stratified" in _failure[0]:
                return None
            _failure[0] = "no linear combination of the relations " \
                "(premises%s%s and the negated conclusion) is a " \
                "contradiction%s." % (
                    ", facts" if facts else "",
                    ", instances" if inst else "",
                    "; try " + ", or ".join(tips) if tips else "")
            return None
        return _without(z, done)
    opts = [_name(th) for th in facts]
    if index is not None:
        opts.append("index=%s" % _index_str(index))
    if products:
        opts.append("products=True")
    if hints:
        opts.append("hints=%s" % (list(map(str, hints)),))
    if inst:
        opts.append("inst=%s" % (True if inst is True
                                 else list(map(str, inst)),))
    return _tactic(proof, "linarith(%s)" % ", ".join(opts), list(facts),
                   index)


def by_cas (func="doit", index=0, asm=None, symbols=None):
    """A step that applies a computation of SymPy (a function or a
    method name such as "doit" or "expand") to the terms in the
    conclusion of the subgoal of the index (see
    logic_tools.cas_goal).  It fails if nothing changes.  index may be
    a pattern of the subgoal.  asm applies it to a premise of the
    subgoal instead, as asm of by_rewrite (in a Proof, the name of a
    fact, e.g. asm="v"; or a pattern, e.g. asm="[_ >= 0]")."""
    cond = pattern_cond(index, symbols)
    cell = [asm]
    def resolve (facts):
        if isinstance(asm, str) and asm in facts:
            cell[0] = facts[asm]
    def proof (z):
        i = _pick(z, cond)
        if i is None:
            return None
        a = _named_premise(z, i, cell[0])
        if a is _NoPremise:
            return None
        return cas_goal(z, func, index=i, asm=a, symbols=symbols)
    name = func if isinstance(func, str) else getattr(func, '__name__',
                                                       str(func))
    t = _tactic(proof, "cas(%s%s%s)" % (name, _index_opt(index),
                                         _asm_opt(None, asm)), [], cond)
    t.resolve = resolve
    return t


def by_repeat (tactic, max=100):
    """The tactic applied again and again while it works (repeat of
    Lean, + of Isabelle), at most max times; it fails if it does not
    work once.  It stops when the proofstate comes back to one seen
    before (e.g. rewriting by a commutativity), which is not an
    error.  E.g. by_repeat(by_rewrite(id_l)) rewrites the instances
    of id_l one at a time."""
    def proof (z):
        seen = {z}
        n = 0
        while n < max:
            y = tactic(z)
            if y is None or y in seen:
                break
            seen.add(y)
            z = y
            n += 1
        else:
            _failure[0] = "repeat(%s) did not end in %d steps." % (
                getattr(tactic, 'desc', '?'), max)
            return None
        return z if n else None
    opt = "" if max == 100 else ", max=%d" % max
    return _forward(_tactic(proof, "repeat(%s%s)" % (
        getattr(tactic, 'desc', '?'), opt), getattr(tactic, 'uses', ())),
        tactic)


def by_steps (*tactics):
    """A proof by the tactics applied in order.  It fails if a tactic
    fails.  The last tactic must solve all the subgoals.  The tactics
    after the subgoals are all proved are not applied (e.g. a by_cas
    when SymPy has computed the subgoal to True already)."""
    def proof (z):
        for t in tactics:
            if z is None:
                return None
            if not get_syms_prems_concl(z)[1]:
                return z        # proved already; the rest is not needed
            z = t(z)
        return z
    uses = sum([list(getattr(t, 'uses', ())) for t in tactics], [])
    r = _tactic(proof, "; ".join(getattr(t, 'desc', '?')
                                 for t in tactics), uses)
    r.steps = tactics
    r.fact_names = sum([list(getattr(t, 'fact_names', ()))
                        for t in tactics], [])
    r.defined_names = sum([list(getattr(t, 'defined_names', ()))
                           for t in tactics], [])
    def resolve (facts):
        for t in tactics:
            if hasattr(t, 'resolve'):
                t.resolve(facts)
    r.resolve = resolve
    return r


def _is_statement (z, st):
    """Whether the formula z that a proof proved is the statement st (a
    normal form), up to the names of the bound variables: the normal
    form numbers them by the order of the parts of a ∧, which depends
    on the names (∃t1. ... ∧ ∃t2. ...)."""
    from .logic_tools import alpha_key
    z = and_implication_normal_form(z)
    return z == st or alpha_key(z, all_binders=True) \
        == alpha_key(st, all_binders=True)


def _same_up_to_bound (p, q):
    # p and q are the same formula up to the names of the bound
    # variables (with no unifier).
    from .hounif import ho_unify
    return p == q or any(d == {} for d in itertools.islice(
        ho_unify(p, q), 10))


def _chain (z, rules, budget, stuck=None, targets=()):
    """Prove the subgoals in order, each by an assumption or by one of
    rules (depth first, with backtracking), in at most budget steps.
    stuck (a list) gets the first subgoal that nothing applies to.
    targets are pairs (subgoal, rules): a subgoal that is one of them
    (up to the names of the bound variables) is first tried by its
    rules only, e.g. the lemma of a Proof whose fact it is, before
    the search with all the rules (which may be long when lemmas have
    the same conclusion, as in a case split)."""
    prems = get_syms_prems_concl(z)[1]
    if not prems:
        return z
    if budget <= 0:
        return None
    tried = False
    for z1 in iter_remove_trivial_assumptions(z, index=0):
        tried = True
        r = _chain(z1, rules, budget - 1, stuck, targets)
        if r is not None:
            return r
    mine = [rule for key, rs in targets
            if _same_up_to_bound(prems[0], key) for rule in rs]
    for rule in mine + [rule for rule in rules if rule not in mine]:
        for z1 in iter_resolve_implications(z, rule, index=0):
            tried = True
            r = _chain(z1, rules, budget - 1, stuck, targets)
            if r is not None:
                return r
    if not tried and stuck is not None and not stuck:
        stuck.append(prems[0])
    return None


def _close_by (z, statement):
    """Remove the subgoal 0 of z if it is the statement itself, up to
    the names of the bound variables (with no unifier).  Unlike
    resolution, this does not lift the variables of the statement
    over those of the subgoal, which makes function variables (e.g.
    ForAll M. ... Apply(M, a, b) ...) hard to unify."""
    from .hounif import ho_unify
    gvs, prems, il = get_syms_prems_concl(z)
    if not prems:
        return None
    st = and_implication_normal_form(statement, free_dummy=False)
    if prems[0] != st and \
       not any(d == {} for d in itertools.islice(ho_unify(prems[0], st),
                                                 10)):
        return None
    rest = prems[1:]
    rs = Implies(And(*rest), il) if rest else il
    if gvs:
        rs = ForAll(Lambda(gvs, rs))
    return rs


def _peel (z):
    # Fixed variables, assumptions and the conclusion, as in the normal
    # form.
    fixed, prems = [], []
    while True:
        if is_ForAll(z) and isinstance(z.arguments[0], Lambda):
            fixed.extend(z.arguments[0].signature)
            z = z.arguments[0].expr
        elif isinstance(z, Implies):
            for a in z.args[:-1]:
                prems.extend(a.args if isinstance(a, And) else [a])
            z = z.args[-1]
        else:
            return fixed, prems, z


def _written_order (prems, text, symbols):
    # prems (SymPy's order) in the order written in text, if each of
    # them is found there.
    from .logic_parser import written_premises
    try:
        ws = written_premises(text, symbols)
    except Exception:
        return prems
    if ws is None or len(ws) != len(prems):
        return prems
    r, rest = [], list(prems)
    for w in ws:
        k = [i for i, p in enumerate(rest) if p == w]
        if not k:
            return prems
        r.append(rest.pop(k[0]))
    return r


class Proof:
    """A structured proof in forward style, like Isar of Isabelle.

    The statement ForAll xs. H1 & ... -> C is proved by fixing xs,
    assuming H1, ... (named h1, h2, ... in the order written, or by
    assume) and deriving facts by have(name, formula, by, using) until
    show(by, using)
    derives C.  Each step is a lemma ForAll xs. (used facts -> formula)
    proved by its tactic at once, so a wrong step raises ValueError
    where it is.  show() returns the theorem, whose proof combines the
    lemmas.

    Formulas may be strings; the names of xs in them are the fixed
    variables, and symbols gives the other names (see parse_formula).
    """

    def __init__ (self, name, statement, symbols=None, assume=None):
        from .logic_parser import parse_formula
        self.symbols = dict(symbols or {})
        self.source = None
        if isinstance(statement, str):
            _no_turnstile(statement)
            self.source = " ".join(statement.split())
            statement = parse_formula(statement, symbols=self.symbols)
        self.name = name
        self.statement = statement
        self.fixed, prems, self.concl = _peel(statement)
        for v in self.fixed:
            self.symbols[str(v.name)] = v
        if self.source is not None:
            # The assumptions in the order written (SymPy sorts And).
            prems = _written_order(prems, self.source, self.symbols)
        names = list(assume) if assume is not None \
            else ["h%d" % (i + 1) for i in range(len(prems))]
        if len(names) != len(prems):
            raise ValueError("The statement has %d assumptions."
                             % len(prems))
        self.facts = dict(zip(names, prems))
        self.assumptions = list(names)
        self.lemmas = []
        self.lines = []
        self.theorem = None

    def _lemma (self, name, formula, by, using):
        from .logic_parser import parse_formula
        if isinstance(formula, str):
            formula = parse_formula(formula, symbols=self.symbols)
        used = list(self.facts) if using is None else list(using)
        defined = set(getattr(by, 'defined_names', ()))
        for u in getattr(by, 'fact_names', ()):
            if u not in used and u not in defined:
                used.append(u)
        for u in used:
            if u not in self.facts:
                raise ValueError("No fact named %s." % u)
        hyps = [self.facts[u] for u in used]
        body = Implies(And(*hyps), formula) if hyps else formula
        vs = tuple(v for v in self.fixed if v in occurring_symbols(body))
        st = ForAll(Lambda(vs, body)) if vs else body
        if hasattr(by, 'resolve'):
            by.resolve(self.facts)      # Names of facts in by_rewrite_asm.
        with warnings.catch_warnings():
            # A step may be True as SymPy computes it (e.g. it repeats
            # an assumption); the whole theorem is warned of.
            warnings.filterwarnings("ignore", "%s.%s: the statement is "
                                    "True" % (re.escape(self.name),
                                              re.escape(name)))
            th = Theorem("%s.%s" % (self.name, name), st, by)
        th._names = {u: [(self.facts[u], tuple(self.fixed))] for u in used}
        th._symbols = self.symbols
        th.lemma_of = self.name
        th.body = body          # The lemma at the fixed variables.
        th.verify()
        self.lemmas.append(th)
        self.lines.append((name, formula, used,
                           getattr(by, 'desc', '?')))
        return formula

    def have (self, name, formula, by, using=None):
        """Derive formula from the facts named in using (all the
        facts if None) by the tactic by, and name it."""
        if name in self.facts:
            raise ValueError("%s is already a fact." % name)
        self.facts[name] = self._lemma(name, formula, by, using)

    def _size (self, name, memo):
        # The number of steps to derive the fact from the assumptions
        # by the lemmas (a step per lemma and per assumption).
        if name in memo:
            return memo[name]
        if name in self.assumptions:
            r = 1
        else:
            used = [u for n, f, u, d in self.lines if n == name][0]
            r = 1 + sum(self._size(u, memo) for u in used)
        memo[name] = r
        return r

    def show (self, by, using=None):
        """Derive the conclusion, and return the proved Theorem."""
        self._lemma("show", self.concl, by, using)
        lemmas = list(self.lemmas)
        budget = self._size("show", {}) + len(lemmas)
        # Chain the lemmas at the fixed variables, which are constants
        # there, so that their variables are not unified otherwise
        # (e.g. e and n swapped).  The lemmas at the fixed variables
        # are their instances, and the fixed variables are bound again
        # (forall introduction, as in Theorem.instance).
        hyps = [self.facts[a] for a in self.assumptions]
        body = Implies(And(*hyps), self.concl) if hyps else self.concl
        # In the normal form, as the subgoals are: a fact ∀x y. P(x, y)
        # is the subgoal ∀x y. H → P(x, y), which the body H → ∀x y.
        # P(x, y) does not unify.
        rules = [and_implication_normal_form(r)
                 for r in _rules([l.body for l in lemmas])]
        # The subgoal that each lemma proves, as the facts are used
        # (hyps → formula), so that its lemma is tried first.
        targets = []
        for l, line in zip(lemmas, self.lines):
            for part in _rules([line[1]]):
                key = Implies(And(*hyps), part) if hyps else part
                targets.append((and_implication_normal_form(key),
                                [and_implication_normal_form(r)
                                 for r in _rules([l.body])]))
        stuck = []
        def chain (z):
            return _chain(z, rules, budget, stuck, targets)
        with warnings.catch_warnings():
            # The theorem itself is warned of, if it is True.
            warnings.filterwarnings("ignore", "%s.body: the statement is "
                                    "True" % re.escape(self.name))
            inner = Theorem("%s.body" % self.name, body,
                            _tactic(chain, "chain", lemmas))
        inner.lemma_of = self.name
        vs = tuple(v for v in self.fixed if v in occurring_symbols(body))
        closed = Theorem("%s.closed" % self.name,
                         ForAll(Lambda(vs, body)) if vs else body,
                         kind="instance", uses=[inner])
        closed.lemma_of = self.name
        at = " ".join(str(v.name) for v in vs)
        at = " at the fixed variables %s" % at if at else ""
        # Chain them now: verify() verifies the theorems used before
        # the proof, so closed is used only if they chain (otherwise
        # the fallback below could not run).
        chain_why = None
        try:
            inner.verify()
        except ValueError:
            chain_why = "the lemmas did not chain%s" % at
            if stuck:
                chain_why += "; nothing proves %s" % _goal_str(stuck[0])
        def proof (z):
            r = None
            why = chain_why
            if why is None:
                r = _close_by(z, closed.statement)
                if r is None:
                    # A conclusion C1 ∧ C2 is a subgoal for each part.
                    n = len(get_syms_prems_concl(z)[1])
                    r = _chain(z, _rules([closed.statement]),
                               n * (1 + len(hyps)))
                if r is None:
                    why = "the lemmas chained%s, but %s did not give " \
                        "the statement" % (at, formula_str(
                            closed.statement))
            if r is not None:
                return r
            # The fallback: auto with the lemmas.
            r = auto(z, _rules(lemmas), depth=len(lemmas) + 2,
                     max_nodes=200 * (len(lemmas) + 1))
            if r is None:
                _failure[0] = "In %s, %s (and auto with the lemmas " \
                    "failed)." % (self.name, why)
            return r
        proof = _tactic(proof, "structured proof (%d steps)"
                        % len(lemmas),
                        lemmas + ([closed] if chain_why is None else []))
        th = Theorem(self.name, self.statement, proof)
        th.source = self.source
        th.verify()
        self.theorem = th
        return th

    def __str__ (self):
        l = ["proof %s: %s" % (self.name, self.source
                               or formula_str(self.statement))]
        if self.fixed:
            l.append("  fix " + " ".join(str(v.name) for v in self.fixed))
        for a in self.assumptions:
            l.append("  assume %s: %s" % (a, formula_str(self.facts[a])))
        for name, f, used, desc in self.lines:
            head = "show" if name == "show" else "have %s:" % name
            l.append("  %s %s" % (head, formula_str(f)))
            l.append("      using %s  by %s" % (", ".join(used) or "-",
                                                desc))
        if self.theorem is not None:
            l.append("qed")
        return "\n".join(l)

    __repr__ = __str__


SAFE = []


# Definitions.

ex_fold = Theorem("ex_fold", ForAll(Lambda(_P, Implies(
    ForAll(Lambda(_R, Implies(
        ForAll(Lambda(_x, Implies(PredApply(_P, _x), _R))), _R))),
    _ex(_P)))), axiom=True)

ex_unfold = Theorem("ex_unfold", ForAll(Lambda(_P, Implies(
    _ex(_P),
    ForAll(Lambda(_R, Implies(
        ForAll(Lambda(_x, Implies(PredApply(_P, _x), _R))), _R)))))),
                    axiom=True)

or_fold = Theorem("or_fold", ForAll(Lambda((_A, _B), Implies(
    ForAll(Lambda(_R, Implies(And(Implies(_A, _R), Implies(_B, _R)), _R))),
    Or(_A, _B)))), axiom=True)

or_unfold = Theorem("or_unfold", ForAll(Lambda((_A, _B), Implies(
    Or(_A, _B),
    ForAll(Lambda(_R, Implies(And(Implies(_A, _R), Implies(_B, _R)),
                              _R)))))), axiom=True)

bot_unfold = Theorem("bot_unfold", ForAll(Lambda(_R, Implies(Bot, _R))),
                     axiom=True)

ccontr = Theorem("ccontr", ForAll(Lambda(_A, Implies(neg(neg(_A)), _A))),
                 axiom=True)


# Derived rules.

exI = Theorem("exI", ForAll(Lambda((_P, _x), Implies(PredApply(_P, _x),
                                                     _ex(_P)))),
              by_auto(ex_fold))

exE = Theorem("exE", ForAll(Lambda((_P, _C), Implies(
    And(_ex(_P), ForAll(Lambda(_x, Implies(PredApply(_P, _x), _C)))),
    _C))), by_auto(ex_unfold))

disjI1 = Theorem("disjI1", ForAll(Lambda((_A, _B), Implies(_A, Or(_A, _B)))),
                 by_auto(or_fold))

disjI2 = Theorem("disjI2", ForAll(Lambda((_A, _B), Implies(_B, Or(_A, _B)))),
                 by_auto(or_fold))

disjE = Theorem("disjE", ForAll(Lambda((_A, _B, _C), Implies(
    And(Or(_A, _B), Implies(_A, _C), Implies(_B, _C)), _C))),
                by_auto(or_unfold))

botE = Theorem("botE", ForAll(Lambda(_R, Implies(Bot, _R))),
               by_auto(bot_unfold))

excluded_middle = Theorem("excluded_middle", ForAll(Lambda(_A, Or(
    _A, neg(_A)))), by_auto(ccontr, disjI1, disjI2))


# Not the indices, because And sorts the premises.
SAFE.extend([(exE, Exists), (disjE, Or)])

AXIOMS = [ex_fold, ex_unfold, or_fold, or_unfold, bot_unfold, ccontr]
THEOREMS = [exI, exE, disjI1, disjI2, disjE, botE, excluded_middle]


# Finite models.

def _formula (f, symbols=None):
    if isinstance(f, Theorem):
        return f.given
    if isinstance(f, str):
        from .logic_parser import parse_formula
        return parse_formula(f, symbols=symbols)
    return sympify(f)


def _lookup (v, args):
    # A predicate (or function) given as nested sequences (e.g. a 0/1
    # matrix), a set of tuples or a callable.
    if isinstance(v, (set, frozenset)):
        return tuple(args) in v or (len(args) == 1 and args[0] in v)
    if callable(v) and not hasattr(v, '__getitem__'):
        return v(*args)
    for a in args:
        v = v[a]
    return v


def _lookup_at (t, v, args):
    # _lookup, with an error that names the application t, e.g. f(1)
    # in a world of size 1 (the individuals are 0, 1, ..., size - 1).
    try:
        return _lookup(v, args)
    except (IndexError, KeyError, TypeError) as ex:
        raise ValueError("Cannot evaluate %s at %s in the world (%s: %s);"
                         " an argument is not an individual?"
                         % (formula_str(t) if isinstance(t, PredApply)
                            else _term_str(t),
                            ", ".join(str(a) for a in args),
                            type(ex).__name__, ex)) from None


def _value (world, name):
    if name not in world:
        raise ValueError("The world gives no value of %s." % name)
    return world[name]


def _term (t, world, env):
    if t in env:
        return env[t]
    if t.is_Integer:
        return int(t)
    if isinstance(t, Symbol):
        return _value(world, t.name)
    if isinstance(t, Apply) and isinstance(t.function, Symbol):
        if t.function in env:
            raise ValueError("Cannot evaluate %s (a function variable "
                             "is not supported)." % t)
        return _lookup_at(t, _value(world, t.function.name),
                          [_term(a, world, env) for a in t.args[1:]])
    if isinstance(t, AppliedUndef):
        return _lookup_at(t, _value(world, t.func.__name__),
                          [_term(a, world, env) for a in t.args])
    if t.args and not isinstance(t, (Apply, Lambda)) \
       and not t.is_Boolean:
        # An operation of SymPy (e.g. Mod(a + b, 12)) on the values.
        try:
            r = t.func(*[sympify(_term(a, world, env)) for a in t.args])
        except (TypeError, ValueError, AttributeError) as ex:
            raise ValueError("Cannot evaluate the term %s (%s)."
                             % (t, ex))
        return int(r) if getattr(r, 'is_Integer', False) else r
    if t.is_number:
        return t
    raise ValueError("Cannot evaluate the term %s." % t)


def _holds (f, world, n, env):
    if f == Bot or f is S.false:
        return False
    if f is S.true:
        return True
    if isinstance(f, AppliedPredicate) and f.function in (ForAll, Exists) \
       and isinstance(f.arguments[0], Lambda):
        lam = f.arguments[0]
        doms = [(False, True) if is_symbol_boolean(v) else n
                for v in lam.variables]
        vals = (_holds(lam.expr, world, n,
                       {**env, **dict(zip(lam.variables, c))})
                for c in itertools.product(*doms))
        return all(vals) if f.function == ForAll else any(vals)
    if isinstance(f, PredApply):
        if f.function in env or not isinstance(f.function, Symbol):
            raise ValueError("Cannot evaluate %s (a predicate variable "
                             "is not supported)." % formula_str(f))
        return bool(_lookup_at(f, _value(world, f.function.name),
                               [_term(a, world, env) for a in f.args[1:]]))
    if isinstance(f, Symbol):
        if f in env:
            return bool(env[f])
        return bool(_value(world, f.name))
    h = lambda g: _holds(g, world, n, env)
    if isinstance(f, Not):
        return not h(f.args[0])
    if isinstance(f, Implies):
        return (not h(f.args[0])) or h(f.args[1])
    if isinstance(f, And):
        return all(h(g) for g in f.args)
    if isinstance(f, Or):
        return any(h(g) for g in f.args)
    if isinstance(f, Equivalent):
        v = [h(g) for g in f.args]
        return all(v) or not any(v)
    if isinstance(f, Eq):
        return _term(f.lhs, world, env) == _term(f.rhs, world, env)
    raise ValueError("Cannot evaluate %s." % formula_str(f))


def holds (formula, world, size=None, symbols=None, domain=None):
    """Whether formula is true in a finite world (a model).

    formula is a formula, a string (see parse_formula) or a Theorem
    (its statement as written).  The individuals are 0, 1, ...,
    size - 1, or the elements of domain (any objects that == compares,
    e.g. matrices), and world maps the names of the free symbols to
    their values: a predicate to nested sequences of 0/1 (e.g. a list
    of lists or a numpy array for a binary predicate), a set of tuples
    or a function; a function symbol (e.g. m of m(a, b), a SymPy
    Function or an Apply) to nested sequences of individuals or a
    function; a propositional letter to a bool; a constant to an
    individual.  An operation of SymPy in a term (e.g. Mod(a + b, 12))
    is computed on the values.  size is taken from the first
    predicate given as a sequence unless it or domain is given.
    ForAll and Exists of individuals become all and any (of a bool
    variable, over False and True).

    >>> L = [[0, 1], [1, 0]]          # L(0, 1) and L(1, 0)
    >>> holds("∀x. ∃y. L(x, y)", {"L": L})
    True
    >>> holds("∃y. ∀x. L(x, y)", {"L": L})
    False
    >>> clock = {"m": lambda a, b: (a + b) % 12, "e": 0}
    >>> holds("∀a. m(a, e) = a", clock, size=12)
    True
    """
    f = _formula(formula, symbols)
    if domain is not None:
        return _holds(f, world, list(domain), {})
    if size is None:
        for v in world.values():
            if hasattr(v, '__len__') and not isinstance(v, (str, set,
                                                              frozenset)):
                size = len(v)
                break
        else:
            raise ValueError("Give the size of the world.")
    return _holds(f, world, range(size), {})


def _signature (f):
    # The free predicates and function symbols (with their arities),
    # propositional letters and constants of f.
    preds, funcs, letters, consts = {}, {}, set(), set()
    for a in preorder_traversal(f):
        if isinstance(a, PredApply):
            if isinstance(a.function, Symbol):
                preds[str(a.function)] = len(a.args) - 1
        elif isinstance(a, Apply):
            if not isinstance(a.function, Symbol):
                raise ValueError("Cannot evaluate %s." % a)
            funcs[str(a.function)] = len(a.args) - 1
        elif isinstance(a, AppliedUndef):
            funcs[a.func.__name__] = len(a.args)
    for v in f.free_symbols:
        if str(v) in preds or str(v) in funcs or v == Bot:
            continue
        if is_symbol_boolean(v):
            letters.add(v)
        else:
            consts.add(v)
    key = lambda v: str(v)
    return (sorted(preds.items()), sorted(funcs.items()),
            sorted(letters, key=key), sorted(consts, key=key))


def _tables (n, k, values=(0, 1)):
    # All the tables of a k-ary predicate (values 0/1) or function
    # (values range(n)) on n individuals, as nested tuples.
    cells = n ** k
    for bits in itertools.product(values, repeat=cells):
        def nest (bits, k):
            if k == 0:
                return bits[0]
            m = len(bits) // n
            return tuple(nest(bits[i * m:(i + 1) * m], k - 1)
                         for i in range(n))
        yield bool(bits[0]) if k == 0 else nest(bits, k)


def _numerals (f):
    # The integers used as individuals: arguments of applications and
    # sides of equations (numerals are individuals, as in holds).
    l = set()
    for a in preorder_traversal(f):
        if isinstance(a, PredApply) or isinstance(a, Apply):
            args = a.args[1:]
        elif isinstance(a, AppliedUndef):
            args = a.args
        elif isinstance(a, Eq):
            args = a.args
        else:
            continue
        l.update(int(u) for u in args if getattr(u, 'is_Integer', False))
    return l


def find_countermodel (formula, max_size=3, symbols=None,
                       max_worlds=10 ** 6, on_limit="error"):
    """Search a finite world where formula is false, trying every
    world of size 1, 2, ..., max_size.  Return (size, world) of the
    first one found (see holds), or None.

    None does not mean that formula is valid: a countermodel may need
    more individuals (or infinitely many).  A countermodel means that
    formula is not valid, so no proof of it can be found.  The free
    predicates, function symbols, propositional letters and constants
    are given all their values (a k-ary function has n**(n**k) tables
    on n individuals); predicate variables are not supported.
    ValueError is raised if a size has more than max_worlds worlds;
    with on_limit="stop", the search stops there instead, with a
    warning that says the sizes searched, and returns None.

    A numeral 0, 1, ... in an argument or an equation is the individual
    of that number (as in holds), so the sizes start at the largest
    numeral + 1, e.g. f(1) needs 2 individuals.  Distinct numerals are
    distinct individuals.

    >>> find_countermodel("(∀x. ∃y. L(x, y)) → (∃y. ∀x. L(x, y))")
    (2, {'L': ((0, 1), (1, 0))})
    >>> find_countermodel("(∃y. ∀x. L(x, y)) → (∀x. ∃y. L(x, y))") is None
    True
    >>> find_countermodel("∀a b. m(a, b) = m(b, a)")
    (2, {'m': ((0, 0), (1, 0))})
    """
    if on_limit not in ("error", "stop"):
        raise ValueError("on_limit is 'error' or 'stop'.")
    f = _formula(formula, symbols)
    preds, funcs, letters, consts = _signature(f)
    nums = _numerals(f)
    if nums and min(nums) < 0:
        raise ValueError("A negative numeral %d cannot be an individual "
                         "(0, 1, ...)." % min(nums))
    first = max(nums) + 1 if nums else 1
    if first > max_size:
        raise ValueError("The numeral %d needs %d individuals, more than "
                         "max_size=%d." % (max(nums), first, max_size))
    for n in range(first, max_size + 1):
        count = 2 ** len(letters) * n ** len(consts)
        for p, k in preds:
            count *= 2 ** (n ** k)
        for p, k in funcs:
            count *= n ** (n ** k)
        if count > max_worlds:
            if on_limit == "stop":
                searched = "sizes %d to %d" % (first, n - 1) \
                    if n > first else "no size"
                warnings.warn("find_countermodel: %d worlds of size %d "
                              "(more than max_worlds); searched %s."
                              % (count, n, searched), stacklevel=2)
                return None
            raise ValueError("%d worlds of size %d (more than max_worlds)."
                             % (count, n))
        choices = [list(_tables(n, k)) for p, k in preds] \
            + [list(_tables(n, k, range(n))) for p, k in funcs] \
            + [(False, True)] * len(letters) + [range(n)] * len(consts)
        names = [p for p, k in preds] + [p for p, k in funcs] \
            + [str(v) for v in letters] + [str(v) for v in consts]
        for c in itertools.product(*choices):
            world = dict(zip(names, c))
            if not _holds(f, world, range(n), {}):
                return n, world
    return None


# The arithmetic tactics after Lean's (positivity, linear_combination,
# polyrith, field_simp, gcongr, omega); see fol_arith.
from .fol_arith import by_positivity, by_linear_combination, by_polyrith, \
    by_field_simp, by_gcongr, by_omega, by_simp, by_simp_only, by_tauto, by_use
