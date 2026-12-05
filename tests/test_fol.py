# -*- coding: utf-8 -*-
__version__ = '0.16.0' # Time-stamp: <2026-12-05T03:45:21Z>

import pytest
from sympy import Symbol, Lambda, Implies, And, Or, Equivalent, symbols
from sympy_matrix_tools import PredApply, ForAll
from sympy_matrix_tools.fol import *

x, y = symbols("x y")
P = Symbol("P")
Q = Symbol("Q")
R = Symbol("R")
D = Symbol("D")
A, B = symbols("A B", boolean=True)


def p (f, *args):
    return PredApply(f, *args)


def E (v, body):
    return Exists(Lambda(v, body))


def F (v, body):
    return ForAll(Lambda(v, body))


def prove (name, goal, *rules, **kwargs):
    kwargs.setdefault('depth', 8)
    kwargs.setdefault('max_nodes', 600)
    kwargs.setdefault('safe', SAFE)
    th = Theorem(name, goal, by_auto(*rules, **kwargs))
    th.verify()
    return th


def test_derived_rules ():
    for th in THEOREMS:
        assert th.verify()


def test_first_order_theorems ():
    prove("syllogism",
          Implies(And(F(x, Implies(p(P, x), p(Q, x))),
                      F(x, Implies(p(Q, x), p(R, x)))),
                  F(x, Implies(p(P, x), p(R, x)))))
    prove("forall_swap",
          Implies(F(x, F(y, p(P, x, y))), F(y, F(x, p(P, x, y)))))
    prove("ex_all_swap",
          Implies(E(x, F(y, p(P, x, y))), F(y, E(x, p(P, x, y)))), exI)
    prove("ex_disj_distrib1",
          Implies(E(x, Or(p(P, x), p(Q, x))),
                  Or(E(x, p(P, x)), E(x, p(Q, x)))), exI, disjI1)
    prove("ex_disj_distrib2",
          Implies(Or(E(x, p(P, x)), E(x, p(Q, x))),
                  E(x, Or(p(P, x), p(Q, x)))), exI, disjI1)
    prove("all_conj",
          Equivalent(F(x, And(p(P, x), p(Q, x))),
                     And(F(x, p(P, x)), F(x, p(Q, x)))))
    prove("not_ex_all_not",
          Implies(neg(E(x, p(P, x))), F(x, neg(p(P, x)))), exI)
    prove("all_not_not_ex",
          Implies(F(x, neg(p(P, x))), neg(E(x, p(P, x)))))


def test_classical_theorems ():
    prove("de_morgan_or",
          Implies(neg(Or(A, B)), And(neg(A), neg(B))), disjI1, disjI2)
    prove("peirce", Implies(Implies(Implies(A, B), A), A), ccontr, botE)
    prove("not_all_ex_not",
          Implies(neg(F(x, p(P, x))), E(x, neg(p(P, x)))),
          ccontr, exI, botE)
    # The witness of the outer Exists remains a metavariable, which
    # means that the domain is not empty, as usual.
    prove("drinker", E(x, Implies(p(D, x), F(y, p(D, y)))),
          excluded_middle, exI, botE, ccontr, depth=12, max_nodes=4000)


def test_non_theorems ():
    with pytest.raises(ValueError):
        prove("all_ex_swap",
              Implies(F(y, E(x, p(R, x, y))), E(x, F(y, p(R, x, y)))),
              exI, ccontr, botE, max_nodes=60)
    with pytest.raises(ValueError):
        # Without the classical axiom, the drinker paradox is not
        # provable.
        prove("drinker", E(x, Implies(p(D, x), F(y, p(D, y)))),
              exI, botE, max_nodes=60)
    with pytest.raises(ValueError):
        prove("or_to_and", Implies(Or(A, B), A),
              disjI1, ccontr, botE, max_nodes=60)


def test_printed_as_written ():
    # Printed as written, proved and used in the normal form.
    syll = Theorem("syll", "(A → B) ∧ (B → C) → (A → C)", by_auto())
    contra = Theorem("contra", "(A → B) → (¬B → ¬A)", by_auto())
    assert str(syll) == "theorem syll: (A → B) ∧ (B → C) → (A → C)"
    assert str(contra) == "theorem contra: (A → B) → (¬B → ¬A)"
    assert syll.verify() and contra.verify()
    assert formula_str(contra.statement) == "¬(A ∧ (A → B) ∧ ¬B)"
    lines = contra.explain().splitlines()
    assert lines[0] == "theorem contra: (A → B) → (¬B → ¬A)"
    assert lines[1] == "  normal form: ¬(A ∧ (A → B) ∧ ¬B)"
    # No normal form line if it is printed the same.
    assert "normal form" not in exI.explain()
    # Two theorems with the same normal form are printed differently,
    # but are the same statement for the tactics.
    contra2 = Theorem("contra2", "(A → B) ∧ ¬B → ¬A", by_auto())
    assert str(contra2) != str(contra)
    assert contra2.statement == contra.statement
    P, Q, R = symbols("P Q R")
    use = Theorem("use", Implies(And(Implies(P, Q), Implies(Q, R)),
                                 Implies(P, R)), by_auto(syll))
    assert use.verify()
    # variables() and instance() follow the normal form, which explain()
    # shows, and an instance is printed in the normal form.
    t = Theorem("t", "∀x. P(x) → (∀y. Q(y) → P(x))", by_auto())
    assert str(t) == "theorem t: ∀x. P(x) → (∀y. Q(y) → P(x))"
    assert "normal form: ∀x y. (P(x) ∧ Q(y)) → P(x)" in t.explain()
    assert [str(v) for v in t.variables()] == ["x", "y"]
    c = Symbol("c")
    assert str(t.instance(y=c)) \
        == "instance t[y := c]: ∀c x. (P(x) ∧ Q(c)) → P(x)"


def test_order_as_written ():
    # SymPy sorts the arguments of And; the string is printed.
    s2 = Theorem("s2", "(∀x. P(x) → Q(x))  ∧ (∃x. P(x)) → (∃x. Q(x))",
                 by_auto(exI, safe=SAFE))
    assert str(s2) \
        == "theorem s2: (∀x. P(x) → Q(x)) ∧ (∃x. P(x)) → (∃x. Q(x))"
    assert s2.verify()
    # Not a string: printed by formula_str.
    A, B = symbols("A B")
    assert str(Theorem("t", And(B, A), axiom=True)) == "axiom t: A ∧ B"
    p = Proof("p", "B ∧ A → A ∧ B")
    p.show(by_auto())
    assert str(p.theorem) == "theorem p: B ∧ A → A ∧ B"
    assert str(p).splitlines()[0] == "proof p: B ∧ A → A ∧ B"


def test_forall_exists_assumption ():
    # ∀x. ∃y. L(x, y) must be instantiated and then eliminated.
    s = "(∃x. ∀y. ¬L(x, y)) → ¬(∀x. ∃y. L(x, y))"
    assert Theorem("neg2", s, by_auto(botE, safe=SAFE)).verify()
    assert Theorem("neg2e", s, by_auto(exE, safe=SAFE)).verify()
    s = "(∀x. ∃y. L(x, y)) ∧ (∀x y. L(x, y) → M(y)) → (∀x. ∃y. M(y))"
    assert Theorem("lm", s, by_auto(exI, safe=SAFE)).verify()
    # Still not a theorem.
    bad = Theorem("bad", "(∀x. ∃y. L(x, y)) → (∃y. ∀x. L(x, y))",
                  by_auto(exI, botE, safe=SAFE))
    with pytest.raises(ValueError):
        bad.verify()


def test_finite_models ():
    L = [[0, 1], [1, 0]]
    assert holds("∀x. ∃y. L(x, y)", {"L": L})
    assert not holds("∃y. ∀x. L(x, y)", {"L": tuple(map(tuple, L))})
    assert holds("∀x. ¬L(x, x)", {"L": {(0, 1), (1, 0)}}, size=2)
    assert holds("∃x. P(x) ∧ x = c", {"P": lambda i: i == 2, "c": 2},
                 size=3)
    assert holds("∀A. A ∨ ¬A", {}, size=1)
    assert holds(Theorem("t", "A → A ∨ B", axiom=True),
                 {"A": True, "B": False}, size=1)
    with pytest.raises(ValueError):
        holds("P(c)", {"P": [1]})     # no value of c
    # Countermodels.
    n, w = find_countermodel("(∀x. ∃y. L(x, y)) → (∃y. ∀x. L(x, y))")
    assert n == 2 and not holds("(∀x. ∃y. L(x, y)) → (∃y. ∀x. L(x, y))", w)
    assert find_countermodel("(A → B) → (B → A)") == (1, {"A": False,
                                                          "B": True})
    assert find_countermodel("(∃x. ∀y. ¬L(x, y)) → ¬(∀x. ∃y. L(x, y))") \
        is None
    assert find_countermodel("P(c) → (∀x. P(x))") \
        == (2, {"P": (0, 1), "c": 1})
    with pytest.raises(ValueError):
        find_countermodel("∀x y z. R(x, y, z) ∨ ¬R(x, y, z)", max_size=3,
                          max_worlds=1000)       # 2**27 worlds of size 3


def test_relations ():
    # A premise equal to the conclusion is found without asking SymPy
    # for the truth value of a Relational.
    from sympy import Implies, And
    from sympy_matrix_tools.logic_tools import check_most_trivial
    e = Symbol("e")
    assert check_most_trivial(Implies(And(e > 0, e < 1), e > 0,
                                      evaluate=False))
    r1 = Theorem("r1", "∀e. [e > 0] → (∃N. [N*e >= 1])", axiom=True)
    r2 = Theorem("r2", "∀e N. [N*e >= 1] → big(e)", axiom=True)
    t = Theorem("t", "∀e. [e > 0] → big(e)", by_auto(r1, r2, safe=SAFE))
    assert t.verify()


def test_obtain ():
    # A rule whose conclusion is ∃ or ∨ is used forward, in its
    # elimination form, which is proved from it.
    r1 = Theorem("r1", "∀x. P(x) → (∃y. R(x, y))", axiom=True)
    r2 = Theorem("r2", "∀x y. R(x, y) → Q(x)", axiom=True)
    q = Theorem("q", "∀x. P(x) → Q(x)", by_auto(r1, r2, safe=SAFE))
    assert q.verify()
    assert "r1.elim" in q.explain()
    e = [u for u in q.dependencies() if u.name == "r1.elim"][0]
    assert str(e) == "theorem r1.elim: ∀x C. (P(x) ∧ (∀y. R(x, y) → C)) → C"
    assert e.verified
    r3 = Theorem("r3", "∀x. P(x) → A(x) ∨ B(x)", axiom=True)
    r4 = Theorem("r4", "∀x. A(x) → Q(x)", axiom=True)
    r5 = Theorem("r5", "∀x. B(x) → Q(x)", axiom=True)
    assert Theorem("q2", "∀x. P(x) → Q(x)",
                   by_auto(r3, r4, r5, safe=SAFE)).verify()
    # Not without safe, and not for exI (a flex conclusion).
    with pytest.raises(ValueError):
        Theorem("q3", "∀x. P(x) → Q(x)", by_auto(r1, r2)).verify()
    from sympy_matrix_tools.fol import _elim_rule
    assert _elim_rule(exI, SAFE) is None


def test_epsilon_n_by_steps ():
    # Substitutions that SymPy refuses (zoo > 0 for 1/x with x := 0)
    # are skipped, and Proof.show chains the lemmas at the fixed
    # variables (not e and n swapped).
    from sympy import Symbol
    from sympy_matrix_tools.logic_tools import _subst, auto, \
        make_proofstate
    from sympy_matrix_tools.fol import _rules
    x = Symbol("x")
    assert _subst({x: 0}, [1/x > 0]) is None
    assert _subst({x: 2}, [1/x > 0], x > 1) == [[True], True]
    arch = Theorem("arch", "∀e. [e > 0] → (∃N. [N > 1/e])", axiom=True)
    trans = Theorem("trans", "∀a b c. [a > b] ∧ [b > c] → [a > c]",
                    axiom=True)
    inv_pos = Theorem("inv_pos", "∀a. [a > 0] → [1/a > 0]", axiom=True)
    div = Theorem("div", "∀a b c. [a > b] ∧ [c > 0] → [a/c > b/c]",
                  axiom=True)
    e, n = symbols("e n")
    ps = Proof("step", "∀e N n. [e > 0] ∧ [N > 1/e] ∧ [n > N] → [e > 1/n]")
    ps.have("a", "[1/e > 0]", by_auto(inv_pos), using=["h1"])
    ps.have("b", "[n > 1/e]", by_auto(trans), using=["h3", "h2"])
    ps.have("c", "[n > 0]", by_auto(trans), using=["b", "a"])
    ps.have("d", "[e*n > 1]", by_auto(div.instance(a=n, b=1/e, c=1/e)),
            using=["b", "a"])
    step = ps.show(by_auto(div.instance(a=e*n, b=1, c=n)), using=["d", "c"])
    assert step.verified
    # The search with the lemmas over ∀ does not raise.
    auto(make_proofstate(step.statement), _rules(ps.lemmas), depth=3,
         max_nodes=30)
    pf = Proof("lim", "∀e. [e > 0] → (∃N. ∀n. [n > N] → [e > 1/n])")
    pf.have("h2", "∃N. [N > 1/e]", by_auto(arch), using=["h1"])
    lim = pf.show(by_auto(step, exI, safe=SAFE), using=["h1", "h2"])
    x = lim.explain()
    assert "axioms: arch, inv_pos, trans, div" in x
    assert "lim.closed" not in x and "lim.body" not in x
