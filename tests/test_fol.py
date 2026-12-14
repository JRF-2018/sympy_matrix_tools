# -*- coding: utf-8 -*-
__version__ = '0.62.0' # Time-stamp: <2026-12-14T08:40:25Z>

import pytest
from sympy import Symbol, Lambda, Implies, And, Or, Equivalent, symbols, \
    Function, sqrt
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


def _group ():
    from sympy import Function
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    G = [Theorem("assoc", "∀a b c. m(m(a, b), c) = m(a, m(b, c))",
                 axiom=True, symbols=S),
         Theorem("id_l", "∀a. m(e, a) = a", axiom=True, symbols=S),
         Theorem("id_r", "∀a. m(a, e) = a", axiom=True, symbols=S),
         Theorem("inv_l", "∀a. m(inv(a), a) = e", axiom=True, symbols=S),
         Theorem("inv_r", "∀a. m(a, inv(a)) = e", axiom=True, symbols=S)]
    return S, G


SAME = Theorem("same", "∀x y z. x = y ∧ x = z → y = z", axiom=True)


def test_rewrite_by_quantified_assumption ():
    # The group axioms as assumptions, with the operation bound.
    import time
    from sympy import Eq
    from sympy_matrix_tools import Apply
    from sympy_matrix_tools.logic_tools import make_proofstate, \
        rewrite_goal_by_assumption, get_syms_prems_concl
    M, E, I, a, b, c = symbols("M E I a b c")
    ax = And(ForAll(Lambda((x, y, c), Eq(Apply(M, Apply(M, x, y), c),
                                         Apply(M, x, Apply(M, y, c))))),
             ForAll(Lambda(x, Eq(Apply(M, E, x), x))),
             ForAll(Lambda(x, Eq(Apply(M, x, E), x))),
             ForAll(Lambda(x, Eq(Apply(M, Apply(I, x), x), E))),
             ForAll(Lambda(x, Eq(Apply(M, x, Apply(I, x)), E))))
    st = ForAll(Lambda((M, E, I, a, b),
                       Implies(And(ax, Eq(Apply(M, a, b), E)),
                               Eq(b, Apply(I, a)))))
    t0 = time.time()
    pf = Proof("inv_uniq_ho", st)
    pf.have("q", Eq(Apply(M, Apply(I, a), Apply(M, a, b)), Apply(I, a)),
            by_steps(by_rewrite_asm("h1"), by_rewrite_asm("h3"),
                     by_auto()), using=["h1", "h3"])
    pf.have("p", Eq(Apply(M, Apply(I, a), Apply(M, a, b)), b),
            by_steps(by_rewrite_asm("h6", reverse=True),
                     by_rewrite_asm(pf.facts["h5"]),
                     by_rewrite_asm("h2"), by_auto()),
            using=["h6", "h5", "h2"])
    th = pf.show(by_auto(SAME), using=["p", "q"])
    assert th.verified and time.time() - t0 < 10
    assert "rewrite_rev_asm(h6); rewrite_asm(∀x. M(I(x), x) = E)" in str(pf)
    th2 = th.instance(M=Lambda((x, y), x + y), E=0, I=Lambda(x, -x))
    assert str(th2).endswith("∀a b. a + b = 0 → b = -a")
    # A conditional equation: its condition becomes a subgoal.
    f = Symbol("f")
    z = make_proofstate(ForAll(Lambda(a, Implies(
        And(ForAll(Lambda(x, Implies(p(P, x), Eq(Apply(f, x), x)))),
            p(P, a)), p(Q, Apply(f, a))))))
    r = rewrite_goal_by_assumption(z)
    from sympy_matrix_tools.logic_tools import formula_str
    gs = sorted(formula_str(g) for g in get_syms_prems_concl(r)[1])
    assert len(gs) == 2 and gs[0].endswith("→ P(a)") \
        and gs[1].endswith("→ Q(a1)")      # Q(f(a)) is now Q(a).
    # A bare variable on the left rewrites a term, not a formula or
    # the predicate.
    z = make_proofstate(ForAll(Lambda(a, Implies(
        ForAll(Lambda(x, Eq(Apply(f, x), x))), p(Q, a)))))
    r = rewrite_goal_by_assumption(z, reverse=True)
    assert formula_str(get_syms_prems_concl(r)[1][0]).endswith("→ Q(f(a))")


def test_show_with_function_variables ():
    import time
    from sympy import Eq
    from sympy_matrix_tools import Apply
    M, E, f, a = symbols("M E f a")
    st = ForAll(Lambda((M, E, f), Implies(
        And(ForAll(Lambda(a, Eq(Apply(M, a, E), a))),
            ForAll(Lambda(a, Eq(Apply(M, f, a), a)))), Eq(f, E))))
    t0 = time.time()
    pf = Proof("id_uniq_ho", st)
    pf.have("p", Eq(Apply(M, f, E), f), by_auto(), using=["h1"])
    pf.have("q", Eq(Apply(M, f, E), E), by_auto(), using=["h2"])
    th = pf.show(by_auto(SAME), using=["p", "q"])
    assert th.verified and time.time() - t0 < 5        # 11.6 s in 0.16.0
    # by_auto closes a goal that is one of its rules.
    assert Theorem("again", st, by_auto(th)).verify()


def test_show_case_split ():
    # The lemmas c1, c2 and show all conclude a <= b; the chain tries
    # the lemma of each fact first (it took minutes in 0.31.0).
    import time
    a, b, u = symbols("a b u", real=True)
    S = {"a": a, "b": b, "u": u}
    H = "(∀u. [u >= 0] ∧ [u*b <= 1] → [u*a <= 1])"
    C1 = Theorem("C1", f"∀a b. [b > 0] ∧ {H} → [a <= b]", axiom=True,
                 symbols=S)
    C2 = Theorem("C2", f"∀a b. b = 0 ∧ {H} → [a <= b]", axiom=True,
                 symbols=S)
    SP = Theorem("SP", "∀s. [s >= 0] → [s > 0] ∨ s = 0", axiom=True,
                 symbols=S)
    t0 = time.time()
    pf = Proof("k", f"∀a b. [b >= 0] ∧ {H} → [a <= b]", symbols=S)
    pf.have("sp", "[b > 0] ∨ b = 0", by_auto(SP), using=["h1"])
    pf.have("c1", "[b > 0] → [a <= b]", by_auto(C1), using=["h2"])
    pf.have("c2", "b = 0 → [a <= b]", by_auto(C2), using=["h2"])
    th = pf.show(by_auto(safe=SAFE), using=["sp", "c1", "c2"])
    assert th.verified and time.time() - t0 < 10


def test_discharge ():
    from sympy import Function
    S, G = _group()
    assoc, id_l, id_r, inv_l, inv_r = G
    pf = Proof("inv_uniq", "∀a b. m(a, b) = e → b = inv(a)", symbols=S)
    pf.have("p", "m(inv(a), m(a, b)) = b",
            by_steps(by_rewrite(assoc, reverse=True), by_rewrite(inv_l),
                     by_rewrite(id_l), by_auto()), using=[])
    pf.have("q", "m(inv(a), m(a, b)) = inv(a)",
            by_steps(by_rewrite_asm(0), by_rewrite(id_r), by_auto()),
            using=["h1"])
    inv_uniq = pf.show(by_auto(SAME), using=["p", "q"])
    g = inv_uniq.discharge(G, over=["m", "e", "inv"])
    assert g.verify()
    assert str(g).startswith("instance inv_uniq.discharged: ∀m e inv. ")
    x_ = g.explain()
    assert "axioms: same" in x_ and "assoc" not in x_
    # Integers with + are a group.
    g2 = g.instance(m=Lambda((x, y), x + y), e=0, inv=Lambda(x, -x))
    assert str(g2).endswith("∀a b. a + b = 0 → b = -a")
    # Every axiom that mentions m must be given.
    with pytest.raises(ValueError, match="rests on id_r"):
        inv_uniq.discharge([assoc, id_l, inv_l], over=["m", "e", "inv"])
    # Symbols with assumptions are not generalized.
    c = Symbol("c", positive=True)
    t = Theorem("t", ForAll(Lambda(x, Implies(p(P, x), p(P, x)))),
                by_auto())
    t2 = Theorem("t2", Implies(p(P, c), Or(p(P, c), p(Q, c))), by_auto())
    with pytest.raises(ValueError, match="assumptions"):
        t2.discharge([], over=[c])
    with pytest.raises(ValueError, match="not in"):
        t.discharge([], over=["m"])


def test_cut ():
    # th.cut(axiom, proved): the axiom replaced by a proved theorem
    # (discharge with no symbols over, and modus ponens).
    base = Theorem("base", "P(a)", axiom=True)
    step = Theorem("step", "Q(a) → P(a)", by_auto(base))
    pa = Theorem("pa", "R(a) ∧ (R(a) → P(a))", axiom=True)
    pa_thm = Theorem("pa_thm", "P(a)", by_auto(pa))
    d = step.discharge([base], over=[])
    assert str(d) == "instance step.discharged: P(a) → (Q(a) → P(a))"
    q = step.cut(base, pa_thm)
    assert q.verify()
    assert [u.name for u in q.dependencies() if u.kind == "axiom"] \
        == ["pa"]
    assert "cut(step, base := pa_thm)" in q.explain()
    # An instance of a verified theorem is verified (explain says so).
    assert "verified: yes" in d.explain()
    # A more general theorem, and several axioms at once.
    gen = Theorem("gen", "∀x. P(x)", axiom=True)
    assert step.cut({base: gen}, name="by_gen").verify()
    c = Theorem("c", "Q(a) ∧ S(a)", axiom=True)
    both = Theorem("both", "P(a) ∧ Q(a)", by_auto(base, c))
    qc = Theorem("qc", "Q(a)", by_auto(Theorem("t", "Q(a)", axiom=True)))
    r = both.cut({base: pa_thm, c: qc})
    with pytest.raises(ProofError):
        r.verify()          # qc gives Q(a) but not S(a)
    # A theorem that does not give the axiom fails when verified.
    bad = Theorem("bad", "R(a)", axiom=True)
    with pytest.raises(ProofError):
        step.cut(base, bad).verify()
    with pytest.raises(ValueError):
        step.cut(base)
    # Several axioms, by a dict or one by one, for conclusions that are
    # split into subgoals, implications, under a ∀, or an axiom itself.
    a = Theorem("a", "P(a)", axiom=True)
    b = Theorem("b", "Q(a)", axiom=True)
    all_q = Theorem("all_q", "∀x. Q(x)", axiom=True)
    for g in ["P(a) ∧ Q(a)", "R(a) → P(a) ∧ Q(a)",
              "∀x. R(x) → P(a) ∧ Q(a)"]:
        t = Theorem("t", g, by_auto(a, b))
        for r in [t.cut({a: pa_thm, b: all_q}),
                  t.cut(a, pa_thm).cut(b, all_q)]:
            assert r.verify()
            assert sorted(u.name for u in r.dependencies()
                          if u.kind == "axiom") == ["all_q", "pa"]
    same = Theorem("same", "P(a)", by_auto(a))
    assert same.cut(a, pa_thm).verify()


def test_models_with_functions ():
    from sympy import ImmutableMatrix, Mod, Lambda as L
    S, G = _group()
    clock = {"m": lambda a, b: (a + b) % 12, "e": 0,
             "inv": lambda a: (-a) % 12}
    assert all(holds(t, clock, size=12) for t in G)
    # The symmetries of a square, as matrices.
    r = ImmutableMatrix([[0, -1], [1, 0]])
    f = ImmutableMatrix([[1, 0], [0, -1]])
    rots = [r ** k for k in range(4)]
    sq = {"m": lambda A, B: A * B, "e": ImmutableMatrix.eye(2),
          "inv": lambda A: A.inv()}
    D4 = rots + [q * f for q in rots]
    assert all(holds(t, sq, domain=D4) for t in G)
    assert not holds("∀a b. m(a, b) = m(b, a)", sq, domain=D4, symbols=S)
    # Operations of SymPy are computed on the values.
    assert holds("∀a. ∃b. Mod(a + b, 4) = 0", {}, size=4)
    # A countermodel with a function symbol.
    n, w = find_countermodel("∀a b. m(a, b) = m(b, a)", symbols=S)
    assert n == 2 and not holds("∀a b. m(a, b) = m(b, a)", w, size=2,
                                symbols=S)
    n, w = find_countermodel("∀a. f(f(a)) = a")
    assert n == 1 and w == {"f": (0,)} or n == 2


def test_parse_function_variable ():
    from sympy_matrix_tools import Apply
    from sympy_matrix_tools.logic_parser import parse_formula
    f = parse_formula("∀m a. m(m(a, a), a) = a")
    m, a = f.arguments[0].signature
    assert f.arguments[0].expr.lhs == Apply(m, Apply(m, a, a), a)


def _rel_group (S):
    # The group axioms relativized to the predicate G (the elements).
    def ax (name, s):
        return Theorem(name, s, axiom=True, symbols=S)
    return [ax("clos", "∀a b. G(a) ∧ G(b) → G(m(a, b))"),
            ax("e_in", "G(e)"),
            ax("inv_in", "∀a. G(a) → G(inv(a))"),
            ax("assoc", "∀a b c. G(a) ∧ G(b) ∧ G(c) → "
               "m(m(a, b), c) = m(a, m(b, c))"),
            ax("id_l", "∀a. G(a) → m(e, a) = a"),
            ax("id_r", "∀a. G(a) → m(a, e) = a"),
            ax("inv_l", "∀a. G(a) → m(inv(a), a) = e"),
            ax("inv_r", "∀a. G(a) → m(a, inv(a)) = e")]


def _rel_inv_uniq (S, same):
    clos, e_in, inv_in, assoc, id_l, id_r, inv_l, inv_r = GR = _rel_group(S)
    side = by_auto(clos, e_in, inv_in)
    p_lem = Theorem("p_lem", "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b",
                    by_steps(by_rewrite(assoc, reverse=True, side=side),
                             by_rewrite(inv_l, side=side),
                             by_rewrite(id_l, side=side)), symbols=S)
    pf = Proof("inv_uniq", "∀a b. G(a) ∧ G(b) ∧ m(a, b) = e → b = inv(a)",
               symbols=S)
    pf.have("p", "m(inv(a), m(a, b)) = b", by_auto(p_lem),
            using=["h1", "h2"])
    pf.have("q", "m(inv(a), m(a, b)) = inv(a)",
            by_steps(by_rewrite_asm("h3"), by_rewrite(id_r), by_auto(inv_in)),
            using=["h1", "h3"])
    return GR, p_lem, pf.show(by_auto(same), using=["p", "q"])


def test_side_conditions ():
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    GR, p_lem, inv_uniq = _rel_inv_uniq(S, SAME)
    clos, e_in, inv_in, assoc, id_l, id_r, inv_l, inv_r = GR
    assert p_lem.verify() and inv_uniq.verify()
    assert "rewrite_rev(assoc, side=auto(clos, e_in, inv_in))" \
        in p_lem.explain()
    goal = "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b"
    z = by_rewrite(assoc, reverse=True)(
        make_proofstate(parse_formula(goal, symbols=S)))
    assert len(get_syms_prems_concl(z)[1]) == 4   # 3 conditions, the main
    # A negative index counts from the end (the main subgoal is last).
    z2 = by_rewrite(inv_l, index=-1)(z)
    prems = get_syms_prems_concl(z2)[1]
    assert len(prems) == 4 and "m(e, b" in formula_str(prems[-1])
    # by_auto on one subgoal; the others remain.
    z3 = by_auto(clos, e_in, inv_in, index=0)(z)
    assert len(get_syms_prems_concl(z3)[1]) == 3
    assert by_auto(clos, e_in, inv_in, index=-1)(z) is None
    t = Theorem("p2", goal, by_steps(
        by_rewrite(assoc, reverse=True), by_rewrite(inv_l, index=-1),
        by_rewrite(id_l, index=-1), by_auto(clos, e_in, inv_in)), symbols=S)
    assert t.verify()


def test_relativized_models ():
    from sympy import Function, Contains, Range, FiniteSet, Mod, Ne, \
        ImmutableMatrix, MatrixSymbol, Identity, Eq, And
    from sympy_matrix_tools import MatrixFunction, formula_str
    x, y = symbols("x y")
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    GR, p_lem, inv_uniq = _rel_inv_uniq(S, SAME)
    gu = inv_uniq.discharge(GR, over=["m", "e", "inv", "G"])
    # The clock: the instance keeps the form (axioms) → (∀a b. ...).
    clock = gu.instance(m=Lambda((x, y), Mod(x + y, 12)), e=0,
                        inv=Lambda(x, Mod(-x, 12)),
                        G=Lambda(x, Contains(x, Range(12))))
    assert formula_str(clock.given).startswith(
        "((∀a. Contains(a, Range(0, 12, 1)) → Mod(a, 12) = a) ∧ ")
    assert formula_str(clock.given).endswith(
        ") → (∀a b. (Contains(a, Range(0, 12, 1)) ∧ Contains(b, Range(0, 12, 1))"
        " ∧ Mod(a + b, 12) = 0) → b = Mod(-a, 12))")
    st = ("∀a b. Contains(a, Range(12)) ∧ Contains(b, Range(12)) ∧ "
          "Mod(a + b, 12) = 0 → b = Mod(-a, 12)")
    C = {"Contains": Contains}
    th = Theorem("inv_uniq_clock", st,
                 by_steps(by_rule(clock), by_enum()), symbols=C)
    assert th.verify()
    assert "axioms: same\n" in th.explain()     # the group axioms: by enum
    # by_enum computes; a false claim fails.
    for bad in ["∀a. Contains(a, Range(12)) → Mod(5*a, 12) = a",
                "∀a b. Contains(a, Range(3)) ∧ Contains(b, Range(3)) → "
                "Mod(a - b, 3) = Mod(b - a, 3)",
                "∀a. [a > 3] → [a > 2]"]:              # not finite
        with pytest.raises(ValueError):
            Theorem("bad", bad, by_enum(), symbols=C).verify()
    # Nonzero numbers: the closures remain, as facts about numbers.
    nz = gu.instance(m=Lambda((x, y), x * y), e=1, inv=Lambda(x, 1 / x),
                     G=Lambda(x, Ne(x, 0)))
    assert "(∀a b. (Ne(a, 0) ∧ Ne(b, 0)) → Ne(a*b, 0))" in str(nz)
    # Matrix-sorted: the eight symmetries of a square.
    a, b, c, f = [MatrixSymbol(n, 2, 2) for n in "abcf"]
    E = MatrixSymbol("E", 2, 2)
    mm, mi = MatrixFunction("m", 2, 2), MatrixFunction("inv", 2, 2)
    T = {"a": a, "b": b, "c": c, "e": E, "m": mm, "inv": mi}
    same2 = Theorem("same2", "∀a b c. a = b ∧ a = c → b = c", axiom=True,
                    symbols=T)
    GR2, _, inv_uniq2 = _rel_inv_uniq(T, same2)
    gu2 = inv_uniq2.discharge(GR2, over=["m", "E", "inv", "G"])
    assert "(∀a. G(a) → m(E, a) = a)" in str(gu2)     # not ∀a. ¬G(a)
    assert str(gu2).endswith("→ (∀a b. (G(a) ∧ G(b) ∧ m(a, b) = E) → "
                             "b = inv(a))")
    r = ImmutableMatrix([[0, -1], [1, 0]])
    fl = ImmutableMatrix([[1, 0], [0, -1]])
    D4 = FiniteSet(*[r**k * fl**j for k in range(4) for j in range(2)])
    assert len(D4) == 8
    P, Q = MatrixSymbol("P", 2, 2), MatrixSymbol("Q", 2, 2)
    sq = gu2.instance(m=Lambda((P, Q), P * Q), E=Identity(2),
                      inv=Lambda(P, P.I), G=Lambda(P, Contains(P, D4)))
    th2 = Theorem("inv_uniq_D4", ForAll(Lambda((a, b), Implies(
        And(Contains(a, D4), Contains(b, D4), Eq(a * b, Identity(2))),
        Eq(b, a.I)))), by_steps(by_rule(sq), by_enum(), by_auto()))
    assert th2.verify()
    comm = ForAll(Lambda((a, b), Implies(And(Contains(a, D4),
                                             Contains(b, D4)),
                                         Eq(a * b, b * a))))
    with pytest.raises(ValueError):
        Theorem("comm_D4", comm, by_enum()).verify()


def test_enum_with_negation ():
    # ¬(x1 = x2) is x1 = x2 → ⊥, which by_enum computes (⊥ is false);
    # it left a subgoal in 0.33.0.
    from sympy import Contains, FiniteSet, Ne, Function, Eq, Rational
    SY = {"Contains": Contains, "FiniteSet": FiniteSet, "Ne": Ne}
    D = "∀x1 x2. Contains(x1, FiniteSet(0, 1)) ∧ Contains(x2, FiniteSet(0, 1))"
    for c in ["Ne(x1, x2)", "¬(x1 = x2)"]:
        assert Theorem("t", D + " → ([(x1 - x2)**2 > 0] ↔ %s)" % c,
                       by_enum(), symbols=SY).verify()
    with pytest.raises(ValueError):
        Theorem("t", D + " → ([(x1 - x2)**2 > 1] ↔ ¬(x1 = x2))",
                by_enum(), symbols=SY).verify()
    # A rewrite that applies to a premise, not the conclusion, says so.
    x1, x2 = symbols("x1 x2")
    out = Function("out")
    out_def = Theorem("out_def", ForAll(Lambda((x1, x2), Eq(
        out(x1, x2), x1 + x2 - 2*x1*x2 - Rational(1, 2)))), axiom=True)
    SY.update({"out": out})
    st = D + " → ([out(x1, x2) > 0] ↔ Ne(x1, x2))"
    with pytest.raises(ValueError, match=r"but to its premise .* asm=2"):
        Theorem("x", st, by_steps(by_rewrite(out_def), by_enum()),
                symbols=SY).verify()
    assert Theorem("x", st, by_steps(
        by_each(by_rewrite(out_def)),
        by_rewrite(out_def, asm="[out(_, _) > 0]"), by_enum()),
                   symbols=SY).verify()


def test_choose_subgoals ():
    from sympy import Function, Equality, Wild
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_tools import get_prems_index
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    clos, e_in, inv_in, assoc, id_l, id_r, inv_l, inv_r = _rel_group(S)
    goal = "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b"
    z = by_rewrite(assoc, reverse=True)(
        make_proofstate(parse_formula(goal, symbols=S)))
    prems = get_syms_prems_concl(z)[1]
    EQ = ("concl", Equality)
    w = Wild("w")
    G = Symbol("G")
    assert get_prems_index(prems, EQ) == 3
    assert get_prems_index(prems, ("concl", PredApply(G, inv(w)))) == 2
    assert get_prems_index(prems, [("concl", ("not", Equality)), -1]) == 2
    assert get_prems_index(prems, [("concl", ("not", Equality)), 3]) is None
    assert get_prems_index(prems, -1) == 3
    assert get_prems_index(prems, -5) is None
    assert by_rewrite(inv_l, index=("concl", PredApply(G, w)))(z) is None
    side = by_auto(clos, e_in, inv_in)
    for tacs, desc in [
            ([by_rewrite(inv_l, index=EQ), by_rewrite(id_l, index=EQ), side],
             "rewrite(inv_l, index=('concl', Equality))"),
            ([by_each(side), by_rewrite(inv_l), by_each(side),
              by_rewrite(id_l), side], "each(auto(clos, e_in, inv_in))"),
            ([by_focus(by_steps(by_rewrite(inv_l), by_rewrite(id_l, index=-1)),
                       EQ), by_each(side)],
             "focus(rewrite(inv_l); rewrite(id_l), ('concl', Equality))")]:
        t = Theorem("p", goal, by_steps(by_rewrite(assoc, reverse=True),
                                        *tacs), symbols=S)
        assert t.verify() and desc in t.explain()
        assert "axioms: assoc" in t.explain()
    # by_each fails if it works nowhere; by_focus leaves the others.
    assert by_each(by_rewrite(id_r))(z) is None
    z2 = by_focus(by_rewrite(inv_l), EQ)(z)
    p2 = get_syms_prems_concl(z2)[1]
    assert len(p2) == 4 and "m(e, b" in formula_str(p2[-1])
    assert by_focus(by_rewrite(inv_l), 0)(z) is None


def test_patterns ():
    # index= (a subgoal), at= (a subterm) and asm= (a premise) as
    # patterns in the logical notation.
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import match_pattern, term_pattern
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    clos, e_in, inv_in, assoc, id_l, id_r, inv_l, inv_r = _rel_group(S)
    f = parse_formula("∀a b. G(a) ∧ G(b) ∧ m(a, b) = e → b = inv(a)",
                      symbols=S)
    assert match_pattern("_ = inv(_)", f)
    # No ⊢ is about the premises too; ⊢ C about the conclusion alone.
    assert match_pattern("_ = e", f) and not match_pattern("⊢ _ = e", f)
    assert match_pattern("⊢ _ = inv(_)", f)
    assert match_pattern("∀x y. ⊢ y = inv(x)", f)
    assert not match_pattern("∀x y. |- y = x", f)
    assert match_pattern("G(?x) ∧ m(?x, _) = e ⊢ _ = inv(?x)", f)
    assert not match_pattern("G(?x) ∧ m(_, ?x) = e ⊢ _ = inv(?x)", f)
    assert match_pattern("G(?x) ∧ m(?x, _) = e → _ = inv(?x)", f)
    # Distinct premises.
    assert match_pattern("G(_) ∧ G(_) → _", f)
    assert not match_pattern("G(_) ∧ G(_) ∧ G(_) → _", f)
    assert match_pattern("∀x y. _ → y = inv(x)", f)
    assert not match_pattern("a = b", f)

    goal = "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b"
    side = by_auto(clos, e_in, inv_in)
    t = Theorem("p", goal, by_steps(
        by_rewrite(assoc, reverse=True),
        by_rewrite(inv_l, index="_ → m(_, _) = _"),
        by_each(side, index="G(_)"),
        by_rewrite(id_l, index="_ = b"),
        by_auto(clos, e_in, inv_in, index="G(_)")), symbols=S)
    assert t.verify()
    ex = t.explain()
    assert "rewrite(inv_l, index='_ → m(_, _) = _')" in ex
    assert "each(auto(clos, e_in, inv_in), 'G(_)')" in ex
    z = by_rewrite(assoc, reverse=True)(
        make_proofstate(parse_formula(goal, symbols=S)))
    assert by_rewrite(inv_l, index="_ = e")(z) is None
    # The index-th of the subgoals that match.
    z2 = by_focus(by_auto(clos, e_in, inv_in), ["G(_)", 1])(z)
    p2 = [formula_str(x) for x in get_syms_prems_concl(z2)[1]]
    assert len(p2) == 3 and not any(x.endswith("→ G(b1)") for x in p2)
    assert any(x.endswith("→ G(a)") for x in p2)

    # at=: the subterm to rewrite.
    k = Symbol("k", integer=True, nonnegative=True)
    Fn = Function("F")
    T = {"F": Fn, "k": k}
    F_step = Theorem("F_step", "∀k. F(k + 2) = F(k + 1) + F(k)",
                     axiom=True, symbols=T)
    z = make_proofstate(parse_formula(
        "∀k. F(k + 3) = F(k + 2) + F(k + 1)", symbols=T))
    assert term_pattern("F(k + 3)", z).has(Wild)
    z3 = by_rewrite(F_step, at="F(k + 2)")(z)
    assert "F(k) + 2*F(k + 1)" in formula_str(get_syms_prems_concl(z3)[1][0])
    assert by_rewrite(F_step, at="F(k + 5)")(z) is None
    assert not get_syms_prems_concl(by_rewrite(F_step, at="F(k + 3)")(z))[1]

    # asm=: rewrite a premise (rw ... at h).
    z = make_proofstate(parse_formula("∀x. G(m(e, x)) ∧ G(x) → G(inv(x))",
                                      symbols=S))
    z4 = by_rewrite(id_l, asm="G(m(_, _))")(z)
    p4 = [formula_str(x) for x in get_syms_prems_concl(z4)[1]]
    assert len(p4) == 2 and "G(x) → G(inv(x))" in p4[0]
    assert by_rewrite(id_l, asm="H(_)")(z) is None
    assert by_rewrite(id_l, asm=5)(z) is None
    fn = Function("f")
    z = make_proofstate(parse_formula("∀x. f(x) = 2*x ∧ P(f(x) + 1) → Q(x)",
                                      symbols={"f": fn}))
    z5 = by_rewrite_asm(asm="P(_)")(z)
    assert "P(2*x + 1)" in formula_str(get_syms_prems_concl(z5)[1][0])
    # In a Proof, the name of a fact.
    id_l0 = Theorem("id_l0", "∀a. m(e, a) = a", axiom=True, symbols=S)
    pf = Proof("pf", "∀x. G(m(e, x)) ∧ (∀y. G(y) → H(y)) → H(x)", symbols=S)
    pf.have("h3", "G(x)", by_steps(by_rewrite(id_l0, asm="h1"), by_auto()),
            using=["h1"])
    th = pf.show(by_auto(), using=["h2", "h3"])
    assert th.verify() and "axioms: id_l0" in th.explain()


def test_pattern_names ():
    # A name without a number at its end is any of its renamed
    # variants (x, x1, x11, ...), each occurrence anew.
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import match_pattern, term_matcher
    z = parse_formula("∀x1 x11. P(x1) ∧ Q(x11) → R(x1, x11)")
    assert match_pattern("P(x) ∧ Q(x) → R(x, x)", z)
    assert match_pattern("P(x1) → R(x1, _)", z)
    assert not match_pattern("P(x11) → _", z)
    assert not match_pattern("P(?u) ∧ Q(?u) → _", z)
    assert not match_pattern("P(y) → _", z)
    # A name of one symbol is that symbol.
    z = parse_formula("∀a. G(a) → m(e, a) = a", symbols={"m": Function("m")})
    assert match_pattern("G(a) → m(e, a) = a", z)
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    clos, e_in, inv_in, assoc, id_l, id_r, inv_l, inv_r = _rel_group(S)
    side = by_auto(clos, e_in, inv_in)
    t = Theorem("p", "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b", by_steps(
        by_rewrite(assoc, reverse=True), by_rewrite(inv_l, index="_ = b"),
        by_each(side, index="G(_)"), by_rewrite(id_l, index="m(e, b) = b"),
        by_auto(clos, e_in, inv_in, index="G(b)")), symbols=S)
    assert t.verify()
    # at= after the renaming of k.
    k = Symbol("k", integer=True, nonnegative=True)
    Fn = Function("F")
    T = {"F": Fn, "k": k,
         "k1": Symbol("k1", integer=True, nonnegative=True)}
    F_step = Theorem("F_step", "∀k. F(k + 2) = F(k + 1) + F(k)",
                     axiom=True, symbols=T)
    z = parse_formula("∀k1. F(k1 + 3) = F(k1 + 2) + F(k1 + 1)", symbols=T)
    k1 = get_syms_prems_concl(z)[0][0]
    f = term_matcher("F(k + 2)", z)
    assert f(Fn(k1 + 2)) and not f(Fn(Symbol("j") + 2))
    z = by_rewrite(F_step, at="F(k + 2)")(make_proofstate(z))
    assert "2*F(k" in formula_str(get_syms_prems_concl(z)[1][0])


def test_pattern_somewhere ():
    # …(p): p somewhere inside (context of Coq's Ltac), nested, also
    # under binders, where ?x may not take a bound variable.
    from sympy import Function, Equality
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import match_pattern, \
        term_matcher, FormulaSyntaxError
    from sympy_matrix_tools.logic_tools import formula_match
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    z = parse_formula("∀a. G(a) → a = e ∨ P(inv(a))", symbols=S)
    # ("concl", Equality) is "contains", "_ = _" is "is".
    assert formula_match(("concl", Equality), z)
    assert not match_pattern("_ = _", z)
    assert match_pattern("…(_ = _)", z) and match_pattern("...(_ = _)", z)
    assert match_pattern("…(P(…(inv(_))))", z)
    assert match_pattern("G(?x) → …(inv(?x))", z)
    assert not match_pattern("…(inv(e))", z)
    z = parse_formula("∀a b. G(a) ∧ (∀c. G(c) → G(inv(c))) ∧ "
                      "m(a, inv(b)) = e → b = inv(a)", symbols=S)
    for t, want in [
            ("…(G(inv(_))) → _", True),
            ("…(G(inv(c))) → _", True),
            ("…(G(inv(?x))) ∧ G(?x) → _", False),     # the scope of c
            ("m(?x, …(inv(?y))) = e → ?y = inv(?x)", True),
            ("m(?x, …(inv(?y))) = e → ?x = inv(?y)", False),
            ("m(…(inv(_)), _) = _ → _", False),
            ("…(m(_, …(inv(_)))) → _", True),
            ("(∀u. G(u) → …(inv(u))) → _", True),
            ("(∀u. G(u) → …(inv(a))) → _", False)]:
        assert match_pattern(t, z) == want, t
    f = term_matcher("m(_, …(inv(_)))", z)
    a, b = Symbol("a"), Symbol("b")
    assert f(m(a, inv(b))) and not f(m(a, b))
    with pytest.raises(FormulaSyntaxError):
        parse_formula("…(P(x))")
    # In the tactics.
    id_l = Theorem("id_l0", "∀a. m(e, a) = a", axiom=True, symbols=S)
    z = make_proofstate(parse_formula(
        "∀x. G(m(e, x)) ∧ H(m(e, inv(x))) → H(inv(x))", symbols=S))
    z2 = by_rewrite(id_l, asm="…(inv(_))")(z)
    assert "H(inv(x)) ∧ G(m(e, x))" in formula_str(
        get_syms_prems_concl(z2)[1][0])
    z = make_proofstate(parse_formula("∀x. P(m(e, x), m(e, inv(x)))",
                                      symbols=S))
    z3 = by_rewrite(id_l, at="m(_, …(inv(_)))")(z)
    assert "P(m(e, x), inv(x))" in formula_str(get_syms_prems_concl(z3)[1][0])
    assert by_rewrite(id_l, index="…(inv(_))")(z) is not None
    assert by_rewrite(id_l, index="…(inv(e))")(z) is None


def test_pattern_somewhere_several ():
    # …(p, q, ...): instances of all of them at distinct places (none
    # inside another), in any order, ?x the same in all; in index,
    # asm= and at= alike.
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import match_pattern, term_matcher
    m, inv = Function("m"), Function("inv")
    S = {"m": m, "inv": inv, "e": Symbol("e")}
    z = parse_formula("∀a b. G(a) ∧ G(b) → m(a, b) = inv(e)", symbols=S)
    for t, want in [
            ("…(a, b)", True), ("…(b, a)", True), ("…(a, e)", True),
            ("…(a, a)", False),                 # a is there once
            ("…(m(_, _), inv(_))", True),
            ("…(m(a, _), a)", False),           # a is inside m(a, b)
            ("…(?x, ?x)", False),
            ("…(m(?x, _), ?x)", False), ("…(?x, m(?x, _))", False),
            ("G(_) ∧ …(a, b) → _", False),      # no premise has both
            ("…(G(a), G(b)) → _", False)]:
        assert match_pattern(t, z) == want, t
    z = parse_formula("∀a. m(a, inv(a)) = e", symbols=S)
    assert match_pattern("…(inv(?x), ?x)", z)
    assert not match_pattern("…(m(?x, _), inv(?x))", z)   # nested
    a, b = Symbol("a"), Symbol("b")
    f = term_matcher("…(a, b)", z)
    assert f(m(a, inv(b))) and not f(m(a, a)) and not f(a)
    # The tactics.
    eq = Theorem("eq_fg", "∀x. f(x) = g(x)", axiom=True)
    z = make_proofstate(parse_formula(
        "P(m(f(a), f(b)), k(f(a) + f(b)), f(a), f(b))", symbols=S))
    def res (**kw):
        y = by_rewrite(eq, occurrence="any", **kw)(z)
        return formula_str(get_syms_prems_concl(y)[1][0])
    assert res(at="…(a, b)") == "P(m(g(a), g(b)), k(g(a) + g(b)), g(a), g(b))"
    assert res(at="k(…(a, b))") == "P(m(f(a), f(b)), k(g(a) + g(b)), f(a), f(b))"
    assert res(at="m(…(a), …(b))") \
        == "P(m(g(a), g(b)), k(f(a) + f(b)), f(a), f(b))"
    eq2 = Theorem("eq_fg2", "∀x y. f(x, y) = g(x, y)", axiom=True)
    z = make_proofstate(parse_formula("Q(f(a, c)) ∧ R(f(b, c)) ∧ S(f(a, b))"))
    y = by_rewrite(eq2, index="…(a, b)")(z)
    assert [formula_str(p) for p in get_syms_prems_concl(y)[1]] \
        == ["Q(f(a, c))", "R(f(b, c))", "S(g(a, b))"]
    z = make_proofstate(parse_formula(
        "∀x. Q(f(a, c)) ∧ S(f(a, b)) → T(x)"))
    y = by_rewrite(eq2, asm="…(a, b)")(z)
    assert "S(g(a, b))" in formula_str(get_syms_prems_concl(y)[1][0])


def test_pattern_in_the_arguments ():
    # Q(…(a)): Q applied to arguments, however many, that contain a;
    # also functions, bound function variables (Apply), and at=.
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import match_pattern, term_matcher
    m = Function("m")
    z = parse_formula("P(b) ∧ Q(c, m(a, d)) → R(a)")
    for t, want in [
            ("Q(…(a)) → _", True), ("Q(…(b)) → _", False),
            ("Q(…(a, c)) → _", True), ("Q(…(c, c)) → _", False),
            ("Q(…(m(_, _))) → _", True), ("Q(…(m(…(a, d)))) → _", True),
            ("Q(_, m(…(d))) → _", True), ("m(…(d))", False),
            ("R(…(a))", True), ("P(…(b)) → _", True),
            ("Q(…(?x)) → R(?x)", True), ("Q(…(?x)) → R(?x) ∧ _", False)]:
        assert match_pattern(t, z) == want, t
    a, d = Symbol("a"), Symbol("d")
    f = term_matcher("m(…(a))", z)
    assert f(m(a, d)) and f(m(d, m(a))) and not f(m(d, d))
    z = parse_formula("∀f. f(a, b) = c → P(f(a, d))")
    assert match_pattern("f(…(b)) = _ → _", z)
    assert match_pattern("P(f(…(d)))", z)
    eq = Theorem("eq_gh", "∀x. g(x) = h(x)", axiom=True)
    z = make_proofstate(parse_formula("P(m(g(a), g(b)), k(g(a), g(c)))",
                                      symbols={"m": m}))
    y = by_rewrite(eq, at="m(…(a))", occurrence="any")(z)
    assert formula_str(get_syms_prems_concl(y)[1][0]) \
        == "P(m(h(a), h(b)), k(g(a), g(c)))"


def test_pattern_equation_head ():
    # …(=): = is the head of an equation, a place of its own (as Q of
    # Q(a)); a pattern with no → is about the premises too.
    from sympy_matrix_tools import parse_formula
    from sympy_matrix_tools.logic_parser import match_pattern
    z = parse_formula("∀a. G(a) ∧ m(a, a) = e → P(a) ∨ a = e")
    for t, want in [
            ("…(=)", True), ("⊢ …(=)", True), ("…(=, a)", True),
            ("…(=, =)", False), ("…(=) ⊢", True), ("_ = _", True),
            ("⊢ _ = _", False), ("G(_)", True), ("⊢ G(_)", False),
            ("∀x. ⊢ P(x) ∨ x = e", True), ("∀x. ⊢ x = e", False)]:
        assert match_pattern(t, z) == want, t
    z = parse_formula("∀a. G(a) → P(a)")
    assert not match_pattern("…(=)", z)
    z = parse_formula("a = b ∨ c = d")
    assert match_pattern("…(=, =)", z) and match_pattern("…(=, d)", z)
    assert not match_pattern("…(=, =, =)", z)


def test_rewrite_at_formulas ():
    # at= takes formula patterns too, as index and asm= do: the
    # subformulas of that form (inside a predicate, an →, an =).
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import FormulaSyntaxError
    eq = Theorem("eq_fg1", "∀x. f(x) = g(x)", axiom=True)
    z = make_proofstate(parse_formula(
        "(P(f(a)) → Q(f(b))) → R(f(c)) ∧ f(d) = e"))
    def res (**kw):
        y = by_rewrite(eq, occurrence="any", **kw)(z)
        return None if y is None else \
            [formula_str(p) for p in get_syms_prems_concl(y)[1]]
    main = "(P(f(a)) → Q(f(b))) → R(f(c))"
    assert res(asm=0, at="P(_)")[1] == "(P(g(a)) → Q(f(b))) → f(d) = e"
    assert res(asm=0, at="Q(_)")[1] == "(P(f(a)) → Q(g(b))) → f(d) = e"
    assert res(asm=0, at="P(_) → _")[1] \
        == "(P(g(a)) → Q(g(b))) → f(d) = e"
    assert res(at="_ = e") == ["(P(f(a)) → Q(f(b))) → g(d) = e", main]
    assert res(at="…(=)") == ["(P(f(a)) → Q(f(b))) → g(d) = e", main]
    assert res(at="R(_)") is None
    assert res(at="f(_)") == ["(P(f(a)) → Q(f(b))) → g(d) = e", main]
    # ⊢ with asm= is an error (it is the arrow of the subgoal); without
    # asm=, it chooses by shape (test_rewrite_at_shape).  → C is not ⊢ C.
    with pytest.raises(ValueError):
        res(asm=0, at="⊢ R(_)")
    with pytest.raises(FormulaSyntaxError):
        res(at="→ R(_)")
    with pytest.raises(ValueError):
        res(asm="P(_) ⊢")


def test_rewrite_at_in ():
    # at=("in", outer, inner): the regions of inner inside those of
    # outer, counted there; nested.  A list is "and" of one place.
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    eq = Theorem("eq_fg3", "∀x. f(x) = g(x)", axiom=True)
    z = make_proofstate(parse_formula(
        "(P(m(f(a), f(b))) → Q(m(f(c), f(d)))) → R(m(f(e), f(h)))"))
    def res (**kw):
        y = by_rewrite(eq, occurrence="any", **kw)(z)
        return None if y is None else \
            formula_str(get_syms_prems_concl(y)[1][0])
    tail = " → R(m(f(e), f(h)))"
    assert res(asm=0, at=("in", "P(_) → _", ["m(_, _)", 1])) \
        == "(P(m(f(a), f(b))) → Q(m(g(c), g(d))))" + tail
    assert res(asm=0, at=("in", "P(_) → _", "m(_, _)")) \
        == "(P(m(g(a), g(b))) → Q(m(g(c), g(d))))" + tail
    assert res(asm=0, at=("in", ("in", "P(_) → _", "Q(_)"), ["f(_)", 1])) \
        == "(P(m(f(a), f(b))) → Q(m(f(c), g(d))))" + tail
    assert res(asm=0, at=("in", "Q(_)", ["m(_, _)", 1])) is None
    assert res(asm=0, at=("in", "R(_)", "m(_, _)")) is None
    assert res(asm=0, at=["P(_) → _", "m(_, _)", 1]) is None
    assert res(at=("in", "R(_)", ["f(_)", -1])) \
        == "(P(m(f(a), f(b))) → Q(m(f(c), f(d)))) → R(m(f(e), g(h)))"


def test_rewrite_at_shape ():
    # An at= with ⊢ (the arrow of the subgoal) in its outer pattern
    # chooses by the shape of the subgoal, as index does, and its
    # regions are the written sides: "⊢ C" the conclusion, "X ⊢" the
    # premises that match X, "X ⊢ C" both ("_ ⊢ _" the whole).  The →
    # inside the subgoal is never ⊢.  Without index it chooses the
    # subgoal.
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_parser import match_pattern, \
        FormulaSyntaxError
    eq = Theorem("eq_fg4", "∀x. f(x) = g(x)", axiom=True)
    def res (z, tac):
        y = tac(z)
        return None if y is None else \
            [formula_str(p) for p in get_syms_prems_concl(y)[1]]
    z = make_proofstate(parse_formula("(P(f(a)) → Q(f(b))) → R(f(c))"))
    rw = lambda at, **kw: res(z, by_rewrite(eq, occurrence="any", at=at,
                                            **kw))
    assert rw("⊢ _") == ["(P(f(a)) → Q(f(b))) → R(g(c))"]
    assert rw("_ ⊢") == ["(P(g(a)) → Q(g(b))) → R(f(c))"]
    assert rw("_ ⊢ _") == ["(P(g(a)) → Q(g(b))) → R(g(c))"]
    assert rw("(P(_) → Q(_)) |- R(_)") == ["(P(g(a)) → Q(g(b))) → R(g(c))"]
    assert rw(("in", "_ ⊢", "P(_)")) == ["(P(g(a)) → Q(f(b))) → R(f(c))"]
    assert rw(("in", "(P(_) → Q(_)) ⊢", "Q(_)")) \
        == ["(P(f(a)) → Q(g(b))) → R(f(c))"]
    assert rw(("in", "⊢ R(_)", "R(_)")) == ["(P(f(a)) → Q(f(b))) → R(g(c))"]
    assert rw(("in", "⊢ R(_)", "P(_)")) is None    # P is not in R(…)
    assert rw("⊢ Q(_)") is None                    # the conclusion is R
    assert rw("P(_) ⊢") is None                    # no premise P(…)
    # Inside a region, → is an implication.
    assert rw(("in", "_ ⊢", ["P(_) → _", "…(b)"])) \
        == ["(P(g(a)) → Q(g(b))) → R(f(c))"]
    assert rw(("in", "_ ⊢", ["f(_)", 1])) \
        == ["(P(f(a)) → Q(g(b))) → R(f(c))"]
    # Several premises: each that matches is a region; a number picks one.
    z = make_proofstate(parse_formula("P(f(a)) ∧ P(f(b)) ∧ S(f(d)) → R(f(c))"))
    assert rw("P(_) ⊢") == ["(P(g(a)) ∧ P(g(b)) ∧ S(f(d))) → R(f(c))"]
    assert rw(["P(_) ⊢", -1]) == ["(P(f(a)) ∧ P(g(b)) ∧ S(f(d))) → R(f(c))"]
    with pytest.raises(ValueError):
        rw(["P(_) ⊢", "…(a)"])
    # Without index, the first subgoal where at= applies.
    z = make_proofstate(parse_formula(
        "(S(f(e)) → T(f(e))) ∧ ((P(f(a)) → Q(f(b))) → R(f(c)))"))
    assert rw("⊢ R(_)") \
        == ["S(f(e)) → T(f(e))", "(P(f(a)) → Q(f(b))) → R(g(c))"]
    assert rw("⊢ R(_)", index=0) is None
    assert rw("f(_)") == ["S(f(e)) → T(g(e))",
                          "(P(f(a)) → Q(f(b))) → R(f(c))"]
    # By a premise: the equation itself is not rewritten.
    z = make_proofstate(parse_formula(
        "∀a. f(a) = g(a) ∧ (P(f(a)) → Q(f(a))) → R(f(a))"))
    assert res(z, by_rewrite_asm(0, at="_ ⊢ _", occurrence="any")) \
        == ["∀a. (f(a) = g(a) ∧ (P(g(a)) → Q(g(a)))) → R(g(a))"]
    assert res(z, by_rewrite_asm(0, at="_ ⊢", occurrence="any")) \
        == ["∀a. (f(a) = g(a) ∧ (P(g(a)) → Q(g(a)))) → R(f(a))"]
    # In index: "X ⊢" is a premise X; "X → Y" without ⊢ is the subgoal
    # X ⊢ Y, or a premise or the conclusion X → Y.
    z1 = parse_formula("∀a. P(a) → Q(a)")
    z2 = parse_formula("∀a. (P(a) → Q(a)) → R(a)")
    pm = lambda t: [match_pattern(t, w) for w in (z1, z2)]
    assert pm("(P(_) → Q(_)) ⊢") == [False, True]
    assert pm("P(_) ⊢") == [True, False]
    assert pm("P(_) → _") == [True, True]
    assert pm("P(_) → R(_)") == [False, False]
    assert pm("⊢ Q(_)") == [True, False]
    assert match_pattern("∀x. (P(x) → Q(x)) ⊢ R(x)", z2)
    assert not match_pattern("∀x. (P(x) → Q(x)) ⊢ Q(x)", z2)
    for t in ["→ R(_)", "P(_) →", "⊢ P(_) ⊢"]:
        with pytest.raises(FormulaSyntaxError):
            match_pattern(t, z2)


def test_rewrite_at_places ():
    # at= is a region; occurrence is "one" (default: the first
    # instance, all its occurrences), a number or a list (occurrences
    # of the first instance), "any" (every instance) or "all".
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    m, Fn, inv = Function("m"), Function("F"), Function("inv")
    S = {"m": m, "F": Fn, "inv": inv, "e": Symbol("e")}
    def res (eq, z, **kw):
        y = by_rewrite(eq, **kw)(z)
        return None if y is None else \
            formula_str(get_syms_prems_concl(y)[1][0])
    mab = Theorem("mab", "m(a, b) = c", axiom=True, symbols=S)
    z = make_proofstate(parse_formula("P(F(m(a, b)), m(a, b))", symbols=S))
    assert res(mab, z, at="F(_)") == "P(F(c), m(a, b))"
    assert res(mab, z) == "P(F(c), c)"
    assert res(mab, z, occurrence=1) == "P(F(m(a, b)), c)"
    assert res(mab, z, occurrence=2) is None
    mxy = Theorem("mxy", "∀x y. m(x, y) = n(x)", axiom=True, symbols=S)
    z = make_proofstate(parse_formula("P(F(m(a, b), m(c, d)), m(a, b))",
                                      symbols=S))
    assert res(mxy, z, at="F(_, _)") == "P(F(n(a), m(c, d)), m(a, b))"
    assert res(mxy, z, at="F(_, _)", occurrence="any") == \
        "P(F(n(a), n(c)), m(a, b))"
    assert res(mxy, z, occurrence="any") == "P(F(n(a), n(c)), n(a))"
    assert res(mxy, z, at="H(_)") is None
    # Nested instances, from the inside out; by_repeat.
    id_l = Theorem("id_l0", "∀a. m(e, a) = a", axiom=True, symbols=S)
    z = make_proofstate(parse_formula("P(m(e, m(e, x)), m(e, inv(x)))",
                                      symbols=S))
    assert res(id_l, z) == "P(m(e, x), m(e, inv(x)))"
    assert res(id_l, z, occurrence="any") == "P(x, inv(x))"
    assert res(id_l, z, at="m(_, …(inv(_)))") == "P(m(e, m(e, x)), inv(x))"
    y = by_repeat(by_rewrite(id_l))(z)
    assert formula_str(get_syms_prems_concl(y)[1][0]) == "P(x, inv(x))"
    assert by_repeat(by_rewrite(mab))(z) is None
    cm = Theorem("cm", "∀x y. m(x, y) = m(y, x)", axiom=True, symbols=S)
    z = make_proofstate(parse_formula("P(m(a, b))", symbols=S))
    y = by_repeat(by_rewrite(cm))(z)            # stops at a cycle
    assert formula_str(get_syms_prems_concl(y)[1][0]) == "P(m(b, a))"
    # Offsets: the region F(k + 2) is itself the instance.
    k = Symbol("k", integer=True, nonnegative=True)
    T = {"F": Fn, "k": k}
    F_step = Theorem("F_step", "∀k. F(k + 2) = F(k + 1) + F(k)",
                     axiom=True, symbols=T)
    z = make_proofstate(parse_formula(
        "∀k. F(k + 3) = F(k + 2) + F(k + 5)", symbols=T))
    assert res(F_step, z, at="F(k + 2)") == \
        "∀k. F(k + 3) = F(k) + F(k + 1) + F(k + 5)"
    assert res(F_step, z, at="F(_ + 2)", occurrence="any") == \
        "∀k. F(k + 1) + F(k + 2) = F(k) + F(k + 1) + F(k + 3) + F(k + 4)"
    # Under a binder: the subterm with the bound variable is not
    # rewritten; "all" fails, with a reason in verify().
    z = make_proofstate(parse_formula(
        "∀x. (∀c. Q(m(e, c), m(e, x))) → R(x)", symbols=S))
    assert res(id_l, z, asm=0) == "∀x. (∀c. Q(m(e, c), x)) → R(x)"
    assert res(id_l, z, asm=0, occurrence="all") is None
    th = Theorem("bad", "∀x. (∀c. Q(m(e, c), m(e, x))) → R(x)",
                 by_steps(by_rewrite(id_l, asm=0, at="m(e, c)"), by_auto()),
                 symbols=S)
    with pytest.raises(ValueError, match="eliminate the ∀ first"):
        th.verify()
    assert "occurrence='all'" in by_rewrite(id_l, at="m(_, _)",
                                            occurrence="all").desc
    assert by_repeat(by_rewrite(id_l)).desc == "repeat(rewrite(id_l0))"


def test_index_specs ():
    # index=, at= and asm= take the same specifications: a pattern
    # string, a condition, with a number in a list for the n-th; a
    # name is ("name", "b").
    from sympy import Function
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        get_syms_prems_concl, formula_str
    from sympy_matrix_tools.logic_tools import get_prems_index
    m, Fn = Function("m"), Function("F")
    S = {"m": m, "F": Fn, "e": Symbol("e")}
    def res (eq, z, **kw):
        y = by_rewrite(eq, **kw)(z)
        return None if y is None else \
            formula_str(get_syms_prems_concl(y)[1][0])
    mxy = Theorem("mxy", "∀x y. m(x, y) = n(x)", axiom=True, symbols=S)
    z = make_proofstate(parse_formula("P(F(m(a, b)), F(m(c, d)), m(a, b))",
                                      symbols=S))
    assert res(mxy, z, at=["F(_)", 1]) == "P(F(m(a, b)), F(n(c)), m(a, b))"
    assert res(mxy, z, at=("F(_)", -1)) == "P(F(m(a, b)), F(n(c)), m(a, b))"
    assert res(mxy, z, at=["F(_)", 2]) is None
    assert res(mxy, z, at=[("not", "F(_)"), "m(_, _)", -1]) == \
        "P(F(m(a, b)), F(m(c, d)), n(a))"
    with pytest.raises(ValueError):
        by_rewrite(mxy, at=1)(z)
    assert "at=['F(_)', 1]" in by_rewrite(mxy, at=["F(_)", 1]).desc
    # asm= as an index of the premises.
    id_l = Theorem("id_l0", "∀a. m(e, a) = a", axiom=True, symbols=S)
    z = make_proofstate(parse_formula(
        "∀x. G(m(e, x)) ∧ G(m(e, e)) → H(x)", symbols=S))
    ys = [res(id_l, z, asm=["G(m(e, _))", i]) for i in (0, 1)]
    assert sum("G(e)" in y and "G(m(e, x))" in y for y in ys) == 1
    assert sum("G(x)" in y and "G(m(e, e))" in y for y in ys) == 1
    assert res(id_l, z, asm=["G(m(e, _))", 2]) is None
    # A string in a list or a tuple is a pattern too; a name is
    # ("name", ...).
    gs = [parse_formula(t, symbols=S) for t in
          ["∀b3. G(b3)", "∀a. H(a)", "G(e)"]]
    assert get_prems_index(gs, ["G(_)", -1]) == 2
    assert get_prems_index(gs, ("name", "b")) == 0
    assert get_prems_index(gs, [("name", "a"), "H(_)"]) == 1
    assert get_prems_index(gs, ("concl", "H(_)")) == 1


def test_turnstile_display ():
    # ⊢ shows the arrow of a subgoal (formula_str(turnstile=True), the
    # errors and verify(verbose=True)), and parse_formula reads it as
    # → (once, at the top).
    from sympy_matrix_tools import parse_formula, formula_str, \
        make_proofstate, proofstate_str
    from sympy_matrix_tools.logic_parser import FormulaSyntaxError
    f = parse_formula("∀a. (P(a) → Q(a)) ∧ S(a) ⊢ R(a) ∨ T(a)")
    assert f == parse_formula("∀a. (P(a) → Q(a)) ∧ S(a) → R(a) ∨ T(a)")
    assert formula_str(f, turnstile=True) \
        == "∀a. S(a) ∧ (P(a) → Q(a)) ⊢ R(a) ∨ T(a)"
    assert parse_formula(formula_str(f, turnstile=True)) == f
    assert parse_formula("⊢ P(a)") == parse_formula("P(a)")
    assert parse_formula("P(a) |- Q(a)") == parse_formula("P(a) → Q(a)")
    assert formula_str(parse_formula("∀a. P(a)"), turnstile=True) \
        == "∀a. P(a)"
    for t in ["P(a) ⊢ Q(a) ⊢ R(a)", "(P(a) ⊢ Q(a))", "P(a) ∧ (⊢ Q(a))"]:
        with pytest.raises(FormulaSyntaxError):
            parse_formula(t)
    z = make_proofstate(f)
    s = proofstate_str(z, turnstile=True)
    assert "prem 0: ∀a. S(a) ∧ (P(a) → Q(a)) ⊢ R(a) ∨ T(a)" in s
    assert "gl*: ∀a1. (S(a1) ∧ (P(a1) → Q(a1))) → (R(a1) ∨ T(a1))" in s
    th = Theorem("ts_th", "∀a. P(a) ∧ (P(a) → Q(a)) → Q(a) ∨ R(a)",
                 by_steps(by_rule(disjI1)))
    with pytest.raises(ValueError) as e:
        th.verify()
    assert "prem 0: ∀a. P(a) ∧ (P(a) → Q(a)) ⊢ Q(a)" in str(e.value)


def test_instance_given ():
    # instance(..., given=...): the hypotheses that remain after the
    # values are put in are discharged by modus ponens.
    import warnings
    phs, pss = symbols("phi psi")
    T = {"phi": phs, "psi": pss}
    phi_sq = Theorem("phi_sq", "phi**2 = phi + 1", axiom=True, symbols=T)
    psi_sq = Theorem("psi_sq", "psi**2 = psi + 1", axiom=True, symbols=T)
    psi_pow = Theorem("psi_pow", "psi**2 - psi = 1",
                      by_steps(by_rewrite(psi_sq), by_cas("expand")),
                      symbols=T)
    assert psi_pow.verify()
    g = psi_pow.discharge([psi_sq], over=["psi"])
    # phi is not a variable of psi_pow: over=[] keeps it free.
    inst = g.instance(psi=1 - phs, over=[])
    assert str(inst) == "instance psi_pow.discharged[psi := 1 - phi]: " \
        "(1 - phi)**2 = 2 - phi → phi + (1 - phi)**2 - 1 = 1"
    tac = by_steps(by_cas("expand"), by_rewrite(phi_sq), by_cas("expand"))
    lem = Theorem("lem", "(1 - phi)**2 = (1 - phi) + 1", tac, symbols=T)
    for gv in [{psi_sq: lem}, {"psi_sq": tac}, tac, lem]:
        r = g.instance(name="r", psi=1 - phs, over=[], given=gv)
        assert str(r) == "theorem r: phi + (1 - phi)**2 - 1 = 1"
        assert r.verify()
        e = r.explain()
        assert "axioms: phi_sq" in e
        assert "given psi_sq: " in e
        assert "proof: mp(psi_pow.discharged[psi := 1 - phi], " in e
    assert "r.given.psi_sq\n    (1 - phi)**2 = 2 - phi\n" \
        "    proof: cas(expand); rewrite(phi_sq); cas(expand)" in e or \
        "given psi_sq: lem" in e
    r = g.instance(name="r", psi=1 - phs, over=[], given=tac)
    assert "given psi_sq: r.given.psi_sq\n    (1 - phi)**2 = 2 - phi\n" \
        "    proof: cas(expand); rewrite(phi_sq); cas(expand)" in r.explain()
    # With a key, a proof that fails shows the hypothesis when verified.
    r = g.instance(name="r", psi=1 - phs, over=[],
                   given={psi_sq: by_cas("expand")})
    with pytest.raises(ProofError, match="r.given.psi_sq"):
        r.verify()
    r = g.instance(name="r", psi=1 - phs, over=[],
                   given={psi_sq: by_auto(phi_sq)})
    with pytest.raises(ProofError, match="The goal:"):
        r.verify()
    # Without a key, it is tried at once: nothing proved is an error.
    with pytest.raises(ValueError, match="proves none"):
        g.instance(psi=1 - phs, over=[], given=by_cas("expand"))
    # A hypothesis without a given remains; an unknown key; nothing to
    # give.
    r = g.instance(name="r", psi=1 - phs, over=[], given={})
    assert str(r) == "theorem r: (1 - phi)**2 = 2 - phi → " \
        "phi + (1 - phi)**2 - 1 = 1"
    assert r.verify()
    with pytest.raises(ValueError, match="is not a hypothesis"):
        g.instance(psi=1 - phs, over=[], given={phi_sq: lem})
    with pytest.raises(ValueError, match="proves none"):
        psi_pow.instance(given=tac)
    # Keys also by the number and by a pattern of the original.
    for k in [0, "psi**2 = _"]:
        r = g.instance(name="r", psi=1 - phs, over=[], given={k: tac})
        assert r.verify()
    # A hypothesis that SymPy computes to be True: given is not used.
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = g.instance(name="gold", psi=(1 - sqrt(5))/2, over=[], given=tac)
        assert any("proves nothing" in str(x.message) for x in w)
    assert r.verify()
    # Function variables, and a hypothesis under the variables of the
    # values (∀c).
    f, h = Function("f"), Function("h")
    S = {"f": f, "h": h}
    fix = Theorem("fix", "∀x. f(x) = x", axiom=True, symbols=S)
    ff = Theorem("ff", "∀a. f(f(a)) = a", by_steps(by_rewrite(fix),
                 by_rewrite(fix), by_auto()), symbols=S)
    hx = Theorem("hx", "∀c y. h(c, y) = y", axiom=True, symbols=S)
    x, c = symbols("x c")
    gf = ff.discharge([fix], over=["f"])
    r = gf.instance(name="hh", f=Lambda(x, h(c, x)), given={fix: hx})
    assert str(r) == "theorem hh: ∀c a. h(c, h(c, a)) = a"
    assert r.verify()
    assert "axioms: hx" in r.explain()


def test_instance_given_written ():
    # given for the premises written in a theorem (0.50.0): the keys
    # are the numbers in the order written, or patterns.
    phs, pss, x = symbols("phi psi x")
    T = {"phi": phs, "psi": pss}
    phi_sq = Theorem("phi_sq", "phi**2 = phi + 1", axiom=True, symbols=T)
    tac = by_steps(by_cas("expand"), by_rewrite(phi_sq), by_cas("expand"))
    w = Theorem("w", "∀psi. psi**2 = psi + 1 → psi**2 - psi = 1",
                by_steps(by_rewrite_asm(0), by_cas("expand")), symbols=T)
    for gv in [tac, {0: tac}, {"_ = _ + 1": tac}]:
        r = w.instance(name="r", psi=1 - phs, over=[], given=gv)
        assert str(r) == "theorem r: phi + (1 - phi)**2 - 1 = 1"
        assert r.verify()
    e = r.explain()
    assert "proof: mp(w[psi := 1 - phi], r.given.0)" in e
    assert "given 0: r.given.0\n    (1 - phi)**2 = 2 - phi" in e
    assert "axioms: phi_sq" in e
    # Two premises, in the order written (SymPy sorts And), the
    # second one True by computation; a chain A → B → C.
    v = Theorem("v", "∀x. Q(x) ∧ x = 1 → P(x)", axiom=True)
    a1 = Theorem("a1", "Q(1)", axiom=True)
    r = v.instance(name="r", x=1, given={0: a1})
    assert str(r) == "theorem r: P(1)"
    assert r.verify()
    v2 = Theorem("v2", "∀x. x = 1 → Q(x) → P(x)", axiom=True)
    r = v2.instance(name="r", x=1, given={1: a1})
    assert r.verify()
    # A premise without a given remains.
    r = v.instance(name="r", x=1, given={})
    assert str(r) == "theorem r: Q(1) → P(1)"
    assert r.verify()
    with pytest.raises(ValueError, match="given twice"):
        v.instance(x=2, given={0: a1, "Q(_)": a1})
    with pytest.raises(ValueError, match="is not a hypothesis"):
        v.instance(x=1, given={2: a1})
    # A premise with a variable left: closed by ∀ (no values here).
    w2 = Theorem("w2", "∀x. Q(x) → P(x)", axiom=True)
    all_q = Theorem("all_q", "∀y. Q(y)", axiom=True)
    r = w2.instance(name="r", given={"Q(_)": all_q})
    assert str(r) == "theorem r: ∀x. P(x)"
    assert r.verify()
    assert "given 0: r.given.0\n    ∀x. Q(x)" in r.explain()


def test_instance_given_cut ():
    # given with an axiom that the theorem rests on is cut (0.51.0);
    # without a key, the given is tried on every hypothesis and axiom.
    import warnings
    base = Theorem("base", "P(a)", axiom=True)
    step = Theorem("step", "Q(a) → P(a)", by_auto(base))
    pa = Theorem("pa", "R(a) ∧ (R(a) → P(a))", axiom=True)
    pa_thm = Theorem("pa_thm", "P(a)", by_auto(pa))
    t2 = Theorem("t2", "∀x. Q(x) → P(a) ∧ Q(x)", by_auto(base))
    for gv in [{base: pa_thm}, {"base": by_auto(pa)}, pa_thm, by_auto(pa)]:
        r = t2.instance(name="r", given=gv)
        assert str(r) == "theorem r: ∀x. Q(x) → (P(a) ∧ Q(x))"
        assert r.verify()
        e = r.explain()
        assert "axioms: pa\n" in e, e
        assert "cut(base := " in e
    # With values, and a theorem with a premise of its own: the
    # premise Q(a) has no given, so it remains (pa_thm does not give
    # it).
    r = t2.instance(name="r", x=Symbol("a"), given=pa_thm)
    assert str(r) == "theorem r: Q(a) → (P(a) ∧ Q(a))"
    assert r.verify()
    r = step.instance(name="r", given=pa_thm)
    assert str(r) == "theorem r: Q(a) → P(a)"
    assert r.verify()
    assert "axioms: pa\n" in r.explain()
    # A premise and an axiom at once.
    qa = Theorem("qa", "Q(a)", axiom=True)
    t3 = Theorem("t3", "Q(a) → P(a) ∧ Q(a)", by_auto(base))
    r = t3.instance(name="r", given={0: qa, base: pa_thm})
    assert str(r) == "theorem r: P(a) ∧ Q(a)"
    assert r.verify()
    e = r.explain()
    assert "proof: mp(t3, qa); cut(base := pa_thm)" in e, e
    assert "axioms: qa, pa\n" in e or "axioms: pa, qa\n" in e, e
    # A given that rests on the axiom itself is not tried on it.
    with pytest.raises(ValueError, match="proves none"):
        step.instance(given=by_auto(base))
    with pytest.raises(ValueError, match="or an axiom"):
        step.instance(given={qa: pa_thm})


def test_cut_circular ():
    # An axiom replaced by a proof that rests on it stays among the
    # axioms (0.52.0), with a warning and a line of explain().
    import warnings
    ax = Theorem("ax", "P(a)", axiom=True)
    lem = Theorem("lem", "Q(a) → P(a)", by_auto(ax))
    qa = Theorem("qa", "Q(a)", axiom=True)
    p = Theorem("p", "P(a)", by_auto(lem, qa))
    th = Theorem("th", "R(a) → P(a)", by_auto(lem, qa))
    d = th.discharge([ax], over=[])
    makers = [lambda: th.cut(ax, p, name="r"),
              lambda: th.instance(name="r", given={ax: p}),
              lambda: th.instance(name="r", given={ax: by_auto(lem, qa)}),
              lambda: d.instance(name="r", given={ax: p})]
    for make in makers:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            r = make()
            assert any("itself rests on ax" in str(x.message) for x in w)
            # The warning points at the caller, not at fol.py.
            assert all(not x.filename.endswith("sympy_matrix_tools/fol.py") for x in w
                       if "itself rests" in str(x.message))
        assert r.verify()
        e = r.explain()
        assert "circular: ax := " in e, e
        names = [u.name for u in r.dependencies() if u.kind == "axiom"]
        assert "ax" in names, e
    # Not circular: no line, and the axiom is gone.
    pa = Theorem("pa", "R(a) ∧ (R(a) → P(a))", axiom=True)
    p2 = Theorem("p2", "P(a)", by_auto(pa))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = th.cut(ax, p2)
    assert r.verify()
    assert "circular" not in r.explain()
    assert {u.name for u in r.dependencies() if u.kind == "axiom"} == {"pa", "qa"}


def test_turnstile_default ():
    # The subgoals are shown with ⊢ by default (prem), the statement
    # with → (gl); a statement of a Theorem or a Proof may not have ⊢,
    # while Proof.have may.
    from sympy_matrix_tools import parse_formula, make_proofstate, \
        proofstate_str
    z = make_proofstate(parse_formula("∀a. P(a) → Q(a)"))
    assert proofstate_str(z) == "prem 0: ∀a. P(a) ⊢ Q(a)\n" \
        "gl*: ∀a1. P(a1) → Q(a1)"
    assert proofstate_str(z, turnstile=False).startswith(
        "prem 0: ∀a. P(a) → Q(a)\n")
    for t in ["P(a) ⊢ P(a)", "∀a. P(a) |- P(a)"]:
        with pytest.raises(ValueError):
            Theorem("ts_bad", t, by_auto())
        with pytest.raises(ValueError):
            Proof("ts_bad", t)
    pf = Proof("ts_pf", "∀a. P(a) ∧ (P(a) → Q(a)) → Q(a)")
    pf.have("h", "(P(a) → Q(a)) ⊢ (P(a) → Q(a))", by_auto())
    assert pf.show(by_auto()).verify()


def test_linear_equations ():
    # Moving terms across = in auto (0.54.0).
    for s in ["∀x y. x - y = 0 → x = y", "∀x y. x - y = 0 → y = x",
              "∀x y. 2*x = 2*y + 4 → x - 2 = y",
              "∀a b c. a*(b - c) = 0 → a*b = a*c"]:
        th = Theorem("t", s, by_auto())
        assert th.verify()
        assert "    linear: " in th.explain()
    for s in ["∀a b c. b - c = 0 → a*b = a*c",
              "∀x y. x - y = 0 → x = 2*y"]:
        with pytest.raises(ProofError):
            Theorem("t", s, by_auto()).verify()
    # A name of a fact in by_auto adds it to using, also in by_steps.
    pf = Proof("p", "∀x y. x - y = 0 ∧ y = 1 → x = 1")
    pf.have("e", "x = y", by_steps(by_auto("h1")), using=[])
    th = pf.show(by_steps(by_rewrite_asm("e"), by_auto()))
    assert "using h1  by auto(h1)" in str(pf)
    assert "linear: y = 1" not in th.explain()  # an assumption as it is
    # Since 0.57.0, h1, h2, ... name the premises of a Theorem too.
    assert Theorem("t", "∀x y. x - y = 0 → x = y", by_auto("h1")).verify()
    with pytest.raises(ValueError, match="no fact or premise is named"):
        Theorem("t", "∀x y. x - y = 0 → x = y", by_auto("h9")).verify()
    with pytest.raises(ValueError, match="No fact named h9"):
        Proof("q", "∀x y. x - y = 0 → x = y").have(
            "e", "x = y", by_auto("h9"))


def test_countermodel_numerals ():
    # Numerals are individuals (0.55.0): the sizes start at the largest
    # numeral + 1; before, f(1) in a world of size 1 was an IndexError.
    assert find_countermodel("¬((∀x. f(x) = 0) ∧ f(1) = 1)") is None
    assert find_countermodel("¬((∀x. f(x) = 0) ∧ f(1) = 0)") \
        == (2, {'f': (0, 0)})
    with pytest.raises(ValueError, match="numeral 3 needs 4"):
        find_countermodel("P(3)", max_size=3)
    with pytest.raises(ValueError, match="Cannot evaluate f\\(1\\) at 1"):
        holds("f(1) = 0", {"f": [1]})
    # on_limit="stop": the sizes searched, in a warning.
    with pytest.warns(UserWarning, match="searched sizes 1 to 2"):
        assert find_countermodel("∀a. m(a, a) = a ∨ ¬(m(a, a) = a)",
                                 max_size=4, max_worlds=1000,
                                 on_limit="stop") is None
    with pytest.raises(ValueError, match="more than max_worlds"):
        find_countermodel("∀a. m(a, a) = a ∨ ¬(m(a, a) = a)",
                          max_size=4, max_worlds=1000)


def test_by_have ():
    th = Theorem("m2", "∀a b. a - 2*b = 0 → (a - b)**2 = b**2",
                 by_steps(by_have("a = 2*b", by_auto()),
                          by_rewrite_asm("a = 2*b")))
    assert th.verify()
    # A have that does not follow fails with the reason.
    with pytest.raises(ProofError, match=r"have\(x = 2\*y\): auto\(\) did "
                       r"not prove ∀x y\. x - y = 0 ⊢ x = 2\*y"):
        Theorem("bad", "∀x y. x - y = 0 → P(x)",
                by_steps(by_have("x = 2*y", by_auto()), by_auto())).verify()
    # Without by: the new subgoal must be proved too (cut).
    rq = Theorem("rq", "∀x. R(x) → Q(x)", axiom=True)
    pr = Theorem("pr", "∀x. P(x) → R(x)", axiom=True)
    with pytest.raises(ProofError, match="not finished"):
        Theorem("open", "∀x. P(x) → Q(x)",
                by_steps(by_have("R(x)"), by_focus(by_auto(rq), 1))).verify()
    assert Theorem("closed", "∀x. P(x) → Q(x)",
                   by_steps(by_have("R(x)"), by_focus(by_auto(rq), 1),
                            by_auto(pr))).verify()
    th = Theorem("pq", "∀x. P(x) → Q(x)",
                 by_steps(by_have("R(x)", by_auto(pr)), by_auto(rq)))
    assert th.verify()
    assert {u.name for u in th.dependencies()} >= {"pr", "rq"}


def test_premise_names ():
    # Names of premises in a Theorem, by_have(name=, using=) (0.57.0).
    th = Theorem("g", "∀x y. x - y = 0 ∧ y = 1 → x = 1", by_steps(
        by_have("x = y", by_auto(), using=["d"], name="e"),
        by_rewrite_asm("e"), by_rewrite_asm("one")), assume=["d", "one"])
    assert th.verify()
    assert list(th.premise_names()) == ["d", "one"]
    assert "have(x = y, auto(), name=e, using=[d])" in th.explain()
    # Written order: h1 is x - y = 0 (SymPy's order differs).
    th = Theorem("g2", "∀x y. x - y = 0 ∧ y = 1 → x = 1", by_steps(
        by_rewrite_asm("h2", asm="h1"), by_auto()))
    assert [str(f) for f in th.premise_names().values()] == \
        ["Eq(x - y, 0)", "Eq(y, 1)"]
    assert th.verify()
    # using: only the premises named; a step that needs another fails.
    with pytest.raises(ProofError, match="did not prove"):
        Theorem("g3", "∀x y. y = 1 ∧ x - y = 0 → x = 1",
                by_steps(by_have("x = y", by_auto(), using=["h1"]),
                         by_auto())).verify()
    # A have in each subgoal, by the same name.
    th = Theorem("c", "∀x y. x - y = 0 → (x = y ∧ 2*x = 2*y)", by_steps(
        by_each(by_have("x = y", by_auto("h1"), name="e")),
        by_each(by_rewrite_asm("e"))))
    assert th.verify()
    # Unknown names.
    with pytest.raises(ProofError, match="No premise is named h9"):
        Theorem("u", "∀x y. x - y = 0 → x = y",
                by_rewrite_asm("h9")).verify()
    with pytest.raises(ValueError, match="has 2 assumptions"):
        Theorem("a", "P(a) ∧ Q(a) → P(a)", by_auto(), assume=["p"])
    # A name in a Proof's step, defined by by_have there.
    pf = Proof("pp", "∀x y. x - y = 0 ∧ y = 1 → x = 1")
    pf.show(by_steps(by_have("x = y", by_auto("h1"), name="e"),
                     by_rewrite_asm("e"), by_rewrite_asm("h2")))
    assert "name=e" in str(pf)


def test_by_name_and_rename ():
    # by_name, naming steps in by_each, by_rename (0.58.0).
    st = "∀x y. x - y = 0 → (x = y ∧ 2*x = 2*y)"
    for first in [by_each(by_name("d", "_ - _ = 0")),
                  by_each(by_have("x - y = 0", by_auto(), name="d"))]:
        th = Theorem("c", st, by_steps(
            first,
            by_each(by_have("x = y", by_auto(), using=["d"], name="e")),
            by_each(by_rewrite_asm("e"))))
        assert th.verify()
    with pytest.raises(ProofError, match="no premise of the subgoal"):
        Theorem("c", st, by_name("d", "P(_)")).verify()
    # Renaming: x1 → y is y2 here (y and y1 are used in the proofstate).
    from sympy_matrix_tools import make_proofstate, proofstate_str
    z = by_rename("x1", "y", index=1)(make_proofstate(
        Theorem("c", st).statement))
    assert "prem 1: ∀y1 y2. -y1 + y2 = 0 ⊢ 2*y2 = 2*y1" \
        in proofstate_str(z), proofstate_str(z)
    th = Theorem("c", st, by_steps(
        by_rename({"x": "a", "y": "b"}, index=0),
        by_have("a = b", by_auto("h1"), index=0, name="e"),
        by_rewrite_asm("e", index=0), by_auto()))
    assert th.verify()
    assert "rename(x → a, y → b)" in th.explain()
    with pytest.raises(ProofError, match="has no variable z"):
        Theorem("c", st, by_rename("z", "w")).verify()


def test_by_name_goal ():
    # Names of subgoals follow them through the steps (0.59.0).
    ax = Theorem("ax", "∀a. P(a) ∧ Q(a) → N(a)", axiom=True)
    pq = Theorem("pq", "∀a. R(a) → P(a) ∧ Q(a)", axiom=True)
    st = "∀x. R(x) → N(x) ∧ (R(x) ∨ S(x))"
    th = Theorem("t", st, by_steps(
        by_name_goal("g", "⊢ N(_)"),
        by_name_goal("o", "⊢ _ ∨ _"),
        by_rule(ax, index="g"),            # g: ⊢ P(x) and ⊢ Q(x)
        by_have("P(x) ∧ Q(x)", by_auto(pq, "h1"), index=["g", -1]),
        by_each(by_auto(), "g"),           # Q(x) by the new premise
        by_auto(disjI1, index=("goal", "o")),
        by_auto(pq, index="g")))
    assert th.verify()
    with pytest.raises(ProofError, match="not a name of subgoals"):
        Theorem("t", st, by_rule(ax, index=("goal", "zz"))).verify()
    with pytest.raises(ProofError, match="no subgoal is named g now"):
        Theorem("t", st, by_steps(
            by_name_goal("g", "⊢ N(_)"),
            by_auto(ax, pq, index="g"), by_auto(index="g"))).verify()
    # Inside by_focus.
    th = Theorem("t", st, by_steps(
        by_name_goal("g", "⊢ N(_)"),
        by_focus(by_steps(by_rule(ax), by_name_goal("p", "⊢ P(_)"),
                          by_auto(pq, index="p"), by_auto(pq)), "g"),
        by_auto(disjI1)))
    assert th.verify()
    # A metavariable instantiated by a step: the name follows the
    # subgoal that changed, not the one that the step proved.
    from sympy_matrix_tools import make_proofstate
    tr = Theorem("tr", "∀a b c. L(a, b) ∧ L(b, c) → L(a, c)", axiom=True)
    rf = Theorem("rf", "∀a. L(a, a)", axiom=True)
    z = make_proofstate(Theorem(
        "t", "∀x y z w. L(x, y) ∧ L(y, z) ∧ L(z, w) → L(x, w)").statement)
    import sympy_matrix_tools.fol as fol
    fol._goals.append(fol._new_goal_state())
    try:
        z = by_name_goal("g")(z)
        z = by_rule(tr, index="g")(z)
        z = by_rule(tr, index=["g", -1])(z)
        z = by_name_goal("h", ["g", -1])(z)    # L(?a, ?b)
        assert goal_names(z) == {"g": [0, 1, 2], "h": [2]}
        z = by_rule(rf, index="g")(z)          # ?a := x
        assert goal_names(z) == {"g": [0, 1], "h": [0]}
    finally:
        fol._goals.pop()


def test_goal_name_given_again ():
    # A name given again replaces the subgoals it named (0.62.0); the
    # naming in one by_each or by_all is one definition.
    from sympy_matrix_tools import make_proofstate
    import sympy_matrix_tools.fol as fol
    z = make_proofstate(Theorem(
        "t", "∀x. R(x) → P(x) ∧ Q(x) ∧ S(x)").statement)
    fol._goals.append(fol._new_goal_state())
    try:
        z = by_name_goal("g", "⊢ P(_)")(z)
        z = by_name_goal("k", "⊢ P(_)")(z)        # keeps the old one
        z = by_name_goal("g", "⊢ Q(_)")(z)
        assert goal_names(z) == {"g": [1], "k": [0]}
        z = by_each(by_name_goal("g"), "⊢ _(_)")(z)
        assert goal_names(z) == {"g": [0, 1, 2], "k": [0]}
        z = by_all(by_name_goal("k"), "g")(z)
        assert goal_names(z) == {"g": [0, 1, 2], "k": [0, 1, 2]}
        z = by_each(by_name_goal("g"), "⊢ S(_)")(z)
        assert goal_names(z) == {"g": [2], "k": [0, 1, 2]}
    finally:
        fol._goals.pop()
    # goals= of a later step replaces a name, too.
    ax = Theorem("ax", "∀a. P(a) ∧ Q(a) → N(a)", axiom=True)
    th = Theorem("t", "∀x. P(x) ∧ Q(x) ∧ S(x) → N(x) ∧ S(x)", by_steps(
        by_name_goal("g", "⊢ S(_)"),
        by_rule(ax, index="⊢ N(_)", goals=["g", None]),
        by_case("g", by_auto()), by_all(by_auto(), close=True)))
    assert th.verify()
    with pytest.raises(ProofError, match="no subgoal is named g now"):
        Theorem("t", th.statement, by_steps(
            by_name_goal("g", "⊢ S(_)"),
            by_rule(ax, index="⊢ N(_)", goals=["g", None]),
            by_case("g", by_auto()), by_auto(index="g"))).verify()


def test_goals_of_rule_and_have ():
    # goals= of by_rule and by_have (0.60.0).
    import sympy_matrix_tools.fol as fol
    from sympy_matrix_tools import make_proofstate
    ax = Theorem("ax", "∀a. P(a) ∧ Q(a) → N(a)", axiom=True)
    pq = Theorem("pq", "∀a. R(a) → P(a) ∧ Q(a)", axiom=True)
    th = Theorem("t", "∀x. R(x) → N(x)", by_steps(
        by_have("P(x) ∧ Q(x)", goals=["pq", "main"]),
        by_have("Q(x)", by_auto(), index="main", goals=[None, "main2"]),
        by_rule(ax, index="main2", goals=["p", "q"]),
        by_auto(index="q"), by_auto(index="p"),
        by_each(by_auto(pq), "pq")))
    assert th.verify()
    assert "goals=['pq', 'main']" in th.explain()
    with pytest.raises(ValueError, match="goals=\\[None, name\\]"):
        by_have("Q(x)", by_auto(), goals=["a", "b"])
    with pytest.raises(ValueError, match="goals is a list"):
        by_rule(ax, goals="p")
    with pytest.raises(ValueError, match="has 2 premises"):
        Theorem("t", "∀x. R(x) → N(x)",
                by_rule(ax, goals=["a", "b", "c"])).verify()
    # The names of the premises in the order written, with
    # metavariables that the step renames.
    tr = Theorem("tr", "∀a b c. L(a, b) ∧ L(b, c) → L(a, c)", axiom=True)
    z = make_proofstate(Theorem(
        "t", "∀x y z w. L(x, y) ∧ L(y, z) ∧ L(z, w) → L(x, w)").statement)
    fol._goals.append(fol._new_goal_state())
    try:
        z = by_rule(tr, goals=["ab", "bc"])(z)
        assert goal_names(z) == {"ab": [0], "bc": [1]}
        z = by_rule(tr, index="bc", goals=["b2", "c2"])(z)
        assert [formula_str(p).split("→ ")[-1] for p in
                get_syms_prems_concl(z)[1]] == [
            "L(x, ?a(w, x, y, z))", "L(?b(w1, x1, y1, z1), w1)",
            "L(?a(w2, x2, y2, z2), ?b(w2, x2, y2, z2))"], \
            proofstate_str(z)
        assert goal_names(z) == {"ab": [0], "bc": [1, 2], "b2": [2],
                                 "c2": [1]}
    finally:
        fol._goals.pop()


def test_by_case_and_by_all ():
    # by_case (case of Lean) and by_all (all_goals) (0.61.0).
    ax = Theorem("ax", "∀a. P(a) ∧ Q(a) → N(a)", axiom=True)
    pq = Theorem("pq", "∀a. R(a) → P(a) ∧ Q(a)", axiom=True)
    st = "∀x. R(x) → N(x) ∧ (R(x) ∨ S(x))"
    split = by_rule(ax, index="⊢ N(_)", goals=["p", "q"])
    th = Theorem("t", st, by_steps(
        split, by_case("p", by_auto(pq)),
        by_case("q", by_auto(pq), rename={"x": "y"}), by_auto(disjI1)))
    assert th.verify()
    assert "case('q', auto(pq), rename=x → y)" in th.explain()
    th = Theorem("t", st, by_steps(
        split, by_all(by_auto(pq), index="p"),
        by_all(by_auto(pq, disjI1), close=True)))
    assert th.verify()
    def fails (tac, msg):
        with pytest.raises(ProofError, match=msg):
            Theorem("t", st, by_steps(split, tac, by_auto(pq, disjI1))) \
                .verify()
    fails(by_case("p", by_auto()), r"case\('p'\): auto\(\) failed on the "
          r"subgoal 0")
    fails(by_case("q", by_have("S(x)")), r"did not prove the subgoal 1 "
          r".*; subgoals remain:\nprem 0: ∀x. R\(x\) ⊢ S\(x\)")
    # The number is that of the subgoal before the step.
    fails(by_all(by_auto(pq)), r"all\(auto\(pq\)\) failed on the subgoal 2")
    fails(by_all(by_have("S(x)"), index="⊢ Q(_)", close=True),
          "did not prove the subgoal 1")
    fails(by_all(by_auto(pq), index="zz"), "no subgoal is chosen")
