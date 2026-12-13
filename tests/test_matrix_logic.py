# -*- coding: utf-8 -*-
__version__ = '0.60.0' # Time-stamp: <2026-12-13T14:37:33Z>

"""Logic with matrices: parse_formula with matrix binders and
equations, rewrite_goal, cas_goal, Theorem.instance, Theorem.cas,
ledger theorems and structured proofs (Proof)."""

import pytest
from sympy import Symbol, MatrixSymbol, Lambda, Eq, Implies, And, \
    ZeroMatrix, Function
from sympy_matrix_tools import PredApply, ForAll, make_proofstate, \
    rewrite_goal, cas_goal, formula_str, parse_formula, \
    get_syms_prems_concl
from sympy_matrix_tools.fol import Theorem, Proof, by_auto, by_rule, \
    by_rewrite, by_steps, by_cas, by_rewrite_asm, by_induct, by_each, \
    ProofError
from sympy_matrix_tools.derivation import Derivation, cas, rule
from sympy_matrix_tools.matrix_tools import mat_expand

n = Symbol("n", integer=True, positive=True)
S = {"n": n}
S.update({k: MatrixSymbol(k, n, n) for k in "A B C M N P R W".split()})
S.update({k: MatrixSymbol(k, n, 1) for k in ["x", "y"]})
S.update({k: MatrixSymbol(k, 1, 1) for k in ["a", "b"]})
A, B, C, M, N, P, R, W, x = [S[k] for k in "A B C M N P R W x".split()]


def axioms ():
    return dict(
        nonneg_add=Theorem("nonneg_add",
                           "∀a b. nonneg(a) ∧ nonneg(b) → nonneg(a + b)",
                           axiom=True, symbols=S),
        psd_def=Theorem("psd_def", "∀M. psd(M) ↔ (∀x. nonneg(x.T*M*x))",
                        axiom=True, symbols=S),
        le_def=Theorem("le_def", "∀A B. mat_le(A, B) ↔ psd(B - A)",
                       axiom=True, symbols=S))


def test_parse_matrix_binders ():
    f = parse_formula("∀M x. nonneg(x.T*M*x)", symbols=S)
    lam = f.arguments[0]
    assert lam.signature == (M, x)
    assert parse_formula(formula_str(f), symbols=S) == f
    # Without symbols, the bound variables are scalar symbols.
    g = parse_formula("∀M. P(M)")
    assert g.arguments[0].signature == (Symbol("M"),)


def test_parse_equation ():
    x1, y1 = Symbol("x"), Symbol("y")
    f = Function("f")
    e = parse_formula("∀x. f(x) = 2*x ∧ P(x)")
    body = e.arguments[0].expr
    assert Eq(f(x1), 2 * x1) in body.args
    assert formula_str(e) == "∀x. f(x) = 2*x ∧ P(x)" \
        or formula_str(e) == "∀x. P(x) ∧ f(x) = 2*x"
    assert parse_formula(formula_str(e)) == e
    # Comparisons are not equations.
    assert parse_formula("[x <= 3] → P(x)") \
        == Implies(x1 <= 3, PredApply(Symbol("P"), x1))
    assert parse_formula("x = y → (y = x)") \
        == Implies(Eq(x1, y1), Eq(y1, x1))
    q = parse_formula("∀M N x. x.T*(M + N)*x = x.T*M*x + x.T*N*x",
                      symbols=S)
    assert get_syms_prems_concl(q)[2] \
        == Eq(x.T*(M + N)*x, x.T*M*x + x.T*N*x)


def test_ac_unification ():
    from sympy import Wild
    from sympy_matrix_tools import ho_unify, MatrixWild
    Mw, Nw = MatrixWild("M", n, n), MatrixWild("N", n, n)
    rs = list(ho_unify(Mw + Nw, A + B + C))
    assert len(rs) == 6
    assert all((r[Mw] + r[Nw]).doit() == A + B + C for r in rs)
    rs = list(ho_unify(P.T*Mw*P, P.T*A*B*P))
    assert rs == [{Mw: A*B}]
    assert list(ho_unify(P.T*Mw*P, P.T*A*B)) == []
    u, v, w = Symbol("u"), Symbol("v"), Symbol("w")
    U = Wild("U")
    assert len(list(ho_unify(U + w, u + v + w))) == 1


def test_rewrite_and_cas_goal ():
    x1, y1 = Symbol("x"), Symbol("y")
    f = Function("f")
    Ps = Symbol("P")
    double = ForAll(Lambda(x1, Eq(f(x1), 2 * x1)))
    z = make_proofstate(ForAll(Lambda(y1, PredApply(Ps, f(y1) + 1))))
    r = rewrite_goal(z, double)
    assert formula_str(get_syms_prems_concl(r)[1][0]) == "∀y. P(2*y + 1)"
    r2 = rewrite_goal(r, double, reverse=True)
    assert formula_str(get_syms_prems_concl(r2)[1][0]) == "∀y. P(f(y) + 1)"
    assert rewrite_goal(z, ForAll(Lambda(x1, Eq(f(x1 + 1), x1)))) is None
    z = make_proofstate(PredApply(Ps, (x1 + 1)**2 - x1**2))
    r = cas_goal(z, "expand")
    assert get_syms_prems_concl(r)[1][0] == PredApply(Ps, 2 * x1 + 1)
    assert cas_goal(r, "expand") is None


def test_instance ():
    ax = axioms()
    psd_unfold = Theorem("psd_unfold", "∀M x. psd(M) → nonneg(x.T*M*x)",
                         by_auto(ax["psd_def"]), symbols=S)
    i = psd_unfold.instance(x=P*x)
    assert i.kind == "instance"
    assert formula_str(i.statement) \
        == "∀M P x. psd(M) → nonneg(x.T*P.T*M*P*x)"
    with pytest.raises(ValueError):
        psd_unfold.instance(x=P)            # the shapes differ
    with pytest.raises(ValueError):
        psd_unfold.instance(z=x)            # no such variable
    # The inner bound variables are renamed away from the new terms.
    u, v = Symbol("u"), Symbol("v")
    Qs, Rs = Symbol("Q"), Symbol("R")
    th = Theorem("t", ForAll(Lambda(u, Implies(
        ForAll(Lambda(v, PredApply(Qs, u, v))), PredApply(Rs, u)))),
                 axiom=True)
    s = formula_str(th.instance(u=v).statement)
    assert s.startswith("∀v. (∀") and "Q(v, v)" not in s
    assert th.instance(u=v).verify()
    from sympy_matrix_tools.fol import ccontr
    with pytest.raises(ValueError):
        ccontr.instance(A=u)                # A is a formula


def test_cas_theorem ():
    x1, y1 = Symbol("x"), Symbol("y")
    Ps = Symbol("P")
    th = Theorem("all_P", ForAll(Lambda(x1, PredApply(Ps, x1))), axiom=True)
    t = th.instance(x=(y1 + 1)**2 - y1**2).cas("expand")
    assert formula_str(t.statement) == "∀y. P(2*y + 1)"
    assert th in t.dependencies()


def test_ledger_theorem ():
    d = Derivation("ledger")
    d.calc("quad_add", x.T*(M + N)*x, (x.T*M*x + x.T*N*x, cas(mat_expand)))
    d.hypothesis(Eq(W.T, W), "W_sym")
    d.calc("sym", x.T*W.T*x, (x.T*W*x, rule("W_sym")))
    d.calc("bad", P.T*(B - A)*P, (P.T*B*P - P*A*P.T, cas(mat_expand)))
    d.calc("asserted", P.T*(B - A)*P, P.T*B*P - P.T*A*P)
    t = d.theorem("quad_add")
    assert t.kind == "ledger"
    assert formula_str(t.statement) \
        == "∀M N x. x.T*(M + N)*x = x.T*M*x + x.T*N*x"
    assert t.verify()
    assert "checked symbolically and numerically" in t.explain()
    # A hypothesis becomes a premise.
    t2 = d.theorem("sym")
    assert formula_str(t2.statement) == "∀W x. W.T = W → x.T*W.T*x = x.T*W*x"
    assert t2.verify()
    with pytest.raises(ValueError, match="numerical"):
        d.theorem("bad").verify()
    with pytest.raises(ValueError, match="asserted"):
        d.theorem("asserted").verify()
    with pytest.raises(ValueError):
        d.theorem("W_sym")


def test_backward_and_forward ():
    ax = axioms()
    d = Derivation("quadratic forms")
    d.calc("quad_add", x.T*(M + N)*x, (x.T*M*x + x.T*N*x, cas(mat_expand)))
    d.calc("congr_diff", P.T*(B - A)*P,
           (P.T*B*P - P.T*A*P, cas(mat_expand)))
    quad_add = d.theorem("quad_add")
    congr_diff = d.theorem("congr_diff")
    psd_unfold = Theorem("psd_unfold", "∀M x. psd(M) → nonneg(x.T*M*x)",
                         by_auto(ax["psd_def"]), symbols=S)
    psd_add = Theorem("psd_add", "∀M N. psd(M) ∧ psd(N) → psd(M + N)",
                      by_steps(by_rule(ax["psd_def"]), by_rewrite(quad_add),
                               by_auto(ax["nonneg_add"], psd_unfold)),
                      symbols=S)
    assert psd_add.verify()
    psd_congr = Theorem("psd_congr", "∀M P. psd(M) → psd(P.T*M*P)",
                        by_auto(ax["psd_def"], psd_unfold.instance(x=P*x)),
                        symbols=S)
    le_trans = Theorem(
        "le_trans", "∀A B C. mat_le(A, B) ∧ mat_le(B, C) → mat_le(A, C)",
        by_auto(ax["le_def"], psd_add.instance(M=C - B, N=B - A)),
        symbols=S)
    assert le_trans.verify()
    deps = le_trans.dependencies()
    assert {t.name for t in deps if t.kind == "axiom"} \
        == {"le_def", "psd_def", "nonneg_add"}
    assert [t.name for t in deps if t.kind == "ledger"] == ["quad_add"]

    pf = Proof("lyap_mono",
               "∀A B P R. mat_le(A, B) → mat_le(P.T*A*P + R, P.T*B*P + R)",
               symbols=S)
    assert pf.assumptions == ["h1"]
    pf.have("d", "psd(B - A)", by_auto(ax["le_def"]), using=["h1"])
    pf.have("e", "psd(P.T*(B - A)*P)", by_auto(psd_congr), using=["d"])
    with pytest.raises(ValueError):
        pf.have("e", "psd(A)", by_auto())                  # used name
    with pytest.raises(ValueError):
        pf.have("g", "psd(P.T*A*P)", by_auto(ax["le_def"], max_nodes=50),
                using=["d"])                               # wrong step
    pf.have("f", "psd(P.T*B*P - P.T*A*P)",
            by_steps(by_rewrite(congr_diff, reverse=True), by_auto()),
            using=["e"])
    th = pf.show(by_auto(ax["le_def"]), using=["f"])
    assert th.verified and pf.theorem is th
    assert th.statement == and_implication(
        "∀A B P R. mat_le(A, B) → mat_le(P.T*A*P + R, P.T*B*P + R)")
    s = str(pf)
    assert "assume h1: mat_le(A, B)" in s and s.endswith("qed")
    assert "ledger facts: congr_diff" in th.explain()

    # A non-theorem is rejected.
    with pytest.raises(ValueError):
        Theorem("le_sym", "∀A B. mat_le(A, B) → mat_le(B, A)",
                by_auto(ax["le_def"], psd_add, psd_congr, max_nodes=200),
                symbols=S).verify()


def and_implication (s):
    return Theorem("tmp", s, symbols=S).statement


def test_by_cas ():
    x1 = Symbol("x")
    Ps = Symbol("P")
    th = Theorem("p", PredApply(Ps, 2 * x1 + 1), axiom=True)
    t = Theorem("q", PredApply(Ps, (x1 + 1)**2 - x1**2),
                by_steps(by_cas("expand"), by_auto(th)))
    assert t.verify()
    assert t.explain().splitlines()[1] == "  proof: cas(expand); auto(p)"


def test_induction ():
    from sympy_matrix_tools.fol import by_induct, by_rewrite_asm
    k = Symbol("k", integer=True, nonnegative=True)
    s = Function("s")
    T = {"k": k, "s": s}
    nat_induct = Theorem(
        "nat_induct", "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
        axiom=True, symbols=T)
    s_0 = Theorem("s_0", "s(0) = 0", axiom=True, symbols=T)
    s_step = Theorem("s_step", "∀k. s(k + 1) = s(k) + 2*k + 1",
                     axiom=True, symbols=T)
    # The instance does not bind the predicate s or Eq.
    i = nat_induct.instance(Phi=Lambda(k, Eq(s(k), k**2)))
    assert [str(v) for v in i.variables()] == ["k"]
    tac = by_steps(by_induct(nat_induct, "k"), by_rewrite(s_0),
                   by_rewrite(s_step), by_rewrite_asm(), by_cas("expand"))
    sq = Theorem("sq", "∀k. s(k) = k**2", tac, symbols=T)
    assert sq.verify()
    assert {t.name for t in sq.dependencies()} \
        == {"nat_induct", "s_0", "s_step"}
    with pytest.raises(ValueError):
        Theorem("cube", "∀k. s(k) = k**3", tac, symbols=T).verify()
    with pytest.raises(ValueError):
        by_induct(s_step, "k")          # no predicate variable


def test_rewrite_occurrence ():
    x1 = Symbol("x")
    f = Function("f")
    Ps = Symbol("P")
    double = ForAll(Lambda(x1, Eq(f(x1), 2 * x1)))
    z = make_proofstate(PredApply(Ps, f(x1), f(x1) + 1))
    r = rewrite_goal(z, double, occurrence=1)
    assert get_syms_prems_concl(r)[1][0] == PredApply(Ps, f(x1), 2*x1 + 1)
    r = rewrite_goal(z, double)
    assert get_syms_prems_concl(r)[1][0] == PredApply(Ps, 2*x1, 2*x1 + 1)
    assert rewrite_goal(z, double, occurrence=2) is None


def test_names_with_digits ():
    # A bound s2 is printed as s2 and instance(s2=...) works, though
    # the normal form for comparison names it s.
    s2 = Symbol("s2", positive=True)
    d = Derivation("names")
    d.calc("sc", s2*(M + N), (s2*M + s2*N, cas(mat_expand)))
    t = d.theorem("sc")
    assert formula_str(t.statement).startswith("∀M N s. ")
    assert str(t) == "ledger sc: ∀M N s2. s2*(M + N) = s2*M + s2*N"
    assert t.variables() == (M, N, s2)
    u = Symbol("u", positive=True)
    i = t.instance(s2=2*u)
    assert "(2*u)*(M + N)" in str(i)
    assert i.verify()
    th = Theorem("t", "∀x1 y. P(x1, y)", axiom=True)
    assert str(th) == "axiom t: ∀x1 y. P(x1, y)"
    assert str(th.instance(x1=Symbol("y"))) == "instance t[x1 := y]: ∀y y1. P(y, y1)"


def test_scalars_and_matrices ():
    # A scalar variable in a matrix product (lifted to Apply) is a
    # commutative scalar, and -?M unifies with (-s2)*A*A.T.
    ax = axioms()
    s2 = Symbol("s2", positive=True)
    T = dict(S, s2=s2)
    d = Derivation("scalars")
    d.calc("sc", s2*(M + N), (s2*M + s2*N, cas(mat_expand)))
    sc = d.theorem("sc")
    t = Theorem("t", "s2*(A + B) = s2*A + s2*B", by_auto(sc),
                symbols=T)
    assert t.verify()
    le = Theorem("le", "mat_le(s2*A*A.T, s2*C*C.T)", axiom=True, symbols=T)
    cor = Theorem("cor", "∀x. nonneg(x.T*(s2*C*C.T - s2*A*A.T)*x)",
                  by_auto(le, ax["le_def"], ax["psd_def"]), symbols=T)
    assert cor.verify()


def _nat ():
    k = Symbol("k", integer=True, nonnegative=True)
    T = {"k": k, "F": Function("F"), "f": Function("f"), "g": Function("g")}
    nat_induct = Theorem(
        "nat_induct", "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
        axiom=True, symbols=T)
    ax = {n: Theorem(n, s, axiom=True, symbols=T) for n, s in [
        ("F_0", "F(0) = 0"), ("F_1", "F(1) = 1"),
        ("F_step", "∀k. F(k + 2) = F(k + 1) + F(k)"),
        ("f_0", "f(0) = 0"), ("g_0", "g(0) = 1"),
        ("f_step", "∀k. f(k + 1) = g(k)"),
        ("g_step", "∀k. g(k + 1) = f(k) + g(k)")]}
    return k, T, nat_induct, ax


def test_explicit_matrices ():
    from sympy import Matrix, eye, Determinant
    from sympy_matrix_tools import MatrixFunction
    from sympy_matrix_tools.fol import by_induct, by_rewrite_asm
    k, T, nat_induct, ax = _nat()
    F = T["F"]
    # P(k) = U**k.
    P = MatrixFunction("P", 2, 2)
    U = Matrix([[1, 1], [0, 1]])
    P_0 = Theorem("P_0", Eq(P(0), eye(2)), axiom=True)
    P_step = Theorem("P_step", ForAll(Lambda(k, Eq(P(k + 1), P(k) * U))),
                     axiom=True)
    assert str(P_step) == "axiom P_step: ∀k. P(k + 1) = P(k)*Matrix([[1, 1], [0, 1]])"
    th = Theorem("P_k", ForAll(Lambda(k, Eq(P(k), Matrix([[1, k], [0, 1]])))),
                 by_steps(by_induct(nat_induct, "k"), by_rewrite(P_0),
                          by_rewrite(P_step), by_rewrite_asm()))
    assert th.verify()
    # Fibonacci numbers by the powers of Q, and Cassini's identity by
    # the determinant.
    Qp = MatrixFunction("Qp", 2, 2)
    Q = Matrix([[1, 1], [1, 0]])
    Qp_0 = Theorem("Qp_0", Eq(Qp(0), eye(2)), axiom=True)
    Qp_step = Theorem("Qp_step", ForAll(Lambda(k, Eq(Qp(k + 1), Qp(k) * Q))),
                      axiom=True)
    F_step = ax["F_step"]
    Qp_fib = Theorem(
        "Qp_fib",
        ForAll(Lambda(k, Eq(Qp(k + 1), Matrix([[F(k + 2), F(k + 1)],
                                               [F(k + 1), F(k)]])))),
        by_steps(by_induct(nat_induct, "k"),
                 by_rewrite(Qp_step), by_rewrite(Qp_0), by_rewrite(F_step),
                 by_rewrite(ax["F_0"]), by_rewrite(ax["F_1"]),
                 by_rewrite(Qp_step), by_rewrite_asm(),
                 by_rewrite(F_step), by_rewrite(F_step), by_rewrite(F_step)))
    assert Qp_fib.verify()
    A, B = MatrixSymbol("A", 2, 2), MatrixSymbol("B", 2, 2)
    det_mul = Theorem("det_mul", ForAll(Lambda((A, B), Eq(
        Determinant(A * B), Determinant(A) * Determinant(B)))), axiom=True)
    det_Qp = Theorem(
        "det_Qp", ForAll(Lambda(k, Eq(Determinant(Qp(k)), (-1)**k))),
        by_steps(by_induct(nat_induct, "k"), by_rewrite(Qp_0), by_cas("doit"),
                 by_rewrite(Qp_step), by_rewrite(det_mul), by_rewrite_asm(),
                 by_cas("doit"), by_cas("expand")))
    cassini = Theorem(
        "cassini", "∀k. F(k + 2)*F(k) - F(k + 1)**2 = (-1)**(k + 1)",
        by_steps(by_rewrite(det_Qp, reverse=True), by_rewrite(Qp_fib),
                 by_cas("doit")), symbols=T)
    assert cassini.verify()
    assert {t.name for t in cassini.dependencies() if t.axiom} == {
        "nat_induct", "Qp_0", "Qp_step", "det_mul", "F_0", "F_1", "F_step"}
    # A literal matrix as the value of a matrix variable.
    X = MatrixSymbol("X", 2, 2)
    assert Theorem("t", Eq(X, U), axiom=True).statement == Eq(X, U)


def test_rewrite_with_offsets ():
    from sympy import Integer, Wild
    from sympy_matrix_tools.hounif import ho_unify
    from sympy_matrix_tools.matrix_symbol import make_wild
    k, T, nat_induct, ax = _nat()
    F_step = ax["F_step"]
    z = make_proofstate(parse_formula("∀k. F(k + 3) = F(k + 2) + F(k + 1)",
                                      symbols=T))
    r = rewrite_goal(z, F_step.statement)  # F(k + 3) by ?k := k + 1
    assert not get_syms_prems_concl(r)[1]
    z = make_proofstate(parse_formula("F(2) = 1", symbols=T))
    r = rewrite_goal(z, F_step.statement)  # ?k := 0
    assert formula_str(get_syms_prems_concl(r)[1][0]) == "F(0) + F(1) = 1"
    # ?k := -1 breaks nonnegative=True of k.
    z = make_proofstate(parse_formula("F(1) = 1", symbols=T))
    assert rewrite_goal(z, F_step.statement) is None
    a, b = make_wild(k, "a"), Wild("b")
    j = Symbol("j")
    assert list(ho_unify(a + 2, k + 3)) == [{a: k + 1}]
    assert list(ho_unify(a + 1, k)) == []          # no offset in k
    assert list(ho_unify(a, Integer(-1))) == []    # not nonnegative
    assert list(ho_unify(a, j)) == []              # not known nonnegative
    assert list(ho_unify(b + 1, j + 5)) == [{b: j + 4}]


def test_induction_on_a_conjunction ():
    from sympy_matrix_tools.fol import by_induct, by_rewrite_asm
    k, T, nat_induct, ax = _nat()
    st = "∀k. f(k) = F(k) ∧ g(k) = F(k + 1)"
    ind = by_induct(nat_induct, "k", joint=[0, 1])
    assert ind.desc == "induct(nat_induct, k, joint=[0, 1])"
    # The older way, and the subgoals chosen by patterns.
    with pytest.warns(DeprecationWarning):
        old = by_induct(nat_induct, "k", index=[0, 1])
    assert old.desc == ind.desc
    z0 = make_proofstate(parse_formula(st, symbols=T))
    assert old(z0) == ind(z0) == by_induct(
        nat_induct, "k", joint=["g(_) = _", "f(_) = _"])(z0)
    assert by_induct(nat_induct, "k", index=["g(_) = _", -1])(z0) is not None
    with pytest.raises(ValueError):
        by_induct(nat_induct, "k", index=1, joint=[0, 1])
    z = ind(make_proofstate(parse_formula(st, symbols=T)))
    assert [formula_str(p) for p in get_syms_prems_concl(z)[1]] == [
        "f(0) = F(0)", "g(0) = F(1)",
        "∀k. (f(k) = F(k) ∧ g(k) = F(k + 1)) → f(k + 1) = F(k + 1)",
        "∀k1. (f(k1) = F(k1) ∧ g(k1) = F(k1 + 1)) → g(k1 + 1) = F(k1 + 2)"]
    th = Theorem("fg", st, by_steps(
        ind, by_rewrite(ax["f_0"]), by_rewrite(ax["F_0"]),
        by_rewrite(ax["g_0"]), by_rewrite(ax["F_1"]),
        by_rewrite(ax["f_step"]), by_rewrite_asm(1),
        by_rewrite(ax["g_step"]), by_rewrite(ax["F_step"]),
        by_rewrite_asm(0), by_rewrite_asm(1)), symbols=T)
    assert th.verify()
    # One subgoal alone does not go through.
    with pytest.raises(ValueError):
        Theorem("f_only", st, by_steps(
            by_induct(nat_induct, "k"), by_rewrite(ax["f_0"]),
            by_rewrite(ax["F_0"]), by_rewrite(ax["f_step"]),
            by_rewrite_asm(0)), symbols=T).verify()


def test_false_subgoal ():
    from sympy_matrix_tools.fol import by_induct, by_rewrite_asm
    k = Symbol("k", integer=True, nonnegative=True)
    s = Function("s")
    T = {"k": k, "s": s}
    s_0 = Theorem("s_0", "s(0) = 0", axiom=True, symbols=T)
    z = make_proofstate(parse_formula("s(0) = 1", symbols=T))
    assert by_rewrite(s_0)(z) is None           # not True
    with pytest.raises(ValueError, match=r"rewrite\(s_0\) made the subgoal"
                       r" 0 \(s\(0\) = 1\) False"):
        Theorem("bad", "s(0) = 1", by_rewrite(s_0), symbols=T).verify()
    # The low-level step collapses the proofstate, which cannot be
    # melted into a theorem.
    from sympy_matrix_tools import melt_theorem
    from sympy import true
    assert rewrite_goal(z, s_0.statement) == true
    with pytest.raises(ValueError, match="collapsed"):
        melt_theorem(true)


def test_where_a_proof_stops (capsys):
    # verify() names the step where a proof fails, or the subgoals
    # that remain, with the proofstate; verbose=True prints each step.
    from sympy_matrix_tools.fol import by_induct, by_rewrite_asm, \
        by_cas, ProofError
    k, T, nat_induct, ax = _nat()
    t = Function("t")
    T = dict(T, t=t)
    t_0 = Theorem("t_0", "t(0) = 0", axiom=True, symbols=T)
    t_step = Theorem("t_step", "∀k. t(k + 1) = t(k) + k + 1", axiom=True,
                     symbols=T)
    steps = [by_induct(nat_induct, "k"), by_rewrite(t_0), by_rewrite(t_step),
             by_rewrite_asm()]
    th = Theorem("ex1", "∀k. t(k) = k**2", by_steps(*steps), symbols=T)
    with pytest.raises(ProofError) as e:
        th.verify()
    assert "ex1: the proof is not finished; 1 subgoal remains after " \
        "step 4, rewrite_asm(0)" in str(e.value)
    assert "k**2 + k + 1 = (k + 1)**2" in str(e.value)
    assert e.value.step == "4" and not th.verified
    th = Theorem("ex1b", "∀k. t(k) = k**2", by_steps(
        steps[0], by_steps(by_rewrite(t_0), by_rewrite(t_0))), symbols=T)
    with pytest.raises(ValueError) as e:
        th.verify()
    assert e.value.step == "2.2" and e.value.tactic == "rewrite(t_0)"
    assert "failed at step 2.2, rewrite(t_0)." in str(e.value)
    assert "prem 0: ∀k. t(k) = k**2 ⊢ t(k + 1) = (k + 1)**2" in str(e.value)
    th = Theorem("ex1c", "∀k. t(k) = k*(k + 1)/2",
                 by_steps(*steps, by_cas("expand")), symbols=T)
    capsys.readouterr()
    assert th.verify(verbose=True)
    out = capsys.readouterr().out
    assert "step 3, rewrite(t_step)\n  prem 0:" in out
    assert out.endswith("step 5, cas(expand)\n  no subgoals remain\n")
    th.verify(verbose=True)                 # again, though verified
    assert "step 1" in capsys.readouterr().out


def test_axioms_computed_by_sympy ():
    # An axiom that SymPy computes to False is an error, one that it
    # computes to True a warning.
    from sympy import MatrixSymbol, srepr
    from sympy_matrix_tools import MatrixFunction
    P = MatrixFunction("P", 2, 2)
    A, B = MatrixSymbol("A", 2, 2), MatrixSymbol("B", 2, 2)
    T = {"P": P, "A": A, "B": B}
    # (Since 0.53.0 the parser refuses a matrix = scalar, and reads
    # M = 0 as M = ZeroMatrix.)
    with pytest.raises(ValueError, match="bad2: .*SymPy makes False"):
        Theorem("bad2", "P(0) = 5", axiom=True, symbols=T)
    z = Theorem("z", "P(0) = 0", axiom=True, symbols=T)
    assert "ZeroMatrix" in srepr(z.statement)
    with pytest.raises(ValueError, match="bad"):
        Theorem("bad", "P(0) = Matrix([[1, 2, 3]])", axiom=True, symbols=T)
    from sympy import Eq, ZeroMatrix
    with pytest.raises(ValueError, match="False as SymPy computes it"):
        Theorem("bad3", Eq(A, 5), axiom=True)
    with pytest.warns(UserWarning, match="Determinant"):
        Theorem("det_mul", "∀A B. det(A * B) = det(A) * det(B)", axiom=True,
                symbols=T)
    th = Theorem("det_mul", "∀A B. Determinant(A * B) = "
                 "Determinant(A) * Determinant(B)", axiom=True, symbols=T)
    assert th.statement != True
    P_k = Theorem("P_0", "P(0) = eye(2)", axiom=True, symbols=T)
    assert "Matrix" in str(P_k.statement)


def test_proof_with_nested_forall_facts ():
    # A fact ∀x y. ... (a nested ∀) chains in show (it failed at
    # "chain" in 0.27.0).
    from sympy import symbols
    a, b, c, x, y = symbols("a b c x y", real=True)
    S = dict(a=a, b=b, c=c, x=x, y=y)
    P_ax = Theorem("P_ax", "∀a b c x y. ok(a, b, c) → "
                   "[a*x**2 + c*y**2 >= 0]", axiom=True, symbols=S)
    G_ax = Theorem("G_ax", "∀a c. (∀x y. [a*x**2 + c*y**2 >= 0]) → "
                   "good(a, c)", axiom=True, symbols=S)
    pf = Proof("p1a", "∀a b c. ok(a, b, c) → good(a, c)", symbols=S)
    pf.have("all", "∀x y. [a*x**2 + c*y**2 >= 0]", by_auto(P_ax),
            using=["h1"])
    assert pf.show(by_auto(G_ax), using=["all"]).verify()


def test_proof_conjunction_by_its_facts ():
    # The show of a conclusion C1 ∧ C2 using exactly the facts C1 and
    # C2 (its lemma is True) closes both subgoals of the statement.
    A1 = Theorem("A1", "∀a b. ok(a, b) → p(a)", axiom=True)
    A2 = Theorem("A2", "∀a b. ok(a, b) → q(a)", axiom=True)
    A3 = Theorem("A3", "∀a b. p(a) ∧ ok(a, b) → r(b)", axiom=True)
    pf = Proof("pc", "∀a b. ok(a, b) → q(a) ∧ r(b)")
    pf.have("hq", "q(a)", by_auto(A2), using=["h1"])
    pf.have("hp", "p(a)", by_auto(A1), using=["h1"])
    pf.have("hr", "r(b)", by_auto(A3), using=["hp", "h1"])
    assert pf.show(by_auto(), using=["hq", "hr"]).verify()


def test_proof_show_failure_message (monkeypatch):
    import sympy_matrix_tools.fol as fol
    from sympy_matrix_tools.fol import ProofError
    A1 = Theorem("A1", "∀a. ok(a) → p(a)", axiom=True)
    pf = Proof("pm", "∀a. ok(a) → p(a)")
    pf.have("hp", "p(a)", by_auto(A1), using=["h1"])
    # Make the chaining fail (and auto after it).
    chained = []
    auto = fol.auto
    def chain (*args):
        chained.append(1)
    monkeypatch.setattr(fol, "_chain", chain)
    monkeypatch.setattr(fol, "auto",
                        lambda *a, **kw: None if chained else auto(*a, **kw))
    with pytest.raises(ProofError,
                       match="In pm, the lemmas did not chain at the "
                       "fixed variables a"):
        pf.show(by_auto(), using=["hp"])


def test_proof_assume_in_written_order ():
    n = Symbol("n", integer=True, positive=True)
    T = {"n": n, "M": MatrixSymbol("M", n, n)}
    st = "∀M. sym(M) ∧ psd(M) ∧ psd(-M) → M = ZeroMatrix(n, n)"
    pf = Proof("p", st, symbols=T, assume=["s", "p", "q"])
    assert str(pf.facts["s"]) == "PredApply(sym, M)"
    assert str(pf.facts["q"]) == "PredApply(psd, -M)"
    # So do the default names (since 0.29.0).
    pf = Proof("p", st, symbols=T)
    assert str(pf.facts["h1"]) == "PredApply(sym, M)"
    assert str(pf.facts["h3"]) == "PredApply(psd, -M)"
    pf = Proof("p", "∀e N n. [e > 0] ∧ [N > 1/e] ∧ [n > N] → [e > 1/n]")
    assert [str(pf.facts[h]) for h in ["h1", "h2", "h3"]] == \
        ["e > 0", "N > 1/e", "n > N"]


def test_rewrite_inside_a_scaled_product ():
    # x.T*M*y in 2*x.T*M*y (MatMul(2, x.T, M, y)), and (x.T - y.T)*M*(x
    # - y) in -(x.T - y.T)*M*(x - y) (SymPy: (-x.T + y.T)*M*(x - y)).
    n = Symbol("n", integer=True, positive=True)
    T = {"n": n, "M": MatrixSymbol("M", n, n),
         "x": MatrixSymbol("x", n, 1), "y": MatrixSymbol("y", n, 1)}
    sw = Theorem("sw", "∀M x y. x.T*M*y = y.T*M*x", axiom=True, symbols=T)
    for goal in ["2*x.T*M*y = 2*y.T*M*x",
                 "3*x.T*M*y + x.T*M*y = 4*y.T*M*x"]:
        assert Theorem("t", "∀M x y. x.T*M*y = y.T*M*x → " + goal,
                       by_steps(by_rewrite_asm(), by_auto()),
                       symbols=T).verify()
        assert Theorem("t", "∀M x y. " + goal,
                       by_steps(by_rewrite(sw), by_auto()),
                       symbols=T).verify()
    pol = Theorem("pol", "∀M x y. (x.T - y.T)*M*(x - y) = "
                  "x.T*M*x - x.T*M*y - y.T*M*x + y.T*M*y", axiom=True,
                  symbols=T)
    assert Theorem("t", "∀M x y. -(x.T - y.T)*M*(x - y) = "
                   "-(x.T*M*x - x.T*M*y - y.T*M*x + y.T*M*y)",
                   by_steps(by_rewrite(pol), by_auto()), symbols=T).verify()
    # Only the product inside: M*y in 2*x.T*M*y.
    My = Theorem("My", "∀M y. M*y = y", axiom=True, symbols=T)
    assert Theorem("t", "∀M x y. 2*x.T*M*y = 2*x.T*y",
                   by_steps(by_rewrite(My), by_auto()), symbols=T).verify()


def test_scalar_rule_with_matrix_variables ():
    # Unifying ∀A B x. ... with ∀s t r. [s <= t] ∧ ... put a matrix
    # into an inequality (TypeError: Invalid comparison of non-real
    # _B) in 0.32.0; such binders do not unify.
    from sympy import symbols, Trace
    n = Symbol("n", integer=True, positive=True)
    s, t, r = symbols("s t r", real=True)
    S = {"n": n, "s": s, "t": t, "r": r,
         "A": MatrixSymbol("A", n, n), "B": MatrixSymbol("B", n, n),
         "M": MatrixSymbol("M", n, n), "x": MatrixSymbol("x", n, 1),
         "y": MatrixSymbol("y", n, 1)}
    le_tr = Theorem("le_tr", "∀s t r. [s <= t] ∧ [t <= r] → [s <= r]",
                    axiom=True, symbols=S)
    inside_def = Theorem("inside_def", "∀M y. inside(M, y) ↔ "
                         "[Trace(y.T*M*y) <= 1]", axiom=True, symbols=S)
    th = Theorem("p", "∀A B x. [Trace(x.T*A*x) <= Trace(x.T*B*x)] ∧ "
                 "[Trace(x.T*B*x) <= 1] → inside(A, x)",
                 by_steps(by_rule(inside_def), by_auto(le_tr)), symbols=S)
    assert th.verify()


def test_quadratic_form_inequality ():
    # SymPy compares no matrix, not even a 1×1 one: its only entry is
    # written with Trace (0.31.0; 0.28.0 to 0.30.0 read it silently).
    from sympy import Trace
    from sympy_matrix_tools.logic_parser import parse_formula
    from sympy_matrix_tools import formula_str
    n = Symbol("n", integer=True, positive=True)
    T = {"n": n, "M": MatrixSymbol("M", n, n), "N": MatrixSymbol("N", n, n),
         "x": MatrixSymbol("x", n, 1), "y": MatrixSymbol("y", n, 1)}
    with pytest.raises(TypeError,
                       match=r"\[Trace\(x\.T\*M\*x\) >= 0\]"):
        parse_formula("∀M x. psd(M) → [x.T*M*x >= 0]", symbols=T)
    with pytest.raises(TypeError, match=r"\[1 >= Trace\(y\.T\*y\)\]"):
        parse_formula("[1 >= y.T*y]", symbols=T)
    f = parse_formula("∀M x. psd(M) → [Trace(x.T*M*x) >= 0]", symbols=T)
    assert f.has(Trace)
    assert formula_str(f) == "∀M x. psd(M) → Trace(x.T*M*x) >= 0"
    assert parse_formula(formula_str(f).replace("→ T", "→ [T") + "]",
                         symbols=T) == f
    psd_def = Theorem("psd_def", "∀M. psd(M) ↔ (∀x. [Trace(x.T*M*x) >= 0])",
                      axiom=True, symbols=T)
    th = Theorem("u", "∀M N y. psd(M) ∧ M = N → [Trace(y.T*N*y) >= 0]",
                 by_steps(by_rewrite_asm(reverse=True), by_auto(psd_def)),
                 symbols=T)
    assert th.verify()
    with pytest.raises(TypeError):
        parse_formula("[M >= 0]", symbols=T)      # not 1×1


def test_cas_on_a_premise ():
    from sympy import symbols
    a, b, c = symbols("a b c", real=True)
    S = dict(a=a, b=b, c=c)
    th = Theorem("t", "∀a b c. [a*(c + 1)**2/4 - b**2 >= 0] → "
                 "[a*c**2/4 + a*c/2 + a/4 - b**2 >= 0]",
                 by_steps(by_cas("expand", asm=0), by_auto()), symbols=S)
    assert th.verify()
    th = Theorem("t", "∀a b c. P(a) ∧ [a*(c + 1)**2/4 - b**2 >= 0] → "
                 "[a*c**2/4 + a*c/2 + a/4 - b**2 >= 0]",
                 by_steps(by_cas("expand", asm="[_ >= 0]"), by_auto()),
                 symbols=S)
    assert th.verify()
    pf = Proof("pc", "∀a b c. [a*(c + 1)**2/4 - b**2 >= 0] → "
               "[a*c**2/4 + a*c/2 + a/4 - b**2 >= 0]", symbols=S)
    pf.have("v", "[a*(c + 1)**2/4 - b**2 >= 0]", by_auto(), using=["h1"])
    assert pf.show(by_steps(by_cas("expand", asm="v"), by_auto()),
                   using=["v"]).verify()
    with pytest.raises(ValueError):     # nothing to expand there
        Theorem("t", "∀a b. P(a) ∧ [a - b >= 0] → [a - b >= 0] ∨ Q(b)",
                by_cas("expand", asm=0), symbols=S).verify()


def test_false_and_negations ():
    # False in a formula is ⊥; SymPy's Not (from Implies(X, false)) is
    # X → ⊥; a premise ¬[a <= 0] is [a > 0].
    from sympy import symbols, Not
    from sympy_matrix_tools.fol import ccontr, Bot
    a, u = symbols("a u", real=True)
    S = {"a": a, "u": u}
    L = Theorem("L", "∀a. ¬(P(a) ∧ Q(a))", axiom=True, symbols=S)
    assert Theorem("t", "∀a. P(a) ∧ Q(a) → False", by_auto(L),
                   symbols=S).verify()
    assert parse_formula("P(a) → False", symbols=S) == \
        parse_formula("¬P(a)", symbols=S)
    X = Theorem("X", "∀a u. P(a) → [u*a <= 1]", axiom=True, symbols=S)
    Xi = X.instance(a=a, u=2/a)             # [2 <= 1] is False
    assert not Xi.statement.has(Not)
    assert Theorem("t", "∀a. ¬P(a)", by_auto(Xi), symbols=S).verify()
    # Proof by contradiction about inequalities.
    W = Theorem("W", "∀a. [a > 0] ∧ R(a) → [a <= 0]", axiom=True, symbols=S)
    assert Theorem("t", "∀a. R(a) → [a <= 0]", by_auto(ccontr, W),
                   symbols=S).verify()
    V = Theorem("V", "∀a. [a < 1] ∧ R(a) → [a >= 1]", axiom=True, symbols=S)
    assert Theorem("t", "∀a. R(a) → [a >= 1]", by_auto(ccontr, V),
                   symbols=S).verify()
    # The theorem ¬[a > 0] itself keeps its form (it is a <= 0 as a
    # premise).
    th = Theorem("t", "∀a. ¬[a > 0]", axiom=True, symbols=S)
    assert th.statement.has(Bot)


def test_forward_rule ():
    n = Symbol("n", integer=True, positive=True)
    from sympy import symbols
    u = symbols("u", real=True)
    S = {"n": n, "u": u, "A": MatrixSymbol("A", n, n),
         "M": MatrixSymbol("M", n, n), "x": MatrixSymbol("x", n, 1),
         "y": MatrixSymbol("y", n, 1)}
    inside_def = Theorem("inside_def", "∀M y. inside(M, y) ↔ "
                         "[Trace(y.T*M*y) <= 1]", axiom=True, symbols=S)
    for st in ["∀A x u. inside(A, sqrt(u)*x) → "
               "[Trace((sqrt(u)*x).T*A*(sqrt(u)*x)) <= 1]",
               "∀A x. inside(A, 2*x) → [Trace((2*x).T*A*(2*x)) <= 1]"]:
        with pytest.raises(ValueError):
            Theorem("t", st, by_auto(inside_def), symbols=S).verify()
        th = Theorem("t", st, by_auto(inside_def, forward=True), symbols=S)
        assert th.verify()
        assert "forward=True" in th.explain()


def test_trace_of_a_constant ():
    # Trace(x.T*M*x) >= 0 at x = 0 is 0 >= 0 (Trace(0) is evaluated), and
    # by_cas("doit") takes scalars and sums out of Trace.
    from sympy import symbols, ZeroMatrix
    n = Symbol("n", integer=True, positive=True)
    u = symbols("u", real=True)
    S = {"n": n, "u": u, "M": MatrixSymbol("M", n, n),
         "x": MatrixSymbol("x", n, 1)}
    th = Theorem("t", "∀M x. x = ZeroMatrix(n, 1) → [Trace(x.T*M*x) >= 0]",
                 by_steps(by_rewrite_asm(), by_auto()), symbols=S)
    assert th.verify()
    th = Theorem("t", "∀M x u. [Trace((sqrt(u)*x).T*M*(sqrt(u)*x)) <= 1] → "
                 "[Trace(u*x.T*M*x) <= 1]", by_auto(), symbols=S)
    assert th.verify()
    th = Theorem("t", "∀M x u. [Trace(u*x.T*M*x) <= 1] → R(u)", axiom=True,
                 symbols=S)
    z = make_proofstate(th.statement)
    from sympy_matrix_tools.fol import by_cas
    z2 = by_cas("doit", asm=0)(z)
    assert "u*Trace(x" in str(z2)


def test_rewrite_asm_by_a_theorem_is_an_error ():
    th = Theorem("e", "∀a. f(a) = a", axiom=True)
    with pytest.raises(TypeError, match=r"by_rewrite\(e, asm=...\)"):
        by_rewrite_asm(th, asm="qa")


def test_steps_after_the_proof_are_not_needed (capsys):
    # After x = 0, Trace(0) >= 0 is True (0.30.0); the by_cas("doit")
    # written for 0.29.0 is not applied.
    n = Symbol("n", integer=True, positive=True)
    S = {"n": n, "M": MatrixSymbol("M", n, n), "x": MatrixSymbol("x", n, 1)}
    th = Theorem("t", "∀M x. x = ZeroMatrix(n, 1) → [Trace(x.T*M*x) >= 0]",
                 by_steps(by_rewrite_asm(), by_cas("doit")), symbols=S)
    assert th.verify(verbose=True)
    assert "step 2, cas(doit): not needed" in capsys.readouterr().out


def test_bound_variable_in_a_shape ():
    # ∀k M. ... with M of shape (k + 1)×(k + 1): renaming and
    # instantiating k changes the shape of M with it.
    k = Symbol("k", integer=True, nonnegative=True)
    n = Symbol("n", integer=True, positive=True)
    T = {"k": k, "n": n, "M": MatrixSymbol("M", k + 1, k + 1),
         "x": MatrixSymbol("x", k + 1, 1), "y": MatrixSymbol("y", k + 1, 1)}
    ext_k = Theorem("ext_k", "∀k. (∀M. (∀x y. x.T*M*y = ZeroMatrix(1, 1))"
                    " → M = ZeroMatrix(k + 1, k + 1))", axiom=True,
                    symbols=T)
    def shapes (th):
        return {m.shape for m in th.statement.atoms(MatrixSymbol)}
    assert "¬" not in str(ext_k)
    assert shapes(ext_k.instance(k=0)) == {(1, 1)}
    assert {(n, n), (n, 1), (1, n)} >= shapes(ext_k.instance(k=n - 1))
    # A matrix whose shape has a bound variable must be bound with it.
    with pytest.raises(ValueError, match="not bound with it"):
        Theorem("t", "∀k. Q(M)", axiom=True, symbols=T)
    # A free size is fine.
    S = {"n": n, "M": MatrixSymbol("M", n, n)}
    assert Theorem("t", "∀M. M = M", by_auto(), symbols=S).verify()


def test_shapes_in_unification ():
    # A rule about (k + 1)×(k + 1) matrices (k >= 0) is used only with
    # the shape it says: P(n - 1, A) for an n×n A, not P(n, A), and a
    # rule about (k + 2)×(k + 2) ones does not give a 1×1 one.
    k = Symbol("k", integer=True, nonnegative=True)
    n = Symbol("n", integer=True, positive=True)
    T = {"k": k, "n": n, "M": MatrixSymbol("M", k + 1, k + 1),
         "N": MatrixSymbol("N", k + 2, k + 2),
         "A": MatrixSymbol("A", n, n), "B": MatrixSymbol("B", 1, 1),
         "C": MatrixSymbol("C", 3, 3)}
    R = Theorem("R", "∀k M. P(k, M)", axiom=True, symbols=T)
    assert Theorem("g", "∀A. P(n - 1, A)", by_auto(R), symbols=T).verify()
    for f in ("∀A. P(5, A)", "∀A. P(n, A)"):
        with pytest.raises(ProofError):
            Theorem("b", f, by_auto(R), symbols=T).verify()
    R2 = Theorem("R2", "∀k M. Q(M) → P(k, M)", axiom=True, symbols=T)
    assert Theorem("g2", "∀A. Q(A) → P(n - 1, A)", by_auto(R2),
                   symbols=T).verify()
    with pytest.raises(ProofError):
        Theorem("b2", "∀A. Q(A) → P(n, A)", by_auto(R2),
                symbols=T).verify()
    big = Theorem("big", "∀k N. Q(N)", axiom=True, symbols=T)
    assert Theorem("g3", "∀C. Q(C)", by_auto(big), symbols=T).verify()
    with pytest.raises(ProofError):
        Theorem("b3", "∀B. Q(B)", by_auto(big), symbols=T).verify()
    with pytest.raises(ProofError):
        Theorem("b4", "∀B. Q(B)", by_rule(big), symbols=T).verify()


def test_induction_on_the_size ():
    # ∀k M. Q(M) for (k + 1)×(k + 1) matrices M, from the 1×1 case and
    # the step from (k + 1)×(k + 1) to (k + 2)×(k + 2).
    k = Symbol("k", integer=True, nonnegative=True)
    T = {"k": k, "M": MatrixSymbol("M", k + 1, k + 1),
         "N": MatrixSymbol("N", k + 2, k + 2),
         "B": MatrixSymbol("B", 1, 1)}
    nat_induct = Theorem("nat_induct", "∀Phi k. Phi(0) ∧ "
                         "(∀k. Phi(k) → Phi(k + 1)) → Phi(k)", axiom=True,
                         symbols={"k": k})
    base = Theorem("base", "∀B. Q(B)", axiom=True, symbols=T)
    step = Theorem("step", "∀k. (∀M. Q(M)) → (∀N. Q(N))", axiom=True,
                   symbols=T)
    th = Theorem("allQ", "∀k M. Q(M)", by_steps(
        by_induct(nat_induct, "k"), by_auto(base, step)), symbols=T)
    assert th.verify()
    # A wrong step (to (k + 3)×(k + 3)) does not do.
    T3 = dict(T, N=MatrixSymbol("N", k + 3, k + 3))
    step3 = Theorem("step3", "∀k. (∀M. Q(M)) → (∀N. Q(N))", axiom=True,
                    symbols=T3)
    with pytest.raises(ProofError):
        Theorem("allQ3", "∀k M. Q(M)", by_steps(
            by_induct(nat_induct, "k"), by_auto(base, step3)),
                symbols=T).verify()


def test_extensionality_by_induction_on_the_size ():
    # (∀u. c.T*u = 0) → c = 0 for k×1 vectors c, by induction on k: a
    # 0×1 matrix is zero, and a (k + 1)×1 w is split into blocks
    # w[:k, :] and w[k:, :], which block_collapse computes.
    from sympy import BlockMatrix, Identity
    k = Symbol("k", integer=True, nonnegative=True)
    w = MatrixSymbol("w", k + 1, 1)
    Z1 = ZeroMatrix(1, 1)
    S = {"k": k, "w": w, "v": MatrixSymbol("v", k + 1, 1),
         "c": MatrixSymbol("c", k, 1), "u": MatrixSymbol("u", k, 1),
         "e": MatrixSymbol("e", 0, 1),
         "BlockMatrix": BlockMatrix, "Identity": Identity}
    ax = lambda name, f: Theorem(name, f, axiom=True, symbols=S)
    nat_induct = ax("nat_induct", "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → "
                    "Phi(k + 1)) → Phi(k)")
    split = ax("split", ForAll(Lambda((k, w), Eq(w, BlockMatrix(
        [[w[:k, :]], [w[k:, :]]])))))
    blk_zero = ax("blk_zero", ForAll(Lambda(k, Eq(BlockMatrix(
        [[ZeroMatrix(k, 1)], [Z1]]), ZeroMatrix(k + 1, 1)))))
    empty = ax("empty", "∀e. e = ZeroMatrix(0, 1)")
    tz = ax("tz", ForAll(Lambda((k, w), Implies(Eq(w[k:, :].T, Z1),
                                                Eq(w[k:, :], Z1)))))
    pf = Proof("vstep", "∀k w. (∀c. (∀u. c.T*u = ZeroMatrix(1, 1)) → "
               "c = ZeroMatrix(k, 1)) ∧ (∀v. w.T*v = ZeroMatrix(1, 1)) "
               "→ w = ZeroMatrix(k + 1, 1)", symbols=S)
    pf.have("a1", "∀u. w.T*BlockMatrix([[u], [ZeroMatrix(1, 1)]]) = "
            "ZeroMatrix(1, 1)", by_auto(), using=["h2"])
    collapse = by_steps(by_rewrite(split, asm=0, at="w"),
                        by_cas("block_collapse", asm=0), by_auto())
    u = S["u"]
    pf.have("a2", ForAll(Lambda(u, Eq(w[:k, :].T*u, Z1))), collapse,
            using=["a1"])
    pf.have("t1", Eq(w[:k, :], ZeroMatrix(k, 1)), by_auto(),
            using=["h1", "a2"])
    pf.have("b1", Eq(w.T*BlockMatrix([[ZeroMatrix(k, 1)], [Identity(1)]]),
                     Z1), by_auto(), using=["h2"])
    pf.have("b2", Eq(w[k:, :].T, Z1), collapse, using=["b1"])
    pf.have("t2", Eq(w[k:, :], Z1), by_auto(tz), using=["b2"])
    vstep = pf.show(by_steps(by_rewrite(split, at="w"),
                             by_rewrite_asm("t1"), by_rewrite_asm("t2"),
                             by_auto(blk_zero)), using=["t1", "t2"])
    induct = lambda: by_steps(by_induct(nat_induct, "k"),
                              by_each(by_auto(empty, vstep)))
    vext = Theorem("vext", "∀k c. (∀u. c.T*u = ZeroMatrix(1, 1)) → "
                   "c = ZeroMatrix(k, 1)", induct(), symbols=S)
    assert vext.verify()
    assert "nat_induct" in vext.explain()
    with pytest.raises(ProofError):
        Theorem("wrong", "∀k c. c = ZeroMatrix(k, 1)", induct(),
                symbols=S).verify()


def test_function_matrix_of_a_bound_size ():
    # A FunctionMatrix whose size is a bound variable: unit vectors
    # e(k, p) of size k + 1.  The variables of its Lambda stay
    # variables in the subgoals of a resolution (they became
    # metavariables, which no step could close).
    from sympy import symbols, FunctionMatrix, KroneckerDelta, \
        Piecewise, Trace
    k = Symbol("k", integer=True, nonnegative=True)
    n = Symbol("n", integer=True, positive=True)
    i, j, p, r, l = symbols("i j p r l", integer=True, nonnegative=True)
    s, t = symbols("s t", real=True)
    a, b = symbols("a b")
    e = Lambda((k, p), FunctionMatrix(k + 1, 1, Lambda(
        (r, l), KroneckerDelta(r, p))))
    S = {"k": k, "n": n, "M": MatrixSymbol("M", k + 1, k + 1),
         "A": MatrixSymbol("A", n, n), "e": e, "i": i, "j": j, "s": s,
         "t": t, "a": a, "b": b, "Trace": Trace, "Piecewise": Piecewise}
    R = Theorem("R", "∀k M. Q(M) → P(M, e(k, 0))", axiom=True, symbols=S)
    assert {m.shape for m in R.instance(k=0).statement.atoms(
        FunctionMatrix)} == {(1, 1)}
    assert Theorem("g", "∀A. Q(A) → P(A, e(n - 1, 0))", by_auto(R),
                   symbols=S).verify()
    with pytest.raises(ProofError):
        Theorem("b", "∀A. Q(A) → P(A, e(n, 0))", by_auto(R),
                symbols=S).verify()
    pw = Theorem("pw", "∀s t a b. [s <= t] → Piecewise((a, s <= t), "
                 "(b, True)) = a", axiom=True, symbols=S)
    assert Theorem("unit_entry", "∀k M i j. [i <= k] ∧ [j <= k] → "
                   "Trace(e(k, i).T*M*e(k, j)) = M[i, j]",
                   by_steps(by_cas("entry"), by_rewrite(pw, side=by_auto()),
                            by_rewrite(pw, side=by_auto()), by_auto()),
                   symbols=S).verify()
    nat_induct = Theorem("nat_induct", "∀Phi k. Phi(0) ∧ "
                         "(∀k. Phi(k) → Phi(k + 1)) → Phi(k)", axiom=True,
                         symbols={"k": k})
    base = Theorem("base", "∀M. Q(M) → P(M, e(0, 0))", axiom=True,
                   symbols=dict(S, M=MatrixSymbol("M", 1, 1)))
    def step (d):
        return Theorem("step", "∀k. (∀M. Q(M) → P(M, e(k, 0))) → "
                       "(∀N. Q(N) → P(N, e(k + %d, 0)))" % d, axiom=True,
                       symbols=dict(S, N=MatrixSymbol("N", k + 2, k + 2)))
    def induct (st):
        return Theorem("allR", "∀k M. Q(M) → P(M, e(k, 0))", by_steps(
            by_induct(nat_induct, "k"), by_each(by_auto(base, st))),
                       symbols=S)
    assert induct(step(1)).verify()
    with pytest.raises(ProofError):
        induct(step(2)).verify()


def test_entry_of_unit_vectors ():
    # by_cas("entry"): Trace(e(i).T*M*e(j)) is M[i, j], with unit
    # vectors as FunctionMatrix; ext is proved from the entries.
    from sympy import symbols, FunctionMatrix, KroneckerDelta, Piecewise, \
        Trace
    n = Symbol("n", integer=True, positive=True)
    i, j, k, l, p = symbols("i j k l p", integer=True, nonnegative=True)
    s, t = symbols("s t", real=True)
    a, b = symbols("a b")
    M = MatrixSymbol("M", n, n)
    unit = Lambda(p, FunctionMatrix(n, 1, Lambda((k, l),
                                                  KroneckerDelta(k, p))))
    S = {"n": n, "M": M, "i": i, "j": j, "s": s, "t": t, "a": a, "b": b,
         "Trace": Trace, "Piecewise": Piecewise, "e": unit,
         "x": MatrixSymbol("x", n, 1), "y": MatrixSymbol("y", n, 1)}
    ax = lambda name, f: Theorem(name, f, axiom=True, symbols=S)
    ent_ext = ax("ent_ext", "∀M. (∀i j. [i < n] ∧ [j < n] → M[i, j] = 0) "
                 "→ M = ZeroMatrix(n, n)")
    pw = ax("pw", "∀s t a b. [s <= t] → Piecewise((a, s <= t), (b, True)) "
            "= a")
    lt_le = ax("lt_le", "∀i. [i < n] → [i <= n - 1]")
    pf = Proof("unit_entry", "∀M i j. [i < n] ∧ [j < n] → "
               "Trace(e(i).T*M*e(j)) = M[i, j]", symbols=S)
    pf.have("i1", "[i <= n - 1]", by_auto(lt_le), using=["h1"])
    pf.have("j1", "[j <= n - 1]", by_auto(lt_le), using=["h2"])
    unit_entry = pf.show(by_steps(
        by_cas("entry"), by_rewrite(pw, side=by_auto()),
        by_rewrite(pw, side=by_auto()), by_auto()), using=["i1", "j1"])
    assert "cas(entry)" in str(pf)
    pf = Proof("ext", "∀M. (∀x y. x.T*M*y = ZeroMatrix(1, 1)) → "
               "M = ZeroMatrix(n, n)", symbols=S)
    ext = pf.show(by_steps(by_rule(ent_ext),
                           by_rewrite(unit_entry, reverse=True,
                                      side=by_auto()),
                           by_rewrite_asm("h1"), by_auto()), using=["h1"])
    assert ext.verify()
    # A variable with real=True does not match M[i, j]; the error says
    # so.
    a2, b2 = symbols("a b", real=True)
    S2 = dict(S, a=a2, b=b2)
    pw2 = Theorem("pw2", "∀s t a b. [s <= t] → Piecewise((a, s <= t), "
                  "(b, True)) = a", axiom=True, symbols=S2)
    with pytest.raises(ValueError, match=r"its variable a had no "
                       r"assumptions \(a: real=True\)"):
        Theorem("x", "∀M i j. [i <= n - 1] → Piecewise((M[i, j], "
                "i <= n - 1), (0, True)) = M[i, j]",
                by_steps(by_rewrite(pw2, side=by_auto()), by_auto()),
                symbols=S2).verify()


def test_matrix_equation_zero ():
    # M = 0 of a matrix M is M = ZeroMatrix (0.53.0); a matrix = a
    # scalar or a shape mismatch is an error; a theorem that SymPy
    # makes True by such an equation warns.
    import warnings
    from sympy import srepr
    from sympy_matrix_tools.fol import Theorem, by_auto
    from sympy_matrix_tools.logic_parser import FormulaSyntaxError
    X = MatrixSymbol("X", 3, 2)
    y = MatrixSymbol("y", 3, 1)
    S = {"X": X, "y": y}
    f = parse_formula("X.T*y = 0 → P(y)", symbols=S)
    assert "ZeroMatrix(Integer(2), Integer(1))" in srepr(f)
    assert "ZeroMatrix" in srepr(parse_formula("0 = X", symbols=S))
    for bad in ["X.T*y = 1", "X = y"]:
        with pytest.raises(FormulaSyntaxError):
            parse_formula(bad, symbols=S)
    with pytest.raises(FormulaSyntaxError, match="th: "):
        Theorem("th", "X = y", axiom=True, symbols=S)
    x = Symbol("x")
    with pytest.warns(UserWarning, match="statement is True"):
        Theorem("t1", "∀x. x = x + 1 → P(x)", by_auto())
    # Since 0.55.0, any theorem that SymPy computes to True warns,
    # with the reason if a term or an equation lost its variables.
    for st in ["A → A", "0 = 1 → P(a)"]:
        with pytest.warns(UserWarning, match=r"True as SymPy computes it, "):
            Theorem("t2", st, by_auto())
    with pytest.warns(UserWarning, match=r"\(x/x is 1\)"):
        Theorem("div_self", "∀x. x/x = 1", by_auto())
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Theorem("t4", "P(a) → P(a)", axiom=False, kind="instance")


def test_at_matrix_patterns ():
    # at= and index= patterns with matrices (0.53.0): _ is also read as
    # a matrix (Trace(_)), and a product matches consecutive factors
    # of a longer one (X.T*_ in b.T*X.T*(y - X*bh)).
    from sympy_matrix_tools.fol import Theorem, by_steps, by_rewrite_asm, \
        by_cas, by_auto
    from sympy_matrix_tools.logic_parser import region_matcher, \
        match_pattern
    from sympy_matrix_tools.logic_tools import _positions
    p = Symbol("p", integer=True, positive=True)
    X = MatrixSymbol("X", p + 1, p)
    y = MatrixSymbol("y", p + 1, 1)
    b, bh = MatrixSymbol("b", p, 1), MatrixSymbol("bh", p, 1)
    S = {"X": X, "y": y, "b": b, "bh": bh}
    z = parse_formula("[Trace(b.T*X.T*(y - X*bh)) >= Trace(bh.T*bh)]",
                      symbols=S)
    def places (pat):
        f = region_matcher(pat, z, S)
        return [str(u) for q, u, bd in _positions(z) if f(u)]
    assert places("Trace(_)") == ["Trace(b.T*X.T*(-X*bh + y))",
                                  "Trace(bh.T*bh)"]
    assert places("X.T*_") == ["b.T*X.T*(-X*bh + y)"]
    assert places("Trace(…(X.T*_))") == ["Trace(b.T*X.T*(-X*bh + y))"]
    # …() as a factor of a product (0.53.1).
    assert places("(…(b))*X.T*_") == ["b.T*X.T*(-X*bh + y)"]
    assert places("X.T*(…(bh))") == ["b.T*X.T*(-X*bh + y)"]
    assert places("(…(bh))*X.T*_") == []
    assert match_pattern("…(Trace(_))", z, S)
    # Rewriting by an assumption at such a place.
    from sympy_matrix_tools import proofstate_str
    z0 = make_proofstate(parse_formula(
        "X.T*(y - X*bh) = 0 → [Trace(b.T*X.T*(y - X*bh)) + "
        "Trace(bh.T*bh) >= Trace(bh.T*bh)]", symbols=S))
    for at in ["…(X.T*_)", "Trace(…(X.T*_))", "X.T*_", "X.T*(…(bh))",
               "(…(b))*X.T*_"]:
        z1 = by_steps(by_rewrite_asm(0, at=at), by_cas("doit"))(z0)
        assert "⊢ Trace(bh.T*bh) >= Trace(bh.T*bh)" in proofstate_str(z1)
    with pytest.raises(ValueError, match="matches no place"):
        Theorem("t", "X.T*(y - X*bh) = 0 → [Trace(b.T*X.T*(y - X*bh)) "
                ">= 0]", by_rewrite_asm(0, at="…(y.T*_)"),
                symbols=S).verify()


def test_linear_equations ():
    # Moving terms across = in auto (0.54.0, fix_request38).
    from sympy_matrix_tools.logic_tools import linear_multiple
    p_, m_ = Symbol("p", integer=True, positive=True), \
        Symbol("m", integer=True, positive=True)
    X = MatrixSymbol("X", p_ + m_, p_)
    y = MatrixSymbol("y", p_ + m_, 1)
    bh = MatrixSymbol("bh", p_, 1)
    T = {"X": X, "y": y, "bh": bh}
    for s in ["X.T*(y - X*bh) = 0 → X.T*y = X.T*X*bh",
              "X.T*(y - X*bh) = 0 → X.T*X*bh = X.T*y",
              "X.T*(y - X*bh) = 0 → 2*X.T*X*bh = 2*X.T*y"]:
        assert Theorem("t", s, by_auto(), symbols=T).verify()
    with pytest.raises(ProofError):
        Theorem("t", "X.T*(y - X*bh) = 0 → X.T*X*bh = 2*X.T*y",
                by_auto(), symbols=T).verify()
    # The example of the request.
    pf = Proof("perp", "X.T*(y - X*bh) = 0 → (X*bh).T*(y - X*bh) = 0",
               symbols=T)
    pf.have("ne", "X.T*y = X.T*X*bh", by_auto("h1"))
    perp = pf.show(by_steps(by_cas(mat_expand), by_rewrite_asm("ne")),
                   using=["ne"])
    assert "    linear: X.T*y = X.T*X*bh from X.T*(-X*bh + y) = 0, " \
        "as A - B = 1*(L - R) by SymPy's expansion (in ne)" \
        in perp.explain()
    assert "using h1  by auto(h1)" in str(pf)
    # Shapes and kinds must agree; a matrix multiple is not a number.
    a_ = Symbol("a")
    assert linear_multiple(Eq(A*B, A*C), Eq(B - C, ZeroMatrix(n, n))) \
        is None
    assert linear_multiple(Eq(A, B), Eq(a_, 0)) is None


def test_by_have ():
    # by_have: a fact in the middle of a proof (0.56.0).
    from sympy_matrix_tools.fol import by_have, by_focus
    p_, m_ = Symbol("p", integer=True, positive=True), \
        Symbol("m", integer=True, positive=True)
    X = MatrixSymbol("X", p_ + m_, p_)
    y = MatrixSymbol("y", p_ + m_, 1)
    bh = MatrixSymbol("bh", p_, 1)
    T = {"X": X, "y": y, "bh": bh}
    claim = "X.T*(y - X*bh) = 0 → (X*bh).T*(y - X*bh) = 0"
    th = Theorem("perp", claim, by_steps(
        by_have("X.T*y = X.T*X*bh", by_auto(), symbols=T),
        by_cas(mat_expand),
        by_rewrite_asm("X.T*y = X.T*X*bh", symbols=T)), symbols=T)
    assert th.verify()
    e = th.explain()
    assert "proof: have(X.T*y = X.T*X*bh, auto()); cas(mat_expand)" in e
    assert "linear: X.T*y = X.T*X*bh" in e
    # Bound variables by their names; without by, a new subgoal first.
    th = Theorem("q", "∀X y bh. " + claim, by_steps(
        by_have("X.T*y = X.T*X*bh", symbols=T),
        by_focus(by_auto(), 0),
        by_cas(mat_expand), by_rewrite_asm(1)), symbols=T)
    assert th.verify()
    # In a Proof, with a name of a fact.
    pf = Proof("pp", claim, symbols=T)
    th = pf.show(by_steps(by_have("X.T*y = X.T*X*bh", by_auto("h1"),
                                  symbols=T),
                          by_cas(mat_expand),
                          by_rewrite_asm("X.T*y = X.T*X*bh", symbols=T)))
    assert "by have(X.T*y = X.T*X*bh, auto(h1))" in str(pf)


def test_premise_names_matrices ():
    # Names under ∀ (renamed variables) and the symbols of the Theorem
    # in by_have (0.57.0).
    from sympy_matrix_tools.fol import by_have
    p_, m_ = Symbol("p", integer=True, positive=True), \
        Symbol("m", integer=True, positive=True)
    X = MatrixSymbol("X", p_ + m_, p_)
    y = MatrixSymbol("y", p_ + m_, 1)
    bh = MatrixSymbol("bh", p_, 1)
    T = {"X": X, "y": y, "bh": bh}
    claim = "X.T*(y - X*bh) = 0 → (X*bh).T*(y - X*bh) = 0"
    for pre in ["", "∀X y bh. "]:
        th = Theorem("perp", pre + claim, by_steps(
            by_have("X.T*y = X.T*X*bh", by_auto("h1"), name="ne",
                    using=["h1"]),
            by_cas(mat_expand), by_rewrite_asm("ne")), symbols=T)
        assert th.verify()


def test_rename_dependent_shape ():
    # by_rename renames k in the shape of M too (0.58.0).
    from sympy_matrix_tools.fol import by_rename
    k = Symbol("k", integer=True, nonnegative=True)
    T = {"M": MatrixSymbol("M", k + 1, k + 1), "k": k}
    ax = Theorem("ax", "∀k M. P(k, M) → Q(k, M)", axiom=True, symbols=T)
    th = Theorem("m", "∀k M. P(k, M) → Q(k, M)", by_steps(
        by_rename({"k": "n", "M": "A"}), by_auto(ax)), symbols=T)
    assert th.verify()
    z = by_rename({"k": "n", "M": "A"})(make_proofstate(th.statement))
    lvs = get_syms_prems_concl(get_syms_prems_concl(z)[1][0])[0]
    n_ = [v for v in lvs if str(v) == "n"][0]
    assert [v.shape for v in lvs if str(v) == "A"] == [(n_ + 1, n_ + 1)]


def test_goals_of_induct ():
    # goals= of by_induct, also joint and nested (0.60.0).
    import sympy_matrix_tools.fol as fol
    from sympy_matrix_tools.fol import by_induct, by_name_goal, goal_names
    k, T, nat_induct, ax = _nat()
    st = "∀k. f(k) = F(k) ∧ g(k) = F(k + 1)"
    fol._goals.append(fol._new_goal_state())
    try:
        z = make_proofstate(parse_formula(st, symbols=T))
        z = by_induct(nat_induct, "k", joint=[0, 1],
                      goals=["base", "step"])(z)
        assert goal_names(z) == {"base": [0, 1], "step": [2, 3]}
    finally:
        fol._goals.pop()
    fol._goals.append(fol._new_goal_state())
    try:
        z = make_proofstate(parse_formula(st, symbols=T))
        z = by_name_goal("G", "⊢ g(_) = _")(z)
        z = by_induct(nat_induct, "k", index="G", goals=["base", "step"])(z)
        assert goal_names(z) == {"G": [0, 2], "base": [0], "step": [2]}
        z = by_induct(nat_induct, "k", index="step",
                      goals=["base2", "step2"])(z)
        assert goal_names(z) == {"G": [0, 2, 3], "base": [0],
                                 "step": [2, 3], "base2": [2],
                                 "step2": [3]}
    finally:
        fol._goals.pop()
