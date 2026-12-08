# -*- coding: utf-8 -*-
__version__ = '0.53.0' # Time-stamp: <2026-12-08T11:19:59Z>

from sympy import symbols, MatrixSymbol, Eq, ZeroMatrix, Symbol, Q, \
    Identity
from sympy_matrix_tools.derivation import Derivation, Grad, cas, rule
from sympy_matrix_tools.matrix_tools import mat_expand

n, m = symbols("n m", integer=True, positive=True)
A = MatrixSymbol("A", n, n)
B = MatrixSymbol("B", n, m)
W = MatrixSymbol("W", n, n)
y0 = MatrixSymbol("y0", n, 1)
z = MatrixSymbol("z", n, 1)
p = MatrixSymbol("p", n, 1)
x = MatrixSymbol("x", m, 1)
K = MatrixSymbol("K", m, m)
yx = A*y0 + B*x + z
J = yx.T*W*yx/2 + p.T*yx


def test_wrong_steps_are_found ():
    d = Derivation("wrong steps")
    d.hypothesis(Eq(W.T, W), "W_sym")
    # Asserted without justification, and the factor 1/2 is wrong.
    d.calc("grad_wrong", Grad(J, x),
           B.T*W*yx/2 + B.T*p)
    # A wrong claim that it is the result of doit.
    d.calc("grad_wrong_cas", Grad(J, x),
           (B.T*W.T*yx + B.T*p/2, cas("doit")))
    assert not d.check(trials=2)
    st1 = d.facts["grad_wrong"].steps[0]
    st2 = d.facts["grad_wrong_cas"].steps[0]
    assert st1.symbolic is None
    assert st1.numeric == (0, 2)
    assert st1.counterexample is not None
    assert st2.symbolic is False
    assert st2.numeric == (0, 2)
    s = d.summary()
    assert s["asserted"] == 1
    assert s["symbolic_failures"] == 1
    assert s["numeric_failures"] == 2


def test_open_obligation ():
    d = Derivation("open obligation")
    d.define(K, B.T*W*B, "K_def")
    d.hypothesis(Eq(K*x + B.T*p, ZeroMatrix(m, 1)), "eq")
    d.solve_linear("x_sol", "eq", x)
    assert d.check(trials=2)
    assert d.summary()["open_obligations"] == 1
    assert "obligation Q.invertible(K): OPEN" in d.report()
    # The ledger theorem takes the open obligation as a premise
    # (0.53.0).
    th = d.theorem("x_sol")
    assert "invertible(K) ∧" in str(th)
    assert th.verify()


def test_obligation_of_a_multiple ():
    # 2*K*x + c = 0: the obligation is Q.invertible(K), discharged by
    # the hypothesis (0.53.0).
    d = Derivation("multiple")
    d.define(K, B.T*W*B, "K_def")
    d.hypothesis(Q.invertible(K), "K_inv")
    d.hypothesis(Eq(2*K*x + B.T*p, ZeroMatrix(m, 1)), "eq")
    d.solve_linear("x_sol", "eq", x)
    assert d.check(trials=2)
    assert d.summary()["open_obligations"] == 0
    assert "obligation Q.invertible(K): by K_inv" in d.report() \
        or "Q.invertible(K)" in d.report()


def test_scalar_steps ():
    t = Symbol("t")
    a = Symbol("a")
    d = Derivation("scalars")
    d.calc("square", (t + a)**2,
           (t**2 + 2*a*t + a**2, cas("expand")),
           t**2 + 2*a*t + a**2 + 1)
    assert not d.check(trials=2)
    steps = d.facts["square"].steps
    assert steps[0].symbolic is True and steps[0].numeric == (2, 2)
    assert steps[1].symbolic is None and steps[1].numeric == (0, 2)


def test_matrix_functions ():
    from sympy import Function, Symbol
    from sympy_matrix_tools import MatrixFunction
    t = Symbol("t")
    X = MatrixSymbol("X", n, n)
    xf = MatrixFunction("x", n, 1)
    F = MatrixFunction("F", n, n)
    G = MatrixFunction("G", n, n)
    f = Function("f")
    d = Derivation("functions")
    d.hypothesis(Eq(W.T, W), "W_sym")
    d.calc("dq", (xf(t).T*W*xf(t)).diff(t),
           xf(t).T*W*xf(t).diff(t) + xf(t).diff(t).T*W*xf(t),
           (2*xf(t).diff(t).T*W*xf(t), rule("W_sym")),
           # Wrong: the factor 2 is missing.
           xf(t).diff(t).T*W*xf(t))
    d.calc("dF", F(t**2).diff(t),
           2*t*F(t**2).diff(t).args[1],
           # Wrong: the factor t is missing.
           2*F(t**2).diff(t).args[1])
    d.calc("dG", G(t*X).diff(t), G(t*X).diff(t))
    d.calc("ff", f(t)**2 + f(t).diff(t),
           (f(t)*f(t) + f(t).diff(t), cas("expand")))
    assert not d.check(trials=2)
    dq = d.facts["dq"].steps
    assert [st.numeric for st in dq] == [(2, 2), (2, 2), (0, 2)]
    dF = d.facts["dF"].steps
    assert [st.numeric for st in dF] == [(2, 2), (0, 2)]
    assert d.facts["dG"].steps[0].numeric == (2, 2)
    assert d.facts["ff"].steps[0].numeric == (2, 2)
    r = d.report()
    assert "x'(t)" in r
    assert "F'(t**2)" in r
    assert "DG(t*X)[X]" in r


def test_inverse_in_definition ():
    # The dimensions are random, so X.T*X is often singular (m > n).
    # Q.invertible(K) must reject the instance before A = K**-1*X.T
    # is evaluated.
    X = MatrixSymbol("X", n, m)
    A = MatrixSymbol("A", m, n)
    d = Derivation("inverse in a definition")
    d.hypothesis(Q.invertible(K), "K_inv")
    d.define(K, X.T*X, "K_def")
    d.define(A, K.I*X.T, "A_def")
    d.calc("A_unb", A*X, (K.I*X.T*X, rule("A_def")),
           (K.I*K, rule("K_def")), (Identity(m), cas("doit")))
    assert d.check(trials=5)
    assert d.facts["A_unb"].steps[0].numeric == (5, 5)


def test_power_of_sum ():
    B = MatrixSymbol("B", n, n)
    d = Derivation("(A + B)^2")
    e = A**2 + A*B + B*A + B**2
    d.calc("sq", (A + B)**2, (e, cas("expand")))
    d.calc("sq2", (A + B)**2, (e, cas(mat_expand)))
    # Wrong: A*B = B*A is not given.
    d.calc("bad", (A + B)**2, (A**2 + 2*A*B + B**2, cas(mat_expand)))
    assert [d.facts[k].steps[0].symbolic for k in ("sq", "sq2", "bad")] \
        == [True, True, False]
    assert not d.check(trials=2)


def test_rule_in_power ():
    Qm = MatrixSymbol("Q", n, n)
    I = Identity(n)
    d = Derivation("Q**2 = Q + I")
    d.hypothesis(Eq(Qm**2, Qm + I), "QQ")
    d.calc("q3", Qm**3, (Qm*(Qm + I), rule("QQ")))
    d.calc("q3r", Qm**3, ((Qm + I)*Qm, rule("QQ")))
    d.calc("q4", A*Qm**4*A, (A*Qm**2*(Qm + I)*A, rule("QQ")))
    d.calc("bad", Qm**3, (Qm*Qm, rule("QQ")))
    assert [d.facts[k].steps[0].symbolic
            for k in ("q3", "q3r", "q4", "bad")] == [True, True, True, False]


def test_latex_escapes ():
    d = Derivation("(A + B)^2 & {x}_1")
    d.hypothesis(Eq(A.T, A), "A_sym")
    d.calc("A_sq", A.T*A, (A**2, rule("A_sym"), cas(mat_expand)))
    s = d._repr_latex_()
    assert r"\textbf{(A + B)}\hat{\ }\textbf{2 }\&\textbf{ }\{" \
        r"\textbf{x}\}\_\textbf{1}" in s
    # "\_" outside \text{}, where MathJax reads it.
    assert r"\text{[hypothesis] A}\_\text{sym:}" in s
    assert r"\text{rule A}\_\text{sym; cas mat}\_\text{expand; ok, " in s
    assert r"\text{mat\_" not in s


def test_unverified ():
    B = MatrixSymbol("B", n, n)
    d = Derivation("unverified steps")
    d.hypothesis(Eq(A*B, B*A), "AB")
    # Wrong, and not checked numerically (AB is not respected).
    d.calc("bad", A*B, (A*A, rule("AB")))
    d.calc("asserted", (A + B).T, A.T + B.T)
    d.calc("good", (A*B).T, (B.T*A.T, cas("doit")))
    assert d.check(trials=2)
    assert not d.check(trials=2, strict=True)
    assert d.unverified() == [("bad", 1, "unchecked"),
                              ("asserted", 1, "asserted")]
    d2 = Derivation("all verified")
    d2.calc("good", (A*B).T, (B.T*A.T, cas("doit")))
    assert d2.check(trials=2, strict=True)
    assert d2.unverified() == []
