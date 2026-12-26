# Guide for AI agents

[Back to README](../README.md)

This page is written for AI agents (and LLMs) that consider using
sympy_matrix_tools.  Every code block is a tested doctest, so it can
be copied as it is.


## When to use this library

  * You derive formulas with **symbolic matrices** in SymPy and need an
    **undefined matrix-valued function** `F(X)` or `x(t)` and its
    derivatives (the chain rule).  SymPy 1.14 has no such thing.
  * You want to **check a derivation step by step**, especially one
    written by you (an AI) or taken from a textbook: `Derivation`
    checks every step exactly with random rational matrices and tells
    which step is wrong.
  * You need coefficients or collection in **non-commutative** matrix
    expressions (`mat_coeff`, `mat_collect`, `mat_divide`), or sums of
    matrices (`MatSum`).
  * You are asked to **prove or check an argument** that mixes logic
    (∀, ∃, →) and matrix algebra, e.g. properties of an order of
    matrices defined by the user: see "Proving or checking an
    argument" below.

## When not to use it

  * Numerical linear algebra: use NumPy or SciPy.
  * Rigorous proofs: use Lean or Isabelle.  The logic tools here are
    experimental, and SymPy's automatic evaluation is part of the
    trusted base.  A `Derivation` gives evidence, not proofs.  The
    logic tools are good for checking the structure of an argument of
    the size of a textbook page, with the algebra checked by a
    `Derivation` (see the workflow below).
  * Large expressions: the tools are written for derivations of the
    size of a textbook page.


## Setup

```python
>>> from sympy import *
>>> from sympy_matrix_tools import *
>>> from sympy_matrix_tools.derivation import Derivation, Grad, cas, rule

```

`sympy_matrix_tools.fol` (first-order logic) and
`sympy_matrix_tools.derivation` are imported separately.  Importing
`sympy_matrix_tools` fixes a bug of SymPy 1.14 (see
[fixes.md](fixes.md)).


## Recipe 1: differentiate an undefined matrix function

```python
>>> t = Symbol("t")
>>> X = MatrixSymbol("X", 2, 2)
>>> A = MatrixSymbol("A", 2, 2)
>>> D = MatrixSymbol("D", 2, 2)
>>> F = MatrixFunction("F", 2, 2)

>>> F(t * X).diff(t)          # by a scalar: a directional derivative
Subs(Derivative(F(t*X + _s_1*X), _s_1), _s_1, 0)
>>> F(t * X).diff(t).subs(F, Lambda(D, D * A * D)).doit()
(2*t)*X*A*X

>>> r = mat_diff(F(X), X)     # by a matrix: an array expression
>>> r
Subs(Derivative(F(_xi_1), _xi_1), _xi_1, X)
>>> r.shape                   # the indices of X come first
(2, 2, 2, 2)

```

Use `mat_diff(expr, X)` instead of `expr.diff(X)` for a matrix `X`:
`.diff` uses SymPy's `convert_array_to_matrix`, which returns wrong
results for some arrays of rank 4.  To check a derivative, substitute
a concrete `Lambda` for the function and call `doit()`.


## Recipe 2: check a derivation

Write each intermediate expression and its justification.  Use
`cas(...)` for a computation by SymPy, `rule(name)` for a rewrite by a
named fact, and nothing for a step you only assert.

```python
>>> n = Symbol("n", integer=True, positive=True)
>>> W = MatrixSymbol("W", n, n)
>>> x = MatrixSymbol("x", n, 1)
>>> b = MatrixSymbol("b", n, 1)
>>> d = Derivation("gradient of a quadratic form")
>>> d.hypothesis(Eq(W.T, W), "W_sym")
>>> d.calc("grad", Grad(x.T * W * x / 2 + b.T * x, x),
...        (W * x / 2 + W.T * x / 2 + b, cas("doit")),
...        (W * x + b, rule("W_sym")))
>>> d.check(trials=3)
True
>>> d.summary()
{'steps': 2, 'asserted': 0, 'symbolic_failures': 0, 'numeric_failures': 0, 'open_obligations': 0}

```

How to read the result:

  * `numeric: FAILED` means the step is **wrong** (a counterexample is
    in `step.counterexample`).
  * `symbolic: FAILED` with `numeric: ok` usually means that the
    symbolic check is too weak; the step is probably right.
  * `numeric: n/a` means that the step uses a hypothesis that random
    values do not satisfy (e.g. a first-order condition).
  * `asserted` steps have no justification; prefer to give one.
  * An `OPEN` obligation (e.g. `Q.invertible(K)`) must be assumed or
    proved.
  * `check()` returns `True` unless a numerical check fails, so a step
    with `symbolic: FAILED` and `numeric: n/a` (checked by nothing)
    does not make it `False`.  `d.unverified()` lists such steps,
    asserted steps and open obligations; `d.check(strict=True)` is
    `False` if there are any.

See [derivation.md](derivation.md) for `solve_linear`, obligations
and the LaTeX output.


## Recipe 3: coefficients in non-commutative expressions

```python
>>> M1 = MatrixSymbol("M1", n, n)
>>> M2 = MatrixSymbol("M2", n, n)
>>> z = M1 * M2 + 3 * M2 * M1 + M1 * M1
>>> z
M1**2 + M1*M2 + 3*M2*M1
>>> mat_coeff(z, M1)                # the first term of the form C*M1
3*M2
>>> mat_coeff(z, M1, nth=1, expand_pow=True)   # M1**2 as M1*M1
M1
>>> mat_coeff(z, M1, right=True)    # the first term of the form M1*C
M2
>>> mat_collect(z, M1, expand_pow=True)        # collect all C*M1
(M1 + 3*M2)*M1 + M1*M2
>>> mat_collect(z, M1, right=True, expand_pow=True)
M1*(M1 + M2) + 3*M2*M1

```

`mat_coeff` returns the coefficient of **one** matching term (`nth`
selects it), not the sum; use `mat_collect` to collect all terms.
SymPy turns `M1*M1` into `M1**2`, so pass `expand_pow=True` to treat
powers as products.


## Recipe 4: prove a small first-order statement

Write the statement in the logical notation (or build it with
`ForAll`, `Exists`, `Implies`, ... and `PredApply`):

```python
>>> from sympy_matrix_tools.fol import Theorem, by_auto, exI, SAFE
>>> Theorem("ex_all_swap", "(∃x. ∀y. P(x, y)) → (∀y. ∃x. P(x, y))",
...         by_auto(exI, safe=SAFE)).verify()
True

```

`verify()` raises `ValueError` if the proof search fails.  See
[fol.md](fol.md).


## Recipe 5: prove a statement about matrices

Definitions are axioms of your own, written in the logical notation.
The algebra that the logic needs is derived in a ledger and used as a
theorem.  Give `symbols` for every name, including the dimension.

```python
>>> from sympy_matrix_tools.fol import Proof, by_rule, by_rewrite, by_steps
>>> S = {"n": n}
>>> S.update({k: MatrixSymbol(k, n, n) for k in ["A", "B", "M", "N"]})
>>> S.update({"x": MatrixSymbol("x", n, 1),
...           "a": MatrixSymbol("a", 1, 1), "b": MatrixSymbol("b", 1, 1)})
>>> M, N, x = S["M"], S["N"], S["x"]

>>> nonneg_add = Theorem("nonneg_add",
...     "∀a b. nonneg(a) ∧ nonneg(b) → nonneg(a + b)", axiom=True, symbols=S)
>>> psd_def = Theorem("psd_def", "∀M. psd(M) ↔ (∀x. nonneg(x.T*M*x))",
...                   axiom=True, symbols=S)

>>> d = Derivation("algebra")
>>> d.calc("quad_add", x.T*(M + N)*x, (x.T*M*x + x.T*N*x, cas(mat_expand)))
>>> quad_add = d.theorem("quad_add")

>>> psd_unfold = Theorem("psd_unfold", "∀M x. psd(M) → nonneg(x.T*M*x)",
...                      by_auto(psd_def), symbols=S)
>>> psd_add = Theorem("psd_add", "∀M N. psd(M) ∧ psd(N) → psd(M + N)",
...                   by_steps(by_rule(psd_def), by_rewrite(quad_add),
...                            by_auto(nonneg_add, psd_unfold)),
...                   symbols=S)
>>> psd_add.verify()
True
>>> print(psd_add.explain())
theorem psd_add: ∀M N. psd(M) ∧ psd(N) → psd(M + N)
  proof: rule(psd_def); rewrite(quad_add); auto(nonneg_add, psd_unfold)
  axioms: psd_def, nonneg_add
  ledger facts: quad_add
  theorems: psd_unfold
  verified: yes

```

A longer argument is easier as a forward `Proof`, where each `have`
is checked where it is written:

```python
>>> pf = Proof("psd_add3", "∀A B M. psd(A) ∧ psd(B) ∧ psd(M) → psd(A + B + M)",
...            symbols=S)
>>> pf.have("ab", "psd(A + B)", by_auto(psd_add), using=["h1", "h2"])
>>> th = pf.show(by_auto(psd_add), using=["ab", "h3"])
>>> print(pf)
proof psd_add3: ∀A B M. psd(A) ∧ psd(B) ∧ psd(M) → psd(A + B + M)
  fix A B M
  assume h1: psd(A)
  assume h2: psd(B)
  assume h3: psd(M)
  have ab: psd(A + B)
      using h1, h2  by auto(psd_add)
  show psd(A + B + M)
      using ab, h3  by auto(psd_add)
qed

```

See [fol.md](fol.md) and the long example
[examples/loewner_order.ipynb](../examples/loewner_order.ipynb) (the
Loewner order, with two ledgers and backward and forward proofs).


## Axioms are fine: what this framework is for

The logic of this library does not aim at proofs without gaps from
first principles, as Lean or Isabelle/HOL do.  It aims at **plausible
arguments whose every step is checked**: the structure of the argument
by the logic, and the algebra by SymPy and the derivation ledger.

So introducing axioms is normal, not a "sin": definitions, facts
about numbers (`nonneg_add`: a ≥ 0 ∧ b ≥ 0 → a + b ≥ 0), induction
(`nat_induct` below), or a known theorem of a textbook that you do not
want to prove again.  What matters is that

  * each axiom is plausible (a definition, a standard fact or a cited
    theorem) and is shown to the user; `explain()` lists every axiom
    that a theorem rests on;
  * the claim itself, or a step of it, is **never** an axiom.


## Recipe 6: induction

Induction is an axiom with a predicate variable `Phi`.  `by_induct(rule,
var)` instantiates `Phi` with the goal, as `induct` of Isabelle does,
and leaves the base case and the step as subgoals.  A sequence is a
function of a natural number (a `Function`, or a `MatrixFunction` for a
sequence of matrices), defined by axioms.  `by_rewrite_asm()` rewrites
by an equation among the premises of the subgoal, such as the
induction hypothesis.

```python
>>> from sympy_matrix_tools.fol import by_induct, by_rewrite_asm, by_cas
>>> k = Symbol("k", integer=True, nonnegative=True)
>>> s = Function("s")
>>> T = {"k": k, "s": s}
>>> nat_induct = Theorem("nat_induct",
...     "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
...     axiom=True, symbols=T)
>>> s_0 = Theorem("s_0", "s(0) = 0", axiom=True, symbols=T)
>>> s_step = Theorem("s_step", "∀k. s(k + 1) = s(k) + 2*k + 1",
...                  axiom=True, symbols=T)
>>> sq = Theorem("sq", "∀k. s(k) = k**2",
...     by_steps(by_induct(nat_induct, "k"),
...              by_rewrite(s_0),        # the base case: s(0) = 0
...              by_rewrite(s_step),     # the step: s(k + 1) = ...
...              by_rewrite_asm(),       # s(k) = k**2
...              by_cas("expand")),      # k**2 + 2*k + 1 = (k + 1)**2
...     symbols=T)
>>> sq.verify()
True
>>> print(sq.explain())
theorem sq: ∀k. s(k) = k**2
  proof: induct(nat_induct, k); rewrite(s_0); rewrite(s_step); rewrite_asm(0); cas(expand)
  axioms: nat_induct, s_0, s_step
  verified: yes

```

The Loewner example proves `V_mono` (Vk ≼ Vk+1 for all k) and
`V_nonneg` in the same way, for a sequence of matrices.

**A forgotten base case.**  A step that makes a subgoal false fails,
and `verify()` names it, with the step of `by_steps` and the
proofstate before it.  Here the claim `s(k) = k**2 + 1` passes the
step but not the base case: `s(0) = 1` becomes `0 = 1`.

```python
>>> bad = Theorem("bad", "∀k. s(k) = k**2 + 1",
...     by_steps(by_induct(nat_induct, "k"),
...              by_rewrite(s_step, index=1), by_rewrite_asm(index=1),
...              by_cas("expand", index=1),   # the step is done
...              by_rewrite(s_0)),            # s(0) = 1 becomes 0 = 1
...     symbols=T)
>>> bad.verify()
Traceback (most recent call last):
  ...
sympy_matrix_tools.fol.ProofError: bad: the proof failed at step 5, rewrite(s_0). rewrite(s_0) made the subgoal 0 (s(0) = 1) False.
The proofstate before it:
prem 0: s(0) = 1
gl*: ∀k. s(k) = k**2 + 1

```

`ProofError` is a `ValueError` with the attributes `step` (`"5"`),
`tactic` and `proofstate`.  A proof that ends with subgoals left says
which remain, after which step.  To find a proof by hand, write the
steps that you have and call `verify(verbose=True)`: it prints the
proofstate after each step.  A subgoal with premises is shown as
`∀k. H ⊢ C` (`⊢` is the arrow of the subgoal, as in patterns;
`parse_formula` reads it as `→`, so it can be copied into
`Proof.have`).  Write the statement of a `Theorem` or a `Proof` with
`→`; `⊢` there is an error.

**Indices with offsets.**  A recurrence such as `F_step: ∀k. F(k + 2)
= F(k + 1) + F(k)` rewrites `F(k + 3)` (with `k + 1` for `k`) and
`F(2)` (with `0`), but not `F(1)`, since `k` is nonnegative.

**Several sequences at once.**  A loop `f, g = g, f + g` has the
invariant `f(k) = F(k) ∧ g(k) = F(k + 1)`, and the step of each part
needs the other.  The proofstate splits `∀k. A ∧ B` into two subgoals;
`by_induct(rule, var, joint=[0, 1])` proves them by one induction on
their conjunction (the subgoals may also be chosen by patterns,
`joint=["f(_) = _", "g(_) = _"]`).

```python
>>> F, f, g = Function("F"), Function("f"), Function("g")
>>> T.update({"F": F, "f": f, "g": g})
>>> ax = {n: Theorem(n, st, axiom=True, symbols=T) for n, st in [
...     ("F_0", "F(0) = 0"), ("F_1", "F(1) = 1"),
...     ("F_step", "∀k. F(k + 2) = F(k + 1) + F(k)"),
...     ("f_0", "f(0) = 0"), ("g_0", "g(0) = 1"),
...     ("f_step", "∀k. f(k + 1) = g(k)"),
...     ("g_step", "∀k. g(k + 1) = f(k) + g(k)")]}
>>> z = make_proofstate(parse_formula("∀k. f(k) = F(k) ∧ g(k) = F(k + 1)",
...                                   symbols=T))
>>> z = by_induct(nat_induct, "k", joint=[0, 1])(z)
>>> print_proofstate(z, pretty=True)
prem 0: f(0) = F(0)
prem 1: g(0) = F(1)
prem 2: ∀k. f(k) = F(k) ∧ g(k) = F(k + 1) ⊢ f(k + 1) = F(k + 1)
prem 3: ∀k1. f(k1) = F(k1) ∧ g(k1) = F(k1 + 1) ⊢ g(k1 + 1) = F(k1 + 2)
gl*: ∀k2. f(k2) = F(k2) ∧ g(k2) = F(k2 + 1)
>>> for t in [by_rewrite(ax["f_0"]), by_rewrite(ax["F_0"]),
...           by_rewrite(ax["g_0"]), by_rewrite(ax["F_1"]),   # base cases
...           by_rewrite(ax["f_step"]), by_rewrite_asm(1),    # f(k + 1)
...           by_rewrite(ax["g_step"]), by_rewrite(ax["F_step"]),
...           by_rewrite_asm(0), by_rewrite_asm(1)]:         # g(k + 1)
...     z = t(z)
>>> print_proofstate(z, pretty=True)
gl*: ∀k. f(k) = F(k) ∧ g(k) = F(k + 1)

```

**Sequences of explicit matrices.**  An explicit `Matrix` may appear
in a formula built with SymPy, or in a string (`Matrix([[1, k], [0,
1]])`, `eye(2)`, or a name given in `symbols`).  In a string, `det` is
computed by SymPy (an axiom `det(A * B) = det(A) * det(B)` becomes
`True`, with a warning); write `Determinant` to keep the form.  With `Qp(k) = Q**k` for
`Q = Matrix([[1, 1], [1, 0]])`, the powers give the Fibonacci numbers,
and the determinant gives Cassini's identity.  `det_mul` is an axiom
here (a fact of a textbook).

```python
>>> from sympy import Matrix, eye, Determinant, MatrixSymbol, Lambda, Eq
>>> from sympy_matrix_tools import MatrixFunction, ForAll
>>> Qp = MatrixFunction("Qp", 2, 2)
>>> Q = Matrix([[1, 1], [1, 0]])
>>> Qp_0 = Theorem("Qp_0", Eq(Qp(0), eye(2)), axiom=True)
>>> Qp_step = Theorem("Qp_step", ForAll(Lambda(k, Eq(Qp(k + 1), Qp(k) * Q))),
...                   axiom=True)
>>> Qp_step
axiom Qp_step: ∀k. Qp(k + 1) = Qp(k)*Matrix([[1, 1], [1, 0]])
>>> Qp_fib = Theorem("Qp_fib", ForAll(Lambda(k, Eq(Qp(k + 1),
...         Matrix([[F(k + 2), F(k + 1)], [F(k + 1), F(k)]])))),
...     by_steps(by_induct(nat_induct, "k"),
...              by_rewrite(Qp_step), by_rewrite(Qp_0),   # the base case
...              by_rewrite(ax["F_step"]), by_rewrite(ax["F_0"]),
...              by_rewrite(ax["F_1"]),
...              by_rewrite(Qp_step), by_rewrite_asm(),   # the step
...              by_rewrite(ax["F_step"]), by_rewrite(ax["F_step"]),
...              by_rewrite(ax["F_step"])))
>>> Qp_fib.verify()
True
>>> A, B = MatrixSymbol("A", 2, 2), MatrixSymbol("B", 2, 2)
>>> det_mul = Theorem("det_mul", ForAll(Lambda((A, B),
...     Eq(Determinant(A * B), Determinant(A) * Determinant(B)))), axiom=True)
>>> det_Qp = Theorem("det_Qp",
...     ForAll(Lambda(k, Eq(Determinant(Qp(k)), (-1)**k))),
...     by_steps(by_induct(nat_induct, "k"), by_rewrite(Qp_0), by_cas("doit"),
...              by_rewrite(Qp_step), by_rewrite(det_mul), by_rewrite_asm(),
...              by_cas("doit"), by_cas("expand")))
>>> cassini = Theorem("cassini",
...     "∀k. F(k + 2)*F(k) - F(k + 1)**2 = (-1)**(k + 1)",
...     by_steps(by_rewrite(det_Qp, reverse=True),   # (-1)**(k + 1) = det(Qp(k + 1))
...              by_rewrite(Qp_fib), by_cas("doit")),
...     symbols=T)
>>> cassini.verify()
True
>>> print(cassini.explain())
theorem cassini: ∀k. F(k + 2)*F(k) - F(k + 1)**2 = (-1)**(k + 1)
  proof: rewrite_rev(det_Qp); rewrite(Qp_fib); cas(doit)
  axioms: nat_induct, Qp_0, Qp_step, det_mul, F_step, F_0, F_1
  theorems: det_Qp, Qp_fib
  verified: yes

```


## Proving or checking an argument: a workflow

When you are asked to "prove (or check) this argument with
sympy_matrix_tools", work as follows.

  1. **Install and import.**
     `pip install "sympy>=1.14" git+https://github.com/JRF-2018/sympy_matrix_tools`,
     then `from sympy import *`, `from sympy_matrix_tools import *`,
     `from sympy_matrix_tools.fol import *` and
     `from sympy_matrix_tools.derivation import Derivation, cas, rule`.
  2. **Split the argument** into three kinds of parts:
       * definitions and assumptions: axioms, `Theorem(name, "...",
         axiom=True, symbols=S)`.  Axioms are fine here (see "Axioms
         are fine" above): definitions, facts about numbers,
         induction, cited theorems.  Keep them plausible and show
         them to the user.  **Never** state the claim (or a step of it)
         as an axiom.
       * algebra (identities of matrices and scalars): a `Derivation`,
         each step justified by `cas(...)` or `rule(...)`, then
         `check()` and `d.theorem(name)`.
       * logical steps: `Theorem` with tactics (`by_auto`, `by_rule`,
         `by_rewrite`, `by_cas`, `by_steps`) or a forward `Proof`.
       * inequalities that follow linearly from others (as `linarith`
         of Lean): `by_linarith()`, with no axioms such as `a > 0 ∧ b >
         0 → a + b > 0`; `products=True` or `hints=["a - b"]` for
         products and squares (docs/fol.md, "Linear arithmetic").
         When a `∀` premise or a lemma is needed at terms of the goal
         (`T` is monotone, `∀s. [G(s) <= F(s)]`): `by_linarith(lemma,
         inst=True)`, or `by_auto(lemma, arith=True)` for logic around
         it, instead of a `by_have` for each instance.  To see what
         remains after the routine steps: `by_safe()`, then
         `by_all(by_linarith())`.  For a case split (`t <= a` or `a <
         t`; `P(x)` or not): `by_cases("[t <= a]")`, then a tactic for
         both cases in `by_all`; to eliminate a variable by `z = u`:
         `by_subst("z = u")`.
       * other arithmetic after Lean (docs/fol.md, "Arithmetic
         tactics"): `by_positivity()` for `0 < e`, `by_linear_combination`
         and `by_polyrith()` for an equation from equations,
         `by_field_simp()` for denominators (`asm="h1"` for those of
         a premise), `by_gcongr()` for
         monotonicity, `by_omega()` for integers.
       * known facts of the reals and of sums (docs/fol.md, "Fact
         packs and simp"): `from sympy_matrix_tools.facts import reals,
         sums`; cite them (`by_auto(reals.exp_pos)`,
         `by_auto(*reals.auto)`), find them (`reals.find("log(_) <=
         log(_)")`), or simplify with them (`by_simp()`, which also
         uses conditional ones such as `log_mul` where the premises
         give `x > 0`; `by_simp_only("h1", ...)` for `simp only`).
         Sums compared term by term: `by_sum_congr(tac)`
         (`Finset.sum_congr`).  Induction on ℕ and iterates `iterate(T,
         n, x)` (`T^[n] x`): the pack `nats`.  A library theorem without
         a proof here: an axiom with `cite=`.  To write a library fact
         in your own words, `Theorem(name, "...", cite=nats.nat_induct)`
         (the entry, not a string): a theorem, checked both ways, not a
         new axiom.
       * sets: `x ∈ A ∪ B`, `A ⊆ B`, `Aᶜ`, `{y | φ}`, `image(f, A)`
         are read in membership (a set variable is a predicate, as
         `Set α = α → Prop`); `by_tauto()` for the algebra of sets, the
         pack `sets` for `⊆` and images, and `by_linarith` reads `x ∈
         Interval(a, b)` (docs/fol.md, "Sets").  For sets of sets
         and functions on sets (power sets, fixed points), use the sets
         of ZF: `symbols=ZF`, the pack `zf` with the rules of
         Isabelle/ZF, `by_mem_unfold()` then `by_tauto()`/`by_auto()`,
         and `by_use("w")` for an `∃` goal (docs/fol.md, "Sets of ZF").
         A variable applied to itself (`x(x)`), directly or through
         equations, instances or rewritings, is an error ("not
         stratified"): write `x ∈
         x` in ZF.  `n ∈ S.Naturals0`, `S.Integers`, `Range(a, b)` and `{0, 1}`
         give bounds to `by_linarith` and integers to `by_omega`, which
         also proves such a membership; ℕ ⊆ ℤ ⊆ ℝ: `sets.mem_*`.  There are no inductive
         types: write one as a pack of axioms (constructors distinct
         and injective, cases, induction, recursive equations), as
         `facts.nats` does for ℕ.
         A theorem about a natural number `n` (`integer=True,
         nonnegative=True`), such as `nats.nat_induct`, applies only to
         variables declared so, or with `x ∈ S.Naturals0` among the
         premises (docs/fol.md, "Variables of a kind"); declare `n` so
         in `symbols`.
         Do not write such facts as new axioms when a pack has them:
         `explain()` then shows their sources (`cited:`).
  3. **Build up from small lemmas.**  For a long argument, follow the
     text of the argument with a `Proof`: one `have` per sentence.  A
     wrong step raises `ValueError` where it is written.
  4. **When a step fails**, try in this order:
       * check that `symbols` has every name and dimension (a missing
         name becomes a new scalar `Symbol`, and nothing matches);
       * give an instance by `th.instance(x=...)` when the unifier has
         to find a term inside a product (e.g. `P*x` in `x.T*P.T*M*P*x`);
       * rewrite by a ledger equation (`by_rewrite(eq)`, or
         `reverse=True`, or only one `occurrence`) when SymPy does not
         apply the algebra by itself, by an equation among the
         premises (`by_rewrite_asm()`; in a `Proof`, name it, e.g.
         `by_rewrite_asm("h2")`, also for an assumed `∀x. l = r`), or
         compute by `by_cas("expand")`;
       * for a statement about all natural numbers, use induction
         (Recipe 6);
       * split the step into smaller `have`s, pass fewer facts in
         `using`, or raise `depth` and `max_nodes` of `by_auto`.
     If the step is still not proved, it may be false: check it
     numerically (e.g. with a `Derivation`), or for pure logic search
     a small countermodel by `find_countermodel` (docs/fol.md), before
     trying harder.
  5. **Report honestly.**  Print each `Proof` and the `explain()` of the
     main theorem, and say what the result rests on: the axioms (which
     are assumed, not proved), the ledger facts (trusted to SymPy's
     computation and checked with random values) and SymPy's automatic
     evaluation.  If `verify()` raised, say that the claim was not
     proved; do not present a partial proof as a proof.

Limits to tell the user about:

  * Induction, arithmetic and inequalities of numbers are not built
    in; state what you need (such as `nat_induct` and `nonneg_add`)
    as axioms, and say so.
  * `auto` is incomplete and takes about 0.1 seconds per proofstate.
  * To apply theorems of a theory (e.g. the group axioms about a
    `Function` `m`) to a concrete structure, check the axioms in a
    model by `holds` (docs/fol.md, "Theories and their models"), or
    make `th.discharge(axioms, over=["m", ...])` and instantiate it
    with `Lambda`s.
  * When an axiom that a theorem rests on is proved later (e.g. an
    axiom `ext` stated to get on, then proved as `ext_e`), do not
    prove the theorem again: `th.cut(ext, ext_e)` replaces the axiom
    by the theorem, and its `explain()` lists the axioms of `ext_e`
    instead of `ext` (docs/fol.md, "Replacing an axiom by a theorem").
    Several axioms: `th.cut({ext: ext_e, ax: ax_thm})`.  If `ext_e`
    itself rests on `ext`, `ext` stays among the axioms and explain()
    marks the cut `circular`.
  * When the instance of a discharged theorem keeps a hypothesis that
    SymPy does not compute to `True` (e.g. `(1 - phi)**2 = 2 - phi`),
    do not restate the conclusion: `g.instance(psi=1 - phi,
    given={psi_sq: by_steps(...)})` proves the hypothesis on the spot
    (or `given={psi_sq: lemma}`) and gives the theorem of the
    conclusion (docs/fol.md, "Hypotheses that remain after an
    instance").  The same for the premises written in a theorem
    (`∀psi. psi**2 = psi + 1 → ...`): `given={0: ...}` (the number in
    the order written) or `given={"_ = _ + 1": ...}` (a pattern).
    `th.instance(given={ext: ext_e})` replaces an axiom as `th.cut`
    does.  One tactic or theorem without a key (`given=by_steps(...)`)
    is tried on every hypothesis and axiom, and discharges those it
    proves; the others remain (a hypothesis stays in the result).  A
    theorem is tried only as a rule (fast); `by_auto(...)` without a
    key is tried on every axiom and can be slow.
  * For a proof that must be rigorous, translate the result to Lean or
    Isabelle.


## Pitfalls (SymPy 1.14)

  * A bound variable may be in the shape of a matrix bound with it
    (`∀k M.` with `M` of shape `(k + 1)×(k + 1)`): `by_induct` does
    induction on the size, and `by_cas("block_collapse")` computes the
    blocks of the step (docs/fol.md, "Induction on the size of
    matrices").  Start at size 0, and use `by_each` on the base case
    and the step.  For a free size `n`, a proof by the entries is
    often shorter: `by_cas("entry")` turns `Trace(e(i).T*M*e(j))`
    (unit vectors as `FunctionMatrix`) into `M[i, j]`.
  * Name the variables of a `Lambda` inside a `FunctionMatrix` apart
    from all others: calling a SymPy `Lambda` (e.g. `e(i)` for unit
    vectors) does not rename them, so a clash captures the variable
    (`KroneckerDelta(i, i)` becomes 1).
  * Variables of an axiom that should match any term (e.g. an entry
    `M[i, j]`) need no assumptions; `real=True` would not match it.

  * `Eq(Grad(...), ZeroMatrix(...))` evaluates the gradient; pass
    `evaluate=False`.
  * In a formula string, `M = 0` of a matrix `M` is `M = ZeroMatrix`
    (0.53.0); before, SymPy made it `False` and a theorem with it as a
    premise was `True` whatever it said.  A theorem whose statement
    SymPy computes to `True` this way warns.
  * Patterns read `_` as a matrix too: `at="Trace(_)"`,
    `at="…(X.T*_)"` (a product with the factors `X.T`, then one more).
  * `Grad(f, x)` needs `f` written explicitly in `x`; a symbol defined
    by `Derivation.define` is independent of `x` inside `Grad`.
  * `Q` is SymPy's assumption namespace (`Q.invertible(K)`); do not
    shadow it by a matrix named `Q`.
  * `Predicate` takes one argument; use `PredApply(P, x, y)`.
  * In `parse_formula`, write `a ∈ {0, 1}` (or `a ∈ Range(12)`), `a ∉
    S` and `a ≠ b`; `Contains(a, S)` and `Ne(a, 0)` as names are
    predicate variables unless `Contains`/`Ne` are given in `symbols`
    (or the formula is in brackets, `[Contains(a, S)]`).
  * SymPy computes an equation when it can: an axiom `P(0) = 5` for a
    matrix `P(0)` (or a matrix of another shape) is `False`, which is
    an error, and `det(A * B) = det(A) * det(B)` is `True`, which gives
    a warning.  Use `Determinant` to keep such a form.
  * When a proof fails or is not finished, the error shows the step
    and the proofstate; `verify(verbose=True)` prints every step.
  * In the terms of `parse_formula`, `I`, `E`, `S` and `N` are SymPy's
    (the imaginary unit, e, ...); give `symbols={"N": Function("N")}`
    for a function of yours.  `Q(t)` is a function named `Q`.
  * A conditional rewrite (`∀a. G(a) → l = r`) puts its conditions
    before the rewritten subgoal; prove them with `side=` (e.g.
    `by_rewrite(assoc, side=by_auto(clos))`) or choose the rewritten
    subgoal by a pattern, `index="⊢ m(m(_, _), _) = _"` (or `index=-1`).
    The subgoals are in SymPy's order, so prefer patterns,
    `by_each(tactic, "⊢ G(_)")` and `by_focus(tactic, "...")` to
    numbers; `["⊢ G(_)", -1]` is the last subgoal that matches.  In a
    pattern, `⊢` (or `|-`) is the arrow of the subgoal: `⊢ C` is about
    the conclusion alone, `X ⊢` about a premise, `X ⊢ C` both; with
    no `⊢` it is about the conclusion or a premise, and `→` is an
    implication (`"(P(_) → Q(_)) ⊢"` has a premise `P → Q`).  The proofstate renames bound variables (`b` becomes
    `b3`); in a pattern, `b` is any of `b`, `b1`, `b3`, ... (each
    occurrence anew), `b3` is itself, and `?x` is the same term at
    each occurrence.  `"⊢ _ = _"` is a conclusion that *is* an
    equation; `"⊢ …(_ = _)"` (or `"⊢ …(=)"`) one that *contains* one, and `…()`
    nests: `…(G(…(inv(_))))`.  `"…(a, b)"` contains both (at
    distinct places); narrow an `at=` by the shape around it
    (`"k(…(a, b))"`), as `…()` matches the whole term too.
    `"Q(…(a))"` is `Q` with `a` in its arguments, however many.
  * A rewrite takes the first instance of the equation and all its
    occurrences (`rw` of Lean).  To rewrite inside a region only,
    give `at="F(_)"` (or of a formula, `at="P(_)"` or
    `at="P(_) → _"`; inside another region, `at=("in", "Q(_)",
    ["m(_, _)", 1])`; by the shape of the subgoal, premises too,
    `at="⊢ R(_)"` (the conclusion), `at="_ ⊢"` (the premises) or
    `at=("in", "(P(_) → Q(_)) ⊢", "P(_)")` (`P(…)` in that
    premise), which also chooses the subgoal when `index` is not
    given); for every instance, `occurrence="any"` or
    `by_repeat(by_rewrite(eq))`; for some occurrences, a number or a
    list.  Write `at="F(k + 2)"` for the term itself; `_` unifies
    with offsets, so `F(_ + 2)` finds `F(k + 3)` too.  A subterm
    under a `∀` with its bound variable is not rewritten.  To rewrite a premise, give
    `asm="G(_)"` or, in a `Proof`, `asm="h1"`.
  * Write `.diff(t).diff(t)` instead of `.diff(t, 2)`, and `X*X`
    instead of `X**2`, for matrix expressions.
  * `MatMul.expand()` leaves scalar coefficients, and `MatPow.expand()`
    leaves `(A + B)**2`; use `mat_expand`.
  * Write the derivative of a `MatrixFunction` as `x(t).diff(t)`, not
    `Derivative(x(t), t)` (which is a scalar `Derivative`).
  * `derivative_str(expr)` shows derivatives as `x'(t)`, `F'(a)` and
    `DF(a)[d]`, which is easier to read than the default `Subs(...)`.
  * A `Theorem` is printed as written, but proved and used in a normal
    form; `explain()` shows the normal form when it differs, and
    `variables()` and `instance()` follow it.
  * Dummy names such as `_xi_1` and `_s_1` in derivatives are bound
    variables of `Subs`; they are not free symbols.
  * `fix_ExpectationMatrix_expand()` and
    `fix_Basic_MatrixSymbol_about_dummy()` change SymPy globally.
    Importing `sympy_matrix_tools.fol` applies the latter.
  * In formulas, SymPy reorders and simplifies terms: `B - A` is
    printed as `-A + B`, and `(P*x).T` is `x.T*P.T`.  Write formulas in
    any form; compare them after parsing, not as text.
  * A quadratic form `x.T*M*x` is a 1×1 matrix, not a scalar, and
    SymPy compares no matrix; declare the "scalars" of axioms about it
    as 1×1 `MatrixSymbol`s, or write the inequality of its only entry
    with `Trace`: `[Trace(x.T*M*x) >= 0]` (`[x.T*M*x >= 0]` is a
    `TypeError` that says so).  The axioms about numbers then apply
    to that entry as one term: `Trace(2*x.T*M*x)` is not
    `2*Trace(x.T*M*x)`; `by_cas("doit")` (with `asm=` for an
    assumption) pulls scalars and sums out of the trace.
  * Moving terms across `=` is built into `by_auto` (since 0.54.0):
    from `X.T*(y - X*bh) = 0`, `pf.have("ne", "X.T*X*bh = X.T*y",
    by_auto("h1"))` proves the normal equations (the difference of
    the sides is a nonzero number times that of the assumption, by
    SymPy's expansion; `explain()` shows a `linear:` line).  It does
    not divide by a symbol or a matrix.
  * A fact in the middle of one `Theorem` (without a `Proof`):
    `by_steps(by_have("X.T*y = X.T*X*bh", by_auto(), name="ne",
    using=["h1"]), by_cas(mat_expand), by_rewrite_asm("ne"))`.
    `by_have` adds the formula as a premise, proved from the premises
    of the subgoal (or those of `using`) by its tactic.  The premises
    of a `Theorem` are named `h1`, `h2`, ... in the order written (or
    by `assume=`), as in a `Proof`.
  * Proof by contradiction about inequalities: `by_auto(ccontr, W)`
    proves `[a <= 0]` from a rule `W` that derives `[a <= 0]` from
    `[a > 0]` (an assumption `¬[a <= 0]` is `[a > 0]`).  A case split
    `[s > 0] ∨ [s <= 0]` cannot be an axiom (SymPy makes it `True`).
    Write `False` or `⊥` for a conclusion that is a contradiction.
  * `by_rewrite` rewrites the conclusion of a subgoal; after `↔` is
    split, the term may be in a premise: use `asm=` (the error tells
    which premise).  In `by_enum`, `¬(x = y)` works as `Ne(x, y)`.
  * A case split in a `Proof`: `have` the disjunction (`sp`) and each
    case as an implication (`c1: [b > 0] → [a <= b]`, `c2: b = 0 →
    [a <= b]`), then `show(by_auto(), using=["sp", "c1", "c2"])`.  This
    is fast; `show(by_auto(C1, C2), using=["sp", ...])` lets auto
    search the cases, which may take long.
  * A definition whose conclusion hides its variables (`inside(A,
    sqrt(u)*x)` unfolds to `Trace(u*x.T*A*x) <= 1`) is used forward by
    `by_auto(inside_def, forward=True)`; or give the instance,
    `inside_def.instance(M=A, y=sqrt(u)*x)`.
  * `by_rewrite_asm(num)` rewrites by a premise; to rewrite a premise
    by a theorem, write `by_rewrite(th, asm="h1")`.
  * The assumptions of a `Proof` are named `h1`, `h2`, ... in the
    order written (since 0.29.0) when the statement is a string; a
    statement given as a SymPy formula keeps SymPy's order.  Check
    `print(pf)`, or name them by `assume=[...]`.
  * `by_cas("expand")` works on the conclusion; for a premise, give
    `asm=` (`by_cas("expand", asm="v")` in a `Proof`, or a pattern
    `asm="[_ >= 0]"`).  It fails if nothing changes.
  * A rewrite also finds a product inside a matrix product with a
    coefficient (`x.T*M*y` in `2*x.T*M*y`, or in `-(x.T - y.T)*M*(x -
    y)`), but only with the default `occurrence` and no `at=`.

The full list of known SymPy bugs is in [fixes.md](fixes.md).
