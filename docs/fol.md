# First-order logic on the minimal core

[Back to README](../README.md)

**Experimental.**

The proofstates of [logic.md](logic.md) have only `ForAll`, `Implies`
and `And` as connectives.  `sympy_matrix_tools.fol` builds the
classical first-order logic on this minimal core, as in higher-order
logic: the other connectives are **defined** from `ForAll` and
`Implies`, and their rules are **proved** as theorems from the
definitions, not assumed.  This shows that the core is enough for
first-order logic, and tests the soundness of the core and of the
unification.

It is not meant to replace Lean or Isabelle; the trusted base includes
SymPy's automatic evaluation.

```python
>>> from sympy import *
>>> from sympy_matrix_tools import *
>>> from sympy_matrix_tools.fol import *

```


## Writing formulas

| Formula | Written as |
|---|---|
| ∀x. φ | `ForAll(Lambda(x, φ))` |
| ∃x. φ | `Exists(Lambda(x, φ))` |
| φ → ψ, φ ∧ ψ, φ ∨ ψ | `Implies(φ, ψ)`, `And(φ, ψ)`, `Or(φ, ψ)` |
| ⊥, ¬φ | `Bot`, `neg(φ)` (which is `Implies(φ, Bot)`) |
| P(x), R(x, y) | `PredApply(P, x)`, `PredApply(R, x, y)` with symbols `P`, `R` |

A predicate is a plain symbol applied by `PredApply`, because SymPy's
`Predicate` takes only one argument and cannot be a variable.  A
symbol that stands for a formula needs `boolean=True`.
`formula_str(φ)` shows a formula in the logical notation.

SymPy's `false` and `Not` are not used for ⊥ and ¬, because SymPy
evaluates `Implies(A, false)` to `~A` at once.  SymPy's `Or` is used;
its automatic simplification is classically sound.  Since 0.30.0, a
`Not(A)` that SymPy makes (e.g. an instance whose conclusion SymPy
computes to `False`, as `[2 <= 1]`) is read as `A → ⊥`, and `False`
in a formula string is ⊥ (it was a proposition named `False`).

An inequality is negated as SymPy does: an assumption `¬[a <= b]` is
the assumption `[a > b]` (SymPy computes `[a > b] ∧ [a <= b]` to
`False`).  So `by_auto(ccontr, W)` proves `[a <= 0]` by contradiction:
`ccontr` gives the assumption `[a > 0]` and the goal ⊥, and a goal ⊥
with an inequality `[a > 0]` among its assumptions may become the goal
`[a <= 0]` (the complementary inequality) in `auto`.  A case split
`[s > 0] ∨ [s <= 0]` cannot be an axiom (SymPy computes it to `True`);
use `ccontr` instead.


## Writing formulas as text

`parse_formula(text)` reads a formula written in the logical notation,
the same notation that `formula_str` and `print_proofstate(...,
pretty=True)` print, so that their output can be read back.  ASCII
alternatives are accepted: `ALL`, `EX`, `->`, `<->`, `|`, `&`, `~` and
`Bot`.

  * A binder `∀x y.` or `∃x.` extends as far to the right as possible.
    The precedence is `↔` < `→` (right associative) < `∨` < `∧` < `¬`.
  * `⊢` (or `|-`), the arrow of a subgoal, may be written once at the
    top (after `∀x y.`): `∀x. P(x) ∧ Q(x) ⊢ R(x)` is `∀x. P(x) ∧
    Q(x) → R(x)`, and `⊢ C` is `C`.  The proofstates show subgoals so
    (see below), patterns use it (see "Choosing subgoals"), and
    `Proof.have` takes it; the statement of a `Theorem` or a `Proof`,
    a proposition, is written with `→` (`⊢` there is an error).
  * `P(t, ...)` is `PredApply(P, t, ...)`; the arguments are SymPy
    expressions such as `f(x)` or `x + 1`.  A bare name `A` is a
    proposition `Symbol("A", boolean=True)`.
  * `?x` is a metavariable (`Wild`), `?P(x)` is
    `PredApply(Wild("P"), x)`, and `?f(x)` in a term is
    `Apply(Wild("f"), x)`.
  * `s ∈ S` is `Contains(s, S)`, where `{a, b}` is `FiniteSet(a, b)`
    (`x1 ∈ {0, 1}`, `a ∈ Range(12)`); `s ∉ S` is `¬(s ∈ S)`, and `s ≠ t`
    (or `s != t`) is `¬(s = t)`.  They are printed as `Contains(...)`
    and `¬s = t`; `Contains(s, S)` may also be written so (since
    0.67.0; before, it was a predicate named `Contains` unless
    `symbols` gave SymPy's).
  * `[expr]` is any SymPy expression, e.g. `[x < 3]`, and `*φ` is
    `FrozenGoal(φ)`, the goal of a proofstate.  SymPy compares no
    matrix, not even a 1×1 one (a quadratic form `x.T*M*x` is a 1×1
    matrix, not a scalar), so write its only entry with `Trace`:
    `[Trace(x.T*M*x) >= 0]`.  `[x.T*M*x >= 0]` is a `TypeError` that
    says so (0.28.0 to 0.30.0 read it as the trace silently).
    `Trace(u*x.T*M*x)` and `u*Trace(x.T*M*x)` are different terms;
    `by_cas("doit")` (with `asm=` for an assumption) takes scalars and
    sums out of the trace, so no axiom is needed for that.
    `Trace(0)` is `0`.
  * `symbols={"t": t}` gives the objects for free names, and
    `predicates={"b": Predicate("b")}` applies SymPy predicates instead
    of `PredApply`.

`Theorem` accepts such a string as its statement.

```python
>>> f = parse_formula("ALL x. P(x) -> (EX y. R(f(x), y))")
>>> f
Q.ForAll(Lambda(x, Implies(PredApply(P, x), Q.Exists(Lambda(y, PredApply(R, f(x), y))))))
>>> print(formula_str(f))
∀x. P(x) → (∃y. R(f(x), y))
>>> parse_formula(formula_str(f)) == f
True
>>> A, B = symbols("A B", boolean=True)
>>> parse_formula("¬(A ∨ B) → ¬A ∧ ¬B") == Implies(neg(Or(A, B)), And(neg(A), neg(B)))
True
>>> Theorem("syllogism",
...         "(∀x. P(x) → Q(x)) ∧ (∀x. Q(x) → R(x)) → (∀x. P(x) → R(x))",
...         by_auto()).verify()
True

```


## The theory

The definitions are given as pairs of axioms (fold and unfold):

  * `Exists(Lambda(x, P(x)))` == ∀R. (∀x. P(x) → R) → R
    (`ex_fold`, `ex_unfold`)
  * `A | B` == ∀R. (A → R) ∧ (B → R) → R (`or_fold`, `or_unfold`)
  * `Bot` == ∀R. R (`bot_unfold`)

The classical logic is given by the axiom `ccontr`: ¬¬A → A.  These are
listed in `AXIOMS`.  The usual rules are theorems proved from them
(`THEOREMS`): `exI`, `exE`, `disjI1`, `disjI2`, `disjE`, `botE` and
`excluded_middle`.  `verify()` runs the proof of a theorem.

```python
>>> for th in [ex_fold, ex_unfold, ccontr, exI, exE, excluded_middle]:
...     print(th)
axiom ex_fold: ∀P. (∀R. (∀x. P(x) → R) → R) → (∃y. P(y))
axiom ex_unfold: ∀P. (∃y. P(y)) → (∀R. (∀x. P(x) → R) → R)
axiom ccontr: ∀A. ¬¬A → A
theorem exI: ∀P x. P(x) → (∃y. P(y))
theorem exE: ∀P C. ((∃y. P(y)) ∧ (∀x. P(x) → C)) → C
theorem excluded_middle: ∀A. A ∨ ¬A
>>> all(th.verify() for th in THEOREMS)
True

```


## Stating and proving a theorem

`Theorem(name, statement, proof)` is a named statement with its proof,
where `proof` is a function from the initial proofstate to a
proofstate without subgoals.  `verify()` runs the proof, checks that
it proves the statement, and raises `ProofError` (a `ValueError`)
otherwise.  A proof must use only the theorems proved before it.

When a proof by `by_steps` fails, the error names the step (`at step
3, rewrite(t_step)`, or `2.1` inside a nested `by_steps`) and shows
the proofstate before it; when it ends with subgoals left, it shows
them (`the proof is not finished; 1 subgoal remains after step 4,
...`).  The error has the attributes `theorem`, `step`, `tactic` and
`proofstate`.  `verify(verbose=True)` prints the proofstate after each
step, which helps to find a proof by hand: write the steps that you
have, and look at what remains.  There, each subgoal (`prem`) is shown
with `⊢` for its arrow, `∀k. t(k) = k**2 ⊢ t(k + 1) = (k + 1)**2`, so
that the premises and the conclusion are seen at once, even when a
premise is itself an implication, and the text can be used as a
pattern (`index="⊢ t(_ + 1) = _"`) or read back by `parse_formula`
(e.g. in `Proof.have`).  `print_proofstate(z, pretty=True)` and
`proofstate_str` show the subgoals so too (`turnstile=False` for `→`),
and `formula_str(g, turnstile=True)` one subgoal; the line `gl`, the
statement, is shown with `→`.

An axiom that SymPy computes to `False` (e.g. `P(0) = 5` for a 2×2
`P(0)`, or a matrix of another shape) is an error, since everything
would follow from it; one that it computes to `True` (e.g.
`det(A * B) = det(A) * det(B)`, which SymPy expands) gives a warning,
since it says nothing.  So does a theorem (not an axiom) that SymPy
computes to `True` (since 0.55.0, whatever the reason), since its proof
shows nothing (since 0.67.0, its `verify()` passes without running
the proof, and `explain()` says so): `∀x. x/x = 1` warns "the
statement is True as SymPy computes it (x/x is 1), ...", naming the terms that lost a variable
and the equations computed to `True` or `False`; `A → A` or `(P(a) ∧
Q(a)) → (Q(a) ∧ P(a))` warns without a reason (SymPy's logic).  The
steps of a `Proof` (`have`, `show`) do not warn, since a step often
repeats an assumption; the theorem of the `Proof` does.

`by_auto(*rules, depth=6, max_nodes=2000, safe=())` makes a proof by
the tactic `auto` (see [logic.md](logic.md)):

  * `rules` are the theorems that `auto` may apply backward, e.g.
    `exI` to prove an `Exists`.
  * `safe` is a list of `(rule, kind)` of elimination rules that are
    applied to assumptions without backtracking.  `SAFE` contains the
    eliminations of `Exists` and `Or` (`exE` and `disjE`); pass
    `safe=SAFE` in most proofs.
  * With `safe`, an assumption `∀x. B` whose `B` a safe rule
    eliminates (e.g. `∀x. ∃y. L(x, y)`) may also be instantiated with
    a new metavariable, keeping the assumption (`allE` of Isabelle),
    and `B` is then eliminated.
  * With `safe`, a rule (a `Theorem`) whose conclusion is an `∃` or an
    `∨`, e.g. `∀e. pos(e) → (∃N. ge(N, 1/e))`, is also used in its
    elimination form `∀e C. pos(e) ∧ (∀N. ge(N, 1/e) → C) → C`
    (named `arch.elim` for a rule `arch`, and proved from it by
    `exE` or `disjE`), so that its conclusion can be used forward
    (`obtain` of Isabelle).  It is not made for a conclusion whose
    predicate is a variable of the rule, such as `∃y. P(y)` of `exI`.
  * With `forward=True`, if the search fails, it is tried again with
    the rules also used forward (`frule` of Isabelle): an assumption
    `P(t)` of the first subgoal instantiates a rule `∀ws. P(ws) ∧ ...
    → Q` whose premise applies the same predicate, and the instance
    of `Q` becomes an assumption (the other premises, new subgoals).
    This unfolds a definition forward when its conclusion does not
    show the variables: with `∀M y. inside(M, y) ↔ [Trace(y.T*M*y) <=
    1]`, `inside(A, sqrt(u)*x)` gives `Trace(u*x.T*A*x) <= 1` (SymPy
    computes the instance), from which `y` cannot be read back.  It is not the
    default, because it makes a failing search slower.
  * An equation is moved across `=` (since 0.54.0): a subgoal `H → A
    = B` with an equation `L = R` among `H` is proved when `A - B =
    c*(L - R)` for a nonzero number `c`, as SymPy's expansion
    (`mat_expand` for matrices) computes, e.g. `x - y = 0 → y = x`,
    `2*x = 2*y + 4 → x - 2 = y` and `X.T*(y - X*bh) = 0 → X.T*X*bh =
    X.T*y` (the normal equations).  Only a number is a multiple: `a*b =
    a*c` does not follow from `b - c = 0` this way (`a` may be 0).  The
    trust is in SymPy, as with `by_cas`; `explain()` shows each such
    step on a line `linear: ...`.
  * `depth` limits the length of a proof, and `max_nodes` the number
    of proofstates explored.  A proof search that fails may take time
    until it reaches the limits.

```python
>>> x, y = symbols("x y")
>>> P = Symbol("P")
>>> g = Implies(Exists(Lambda(x, ForAll(Lambda(y, PredApply(P, x, y))))),
...             ForAll(Lambda(y, Exists(Lambda(x, PredApply(P, x, y))))))
>>> print(formula_str(g))
(∃x. ∀y. P(x, y)) → (∀y. ∃x. P(x, y))
>>> th = Theorem("ex_all_swap", g, by_auto(exI, safe=SAFE))
>>> th.verify()
True

```

The proof found by `auto` can be shown step by step.  Each `prem` is a
subgoal, `gl*` is the goal, and `?x` is a metavariable, which depends
on the bound variables in its arguments.

```python
>>> path = auto(make_proofstate(th.statement), [exI.statement],
...             safe=[(r.statement, i) for r, i in SAFE], trace=True)
>>> for z in path:
...     print("---")
...     print_proofstate(z, pretty=True)
---
prem 0: ∀y. (∃x. ∀y2. P(x, y2)) ⊢ ∃x1. P(x1, y)
gl*: ∀y1. (∃x2. ∀y3. P(x2, y3)) → (∃x3. P(x3, y1))
---
prem 0: ∀x y. (∀y2. P(x, y2)) ⊢ ∃x1. P(x1, y)
gl*: ∀y1. (∃x2. ∀y3. P(x2, y3)) → (∃x3. P(x3, y1))
---
prem 0: ∀x1 y. (∀y2. P(x1, y2)) ⊢ P(?x(x1, y), y)
gl*: ∀y1. (∃x2. ∀y3. P(x2, y3)) → (∃x3. P(x3, y1))
---
gl*: ∀y. (∃x. ∀y1. P(x, y1)) → (∃x1. P(x1, y))

```

### The written form and the normal form

A theorem keeps its statement in two forms.  It is printed as written
(`th.given`; a string is kept in `th.source` and printed as it is,
with the spaces normalized, because SymPy sorts the arguments of
`∧` and `∨`), and proved and used by the tactics in a normal form
(`th.statement`, by `and_implication_normal_form`), where the
premises are collected and the inner `∀` are moved out.  `explain()`
adds a line with the normal form when it is printed differently, so
that you can see what was proved.  Two theorems written differently
may have the same normal form; they are the same statement for the
tactics.

```python
>>> contra = Theorem("contra", "(A → B) → (¬B → ¬A)", by_auto())
>>> contra.verify()
True
>>> print(contra.explain())
theorem contra: (A → B) → (¬B → ¬A)
  normal form: ¬(A ∧ (A → B) ∧ ¬B)
  proof: auto()
  verified: yes

```

Here `¬X` is `X → ⊥` (`parse_formula` writes it so, and `X → ⊥` is
printed as `¬X`).  The premises `A → B`, `¬B` and `A` are collected,
and the normal form `(A ∧ (A → B) ∧ ¬B) → ⊥` is printed as
`¬(A ∧ (A → B) ∧ ¬B)`: "A, A → B and ¬B do not hold together".
`variables()`, `instance()` and `cas()` follow the normal form (with
the names of the outer variables as written), and their results are
printed in the normal form.

```python
>>> t = Theorem("t", "∀x. P(x) → (∀y. Q(y) → P(x))", by_auto())
>>> t
theorem t: ∀x. P(x) → (∀y. Q(y) → P(x))
>>> t.variables()
(x, y)
>>> t.instance(y=Symbol("c"))
instance t[y := c]: ∀c x. (P(x) ∧ Q(c)) → P(x)

```


## Finite models

`auto` failing does not mean that a statement is false.
`find_countermodel(formula, max_size=3)` tries every finite world of
1, 2, ..., `max_size` individuals, giving the free predicates,
propositional letters and constants all their values, and returns the
first `(size, world)` where the formula is false, or `None`.  A
countermodel shows that no proof can be found; `None` shows nothing
(a countermodel may need more individuals).  `holds(formula, world)`
evaluates a formula in a world, where a predicate is given as nested
sequences of 0/1 (a matrix for a binary predicate), a set of tuples
or a function, and `∀` and `∃` become `all` and `any`.

```python
>>> find_countermodel("(∀x. ∃y. L(x, y)) → (∃y. ∀x. L(x, y))")
(2, {'L': ((0, 1), (1, 0))})
>>> L = [[0, 1], [1, 0]]          # 0 likes 1, and 1 likes 0.
>>> holds("∀x. ∃y. L(x, y)", {"L": L}), holds("∃y. ∀x. L(x, y)", {"L": L})
(True, False)
>>> find_countermodel("(∃x. ∀y. ¬L(x, y)) → ¬(∀x. ∃y. L(x, y))") is None
True
>>> Theorem("neg2", "(∃x. ∀y. ¬L(x, y)) → ¬(∀x. ∃y. L(x, y))",
...         by_auto(botE, safe=SAFE)).verify()
True

```

Function symbols (e.g. `m` of `m(a, b)`) are given as functions or
tables too, and `holds(..., domain=...)` takes any individuals, e.g.
matrices; see "Theories and their models".  Predicate variables are
not supported, and the number of worlds grows fast (a binary
predicate has 2**9 tables on 3 individuals, a binary function 3**9);
`max_worlds` (10**6) limits it: a size with more worlds is a
`ValueError`, or with `on_limit="stop"`, the search stops there with a
warning that says the sizes searched ("searched sizes 1 to 2"), and
returns `None`.

A numeral `0`, `1`, ... in an argument or an equation is the individual
of that number (the individuals are `0`, ..., `size - 1`), so
`find_countermodel` starts at the size of the largest numeral + 1, and
distinct numerals are distinct individuals:

```python
>>> find_countermodel("¬((∀x. f(x) = 0) ∧ f(1) = 0)")
(2, {'f': (0, 0)})
>>> find_countermodel("¬((∀x. f(x) = 0) ∧ f(1) = 1)") is None
True

```


## A classical theorem

The drinker paradox ∃x. (D(x) → ∀y. D(y)) needs the classical logic.
The witness of the outer ∃ remains a metavariable, which means that
the domain is not empty, as usual in first-order logic.

```python
>>> D = Symbol("D")
>>> drinker = Theorem("drinker",
...     Exists(Lambda(x, Implies(PredApply(D, x),
...                              ForAll(Lambda(y, PredApply(D, y)))))),
...     by_auto(excluded_middle, exI, botE, ccontr,
...             depth=12, max_nodes=4000, safe=SAFE))
>>> drinker.verify()
True

```

`tests/test_fol.py` proves more theorems (the syllogism, distributions
of ∃ over ∨ and of ∀ over ∧, ¬∃ ↔ ∀¬, De Morgan, Peirce's law, ¬∀ →
∃¬) and checks that non-theorems such as ∀y∃x R(x, y) → ∃x∀y R(x, y)
are rejected.  See also
[examples/first_order_logic.ipynb](../examples/first_order_logic.ipynb).


## Matrices, equations and algebra

The same logic works with matrices.  A theorem about matrices usually
needs some algebra, which the logic does not know; the algebra comes
from SymPy (its automatic evaluation and `by_cas`) and from a
derivation ledger (`Derivation.theorem`, see
[derivation.md](derivation.md)).  A long example, the Loewner order
of matrices, is in
[examples/loewner_order.ipynb](../examples/loewner_order.ipynb).

This logic aims at plausible arguments whose every step is checked,
not at proofs without gaps from first principles as in Lean.  So
introduce axioms freely (definitions, facts about numbers, induction,
cited theorems), state them openly, and never state the claim itself
as an axiom; `explain()` lists the axioms that a theorem rests on.

| Name | Purpose |
|---|---|
| `by_auto(*rules, ..., index=None)` | search a proof backward with the rules (see above); with `index`, of one subgoal |
| `by_rule(th)` | one backward step with `th` (`rule` of Isabelle); it may leave subgoals |
| `by_rewrite(eq, reverse=False, side=None)` | rewrite the conclusion of the first subgoal by an equation theorem; `side` proves its conditions; `at="F(_)"` rewrites inside `F(…)` only, `occurrence="any"` every instance, `asm="G(_)"` a premise |
| `by_rewrite_asm(num=0)` | rewrite by an equation among the premises of the subgoal (e.g. an induction hypothesis, or `"h6"` in a `Proof`), also `∀ws. l = r` |
| `by_cas(func="doit")` | apply a computation of SymPy to the terms of the first subgoal |
| `by_enum(index=None)` | prove `∀a. Contains(a, S) ∧ ... → C` over finite sets `S` by computing every case |
| `by_tauto(index=None)` | prove a propositional tautology, atoms such as `P(x)` and `x > 0` kept whole (`tauto` of Lean); the algebra of sets (see "Sets") |
| `by_use("w", index=0)` | give the witness `w` for the goal `∃x. φ(x)` of a subgoal (`use` of Lean) |
| `by_mem_unfold(index=None)` | read the memberships and inclusions of the sets of ZF by their iff rules (`facts.by_mem_unfold`; see "Sets of ZF") |
| `by_linarith(*facts, index=None)` | prove a linear inequality (or `=`, `∨` of inequalities, `⊥`) from the inequalities among the premises (`linarith` of Lean); `products=True`, `hints=["a - b"]` for some nonlinear ones (`nlinarith`) |
| `by_safe(index=None, cases=False)` | take the subgoals apart by the safe rules and leave the rest (`clarify`/`safe` of Isabelle), e.g. before `by_all(by_linarith())` |
| `by_positivity()`, `by_omega()` | prove `0 < e`, `0 <= e`, `e ≠ 0` from the form of `e` (`positivity`); integer linear arithmetic (`omega`) |
| `by_linear_combination("c*h1 + h2")`, `by_polyrith()` | prove an equation as a combination of equations among the premises (`linear_combination`); find the combination (`polyrith`) |
| `by_field_simp()`, `by_gcongr()` | clear denominators, leaving `b ≠ 0` (`field_simp`; `asm=` for those of a premise); reduce `f(a) <= f(b)` to `a <= b` by monotonicity (`gcongr`) |
| `by_simp(*rules)`, `by_simp_only(*rules)` | rewrite to a fixpoint with equations, conditional ones where their conditions are proved, and the `simp` entries of the fact packs (`simp`, `simp only`); see "Fact packs and simp" |
| `by_induct(rule, var, index=0)` | induction on `var` by an induction axiom `rule`; `joint=[0, 1]` proves `∀k. A ∧ B` by one induction |
| `by_steps(*tactics)` | apply tactics in order |
| `by_repeat(tactic)` | apply a tactic while it works (`repeat` of Lean) |
| `by_focus(tactic, index)`, `by_each(tactic)` | apply a tactic to one subgoal, or to every subgoal where it works |
| `by_case(index, tactic)`, `by_all(tactic, index=None)` | prove one subgoal (by a name such as `"step"`) by a tactic, which must prove it (`case` of Lean); apply a tactic to every subgoal (or every one chosen), which must work on each (`all_goals`; `close=True`: and prove each) |
| `by_name(name, asm)`, `by_rename("x1", "y")` | name a premise; rename a variable of a subgoal |
| `by_name_goal(name, index=0)` | name a subgoal; the name follows the subgoals made of it, and `index="g1"` or `("goal", "g1")` chooses them; `goals=["base", "step"]` of `by_rule`, `by_induct` and `by_have` names the subgoals they make |
| `by_have(formula, by=None)` | add `formula` as a premise of the subgoal, proved from its premises by the tactic `by` (`subgoal_tac` of Isabelle, `have` of Lean); `name="ne"`, `using=["h1"]` |
| `by_cases(formula)` | split a subgoal into the cases of `formula` and its negation (`by_cases` of Lean), e.g. `by_cases("[t <= a]")` into `t <= a` and `a < t`; `name="h"`, `goals=["le", "gt"]` |
| `by_subst("z = u")` | eliminate the variable `z` by an equation among the premises (`subst` of Lean) |
| `index="G(_) → _ = _"` | (every tactic) choose the subgoal by a pattern; `["G(_)", -1]` is the last that matches; `at=` and `asm=` take the same forms |
| `th.instance(x=t, ...)` | the instance of `th` at `x := t`; `given={axiom: tactic or theorem}` discharges the hypotheses that remain (of a discharged theorem, or the premises: `given={0: ...}`) and replaces axioms (as `cut`); one tactic or theorem without a key is tried on all |
| `th.cas(func="doit")` | `th` with its terms computed by SymPy |
| `d.theorem(name)` | the derived fact `name` of a `Derivation` `d` as a theorem |
| `Proof(name, statement)` | a structured proof in forward style: `have(...)`, then `show(...)` |
| `th.dependencies()`, `th.explain()` | what `th` rests on |
| `th.discharge(axioms, over)` | `∀over. axioms → th`, to be instantiated with `Lambda` (see "Theories and their models") |

### Formulas about matrices

`parse_formula` (and `Theorem`) take `symbols`, a dict from names to
objects.  A bound variable whose name is in `symbols` is that object,
so `∀M. ...` binds a `MatrixSymbol` `M`.  Put the dimensions (here
`n`) in `symbols` too, for terms such as `ZeroMatrix(n, n)`.  `s = t`
is the equation `Eq(s, t)`.  `M = 0` (or `0 = M`) of a matrix `M` is
`M = ZeroMatrix` of its shape; another equation of a matrix and a
scalar, or of matrices of different shapes, is an error, since SymPy
would make it `False` (and a premise `False` makes a statement `True`
whatever it concludes).  A `Theorem` whose statement SymPy computes to
`True` warns (above), e.g. because an equation in it became `True` or
`False`.

An explicit matrix such as `Matrix([[1, 1], [0, 1]])` may appear in a
formula, in a string (`"∀k. P(k) = Matrix([[1, k], [0, 1]])"`, `eye(2)`,
or a name given in `symbols`, `{"U": Matrix([[1, 1], [0, 1]])}`) or
built with SymPy (`Eq(P(k + 1), P(k) * U)`).  SymPy computes with it
at once: after a rewrite,
`Matrix([[1, k], [0, 1]]) * U` is `Matrix([[1, k + 1], [0, 1]])`, and
an equation of two explicit matrices with the same entries is `True`.
Recipe 6 of [ai_guide.md](ai_guide.md) proves `P(k) = U**k` and
Cassini's identity by the determinant this way.  In a string, `det(A)`
is SymPy's `det`, which computes: `det(A * B) = det(A) * det(B)` is
`True` for 2×2 `MatrixSymbol`s.  Write `Determinant(A)` to keep the
form (as an axiom to rewrite with, say).

Importing `sympy_matrix_tools.fol` applies
`fix_Basic_MatrixSymbol_about_dummy()` (see [fixes.md](fixes.md)),
because SymPy's canonical forms break formulas that bind matrices.

```python
>>> n = Symbol("n", integer=True, positive=True)
>>> S = {"n": n}
>>> S.update({k: MatrixSymbol(k, n, n) for k in ["A", "B", "M", "N", "P"]})
>>> S.update({k: MatrixSymbol(k, n, 1) for k in ["x"]})
>>> S.update({k: MatrixSymbol(k, 1, 1) for k in ["a", "b"]})
>>> A, B, M, N, P, x = [S[k] for k in ["A", "B", "M", "N", "P", "x"]]

>>> nonneg_add = Theorem("nonneg_add",
...                      "∀a b. nonneg(a) ∧ nonneg(b) → nonneg(a + b)",
...                      axiom=True, symbols=S)
>>> psd_def = Theorem("psd_def", "∀M. psd(M) ↔ (∀x. nonneg(x.T*M*x))",
...                   axiom=True, symbols=S)
>>> psd_def.statement.arguments[0].signature == (M,)
True

```

Here `nonneg(a)` means a ≥ 0 for a 1×1 matrix `a` (a quadratic form
`x.T*M*x` is a 1×1 matrix in SymPy), and `psd(M)` means that `M` is
positive semidefinite.  (The inequality can be written too, about
the only entry of the 1×1 matrix: `"∀M. psd(M) ↔ (∀x.
[Trace(x.T*M*x) >= 0])"`.  The predicate is kept here because
`nonneg_add` is about 1×1 matrices; for inequalities, the axioms
about numbers would be about such entries.)  These are axioms of our own, not part of the
library.  A theorem whose conclusion is `↔` (or `∧`) is used by the
tactics as its parts, i.e. in both directions.

After each step, `MatMul`, `MatAdd` and `Transpose` are evaluated as
their operators do: `(P*x).T*M*(P*x)` is `x.T*P.T*M*P*x`, `x.T*0*x` is
`0` and `(B - A) + A` is `B`.  This automatic evaluation of SymPy is
part of the trusted base.

### Tactics

A tactic is a function from a proofstate to a proofstate (or `None` if
it fails); the proof of a `Theorem` is a tactic.  A tactic records the
theorems that it uses.  A step that turns a subgoal into `False` (e.g.
rewriting `s(0) = 1` by `s(0) = 0`) fails, and `verify()` says so:
SymPy would turn the whole proofstate into `True`, which is not a
proof but the sign that the subgoal is false.

  * The subgoal is chosen by `index`: a number (from 0; a negative
    one counts from the end, as in Python), a pattern of the subgoal
    in the logical notation, e.g. `index="G(_) ⊢ _ = inv(_)"` (`⊢`, or
    `|-`, is the arrow of the subgoal; `"⊢ _ = inv(_)"` is about its
    conclusion alone, and with no `⊢` a pattern is about the conclusion
    or a premise), or a
    condition on its form, such as `("concl", Equality)` for the
    subgoal whose conclusion contains an equation; a list
    `["⊢ G(_)", -1]` is the last subgoal that matches (see "Choosing
    subgoals" below).  The order of the subgoals is that of SymPy's
    normal form, so a pattern is often steadier than a number.
  * `by_rule(th, index=0)` resolves the subgoal of the index with `th`
    backward, like `rule` of Isabelle.
  * `by_rewrite(eq, index=0, reverse=False, num=0, occurrence=None)`
    rewrites the conclusion of the subgoal by `eq`, a theorem
    `∀ws. C → l = r`: the first subterm that is an instance of `l` is
    replaced by the instance of `r` (with `reverse=True`, `r` by `l`),
    and the conditions `C` become subgoals.  All its occurrences are
    replaced, or only those numbered by `occurrence` (a number from
    0 in preorder, or a list; `rewrite at n` of Coq); see `at=` below
    for `occurrence="any"`.  The step is an instance of the substitution of
    equals, `s = t ∧ P(t) → P(s)`.  (`logic_tools.rewrite_goal`.)
    Indices with offsets unify by their numeric constants: `F(?k + 2)`
    matches `F(k + 3)` with `?k := k + 1` and `F(2)` with `?k := 0`.
    A pattern variable keeps the assumptions of its variable: if `k`
    is `nonnegative=True`, `F(1)` does not match (`?k := -1`), nor
    does a symbol that SymPy does not know to be nonnegative.
  * `at=` of `by_rewrite` and `by_rewrite_asm` is the region to
    rewrite in: the subterms that match a pattern, with `_` for any
    term, e.g. `at="F(_)"` (`rewrite [in F _]` of SSReflect), or the
    n-th of them, `at=["F(_)", 1]` (chosen as the subgoals by
    `index`); the rewrite is inside them (they included), and nowhere
    else.  The pattern may also be of a formula, as in `index`: the
    subformulas of that form, e.g. `at="P(_)"` (inside `P(…)`),
    `at="P(_) → _"` or `at="_ = e"`.  `at=("in", outer, inner)` is
    the regions of `inner` inside those of `outer` (`[X in P _]` of
    SSReflect), each given in these ways and counted there:
    `at=("in", "Q(_)", ["m(_, _)", 1])` is the second `m(…, …)` inside
    `Q(…)`.  (A list is "and", of one place: `["P(_) → _", "m(_, _)"]`
    is a place that is both, so nothing.)
    `occurrence` says what is rewritten there (and without `at=`, in
    the whole conclusion or premise):
      - `"one"` (the default): the first instance of `l` (in
        preorder) and all its occurrences, as `rw` of Lean;
      - a number or a list: those occurrences of the first instance;
      - `"any"`: every subterm that is an instance of `l`, each by its
        own instance of the equation, from the inside out;
      - `"all"`: the same, but every such subterm and every region
        must be rewritten.
    A failure says why in `verify()`.  Write `at="F(k + 2)"` for the
    term itself; `_` unifies with offsets, so `F(_ + 2)` finds
    `F(k + 3)` too.
  * A product of consecutive factors inside a matrix product is
    rewritten too, though SymPy flattens it: `x.T*M*y` in
    `2*x.T*M*y` (`MatMul(2, x.T, M, y)`), and `(x.T - y.T)*M*(x - y)`
    in `-(x.T - y.T)*M*(x - y)`, which SymPy makes
    `(-x.T + y.T)*M*(x - y)`.  This is tried when no subterm matches,
    with the default `occurrence` (not with `at=`, `"any"` or
    `"all"`).  A matrix metavariable takes only matrices of its
    shape: `?M` of `∀M. M*y = y` (n×n) does not take `x.T*M` (1×n).
    Inside the regions of `at=`, it is tried in the same way.
  * Patterns (of `at=`, `index` and `asm=`) work with matrices: `_`
    and `?x` are read as scalars, and also as matrices of any shape,
    so `Trace(_)`, `X.T*_` and `Trace(…(X.T*_))` find matrix terms,
    and `…()` may be a factor of a product: `X.T*(…(bh))` is `X.T`
    times a factor that contains `bh`.
    A product in a pattern also matches consecutive factors of a
    longer product (`X.T*_` matches `b.T*X.T*(y - X*bh)`, as the
    product that contains them), with one factor for each `_`.  E.g.
    `by_rewrite_asm(0, at="…(X.T*_)")` rewrites by `X.T*(y - X*bh) =
    0` where a product with `X.T` is.
  * `asm=` of `by_rewrite` and `by_rewrite_asm` rewrites a premise of
    the subgoal instead of its conclusion (`rw ... at h` of Lean): its
    number, a pattern of it (`asm="G(m(_, _))"`), the formula, or in a
    `Proof` the name of a fact (`asm="h1"`).  The conditions stay
    under the original premises.  When `by_rewrite` fails on the
    conclusion but applies to a premise (or to another subgoal), the
    error says so (`... but to its premise out(x, x1) > 0; rewrite it
    with asm=2`).  With `by_rewrite_asm`, the equation
    is another premise, and `num` counts the equations among the
    others.
  * `by_rewrite_asm(num=0, index=0, reverse=False, occurrence=None)`
    rewrites the same way by the `num`-th equation among the premises
    of the subgoal.  The premise may be quantified or conditional,
    `∀ws. C → l = r` (e.g. an axiom assumed in the statement); then
    it rewrites as `by_rewrite` does, and the conditions become
    subgoals.  The premises are numbered in the order of the normal
    form, so `num` may also be the premise itself: a formula, or in a
    `Proof` the name of a fact such as `"h6"`.
    (`logic_tools.rewrite_goal_by_assumption`.)
  * `side=` of `by_rewrite` and `by_rewrite_asm` is a tactic (e.g.
    `by_auto(clos)`) that tries to prove each condition `C` on the
    spot; the conditions come before the rewritten subgoal, so it
    would otherwise be the last one.  `by_auto(..., index=i)` proves
    the subgoal `i` alone and leaves the others.
  * `by_enum(index=None)` proves a subgoal `∀vs. Contains(v, S) ∧ ...
    → C`, where each variable has a premise `Contains(v, S)` with a
    finite `S` (`FiniteSet`, `Range`), by computing it for every
    element (see "Finite models" below).  `⊥` is false there, so
    `¬(x1 = x2)` (which is `x1 = x2 → ⊥`) works as `Ne(x1, x2)`.  A
    function given by an axiom `∀x1 x2. out(x1, x2) = ...` is
    rewritten first, in the conclusions and in the premises:
    `by_steps(by_each(by_rewrite(out_def)), by_rewrite(out_def,
    asm="[out(_, _) > 0]"), by_enum())` (a `↔` splits into two
    subgoals, one with `out` in a premise); or give `out` as a
    `Lambda` in `symbols`.
  * `by_linarith(*facts, index=None, products=False, hints=())`
    proves a subgoal by linear arithmetic (`linarith` of Lean; see
    "Linear arithmetic" below).
  * `by_cas(func="doit", index=0, asm=None)` applies a computation of
    SymPy (a function or a method name such as `"expand"`) to the
    terms in the conclusion of the subgoal; with `asm=`, to a premise
    instead (as `asm=` of `by_rewrite`: its number, a pattern such as
    `asm="[_ >= 0]"`, or in a `Proof` the name of a fact).  It fails
    if nothing changes.  (`logic_tools.cas_goal`.)  `by_cas("entry")`
    turns the trace of a 1×1 matrix into its only entry, computed
    (`X[0, 0].doit()`, `logic_tools.trace_entry`): with unit vectors
    `e = Lambda(p, FunctionMatrix(n, 1, Lambda((k, l), KroneckerDelta(k,
    p))))` in `symbols`, `Trace(e(i).T*M*e(j))` becomes `M[i, j]` (as a
    `Piecewise` on the range of `i` and `j`).  SymPy's `doit` does not
    do this for a product.  `by_cas("block_collapse")` computes
    products of block matrices (`BlockMatrix`), also of symbolic
    sizes (see "Induction on the size of matrices").
  * `by_induct(rule, var, index=0)` is induction on the bound
    variable named `var` of the subgoal, like `induct` of Isabelle.
    `rule` is an induction axiom with one predicate variable, e.g.
    `∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)`; the
    predicate is instantiated with `Lambda(var, goal)`, and the base
    case and the step remain as subgoals.  `index` chooses the subgoal
    as in the other tactics.  With `joint=[0, 1]` (a list of subgoals,
    each chosen as by `index`), the subgoals are proved by one
    induction on their conjunction:
    the proofstate splits `∀k. A(k) ∧ B(k)` into two subgoals, and a
    loop invariant such as `f(k) = F(k) ∧ g(k) = F(k + 1)` needs both
    in the hypothesis of each step.  See Recipe 6 of
    [ai_guide.md](ai_guide.md).
  * `by_steps(*tactics)` applies the tactics in order; the last one
    must solve all the subgoals.
  * `by_repeat(tactic, max=100)` applies a tactic again and again while
    it works (`repeat` of Lean); it fails if it does not work once,
    and stops at a proofstate seen before (e.g. after a
    commutativity).  `by_repeat(by_rewrite(eq))` rewrites the instances
    one at a time, the first one each time.
  * `by_focus(tactic, index=0)` applies a tactic to one subgoal alone
    (`on_goal` of Lean); the subgoals that it leaves take its place.
    `by_each(tactic, index=None)` applies it to every subgoal (that
    matches `index`) where it works (`any_goals` of Lean), and fails
    if it works nowhere.
  * `by_have(formula, by=None, index=0, symbols=None)` adds a fact
    in the middle of a proof (since 0.56.0; `subgoal_tac` of Isabelle,
    `have` of Lean): the subgoal `∀xs. H → C` becomes `∀xs. H ∧
    formula → C`, and `∀xs. H → formula` is proved by the tactic `by`
    at once, or, without `by`, is a new subgoal before it (prove it
    by `by_focus(..., 0)`).  In a string, the names of the variables
    of the subgoal (`x1`, or `x` for the only `x...`) are those
    variables, and the `symbols` of the `Theorem` (or `Proof`) are
    known.  It is the `have` of a `Proof` inside one `Theorem`.
    `name="ne"` names the new premise for the later steps
    (`by_rewrite_asm("ne")`), and `using=["h1"]` proves it from those
    premises only (names, numbers or patterns, as `asm=`).  To add a
    fact to one subgoal of several, choose it by `index=` (a number or
    a pattern); `by_each(by_have(...))` adds it to every subgoal where
    it is proved, with the same name in each.
  * `by_cases(formula, name=None, index=0, goals=None)` (since 0.79.0)
    splits the subgoal `∀xs. H → C` into `∀xs. H ∧ formula → C` and
    `∀xs. H ∧ ¬formula → C`, by the law of excluded middle (`by_cases`
    of Lean).  For a relation of numbers the other case is written
    with `<` or `<=`, as the order is linear: `by_cases("[t <= a]")`
    gives `t <= a` and `a < t` (`rcases le_or_gt t a`).  `name="h"`
    names the new premise in both cases (`name=["h1", "h2"]` one for
    each), and `goals=["le", "gt"]` the two subgoals.  (`by_have("[t <=
    a] ∨ [a < t]")` does not help: SymPy computes that `∨` to True, so
    no premise is added, and a warning says so.)

    ```python
    >>> from sympy_matrix_tools.fol import by_cases, by_subst
    >>> R = {v: symbols(v, real=True) for v in "agStuyz"}
    >>> th = Theorem("iff", "([g <= S] → y = 1) ∧ ([S < g] → y = 0) → "
    ...              "(y = 1 ↔ [g <= S])", by_steps(by_cases("[g <= S]"),
    ...              by_safe(cases=True), by_all(by_linarith())), symbols=R)
    >>> th.verify()
    True

    ```
  * `by_subst(eq, index=0)` (since 0.79.0) replaces a variable by the
    other side of an equation among the premises in the whole subgoal,
    and drops the equation (`subst` of Lean).  `eq` is the equation,
    its name, its number or a pattern; the variable must not occur in
    the other side.

    ```python
    >>> Theorem("s", "z = u ∧ [S*z < g] → [S*u < g]",
    ...         by_steps(by_subst("z = u"), by_auto()), symbols=R).verify()
    True

    ```
  * The premises of a `Theorem` are named `h1`, `h2`, ... in the order
    written (since 0.57.0), or by `assume=[...]`, as in a `Proof`
    (`th.premise_names()` shows them).  A name works where a premise is
    chosen: `by_rewrite_asm("h1")`, `asm="h2"` (of `by_rewrite`,
    `by_rewrite_asm` and `by_cas`), `using=` of `by_have`, and
    `by_auto("h1")` (which checks the name; the premises are there
    anyway).  A name finds the premise of the subgoal up to the
    variables renamed in the subgoal (`x` as `x1`); a premise that a
    step rewrote is no longer found by its name.
  * `by_name(name, asm, index=0)` (since 0.58.0) names a premise of the
    subgoal, chosen as `asm=` (a number, a pattern such as `"_ - _ =
    0"`, a formula or a name), and changes nothing else.
    `by_each(by_name("d", "_ - _ = 0"))` names that premise in every
    subgoal that has one; then `by_each(by_have("x = y", by_auto(),
    using=["d"], name="e"))` derives a fact from it in each.  (A step
    that only names, such as `by_have` of a premise, works in
    `by_each` and `by_focus` although the proofstate stays the same.)
  * `by_rename("x1", "y", index=0)` (or a dict, `by_rename({"x": "a",
    "y": "b"})`) renames variables of a subgoal (`rename_tac` of
    Isabelle); `x` is the only variable `x`, `x1`, ...  The variables of
    a proofstate have distinct names, so a name used already gets a
    number (`y1`, `y2`, ...), and the numbers may change when other
    subgoals change; the names of premises still find them.  The
    shapes of matrices follow a renamed size (`M` of `k + 1` by `k +
    1`).
  * `by_name_goal(name, index=0)` (since 0.59.0) names the subgoal of
    the index, as the tags of the goals of Lean or the case names of
    Isabelle, and changes nothing else.  The name follows the subgoal:
    the subgoals that a later step makes of it (a rule, a rewrite,
    `by_have`, a step in `by_focus` or `by_each`, ...) are named so
    too, and a subgoal that changes because a step instantiated a
    metavariable in it keeps its names.  `index="g1"` (a name of
    subgoals comes before a pattern) or `index=("goal", "g1")` chooses
    the first subgoal named `g1`, `["g1", -1]` the last, and
    `by_each(tactic, "g1")` all of them.  `goal_names(z)` gives the
    numbers of the subgoals of a proofstate `z` that each name
    chooses, and `verify(verbose=True)` shows them after each step.
    The proofstate carries no names: each step records which subgoals
    replaced which, and a subgoal is found up to the names of its
    bound variables.  A step that changes several subgoals at once
    with nothing to tell which came from which (e.g. `by_cas` on all
    of them) loses the names of those subgoals; then a tactic that
    uses the name fails with "no subgoal is named g1 now".

    A name given again (since 0.62.0) replaces the subgoals it named
    before, as a name of subgoals is only a mark of where the proof
    looks now: to keep the old ones, give the new ones another name
    (or name the old ones again by another name first).  One
    `by_name_goal`, the `goals=` of one step, and all the naming done
    in one `by_each` or `by_all` are each one definition, so that
    `by_each(by_name_goal("s"), "G(_)")` names every subgoal of that
    form, and `goals=["s", "s"]` names both.

    ```python
    >>> ax = Theorem("ax", "∀a. P(a) ∧ Q(a) → N(a)", axiom=True)
    >>> pq = Theorem("pq", "∀a. R(a) → P(a) ∧ Q(a)", axiom=True)
    >>> th = Theorem("t", "∀x. R(x) → N(x) ∧ (R(x) ∨ S(x))", by_steps(
    ...     by_name_goal("g", "⊢ N(_)"),
    ...     by_rule(ax, index="g"),            # g: ⊢ P(x) and ⊢ Q(x)
    ...     by_each(by_auto(pq), "g"),
    ...     by_auto(disjI1)))
    >>> th.verify()
    True

    ```
  * `goals=` of `by_rule`, `by_induct` and `by_have` (since 0.60.0)
    names the subgoals that the step makes, as `by_name_goal` would.
    For `by_rule(th, goals=[...])` and `by_induct(rule, var,
    goals=[...])` the names are those of the premises of the rule, in
    the order written: `by_induct(nat_induct, "k", goals=["base",
    "step"])` for `∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) →
    Phi(k)`, and `by_rule(tr, goals=["ab", "bc"])` for `∀a b c. L(a, b)
    ∧ L(b, c) → L(a, c)`.  A premise that the normal form splits (the
    base case `A(0) ∧ B(0)` of `joint=`) names all its parts; `None`
    names none, and a shorter list names the first premises.  For
    `by_have(formula, goals=[a, b])`, `a` is the subgoal `∀xs. H →
    formula` (without `by`; give `None` with `by`) and `b` the main
    subgoal `∀xs. H ∧ formula → C` (`name=` is the name of the premise
    `formula`, not of a subgoal).  No step names a subgoal unless
    asked.  A name chooses also the subgoals that come from its
    subgoals: after `by_induct(..., index="step", goals=["base2",
    "step2"])`, `"step"` chooses those of `base2` and `step2` too, so
    give distinct names to the cases of an induction inside another
    (or the same names `goals=["base", "step"]`, which then replace
    the outer ones).

    ```python
    >>> th = Theorem("t", "∀x. R(x) → N(x)", by_steps(
    ...     by_have("P(x) ∧ Q(x)", goals=["pq", "main"]),
    ...     by_rule(ax, index="main", goals=["p", "q"]),
    ...     by_auto(index="q"), by_auto(index="p"),
    ...     by_each(by_auto(pq), "pq")))
    >>> th.verify()
    True

    ```
  * `by_case(index, tactic, rename=None)` (since 0.61.0) is `case` of
    Lean: the tactic works on the subgoal chosen by `index`, usually a
    name (`by_case("step", by_steps(...))`), and must prove it; if
    subgoals remain, the step fails and says which.  (`by_focus`
    leaves them in place.)  `rename={"k1": "n"}` renames variables of
    the subgoal first, as `by_rename` (as `case succ n ih` of Lean).
  * `by_all(tactic, index=None, close=False)` (since 0.61.0) is
    `all_goals` of Lean: the tactic works on every subgoal (or every
    one chosen by `index`, e.g. a name), and must work on each; the
    step fails on the first where it does not, with its number before
    the step.  With `close=True` it must also prove each (`all_goals
    (tac; done)`).  `by_each` is `any_goals`: it applies the tactic
    only where it works.

    ```python
    >>> th = Theorem("t", "∀x. R(x) → N(x) ∧ (R(x) ∨ S(x))", by_steps(
    ...     by_rule(ax, index="⊢ N(_)", goals=["p", "q"]),
    ...     by_case("p", by_auto(pq)),
    ...     by_all(by_auto(pq, disjI1), close=True)))
    >>> th.verify()
    True

    ```

The steps can be run by hand to see the proofstates.  Here the
algebra x.T*(M + N)*x = x.T*M*x + x.T*N*x is assumed as an axiom; the
next section derives it in a ledger instead.

```python
>>> quad_add_ax = Theorem("quad_add_ax",
...     "∀M N x. x.T*(M + N)*x = x.T*M*x + x.T*N*x", axiom=True, symbols=S)
>>> psd_unfold = Theorem("psd_unfold", "∀M x. psd(M) → nonneg(x.T*M*x)",
...                      by_auto(psd_def), symbols=S)
>>> z = make_proofstate(parse_formula("∀M N. psd(M) ∧ psd(N) → psd(M + N)",
...                                   symbols=S))
>>> z = by_rule(psd_def)(z)
>>> print_proofstate(z, pretty=True)
prem 0: ∀M N x. psd(M) ∧ psd(N) ⊢ nonneg(x.T*(M + N)*x)
gl*: ∀M1 N1. (psd(M1) ∧ psd(N1)) → psd(M1 + N1)
>>> z = by_rewrite(quad_add_ax)(z)
>>> print_proofstate(z, pretty=True)
prem 0: ∀M N x. psd(M) ∧ psd(N) ⊢ nonneg(x.T*M*x + x.T*N*x)
gl*: ∀M1 N1. (psd(M1) ∧ psd(N1)) → psd(M1 + N1)
>>> z = by_auto(nonneg_add, psd_unfold)(z)
>>> print_proofstate(z, pretty=True)
gl*: ∀M N. (psd(M) ∧ psd(N)) → psd(M + N)

```

### Variables of a kind: natural numbers

smt has no types, but a variable may have assumptions of SymPy, and a
theorem about `n = Symbol("n", integer=True, nonnegative=True)` is
about the natural numbers only.  Since 0.75.0 (it was not checked
well before, and induction could prove a false statement about real
numbers), its variable takes only a term that is known to have the
same sign and to be an integer, in one of two ways:

  * by assumptions: the variable of the goal is also declared
    `integer=True, nonnegative=True`;
  * by a premise of the subgoal: `x ∈ S.Naturals0` (or `S.Naturals`,
    `S.Integers`, `Range(a, b)`, `{0, 1}`; also as `mem` of the sets
    of ZF), or `[x > 0]`, `[x >= 0]` for the sign.  Then `x` may be a
    plain or a real symbol, and `x + 1` is a natural number too.

```python
>>> from sympy import Symbol
>>> from sympy_matrix_tools.fol import Theorem, by_auto, by_induct, by_steps
>>> from sympy_matrix_tools.facts import nats
>>> R = {"x": Symbol("x", real=True)}
>>> Theorem("on_nat", "P(0) ∧ (∀x. P(x) → P(x + 1)) → "
...         "(∀x. x ∈ S.Naturals0 → P(x))",
...         by_steps(by_induct(nats.nat_induct, "x"), by_auto()),
...         symbols=R).verify()
True
>>> Theorem("on_reals", "P(0) ∧ (∀x. P(x) → P(x + 1)) → (∀x. P(x))",
...         by_steps(by_induct(nats.nat_induct, "x"), by_auto()),
...         symbols=R).verify()  # doctest: +IGNORE_EXCEPTION_DETAIL
Traceback (most recent call last):
ProofError: on_reals: the proof failed at step 1

```

This holds for every step that uses a theorem or a `∀` premise.  `∃n.
P(n)` of the natural numbers is not `∃x. P(x)`: a witness must be a
natural number, and one taken out of a premise is.  `th.instance(n=x)`
gives `∀x. x ∈ S.Naturals0 → P(x)` when `x` is not known to be one.
That a term is real is not asked for, only that it is not known to be
otherwise (`Trace(x.T*A*x)`, `f(x)`); a rewriting rule outside `∀` is
stricter there.  An induction axiom of your own needs the assumptions
on its variable as well: written with a plain `k`, it claims induction
for every number.

### Linear arithmetic

`by_linarith()` (since 0.63.0) proves a subgoal whose premises
contain inequalities and equations `a < b`, `a <= b`, `a = b`, ...
when they contradict the negation of its conclusion, as `linarith`
of Lean.  The conclusion may be an inequality, an equation (proved as
`<=` and `>=`), a disjunction of inequalities, or `⊥`.  It searches
for rational multipliers `l_i` of the relations `e_i > 0`, `e_i >= 0`,
`e_i = 0` (a Farkas certificate) whose sum `Σ l_i*e_i` is a negative
constant, or 0 with a strict one; then it checks the sum by SymPy's
`expand`.  Only that check is trusted, and `explain()` shows the
certificate.  Terms that are not linear (`x*y`, `1/x`, `exp(t)`,
`Trace(A)`) are atoms, and their assumptions in SymPy are used (`x >
0` for `Symbol("x", positive=True)`, `exp(t) > 0` for a real `t`); with
`products=True`, the signs of the symbols are factors of the products
too (`a/t <= L` gives `a <= t*L` for a positive `t`).  Terms equal up
to the names of their bound variables are one atom
(`Sum(f(i), (i, 1, n))` and `Sum(f(j), (j, 1, n))`).

```python
>>> from sympy import symbols
>>> from sympy_matrix_tools.fol import Theorem, by_linarith
>>> w1, w2 = symbols("w1 w2")
>>> W = {"w1": w1, "w2": w2}
>>> mid = Theorem("mid", "[w1 + w2 > 0] → [w1 > 9*w1/20 + 9*w2/20] ∨ "
...               "[w2 > 9*w1/20 + 9*w2/20]", by_linarith(), symbols=W)
>>> mid.verify()
True
>>> print(mid.explain())  # doctest: +NORMALIZE_WHITESPACE
theorem mid: [w1 + w2 > 0] → [w1 > 9*w1/20 + 9*w2/20] ∨ [w2 > 9*w1/20 + 9*w2/20]
  proof: linarith()
    linarith: w1 + w2 > 0 ⊢ w1 > 9*w1/20 + 9*w2/20 ∨ w2 > 9*w1/20 + 9*w2/20, as 11/200·(w1 + w2 > 0) + 11/20·(w1 <= 9*w1/20 + 9*w2/20 [negated conclusion]) + 11/20·(w2 <= 9*w1/20 + 9*w2/20 [negated conclusion]): the sum of the sides expands to 0, but the strict ones make it > 0 (Farkas certificate, checked by SymPy's expansion)
  verified: yes
>>> Theorem("eq", "∀x y. x + y = 3 ∧ x - y = 1 → x = 2",
...         by_linarith()).verify()
True

```

  * `facts` are theorems made of relations.  A relation `R` (or a
    conjunction) is added to the premises; `P1 ∧ ... → R` adds `R`
    when each `P_i` is first proved by linear arithmetic, and
    `explain()` shows those proofs too.  Give a theorem with
    variables as an instance at the terms of the subgoal, with
    `over=[]` so that their symbols stay free (otherwise `instance`
    binds them again):
    `by_linarith(exp_le.instance(a=t, b=u, over=[]))` with `exp_le:
    ∀a b. [a <= b] → [exp(a) <= exp(b)]`.
  * `products=True` also uses the products of every two premises
    (and the negated conclusion), and `hints=["a - b"]` the squares
    `(a - b)**2 >= 0`; this is a degree-2 Positivstellensatz
    certificate, `nlinarith` of Lean.  `∀a b. [a > 0] ∧ [b > 0] →
    [a*b > 0]` and `∀a b. [b > 0] ∧ [b > a] → [a/b < 1]` need
    `products=True`; `[a*b <= (a**2 + b**2)/2]` needs `hints=["a -
    b"]`.  A product is cancelled by SymPy's `cancel` when that makes
    it a polynomial, so that a division in a premise works too:
    `∀u x y. [x < u] ∧ [(u - y)/(u - x) < 1] → [x < y]` (`div_lt_one`
    of Lean) by `products=True`, from `(u - x)*(1 - (u - y)/(u - x))
    = y - x` (since 0.63.1).  The equations are also multiplied by the
    terms that make a product of the other relations out of them, `S`
    for `z = u` and `S*z < g` (since 0.79.0).
  * The terms of the relations are taken as real numbers, as in an
    ordered field (`Real` of Lean).  A hint `t` gives `t**2 >= 0`
    for any symbols in it.
  * `inst=True` (since 0.74.0) also uses the premises `∀ws. H1 ∧ ...
    → Q` and `H → Q`, and facts with variables, at the terms of the
    subgoal: the applied terms of the rule (`T(u)`, `T(v)`) are
    matched with those of the subgoal (`T(x)`, `T(a)`), and `Q` is
    added when each `H_i` is a premise or follows by linear
    arithmetic; `Q` may bring new terms, for three rounds.
    `inst=["x", "2*a"]` gives more terms to try, for a variable that
    no applied term shows.  `explain()` shows the instances used.  A
    variable takes only the terms known to have its sign and to be an
    integer if it is (`integer=True`, `positive=True`); that a term is
    real is taken for granted, as for all terms here.  If nothing
    else is found, the negated conclusion is used for the `H_i` too:
    `y = 1 ∧ ([S < g] → y = 0) → [g <= S]` (since 0.79.0).  It finds the
    usual instances, not all of them; give one by `by_have`
    otherwise.
  * It does not split cases (a premise `A ∨ B`); use
    `by_steps(by_safe(cases=True), by_all(by_linarith()))`, and
    `by_cases("[t <= a]")` for the two cases of a relation.

`by_auto(*rules, arith=True)` (since 0.74.0) is `by_auto` that removes,
at each step of its search, the subgoals that `by_linarith(inst=True)`
proves with the rules (as `grind` of Lean, or `auto` of Isabelle with
its arithmetic):

```python
>>> from sympy_matrix_tools.fol import by_auto, by_all, by_safe, by_steps
>>> R = {v: symbols(v, real=True) for v in "abtuvwx"}
>>> trap = Theorem("trap", "(∀u v. [u <= v] → [T(u) <= T(v)]) ∧ "
...                "[T(a) <= a] ∧ [x <= a] → [T(x) <= a]",
...                by_auto(arith=True), symbols=R)
>>> trap.verify()
True
>>> print(trap.explain().splitlines()[2].strip())
instance: T(x) <= T(a), by ∀u v. u <= v → T(u) <= T(v) at u := x, v := a
>>> Theorem("below", "∀F G t a. (∀s. [G(s) <= F(s)]) → [G(t) + a <= "
...         "F(t) + a]", by_linarith(inst=True), symbols=R).verify()
True

```

`by_safe()` (since 0.74.0) goes as far as the safe rules go and leaves
the rest as subgoals: `∧` and `↔` of the conclusion are split, the
witness of an `∃` among the premises becomes a variable, and a premise
`A → B` with `A` among the premises becomes `B`.  (`→` and `∀` of the
conclusion and `∧` of the premises are taken apart by every step.)
`cases=True` splits the premises `A ∨ B` too.  No `∀` is instantiated
and no witness is chosen, so nothing is lost.  It does not fail when
there is nothing to do.  When `by_auto` fails, its message shows what
these steps leave.

```python
>>> Theorem("safe", "(∃w. w = x + 1 ∧ [w > 3]) → [x > 2] ∧ [x > 1]",
...         by_steps(by_safe(), by_all(by_linarith())),
...         symbols=R).verify()
True

```

### Arithmetic tactics

Since 0.64.0, more tactics of Lean for arithmetic are in fol (the module
`fol_arith`).  Each searches without being trusted where it can and
checks with SymPy what it found; `explain()` shows what each step
rests on.  Terms are real numbers, as for `by_linarith`.

| Tactic | Lean | What it proves | What is trusted |
|---|---|---|---|
| `by_positivity()` | `positivity` | `0 < e`, `0 <= e` (also `a < b` as `0 < b - a`), `e ≠ 0` | the signs of sums, products, powers, `exp`, `Abs`, numbers, assumptions |
| `by_linear_combination(expr)` | `linear_combination` | an equation `lhs - rhs = expr`, where the names in `expr` stand for `L - R` of equations among the premises | `expand` (or `cancel`) |
| `by_polyrith()` | `polyrith` | the same, with `expr` found (polynomial coefficients up to `max_degree=2`) | the same |
| `by_field_simp()` | `field_simp` | the conclusion without denominators; `b ≠ 0` remains as a subgoal unless positivity proves it | `together`, `expand` |
| `by_gcongr()` | `gcongr` | `f(a) <= f(b)` from `a <= b` (sums, products with a common factor, numeric factors, powers, `exp`, `log`); the sign conditions by positivity | the monotonicity of these |
| `by_omega()` | `omega` | linear arithmetic over the integers (atoms with `integer=True`, or `n ∈ S.Integers`, `S.Naturals0`, `Range(a, b)`, `{0, 1}` among the premises); also a conclusion `n ∈ S.Naturals0`, `n ∈ {3, 4, 5}` | `expand`, the rounding of `E >= 0` |

```python
>>> from sympy import Symbol
>>> from sympy_matrix_tools.fol import Theorem, Proof, by_steps, by_auto, \
...     by_linarith, by_positivity, by_linear_combination, by_polyrith, \
...     by_field_simp, by_gcongr, by_omega
>>> V = {v: Symbol(v) for v in "abcxyt"}
>>> V["n"] = Symbol("n", integer=True)
>>> th = Theorem("pos", "[a > 0] ∧ [b >= 1] → [a*b**2 + (x - y)**2 > 0]",
...              by_positivity(), symbols=V)
>>> th.verify()
True
>>> print(th.explain().splitlines()[2])  # doctest: +NORMALIZE_WHITESPACE
    positivity: b >= 1 ∧ a > 0 ⊢ a*b**2 + (x - y)**2 > 0, as a*b**2 + (x - y)**2 > 0 from (x - y)**2 >= 0 (even power), a > 0 (from a > 0), b > 0 (from b >= 1), b**2 > 0 (even power of a nonzero term)
>>> Theorem("lc", "a = b → a*c = b*c", by_linear_combination("c*h1"),
...         symbols=V).verify()
True
>>> th = Theorem("pr", "a = b**2 ∧ b = c + 1 → a = c**2 + 2*c + 1",
...              by_polyrith(), symbols=V)
>>> th.verify()
True
>>> print(th.explain().splitlines()[2])  # doctest: +NORMALIZE_WHITESPACE
    polyrith: a = b**2 ∧ b = c + 1 ⊢ a = c**2 + 2*c + 1, as lhs - rhs = (1)·(a = b**2) + (b + c + 1)·(b = c + 1), by SymPy's expansion; write by_linear_combination('h1 + h2*(b + c + 1)')
>>> Theorem("fs", "[b > 0] ∧ [a < b*c] → [a/b < c]",
...         by_steps(by_field_simp(), by_linarith()), symbols=V).verify()
True
>>> Theorem("gc", "[a <= b] → [exp(a) + c <= exp(b) + c]", by_gcongr(),
...         symbols=V).verify()
True
>>> Theorem("om", "[n > 0] → [n >= 1]", by_omega(), symbols=V).verify()
True

```

  * `by_positivity` fails on a negative coefficient (`-a > 0`), as
    in Lean; use `by_linarith`.  But the sign of a sum, also inside a
    term, may follow from the premises by linear arithmetic (since
    0.74.0): `[p > 0] ∧ [p < 1] → [0 < p*(1 - p)]`.
  * `by_linear_combination("0")` (the default) proves an identity, as
    `ring` of Lean; `by_cas("expand")` does the same in place.  The
    names in `expr` are those of the premises (`h1`, `h2`, ... of a
    `Theorem`, the facts of a `Proof`, `name=` of `by_have`), of the
    `facts` given (equations without variables, by their names), and
    the variables of the subgoal.  `expr` must be 0 when the
    equations hold (`h1 - 1` is refused).  Sums equal up to the
    names of their indices are one term (since 0.74.0; also for
    `by_polyrith`).
  * `by_polyrith` solves for the coefficients by linear algebra
    (SymPy has no lifting of a Gröbner basis); it shows the call of
    `by_linear_combination` to write instead, which is faster.
    Since 0.78.0 it also clears the denominators of the equations
    (`s = 1 - m/L ⊢ u*L*s = u*(L - m)`), and `explain()` says when a
    cancellation takes `L ≠ 0` that the premises do not show (also for
    `by_linear_combination`, since 0.78.1; SymPy
    computes `L/L` as 1; with `x/0 = 0` of Lean such an equation may
    be false at `L = 0`).
  * `by_field_simp` works on the conclusion, or on a premise with
    `asm="h1"` or a pattern (`field_simp at h1`; since 0.78.0), e.g.
    `[G/(G + D) <= q]` to `[q*(D + G) >= G]`; for an inequality, the
    denominator must be positive by positivity.  The subgoals `b ≠ 0`
    that remain are `b = 0 ∧ ... ⊢ ⊥`, e.g. for `by_linarith` or
    `by_positivity`.
  * `by_gcongr` pairs the differing terms of two sums in SymPy's
    order; a premise that is one of the differing relations closes
    it, and the others remain as subgoals.
  * `by_omega` rounds every relation whose atoms are integers (`n >
    0` to `n >= 1`, `3*n >= 1` to `n >= 1`), also during the
    elimination, and checks the derivation again with SymPy.  It is
    not complete for the integers (it has no "dark shadow" of the
    Omega test).  SymPy itself decides some relations of integers
    (`2*n = 1` is `False` when it is written).

### Fact packs and simp

Since 0.65.0, the package `sympy_matrix_tools.facts` holds packs of
facts: axioms cited from the literature (`cite=`, the name of the
theorem of Mathlib) and lemmas proved from them.  An entry may have
tags, as the attributes of Lean: `auto` (safe for `by_auto`: every
variable of its premises is in its conclusion), `simp` (a rewrite for
`by_simp`), `gcongr` and `positivity` (facts of monotonicity and
signs; `by_gcongr` and `by_positivity` have the same rules built in).
The tags are checked when an entry is added, and the tests check every
entry with random values (`check_numerically`), which finds a wrong
direction or a missing condition.

| Pack | What |
|---|---|
| `reals` | order, `exp`, `log`, `sqrt`, `Abs`, squares (35 entries) |
| `sums` | finite sums `Sum(f(i), (i, 1, n))`: linearity, `sum_succ`, bounds, `sum_congr`; `by_formula()` proves a closed form, `by_sum_congr()` compares sums term by term |
| `sets` | sets read in membership (`x ∈ A ∪ B` is `A(x) ∨ B(x)`): `⊆`, images and preimages (`subset_trans`, `image_subset`, ...), intervals of SymPy (`mem_Icc_of`, ...) |
| `nats` | induction on the natural numbers (`nat_induct`, `nat_induct_from`) and iterates `iterate(T, n, x)` of a function (`iterate_zero`, `iterate_succ`, `iterate_succ_apply`) |

`pack.auto`, `pack.simp`, ... are the entries with the tag, e.g.
`by_auto(*reals.auto)`; `pack.find("exp(_) <= exp(_)")` finds entries
by a pattern; `pack.table()` lists them.  `explain()` shows the cited
axioms on a line `cited:`.

To write a fact of a pack in your own words, cite the entry itself:
`cite=nats.nat_induct`, not a string (since 0.77.0; `same_as=` in
0.76.0).  Your statement is proved from the entry, so it is a theorem
and no new axiom, and the entry is proved from yours, so that the two
say the same; both are checked when the theorem is made.  Any Theorem
may be cited so.  A string (`axiom=True, cite="Mathlib: le_trans"`) is
only a note of the source, which nothing checks.

```python
>>> from sympy_matrix_tools.facts import nats
>>> KN = {"k": Symbol("k", integer=True, nonnegative=True)}
>>> my_induct = Theorem("nat_induct",
...     "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
...     cite=nats.nat_induct, symbols=KN)
>>> print(my_induct.explain())
theorem nat_induct: ∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)
  normal form: ∀Phi k. (Phi(0) ∧ (∀k1. Phi(k1) → Phi(k1 + 1))) → Phi(k)
  proof: auto(nat_induct)
  restates: nats.nat_induct (checked both ways)
  cited: nat_induct [Lean: Nat.rec (induction n)]
  verified: yes
>>> Theorem("no_base", "∀Phi k. (∀k. Phi(k) → Phi(k + 1)) → Phi(k)",
...         cite=nats.nat_induct, symbols=KN)
Traceback (most recent call last):
sympy_matrix_tools.fol.ProofError: no_base: could not be shown to be the same as nats.nat_induct.
  This was not proved from nats.nat_induct, only the converse: it may say more (is a premise missing?).
  here: ∀Phi k. (∀k. Phi(k) → Phi(k + 1)) → Phi(k)
  nats.nat_induct: ∀Phi n. Phi(0) ∧ (∀n. Phi(n) → Phi(n + 1)) → Phi(n)

```

  * The names of the variables, the order of the premises and the
    direction of inequalities (`a >= b` or `b <= a`) may differ; the
    kinds of the variables may not (a natural `k` or a real one).
  * The search is short.  If it fails for a statement that does say
    the same, give the proofs: `proof=` as usual, from the fact, and
    `converse=lambda mine: by_auto(mine, ...)`, a function from your
    statement to the proof of the fact, which must not use the fact.
    `explain()` names the axioms that the converse needs.
  * For a consequence of an entry (a weaker statement), do not cite
    it so; prove it, `by_auto(reals.le_trans)`.

`by_simp(*rules)` rewrites the subgoal with equations until nothing
changes (`simp` of Lean), and `by_simp_only(*rules)` with the rules
alone (`simp only`).  Without `only`, the entries tagged `simp` of the
packs are used too.  The rules are equation theorems, also conditional
ones (`∀x. [x >= 0] → Abs(x) = x`), and names of premises (`"h1"`, the
facts of a `Proof`); `"*"` is all the equations among the premises
(`simp [*]`), those with the larger left sides first (since 0.79.0).
A conditional rule rewrites only where its condition is
proved, by the premises, `by_positivity` or `by_linarith` (in this
order; `discharger=` replaces them).  The premises are always there
for the conditions, named or not, but are rewrite rules only when
named.  `cas="expand"` applies a computation of SymPy after each
round; `asm="h2"` simplifies a premise (`simp at h2`).  The subgoal is
proved when it becomes true or follows from its premises at once, and
`by_simp` fails if nothing changed.

```python
>>> from sympy import Function
>>> from sympy_matrix_tools.fol import by_simp, by_simp_only
>>> from sympy_matrix_tools.facts import reals, sums, by_formula
>>> RV = {v: Symbol(v, real=True) for v in "xyz"}
>>> RV["n"] = Symbol("n", integer=True)
>>> RV["a"] = Function("a")
>>> reals.exp_pos
axiom exp_pos: ∀x. [exp(x) > 0]
>>> [th.name for th in reals.find("exp(_) <= exp(_)")]
['exp_le_exp']
>>> th = Theorem("ab", "[x > 0] ∧ [y > 0] → log(x*y) + Abs(x) = log(y) + log(x) + x",
...              by_simp(reals.log_mul), symbols=RV)
>>> th.verify()
True
>>> print(th.explain())  # doctest: +NORMALIZE_WHITESPACE
theorem ab: [x > 0] ∧ [y > 0] → log(x*y) + Abs(x) = log(y) + log(x) + x
  proof: simp(log_mul)
    positivity: x > 0 ∧ y > 0 ⊢ x >= 0, as x >= 0 from x > 0 (from x > 0)
    simp: x > 0 ∧ y > 0 ⊢ log(x*y) + Abs(x) = x + log(x) + log(y) proved by log_mul ×1, abs_of_nonneg ×1
  cited: log_mul [Mathlib: Real.log_mul], abs_of_nonneg [Mathlib: abs_of_nonneg]
  verified: yes
>>> Theorem("hh", "x = y**2 ∧ y = 3*z → x = 9*z**2", by_simp_only("h1", "h2"),
...         symbols=RV).verify()
True
>>> Theorem("sm", "Sum(3*a(i), (i, 1, n)) = 3*Sum(a(k), (k, 1, n))",
...         by_simp_only(sums.mul_sum), symbols=RV).verify()
True
>>> Theorem("gauss", "Sum(i, (i, 1, n)) = n*(n + 1)/2", by_formula(),
...         symbols=RV).verify()
True

```

  * Without the premises `x > 0` and `y > 0`, `by_simp(reals.log_mul)`
    fails and says that `log_mul` matches but needs `x > 0`;
    `by_rewrite(reals.log_mul, side=...)` leaves the conditions as
    subgoals instead.
  * SymPy computes some facts by itself (for real `x`, `log(exp(x))`
    is `x`, `sqrt(x**2)` is `Abs(x)`); they are not in the packs, and
    a `simp` entry whose sides SymPy turns into each other is refused.
  * A rule that permutes (`f(a, b) = f(b, a)`) does not loop (a
    proofstate seen before is not taken again) but does not close
    either; `by_simp` has no ordered rewriting.
  * Sums equal up to the names of their indices are equal (see
    "Bound variables of terms" below).  `Sum(f(i), (i, 1, n))` of
    SymPy is not empty for `n < 1` (Karr's convention); the bounds of
    `sums` need `n >= 0`.
  * `by_formula()` proves `Sum(f(i), (i, a, n)) = F(n)` by induction
    on `n`, checking `F(a - 1) = 0` and `F(n + 1) - F(n) = f(n + 1)`
    with SymPy; `n` must be `integer=True`.  So must the `n` of a goal
    for the lemmas of `sums` (since 0.67.0; `n*exp(x)` is then not
    taken for `Sum(c, (i, 1, n))` with `n := exp(x)`).  The `i` of
    their premises `∀i. ...` is an integer too (since 0.78.0), so
    that a premise `∀i. [1 <= i] ∧ [i <= n] → [x(i) <= M]` with `i`
    in `symbols` as `integer=True` applies to the terms.
  * `by_sum_congr(by=None, on=False)` (since 0.68.0) is
    `Finset.sum_congr` of Lean: when each side is a sum of terms
    `c*Sum(f(i), (i, m, n))` (or 0) over the same range, the factors
    are moved in and the sums added, and the subgoal becomes the
    relation of the summands at a new index `k`: `∀k. F(k) = G(k)`
    for an equation (`sum_congr`); for `<=` and `>=`, or with
    `on=True`, `∀k. [m <= k] ∧ [k <= n] → ...` with the subgoal
    `m <= n + 1` (`sum_le_sum_on`, `sum_congr_on`), which it tries by
    `by_linarith`.  `by` (e.g. `by_linear_combination()`,
    `by_positivity()`) proves the summands' relation at once;
    otherwise it is left as a subgoal.  For example,
    `Sum((c*z(k) + d - (c*zb + d))*(z(k) - zb), (k, 1, n)) =
    c*Sum((z(k) - zb)**2, (k, 1, n))` is
    `by_sum_congr(by_linear_combination())`, and then
    `[n >= 0] ∧ [c >= 0] → [0 <= ...]` is
    `by_steps(by_rewrite(cov), by_sum_congr(by_positivity()))`.
  * `iterate(T, n, x)` of `nats` is `T^[n] x` of Lean: `T` applied
    `n` times to `x` (SymPy has no notation for it).  With
    `nat_induct`, `iterate_zero` and `iterate_succ`, a monotone `T`
    with `T(a) <= a` keeps `x <= a` below `a` for all `n`:

    ```python
    MONO = "(∀u v. [u <= v] → [T(u) <= T(v)])"
    N = {"a": a, "x": x, "n": Symbol("n", integer=True, nonnegative=True)}
    Theorem("trap_below", MONO + " ∧ [T(a) <= a] ∧ [x <= a] → "
            "∀n. [iterate(T, n, x) <= a]",
            by_steps(by_induct(nats.nat_induct, "n", goals=["base", "step"]),
                     by_case("base", by_steps(by_rewrite(nats.iterate_zero),
                                              by_auto())),
                     by_case("step", by_steps(
                         by_rewrite(nats.iterate_succ),
                         by_have("[T(iterate(T, n, x)) <= T(a)]", by_auto()),
                         by_linarith()))), symbols=N)
    ```

    The `n` of the goal must be `integer=True, nonnegative=True` for
    `nat_induct`.  `auto` matches relations as written, so write `<=`
    throughout (`[a <= T(a)]`, not `[T(a) >= a]`) to use the
    monotonicity for the bound from below.
  * A pack of your own: `p = Pack("mine")`, `p.axiom(name, statement,
    cite, tags=())`, `p.lemma(name, statement, proof, tags=())`.  A
    theorem of a library cited without its proof is an axiom with
    `cite=`: e.g. Knaster–Tarski on `[0, 1]`, with `lfp(T)` and
    `gfp(T)` undefined functions,
    `Theorem("map_lfp", "∀T. MONO ∧ INTO → T(lfp(T)) = lfp(T)",
    axiom=True, cite="Mathlib: OrderHom.map_lfp")` (see
    `test_cited_fixed_points` in tests/test_sum_congr_iterate.py).
  * A function variable written both applied and bare in one formula,
    `T(a)` and `iterate(T, n, x)`, is one variable `T` (since 0.68.0;
    before, `T(a)` of a free `T` was SymPy's function `T`, another
    thing).  A rule `∀T. M(T) ∧ T(y) = y → ...` applies under
    quantifiers (`M(T) → ∀y. ...`) too.  Leave such a `T` out of
    `symbols`: `T = Function("T")` there cannot be an argument
    (`iterate(T, n, x)`), and it is an error that says so (since
    0.71.1).

### Sets

Since 0.69.0, a set variable `A` is a predicate and `x ∈ A` is
`A(x)`, as `Set α = α → Prop` of Lean.  `parse_formula` reads the
operations of sets in membership:

| Written | Read |
|---|---|
| `x ∈ A ∪ B`, `A ∩ B`, `A ∖ B` (or `A \ B`), `Aᶜ` | `A(x) ∨ B(x)`, `A(x) ∧ B(x)`, `A(x) ∧ ¬B(x)`, `¬A(x)` |
| `x ∈ {y \| φ(y)}`, `x ∈ {y ∈ A \| φ(y)}` | `φ(x)`, `A(x) ∧ φ(x)` |
| `x ∈ image(f, A)` (`f '' A`), `x ∈ preimage(f, A)` (`f ⁻¹' A`) | `∃y. A(y) ∧ f(y) = x`, `A(f(x))` |
| `x ∈ ∅`, `x ∈ univ` | `⊥`, `True` |
| `A ⊆ B`, `A = B` (of sets) | `∀x. x ∈ A → x ∈ B`, `∀x. x ∈ A ↔ x ∈ B` (`Set.ext`) |

A name is a set variable where it is used as a set: on the right of
`∈` or `∉`, beside `⊆`, or in an operation of sets.  The sets of SymPy
(`Interval(0, 1)`, `{0, 1}`, `S.Reals`, a `Set` in `symbols`) stay
`Contains(x, S)`, also inside an operation (`x ∈ A ∪ Interval(0, 1)`
is `A(x) ∨ Contains(x, Interval(0, 1))`).

  * The algebra of sets is then propositional in each element:
    `by_tauto()` (`tauto` of Lean) proves `(A ∩ B)ᶜ = Aᶜ ∪ Bᶜ`, `A ∩
    (B ∪ C) = (A ∩ B) ∪ (A ∩ C)`, `A ∖ B ⊆ A`, ... by SymPy's
    `satisfiable`.  It treats `P(x)`, `x > 0`, `∃y. ...` and a `∀` in a
    premise as atoms, classically; SymPy computes some laws (`A ∪ B =
    B ∪ A`) to `True` by itself.
  * The pack `sets` has the facts that need the quantifiers:
    `subset_trans`, `subset_antisymm`, `union_subset`,
    `subset_inter`, `image_subset`, `preimage_mono`,
    `subset_preimage_image`, ..., proved here, with the Mathlib names
    in `cite=`; `image_preimage_subset` and `image_union` are cited
    axioms (they need the equality of elements, which `auto` does not
    reason with).
  * `by_linarith` reads a premise `x ∈ Interval(a, b)` as its bounds
    (`a <= x`, `x <= b`, `<` at an open end), so `x ∈ Interval(0, 1) ∧
    y ∈ Interval(0, 1) → [x + y <= 2]` is `by_linarith()`.  Since
    0.71.0 also `x ∈ S.Naturals0` (`x >= 0`), `S.Naturals` (`x >= 1`),
    `Range(a, b)` and a finite set of numbers (their least and greatest
    elements); for `by_omega` these (and `S.Integers`) also make `x` an
    integer, and `by_omega` proves a conclusion `n ∈ S.Naturals0`, `n ∈
    {3, 4, 5}` or `n ∈ Range(0, 10)` of an integer `n` by its bounds.
  * The sets of numbers: `mem_nat0_of_mem_nat`, `mem_int_of_mem_nat0`,
    `mem_nat0_of_int_nonneg`, `mem_nat_of_int_pos` (proved by
    `by_omega`), `mem_rat_of_mem_int`, `mem_real_of_mem_rat` (cited
    axioms) and `mem_real_of_mem_int` of `sets`: ℕ ⊆ ℕ₀ ⊆ ℤ ⊆ ℚ ⊆ ℝ, for
    `by_auto`.  For an
    interval in the conclusion: `mem_Icc_of`, `mem_Ico_of`,
    `mem_Ioc_of`, `mem_Ioo_of` of `sets` (with `by_auto`, after the
    bounds are premises or `by_have`).
  * Sets are not terms here: `A ∪ B` cannot be an argument of a
    function, and an equation of sets is the formula `∀x. ... ↔ ...`.
    For sets of sets and functions on sets, use the sets of ZF below.
    There are no types: an inductive type of Lean (`inductive`, lists,
    trees) is written as a pack of axioms, as `facts.nats` is for ℕ
    (constructors distinct and injective, cases, induction, the
    equations of the recursive functions).

```python
>>> from sympy_matrix_tools.fol import by_tauto
>>> from sympy_matrix_tools.facts import sets
>>> Theorem("de_morgan", "∀A B. (A ∩ B)ᶜ = Aᶜ ∪ Bᶜ", by_tauto()).verify()
True
>>> Theorem("t4", "∀A B C D. A ⊆ B ∧ B ⊆ C ∧ C ⊆ D → A ⊆ D",
...         by_auto(sets.subset_trans)).verify()
True
>>> Theorem("box", "x ∈ Interval(0, 1) ∧ y ∈ Interval(0, 1) → [x + y <= 2]",
...         by_linarith(), symbols=RV).verify()
True

```

### Sets of ZF

Since 0.70.0, `symbols=ZF` (from `sympy_matrix_tools.facts`) reads
sets as in Isabelle/ZF instead: a set is a term, and `x ∈ A` is the
predicate `mem(x, A)`, so a set may be an element (`A ∈ Pow(B)`,
`⋃F`) and an argument of a function (`F(A ∪ B)`, a function on sets).
The sets of SymPy are sets of atoms (ZF with atoms): `x ∈ Interval(0,
1)` is still `Contains`, the numbers being atoms.

| Written | Term (shown as written) |
|---|---|
| `x ∈ A`, `A ⊆ B` | `mem(x, A)`, `subset(A, B)` (predicates) |
| `A ∪ B`, `A ∩ B`, `A ∖ B`, `A × B` | `Un(A, B)`, `Int`, `Diff`, `Sigma` |
| `Pow(A)`, `⋃F`, `⋂F`, `∅` | `Powset(A)`, `Union_(F)`, `Inter_(F)`, the symbol `∅` |
| `{x ∈ A \| φ(x)}` (separation) | `Collect(A, λx. φ(x))` |
| `{f(x). x ∈ A}` (replacement), `image(f, A)` | `RepFun(A, λx. f(x))` |
| `pair(a, b)` | an ordered pair (`A × B` is a set of pairs) |

In an argument of a function, a set expression is read too
(`F(⋂{A ∈ Pow(X) | F(A) ⊆ A})`).  `A = B` of sets is an equation of
terms.  To avoid Russell's paradox there is no universal set: `Aᶜ`,
`univ`, `{x | φ}` without a bound set and `preimage` are errors, and so
is an equation with a set of SymPy (`A = Interval(0, 1)`, which SymPy
computes to `False`; write `⊆` both ways).  Without `ZF`, a variable
applied to itself (`x(x)`) is an error, also when a substitution would
make it: with the predicates as sets, `∃R. ∀x. R(x) ↔ ¬x(x)` was
provable (smt has no types).

Since 0.72.0 this is a check of levels (strata), which holds whatever
rule makes the formula (sympy_matrix_tools.strata): from their uses,
each variable gets a level as in a simple type theory, with a level
for each argument place and for the value of each function (since
0.73.0).  An application `h(a1, ..., an)` puts `ai` at the level of
the i-th place of `h`; a variable `h` is above its places and its
value; a constant (an undefined function such as `iterate`, `Un`, or
a free symbol applied such as `mem`) has the same levels at every use
in a proof (it is monomorphic); the two sides of each equation have
the same level (`=` is not one constant: `f = g` of functions and `x =
y` of individuals can be in one proof), and heads that are equal
(`mem2 = mem`) have the same places and value; arithmetic has level 0;
`λx. t` is above `x` and `t`; each binder has its own variables.

A formula without such levels is refused when it is read and when it
is the statement of a Theorem.  In a proof, the statement, the
theorems it uses and every proofstate after a step are checked
together, and each verified theorem keeps a summary of the levels that
its statement and its proof put on the constants
(`Theorem.strata_summary()`), which the proofs that use it check with
theirs; `auto` does not take a step against them.  So `x(x)` cannot
come back through an instance (`∀P. ∃R. ∀x. R(x) ↔ ¬P(x, x)` at `P :=
λa b. a(b)`), a rewriting (`iterate(T, 0, x) = x` at `x := T` in
`T(iterate(T, 0, T))`), a unification, or a constant used at two
levels in different theorems.  In ZF, sets are individuals and `x ∈
x` is `mem(x, x)`, so `mem` takes sets in both places; a "bridge"
`∀A x. x ∈ A ↔ A(x)` (sets as predicates too), which with ZF or even
with a predicate `∀x. d(x) ↔ ¬(x ∈ x)` gives `⊥`, is refused with
them.  This is the part of a type theory that stops Russell's and
Curry's paradoxes, not a type theory: the number of arguments is not
checked, and there is no proof that the whole (with SymPy's
computation and the axioms one adds) is consistent.

The pack `zf` has the rules of Isabelle/ZF with their names (`cite=`):
`subsetI`, `subsetD`, `equalityI`, `UnI1`, `UnI2`, `UnE`, `IntI`,
`IntD1`, `DiffI`, `PowI`, `PowD`, `CollectI`, `CollectD1`,
`CollectD2`, `RepFunI`, `RepFunE`, `UnionI`, `UnionE`, `InterI`,
`InterD`, `SigmaI`, `SigmaE`, `Pair_inject`, `emptyE`, `mem_irrefl`
(foundation), and the iff forms `subset_iff`, `Un_iff`, `Int_iff`,
`Diff_iff`, `Pow_iff`, `separation`, `RepFun_iff`, `Union_iff`,
`Inter_iff`, `Sigma_iff`, `extension`.

  * `by_mem_unfold(index=None)` reads the subgoals by the iff forms:
    `x ∈ A ∪ B` is `x ∈ A ∨ x ∈ B`, `x ∈ {y ∈ A | φ(y)}` is `x ∈ A ∧
    φ(x)`, `A ⊆ B` is `∀x. x ∈ A → x ∈ B`, `A ∈ Pow(B)` is `A ⊆ B`, an
    equation of sets is `⊆` both ways, and so on.  Then `by_tauto()`
    proves the algebra of sets, and `by_auto()` what needs the
    quantifiers.  `explain()` cites the iff forms used.
  * Keep `⊆` folded where the argument is about inclusions (a lemma
    `∀X F. ... → L ⊆ X` is used by `by_auto` as it is) and unfold it
    where it is about elements.
  * A goal `∃x. φ(x)`: `by_use("X")` (`use` of Lean) gives the
    witness, read with the names of the subgoal's variables; or
    `by_auto(exI)` when unification finds it.
  * Russell's paradox becomes a theorem: `{x ∈ A | ¬(x ∈ x)}` is not
    in `A`, so no set has every set as an element.
  * The sets of numbers of SymPy are sets of atoms:
    `{n ∈ S.Naturals0 | [n < 2]}`, `Pow(S.Naturals0)`, `A ⊆ S.Integers`
    can be written, and `by_linarith`, `by_omega` read `n ∈
    S.Naturals0` (see "Sets").  `zf` has `Nat_subset_Nat0`,
    `Nat0_subset_Int`, `Int_subset_Rat`, `Rat_subset_Real`,
    `Int_subset_Real` with `⊆` folded.  This ℕ is the set of SymPy's
    numbers, not ω built in ZF: induction is `nat_induct` of `nats` on
    a variable of numbers.

```python
>>> from sympy_matrix_tools.facts import zf, ZF, by_mem_unfold
>>> from sympy_matrix_tools.fol import by_use
>>> Theorem("t", "∀A B C. A ∩ (B ∪ C) = (A ∩ B) ∪ (A ∩ C)",
...         by_steps(by_mem_unfold(), by_tauto()), symbols=ZF).verify()
True
>>> R = "{x ∈ A | ¬(x ∈ x)}"
>>> Theorem("russell", "∀A. ¬(%s ∈ A)" % R, by_steps(
...     by_have("¬(%s ∈ %s)" % (R, R), by_auto(zf.CollectD2, forward=True)),
...     by_have("%s ∈ %s" % (R, R), by_auto(zf.CollectI)),
...     by_auto()), symbols=ZF).verify()
True

```

The theorem of Knaster and Tarski on the power set of `X`: a monotone
`F` that maps the subsets of `X` to subsets of `X` has the fixed point
`L = ⋂{A ∈ Pow(X) | F(A) ⊆ A}` (tests/test_zf.py has the whole
proof; `F` is a function variable, a function on sets):

```python
>>> L = "⋂{A ∈ Pow(X) | F(A) ⊆ A}"
>>> MAPS = "(∀A. A ⊆ X → F(A) ⊆ X)"
>>> MONO = "(∀A B. A ⊆ B ∧ B ⊆ X → F(A) ⊆ F(B))"
>>> T = lambda name, s, tac: Theorem(name, s, tac, symbols=ZF)
>>> refl = T("subset_refl", "∀A. A ⊆ A", by_mem_unfold())
>>> trans = T("subset_trans", "∀A B C. A ⊆ B ∧ B ⊆ C → A ⊆ C",
...           by_steps(by_mem_unfold(), by_auto()))
>>> lower = T("lfp_lowerbound", "∀X F A. A ⊆ X ∧ F(A) ⊆ A → %s ⊆ A" % L,
...           by_steps(by_mem_unfold(), by_auto()))
>>> subset = T("lfp_subset", "∀X F. %s → %s ⊆ X" % (MAPS, L),
...            by_steps(by_have("F(X) ⊆ X", by_auto(refl)),
...                     by_auto(lower, refl)))
>>> greatest = T("lfp_greatest", "∀X F B. F(X) ⊆ X ∧ "
...              "(∀Y. Y ⊆ X ∧ F(Y) ⊆ Y → B ⊆ Y) → B ⊆ %s" % L,
...              by_steps(by_mem_unfold(), by_use("X", index=1), by_auto()))
>>> pre = T("lfp_pre", "∀X F. %s ∧ %s → F(%s) ⊆ %s" % (MAPS, MONO, L, L),
...         by_steps(by_have("F(X) ⊆ X", by_auto(refl)),
...                  by_rule(greatest), by_auto(index=0),
...                  by_have("%s ⊆ Y" % L, by_auto(lower)),
...                  by_have("%s ⊆ X" % L, by_auto(subset)),
...                  by_have("F(%s) ⊆ F(Y)" % L, by_auto()),
...                  by_auto(trans)))
>>> post = T("lfp_post", "∀X F. %s ∧ %s → %s ⊆ F(%s)" % (MAPS, MONO, L, L),
...          by_steps(by_have("F(%s) ⊆ %s" % (L, L), by_auto(pre)),
...                   by_have("%s ⊆ X" % L, by_auto(subset)),
...                   by_have("F(%s) ⊆ X" % L, by_auto()),
...                   by_have("F(F(%s)) ⊆ F(%s)" % (L, L), by_auto()),
...                   by_auto(lower)))
>>> kt = T("knaster_tarski", "∀X F. %s ∧ %s → F(%s) = %s" % (MAPS, MONO, L, L),
...        by_steps(by_rule(zf.equalityI), by_auto(pre, post)))
>>> kt.verify()
True
>>> print(kt)
theorem knaster_tarski: ∀X F. (∀A. A ⊆ X → F(A) ⊆ X) ∧ (∀A B. A ⊆ B ∧ B ⊆ X → F(A) ⊆ F(B)) → F(⋂{A ∈ Pow(X) | F(A) ⊆ A}) = ⋂{A ∈ Pow(X) | F(A) ⊆ A}

```

### Bound variables of terms

Some terms of SymPy bind variables: `Sum` and `Product` (the index),
the definite `Integral(f(x), (x, a, b))`, `Limit(f(x), x, a)`,
`Subs(f(x), x, a)`, `ConditionSet(x, cond, base)`,
`ArrayComprehension`, and `Lambda` (also inside `ImageSet` and
`FunctionMatrix`).  Since 0.66.0 (sums and products since 0.65.0),
for all of them:

  * terms equal up to the names of their bound variables are equal:
    they unify, and a subgoal whose sides are so is closed
    (`Integral(f(t), (t, a, b)) = Integral(f(s), (s, a, b))`; also two
    entries `(A*B)[i, j]` that SymPy computed with different `Dummy`
    indices).  SymPy's `==` does not see this (except for `Subs`).
  * a substitution does not capture: instantiating `∀c. g(c) =
    Sum(c*f(x), (x, 1, n))` with `c := x` renames the index first,
    `g(x) = Sum(x*f(x1), (x1, 1, n))`.  Before 0.66.0, rewriting
    with this axiom proved the false `g(x) = Sum(x*f(x), (x, 1, n))`.
  * `Derivative(c*f(x), x)` and the indefinite `Integral(c*f(x), x)`
    are functions of `x` at `x`: with `c := x` they become
    `Subs(Derivative(x*f(x1), x1), x1, x)` (whose `doit()` is
    `x*Derivative(f(x), x)`), not the derivative of `x*f(x)`.

```python
>>> lim_add = Theorem("lim_add", "∀f g c. Limit(f(x) + g(x), x, c) = "
...                   "Limit(f(x), x, c) + Limit(g(x), x, c)", axiom=True)
>>> Theorem("la", "Limit(f(t) + t**3, t, a) = Limit(f(s), s, a) + Limit(u**3, u, a)",
...         by_rewrite(lim_add), symbols={"a": Symbol("a"), "f": Function("f")}).verify()
True

```

### Instances

`th.instance(x=t, ...)` replaces the outer bound variables named by
the keys (forall elimination) and binds the new free symbols of the
terms again (forall introduction), unless `over` gives the symbols to
bind.  Use it when unification cannot find a term, e.g. the vector
`P*x` in `x.T*P.T*M*P*x`.  `th.cas(func)` computes the terms of a
theorem by SymPy, like `simplified` of Isabelle.

```python
>>> psd_unfold.instance(x=P*x)
instance psd_unfold[x := P*x]: ∀M P x. psd(M) → nonneg(x.T*P.T*M*P*x)
>>> psd_congr = Theorem("psd_congr", "∀M P. psd(M) → psd(P.T*M*P)",
...                     by_auto(psd_def, psd_unfold.instance(x=P*x)),
...                     symbols=S)
>>> psd_congr.verify()
True

```

### Induction on the size of matrices

The shape of a matrix variable may have a bound variable, e.g. `∀k M.
...` with `M` of shape `(k + 1)×(k + 1)` (since 0.37.0).  Renaming
`k` and instances (`th.instance(k=0)`) change the shape of `M` with
it, and unification keeps the shapes: a rule about `(k + 2)×(k + 2)`
matrices (`k` nonnegative) is not used for a 1×1 one (`k = -1`) or for
an `n×n` one with `k = n - 2` unless SymPy knows `n - 2` is
nonnegative.  So `by_induct` does induction on the size; the
variables whose shapes have `k` are bound in the predicate.

SymPy computes products of block matrices of symbolic sizes
(`block_collapse`, by `by_cas("block_collapse")`), so the step from
`k` to `k + 1` splits a matrix into blocks.  Extensionality of vectors
(tests/test_matrix_logic.py,
`test_extensionality_by_induction_on_the_size`):

```python
k = Symbol("k", integer=True, nonnegative=True)
w = MatrixSymbol("w", k + 1, 1)
Z1 = ZeroMatrix(1, 1)
S = {"k": k, "w": w, "v": MatrixSymbol("v", k + 1, 1),
     "c": MatrixSymbol("c", k, 1), "u": MatrixSymbol("u", k, 1),
     "e": MatrixSymbol("e", 0, 1),
     "BlockMatrix": BlockMatrix, "Identity": Identity}
ax = lambda name, f: Theorem(name, f, axiom=True, symbols=S)
nat_induct = ax("nat_induct",
                "∀Phi k. Phi(0) ∧ (∀k. Phi(k) → Phi(k + 1)) → Phi(k)")
split = ax("split", ForAll(Lambda((k, w), Eq(w, BlockMatrix(
    [[w[:k, :]], [w[k:, :]]])))))
blk_zero = ax("blk_zero", ForAll(Lambda(k, Eq(BlockMatrix(
    [[ZeroMatrix(k, 1)], [Z1]]), ZeroMatrix(k + 1, 1)))))
empty = ax("empty", "∀e. e = ZeroMatrix(0, 1)")    # 0×1
tz = ax("tz", ForAll(Lambda((k, w), Implies(Eq(w[k:, :].T, Z1),
                                            Eq(w[k:, :], Z1)))))
pf = Proof("vstep", "∀k w. (∀c. (∀u. c.T*u = ZeroMatrix(1, 1)) → "
           "c = ZeroMatrix(k, 1)) ∧ (∀v. w.T*v = ZeroMatrix(1, 1)) "
           "→ w = ZeroMatrix(k + 1, 1)", symbols=S)
# h2 at the vector [u; 0], whose top block is then 0 by h1.
pf.have("a1", "∀u. w.T*BlockMatrix([[u], [ZeroMatrix(1, 1)]]) = "
        "ZeroMatrix(1, 1)", by_auto(), using=["h2"])
collapse = by_steps(by_rewrite(split, asm=0, at="w"),
                    by_cas("block_collapse", asm=0), by_auto())
u = S["u"]
pf.have("a2", ForAll(Lambda(u, Eq(w[:k, :].T*u, Z1))), collapse,
        using=["a1"])
pf.have("t1", Eq(w[:k, :], ZeroMatrix(k, 1)), by_auto(),
        using=["h1", "a2"])
# h2 at [0; 1] for the last entry.
pf.have("b1", Eq(w.T*BlockMatrix([[ZeroMatrix(k, 1)], [Identity(1)]]),
                 Z1), by_auto(), using=["h2"])
pf.have("b2", Eq(w[k:, :].T, Z1), collapse, using=["b1"])
pf.have("t2", Eq(w[k:, :], Z1), by_auto(tz), using=["b2"])
vstep = pf.show(by_steps(by_rewrite(split, at="w"),
                         by_rewrite_asm("t1"), by_rewrite_asm("t2"),
                         by_auto(blk_zero)), using=["t1", "t2"])
vext = Theorem("vext", "∀k c. (∀u. c.T*u = ZeroMatrix(1, 1)) → "
               "c = ZeroMatrix(k, 1)",
               by_steps(by_induct(nat_induct, "k"),
                        by_each(by_auto(empty, vstep))), symbols=S)
vext.verify()           # about 4 seconds
```

  * Start at size 0 (a 0×1 matrix is zero): SymPy computes
    `BlockMatrix([[Identity(1)]])` and the like at once, which makes a
    1×1 base case awkward.
  * The test vector on the right (`w.T*v`, not `v.T*w`) is the
    simpler form: the instance `v = [u; 0]` needs no transpose.  On
    the left it works too: SymPy computes the transpose of a block
    column to a block row, and unification solves `?x.T = t` as `?x =
    t.T`.
  * Extensionality of square matrices, `∀k N. (∀p q. p.T*N*q = 0) → N
    = ZeroMatrix(k, k)`, goes the same way with 2×2 blocks (the top
    left by the induction hypothesis, the right column and the bottom
    row by `vext`, the corner by the 1×1 computation), in about 12
    seconds.
  * The base case and the step keep the assumptions of the goal; use
    `by_each` (or `by_focus`) on them: one `by_auto` over both is much
    slower.
  * Matrices made from functions work too (since 0.38.0), e.g. unit
    vectors of the size `k + 1`, `e = Lambda((k, p), FunctionMatrix(k
    + 1, 1, Lambda((r, l), KroneckerDelta(r, p))))` in `symbols`:
    `e(k, i)` follows the renaming and the instances of `k`,
    `by_cas("entry")` turns `Trace(e(k, i).T*M*e(k, j))` into `M[i, j]`
    (as a `Piecewise` on `i <= k` and `j <= k`), and induction on `k`
    works with `e(k, 0)` in the statement (tests/test_matrix_logic.py,
    `test_function_matrix_of_a_bound_size`).
  * Name the variables of a `Lambda` inside a matrix apart from the
    others (`r` and `l` above, not `i` or `k`): calling a SymPy
    `Lambda` does not rename its inner variables, so with `Lambda((i,
    l), KroneckerDelta(i, p))` inside, `e(k, i)` would capture `i`
    (`KroneckerDelta(i, i)`, which is 1).

### Theorems from a derivation ledger

`d.theorem(name)` turns the derived fact `name` of a `Derivation` `d`
into a theorem of kind `"ledger"`, universally quantified over its
symbols; the hypotheses and definitions that the fact rests on become
premises.  Its `verify()` requires that every step is justified and
checked symbolically, and that no numerical check fails.  It is
trusted to SymPy's computation, with the numerical checks as further
evidence; it is not a proof in the logic.

```python
>>> from sympy_matrix_tools.derivation import Derivation, cas
>>> d = Derivation("Quadratic forms")
>>> d.calc("quad_add", x.T*(M + N)*x, (x.T*M*x + x.T*N*x, cas(mat_expand)))
>>> quad_add = d.theorem("quad_add")
>>> quad_add.verify()
True
>>> psd_add = Theorem("psd_add", "∀M N. psd(M) ∧ psd(N) → psd(M + N)",
...                   by_steps(by_rule(psd_def), by_rewrite(quad_add),
...                            by_auto(nonneg_add, psd_unfold)),
...                   symbols=S)
>>> psd_add.verify()
True

```

### Structured proofs

`Proof(name, statement, symbols=None, assume=None)` proves
`∀xs. H1 ∧ ... → C` forward, like Isar of Isabelle: `xs` are fixed,
the assumptions are named `h1`, `h2`, ... (or by `assume`), and

  * `have(name, formula, by, using=None)` derives `formula` from the
    facts named in `using` (all the facts if `None`) by the tactic
    `by`.  The step is a lemma `∀xs. (used facts) → formula`, proved at
    once, so a wrong step raises `ValueError` where it is written.
  * `show(by, using=None)` derives `C` and returns the proved
    `Theorem`, whose proof combines the lemmas.  They are chained at
    the fixed variables (which are constants there, so that a lemma
    about `n > 1/e` is not used for `e > 1/n`), and the fixed
    variables are bound again by `∀` (forall introduction).
    A fact may have its own `∀` (`have("all", "∀x y. [...]", ...)`),
    and a conclusion `C1 ∧ C2` may be shown from the facts `C1` and
    `C2`.  Each subgoal of the chain is tried first by the lemma of
    its fact, so lemmas with the same conclusion are cheap: a case
    split is best written as `have("c1", "[b > 0] → [a <= b]", ...)`,
    `have("c2", "b = 0 → [a <= b]", ...)` and `show(by_auto(),
    using=["sp", "c1", "c2"])` with `sp: [b > 0] ∨ b = 0`, where each
    step is short (a `show` by `by_auto(C1, C2)` from `sp` searches the
    cases itself, which may take long).
    If the lemmas do not chain, the error says where: "In p,
    the lemmas did not chain at the fixed variables a b c; nothing
    proves ...".
  * `print(proof)` shows the proof as text.
  * In `have` and `show`, `by_auto("h1")` names a fact to use (also
    inside `by_steps`): it is added to `using`, as a premise of the
    step.  Outside a `Proof`, a name is an error.

In formulas of a `Proof`, the names of `xs` are the fixed variables.
The assumptions are named in the order written (since 0.29.0; before,
in the order of SymPy's normal form): `sym(M) ∧ psd(M) → ...` gives
`h1: sym(M)` and `h2: psd(M)`, and so do the names of `assume=[...]`.
`print(pf)` or `pf.facts` shows them.  (A statement given as a SymPy
formula, not a string, keeps SymPy's order.)

```python
>>> le_def = Theorem("le_def", "∀A B. mat_le(A, B) ↔ psd(B - A)",
...                  axiom=True, symbols=S)
>>> pf = Proof("le_congr", "∀A B P. mat_le(A, B) → mat_le(P.T*A*P, P.T*B*P)",
...            symbols=S)
>>> pf.have("d", "psd(B - A)", by_auto(le_def), using=["h1"])
>>> pf.have("e", "psd(P.T*(B - A)*P)", by_auto(psd_congr), using=["d"])
>>> d.calc("congr_diff", P.T*(B - A)*P, (P.T*B*P - P.T*A*P, cas(mat_expand)))
>>> pf.have("f", "psd(P.T*B*P - P.T*A*P)",
...         by_steps(by_rewrite(d.theorem("congr_diff"), reverse=True),
...                  by_auto()), using=["e"])
>>> le_congr = pf.show(by_auto(le_def), using=["f"])
>>> print(pf)
proof le_congr: ∀A B P. mat_le(A, B) → mat_le(P.T*A*P, P.T*B*P)
  fix A B P
  assume h1: mat_le(A, B)
  have d: psd(-A + B)
      using h1  by auto(le_def)
  have e: psd(P.T*(-A + B)*P)
      using d  by auto(psd_congr)
  have f: psd(-P.T*A*P + P.T*B*P)
      using e  by rewrite_rev(congr_diff); auto()
  show mat_le(P.T*A*P, P.T*B*P)
      using f  by auto(le_def)
qed

```

Moving terms across `=` by `by_auto` (the `linear:` line of
`explain()` says how a step was closed):

```python
>>> pf = Proof("move", "∀a b. a - 2*b = 0 → (a - b)**2 = b**2")
>>> pf.have("e", "a = 2*b", by_auto("h1"), using=[])
>>> move = pf.show(by_rewrite_asm("e"), using=["e"])
>>> print(move.explain())
theorem move: ∀a b. a - 2*b = 0 → (a - b)**2 = b**2
  proof: structured proof (2 steps)
    linear: a = 2*b from a - 2*b = 0, as A - B = 1*(L - R) by SymPy's expansion (in e)
  verified: yes

```

The same in one `Theorem`, by `by_have` (with the names of premises,
as in a `Proof`):

```python
>>> move2 = Theorem("move2", "∀a b. a - 2*b = 0 → (a - b)**2 = b**2",
...                 by_steps(by_have("a = 2*b", by_auto("h1"), name="e"),
...                          by_rewrite_asm("e")))
>>> move2.verify()
True
>>> print(move2.explain())
theorem move2: ∀a b. a - 2*b = 0 → (a - b)**2 = b**2
  proof: have(a = 2*b, auto(h1), name=e); rewrite_asm(e)
    linear: a = 2*b from a - 2*b = 0, as A - B = 1*(L - R) by SymPy's expansion
  verified: yes

```

### What a theorem rests on

`th.dependencies()` lists the theorems that `th` rests on, and
`th.explain()` shows the statement, the proof and the axioms, ledger
facts and theorems used.  When you report a result, report these
too: a theorem is only as good as its axioms.

```python
>>> print(le_congr.explain())
theorem le_congr: ∀A B P. mat_le(A, B) → mat_le(P.T*A*P, P.T*B*P)
  proof: structured proof (4 steps)
  axioms: le_def, psd_def
  ledger facts: congr_diff
  theorems: psd_unfold, psd_congr
  verified: yes

```


## Theories and their models

A theory is a list of axioms about symbols whose meaning is not
fixed, e.g. the group axioms about an operation `m`, an identity `e`
and an inverse `inv`.  Use SymPy `Function`s for the operations, so
that SymPy uses no fact about them (with `*`, it would assume
`a*b = b*a`).

```python
>>> from sympy import Function
>>> m, inv = Function("m"), Function("inv")
>>> G = {"m": m, "inv": inv, "e": Symbol("e")}
>>> assoc = Theorem("assoc", "∀a b c. m(m(a, b), c) = m(a, m(b, c))",
...                 axiom=True, symbols=G)
>>> id_l = Theorem("id_l", "∀a. m(e, a) = a", axiom=True, symbols=G)
>>> id_r = Theorem("id_r", "∀a. m(a, e) = a", axiom=True, symbols=G)
>>> inv_l = Theorem("inv_l", "∀a. m(inv(a), a) = e", axiom=True, symbols=G)
>>> inv_r = Theorem("inv_r", "∀a. m(a, inv(a)) = e", axiom=True, symbols=G)
>>> GROUP = [assoc, id_l, id_r, inv_l, inv_r]
>>> same = Theorem("same", "∀x y z. x = y ∧ x = z → y = z", axiom=True)
>>> pf = Proof("inv_uniq", "∀a b. m(a, b) = e → b = inv(a)", symbols=G)
>>> pf.have("p", "m(inv(a), m(a, b)) = b",
...         by_steps(by_rewrite(assoc, reverse=True), by_rewrite(inv_l),
...                  by_rewrite(id_l), by_auto()), using=[])
>>> pf.have("q", "m(inv(a), m(a, b)) = inv(a)",
...         by_steps(by_rewrite_asm("h1"), by_rewrite(id_r), by_auto()),
...         using=["h1"])
>>> inv_uniq = pf.show(by_auto(same), using=["p", "q"])

```

**Models.**  A model gives the symbols values in which the axioms
are true.  `holds` evaluates a formula in a model; a function symbol
is given as a Python function, and `domain` gives the individuals
(any objects that `==` compares, e.g. matrices).  The clock (addition
modulo 12) is a model of the group axioms, and so the theorems are
true there too (soundness).  `find_countermodel` also gives function
symbols all their tables: commutativity is not true by logic alone.
(A countermodel of it under the group axioms, a non-commutative
group, needs 6 elements, too many to search; the symmetries of a
square, 8 matrices given as `domain`, are one.)

```python
>>> clock = {"m": lambda a, b: (a + b) % 12, "e": 0,
...          "inv": lambda a: -a % 12}
>>> [holds(t, clock, size=12) for t in GROUP + [inv_uniq]]
[True, True, True, True, True, True]
>>> find_countermodel("∀a b. m(a, b) = m(b, a)", symbols=G)
(2, {'m': ((0, 0), (1, 0))})

```

**Discharging the axioms.**  A theorem proved from the axioms holds
for any values of the symbols that satisfy them.
`th.discharge(axioms, over)` states this in the logic: it returns
`∀over. (axioms) → th`, where the function symbols become bound
variables applied by `Apply` (a function variable, beyond first-order
logic), and `instance` puts `Lambda`s in them.  It is the deduction
theorem and forall introduction (like interpreting a locale of
Isabelle); it checks that `th` rests on no other axiom that mentions
the symbols, and that the symbols have no assumptions (such as
`positive=True`) that SymPy may use.

```python
>>> gen = inv_uniq.discharge(GROUP, over=["m", "e", "inv"])
>>> print(gen.explain())  # doctest: +NORMALIZE_WHITESPACE
instance inv_uniq.discharged: ∀m e inv. ((∀a. m(a, e) = a) ∧ (∀a. m(e, a) = a) ∧
  (∀a. m(a, inv(a)) = e) ∧ (∀a. m(inv(a), a) = e) ∧
  (∀a b c. m(m(a, b), c) = m(a, m(b, c)))) → (∀a b. m(a, b) = e → b = inv(a))
  normal form: ∀a b e inv m. (m(a, b) = e ∧ (∀a1. m(e, a1) = a1) ∧
  (∀a2. m(a2, e) = a2) ∧ (∀a3. m(a3, inv(a3)) = e) ∧ (∀a4. m(inv(a4), a4) = e) ∧
  (∀a5 b1 c. m(m(a5, b1), c) = m(a5, m(b1, c)))) → b = inv(a)
  axioms: same
  theorems: inv_uniq
  verified: yes
>>> x, y = symbols("x y")
>>> gen.instance(m=Lambda((x, y), x + y), e=0, inv=Lambda(x, -x))
instance inv_uniq.discharged[m := Lambda((x, y), x + y), e := 0, inv := Lambda(x, -x)]: ∀a b. a + b = 0 → b = -a

```

The group axioms with `+` on all the numbers are true, so SymPy
evaluates them to `True` and they vanish.

**Function variables directly.**  A statement can also bind the
operation itself and assume the axioms; the parser reads `m(a, b)`
with a bound `m` as `Apply(m, a, b)`.  `by_rewrite_asm` rewrites by
the assumed axioms, named `h1`, `h2`, ... in the order written, as
`print(pf)` shows.

```python
>>> pf = Proof("inv_uniq2", "∀m e inv a b. (∀x y z. m(m(x, y), z) = "
...            "m(x, m(y, z))) ∧ (∀x. m(e, x) = x) ∧ (∀x. m(x, e) = x) ∧ "
...            "(∀x. m(inv(x), x) = e) ∧ m(a, b) = e → b = inv(a)")
>>> print(pf)
proof inv_uniq2: ∀m e inv a b. (∀x y z. m(m(x, y), z) = m(x, m(y, z))) ∧ (∀x. m(e, x) = x) ∧ (∀x. m(x, e) = x) ∧ (∀x. m(inv(x), x) = e) ∧ m(a, b) = e → b = inv(a)
  fix m e inv a b
  assume h1: ∀x y z. m(m(x, y), z) = m(x, m(y, z))
  assume h2: ∀x. m(e, x) = x
  assume h3: ∀x. m(x, e) = x
  assume h4: ∀x. m(inv(x), x) = e
  assume h5: m(a, b) = e
>>> pf.have("p", "m(inv(a), m(a, b)) = b",
...         by_steps(by_rewrite_asm("h1", reverse=True), by_rewrite_asm("h4"),
...                  by_rewrite_asm("h2"), by_auto()), using=["h1", "h4", "h2"])
>>> pf.have("q", "m(inv(a), m(a, b)) = inv(a)",
...         by_steps(by_rewrite_asm("h5"), by_rewrite_asm("h3"), by_auto()),
...         using=["h5", "h3"])
>>> pf.show(by_auto(same), using=["p", "q"]).verify()
True

```

**The domain.**  `∀` of this logic ranges over everything, so the
clock as `m := Lambda((x, y), Mod(x + y, 12))` makes the axiom
`∀a. m(a, 0) = a` false (`Mod(13, 12) ≠ 13`), and the instance of a
discharged theorem has a false assumption, which makes it useless.
Give the elements of the structure as a predicate, say `G`, and
relativize the axioms: `∀a. G(a) → m(a, e) = a`, `∀a b. G(a) ∧ G(b)
→ G(m(a, b))` (closure), `G(e)`, ...; then the theorems carry `G(a)`
too, and `G := Lambda(x, ...)` says which numbers are the elements.
(Lean has types for this.)

**Relativized axioms.**  The conditions `G(a)` of the axioms become
subgoals of each rewrite.  `side=` proves them on the spot with a
tactic (the ones that it cannot prove remain), so that the proof reads
as before.  (Without it, the rewritten subgoal comes last:
`index=-1`, and `by_auto(..., index=0)` proves one subgoal alone.)

```python
>>> m, inv = Function("m"), Function("inv")
>>> SG = {"m": m, "inv": inv, "e": Symbol("e")}
>>> def ax(name, s):
...     return Theorem(name, s, axiom=True, symbols=SG)
>>> RGROUP = [ax("clos", "∀a b. G(a) ∧ G(b) → G(m(a, b))"), ax("e_in", "G(e)"),
...     ax("inv_in", "∀a. G(a) → G(inv(a))"),
...     ax("assoc", "∀a b c. G(a) ∧ G(b) ∧ G(c) → m(m(a, b), c) = m(a, m(b, c))"),
...     ax("id_l", "∀a. G(a) → m(e, a) = a"), ax("id_r", "∀a. G(a) → m(a, e) = a"),
...     ax("inv_l", "∀a. G(a) → m(inv(a), a) = e"),
...     ax("inv_r", "∀a. G(a) → m(a, inv(a)) = e")]
>>> clos, e_in, inv_in, assoc, id_l, id_r, inv_l, inv_r = RGROUP
>>> side = by_auto(clos, e_in, inv_in)
>>> p_lem = Theorem("p_lem", "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b",
...     by_steps(by_rewrite(assoc, reverse=True, side=side),
...              by_rewrite(inv_l, side=side), by_rewrite(id_l, side=side)),
...     symbols=SG)
>>> pf = Proof("inv_uniq_G", "∀a b. G(a) ∧ G(b) ∧ m(a, b) = e → b = inv(a)",
...            symbols=SG)
>>> pf.have("p", "m(inv(a), m(a, b)) = b", by_auto(p_lem), using=["h1", "h2"])
>>> pf.have("q", "m(inv(a), m(a, b)) = inv(a)",
...         by_steps(by_rewrite_asm("h3"), by_rewrite(id_r), by_auto(inv_in)),
...         using=["h1", "h3"])
>>> inv_uniq_G = pf.show(by_auto(same), using=["p", "q"])
>>> gen_G = inv_uniq_G.discharge(RGROUP, over=["m", "e", "inv", "G"])

```

**Choosing subgoals.**  After `by_rewrite(assoc, reverse=True)`
without `side=`, the conditions come first and the rewritten subgoal
last.  Instead of counting, choose a subgoal by its form, in the way
of `match goal` of Coq's Ltac: the `index` of every tactic may be a
pattern, a string in the notation of `parse_formula`, where

  * `_` is any formula or term (each `_` anew), and `?x` is a
    metavariable, the same at each occurrence;
  * the names are those of the subgoal (its symbols, functions and
    predicates).  The proofstate renames bound variables (`b` may be
    `b3` after a rewrite), so a name `b` without a number at its end
    is any of `b`, `b1`, `b3`, ... in the subgoal, each occurrence
    anew (like a `_` for those symbols); `b3` is `b3` itself;
  * `⊢` (or `|-`) is the arrow of the subgoal: `P1 ∧ P2 ⊢ C` matches
    a subgoal `∀vs. H1 ∧ ... ∧ Hn → D` if `C` matches `D` and `P1`,
    `P2` match distinct premises among the `H`s in any order (the
    others are ignored); `⊢ C` is about the conclusion alone, and `X
    ⊢` is a subgoal with a premise `X`.  A pattern without `⊢` matches
    the conclusion or one of the premises, and an implication `P → C`
    also the subgoal as `P ⊢ C`; so `"(P(_) → Q(_)) ⊢"` is a subgoal
    with a premise `P(…) → Q(…)`, while `"P(_) → _"` is a subgoal
    with a premise `P(…)` or one with a premise (or conclusion) `P(…)
    → …`.  `∀x y. ...` names the bound variables `vs` in order
    (`∀x y. ⊢ C`);
  * `…(p)` (or `...(p)`) is a formula or a term that contains an
    instance of `p` somewhere, like `context` of Coq's Ltac; it may
    be nested and put anywhere, e.g. `…(G(…(inv(_))))` or `m(…(inv(_)),
    _) = _`; `…(p, q, ...)` contains instances of all of them at
    distinct places; `=` in it is the head of an equation, so `…(=)`
    is an equation somewhere and `…(=, a)` matches `a = e` (as
    `…(Q, a)` matches `Q(a)`).

A number with a pattern in a list, `["G(_)", 1]`, is the n-th of the
subgoals that match (from 0, negative from the end); `by_each` and
`by_enum` take all of them when there is no number.

```python
>>> side = by_auto(clos, e_in, inv_in)
>>> p2 = Theorem("p_lem2", "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b",
...     by_steps(by_rewrite(assoc, reverse=True),
...              by_rewrite(inv_l, "⊢ _ = b"),
...              by_rewrite(id_l, "⊢ m(e, b) = b"),
...              by_each(side, "⊢ G(_)")), symbols=SG)
>>> p2.verify()
True
>>> print(p2.explain().splitlines()[1])
  proof: rewrite_rev(assoc); rewrite(inv_l, index='⊢ _ = b'); rewrite(id_l, index='⊢ m(e, b) = b'); each(auto(clos, e_in, inv_in), '⊢ G(_)')
>>> p3 = Theorem("p_lem3", "∀a b. G(a) ∧ G(b) → m(inv(a), m(a, b)) = b",
...     by_steps(by_rewrite(assoc, reverse=True),
...              by_focus(by_steps(by_rewrite(inv_l), by_rewrite(id_l, index=-1)),
...                       "G(?x) ⊢ _ = ?x"),
...              by_each(side)), symbols=SG)
>>> p3.verify()
True

```

After the first rewrite, the main subgoal is `∀a3 b3. ... →
m(m(inv(a3), a3), b3) = b3`, and `"⊢ _ = b"` finds it (`⊢` for its
conclusion; `"_ = b"` would also take a premise).  As each `b` is
anew, `"⊢ m(e, b) = b"` would also match `m(e, b1) = b2`; to say "the
same", use a metavariable: `"G(?x) ⊢ _ = ?x"` above is the subgoal
whose conclusion has on the right a term that one of its premises
says is in `G`.

**Where, and is or contains.**  A pattern with no `⊢` is about the
whole subgoal: `"_ = _"` is a subgoal of which the conclusion or a
premise *is* an equation, and `"…(_ = _)"` (or `"…(=)"`) one of which
the conclusion or a premise *contains* an equation.  With `⊢` in
front it is about the conclusion alone: `"⊢ _ = _"` is a subgoal whose
conclusion is an equation, and `"⊢ …(_ = _)"` one whose conclusion
contains one, e.g. `a = e ∨ P(a)` (as the condition `("concl",
Equality)` below does).  The premises of a pattern `P ⊢ C` are among
the premises of the subgoal.  An `→` in a pattern is an implication
(which may be the subgoal itself, a premise, or inside them); an `→`
at the start or the end of a pattern is an error, as is `⊢` twice.
(Before 0.42.0 a pattern with no `→` was about the conclusion alone;
from 0.42.0 to 0.44.0, `→ C` was what `⊢ C` is now.)

```python
>>> from sympy_matrix_tools.logic_parser import match_pattern
>>> f = parse_formula("∀a. G(a) ∧ (∀c. G(c) → G(inv(c))) → a = e ∨ P(inv(a))",
...                   symbols=SG)
>>> [match_pattern(p, f) for p in ["_ = _", "…(_ = _)", "⊢ …(=)", "…(P(…(inv(_))))"]]
[False, True, True, True]
>>> [match_pattern(p, f) for p in ["G(_)", "⊢ G(_)", "…(inv(c))", "⊢ …(inv(c))"]]
[True, False, True, False]
>>> [match_pattern(p, f) for p in ["…(G(inv(c))) → _", "…(G(inv(?x))) ∧ G(?x) → _"]]
[True, False]

```

`…()` looks also under binders such as `∀c.`, where a name (`c`) or
`_` may stand for the bound variable; but a metavariable `?x` may not,
as it would leave its scope (the second `G(?x)` is outside `∀c.`).
`at=` takes `…()` in its pattern (`at="m(_, …(inv(_)))"` is a subterm
`m(…, …)` whose second argument contains `inv(…)`).

**Several at once.**  `…(p, q, ...)` is a formula or a term that
contains instances of `p`, `q`, ... at distinct places (none inside
another), in any order; a metavariable `?x` is the same in all of
them.  So `"…(a, b)"` is a subgoal that mentions both `a` and `b`
(`"…(a) ∧ …(b)"` is not: it is a conclusion that is an `∧`).

```python
>>> [match_pattern(p, f) for p in ["…(?x = e, P(inv(?x)))", "…(inv(_), inv(_))",
...                                "…(P(_), e)"]]
[True, False, True]

```

As `at=` rewrites in every subterm that its pattern matches, and
`…(a)` matches every subterm that contains `a` (the whole term too),
`at="…(a, b)"` is the whole term if it contains both; say where by
the shape around it: in `P(m(f(a), f(b)), k(f(a) + f(b)))`,
`at="k(…(a, b))"` is `k(…)` alone, and `at="m(…(a), …(b))"` is
`m(…)` alone.

**In the arguments.**  An application whose only argument is `…()`,
such as `Q(…(a))`, is `Q` applied to arguments, however many, that
contain `a` somewhere: it matches `Q(c, m(a))` as well as `Q(m(a))`
(`Q(_, …(a))` would say which argument).  `Q(…(a, b))` is `Q` with
`a` and `b` at distinct places in its arguments, and `m(…(a))` is the
same for a function.  `…(Q, a)` also matches `Q(c, m(a))` (the
predicate `Q` is an argument of the `PredApply` inside), but there
`a` need not be an argument of `Q`.

```python
>>> g = parse_formula("P(b) ∧ Q(c, m(a, d)) → R(a)", symbols=SG)
>>> [match_pattern(p, g) for p in ["Q(…(a)) → _", "Q(…(b)) → _", "Q(…(a, c)) → _",
...                                "Q(…(m(…(d)))) → _", "Q(…(?x)) → R(?x)"]]
[True, False, True, True, True]

```

The conditions of the older interface remain: an `index` may also be

  * a type, which the subgoal contains (`Equality`), or a pattern
    with `Wild`s, which it matches by higher-order unification
    (`G(inv(?w))` as `PredApply(G, inv(w))`);
  * `("name", "b")`: the subgoal has a variable named `b` (or `b3`);
  * `("concl", c)` or `("prem", c)`: its conclusion, or one of its
    premises, meets `c`; `("not", c)`, `("or", [c1, c2])`,
    `("sub", c)` (it or an argument meets `c`); `("match", "...")`
    is the same as the pattern `"..."`;
  * a list (or a tuple) of conditions, which must all hold, with a
    number in it for the n-th match: `[("concl", Equality), -1]` is
    the last subgoal whose conclusion contains an equation, and
    `[("not", "G(_)"), "…(inv(_))"]` the first that is not `G(…)` and
    contains `inv(…)`.

A string is a pattern everywhere in these conditions (before 0.25.0, it
was the name of a symbol, now `("name", ...)`).  A list or a tuple
means the same, also in `by_induct`, whose several subgoals of one
induction are given by `joint=`.

**Rewriting where you point.**  `at=` is the region of a rewrite,
`occurrence` what is rewritten in it, and `asm=` rewrites a premise
instead of the conclusion.  `at=` chooses among the subterms, and
`asm=` among the premises, as `index` does among the subgoals: a
pattern of a term or of a formula (`at="P(_)"` is inside `P(…)`, a
predicate), `at=["F(_)", 1]` for the second region `F(…)` (in preorder),
or a condition (`asm` also takes a number, the premise itself, or in a
`Proof` the name of a fact).  So `index`, `asm`, `at` and `occurrence`
choose the subgoal, the premise, the region and the occurrences, and
combine:

```python
>>> S2 = dict(SG, F=Function("F"))
>>> mab = Theorem("mab", "m(a, b) = c", axiom=True, symbols=S2)
>>> z = make_proofstate(parse_formula("P(F(m(a, b)), m(a, b))", symbols=S2))
>>> for t in [by_rewrite(mab), by_rewrite(mab, at="F(_)"),
...           by_rewrite(mab, occurrence=1)]:
...     print(formula_str(get_syms_prems_concl(t(z))[1][0]))
P(F(c), c)
P(F(c), m(a, b))
P(F(m(a, b)), c)
>>> mxy = Theorem("mxy", "∀x y. m(x, y) = n(x)", axiom=True, symbols=S2)
>>> z = make_proofstate(parse_formula("P(m(a, b), m(c, d))", symbols=S2))
>>> for t in [by_rewrite(mxy), by_rewrite(mxy, occurrence="any")]:
...     print(formula_str(get_syms_prems_concl(t(z))[1][0]))
P(n(a), m(c, d))
P(n(a), n(c))
>>> k = Symbol("k", integer=True, nonnegative=True)
>>> FS = {"F": Function("F"), "k": k}
>>> F_step = Theorem("F_step", "∀k. F(k + 2) = F(k + 1) + F(k)", axiom=True,
...                  symbols=FS)
>>> z = make_proofstate(parse_formula("∀k. F(k + 3) = F(k + 2) + F(k + 1)",
...                                   symbols=FS))
>>> print_proofstate(by_rewrite(F_step, at="F(k + 2)")(z), pretty=True)
prem 0: ∀k. F(k + 3) = F(k) + 2*F(k + 1)
gl*: ∀k1. F(k1 + 3) = F(k1 + 1) + F(k1 + 2)
>>> z = make_proofstate(parse_formula("∀x. G(m(e, x)) ∧ G(x) → G(inv(x))",
...                                   symbols=SG))
>>> print_proofstate(by_rewrite(id_l, asm="G(m(_, _))")(z), pretty=True)
prem 0: ∀x. G(x) ⊢ G(inv(x))
prem 1: ∀x1. G(x1) ∧ G(m(e, x1)) ⊢ G(x1)
gl*: ∀x2. (G(x2) ∧ G(m(e, x2))) → G(inv(x2))

```

`at=["F(_)", 2]` would also choose `F(k + 2)` here (the places are in
SymPy's order of terms: `F(k + 3)`, `F(k + 1)`, `F(k + 2)`; at
`F(k + 1)` the equation does not match), but the pattern says more
plainly what is meant.

Without `at=`, the rewrite by `F_step` would replace `F(k + 3)` (by
`?k := k + 1`) and prove the goal at once.  In the last example, the
second subgoal is the condition `G(x)` of `id_l`, under the original
premises.  `by_rewrite(mxy)` takes the first instance `m(a, b)`;
`by_repeat(by_rewrite(mxy))` would rewrite `m(c, d)` next.

A subterm under a binder whose variable it contains, e.g. `m(e, c)`
in a premise `∀c. Q(m(e, c))`, is not rewritten: the step would not
be an instance of `s = t ∧ P(t) → P(s)` (under `∀c` it needs
`∀c. s(c) = t(c)` and the premises in that context).  Eliminate the
`∀` first (with `by_rule`, or `instance` in a `Proof`); `"all"`
fails on such a subterm.

**Choosing by shape, premises too.**  An `at=` whose outer pattern has
`⊢` (or the outer of `("in", ...)` has it) chooses by the shape of the
subgoal, as `index` does, and its regions are the sides written: `"⊢
C"` is the conclusion (if it matches `C`), `"X ⊢"` the premises that
match `X`, and `"X ⊢ C"` both; `"_ ⊢"` is all the premises, and `"_ ⊢
_"` the whole subgoal.  So a premise is rewritten without `asm=`.  `⊢`
is only the arrow of the subgoal, never an `→` inside it.  A number
in a list picks one of the regions (`["P(_) ⊢", -1]`), and `("in",
...)` looks inside them.  Without `index`, such an `at=` chooses the
first subgoal where it applies.

```python
>>> fg = Theorem("fg", "∀x. f(x) = g(x)", axiom=True)
>>> zs = make_proofstate(parse_formula("(S(f(e)) → T(f(e))) ∧ "
...                                    "((P(f(a)) → Q(f(b))) → R(f(c)))"))
>>> for place in ["⊢ R(_)", ("in", "(P(_) → Q(_)) ⊢", "P(_)"), "_ ⊢ R(_)",
...               ("in", "⊢ T(_)", "T(_)")]:
...     zr = by_rewrite(fg, at=place)(zs)
...     print([formula_str(g) for g in get_syms_prems_concl(zr)[1]])
['S(f(e)) → T(f(e))', '(P(f(a)) → Q(f(b))) → R(g(c))']
['S(f(e)) → T(f(e))', '(P(g(a)) → Q(f(b))) → R(f(c))']
['S(f(e)) → T(f(e))', '(P(g(a)) → Q(f(b))) → R(f(c))']
['S(f(e)) → T(g(e))', '(P(f(a)) → Q(f(b))) → R(f(c))']
>>> by_rewrite(fg, at=("in", "⊢ R(_)", "P(_)"))(zs) is None
True

```

The first is the conclusion `R(…)`, the second `P(…)` in the premise
`P(…) → Q(…)`, the third the whole subgoal whose conclusion is
`R(…)` (where the first instance is `f(a)`; `occurrence="any"` would
rewrite them all), and the fourth the conclusion of the first subgoal (chosen as
the first where `at=` applies).  `P(…)` is not in the conclusion
`R(…)`, so the last fails.  Inside a region, an `→` is an
implication.  With `asm=`, `at=` stays inside that premise, and `⊢`
there is an error.

**Finite models.**  The instance of a discharged theorem is printed as
written: the axioms of the model that remain, then the theorem.  On a
finite domain, `by_enum()` proves a subgoal `∀a b. Contains(a, S) ∧
Contains(b, S) ∧ ... → C` by computing it for every element (a finite
conjunction; SymPy's computation is trusted, as with `by_cas`).  So
"the axioms hold in the model, hence the theorem does" is a proof in
the logic: `explain()` no longer lists the group axioms.

```python
>>> clock = gen_G.instance(m=Lambda((x, y), Mod(x + y, 12)), e=0,
...     inv=Lambda(x, Mod(-x, 12)), G=Lambda(x, Contains(x, Range(12))))
>>> print(formula_str(clock.given))  # doctest: +NORMALIZE_WHITESPACE
((∀a. Contains(a, Range(0, 12, 1)) → Mod(a, 12) = a) ∧
 (∀a. Contains(a, Range(0, 12, 1)) → Contains(Mod(-a, 12), Range(0, 12, 1))) ∧
 (∀a b. (Contains(a, Range(0, 12, 1)) ∧ Contains(b, Range(0, 12, 1))) →
   Contains(Mod(a + b, 12), Range(0, 12, 1)))) →
 (∀a b. (Contains(a, Range(0, 12, 1)) ∧ Contains(b, Range(0, 12, 1)) ∧
   Mod(a + b, 12) = 0) → b = Mod(-a, 12))
>>> th = Theorem("inv_uniq_clock", "∀a b. Contains(a, Range(12)) ∧ "
...     "Contains(b, Range(12)) ∧ Mod(a + b, 12) = 0 → b = Mod(-a, 12)",
...     by_steps(by_rule(clock), by_enum()), symbols={"Contains": Contains})
>>> th.verify()
True
>>> print(th.explain())  # doctest: +ELLIPSIS
theorem inv_uniq_clock: ...
  proof: rule(inv_uniq_G.discharged[m := Lambda((x, y), Mod(x + y, 12)), ...]); enum()
  axioms: same
  theorems: p_lem, inv_uniq_G
  verified: yes

```

`Contains` must be given in `symbols` (or written in brackets,
`[Contains(a, Range(12))]`); otherwise the parser reads it as a
predicate variable.  For the nonzero numbers, `G := Lambda(x, Ne(x,
0))` leaves the closures `Ne(a, 0) ∧ Ne(b, 0) → Ne(a*b, 0)` and
`Ne(a, 0) → Ne(1/a, 0)`, which are facts about numbers: state them as
axioms.

**Matrices.**  For a group of matrices, write the same axioms with
2×2 `MatrixSymbol`s for the variables, `MatrixFunction("m", 2, 2)`
and `MatrixFunction("inv", 2, 2)` for the operations and a
`MatrixSymbol` `E` for the identity; the proofs are the same.
`discharge` keeps the shapes (a matrix function becomes a `MatApply`),
and an instance can put `m := Lambda((P, Q), P*Q)`, `E := Identity(2)`,
`inv := Lambda(P, P.I)` and `G := Lambda(P, Contains(P, D4))` for the
eight symmetries `D4` of a square (a `FiniteSet` of explicit
matrices).  Then `by_steps(by_rule(instance), by_enum(), by_auto())`
proves the theorem about `D4` in about two seconds (tests/test_fol.py,
`test_relativized_models`).  `discharge` raises `ValueError` if SymPy
would compute an axiom or the theorem away after the conversion.

**Replacing an axiom by a theorem (cut).**  An axiom that a theorem
rests on can be moved into its assumptions and satisfied later, in
two ways:

  * by a model: `discharge(axioms, over)`, then `instance` with the
    values, then a proof that the values satisfy the axioms (e.g.
    `by_enum()` on a finite domain), as above;
  * by a theorem: `th.cut(axiom, proved)` replaces the axiom by a
    theorem `proved` that gives its statement (the cut rule).  It is
    `th.discharge([axiom], over=[])`, which is `axiom → th` (with no
    `∀` when `over` is empty), and modus ponens; `proved` may also be
    more general than the axiom (it must give it by `by_auto`, checked
    when the result is verified).  `th.cut({a1: p1, a2: p2})` replaces
    several axioms at once, as `th.cut(a1, p1).cut(a2, p2)` does one
    after another.

So a theorem proved from an axiom (e.g. `ext` stated as an axiom) need
not be proved again when the axiom is proved later: `explain()` of the
cut theorem lists the axioms of the proof instead of the axiom.  If
that proof rests on the axiom itself (a circle, e.g. `psi_sq` proved
again from `psi_pow`, which was proved from `psi_sq`), the axiom
stays among the axioms, `explain()` adds a line `circular: psi_sq :=
psi_sq_again, which rests on psi_sq`, and a warning says so.  The same
holds for `given` (below).

```python
>>> same_thm = Theorem("same_thm", "∀x y z. x = y ∧ x = z → y = z",
...                    by_steps(by_rewrite_asm(0, reverse=True), by_auto()))
>>> inv_uniq_c = inv_uniq.cut(same, same_thm)
>>> inv_uniq_c.verify()
True
>>> print(inv_uniq_c.explain())
theorem inv_uniq.cut: ∀a b. m(a, b) = e → b = inv(a)
  proof: cut(inv_uniq, same := same_thm)
  axioms: assoc, inv_l, id_l, id_r
  theorems: inv_uniq, same_thm
  verified: yes

```

**Hypotheses that remain after an instance (given).**  When the
values of an instance do not make the hypotheses of a discharged
theorem `True` by SymPy's computation, `instance(..., given=...)`
discharges them on the spot by modus ponens, and the result is the
theorem of the conclusion alone.  The same works for the premises
written in a theorem (`∀xs. H1 ∧ H2 → C`, the premises of the
outermost `→`), and for the axioms that the theorem rests on, which
are replaced as by `cut` (so `th.instance(given={ax: ax_thm})` is
`th.cut(ax, ax_thm)`, with or without values).  `given` is either

  * a dict from the hypotheses or axioms to a theorem that gives it
    (its statement, or one that gives it as a rule: `by_rule` and then
    the assumptions; for more, write `by_auto(thm)`) or a tactic that
    proves it on the spot.  A key is an axiom (or its
    name): a hypothesis of a discharged theorem or an axiom that the
    theorem rests on; a number of a hypothesis in the order written
    (`given={0: ...}`); or a pattern that matches hypotheses before the
    values are put in (`given={"_ = _ + 1": ...}`).  The proofs run
    when the result is verified (`ProofError` names it, e.g.
    `r.given.psi_sq`, and shows its goal).  A hypothesis without a
    given remains in the result (`H → C`);
  * or one theorem or tactic, which is tried at once on every
    hypothesis that remains and every axiom that the theorem rests on
    (except those that the given rests on itself).  A theorem is tried
    in the quick way above; `by_auto` searches only when the given is
    a tactic that says so, and it may take minutes on many axioms
    (about 0.1 seconds per node of its search).  Those that it
    proves are discharged, the others remain.  It is a `ValueError` if
    it proves nothing and SymPy has computed no hypothesis away, and a
    warning if only SymPy has.

The hypothesis is the one after the values are put in (here
`(1 - phi)**2 = 2 - phi`), closed by `∀` over the variables of the
values that it mentions.  A given for a hypothesis that SymPy has made
`True` is ignored with a warning.  `explain()` shows the steps
(forall elimination, modus ponens `mp(...)` and `cut(...)`) and the
proof of each given made on the spot, and the axioms that these proofs
use are listed.

```python
>>> phi, psi = symbols("phi psi")
>>> T = {"phi": phi, "psi": psi}
>>> phi_sq = Theorem("phi_sq", "phi**2 = phi + 1", axiom=True, symbols=T)
>>> psi_sq = Theorem("psi_sq", "psi**2 = psi + 1", axiom=True, symbols=T)
>>> psi_two = Theorem("psi_two", "psi**2 - psi = 1",
...                    by_steps(by_rewrite(psi_sq), by_cas("expand")), symbols=T)
>>> g = psi_two.discharge([psi_sq], over=["psi"])
>>> g.instance(psi=1 - phi, over=[])
instance psi_two.discharged[psi := 1 - phi]: (1 - phi)**2 = 2 - phi → phi + (1 - phi)**2 - 1 = 1
>>> r = g.instance(name="r", psi=1 - phi, over=[], given={psi_sq: by_steps(
...     by_cas("expand"), by_rewrite(phi_sq), by_cas("expand"))})
>>> r.verify()
True
>>> print(r.explain())
theorem r: phi + (1 - phi)**2 - 1 = 1
  proof: mp(psi_two.discharged[psi := 1 - phi], r.given.psi_sq)
  given psi_sq: r.given.psi_sq
    (1 - phi)**2 = 2 - phi
    proof: cas(expand); rewrite(phi_sq); cas(expand)
  axioms: phi_sq
  theorems: psi_two
  verified: yes

```

The premises of a theorem as written:

```python
>>> w = Theorem("w", "∀psi. psi**2 = psi + 1 → psi**2 - psi = 1",
...             by_steps(by_rewrite_asm(0), by_cas("expand")), symbols=T)
>>> r = w.instance(name="r", psi=1 - phi, over=[], given={0: by_steps(
...     by_cas("expand"), by_rewrite(phi_sq), by_cas("expand"))})
>>> r.verify()
True
>>> print(r.explain())
theorem r: phi + (1 - phi)**2 - 1 = 1
  proof: mp(w[psi := 1 - phi], r.given.0)
  given 0: r.given.0
    (1 - phi)**2 = 2 - phi
    proof: cas(expand); rewrite(phi_sq); cas(expand)
  axioms: phi_sq
  theorems: w
  verified: yes

```

`over=[]` keeps `phi` free: by default the new symbols of the values
are bound by `∀`, and `∀phi. (1 - phi)**2 = 2 - phi` is false.  (In a
theorem that mentions `phi` already, it stays free.)  Like `cut`, the
result is verified by `verify()`.

An axiom replaced at once (as `cut`), here the axiom `same` of
`inv_uniq` by `same_thm`, without a key:

```python
>>> inv_uniq_g = inv_uniq.instance(name="inv_uniq_g", given=same_thm)
>>> inv_uniq_g.verify()
True
>>> print(inv_uniq_g.explain())
theorem inv_uniq_g: ∀a b. m(a, b) = e → b = inv(a)
  proof: inv_uniq; cut(same := same_thm)
  given same: same_thm
  axioms: assoc, inv_l, id_l, id_r
  theorems: inv_uniq, same_thm
  verified: yes

```


## Remarks

  * The trusted base includes SymPy's automatic evaluation, e.g.
    `Implies(A, A)` is `True` at once, and the computations of
    `by_cas`, `Theorem.cas` and ledger theorems.
  * `auto` is not complete; a long proof may need larger `depth` and
    `max_nodes`.  A proof step takes about 0.1 seconds.
  * A bound variable may be in the shape of a matrix bound with it
    (`∀k M.` with `M` of shape `(k + 1)×(k + 1)`, since 0.37.0; see
    "Induction on the size of matrices").  A matrix whose shape has a
    bound variable but which is not bound with it (`∀k. Q(M)`) is a
    `ValueError`.
  * A variable of a theorem with assumptions (`real=True`) matches
    only terms that SymPy knows to satisfy them: an entry `M[i, j]` is
    not known to be real.  When a rewrite fails for this reason, the
    error says so; write such variables without assumptions.
  * A candidate step whose instance SymPy refuses, e.g. `[1/x > 0]`
    with `x := 0` (`zoo > 0` raises `TypeError`), is skipped.  So is
    unifying `∀A B x. ...` (matrices) with `∀s t r. [s <= t] ∧ ...`
    (numbers): a matrix variable is bound only to a matrix variable
    of its shape (before 0.33.0, `by_auto(le_tr)` stopped with
    `TypeError: Invalid comparison of non-real`).
  * `by_linarith` trusts SymPy's `expand` (to check its certificate),
    `cancel` (of the products, as `x/x = 1`: the terms of the premises
    are taken to be defined) and the assumptions of symbols; the search (Fourier-Motzkin
    elimination with exact fractions) is not trusted.  It may give up
    on many relations (`max_rows=4000`).
  * `by_auto(div)` with `div: ∀a b c. [a > b] ∧ [c > 0] → [a/c > b/c]`
    does not find `a/c` in `e*n` (unification does not divide); give
    the terms by `div.instance(a=..., b=..., c=...)`.
  * In 0.5.0, an unsound behavior of `remove_trivial_assumptions` was
    fixed: bound variables of a premise were dropped and could be
    unified with outer metavariables.
