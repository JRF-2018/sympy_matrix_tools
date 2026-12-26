# Changelog

All notable changes are recorded here.  The format is based on
[Keep a Changelog](https://keepachangelog.com/).  Each version is
tagged as `vX.Y.Z` on GitHub.


## [0.79.1] - 2026-12-26

### Fixed
- `by_rule` (and any resolution) did not end when the conclusion of the
  rule and the subgoal were long `∧` that do not match, e.g. a
  conjunction of `∃` statements that differ in one part, depending on
  the order of the subgoals.  A long `∧` with metavariables is matched
  in any order now, not only in the order of its parts.


## [0.79.0] - 2026-12-26

### Added
- `by_cases("[t <= a]")` splits a subgoal into the cases of a formula
  and its negation (`by_cases` of Lean); for a relation of numbers the
  other case is `a < t`.
- `by_subst("z = u")` eliminates a variable by an equation among the
  premises (`subst` of Lean).
- `by_linarith(products=True)` also multiplies equations by terms:
  `z = u ∧ [S*z < g] → [S*u < g]`.
- `by_linarith(inst=True)` and `by_auto(arith=True)` use the negated
  conclusion for the premises of the instances:
  `y = 1 ∧ ([S < g] → y = 0) → [g <= S]`.
- When `by_auto` fails, it says which rules are missing (`disjI1` and
  `disjI2` for a `∨` of the conclusion, `botE` for contradictory
  premises, `safe=SAFE` for a `∨` among the premises), and suggests
  `by_cases` for premises about two complementary cases.
- A warning when a search of `by_auto` takes more than 30 s, and when
  `by_have` is given an `∨` that SymPy computes to True.

### Changed
- `by_simp("*")` uses the equations among the premises with the larger
  left sides first: with `T(0) = 1` and `F(T(0)) = b`, `F(T(0))`
  becomes `b` whatever the order of the premises.  (A proof that
  depended on the order could fail in 0.78.0.)

### Fixed
- `by_safe` takes `a > b` and `b < a` for the same premise.
- A finished proof of a conjunction of many `∃` statements was refused
  ("the proof proved ...") because the bound variables were numbered
  in another order.


## [0.78.1] - 2026-12-25

### Added
- `explain()` says also for `by_linear_combination` when a coefficient
  cancels a denominator `L` of an equation and the premises do not
  show `L ≠ 0` (0.78.0 did for `by_polyrith`).


## [0.78.0] - 2026-12-25

### Added
- `by_field_simp(asm="h1")` clears the denominators of a premise
  (`field_simp at h1` of Lean).
- `by_polyrith` also clears the denominators of the equations.  When a
  coefficient cancels a denominator `L` and the premises do not show
  `L ≠ 0`, `explain()` says so.

### Changed
- The index `i` of the premises `∀i. ...` of the pack `sums`
  (`sum_le_sum`, `sum_lt_sum`, `single_le_sum`, ...) is an integer, so
  that a premise about the integers `i` applies to the subgoal (it did
  not since 0.75.0).

### Fixed
- `by_simp("*")` and `by_simp_only("*")` took the number of a premise
  for that of an equation: with a relation such as `[0 < L]` before
  the equations they made no progress, or used another equation than
  the one that `explain()` shows.
- Rewriting with `occurrence="any"` (also `by_simp`) left a product in
  a product, `d*(m/L)`, which is not equal to `d*m/L`.
- `by_polyrith(max_degree=3)` failed without a reason when a variable
  and its inverse occur (`L*(1/L)` was counted as a monomial besides
  1).


## [0.77.0] - 2026-12-23

### Changed
- `cite=` takes a Theorem, e.g. `cite=nats.nat_induct`, for a fact
  stated again in other words: it is checked both ways, as `same_as=`
  of 0.76.0, which is removed (write `cite=` instead).  `explain()`
  shows `restates: nats.nat_induct (checked both ways)`.  A string is
  the source of an axiom, as before.

### Fixed
- `axiom=True, cite=nats.nat_induct` took any statement as an axiom
  with that source, without a check.  It is an error now.


## [0.76.0] - 2026-12-23

### Added
- `Theorem(name, statement, same_as=th)` states the fact `th` (e.g.
  `nats.nat_induct`) again in other words.  It is proved from `th`,
  and `th` from it, when it is made; it adds no axiom.  `>=` and `<=`
  may be exchanged.  `proof=` and `converse=` give the two proofs when
  `by_auto` does not find them.  `explain()` shows `same as:`, and a
  proof that uses it still cites the source of `th`.

### Fixed
- When `by_auto` fails, the advice to write `∀a.` before a rule is
  given only for a proved lemma, and not for a symbol that is free in
  an axiom that the lemma rests on, for `⊥`, or for a predicate.  It
  was wrong for a constant of a theory: `∀e a. m(e, a) = a` is false
  for the unit `e` of a group.


## [0.75.0] - 2026-12-22

### Fixed
- Soundness: a theorem about the natural numbers (a variable with
  `integer=True, nonnegative=True`) could be used for a real, an
  integer or a plain variable.  `by_induct(nats.nat_induct, "x")`
  proved `P(0) ∧ (∀x. P(x) → P(x + 1)) → (∀x. P(x))` for a real `x`,
  and so `⊥` from true premises.  The same held for `∀n` premises,
  the witness of `∃n` (`by_use("1/2")`, `exI`), `∀n` and `∃n` inside
  formulas taken for `∀x` and `∃x`, and `instance(n=x)`.  Now the
  term must be known to have the sign of the variable and to be an
  integer if it is (module `kinds`).

### Added
- The premises of the subgoal show the kind of a term: `x ∈
  S.Naturals0`, `S.Naturals`, `S.Integers`, `Range(a, b)`, `{0, 1}`
  (also `mem` of ZF), `[x > 0]`, ...  So induction works on `∀x. x ∈
  S.Naturals0 → P(x)` with a plain `x`, and `by_rewrite` with a rule
  about positive numbers under `[x > 0]`.
- `exI`, `exE` and other rules about any domain work for the domain
  of the quantifier; a witness taken out of `∃n` is a natural number.

### Changed
- `th.instance(n=x)`, where `x` is not known to be of the kind of
  `n`, has the premise that it is (`x ∈ S.Naturals0 → ...`), and
  raises `ValueError` when it is known not to be.
- A proof by induction on a variable without assumptions fails with
  the rule of `nats`; the message says what to add.


## [0.74.0] - 2026-12-22

### Added
- `by_linarith(inst=True)`: the premises `∀ws. H → Q` and `H → Q`, and
  facts with variables, are used at the terms of the subgoal, found by
  matching (module `instances`); `inst=[terms]` gives more terms.
  `explain()` shows the instances used.
- `by_auto(arith=True)`: the search removes the subgoals that
  `by_linarith(inst=True)` proves.  A bistability theorem that took
  25 s with a transitivity lemma takes 0.03 s.
- `by_safe(index=None, cases=False)` (`clarify`, `safe` of Isabelle):
  takes the subgoals apart by the safe rules and leaves the rest.
- `by_positivity` accepts a sum whose sign follows from the premises
  by linear arithmetic, also inside a term: `1 - p > 0` from `p < 1`,
  `p*(1 - p) > 0`.
- Messages: `by_auto` says what the safe steps leave; `by_rule` and
  `by_auto` say when a rule fails only by the assumptions of a
  variable (a real `m` and `Sum(...)/n`, where `n` may be 0);
  `by_have` names the symbols that are not in the subgoal (`z(i)`
  where the index is `k`), and `by_sum_congr` passes on why its
  tactic failed.

### Fixed
- `A ↔ B` without variables was not split into two subgoals, as `∀a.
  (A ↔ B)` was.
- `by_linear_combination` and `by_polyrith` took sums that differ in
  the names of their indices for different terms.
- `by_sum_congr(tac)` failed when SymPy computes the relation of the
  summands to `True`.
- `by_auto` stopped with an `IndexError` of SymPy for a candidate with
  the identity function as an argument; the candidate is skipped.


## [0.73.1] - 2026-12-21

### Fixed
- The levels: an equation of two heads (`mem2 = mem`) now makes their
  argument places and values one, so `mem2 = mem` with the bridge and
  `¬mem2(x, x)` is refused (it was accepted, though no tactic could
  rewrite the head; found by Gemini).

### Added
- Tests: the summary of levels through a chain of theorems (a lemma
  with `mem(x, x)` only in its proof, used by a second, used with the
  bridge by a third: refused), and that a predicate `T(0)` and a term
  `T(0)` are not identified by `by_auto`.


## [0.73.0] - 2026-12-21

### Fixed
- Soundness: the levels of 0.72.0 let a constant take any level at
  each use, so a "bridge" axiom `∀A x. x ∈ A ↔ A(x)` (sets of ZF also
  as predicates) gave `⊥`, with `∀x. d(x) ↔ ¬(x ∈ x)` or with a
  universal predicate and the Russell lemma of ZF (counterexamples by
  Gemini).  Now each argument place and the value of a function have
  a level, a constant (an undefined function, or a free symbol applied
  such as `mem`) has the same levels at every use in a proof, and a
  proof is checked with its statement, the theorems it uses (each
  keeps a summary of the levels its proof put on the constants,
  `Theorem.strata_summary()`) and its steps together.  `=` stays
  per equation, so `f = g` and `x = y` can be in one proof.
- An application `T(e)` made from a function variable lifted bare (a
  term) did not unify with `T(x)` as a formula, so `by_auto` did not
  prove `(∀x. T(x)) → (∀e. e ∈ T)` with `∀A x. A(x) → x ∈ A`.

### Changed
- A constant applied without axioms that fix it may give a function:
  `iterate(T, 0, T) = T ∧ Q(T(x))` alone is stratified (with the
  axioms of `nats`, it is refused as before).


## [0.72.0] - 2026-12-21

### Fixed
- Soundness: `x(x)` could still be made indirectly, by an instance
  (`∀P. ∃R. ∀x. R(x) ↔ ¬P(x, x)` at `P := λa b. a(b)` gave Russell's
  set) or a rewriting (`iterate(T, 0, x) = x` at `x := T` gave
  `T(T)`).  A check of levels (strata) now gives each variable a level
  from its uses, as a simple type theory would, and refuses a formula
  without them where it is read, as the statement of a Theorem
  (instances, cut, discharge) and after every step of a proof; `auto`
  does not take such a step.  It holds whatever rule made the formula.

### Added
- `sympy_matrix_tools.strata`: `stratify_problem(f)` (None, or why
  not, e.g. "T above T"), `check_stratified(f)` and
  `StratificationError`.


## [0.71.1] - 2026-12-21

### Fixed
- A function `T = Function("T")` in `symbols` written bare, as an
  argument (`iterate(T, n, x)`), gave SymPy's TypeError "expecting an
  expression, not UndefinedFunction"; it is now a `FormulaSyntaxError`
  that says to leave `T` out of `symbols` (then `T` is a function
  variable, applied and bare).


## [0.71.0] - 2026-12-21

### Added
- `by_linarith` reads a premise `x ∈ S.Naturals0` (`x >= 0`),
  `S.Naturals` (`x >= 1`), `Range(a, b)` and a finite set of numbers
  (`min <= x <= max`).  For `by_omega` these and `x ∈ S.Integers` also
  make `x` an integer (`explain()` says so), and `by_omega` proves a
  conclusion `n ∈ S.Naturals0`, `n ∈ S.Naturals`, `n ∈ S.Integers`,
  `n ∈ {3, 4, 5}` or `n ∈ Range(...)` of an integer `n` by refuting
  each part of the complement.
- The sets of numbers in the pack `sets`: `mem_nat0_of_mem_nat`,
  `mem_int_of_mem_nat0`, `mem_nat0_of_int_nonneg`, `mem_nat_of_int_pos`
  (proved by `by_omega`), `mem_rat_of_mem_int`, `mem_real_of_mem_rat`
  (cited axioms), `mem_real_of_mem_int`; and in `zf` with `⊆` folded:
  `Nat_subset_Nat0`, `Nat0_subset_Int`, `Int_subset_Rat`,
  `Rat_subset_Real`, `Int_subset_Real`.


## [0.70.0] - 2026-12-20

### Added
- The sets of ZF with atoms (`sympy_matrix_tools.facts.zf`, `ZF`).
  With `symbols=ZF`, a set is a term and `x ∈ A` is the predicate
  `mem(x, A)`, so sets may have sets as elements and be arguments of
  functions.  `parse_formula` reads `A ∪ B`, `A ∩ B`, `A ∖ B`, `A × B`,
  `Pow(A)`, `⋃F`, `⋂F`, `∅`, `{x ∈ A | φ(x)}` (separation),
  `{f(x). x ∈ A}` and `image(f, A)` (replacement), `pair(a, b)`, also in
  the arguments of functions, and `A ⊆ B` as the predicate `subset(A,
  B)`; `formula_str` shows them as written.  The sets of SymPy are sets
  of atoms (`Contains`).  `Aᶜ`, `univ`, `{x | φ}` without a bound set,
  `preimage` and equations with a set of SymPy are errors.
- The pack `zf`: the rules of Isabelle/ZF with their names (`subsetI`,
  `equalityI`, `UnI1`, `UnE`, `CollectI`, `CollectD2`, `RepFunE`,
  `UnionI`, `InterI`, `SigmaI`, `Pair_inject`, `emptyE`, `mem_irrefl`,
  ...) and the iff forms (`subset_iff`, `Un_iff`, `separation`,
  `RepFun_iff`, `Union_iff`, `Inter_iff`, `extension`, ...).
- `by_mem_unfold(index=None)`: read the memberships and inclusions of
  the sets of ZF by the iff forms, for `by_tauto()` or `by_auto()`.
- `by_use("w", index=0)` (`use` of Lean): the witness of an `∃` goal.
- Examples in docs/fol.md ("Sets of ZF"): the algebra of sets,
  Russell's paradox as a theorem, and the theorem of Knaster and
  Tarski on a power set.

### Fixed
- Soundness: a variable applied to itself (`x(x)`) is an error in
  `parse_formula`, and a substitution that makes one is refused.  With
  the predicates as sets, `∃R. ∀x. R(x) ↔ ¬x(x)` was provable.
- The higher-order unification tries the projections of Huet for a
  metavariable applied to terms that are not bound variables
  (`?T(L, F1, X1)` and `F1(L)` of a lifted function variable), after
  the structural unification.
- A subgoal `∀X. True` left by `alpha_trivial` (premise and conclusion
  equal up to the names of bound variables) is now proved.


## [0.69.0] - 2026-12-20

### Added
- Sets read in membership: a set variable `A` is a predicate and `x ∈
  A` is `A(x)` (`Set α = α → Prop` of Lean).  `parse_formula` reads
  `x ∈ A ∪ B`, `A ∩ B`, `A ∖ B`, `Aᶜ`, `{y | φ}`, `{y ∈ A | φ}`,
  `image(f, A)`, `preimage(f, A)`, `∅`, `univ`, and `A ⊆ B` and `A = B`
  of sets (`∀x. ... → ...`, `∀x. ... ↔ ...`).  The sets of SymPy stay
  `Contains`.
- `by_tauto()` (`tauto` of Lean): a propositional tautology, its atoms
  (`P(x)`, `x > 0`, `∃y. ...`) kept whole, decided by SymPy's
  `satisfiable`.  The algebra of sets (De Morgan, distributivity, ...)
  is such.
- The pack `facts.sets`: `subset_trans`, `subset_antisymm`,
  `union_subset`, `subset_inter`, `image_subset`, `preimage_mono`,
  `subset_preimage_image`, ... (proved, with the Mathlib names in
  `cite=`), the cited `image_preimage_subset` and `image_union`, and
  `mem_Icc_of`, `mem_Ico_of`, `mem_Ioc_of`, `mem_Ioo_of`, `mem_pair`
  for SymPy's intervals and pairs.  `Pack.lemma` takes `cite=`.
- `by_linarith` reads a premise `x ∈ Interval(a, b)` as its bounds.

### Fixed
- `by_auto(..., safe=SAFE)` with a rule whose conclusion and a premise
  are both `∃` (`image_subset`) failed as a whole, because the
  elimination form of the rule could not be proved; such a rule has no
  elimination form now.

## [0.68.0] - 2026-12-20

### Added
- `facts.by_sum_congr(by=None, on=False)` (`Finset.sum_congr` of Lean):
  an equation or inequality between sums of the same range becomes
  the relation of their summands at a new index, proved by `by` or
  left as a subgoal.  New entries of `sums`: `sum_congr`,
  `sum_congr_on` and `sum_le_sum_on` (any range `m..n` with `m <= n +
  1`); `sum_add`, `sum_sub` and `mul_sum` take any range.
- The pack `facts.nats`: `nat_induct`, `nat_induct_from`, and the
  iterates `iterate(T, n, x)` of a function (`T^[n] x` of Lean) with
  `iterate_zero`, `iterate_succ` and the lemma `iterate_succ_apply`.
- `by_auto` says when a rule it was given has free symbols that are
  not in the subgoal (a lemma whose `∀a b.` was forgotten holds only
  for those symbols).

### Fixed
- A function variable written both applied and bare in a formula,
  `T(a)` and `iterate(T, n, x)`, is one variable; before, `T(a)` of a
  free `T` was SymPy's function `T`, and `by_have("[T(...) <= T(a)]")`
  made a term other than the subgoal's.
- A rule with a function variable both bare and applied, `∀T y. M(T) ∧
  T(y) = y → ...`, applies under quantifiers (`M(T) → ∀y. ...`): the
  bare `?T` is lifted as `λu. ?T(u, y)` (it was `?T(y)`, of another
  arity), and the unification and the substitution know η (`λu.
  T(u)` is `T`).
- `check_numerically` of the fact packs splits the premises before it
  puts in the values; before, a false premise made `P → C` true as a
  whole and was counted as a check.  It also checks `∀i` premises on
  `-6..8`, and sometimes gives two function variables the same value.

## [0.67.0] - 2026-12-19

### Fixed
- `by_linarith` (and `by_omega`) take terms equal up to the names of
  their bound variables as one atom: `Sum(f(i), (i, 1, n))` and
  `Sum(f(j), (j, 1, n))`, or two sums that the normal form renamed to
  `i1` and `i2`.  The comparison up to names no longer compares the
  assumptions of the bound variables (an integer `i` and a plain `j`),
  as the unification.
- `by_linarith(products=True)` uses the signs of the symbols from
  their assumptions as factors: `[a/t <= L] → [a <= t*L]` for a
  positive `t`.
- `Contains(x, S)` written in a formula is SymPy's `Contains` (as `x ∈
  S`); before, it was a predicate named `Contains`, and `by_enum`
  failed.

### Changed
- A theorem whose statement SymPy computes to `True` (warned when it is
  made) is verified without running its proof; `explain()` says so.
  Before, a tactic such as `by_linarith` failed on it.
- The bounds `n` and `k` of the lemmas of `facts.sums` are integers: a
  goal's `n` must be `integer=True` for them to apply (as for
  `by_formula`).  `n*exp(M/t)` is no longer taken for
  `Sum(c, (i, 1, n))` with `n := exp(M/t)` when rewriting backwards.


## [0.66.0] - 2026-12-19

### Fixed
- Substitutions captured variables bound in terms: rewriting with
  `∀c. g(c) = Sum(c*f(x), (x, 1, n))` (also by `by_auto`, `by_rule`)
  proved the false `g(x) = Sum(x*f(x), (x, 1, n))`, and refused the
  true `g(x) = Sum(x*f(y), (y, 1, n))`; the same for `Limit`, `Subs`,
  `Integral` and `Lambda` in terms.  The substitutions of the
  unifiers rename the bound variables first
  (`unif_tools.xreplace_avoiding`), and `Derivative(c*f(x), x)` with
  `c := x` becomes `Subs(Derivative(x*f(x1), x1), x1, x)`.
- The renaming of bound variables apart now includes the variable of
  a `Limit`, which SymPy does not list in `bound_symbols`.

### Changed
- Terms equal up to the names of their bound variables unify and
  close subgoals for every binder of terms: definite `Integral`,
  `Limit`, `Subs`, `ConditionSet`, `ImageSet`, `ArrayComprehension`
  and `Lambda`, as for `Sum` and `Product` since 0.65.0
  (`unif_tools.binder_parts`).


## [0.65.0] - 2026-12-18

### Added
- Fact packs: the package `sympy_matrix_tools.facts`, with `Pack`
  (named axioms with a source `cite=` and lemmas, tagged `auto`,
  `simp`, `gcongr`, `positivity`; the tags are checked when an entry
  is added), `pack.find(pattern)`, `pack.table()`, and
  `check_numerically(th)` (random values; the tests run it on every
  entry).  Two packs: `reals` (order, `exp`, `log`, `sqrt`, `Abs`,
  squares, with the names of Mathlib) and `sums` (linearity of
  `Sum`, `sum_succ`, bounds), with `by_formula()`, which proves a
  closed form of a sum by induction checked with SymPy.
- `by_simp(*rules, only=False, cas=None, asm=None, discharger=None)`
  and `by_simp_only(*rules)` (`simp` and `simp only` of Lean): rewrite
  to a fixpoint with equation theorems (conditional ones only where
  the premises, positivity or linarith prove the conditions), the
  premises named (`"h1"`, `"*"` for all), and the `simp` entries of
  the packs.  `explain()` lists the rewrites used and their counts.
- `Theorem(..., cite=...)`: the source of an axiom; `explain()` shows
  the cited axioms on a line `cited:`.

### Changed
- Sums and products (`Sum`, `Product`) that differ only in the names
  of their indices unify, and are equal in the normal form of the
  subgoals (`Sum(a(i), (i, 1, n)) = Sum(a(k), (k, 1, n))` is closed).
- `parse_formula` reads a function variable applied inside `[ ]`
  (`∀f g. ... [f(i) <= g(i)]`), as elsewhere.


## [0.64.0] - 2026-12-18

### Added
- More arithmetic tactics after Lean, in the module `fol_arith` (also
  importable from `fol`).  Each checks what it found with SymPy, and
  `explain()` shows what each step rests on.
  - `by_positivity()`: `0 < e`, `0 <= e` and `e ≠ 0` from the form of
    `e` (sums, products, powers, even powers, `exp`, `Abs`, numbers,
    the assumptions of symbols, premises such as `x > 1`).
  - `by_linear_combination(expr, *facts)`: an equation as `lhs - rhs
    = expr`, where the names in `expr` stand for the equations among
    the premises (`"c*h1 + h2"`); checked by `expand`.  With no
    `expr`, an identity (`ring`).
  - `by_polyrith(*facts, max_degree=2)`: finds the coefficients of
    such a combination and shows the call to write.
  - `by_field_simp()`: clears the denominators of the conclusion (an
    equation, or an inequality with a positive denominator); each
    `b ≠ 0` remains as a subgoal unless positivity proves it.
  - `by_gcongr()`: reduces `f(a) <= f(b)` to `a <= b` by monotonicity
    (sums, common factors, numeric factors, powers, `exp`, `log`); the
    sign conditions are proved by positivity or remain.
  - `by_omega(*facts)`: linear arithmetic over the integers, rounding
    relations of integer atoms (`n > 0` to `n >= 1`); the derivation
    is checked again (`linarith.omega_refute`, `check_derivation`).

### Fixed
- `by_linarith` on an equation `a = b` failed when SymPy computes one
  half of it (`k >= 0` of a nonnegative `k`).


## [0.63.1] - 2026-12-18

### Fixed
- `by_linarith(products=True)` cancels a product when that makes it
  a polynomial, so that a division in a premise works:
  `∀u x y. [x < u] ∧ [(u - y)/(u - x) < 1] → [x < y]` (before, `expand`
  left `(u - x)*(u - y)/(u - x)` as it was, and the step failed).


## [0.63.0] - 2026-12-17

### Added
- `by_linarith(*facts, index=None, products=False, hints=())`:
  `linarith` of Lean.  It proves a subgoal whose premises (inequalities
  and equations with rational coefficients; other terms such as
  `x*y`, `1/x`, `exp(t)` are atoms) contradict the negation of its
  conclusion (an inequality, an equation, a disjunction of
  inequalities, or `⊥`).  The multipliers (a Farkas certificate) are
  found by Fourier-Motzkin elimination with exact fractions, and only
  their check by SymPy's `expand` is trusted; `explain()` shows the
  certificate.  The assumptions of symbols are used (`x > 0` for a
  positive `x`).  `products=True` adds the products of every two
  relations and `hints=["a - b"]` the squares `(a - b)**2 >= 0`
  (`nlinarith`).  Theorems made of relations can be added as `facts`
  (`R`, or `P → R` whose `P` is proved first); one with variables as
  an instance with `over=[]`, e.g. `exp_le.instance(a=t, b=u,
  over=[])`.
- The module `linarith` (`farkas_certificate`, `check_certificate`,
  `linarith_refute`).


## [0.62.0] - 2026-12-14

### Changed
- A name of subgoals given again (by `by_name_goal` or `goals=`) now
  replaces the subgoals it named before; before, it named the new
  ones as well.  To keep the old ones, give the new ones another
  name.  One `by_name_goal`, the `goals=` of one step, and all the
  naming in one `by_each` or `by_all` are each one definition, so
  `by_each(by_name_goal("s"), "G(_)")` still names every such
  subgoal.


## [0.61.0] - 2026-12-13

### Added
- `by_case(index, tactic, rename=None)`: `case` of Lean.  The tactic
  works on one subgoal, usually chosen by a name (`by_case("step",
  ...)`), and must prove it; otherwise the step fails and shows the
  subgoals that remain.  `rename=` renames variables first.
- `by_all(tactic, index=None, close=False)`: `all_goals` of Lean.  The
  tactic must work on every subgoal (or every one chosen); with
  `close=True` it must prove each.  The error says on which subgoal
  it failed.


## [0.60.0] - 2026-12-13

### Added
- `goals=` of `by_rule`, `by_induct` and `by_have`: name the subgoals
  that the step makes (as `by_name_goal`), e.g.
  `by_induct(nat_induct, "k", goals=["base", "step"])`, by the
  premises of the rule in the order written, or `by_have(formula,
  goals=["have", "main"])`.  No step names a subgoal unless asked.

### Fixed
- The names of subgoals (0.59.0) went wrong when a step renamed a
  metavariable so that a new subgoal looked the same as one before it:
  the subgoal that a step works on is now always replaced, and a name
  takes effect after the step that gives it.


## [0.59.0] - 2026-12-13

### Added
- `by_name_goal(name, index=0)`: name a subgoal for the later steps
  (the tags of goals of Lean).  The name follows the subgoal: the
  subgoals that a step makes of it (a rule, a rewrite, `by_have`,
  `by_focus`, `by_each`, ...) are named so too, also when a step
  instantiates a metavariable in it.  `index="g1"` (a name of
  subgoals before a pattern) or `index=("goal", "g1")` chooses them in
  every tactic; `goal_names(z)` lists them, and `verify(verbose=True)`
  shows them after each step.


## [0.58.0] - 2026-12-09

### Added
- `by_name(name, asm, index=0)`: name a premise of a subgoal, chosen
  by a number, a pattern, a formula or a name, for the later steps.
  `by_each(by_name("d", "_ - _ = 0"))` names it in every subgoal.
- `by_rename("x1", "y", index=0)` (or a dict of names): rename
  variables of a subgoal (`rename_tac` of Isabelle).  A name used
  already in the proofstate gets a number; the shapes of matrices
  follow a renamed size.

### Fixed
- A step that only names a premise (`by_have` of a premise with
  `name=`) failed in `by_each` and `by_focus`, which took the
  unchanged proofstate for a failure.


## [0.57.0] - 2026-12-09

### Added
- The premises of a `Theorem` are named `h1`, `h2`, ... in the order
  written, or by `Theorem(..., assume=[...])`, as in a `Proof`
  (`th.premise_names()`).  A name works where a premise is chosen:
  `by_rewrite_asm("h1")`, `asm=` of `by_rewrite`, `by_rewrite_asm` and
  `by_cas`, and `by_auto("h1")`.  A name finds the premise up to the
  variables renamed in the subgoal (`x` as `x1`), so it works under
  `∀`.
- `by_have(..., name="ne")` names the new premise for the later steps
  (also in a `Proof`, and in each subgoal with `by_each`), and
  `by_have(..., using=["h1"])` proves the formula from those premises
  only.  `by_have` knows the `symbols` of the `Theorem` or `Proof`.

### Changed
- `by_auto("h1")` outside a `Proof` is no longer an error when `h1`
  names a premise; an unknown name is a `ValueError`.  In
  `by_rewrite_asm`, a string that looks like a name and names no
  premise fails with "No premise is named ..." instead of being read
  as a proposition.


## [0.56.0] - 2026-12-09

### Added
- `by_have(formula, by=None, index=0, symbols=None)`: a fact in the
  middle of a proof (`subgoal_tac` of Isabelle, `have` of Lean).  The
  subgoal `∀xs. H → C` becomes `∀xs. H ∧ formula → C`, and `∀xs. H →
  formula` is proved by the tactic `by` at once (its failure says what
  it did not prove), or, without `by`, is a new subgoal before it.  In
  a string, the names of the variables of the subgoal are those
  variables.  It is the `have` of a `Proof` inside one `Theorem`.


## [0.55.0] - 2026-12-08

### Changed
- A theorem (not an axiom) whose statement SymPy computes to `True`
  now always warns that its proof shows nothing.  Before 0.55.0, it
  warned only when an equation with symbols was computed away.  The
  warning names the terms of a string that lost a variable when SymPy
  evaluated them (`∀x. x/x = 1`: "(x/x is 1)"); `A → A` warns without
  a reason.  The steps of a `Proof` do not warn.

### Added
- `find_countermodel(..., on_limit="stop")`: at a size with more than
  `max_worlds` worlds, stop with a warning that says the sizes searched
  and return `None` (the default "error" raises `ValueError` as
  before).

### Fixed
- `find_countermodel` with a numeral in a formula (`f(1) = 0`) raised
  `IndexError` in a world of size 1.  A numeral is the individual of
  that number, as in `holds`, so the sizes start at the largest
  numeral + 1.  `holds` with an argument that is not an individual
  is a `ValueError` that names the application.


## [0.54.0] - 2026-12-08

### Added
- `by_auto` moves terms across `=`: a subgoal `H → A = B` with an
  equation `L = R` among `H` is proved when `A - B = c*(L - R)` for a
  nonzero number `c`, as SymPy's expansion (`mat_expand` for
  matrices) computes, e.g. `X.T*(y - X*bh) = 0 → X.T*X*bh = X.T*y`
  (the normal equations) and `2*x = 2*y + 4 → x - 2 = y`.  Only a
  number is a multiple.  `explain()` shows each such step on a line
  `linear: ...` (also for the steps of a `Proof`).
  `logic_tools.linear_multiple` and `iter_linear_equations` are the
  parts.
- In a `Proof`, `by_auto("h1")` names a fact to use (also inside
  `by_steps`, `by_each`, ...): it is added to `using` of the step.
  Outside a `Proof`, a name is a `ValueError`.


## [0.53.1] - 2026-12-08

### Fixed
- `…()` as a factor of a matrix product in a pattern (`(…(bh))*X.T*_`,
  `X.T*(…(bh))`) raised `NotImplementedError`.  In the reading of a
  pattern with matrices, `…()` is now a matrix expression, and a
  product with `…()` also matches consecutive factors of a longer
  product.


## [0.53.0] - 2026-12-08

### Fixed
- In a formula string, `M = 0` of a matrix `M` was `Eq(M, 0)`, which
  SymPy makes `False`, so a theorem with it as a premise was `True`
  and "proved" by anything.  It is now `M = ZeroMatrix` of the shape
  of `M` (`0 = M` too).  Another equation of a matrix and a scalar, or
  of matrices of different shapes, is a `FormulaSyntaxError` (with the
  name of the theorem).
- A ledger theorem (`Derivation.theorem`) of a fact with an open
  obligation (e.g. `Q.invertible(K)` of `solve_linear` without a
  hypothesis) now has the obligation among its premises; before, it
  claimed the fact without it.
- Patterns of `at=`, `index` and `asm=` did not work with matrices:
  `Trace(_)` was read as a predicate and `_` only as a scalar.  Now
  `_` and `?x` are also read as matrices of any shape, a name of a
  SymPy class (`Trace`, `Transpose`, ...) is a term, and a product in
  a pattern matches consecutive factors of a longer product (`X.T*_`
  in `b.T*X.T*(y - X*bh)`).  A rewrite inside the regions of `at=`
  also rewrites a product of consecutive factors, as without `at=`.

### Added
- A `Theorem` whose statement SymPy computes to `True` because an
  equation with symbols in it became `True` or `False` warns.
- `solve_linear`: for `c*K` with a nonzero number `c` (e.g. `2*K`),
  the obligation is `Q.invertible(K)`.


## [0.52.0] - 2026-12-08

### Fixed
- `dependencies()` and the axioms of `explain()` missed an axiom that
  a theorem replaced by `cut` (or by `instance(..., given=...)`) when
  the replacing proof rested on that axiom itself (a theorem reached
  first under the discharged axiom was not visited again).  Since
  0.39.0.

### Added
- Such a circular replacement warns and adds a line `circular: ax :=
  p, which rests on ax` to `explain()`; the axiom stays among the
  axioms.  A `given` without a key is not tried on a hypothesis of an
  axiom that it rests on.


## [0.51.0] - 2026-12-08

### Added
- `instance(..., given=...)` also replaces the axioms that the theorem
  rests on, as `cut` does: `th.instance(given={ax: ax_thm})` is
  `th.cut(ax, ax_thm)`, with or without values.

### Changed
- One theorem or tactic given without a key is tried at once on every
  hypothesis that remains and every axiom that the theorem rests on
  (except those that the given rests on itself); those that it proves
  are discharged and the others remain.  It is a `ValueError` if it
  proves nothing and SymPy has computed no hypothesis away, and a
  warning if only SymPy has.
- A hypothesis without a given now remains in the result (`H → C`)
  instead of raising `ValueError`.
- A theorem given for a hypothesis or an axiom whose statement differs
  is used as a rule (`by_rule`, then the assumptions), no longer by
  `by_auto`, which could search for minutes; write `by_auto(thm)` for
  that.
- An instance without values is named as the theorem (`th`, not
  `th[]`).


## [0.50.0] - 2026-12-08

### Added
- `instance(..., given=...)` also discharges the premises written in a
  theorem (`∀xs. H1 ∧ H2 → C`, the premises of the outermost `→`),
  not only the hypotheses of a discharged theorem.  The keys of
  `given` may be the numbers of the hypotheses in the order written
  (`given={0: ...}`) or patterns that match them before the values are
  put in (`given={"_ = _ + 1": ...}`), besides the axioms and their
  names.


## [0.49.0] - 2026-12-08

### Added
- `instance(..., given=...)`: the hypotheses of a discharged theorem
  that remain after the values are put in (not `True` by SymPy's
  computation) are discharged by modus ponens, and the result is the
  theorem of the conclusion alone.  `given` maps the axioms (or their
  names) to a theorem that gives the hypothesis or a tactic that
  proves it on the spot (`given={psi_sq: by_steps(...)}`), or is one
  theorem or tactic for all of them.  `explain()` shows
  `mp(th.discharged[psi := 1 - phi], r.given.psi_sq)`, the proof of
  each hypothesis, and the axioms that it uses.  A hypothesis without
  a given, or `given` for a theorem not made by `discharge()`, is a
  `ValueError`; a given for a hypothesis that SymPy made `True` is
  ignored with a warning.
- A proof of a lemma made by `cut` or `given` that fails in one tactic
  shows the goal in its `ProofError`.


## [0.48.0] - 2026-12-08

### Changed
- `at=` with `⊢`: the regions are the sides written, no longer the
  whole subgoal.  `"⊢ C"` is the conclusion (if it matches `C`), `"X
  ⊢"` the premises that match `X`, and `"X ⊢ C"` both; `"_ ⊢"` is all
  the premises and `"_ ⊢ _"` the whole subgoal (what `"⊢ C"` was in
  0.45.0).  In `(P(a) → Q(b)) → R(c)`, `at=("in", "⊢ R(_)", "P(_)")`
  now fails, and `at=("in", "(P(_) → _) ⊢", "P(_)")` is `P(a)`.  A
  number in a list picks one region (`["P(_) ⊢", -1]`).  Without
  `index`, the first subgoal where such an `at=` applies is chosen, as
  before.

### Added
- `logic_parser.sequent_regions`.


## [0.47.0] - 2026-12-08

### Changed
- `print_proofstate(z, pretty=True)` and `proofstate_str` show the
  subgoals (`prem`) with `⊢` by default (`turnstile=False` for `→`);
  the line `gl`, the statement, keeps `→`.  The messages that show a
  subgoal (a rewrite that made it False, a rewrite that applies
  elsewhere, `Proof.show` that did not chain) use `⊢` too.
- The statement of a `Theorem` or a `Proof` given as a string may not
  have `⊢` (or `|-`): it is a proposition, written with `→`.
  `Proof.have` takes `⊢`, so that a subgoal shown can be copied.


## [0.46.0] - 2026-12-08

### Added
- `formula_str(g, turnstile=True)` shows a subgoal as `∀vs. H1 ∧ H2 ⊢
  C`, with `⊢` for its arrow (as in patterns); with no premise, as
  `∀vs. C`.  `proofstate_str` and `print_proofstate` take
  `turnstile=` for their subgoals (`prem`); `gl` stays as it is.
- `parse_formula` reads `⊢` (or `|-`) once at the top, after `∀x y.`,
  as `→`: `∀x. P(x) ⊢ Q(x)`, and `⊢ C` is `C`.  So the subgoals shown
  with `⊢` can be read back.

### Changed
- `verify(verbose=True)` and the `ProofError` of `verify()` show the
  subgoals with `⊢`: `prem 0: ∀k. t(k) = k**2 ⊢ t(k + 1) = (k +
  1)**2`.


## [0.45.0] - 2026-12-08

### Added
- Patterns: `⊢` (or `|-`) is the arrow of the subgoal.  `X ⊢ C`
  matches a subgoal with a premise `X` and the conclusion `C`, `⊢ C`
  the conclusion alone, and `X ⊢` a subgoal with a premise `X` (e.g.
  `index="(P(_) → Q(_)) ⊢"`); `∀x y. X ⊢ C` names the bound
  variables.  It is never an `→` inside the subgoal.
- `at=` by shape: an `at=` whose outer pattern has `⊢` (`"⊢ C"`,
  `"X ⊢"`, `"X ⊢ C"`, or the outer of `("in", ...)`) chooses the
  subgoal by its shape, as `index` does.  The region is the whole
  subgoal, so the rewrite goes into the premises too, without `asm=`:
  in `(P(a) → Q(b)) → R(c)`, `at=("in", "⊢ R(_)", "P(_)")` is `P(a)`
  and `at=("in", "(P(_) → Q(_)) ⊢", "R(_)")` is `R(c)`.
  `by_rewrite_asm` leaves its equation alone.  `⊢` in `asm=` or in an
  inner pattern is an error.
- Without `index`, `by_rewrite` and `by_rewrite_asm` with such an
  `at=` choose the first subgoal where it applies (`index` now
  defaults to `None`, the first subgoal otherwise, as before).
- `logic_tools.at_by_shape` and `at_subgoal`.

### Changed
- `→ C` and `∀x y. → C` in patterns (0.42.0) are now `⊢ C` and
  `∀x y. ⊢ C`; an `→` at the start or the end of a pattern is an
  error.
- In patterns, `→` is an implication: a pattern `P → C` without `⊢`
  matches the subgoal as `P ⊢ C` (as before), and also a premise or a
  conclusion `P → C`.


## [0.44.0] - 2026-12-08

### Added
- `at=("in", outer, inner)`: the regions of `inner` inside those of
  `outer`, each given as `at=` takes it (a pattern, a list with a
  number counted there, or another `("in", ...)`), as `[X in P _]` of
  SSReflect: `at=("in", "Q(_)", ["m(_, _)", 1])` is the second
  `m(…, …)` inside `Q(…)`.  A list stays "and" of one place.


## [0.43.0] - 2026-12-08

### Added
- `at=` takes formula patterns too, as `index` and `asm=` do: the
  subformulas of that form are the regions, e.g. `at="P(_)"` (inside
  a predicate `P(…)`), `at="P(_) → _"` or `at="_ = e"`.  Before, the
  pattern was read as a term (`P(_)` a function, which matched no
  predicate, and `→` a syntax error).  `at="→ …"` is an error (`→ C`
  is for choosing a subgoal or a premise).
- `region_matcher` in `logic_parser`.


## [0.42.0] - 2026-12-08

### Changed
- A pattern with no `→` (in `index`, `asm=`, `by_each`, ...) is about
  the whole subgoal: it matches if it matches the conclusion or one
  of the premises (`"…(A)"` finds `A` in a premise `A → B`, and in
  `C → (A → B)`, whose `A` becomes a premise).  Before, it was about
  the conclusion alone; write `→` in front for that: `"→ _ = _"`,
  `"→ …(_ = _)"`, `"∀x y. → y = inv(x)"`.

### Added
- `→ C` (and `∀x y. → C`) in patterns: about the conclusion alone.
- `…(=)`: `=` is the head of an equation, a place of its own beside
  its sides (as the predicate `Q` of `Q(a)` is), so `…(=)` is an
  equation somewhere and `…(=, a)` matches `a = e`.  Before, `…(=)`
  raised `SyntaxError`.


## [0.41.0] - 2026-12-08

### Added
- Patterns: an application whose only argument is `…()`, such as
  `Q(…(a))`, is `Q` applied to arguments, however many, that contain
  `a` (it matches `Q(c, m(a))`); `Q(…(a, b))` has `a` and `b` at
  distinct places in them.  Also for functions (`m(…(a))`) and bound
  function variables.  With one argument it is `…(p)` as before.


## [0.40.0] - 2026-12-08

### Added
- Patterns: `…(p, q, ...)` is a formula or a term that contains
  instances of all of `p`, `q`, ... at distinct places (none inside
  another), in any order, with a metavariable `?x` the same in all
  (e.g. `index="…(a, b)"`, a subgoal that mentions both `a` and `b`).
  It has the same meaning in `index`, `asm=` and `at=`; narrow an
  `at=` by the shape around it (`at="k(…(a, b))"`).  A bare `?x` in
  it is a term if `?x` is a term in another of them.

### Fixed
- `…(a, b)` raised `AttributeError` (the text was read as a tuple).


## [0.39.1] - 2026-12-07

### Fixed
- `Theorem.cut` failed when the conclusion of the theorem is split
  into subgoals (e.g. `P(a) ∧ Q(a)` or `R(a) → P(a) ∧ Q(a)`), so
  cutting several axioms failed for such theorems: modus ponens is
  applied to every subgoal now.  When resolution does not apply (e.g.
  `∀x. R(x) → P(a)`, where `x` is only in the premises of the
  discharged theorem), `by_auto` does it.  A theorem whose statement
  is the axiom itself (`A → A` is `True` in SymPy) can be cut too.


## [0.39.0] - 2026-12-07

### Added
- `Theorem.cut(axiom, proved)` (or `cut({axiom: proved, ...})`): the
  theorem with an axiom replaced by a proved theorem that gives its
  statement (the cut rule; `discharge` with no symbols over and modus
  ponens).  `explain()` shows `proof: cut(th, axiom := proved)` and
  lists the axioms of `proved` instead of the axiom.  docs/fol.md puts
  it beside satisfying the axioms by a model ("Replacing an axiom by a
  theorem").
- `Theorem.is_verified()`: an instance (of `instance`, `discharge` or
  `cut`) counts as verified when the theorems it is made from are.

### Fixed
- `discharge(axioms, over=[])` gave an empty quantifier `∀. A → T`;
  it is `A → T` now.
- `explain()` of an instance of a verified theorem (e.g. made by
  `discharge`) said `verified: no`.


## [0.38.0] - 2026-12-07

### Fixed
- Resolution with a rule whose premises have a `Lambda` inside a term,
  e.g. a `FunctionMatrix` (unit vectors `e(k, p)`), turned the
  variables of that `Lambda` into metavariables, which stayed in the
  subgoals so that no step could close them (e.g. the step of an
  induction with `e(k, 0)` in the statement).  Only the variables of
  quantifiers become metavariables now.
- The Time-stamps of 0.37.0 were a day ahead (UTC); the files carry
  the right ones again.

### Added
- docs: matrices made from functions (`FunctionMatrix`) of a bound
  size, and naming the variables of a `Lambda` inside a matrix apart
  (calling a SymPy `Lambda` does not rename them).


## [0.37.0] - 2026-12-07

### Added
- Induction on the size of matrices: a bound variable may be in the
  shape of a matrix bound with it (`∀k M.` with `M` of shape
  `(k + 1)×(k + 1)`).  Renaming and instantiating `k` change the shape
  of `M` with it, and `by_induct` binds such matrices in the
  predicate.  A matrix whose shape has a bound variable but which is
  not bound with it is still a `ValueError`.
- `by_cas("block_collapse")`: products of block matrices
  (`BlockMatrix`), also of symbolic sizes.
- Unification solves `?x.T = t` as `?x = t.T` when SymPy computes the
  transpose of `t`, e.g. a block row `[p.T, 0]` for `x.T` in
  `∀x y. x.T*M*y = 0`.
- An example: extensionality of vectors and of square matrices proved
  by induction on the size with blocks (docs/fol.md, "Induction on the
  size of matrices"; tests/test_matrix_logic.py).

### Fixed
- Unification keeps the shapes of matrix variables: a rule about
  `(k + 2)×(k + 2)` matrices (`k` nonnegative) was used for a 1×1
  matrix (with `k = -1`), because a lifted metavariable lost the
  assumptions of its variable and the fallback matchers of SymPy did
  not see shapes.  A variable that occurs only in the shapes counts as
  occurring (SymPy's `free_symbols` of a `MatrixSymbol` leaves them
  out), so the normal form no longer drops `k` from `∀k M. Q(M)`.
- A matrix metavariable no longer takes a `Lambda` (a crash of a
  rewrite into a `MatrixSlice`).

### Changed
- The `ValueError` of 0.36.0 for a bound variable in the shape of a
  bound matrix is gone (see Added).


## [0.36.0] - 2026-12-06

### Fixed
- A bound variable in the shape of a matrix, e.g. `∀k M. ...` with `M`
  of shape `(k + 1)×(k + 1)`, is a `ValueError` when the theorem is
  made.  Renaming `k` (to `k1`, or to `0` by `instance`) did not rename
  the shape of `M`, so the statement silently became another one
  (`M = ZeroMatrix(k1 + 1, k1 + 1)` is `False` by the shapes), e.g. an
  axiom's instance `∀M. ¬(...)`.  Induction on the size of matrices is
  not supported.

### Added
- `by_cas("entry")` (`logic_tools.trace_entry`): the trace of a 1×1
  matrix as its only entry, computed; with unit vectors as
  `FunctionMatrix`, `Trace(e(i).T*M*e(j))` becomes `M[i, j]`.
- When a rewrite fails only because variables of the theorem have
  assumptions (`real=True`) that a term is not known to satisfy (an
  entry `M[i, j]`), the error says so.


## [0.35.0] - 2026-12-06

### Added
- `parse_formula` reads `s ∈ S` as `Contains(s, S)`, with `{a, b}` as
  `FiniteSet(a, b)` (`x1 ∈ {0, 1}`, `a ∈ Range(12)`), `s ∉ S` as
  `¬(s ∈ S)` and `s ≠ t` (or `s != t`) as `¬(s = t)`; no `symbols` are
  needed for them.

### Fixed
- `by_enum` took every finite `Contains(v, S)` premise of a variable as
  true, though only the first one gives its domain; another, e.g. `a ∉
  {12, 13}` with `a ∈ Range(12)`, is now computed (the proof was
  incomplete, not unsound).


## [0.34.0] - 2026-12-06

### Fixed
- `by_enum` computes `⊥` as false, so a premise `¬(x1 = x2)` (which is
  `x1 = x2 → ⊥`) cuts the cases like `Ne(x1, x2)`; a subgoal with it
  was left unproved.

### Added
- When `by_rewrite` does not apply to the conclusion of the subgoal
  but to one of its premises (or to another subgoal), the error says
  so and how to choose it (`asm=2`, or `index=`).  E.g. after `↔` is
  split, `out(x1, x2) > 0` may be a premise.


## [0.33.0] - 2026-12-06

### Fixed
- Unification no longer binds a matrix variable to a number variable
  (or a matrix variable of another shape) when it matches two `∀`.
  `by_auto(le_tr)` with `le_tr: ∀s t r. [s <= t] ∧ [t <= r] → [s <=
  r]` on a subgoal with matrix variables (`∀A B x. ...`) stopped with
  `TypeError: Invalid comparison of non-real _B`; it now proves it.  A
  term that SymPy refuses there is skipped too.


## [0.32.0] - 2026-12-06

### Fixed
- `Proof.show` with a case split, i.e. facts `sp: [b > 0] ∨ b = 0`,
  `c1: [b > 0] → [a <= b]`, `c2: b = 0 → [a <= b]` and `show(by_auto(),
  using=["sp", "c1", "c2"])`, did not end in minutes: when chaining
  the lemmas, the search tried every lemma that concludes `a <= b`
  for each subgoal.  Each subgoal is now tried first by the lemma of
  its fact (the same up to the names of bound variables); this takes
  about a second.


## [0.31.0] - 2026-12-06

### Changed
- An inequality with a 1×1 matrix side, e.g. `[x.T*M*x >= 0]`, is a
  `TypeError` again, whose message says to write its only entry with
  `Trace`: `[Trace(x.T*M*x) >= 0]`.  SymPy does not take a 1×1 matrix
  for a scalar (sympy/sympy#9190, #16504, #26527), and the formula is
  written as what it is (0.28.0 to 0.30.0 read it as the trace
  silently, which made `Trace(u*x.T*M*x)` and `u*Trace(x.T*M*x)` look
  alike).  The trace is no longer hidden when printed.


## [0.30.0] - 2026-12-06

### Fixed
- `False` in a formula string is ⊥ (it was a proposition named
  `False`), so `∀a. P(a) ∧ Q(a) → False` follows from `∀a. ¬(P(a) ∧
  Q(a))`.
- A `Not(A)` that SymPy makes, e.g. in an instance whose inequality it
  computes to `False` (`X.instance(u=2/a)` with `[2 <= 1]`), is read
  as `A → ⊥`, so the instance can be used.

### Added
- Proof by contradiction about inequalities: an assumption `¬[a <= b]`
  is `[a > b]` (as SymPy negates it), and in `auto` a goal ⊥ with an
  inequality among its assumptions may become the complementary
  inequality.  `by_auto(ccontr, W)` proves `[a <= 0]` from `W: [a > 0]
  ∧ R(a) → [a <= 0]`.
- `by_auto(..., forward=True)`: if the search fails, it is tried again
  with the rules also used forward from the assumptions (`frule` of
  Isabelle), e.g. `inside(A, sqrt(u)*x)` unfolds by `∀M y. inside(M, y)
  ↔ [y.T*M*y <= 1]` to `u*x.T*A*x <= 1`, from which `y` cannot be read
  back (`logic_tools.iter_forward_rule`; `auto(..., forward=True)`).
- `Trace(0)` and `Trace(Identity(1))` are evaluated (`x.T*M*x >= 0` at
  `x = 0` is `True`).
- `by_rewrite_asm(th)` with a theorem `th` says to use
  `by_rewrite(th, asm=...)` (it raised an unrelated `TypeError`).

## [0.29.0] - 2026-12-06

### Changed
- The assumptions of a `Proof` are named `h1`, `h2`, ... in the order
  written (they were in the order of SymPy's normal form, which sorts
  `And`): `"∀e N n. [e > 0] ∧ [N > 1/e] ∧ [n > N] → ..."` gives
  `h2: N > 1/e` and `h3: n > N` (it gave them the other way round).
  A statement given as a SymPy formula, not a string, keeps SymPy's
  order.  Check the names with `print(pf)` if a proof uses them.

## [0.28.0] - 2026-12-06

### Fixed
- `Proof.show` failed at "chain" when a fact had its own `∀`
  (`have("all", "∀x y. [...]", ...)`): the lemmas are now chained in
  the normal form, as the subgoals are.
- `Proof.show` failed at "structured proof" for a conclusion `C1 ∧ C2`
  shown from the facts `C1` and `C2`: the statement splits into a
  subgoal for each part, and each is now closed by its part.
- When the lemmas of `Proof.show` did not chain, the fallback (auto
  with the lemmas) never ran, because the chained theorem was
  verified first as a theorem used.
- A matrix metavariable takes only matrices of its shape: `?M` of
  `∀M. M*y = y` (n×n) took `x.T*M` (1×n) in `x.T*M*y`.

### Added
- A rewrite also finds a product of consecutive factors inside a
  matrix product that SymPy flattens: `x.T*M*y` in `2*x.T*M*y`, and
  `(x.T - y.T)*M*(x - y)` in `-(x.T - y.T)*M*(x - y)` (which SymPy
  makes `(-x.T + y.T)*M*(x - y)`).  It is tried when no subterm
  matches, with the default `occurrence` and without `at=`.
- In `parse_formula`, a 1×1 matrix expression in an inequality is its
  only entry: `[x.T*M*x >= 0]` is `Trace(x.T*M*x) >= 0` (SymPy
  compares no matrix), shown as `x.T*M*x >= 0`.
- `by_cas(func, asm=...)` (and `cas_goal(..., asm=...)`) applies the
  computation to a premise: its number, a pattern, or in a `Proof`
  the name of a fact.
- Patterns inside brackets: `"[_ >= 0]"`, `"[?x > 0]"`.
- When `Proof.show` fails, the error says why: "In p, the lemmas did
  not chain at the fixed variables a b c; nothing proves ...", or
  that the chained lemmas did not give the statement.
- The names given by `Proof(..., assume=[...])` follow the order of
  the assumptions as written.  (The default names `h1`, `h2`, ... kept
  SymPy's order in 0.28.0; see 0.29.0.)

## [0.27.0] - 2026-12-06

### Added
- When a proof fails, `Theorem.verify()` names the step of `by_steps`
  where it stopped (`at step 3, rewrite(t_step)`, or `2.1` in a nested
  `by_steps`) and shows the proofstate before it (not when the proof
  is one tactic, e.g. `by_auto`, whose proofstate before it is only
  the statement); when it ends with
  subgoals left, it shows them, after which step (it said only "There
  remain subgoals.").  The error is `ProofError`, a `ValueError` with
  the attributes `theorem`, `step`, `tactic` and `proofstate`.
- `verify(verbose=True)` prints the proofstate after each step (also
  for a theorem verified already), for finding a proof by hand.
- `logic_tools.proofstate_str`: the text that `print_proofstate`
  prints.
- An axiom that SymPy computes to `False` (e.g. `P(0) = 5` for a 2×2
  `P(0)`, or a matrix of another shape) raises ValueError; one that it
  computes to `True` (e.g. `det(A * B) = det(A) * det(B)`, which
  SymPy evaluates) gives a warning.

### Documentation
- Explicit matrices may be written in strings (`Matrix([[1, k], [0,
  1]])`, `eye(2)`, or a name in `symbols`) since 0.18.0; docs/fol.md
  said otherwise.  `det` in a string is SymPy's and computes; write
  `Determinant` to keep the form.

## [0.26.0] - 2026-12-06

### Changed
- `by_induct(rule, var, joint=[0, 1])` proves several subgoals by one
  induction on their conjunction (each chosen as by `index`, e.g.
  `joint=["f(_) = _", "g(_) = _"]`); `index` of `by_induct` now
  chooses one subgoal as in the other tactics, so `["G(_)", -1]` means
  the same everywhere.  `index=[0, 1]` (a list of numbers only) still
  works, with a DeprecationWarning; the description shows `joint=`.
- The variable of `by_induct` may be the renamed one (`k1` for `k`, or
  the only bound variable) also for one subgoal or the first of
  `joint`.

## [0.25.0] - 2026-12-06

### Changed
- `match=` of the tactics is removed: `index` takes the pattern itself,
  e.g. `by_rewrite(inv_l, index="_ = b")`, `by_each(side, "G(_)")`,
  and `["G(_)", -1]` for the last subgoal that matches.  A string is a
  pattern everywhere in the conditions of `formula_match` (inside
  lists, tuples, `("concl", ...)`, ...); the name of a symbol, which a
  string meant before, is now `("name", "b")`.
- `at=` chooses its regions among the subterms as `index` chooses the
  subgoal: a pattern, the n-th of them (`at=["F(_)", 1]`, in
  preorder), or a condition (`[("not", "F(_)"), "m(_, _)"]`).  `asm=`
  chooses the premise in the same way (`asm=["G(_)", 1]`), besides a
  formula or the name of a fact.  So `index`, `asm`, `at` and
  `occurrence` choose the subgoal, the premise, the region and the
  occurrences, and combine.
- `logic_tools.rewrite_goal`, `iter_rewrite_goal` and
  `rewrite_goal_by_assumption` take `symbols` for the names in the
  patterns of `at` and `asm` (instead of a pair `(text, symbols)`).

### Added
- `logic_tools.pattern_cond`, `name_match`; the conditions
  `("name", ...)` and `("pred", function)` of `formula_match`.

## [0.24.1] - 2026-12-06

### Fixed
- In a term of `parse_formula` (and of a pattern), `Q(t)` is a function
  named `Q`; it was SymPy's `Q` (of `Q.positive(x)`), which cannot be
  applied (TypeError).  `[Q.positive(x)]` is still SymPy's.  Other
  names of SymPy (`I`, `E`, `S`, `N`) keep their meanings.

## [0.24.0] - 2026-12-06

### Changed
- `at=` is the region of a rewrite (`rewrite [in F _]` of SSReflect):
  the subterms that match the pattern, inside which (them included)
  the rewrite is done.  `at="F(_)"` rewrites `m(a, b)` inside
  `F(m(a, b))` only.  In 0.23.0, the pattern was the place itself.
- `occurrence` says what is rewritten, with or without `at=`: `"one"`
  (the default) the first instance and all its occurrences (`rw` of
  Lean, as before without `at=`); a number or a list those
  occurrences of the first instance (`rewrite at n` of Coq); `"any"`
  every instance, each by its own instance of the equation, from the
  inside out; `"all"` the same, but everything must be rewritten.

### Added
- `by_repeat(tactic, max=100)`: a tactic applied while it works
  (`repeat` of Lean); it stops at a proofstate seen before.

## [0.23.0] - 2026-12-06

### Changed
- `at=` of `by_rewrite` and `by_rewrite_asm` (and of
  `logic_tools.rewrite_goal`) points at places instead of filtering
  the candidates of the rewrite: the pattern alone finds the places
  (also under binders), and each place is rewritten by its own
  instance of the equation, from the inside out.  Before, a place
  where the equation did not apply was passed over silently for
  another one.
- `occurrence` takes `"any"`, `"all"` or a list as well as a number.
  With `at=`, it chooses among the places: `"any"` (the default) the
  places where the equation applies, at least one; `"all"` all of
  them; a number or a list those, which must all work.  Without
  `at=`, it chooses among the occurrences of the first subterm that
  matches, as before.

### Added
- A rewrite with `at=` that fails says why in `Theorem.verify()`: no
  place, the equation does not match, or a place contains a variable
  bound inside the formula (eliminate the `∀` first).

## [0.22.0] - 2026-12-06

### Added
- `…(p)` (or `...(p)`) in a pattern (`match=`, `at=`, `asm=`): a
  formula or a term that contains an instance of `p` somewhere, like
  `context` of Coq's Ltac, but nested and anywhere in a pattern, e.g.
  `match="…(G(…(inv(_))))"` or `at="m(_, …(inv(_)))"`.  `"_ = _"` is a
  conclusion that is an equation, `"…(_ = _)"` one that contains one.
  It looks under binders too, where a metavariable `?x` may not take a
  bound variable (a scope check); `_` and names may.  A rewrite still
  does not go under a binder.
- `logic_parser.Somewhere` and `SomewhereFormula` (the `…()` of a
  parsed pattern).

## [0.21.1] - 2026-12-06

### Changed
- In a pattern (`match=`, `at=`, `asm=`), a name without a number at
  its end, e.g. `b`, is any of the symbols `b`, `b1`, `b3`, ... of the
  subgoal, each occurrence anew, as the proofstate renames bound
  variables; `b3` is `b3` itself, and `?x` is the same term at each
  occurrence.  This is how the strings of `formula_match` treat names.
  `logic_parser.term_matcher` is added.

## [0.21.0] - 2026-12-06

Patterns in the logical notation for the subgoal, the subterm and the
premise to work on, instead of numbers.

### Added
- `match=` of every tactic of fol (`by_rule`, `by_rewrite`,
  `by_rewrite_asm`, `by_cas`, `by_induct`, `by_auto`, `by_enum`,
  `by_focus`, `by_each`): a pattern of the subgoal in the notation of
  `parse_formula`, with `_` for any formula or term and `?x` for a
  metavariable, e.g. `match="G(_) → _ = inv(_)"`.  `P1 ∧ P2 → C`
  matches a subgoal whose conclusion matches `C` and whose premises
  include distinct ones that match `P1` and `P2`, in any order.
  `index` counts among the subgoals that match.  It is also the
  condition `("match", "...")` of `formula_match`.
- `at=` of `by_rewrite` and `by_rewrite_asm` (and of
  `logic_tools.rewrite_goal`): a pattern of the subterm to rewrite,
  e.g. `at="F(k + 2)"` (`nth_rewrite`/`conv` of Lean).
- `asm=` of `by_rewrite` and `by_rewrite_asm`: rewrite a premise of the
  subgoal instead of its conclusion (`rw ... at h` of Lean), chosen by
  number, by pattern (`asm="G(_)"`), as a formula, or in a `Proof` by
  the name of a fact (`asm="h1"`).
- `logic_parser.match_pattern` and `logic_parser.term_pattern`.
- `by_focus` and `by_each` pass the names of the facts of a `Proof` to
  their tactic.

## [0.20.0] - 2026-12-06

Subgoals chosen by their form, as in the old `formula_match` of
logic_tools, now in every tactic of fol.

### Added
- The `index` of every tactic (`by_rule`, `by_rewrite`,
  `by_rewrite_asm`, `by_cas`, `by_induct`, `by_auto`, `by_enum`) may be
  a condition on the form of the subgoal instead of a number, e.g.
  `("concl", Equality)`, a pattern with `Wild`s, or
  `[("concl", Equality), -1]` for the last match (see "Choosing
  subgoals" of docs/fol.md).  The subgoals are in the order of SymPy's
  normal form, so a condition is steadier than a number.  A
  description shows a condition (not a number, as before).
- `by_focus(tactic, index)` applies a tactic to one subgoal alone
  (`on_goal` of Lean), and `by_each(tactic, index=None)` to every
  subgoal where it works (`any_goals`).

### Changed
- A pattern in a condition of `formula_match` matches by higher-order
  unification first (matrices, `Apply`), then by SymPy's `match`.
- `get_prems_index` takes a negative number, also for the n-th match
  of a condition.

## [0.19.0] - 2026-12-06

Found while relativizing the group axioms of a lecture note to a
predicate `G` (the elements), and putting numbers, the clock and the
eight symmetries of a square in the discharged theorems.

### Added
- `by_enum(index=None)`: proves a subgoal `∀vs. Contains(v, S) ∧ ... →
  C` over finite sets (`FiniteSet`, `Range`) by computing every case
  with SymPy (with explicit matrices for closed matrix expressions).
  With it, the axioms that an instance of a discharged theorem leaves
  for a finite model are proved in the logic.
- `side=` of `by_rewrite` and `by_rewrite_asm`: a tactic that proves
  the conditions of a conditional rewrite on the spot; the ones that
  it does not prove remain as subgoals.
- `by_auto(..., index=i)` proves the subgoal `i` alone.
- `parse_formula` applies a SymPy Boolean class given in `symbols`
  (e.g. `Contains`), instead of making a predicate variable of it.

### Changed
- A negative `index` of the tactics counts from the end, as in Python.
  Before, `by_rewrite(..., index=-1)` kept the old subgoal beside the
  rewritten one, and resolution ignored it.
- An instance of a discharged theorem is printed in its written form,
  `(axioms) → (∀a b. theorem)`, with the axioms that SymPy computes to
  be true removed (if it has the same normal form).
- `formula_str` prints a `MatApply` as `m(a, b)`, and explicit
  matrices in one line everywhere in a term.  An instance's name
  prints its terms the same way.

### Fixed
- `discharge` turned a matrix function (`MatrixFunction("m", 2, 2)`)
  into a scalar `Apply`, so that `m(a, E) = a` became an equation of
  a scalar and a matrix, which SymPy made `False`: the axioms became
  `∀a. ¬G(a)` and the theorem `True` ("verified").  It now keeps the
  shape (`MatApply`), and raises `ValueError` if SymPy computes away
  an equation of a converted formula.

## [0.18.0] - 2026-12-05

Found while writing a lecture note on mathematical induction (loop
invariants, Fibonacci numbers and the powers of a 2×2 matrix).

### Added
- `by_induct(rule, var, index=[0, 1])` proves several subgoals by one
  induction on their conjunction.  The proofstate splits `∀k. A(k) ∧
  B(k)` into two subgoals, and a loop invariant such as `f(k) = F(k) ∧
  g(k) = F(k + 1)` needs both in the hypothesis of each step.
- Higher-order unification (`ho_unify`) unifies indices with offsets
  by their numeric constants: `?k + 2` with `k + 3` (`?k := k + 1`)
  and with `2` (`?k := 0`).  So `by_rewrite` by `∀k. F(k + 2) = ...`
  rewrites `F(k + 3)` and `F(2)`, which appear in the base cases and
  the steps of inductions.

### Fixed
- Formulas with an explicit matrix (`Matrix([[1, 1], [0, 1]])`) raised
  AttributeError (`'ImmutableDenseMatrix' object has no attribute
  '_cols'`): `construct_term` rebuilt the matrix by `Basic.__new__`.
  A product with an explicit matrix is also printed in one line.
- A pattern variable keeps the assumptions of its variable: `?k` of a
  `k` with `nonnegative=True` no longer takes `-1`, or a symbol that
  SymPy does not know to be nonnegative.  Before, an axiom `∀k. ...`
  about nonnegative `k` could be instantiated at any term.
- A step that made a subgoal `False` (e.g. rewriting `s(0) = 1` by
  `s(0) = 0`) turned the proofstate into `True` (`gl: True`), which
  looked proved, and `verify()` said "Already melted.".  Now the
  tactic fails (`None`) and `verify()` says "rewrite(s_0) made the
  subgoal 0 (s(0) = 1) False.".  `auto` skips such steps.

## [0.17.0] - 2026-12-05

Found while writing a lecture note on the group axioms, where the
theorems were to be applied to clock arithmetic and matrices.

### Added
- `by_rewrite_asm` (`rewrite_goal_by_assumption`) rewrites by a
  quantified or conditional premise `∀ws. C → l = r` (e.g. an axiom
  assumed in the statement), as `by_rewrite` does by a theorem; the
  conditions become subgoals.  The premise may be given as itself (a
  formula) or, in a `Proof`, by the name of a fact (`"h6"`), since
  the premises are numbered in the order of the normal form.
- `Theorem.discharge(axioms, over)`: `∀over. (axioms) → th`, where
  function symbols such as `m` of `m(a, b)` become bound variables
  (`Apply`), to be instantiated with `Lambda`s (the deduction theorem
  and forall introduction).  It checks that `th` rests on no other
  axiom that mentions the symbols.  `dependencies()` and `explain()`
  do not count the discharged axioms.
- `holds` and `find_countermodel` evaluate function symbols (SymPy
  `Function`s and `Apply`), given as Python functions or tables, and
  operations of SymPy such as `Mod(a + b, 12)`; `holds(...,
  domain=...)` takes any individuals, e.g. matrices.
- `parse_formula` reads a bound variable applied in a term,
  `∀m. ... m(a, b) ...`, as `Apply(m, a, b)`.
- docs/fol.md: "Theories and their models" (models, discharge,
  function variables, and relativizing the axioms to a predicate for
  the domain).

### Changed
- `Proof.show` and `by_auto` close a goal that is the statement of a
  lemma or a rule itself without resolution, which lifted function
  variables into non-patterns.  A structured proof with bound
  function variables took 11.6 seconds (94 seconds without `using`)
  and now takes 0.3 seconds.
- `by_rewrite_asm(num)` counts the quantified and conditional
  equations among the premises too, so `num` may differ from 0.16.0
  when such a premise comes before the equation.


## [0.16.0] - 2026-12-05

Found while proving the ε-N statement from transitivity and division
in a lecture note.

### Changed
- `Proof.show` chains the lemmas at the fixed variables (constants
  there) and binds them again by `∀`, instead of searching with the
  lemmas over `∀`, where a lemma about `n > 1/e` was tried for
  `e > 1/n` (with `e` and `n` swapped) and the search exploded.  The
  old search remains as a fallback.  A structured proof with lemmas
  used twice now takes a fraction of a second.

### Fixed
- `auto` (and `resolve_implications` etc.) raised
  `TypeError: Invalid comparison of non-real zoo` when a unifier made
  an instance that SymPy refuses, e.g. `[1/x > 0]` with `x := 0`.
  Such a candidate is now skipped (`_subst`).
- `iter_remove_trivial_assumptions` carried the substitution of one
  candidate into the goal of the next ones.


## [0.15.0] - 2026-12-05

Found while writing a lecture note on the ε-N definition of limits.

### Changed
- `by_auto` with `safe`: a rule whose conclusion is an `∃` or an `∨`
  (e.g. `∀e. pos(e) → (∃N. ge(N, 1/e))`) is also used in its
  elimination form (`∀e C. pos(e) ∧ (∀N. ge(N, 1/e) → C) → C`), a
  theorem `<name>.elim` proved from the rule and `exE` or `disjE`.
  So a conclusion of a rule can be used forward (`obtain`), e.g.
  `∀e. pos(e) → (∃N. ∀n. gt(n, N) → lt(1/n, e))` is proved by
  `by_auto(arch, key, exI, safe=SAFE)`.

### Fixed
- `auto` raised `TypeError: cannot determine truth value of
  Relational` for a statement with a SymPy relation such as
  `[e > 0]` (`check_most_trivial`).


## [0.14.0] - 2026-12-05

Found while writing a lecture note on predicate logic.

### Added
- `holds(formula, world)` evaluates a formula in a finite world, and
  `find_countermodel(formula, max_size=3)` searches every world of up
  to `max_size` individuals for one where the formula is false: a way
  to tell "auto could not find a proof" from "it is not a theorem".
- `eresolve_implications(..., rigid=True)` eliminates only an
  assumption of the same form as the major premise of the rule.

### Changed
- `auto` with `safe` rules may instantiate an assumption `∀x. B`
  whose `B` a safe rule eliminates (e.g. `∀x. ∃y. L(x, y)`), keeping
  the assumption (`allE`).  So
  `(∃x. ∀y. ¬L(x, y)) → ¬(∀x. ∃y. L(x, y))` is proved by
  `by_auto(botE, safe=SAFE)`.
- A `Theorem` (and a `Proof`) given as a string is printed as the
  string (`Theorem.source`, with the spaces normalized), because
  SymPy sorts the arguments of `∧` and `∨`.  The parentheses added by
  `formula_str` are no longer printed, e.g.
  `theorem syll: (A → B) ∧ (B → C) → (A → C)`.

### Fixed
- `auto` with `exE` both as a rule and in `safe` recursed without end:
  the safe elimination unified a premise `?P(x)` (a metavariable) with
  `∃`.  Safe eliminations are now rigid.


## [0.13.0] - 2026-12-04

Found while writing a lecture note on propositional logic.

### Changed
- A `Theorem` is printed as written (`Theorem.given`), e.g.
  `theorem contra: (A → B) → (¬B → ¬A)`, instead of in its normal
  form (`¬(A ∧ (A → B) ∧ ¬B)`).  `explain()` adds a line
  `normal form: ...` when the normal form is printed differently.
  The proofs, the tactics, `variables()`, `instance()` and `cas()`
  use the normal form as before, and the theorems made by
  `instance()` and `cas()` are printed in it.  The printed form of
  some theorems changed, e.g. `ex_unfold`, `or_unfold` and `exE`
  are printed as defined.

### Fixed
- `Derivation._repr_latex_`: the space after "obligation", lost in
  0.12.0.


## [0.12.0] - 2026-12-04

Fixes for problems found while writing a lecture note on the
derivation ledger.

### Added
- `Derivation.unverified()` lists what nothing has checked: asserted
  steps, steps that fail the symbolic check and pass no numerical
  check (e.g. `n/a` for a hypothesis that random values do not
  satisfy), and open obligations.
- `Derivation.check(strict=True)` returns `False` also if
  `unverified()` is not empty.  The default (`strict=False`) is
  unchanged: `False` only for a numerical failure.

### Changed
- `mat_expand` expands a power of a sum to a positive integer, e.g.
  `(A + B)**2` to `A**2 + A*B + B*A + B**2` (`MatPow.expand()` leaves
  it), and takes scalar coefficients out of powers
  (`(2*x*B)**2` to `4*x**2*B**2`).  So the symbolic check of the
  ledger accepts `(A + B)**2 = A**2 + A*B + B*A + B**2` by
  `cas("expand")` or `cas(mat_expand)`.
- `rule` rewrites inside a power: with `Eq(Q**2, Q + I)`, `Q**3`
  becomes `Q*(Q + I)` or `(Q + I)*Q`.

### Fixed
- `Derivation._repr_latex_`: the title was put into `\textbf{}`
  without escaping (a title with `^` broke in MathJax), and `_` in
  the names (e.g. `cas mat_expand`, `rule A_sym`) was shown as `\_`
  in MathJax.  The special characters of TeX are now written outside
  `\text{}`/`\textbf{}`.


## [0.11.0] - 2026-11-30

Fixes for problems found while proving the Gauss-Markov theorem.

### Fixed
- `Derivation.check` (`Derivation.instance`): a definition with an
  inverse, e.g. `A = K**-1*X.T` with `Q.invertible(K)`, raised
  `NonInvertibleMatrixError` for a random singular `K` (e.g. when
  `X` has fewer rows than columns).  `Q.invertible(K)` is now checked
  as soon as `K` can be evaluated, and an instance with another
  singular inverse is skipped.
- `Theorem` (e.g. `Derivation.theorem`) printed a bound variable
  `s2` as `s`, and `instance(s2=...)` did not work.  The outer
  variables keep the names given by the user in printing,
  `variables()`, `instance()` and `cas()` (`Theorem.display`); the
  normal form used to compare statements (`Theorem.statement`) is
  unchanged.
- `Theorem.instance` bound a new free symbol and another outer
  variable of the same name together (`∀x y. P(x, y)` with
  `x := y` was `∀y. P(y, y)`; now `∀y y1. P(y, y1)`).
- Unification of a formula with a scalar variable in a matrix
  product (e.g. a ledger theorem `∀... s2. s2*D*D.T = ...`) raised
  `NotImplementedError: noncommutative scalars in MatMul`.  `Apply`
  of a scalar function is now commutative (so `Apply(Q, 3) + 3` is
  printed in this order, like `f(3) + 3`).
- Unification of matrix products splits the scalar coefficient into
  its factors, so `-?M` unifies with `(-s2)*A*A.T` (e.g.
  `psd(N - M)` of a definition with `psd(s2*C*C.T - s2*A*A.T)`).


## [0.10.0] - 2026-11-03

### Added
- `by_induct(rule, var)`: induction on a bound variable by an
  induction axiom with a predicate variable, like `induct` of
  Isabelle.
- `by_rewrite_asm` (`logic_tools.rewrite_goal_by_assumption`):
  rewriting by an equation among the premises of a subgoal, e.g. an
  induction hypothesis.
- `by_rewrite(..., occurrence=i)` and `rewrite_goal(..., occurrence=i)`
  rewrite only one occurrence.
- `examples/loewner_order.ipynb`: Vk ≼ Vk+1 and 0 ≼ Vk for all k, with
  induction introduced as an axiom.
- `docs/ai_guide.md`: "Axioms are fine", on what the framework is for
  (plausible arguments with every step checked, not proofs from first
  principles), and Recipe 6 (induction).

### Fixed
- `Theorem.instance` bound the predicates and the dimensions in the
  new terms (e.g. `mat_le` and `n` in a `Lambda`) as variables.


## [0.9.0] - 2026-11-03

### Added
- Logic with matrices: `parse_formula` and `Theorem` take `symbols`
  whose `MatrixSymbol`s may be bound (`∀M. psd(M) → ...`), and read
  equations `s = t`; `formula_str` prints `Eq` as `s = t`.
- Tactics in `sympy_matrix_tools.fol`: `by_rule` (one backward step),
  `by_rewrite` (rewriting by an equation theorem, as the substitution
  of equals), `by_cas` (a computation of SymPy on the terms of a
  subgoal) and `by_steps` (a sequence).  `by_auto` uses a theorem whose
  conclusion is `↔` or `∧` as its parts.  In `logic_tools`:
  `rewrite_goal`, `iter_rewrite_goal` and `cas_goal`.
- `Theorem.instance(x=t)` (forall elimination with explicit terms) and
  `Theorem.cas(func)` (terms computed by SymPy).
- `Proof`: structured proofs in forward style like Isar (`have` ...
  `show`); each step is proved at once.
- `Derivation.theorem(name)`: a derived fact of a ledger as a
  `Theorem` of kind "ledger", whose `verify()` requires symbolic and
  numerical checks of all its steps.
- `Theorem.dependencies()` and `Theorem.explain()`: the axioms, ledger
  facts and theorems that a theorem rests on.
- `ho_unify`: associative-commutative unification (`?M + ?N` with
  `A + B + C`) and associative unification of `MatMul` (`P.T*?M*P`
  with `P.T*A*B*P`).
- `examples/loewner_order.ipynb`: the Loewner order defined in the
  notebook, with two ledgers and backward and forward proofs.
- `docs/ai_guide.md`: a recipe for statements about matrices and a
  workflow for AI agents asked to prove or check an argument; the
  README has a prompt template.
- The weekly workflow has a manual input `force_failure`, which makes
  the tests fail on purpose to try the path that opens an issue.

### Changed
- Importing `sympy_matrix_tools.fol` applies
  `fix_Basic_MatrixSymbol_about_dummy()`.
- The normal form of formulas evaluates `MatMul`, `MatAdd` and
  `Transpose` as their operators do (e.g. `(P*x).T` is `x.T*P.T`).
- `Theorem.verify()` verifies the theorems used first, and runs a
  proof only once.

### Fixed
- Metavariables of matrices were lifted to a `MatApply` without its
  shape, and patterns with `MatrixSymbol` arguments were not solved,
  so the proofstates could not be used with matrices.
- The fallback matchers of SymPy could raise errors on matrix
  expressions during unification.


## [0.8.0] - 2026-10-23

### Added
- `parse_formula` (`sympy_matrix_tools.logic_parser`): reads formulas
  in the logical notation that `formula_str` prints (with ASCII
  alternatives), including metavariables and proofstates.
- `Theorem` accepts a string as its statement.
- `.github/workflows/sympy-latest.yml`: weekly tests with the latest
  SymPy, which open an issue on failure (only one at a time) and close
  it when the tests pass again.


## [0.7.1] - 2026-10-23

### Changed
- The documents in `docs/` explain in words what each function and
  class is for (MatrixWild, MatrixDummy, Apply, the steps of the
  proofstates, the parameters of `Sum_step_forward`, ...), with tables
  of the main names.

### Fixed
- `make_wild` raised `TypeError` for a `MatrixSymbol`.


## [0.7.0] - 2026-10-23

### Added
- Documents split into `docs/*.md` by topic, with a short README.
- `docs/ai_guide.md` and `llms.txt` for AI agents.
- This changelog.
- Example notebooks in `examples/` (`lq_control.ipynb`,
  `chain_rule.ipynb`, `first_order_logic.ipynb`), executed by
  `tests/test_examples.py`.

- `Derivation` checks expressions with undefined functions
  (`MatrixFunction` and `Function`) numerically, by substituting random
  polynomials for them.
- `derivative_str`: shows derivatives of undefined functions as
  `x'(t)`, `F'(a)`, `D_2F(a, b)` and `DF(a)[d]`; used in the reports
  of `Derivation`.
- Module docstrings and docstrings of the main functions.

### Changed
- `rule(name)` also rewrites a part of a sum and a contiguous part of
  a product, and the symbolic check identifies a (1, 1) matrix with
  its transpose using the symmetry facts cited in the step.
- The example of the LQ control derives also the optimal value.
- `pytest.ini` runs all the tests including doctests of the documents.

### Removed
- `examples/lq_control.py`, replaced by `examples/lq_control.ipynb`.
- pytest runs the doctests in `README.md` and `docs/*.md`.


## [0.6.0] - 2026-10-23

### Added
- `sympy_matrix_tools.derivation`: `Derivation`, a ledger of
  derivations.  Steps are justified by `cas(...)`, `rule(name)` or
  nothing (asserted), and checked symbolically and numerically with
  random rational matrices.  `solve_linear` with obligations, text and
  LaTeX reports, display aliases.
- `Grad`, an unevaluated gradient by a matrix.
- `examples/lq_control.py`.


## [0.5.0] - 2026-10-23

### Added
- `sympy_matrix_tools.hounif`: `ho_unify`, higher-order pattern
  unification with alpha-equivalence of `Lambda`.
- `auto` and `iter_auto`: proof search by backtracking with iterative
  deepening, with safe eliminations.
- `split_goals`, `formula_str` and `print_proofstate(..., pretty=True)`.
- `sympy_matrix_tools.fol`: first-order logic on the minimal core.
  `Exists`, `Or` and `Bot` are defined impredicatively; the rules and
  basic theorems are proved by `auto`.

### Fixed
- An unsound behavior of `remove_trivial_assumptions`: bound variables
  of a premise were dropped and could be unified with outer
  metavariables.
- The unifiers of SymPy's `match` and `unify` are validated before
  use.
- `check_most_trivial` was called with a wrong argument.


## [0.4.0] - 2026-10-22

### Added
- The chain rule for `MatrixFunction` by a scalar and by a matrix
  (`MatrixDerivative`, `MatrixSubs`, `ArraySubs`).
- `mat_diff`, which avoids bugs of `convert_array_to_matrix`.
- `mat_expand`, since `MatMul.expand()` of SymPy 1.14 does not expand
  scalar coefficients.
- `fix_Transpose_eval_derivative`, applied on import.

### Changed
- Requires SymPy >= 1.14; branches for older SymPy are removed.
- `fix_MatMul_args_cnc` does nothing (fixed in SymPy 1.11).

### Fixed
- Import errors and assumptions of `MatrixDummy` and `MatrixWild`
  with SymPy 1.14.
- A typo in `make_wild`.


## [0.3.6] and earlier (2022)

The history is logged in Japanese at
http://jrf.cocolog-nifty.com/statuses/2022/06/post-2c0e50.html .

- 0.3.x (2022-07 to 2022-10): Isabelle-style proofstates
  (`make_proofstate`, `melt_theorem`, `iter_resolve_implications`,
  `eresolve_implications`, `dresolve_implications`,
  `remove_trivial_assumptions`, ...); support for SymPy 1.11 (0.3.6).
- 0.2.x (2022-06 to 2022-07): `MatrixWild`, `MatrixDummy`, `Apply`,
  `MatApply`, `PredApply`, unification and rewriting
  (`rewriterules_from_eqs`, `resolve_mp`), renaming bound symbols,
  `conditional_apply`, and the first predicate logic with `ForAll`
  (0.2.7).
- 0.1.x (2022-05): `MatrixFunction`, functions for sequences
  (`Sum_step_forward`, ...), `MatSum`, `MatProduct`, the fix of
  `ExpectationMatrix.expand`.
- 0.0.x (2022-04): the first versions: `mat_coeff`, `mat_collect`,
  `mat_divide` and the fix of `MatMul.args_cnc`.

[0.8.0]: https://github.com/JRF-2018/sympy_matrix_tools/compare/v0.7.1...v0.8.0
[0.7.1]: https://github.com/JRF-2018/sympy_matrix_tools/compare/v0.7.0...v0.7.1
[0.7.0]: https://github.com/JRF-2018/sympy_matrix_tools/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/JRF-2018/sympy_matrix_tools/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/JRF-2018/sympy_matrix_tools/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/JRF-2018/sympy_matrix_tools/compare/v0.3.6...v0.4.0
[0.3.6]: https://github.com/JRF-2018/sympy_matrix_tools/releases/tag/v0.3.6
