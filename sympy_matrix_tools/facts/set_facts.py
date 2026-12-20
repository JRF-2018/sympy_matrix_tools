# -*- coding: utf-8 -*-
"""Facts about sets.

A set variable A is a predicate, and x ∈ A is A(x) (Set α = α → Prop
of Lean): parse_formula reads the operations of sets in membership,

  * x ∈ A ∪ B, A ∩ B, A ∖ B (or A \\ B), Aᶜ: A(x) ∨ B(x), A(x) ∧ B(x),
    A(x) ∧ ¬B(x), ¬A(x);
  * x ∈ {y | φ(y)} is φ(x), and x ∈ {y ∈ A | φ(y)} is A(x) ∧ φ(x);
  * x ∈ image(f, A) (f '' A) is ∃y. A(y) ∧ f(y) = x, and x ∈
    preimage(f, A) (f ⁻¹' A) is f(x) ∈ A;
  * x ∈ ∅ is ⊥, x ∈ univ is True;
  * A ⊆ B is ∀x. x ∈ A → x ∈ B, and A = B (of sets) is ∀x. x ∈ A ↔
    x ∈ B (Set.ext).

A name is a set variable where it is used as a set (on the right of
∈, beside ⊆, or in an operation of sets).  The sets of SymPy
(Interval(0, 1), {0, 1}, S.Reals) stay Contains(x, S); by_linarith
reads a premise x ∈ Interval(a, b) as its bounds.  So the algebra of
sets is propositional in each element: by_tauto() proves A ∪ B = B ∪
A, (A ∩ B)ᶜ = Aᶜ ∪ Bᶜ, A ∩ (B ∪ C) = (A ∩ B) ∪ (A ∩ C), ... (SymPy
computes some of them to True by itself), and this pack has the facts
that need the quantifiers.

>>> from sympy_matrix_tools.facts import sets
>>> sets.subset_trans
theorem subset_trans: ∀A B C. A ⊆ B ∧ B ⊆ C → A ⊆ C
"""

__version__ = '0.71.0' # Time-stamp: <2026-12-20T15:08:34Z>

from sympy import Symbol
from . import Pack

sets = Pack("sets")

_R = {k: Symbol(k, real=True) for k in ("a", "b", "c", "x")}


def _lemmas ():
    from ..fol import by_auto, by_tauto, SAFE, exI
    L = sets.lemma
    L("subset_trans", "∀A B C. A ⊆ B ∧ B ⊆ C → A ⊆ C", by_auto(),
      cite="Mathlib: Set.Subset.trans")
    L("subset_antisymm", "∀A B. A ⊆ B ∧ B ⊆ A → A = B",
      by_auto(safe=SAFE), cite="Mathlib: Set.Subset.antisymm")
    L("union_subset", "∀A B C. A ⊆ C ∧ B ⊆ C → A ∪ B ⊆ C",
      by_auto(safe=SAFE), cite="Mathlib: Set.union_subset")
    L("subset_inter", "∀A B C. A ⊆ B ∧ A ⊆ C → A ⊆ B ∩ C", by_auto(),
      cite="Mathlib: Set.subset_inter")
    L("subset_union_left", "∀A B. A ⊆ A ∪ B", by_tauto(),
      cite="Mathlib: Set.subset_union_left")
    L("inter_subset_left", "∀A B. A ∩ B ⊆ A", by_tauto(),
      cite="Mathlib: Set.inter_subset_left")
    L("diff_subset", "∀A B. A ∖ B ⊆ A", by_tauto(),
      cite="Mathlib: Set.diff_subset")
    L("empty_subset", "∀A. ∅ ⊆ A", by_tauto(),
      cite="Mathlib: Set.empty_subset")
    L("compl_subset_compl", "∀A B. A ⊆ B → Bᶜ ⊆ Aᶜ", by_auto(),
      cite="Mathlib: Set.compl_subset_compl (←)")
    L("mem_image_of_mem", "∀f A x. x ∈ A → f(x) ∈ image(f, A)",
      by_auto(exI), cite="Mathlib: Set.mem_image_of_mem")
    L("image_subset", "∀f A B. A ⊆ B → image(f, A) ⊆ image(f, B)",
      by_auto(exI, safe=SAFE), cite="Mathlib: Set.image_subset")
    L("subset_preimage_image", "∀f A. A ⊆ preimage(f, image(f, A))",
      by_auto(exI), cite="Mathlib: Set.subset_preimage_image")
    L("preimage_mono", "∀f A B. A ⊆ B → preimage(f, A) ⊆ preimage(f, B)",
      by_auto(), cite="Mathlib: Set.preimage_mono")


_lemmas()

# Facts with the equality of elements, which auto does not reason with:
# cited.
sets.axiom("image_preimage_subset",
           "∀f B. image(f, preimage(f, B)) ⊆ B",
           "Mathlib: Set.image_preimage_subset")
sets.axiom("image_union",
           "∀f A B. image(f, A ∪ B) = image(f, A) ∪ image(f, B)",
           "Mathlib: Set.image_union")

# The intervals and finite sets of SymPy.  by_linarith reads a premise
# x ∈ Interval(a, b) by itself; these are for by_auto and for the
# conclusions.  (a ∈ {a, b}, A ⊆ A and A ⊆ univ SymPy computes to
# True.)
sets.axiom("mem_Icc_of", "∀a b x. [a <= x] ∧ [x <= b] → "
           "x ∈ Interval(a, b)", "Mathlib: Set.mem_Icc (←)",
           symbols=_R)
sets.axiom("mem_Ico_of", "∀a b x. [a <= x] ∧ [x < b] → "
           "x ∈ Interval.Ropen(a, b)", "Mathlib: Set.mem_Ico (←)",
           symbols=_R)
sets.axiom("mem_Ioc_of", "∀a b x. [a < x] ∧ [x <= b] → "
           "x ∈ Interval.Lopen(a, b)", "Mathlib: Set.mem_Ioc (←)",
           symbols=_R)
sets.axiom("mem_Ioo_of", "∀a b x. [a < x] ∧ [x < b] → "
           "x ∈ Interval.open(a, b)", "Mathlib: Set.mem_Ioo (←)",
           symbols=_R)
sets.axiom("mem_pair", "∀a b x. x ∈ {a, b} → x = a ∨ x = b",
           "Mathlib: Set.mem_insert_iff (→)", symbols=_R)

# The sets of numbers of SymPy: ℕ ⊆ ℕ₀ ⊆ ℤ ⊆ ℚ ⊆ ℝ, as memberships
# (by_omega proves the first two: it reads x ∈ S.Naturals0 as an integer
# x >= 0, also in a conclusion), and the integers with their bounds.
# With these, by_auto passes between the sets (x ∈ S.Naturals → x ∈
# S.Reals).
def _number_sets ():
    from ..fol import by_omega
    sets.lemma("mem_nat0_of_mem_nat",
               "∀x. x ∈ S.Naturals → x ∈ S.Naturals0", by_omega(),
               cite="Mathlib: PNat.val (ℕ+ ⊆ ℕ)")
    sets.lemma("mem_int_of_mem_nat0",
               "∀x. x ∈ S.Naturals0 → x ∈ S.Integers", by_omega(),
               cite="Mathlib: Int.ofNat (ℕ ⊆ ℤ)")
    sets.lemma("mem_nat0_of_int_nonneg",
               "∀x. x ∈ S.Integers ∧ [x >= 0] → x ∈ S.Naturals0",
               by_omega(), cite="Mathlib: Int.toNat_of_nonneg")
    sets.lemma("mem_nat_of_int_pos",
               "∀x. x ∈ S.Integers ∧ [x > 0] → x ∈ S.Naturals",
               by_omega(), cite="Mathlib: Int.toNat_of_nonneg (0 < x)")


_number_sets()
sets.axiom("mem_rat_of_mem_int", "∀x. x ∈ S.Integers → x ∈ S.Rationals",
           "Mathlib: Int.cast (ℤ ⊆ ℚ)")
sets.axiom("mem_real_of_mem_rat", "∀x. x ∈ S.Rationals → x ∈ S.Reals",
           "Mathlib: Rat.cast (ℚ ⊆ ℝ)")

def _real_of ():
    from ..fol import by_auto
    sets.lemma("mem_real_of_mem_int", "∀x. x ∈ S.Integers → x ∈ S.Reals",
               by_auto(sets.mem_rat_of_mem_int, sets.mem_real_of_mem_rat),
               cite="Mathlib: Int.cast (ℤ ⊆ ℝ)")


_real_of()
