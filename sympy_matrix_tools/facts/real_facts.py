# -*- coding: utf-8 -*-
"""Facts about the real numbers: order, exp, log, sqrt, abs, squares.

Each axiom cites the theorem of Mathlib that states it (its direction
for an iff).  The variables are real numbers.  Facts that SymPy
computes by itself (exp(log(x)) = x, sqrt(x)**2 = x, Abs(x) >= 0,
exp(a)*exp(b) = exp(a + b)) are not here.

>>> from sympy_matrix_tools.facts import reals
>>> reals.exp_pos
axiom exp_pos: ∀x. [exp(x) > 0]
>>> [th.name for th in reals.find("exp(_) <= exp(_)")]
['exp_le_exp']
"""

__version__ = '0.65.0' # Time-stamp: <2026-12-18T05:08:27Z>

from . import Pack

reals = Pack("reals")
_A = reals.axiom

# Order
_A("le_trans", "∀a b c. [a <= b] ∧ [b <= c] → [a <= c]",
   "Mathlib: le_trans")
_A("lt_of_lt_of_le", "∀a b c. [a < b] ∧ [b <= c] → [a < c]",
   "Mathlib: lt_of_lt_of_le")
_A("lt_of_le_of_lt", "∀a b c. [a <= b] ∧ [b < c] → [a < c]",
   "Mathlib: lt_of_le_of_lt")
_A("add_le_add", "∀a b c d. [a <= b] ∧ [c <= d] → [a + c <= b + d]",
   "Mathlib: add_le_add", tags=("gcongr",))
_A("mul_pos", "∀a b. [a > 0] ∧ [b > 0] → [a*b > 0]",
   "Mathlib: mul_pos", tags=("auto", "positivity"))
_A("mul_nonneg", "∀a b. [a >= 0] ∧ [b >= 0] → [a*b >= 0]",
   "Mathlib: mul_nonneg", tags=("auto", "positivity"))
_A("mul_le_mul_of_nonneg_left",
   "∀a b c. [a <= b] ∧ [c >= 0] → [c*a <= c*b]",
   "Mathlib: mul_le_mul_of_nonneg_left", tags=("gcongr",))
_A("mul_lt_mul_of_pos_left", "∀a b c. [a < b] ∧ [c > 0] → [c*a < c*b]",
   "Mathlib: mul_lt_mul_of_pos_left", tags=("gcongr",))
_A("div_le_one_of_le", "∀a b. [b > 0] ∧ [a <= b] → [a/b <= 1]",
   "Mathlib: div_le_one_of_le₀")

# Squares
_A("sq_nonneg", "∀a. [a**2 >= 0]", "Mathlib: sq_nonneg",
   tags=("auto", "positivity"))
_A("two_mul_le_add_sq", "∀a b. [2*a*b <= a**2 + b**2]",
   "Mathlib: two_mul_le_add_sq")
_A("pow_le_pow_left", "∀a b n. [0 <= a] ∧ [a <= b] ∧ [n >= 0] → "
   "[a**n <= b**n]", "Mathlib: pow_le_pow_left₀", tags=("gcongr",))

# exp
_A("exp_pos", "∀x. [exp(x) > 0]", "Mathlib: Real.exp_pos",
   tags=("auto", "positivity"))
_A("exp_le_exp", "∀a b. [a <= b] → [exp(a) <= exp(b)]",
   "Mathlib: Real.exp_le_exp", tags=("gcongr",))
_A("exp_lt_exp", "∀a b. [a < b] → [exp(a) < exp(b)]",
   "Mathlib: Real.exp_lt_exp", tags=("gcongr",))
_A("add_one_le_exp", "∀x. [x + 1 <= exp(x)]", "Mathlib: Real.add_one_le_exp")

# log
_A("log_exp", "∀x. log(exp(x)) = x", "Mathlib: Real.log_exp",
   tags=("simp",))
_A("log_mul", "∀x y. [x > 0] ∧ [y > 0] → log(x*y) = log(x) + log(y)",
   "Mathlib: Real.log_mul")
_A("log_div", "∀x y. [x > 0] ∧ [y > 0] → log(x/y) = log(x) - log(y)",
   "Mathlib: Real.log_div")
_A("log_pow", "∀x a. [x > 0] → log(x**a) = a*log(x)",
   "Mathlib: Real.log_rpow")
_A("log_le_log", "∀a b. [0 < a] ∧ [a <= b] → [log(a) <= log(b)]",
   "Mathlib: Real.log_le_log", tags=("gcongr",))
_A("log_lt_log", "∀a b. [0 < a] ∧ [a < b] → [log(a) < log(b)]",
   "Mathlib: Real.log_lt_log", tags=("gcongr",))
_A("log_pos", "∀x. [x > 1] → [log(x) > 0]", "Mathlib: Real.log_pos",
   tags=("auto", "positivity"))
_A("log_nonneg", "∀x. [x >= 1] → [log(x) >= 0]",
   "Mathlib: Real.log_nonneg", tags=("auto", "positivity"))
_A("log_le_sub_one_of_pos", "∀x. [x > 0] → [log(x) <= x - 1]",
   "Mathlib: Real.log_le_sub_one_of_pos")

# sqrt
_A("sqrt_nonneg", "∀x. [x >= 0] → [sqrt(x) >= 0]",
   "Mathlib: Real.sqrt_nonneg", tags=("auto", "positivity"))
_A("sqrt_sq", "∀x. [x >= 0] → sqrt(x**2) = x", "Mathlib: Real.sqrt_sq",
   tags=("simp",))
_A("sqrt_le_sqrt", "∀a b. [0 <= a] ∧ [a <= b] → [sqrt(a) <= sqrt(b)]",
   "Mathlib: Real.sqrt_le_sqrt", tags=("gcongr",))

# abs
_A("abs_of_nonneg", "∀x. [x >= 0] → Abs(x) = x", "Mathlib: abs_of_nonneg",
   tags=("simp",))
_A("abs_of_neg", "∀x. [x < 0] → Abs(x) = -x", "Mathlib: abs_of_neg",
   tags=("simp",))
_A("le_abs_self", "∀x. [x <= Abs(x)]", "Mathlib: le_abs_self")
_A("neg_abs_le", "∀x. [-Abs(x) <= x]", "Mathlib: neg_abs_le")
_A("abs_add", "∀x y. [Abs(x + y) <= Abs(x) + Abs(y)]", "Mathlib: abs_add")
_A("abs_le_of", "∀x a. [-a <= x] ∧ [x <= a] → [Abs(x) <= a]",
   "Mathlib: abs_le (←)")
_A("sq_abs", "∀x. Abs(x)**2 = x**2", "Mathlib: sq_abs", tags=("simp",))
