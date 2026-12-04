/-
HfKondoAnalytic.lean : the analytic statements of level L2 (exp, log, derivatives, integrals), checked in
Lean 4 with Mathlib v4.36.0. Canonical tier: shared/canonical-equations/hf-l2-kondo-scaling.md.
Algebraic companion (core Lean, no Mathlib): ../HfKondo.lean.

Scaling variable l = ln(D0/D), so the bandwidth at stage l is D0 exp(-l). A flow is any function f with
f' = beta(f) on [0, L]; nothing is assumed about how it was computed.

  F1  flow1_hasDerivAt   g0/(1 - g0 l) solves dg/dl = g^2 where 1 - g0 l /= 0             (HF-L2-3)
  F2  flow1_invariant    any positive solution of dg/dl = g^2 on [0, L] keeps 1/g + l constant (HF-L2-4)
  F3  flow1_unique       hence it IS g0/(1 - g0 l): the closed form is the only positive solution
  F4  tk1_invariant      T_K = D0 exp(-l) exp(-1/g) is the same at every stage of the flow     (HF-L2-4)
  F5  flow2_invariant    any solution of dg/dl = g^2 - g^3/2 with 0 < g < 2 on [0, L] keeps
                         1/g - (1/2) log(g/(2 - g)) + l constant                                  (HF-L2-5)
  F6  tk2_invariant      T_K = D0 exp(-l) exp(-1/g) sqrt(g/(2 - g)) is the same at every stage    (HF-L2-6)
  F7  scaling_length1    int_a^b dg/g^2 = 1/a - 1/b for 0 < a <= b: the scaling length of one loop
  F8  scaling_length2    int_a^b 2 dg/(g^2 (2 - g)) = I(a) - I(b), I(g) = 1/g - (1/2) log(g/(2 - g)),
                         for 0 < a <= b < 2: the scaling length of two loops                    (HF-L2-5)

Premises that stay premises (not theorems, see the derivation ledger in the canonical tier): the beta
functions themselves (Anderson 1970: perturbative in g), and that the code's RK4 and Gauss-Legendre
approximate these exact objects (numerical, with measured bounds).

Verified on the station (LAPTOP-7697MAU5, Lean 4.36.0, Mathlib v4.36.0 fc4f59e) by the probe of 2026-11-24:
every theorem compiled at the first attempt; the closing steps below are the alternatives that succeeded there.
Finding of that compile: the invariants F2, F4 and F5 hold without 0 <= L (for L < 0 the interval is empty
and they are vacuous), so the hypothesis was removed from them; F3 and F6 keep it, because they use f 0.

Hypotheses:
  H1  f > 0 on [0, L] (F2-F4); 0 < f < 2 on [0, L] (F5, F6). A solution started at g0 > 0 stays positive,
      but that is not proved here; the hypothesis is stated instead.
  H2  0 < a <= b (F7), 0 < a <= b < 2 (F8): the integrands are continuous on [a, b].
-/

import Mathlib

open Real Set

namespace HF.KondoAnalytic

/-- The one-loop closed form. -/
noncomputable def flow1 (g0 l : ℝ) : ℝ := g0 / (1 - g0 * l)

/-- The two-loop invariant without the l: I(g) = 1/g - (1/2) log(g/(2 - g)). -/
noncomputable def inv2 (g : ℝ) : ℝ := g⁻¹ - log (g / (2 - g)) / 2

/-! ### One loop -/

/-- F1. -/
theorem flow1_hasDerivAt (g0 l : ℝ) (h : 1 - g0 * l ≠ 0) :
    HasDerivAt (flow1 g0) (flow1 g0 l ^ 2) l := by
  have hd : HasDerivAt (fun t => 1 - g0 * t) (-(g0 * 1)) l :=
    ((hasDerivAt_id' l).const_mul g0).const_sub 1
  have hq := (hasDerivAt_const (x := l) (c := g0)).fun_div hd h
  unfold flow1
  exact hq.congr_deriv (by field_simp; ring)

/-- F2. -/
theorem flow1_invariant (f : ℝ → ℝ) (L : ℝ)
    (hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2) t) (hpos : ∀ t ∈ Icc 0 L, 0 < f t) :
    ∀ t ∈ Icc 0 L, (f t)⁻¹ + t = (f 0)⁻¹ := by
  have hk : ∀ t ∈ Icc 0 L, HasDerivAt (fun s => (f s)⁻¹ + s) 0 t := by
    intro t ht
    have hne : f t ≠ 0 := (hpos t ht).ne'
    have h1 := ((hf t ht).fun_inv hne).fun_add (hasDerivAt_id' t)
    have h2 : f t ^ 2 ≠ 0 := pow_ne_zero 2 hne
    exact h1.congr_deriv (by rw [neg_div, div_self h2]; ring)
  have key := constant_of_has_deriv_right_zero (f := fun s => (f s)⁻¹ + s) (a := 0) (b := L)
    (fun t ht => (hk t ht).continuousAt.continuousWithinAt)
    (fun t ht => (hk t (Ico_subset_Icc_self ht)).hasDerivWithinAt)
  intro t ht
  have h := key t ht
  simpa using h

/-- F3. -/
theorem flow1_unique (f : ℝ → ℝ) (L : ℝ) (hL : 0 ≤ L)
    (hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2) t) (hpos : ∀ t ∈ Icc 0 L, 0 < f t) :
    ∀ t ∈ Icc 0 L, f t = flow1 (f 0) t := by
  intro t ht
  have h := flow1_invariant f L hf hpos t ht
  have hf0 : f 0 ≠ 0 := (hpos 0 (left_mem_Icc.2 hL)).ne'
  have hft : f t ≠ 0 := (hpos t ht).ne'
  have h' : (f t)⁻¹ = (f 0)⁻¹ - t := by linarith
  have e : f t * (1 - f 0 * t) = f 0 := by
    calc f t * (1 - f 0 * t) = f t * f 0 * ((f 0)⁻¹ - t) := by field_simp
      _ = f t * f 0 * (f t)⁻¹ := by rw [h']
      _ = f 0 := by field_simp
  have hne : 1 - f 0 * t ≠ 0 := by
    intro hz
    rw [hz, mul_zero] at e
    exact hf0 e.symm
  unfold flow1
  rw [eq_div_iff hne]
  exact e

/-- F4. -/
theorem tk1_invariant (f : ℝ → ℝ) (L D0 : ℝ)
    (hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2) t) (hpos : ∀ t ∈ Icc 0 L, 0 < f t) :
    ∀ t ∈ Icc 0 L, D0 * exp (-t) * exp (-(f t)⁻¹) = D0 * exp (-(f 0)⁻¹) := by
  intro t ht
  have h := flow1_invariant f L hf hpos t ht
  have e : -t + -(f t)⁻¹ = -(f 0)⁻¹ := by linarith
  rw [mul_assoc, ← exp_add, e]

/-! ### Two loops -/

/-- F5. -/
theorem flow2_invariant (f : ℝ → ℝ) (L : ℝ)
    (hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2 - f t ^ 3 / 2) t)
    (hrange : ∀ t ∈ Icc 0 L, 0 < f t ∧ f t < 2) :
    ∀ t ∈ Icc 0 L, inv2 (f t) + t = inv2 (f 0) := by
  have hk : ∀ t ∈ Icc 0 L, HasDerivAt (fun s => inv2 (f s) + s) 0 t := by
    intro t ht
    have hf0 : f t ≠ 0 := (hrange t ht).1.ne'
    have h2 : 2 - f t ≠ 0 := by linarith [(hrange t ht).2]
    have hq : f t / (2 - f t) ≠ 0 := div_ne_zero hf0 h2
    have hdq := (hf t ht).fun_div ((hf t ht).const_sub 2) h2
    have hlog := hdq.log hq
    have h1 := (((hf t ht).fun_inv hf0).fun_sub (hlog.div_const 2)).fun_add (hasDerivAt_id' t)
    unfold inv2
    exact h1.congr_deriv (by field_simp; ring)
  have key := constant_of_has_deriv_right_zero (f := fun s => inv2 (f s) + s) (a := 0) (b := L)
    (fun t ht => (hk t ht).continuousAt.continuousWithinAt)
    (fun t ht => (hk t (Ico_subset_Icc_self ht)).hasDerivWithinAt)
  intro t ht
  have h := key t ht
  simpa using h

/-- exp(-1/g) sqrt(g/(2 - g)) = exp(-I(g)) for 0 < g < 2. -/
theorem tk2_form (g : ℝ) (h0 : 0 < g) (h2 : g < 2) :
    exp (-g⁻¹) * √(g / (2 - g)) = exp (-inv2 g) := by
  have hq : 0 < g / (2 - g) := div_pos h0 (by linarith)
  have hs : √(g / (2 - g)) = exp (log (g / (2 - g)) / 2) := by
    rw [exp_half, exp_log hq]
  rw [hs, ← exp_add]
  unfold inv2
  congr 1
  ring

/-- F6. -/
theorem tk2_invariant (f : ℝ → ℝ) (L D0 : ℝ) (hL : 0 ≤ L)
    (hf : ∀ t ∈ Icc 0 L, HasDerivAt f (f t ^ 2 - f t ^ 3 / 2) t)
    (hrange : ∀ t ∈ Icc 0 L, 0 < f t ∧ f t < 2) :
    ∀ t ∈ Icc 0 L, D0 * exp (-t) * (exp (-(f t)⁻¹) * √(f t / (2 - f t)))
      = D0 * (exp (-(f 0)⁻¹) * √(f 0 / (2 - f 0))) := by
  intro t ht
  have h := flow2_invariant f L hf hrange t ht
  have h0 := hrange 0 (left_mem_Icc.2 hL)
  rw [tk2_form (f t) (hrange t ht).1 (hrange t ht).2, tk2_form (f 0) h0.1 h0.2, mul_assoc, ← exp_add]
  have e : -t + -inv2 (f t) = -inv2 (f 0) := by linarith
  rw [e]

/-! ### Scaling lengths (fundamental theorem of calculus) -/

/-- F7. -/
theorem scaling_length1 (a b : ℝ) (ha : 0 < a) (hab : a ≤ b) :
    ∫ g in a..b, (g ^ 2)⁻¹ = a⁻¹ - b⁻¹ := by
  have hpos : ∀ x ∈ uIcc a b, 0 < x := by
    intro x hx
    rw [uIcc_of_le hab] at hx
    exact lt_of_lt_of_le ha hx.1
  have hderiv : ∀ x ∈ uIcc a b, HasDerivAt (fun y => -y⁻¹) ((x ^ 2)⁻¹) x := by
    intro x hx
    exact (hasDerivAt_inv (hpos x hx).ne').fun_neg.congr_deriv (neg_neg _)
  have hc : Continuous (fun g : ℝ => g ^ 2) := by fun_prop
  have hcont : ContinuousOn (fun g : ℝ => (g ^ 2)⁻¹) (uIcc a b) :=
    hc.continuousOn.inv₀ (fun x hx => pow_ne_zero 2 (hpos x hx).ne')
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  ring

/-- F8. -/
theorem scaling_length2 (a b : ℝ) (ha : 0 < a) (hab : a ≤ b) (hb : b < 2) :
    ∫ g in a..b, 2 / (g ^ 2 * (2 - g)) = inv2 a - inv2 b := by
  have hin : ∀ x ∈ uIcc a b, 0 < x ∧ x < 2 := by
    intro x hx
    rw [uIcc_of_le hab] at hx
    exact ⟨lt_of_lt_of_le ha hx.1, lt_of_le_of_lt hx.2 hb⟩
  have hderiv : ∀ x ∈ uIcc a b, HasDerivAt (fun y => -inv2 y) (2 / (x ^ 2 * (2 - x))) x := by
    intro x hx
    have hx0 : x ≠ 0 := (hin x hx).1.ne'
    have hx2 : 2 - x ≠ 0 := by linarith [(hin x hx).2]
    have hq : x / (2 - x) ≠ 0 := div_ne_zero hx0 hx2
    have hdq := (hasDerivAt_id' x).fun_div ((hasDerivAt_id' x).const_sub 2) hx2
    have hlog := hdq.log hq
    have h1 := ((hasDerivAt_inv hx0).fun_sub (hlog.div_const 2)).fun_neg
    unfold inv2
    exact h1.congr_deriv (by field_simp; ring)
  have hc : Continuous (fun g : ℝ => g ^ 2 * (2 - g)) := by fun_prop
  have h0 : ∀ x ∈ uIcc a b, x ^ 2 * (2 - x) ≠ 0 := by
    intro x hx
    have := hin x hx
    exact mul_ne_zero (pow_ne_zero 2 this.1.ne') (by linarith [this.2])
  have hcont : ContinuousOn (fun g : ℝ => 2 / (g ^ 2 * (2 - g))) (uIcc a b) :=
    continuousOn_const.div hc.continuousOn h0
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  ring

end HF.KondoAnalytic

#print axioms HF.KondoAnalytic.flow1_hasDerivAt
#print axioms HF.KondoAnalytic.flow1_invariant
#print axioms HF.KondoAnalytic.flow1_unique
#print axioms HF.KondoAnalytic.tk1_invariant
#print axioms HF.KondoAnalytic.flow2_invariant
#print axioms HF.KondoAnalytic.tk2_form
#print axioms HF.KondoAnalytic.tk2_invariant
#print axioms HF.KondoAnalytic.scaling_length1
#print axioms HF.KondoAnalytic.scaling_length2
