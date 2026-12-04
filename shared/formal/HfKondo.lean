/-
HfKondo.lean : the algebra of level L2 of the heavy-fermions reference (Schrieffer-Wolff, poor man's
scaling, the Kondo temperature), checked in Lean 4 (core only, no Mathlib). Canonical tier:
shared/canonical-equations/hf-l2-kondo-scaling.md (HF-L2-1 .. 7).

Every statement is algebra over any linearly ordered field K. Quotients are written as products where a
denominator could vanish, so that each theorem states its non-zero hypotheses explicitly.

  C1  sw_symmetric     at eps_d = -U/2 the Schrieffer-Wolff coupling J = 2V^2 (1/a + 1/b), a = -eps_d,
                       b = eps_d + U, is 8V^2/U (stated as J a b = 2V^2 (a + b) => U J = 8 V^2) (HF-L2-1)
  C2  sw_pos           J > 0 in the local-moment regime a > 0, b > 0, V /= 0: antiferromagnetic (HF-L2-1)
  C3  sw_excess        with the exact two-site splitting D (8V^2 - U D = 2 D^2, proved in HfTwoSite.lean as
                       and_exchange_identity): U (J - D) = 2 D^2, hence 0 <= J - D <= 2 J^2/U. The
                       Schrieffer-Wolff value overestimates the splitting, by a relative O(J/U) (HF-L2-2)
  D1  rg_semigroup     one-loop flow g(l) = g0/(1 - g0 l) (stated as h (1 - g0 l) = g0): flowing by l1 and
                       then by l2 is flowing by l1 + l2 -- the renormalisation-group property (HF-L2-3)
  D2  rg_invariant     along it 1/g + l is constant: 1/h = 1/g0 - l, the invariant behind
                       T_K = D exp(-1/g) (HF-L2-4)
  D3  kondo_series     g(l) - (g0 + g0^2 l + g0^3 l^2) = g0^4 l^3/(1 - g0 l): Kondo's logarithm is the
                       second-order term of the flow, the remainder is fourth order (HF-L2-4)
  D4  twoloop_partial_fractions
                       2/(g^2 (2 - g)) = 1/g^2 + 1/(2g) + 1/(2(2 - g)): the integrand of the two-loop
                       scaling length 1/beta, beta = g^2 - g^3/2; integrated, it gives the invariant
                       1/g - (1/2) ln(g/(2 - g)) + l behind T_K = D exp(-1/g) sqrt(g/(2 - g)) (HF-L2-5, 6)
  E1  haldane_exponent with Delta = pi rho0 V^2 and U J = 8V^2: pi U (rho0 J) = 8 Delta, so the one-loop
                       exponent 1/g = pi U/(8 Delta) is the leading exponent of Haldane's T_K (HF-L2-7)

Not proved here: the statements that need exp and ln as functions (that T_K is invariant along the flow,
the two-loop invariant itself) and the derivative in dg/dl. They need a real-analysis library (Mathlib);
the algebra they rest on is above, and tests/test_l2_oracle.py checks the analytic statements numerically.

Hypotheses and where the text states them:
  H1  a > 0, b > 0 (local-moment regime -U < eps_d < 0)   stated in HF-L2-1; needed only for C2
  H2  U /= 0 (C1); g0 /= 0, h /= 0 (D2); g /= 0, 2 - g /= 0 (D4)   the quotients exist
  H3  U > 0, 0 <= D <= J for the upper bound in C3        D >= 0 and D <= 8V^2/U are and_exchange_nonneg and
                                                          and_exchange_bounds of HfTwoSite.lean
-/

open Lean Grind Std

set_option linter.unusedSectionVars false

namespace HF.Kondo

variable {K : Type} [Field K] [LE K] [LT K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K]

/-! ### C1-C3: Schrieffer-Wolff -/

/-- C1: at the symmetric point a = b = U/2 the coupling is 8V^2/U. -/
theorem sw_symmetric (V U J : K) (hU : U ≠ 0) (hJ : J * (U / 2) * (U / 2) = 2 * (V * V) * (U / 2 + U / 2)) :
    U * J = 8 * (V * V) := by
  have h : U * (U * J - 8 * (V * V)) = 0 := by grind
  grind

/-- C2: J > 0 in the local-moment regime. -/
theorem sw_pos (V a b J : K) (ha : 0 < a) (hb : 0 < b) (hV : V ≠ 0) (hJ : J * a * b = 2 * (V * V) * (a + b)) :
    0 < J := by
  have hab : 0 < a * b := OrderedRing.mul_pos ha hb
  have hVV : 0 < V * V := by
    have := OrderedRing.sq_nonneg (a := V)
    have : V * V ≠ 0 := by grind
    grind
  have hrhs : 0 < 2 * (V * V) * (a + b) := by
    have h2 : (0 : K) < 2 * (V * V) := by grind
    exact OrderedRing.mul_pos h2 (by grind)
  apply Classical.byContradiction
  intro hJ0
  have hn : 0 ≤ -J := by grind
  have := OrderedRing.mul_nonneg hn (Std.le_of_lt hab)
  grind

/-- C3: the Schrieffer-Wolff value exceeds the exact two-site splitting by 2 D^2/U. -/
theorem sw_excess (V U D J : K) (hid : 8 * (V * V) - U * D = 2 * (D * D)) (hJ : U * J = 8 * (V * V)) :
    U * (J - D) = 2 * (D * D) := by
  grind

/-- C3: hence 0 <= U (J - D) <= 2 J^2 when 0 <= D <= J. -/
theorem sw_excess_bounds (V U D J : K) (hid : 8 * (V * V) - U * D = 2 * (D * D)) (hJ : U * J = 8 * (V * V))
    (hD : 0 ≤ D) (hDJ : D ≤ J) : 0 ≤ U * (J - D) ∧ U * (J - D) ≤ 2 * (J * J) := by
  have e := sw_excess V U D J hid hJ
  have hsq : 0 ≤ D * D := OrderedRing.mul_nonneg hD hD
  have hJD : 0 ≤ J - D := by grind
  have hJpD : 0 ≤ J + D := by grind
  have hdiff : 0 ≤ (J - D) * (J + D) := OrderedRing.mul_nonneg hJD hJpD
  constructor <;> grind

/-! ### D1-D4: poor man's scaling -/

/-- D1: the one-loop flow is a one-parameter group: g0 -> h1 (by l1) -> h2 (by l2) equals g0 -> h2 by
l1 + l2. -/
theorem rg_semigroup (g l1 l2 h1 h2 : K) (e1 : h1 * (1 - g * l1) = g) (e2 : h2 * (1 - h1 * l2) = h1) :
    h2 * (1 - g * (l1 + l2)) = g := by
  have a := congrArg (· * (1 - g * l1)) e2
  have b := congrArg (· * (h2 * l2)) e1
  grind

/-- D2: the invariant 1/g + l. -/
theorem rg_invariant (g l h : K) (hg : g ≠ 0) (hh : h ≠ 0) (e : h * (1 - g * l) = g) :
    1 / h = 1 / g - l := by
  grind

/-- D3: the one-loop flow against its third-order series. -/
theorem kondo_series (g l h : K) (e : h * (1 - g * l) = g) :
    (h - (g + g * g * l + g * g * g * (l * l))) * (1 - g * l) = g * g * g * g * (l * l * l) := by
  grind

/-- D4: partial fractions of the two-loop integrand 1/beta = 2/(g^2 (2 - g)). -/
theorem twoloop_partial_fractions (g : K) (hg : g ≠ 0) (h2 : 2 - g ≠ 0) :
    2 / (g * g * (2 - g)) = 1 / (g * g) + 1 / (2 * g) + 1 / (2 * (2 - g)) := by
  grind

/-! ### E1: from the Anderson parameters -/

/-- E1: pi U (rho0 J) = 8 Delta, i.e. 1/g = pi U/(8 Delta). -/
theorem haldane_exponent (rho V U J Delta pi : K) (hJ : U * J = 8 * (V * V)) (hD : Delta = pi * rho * (V * V)) :
    pi * U * (rho * J) = 8 * Delta := by
  have a := congrArg (· * (pi * rho)) hJ
  grind

end HF.Kondo

#print axioms HF.Kondo.sw_symmetric
#print axioms HF.Kondo.sw_pos
#print axioms HF.Kondo.sw_excess
#print axioms HF.Kondo.sw_excess_bounds
#print axioms HF.Kondo.rg_semigroup
#print axioms HF.Kondo.rg_invariant
#print axioms HF.Kondo.kondo_series
#print axioms HF.Kondo.twoloop_partial_fractions
#print axioms HF.Kondo.haldane_exponent
