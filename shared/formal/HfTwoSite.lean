/-
HfTwoSite.lean : the closed forms of levels L0 and L1 of the heavy-fermions reference, checked in Lean 4
(core only, no Mathlib). Canonical tier: shared/canonical-equations/hf-l0-two-site-models.md (HF-L0-3..8)
and hf-l1-anderson-hartree-fock.md (HF-L1-9).

What is proved, and from what. Every statement is algebra over any linearly ordered field K; square roots
enter only as a number s (or r) with s * s = ... and s >= 0, so that no real-number library is needed.

  The premise of Part A is the 4 x 4 matrix of the sector (N = 2, 2Sz = 0) of a two-site cluster in the
  basis and sign convention of shared/physics/hf_ed.py (states 3, 6, 9, 12 as bit masks of the modes
  2i + s; Jordan-Wigner signs). That this matrix is the Hamiltonian of the code is not proved here: the test
  tests/test_formal.py compares it entry by entry with the matrix the oracle builds.

  A1  hm_*            the sector matrix H(w, e0, e1, U0, U1) written out (premise, see above)
  A2  dimer_*         Hubbard dimer (w = -t, e = 0, U0 = U1 = U): four eigenpairs E_-, E_+, 0, U with
                      E_- = (U - s)/2, s * s = U^2 + 16 t^2; mutually orthogonal vectors; E_- is the lowest
                      for U >= 0 (HF-L0-3)
  A3  dimer_docc      the ionic weight of the ground vector is (1 - U/s)/2 (HF-L0-4), stated without division
  A4  and_*           symmetric two-site Anderson model (w = V, e0 = -U/2, e1 = 0, U0 = U, U1 = 0): eigenpairs,
                      E_0 = -U/4 - r, r * r = U^2/16 + 4 V^2 (HF-L0-6); the triplet at -U/2
  A5  and_exchange_*  the singlet-triplet splitting D = r - U/4 obeys 8V^2 - U D = 2 D^2 exactly, hence
                      8 V^2 U/(U^2 + 16 V^2) <= D <= 8 V^2/U: the Schrieffer-Wolff value 8V^2/U as an
                      upper bound, approached from below (HF-L0-7)
  B1  uhf_*           two-site unrestricted Hartree-Fock (HF-L1-9): with U^2 (1 - m^2) = 16 V^2 the lowest
                      one-body level -U(1 + m)/4 and its vector solve the self-consistency, n_up = (1 + m)/2
  B2  uhf_energy      E_UHF = -U/2 - 4V^2/U (as U E = -U^2/2 - 4 V^2)
  B3  half_exchange   E_T - E_UHF = 4V^2/U is at least half of the exact splitting D and at most
                      (U^2 + 16V^2)/(2U^2) times it: Hartree-Fock recovers half of the exchange, exactly in
                      the limit V/U -> 0

Hypotheses and where the text states them:
  H1  s >= 0, r >= 0 (the positive square root)      stated ("sqrt") in HF-L0-3, HF-L0-6
  H2  U >= 0 (repulsion)                              silent in HF-L0-1; NOT needed: A2 and A5 hold for
                                                      either sign of U (s >= |U| and r >= |U|/4 follow)
  H3  t /= 0, V /= 0 where a vector must be non-zero  silent in the text (at t = 0 the dimer is degenerate)
  H4  U >> V                                          stated as a limit in HF-L0-7 and HF-L1-9; NOT needed:
                                                      A5 and B1-B3 are exact for every U (the limit is read
                                                      off the bounds)
-/

open Lean Grind Std

set_option linter.unusedSectionVars false

namespace HF.TwoSite

variable {K : Type} [Field K] [LE K] [LT K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K]

/-- A1: the sector (N = 2, 2Sz = 0) matrix applied to a vector (x0, x1, x2, x3), states 3, 6, 9, 12.
w = h_01 (hopping matrix element), e0, e1 on-site energies, U0, U1 on-site repulsions. -/
def hm0 (w e0 _e1 U0 _U1 : K) (x0 x1 x2 _x3 : K) : K := (2 * e0 + U0) * x0 - w * x1 + w * x2
def hm1 (w e0 e1 _U0 _U1 : K) (x0 x1 _x2 x3 : K) : K := -w * x0 + (e0 + e1) * x1 - w * x3
def hm2 (w e0 e1 _U0 _U1 : K) (x0 _x1 x2 x3 : K) : K := w * x0 + (e0 + e1) * x2 + w * x3
def hm3 (w _e0 e1 _U0 U1 : K) (_x0 x1 x2 x3 : K) : K := -w * x1 + w * x2 + (2 * e1 + U1) * x3

/-- (x0..x3) is an eigenvector of the sector matrix with eigenvalue E. -/
def IsEigen (w e0 e1 U0 U1 E x0 x1 x2 x3 : K) : Prop :=
  hm0 w e0 e1 U0 U1 x0 x1 x2 x3 = E * x0 ∧ hm1 w e0 e1 U0 U1 x0 x1 x2 x3 = E * x1 ∧
  hm2 w e0 e1 U0 U1 x0 x1 x2 x3 = E * x2 ∧ hm3 w e0 e1 U0 U1 x0 x1 x2 x3 = E * x3

/-! ### A2-A3: the Hubbard dimer -/

/-- A2: the ground vector (E, 2t, -2t, E) with E = (U - s)/2, s^2 = U^2 + 16 t^2. -/
theorem dimer_ground (t U s E : K) (hs : s * s = U * U + 16 * (t * t)) (hE : 2 * E = U - s) :
    IsEigen (-t) 0 0 U U E E (2 * t) (-2 * t) E := by
  simp only [IsEigen, hm0, hm1, hm2, hm3]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- A2: the upper singlet, same vector form with E = (U + s)/2. -/
theorem dimer_upper (t U s E : K) (hs : s * s = U * U + 16 * (t * t)) (hE : 2 * E = U + s) :
    IsEigen (-t) 0 0 U U E E (2 * t) (-2 * t) E := by
  simp only [IsEigen, hm0, hm1, hm2, hm3]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- A2: the Sz = 0 member of the triplet (0, 1, 1, 0) at 0, and the antisymmetric ionic state (1, 0, 0, -1) at U. -/
theorem dimer_triplet (t U : K) : IsEigen (-t) 0 0 U U 0 0 1 1 0 := by
  simp only [IsEigen, hm0, hm1, hm2, hm3]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

theorem dimer_ionic (t U : K) : IsEigen (-t) 0 0 U U U 1 0 0 (-1) := by
  simp only [IsEigen, hm0, hm1, hm2, hm3]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- A2: the four vectors are mutually orthogonal (so the four eigenpairs are the whole spectrum of the
4 x 4 sector, once the vectors are non-zero: t /= 0). -/
theorem dimer_orthogonal (t Em Ep : K) (hprod : Em * Ep = -4 * (t * t)) :
    -- ground . upper, ground . triplet, ground . ionic, triplet . ionic
    Em * Ep + (2 * t) * (2 * t) + (-2 * t) * (-2 * t) + Em * Ep = 0
    ∧ Em * 0 + (2 * t) * 1 + (-2 * t) * 1 + Em * 0 = 0
    ∧ Em * 1 + (2 * t) * 0 + (-2 * t) * 0 + Em * (-1) = 0
    ∧ (0 : K) * 1 + 1 * 0 + 1 * 0 + 0 * (-1) = 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- A2: the product of the two singlet eigenvalues is -4t^2 (both roots of E^2 - U E - 4 t^2). -/
theorem dimer_roots (t U s Em Ep : K) (hs : s * s = U * U + 16 * (t * t)) (hm : 2 * Em = U - s)
    (hp : 2 * Ep = U + s) : Em * Ep = -4 * (t * t) ∧ Em * Em - U * Em - 4 * (t * t) = 0 := by
  constructor <;> grind

/-- A2: E_- is the lowest of the four eigenvalues E_-, 0, U, E_+ for s >= 0, whatever the sign of U. -/
theorem dimer_lowest (t U s E : K) (hs : s * s = U * U + 16 * (t * t)) (hs0 : 0 ≤ s)
    (hE : 2 * E = U - s) : E ≤ 0 ∧ E ≤ U ∧ 2 * E ≤ U + s := by
  have hsU : U ≤ s := by
    apply Classical.byContradiction
    intro hn
    have h1 : 0 < U - s := by grind
    have h2 : 0 < U + s := by grind
    have h3 := OrderedRing.mul_pos h1 h2
    have h4 : (0 : K) ≤ t ^ 2 := OrderedRing.sq_nonneg
    have h5 : t ^ 2 = t * t := by grind
    grind
  have hsU2 : -s ≤ U := by
    apply Classical.byContradiction
    intro hn
    have h1 : 0 < -U - s := by grind
    have h2 : 0 < s - U := by grind
    have h3 := OrderedRing.mul_pos h1 h2
    have h4 : (0 : K) ≤ t ^ 2 := OrderedRing.sq_nonneg
    have h5 : t ^ 2 = t * t := by grind
    grind
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- A3: the ionic weight of the ground vector, 2E^2/(2E^2 + 8t^2), equals (1 - U/s)/2: stated as
2 s E^2 = (s - U)(E^2 + 4 t^2). -/
theorem dimer_docc (t U s E : K) (hs : s * s = U * U + 16 * (t * t)) (hE : 2 * E = U - s) :
    2 * s * (E * E) = (s - U) * (E * E + 4 * (t * t)) := by
  grind

/-! ### A4-A5: the symmetric two-site Anderson model -/

/-- A4: the ground vector (-2V, E, -E, -2V) with E = -U/4 - r, r^2 = U^2/16 + 4V^2. -/
theorem and_ground (V U r E : K) (hr : 16 * (r * r) = U * U + 64 * (V * V)) (hE : 4 * E = -U - 4 * r) :
    IsEigen V (-U / 2) 0 U 0 E (-2 * V) E (-E) (-2 * V) := by
  simp only [IsEigen, hm0, hm1, hm2, hm3]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- A4: the triplet: its Sz = 0 member (0, 1, 1, 0) at e_d + e_c = -U/2. -/
theorem and_triplet (V U : K) : IsEigen V (-U / 2) 0 U 0 (-U / 2) 0 1 1 0 := by
  simp only [IsEigen, hm0, hm1, hm2, hm3]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

/-- A5: the splitting D = E_T - E_0 = r - U/4 satisfies 8 V^2 - U D = 2 D^2 and D >= 0. -/
theorem and_exchange_identity (V U r : K) (hr : 16 * (r * r) = U * U + 64 * (V * V)) :
    8 * (V * V) - U * (r - U / 4) = 2 * ((r - U / 4) * (r - U / 4)) := by
  grind

theorem and_exchange_nonneg (V U r : K) (hr : 16 * (r * r) = U * U + 64 * (V * V)) (hr0 : 0 ≤ r) :
    0 ≤ r - U / 4 := by
  apply Classical.byContradiction
  intro hn
  have h1 : 0 < U / 4 - r := by grind
  have h2 : 0 < U / 4 + r := by grind
  have h3 := OrderedRing.mul_pos h1 h2
  have h4 : (0 : K) ≤ V ^ 2 := OrderedRing.sq_nonneg
  have h5 : V ^ 2 = V * V := by grind
  grind

/-- A5: 8 V^2 U / (U^2 + 16 V^2) <= D <= 8 V^2 / U, stated without division:
U D <= 8 V^2 and 8 V^2 U <= D (U^2 + 16 V^2). -/
theorem and_exchange_bounds (V U r : K) (hr : 16 * (r * r) = U * U + 64 * (V * V)) (hr0 : 0 ≤ r) :
    U * (r - U / 4) ≤ 8 * (V * V) ∧ 8 * (V * V) * U ≤ (r - U / 4) * (U * U + 16 * (V * V)) := by
  have hD := and_exchange_nonneg V U r hr hr0
  have hid := and_exchange_identity V U r hr
  have hsq : 0 ≤ (r - U / 4) * (r - U / 4) := OrderedRing.mul_nonneg hD hD
  have hcube : 0 ≤ (r - U / 4) * ((r - U / 4) * (r - U / 4)) := OrderedRing.mul_nonneg hD hsq
  constructor
  · grind
  · -- D (U^2 + 16 V^2) - 8 V^2 U = 4 D^3, using 8 V^2 = U D + 2 D^2
    have e : (r - U / 4) * (U * U + 16 * (V * V)) - 8 * (V * V) * U
        = 4 * ((r - U / 4) * ((r - U / 4) * (r - U / 4))) := by grind
    grind

/-! ### B1-B3: two-site unrestricted Hartree-Fock (HF-L1-9) -/

/-- B1: with U^2 (1 - m^2) = 16 V^2 the one-body matrix [[a, V], [V, 0]] of the up spin, a = -U m/2,
has the eigenvector (lam, V) at lam = -U (1 + m)/4. -/
theorem uhf_level (V U m lam : K) (hm : U * U * (1 - m * m) = 16 * (V * V)) (hl : 4 * lam = -U * (1 + m)) :
    (-U * m / 2) * lam + V * V = lam * lam ∧ V * lam = lam * V := by
  constructor <;> grind

/-- B1: the impurity weight of that vector is (1 + m)/2: 2 lam^2 = (1 + m)(lam^2 + V^2). The down spin is the
same with m -> -m, so n_up - n_dn = m: the self-consistency closes. -/
theorem uhf_selfconsistent (V U m lam : K) (hm : U * U * (1 - m * m) = 16 * (V * V))
    (hl : 4 * lam = -U * (1 + m)) : 2 * (lam * lam) = (1 + m) * (lam * lam + V * V) := by
  grind

/-- B2: E_UHF = lam_up + lam_dn - U n_up n_dn = -U/2 - 4V^2/U, stated as U E = -U^2/2 - 4 V^2. -/
theorem uhf_energy (V U m lu ld E : K) (hm : U * U * (1 - m * m) = 16 * (V * V))
    (hu : 4 * lu = -U * (1 + m)) (hd : 4 * ld = -U * (1 - m))
    (hE : E = lu + ld - U * ((1 + m) / 2) * ((1 - m) / 2)) :
    U * E = -(U * U) / 2 - 4 * (V * V) := by
  grind

/-- B3: E_T - E_UHF = 4 V^2/U against the exact splitting D: D <= 2 (4V^2/U) and
2 U^2 (4 V^2/U) <= (U^2 + 16 V^2) D, stated without division (times U). -/
theorem half_exchange (V U r : K) (hr : 16 * (r * r) = U * U + 64 * (V * V)) (hr0 : 0 ≤ r) :
    U * (r - U / 4) ≤ 2 * (4 * (V * V))
    ∧ 2 * U * (4 * (V * V)) ≤ (U * U + 16 * (V * V)) * (r - U / 4) := by
  have h := and_exchange_bounds V U r hr hr0
  constructor <;> grind

end HF.TwoSite

#print axioms HF.TwoSite.dimer_ground
#print axioms HF.TwoSite.dimer_upper
#print axioms HF.TwoSite.dimer_triplet
#print axioms HF.TwoSite.dimer_ionic
#print axioms HF.TwoSite.dimer_orthogonal
#print axioms HF.TwoSite.dimer_roots
#print axioms HF.TwoSite.dimer_lowest
#print axioms HF.TwoSite.dimer_docc
#print axioms HF.TwoSite.and_ground
#print axioms HF.TwoSite.and_triplet
#print axioms HF.TwoSite.and_exchange_identity
#print axioms HF.TwoSite.and_exchange_nonneg
#print axioms HF.TwoSite.and_exchange_bounds
#print axioms HF.TwoSite.uhf_level
#print axioms HF.TwoSite.uhf_selfconsistent
#print axioms HF.TwoSite.uhf_energy
#print axioms HF.TwoSite.half_exchange
