# lege-artis/heavy-fermions — v0.2.0

**Tag:** `v0.2.0`
**Status:** Levels L2 and L3 added to the ladder. The Kondo problem is followed from the exchange that perturbation theory finds to the screened moment and the resonance at the Fermi level that only a non-perturbative calculation shows. Each level is solved by the Python oracle and by hand-rolled Fortran and Pascal, with its derivation laid out in a ledger.

---

## What is new

| Level | Model | Method |
|---|---|---|
| L2 | the Anderson impurity in the local-moment regime, as a Kondo model | the Schrieffer–Wolff exchange J = 2V²(1/(−ε_d) + 1/(ε_d + U)) checked against the exact two-site splitting (L0); poor man's scaling of g = ρ₀J at one and two loops (RK4, closed forms, Gauss–Legendre for the inverse map); Kondo's logarithm as the first correction of the flow; the Kondo temperature, and its exponent πU/(8Δ) from the Anderson parameters |
| L3 | the single-impurity Anderson model below T_K | Wilson's numerical renormalisation group: the logarithmically discretised flat band as a chain, the iteration block by block in charge and spin, truncation by energy; T χ_imp(T) from the free orbital through the moment to the screened singlet, Wilson's T_K; at T = 0 the impurity spectral function, the Kondo resonance and Friedel's sum rule |

## Validation

| Layer | What | Result |
|---|---|---|
| L2 closed forms and routes | Schrieffer–Wolff against L0 (error ∝ V²), RK4 against the closed forms, the scaling length by quadrature, RK4 order | 28 oracle tests; 10⁻¹¹ to 10⁻¹⁵ |
| L2 formal | 9 theorems in core Lean (the Schrieffer–Wolff value, sign and excess; the group property and invariant of the one-loop flow; Kondo's series with its exact remainder; Haldane's exponent) and 9 with **Mathlib** v4.36.0: g₀/(1 − g₀l) is the only positive solution of the one-loop flow, and T_K is the same at every stage of the scaling at one and at two loops | standard axioms only; false variants fail to compile |
| L3 exact limits | U = 0 against one-particle levels; steps 0–2 against exact diagonalisation (L0), spectrum and Lehmann poles; the strong-coupling fixed point | 10⁻¹³, 10⁻¹², 10⁻⁴ |
| L3 physics | free moment 1/4 (to 10⁻⁹), screening; T_K converged in the cutoff (0.1 %) and independent of Λ with the A_Λ correction (0.3 %; 13 % without); T_K / Haldane's √(UΓ/2) exp(−πU/(8Γ) + πΓ/(2U)) constant over a factor 40 in T_K; Friedel's sum rule π Γ A(0) = sin²(π n_d/2) within 0.1 % at Λ = 2, 2.5 and 3; the resonant level at U = 0 within 0.3 % | 42 oracle tests |
| Golden vectors | L2: 15 cases; L3: 4 thermodynamic and 3 spectral cases, every step of the iteration; L3 tolerances measured as 64 times the change under a model of rounding (blocks and eigenvectors) | Fortran and Pascal pass all; Pascal also as an i386 (x87) build |
| Mutation | L2: 7 planted bugs; L3: 14 in the iteration and 8 in the dynamics | all caught, except 4 changes that are equivalent and were checked to be so |
| Documentation | the example scripts of shad chapters 01–04 are run and their printouts compared with the chapters | 10 tests |

Two findings worth knowing. The logarithmic Gaussian that NRG codes use to broaden their poles conserves each pole's weight but returns a constant density multiplied by e^{−b²/4} (8.6 % at b = 0.6); with that factor removed, Friedel's sum rule holds to 0.1 %. And the truncation of the iteration must not depend on rounding: the 32-bit Pascal build, whose x87 unit computes in extended precision, lost a block of states at the second step until the cut carried half of the gap in which it lies as margin.

## What's in this release

- **Code** (Apache-2.0): the oracle (`hf_ed`, `hf_mf`, `hf_kondo`, `hf_nrg`), the Fortran and Pascal backends with Makefiles, `tools/make_golden.py`, `tools/formal_build.py`, `tools/mathlib_names.py`, the Lean sources (core and Mathlib), `examples/shad/`.
- **Tests**: `tests/` (207), and each backend's `make test` (L0 12, L1 15, L2 15, L3 4 + 3 cases).
- **Documentation** (CC-BY-SA-4.0):
  - canonical — `shared/canonical-equations/` (HF-L0-1 … 9, HF-L1-1 … 9, HF-L2-1 … 7, HF-L3-1 … 10), each tier with a **derivation ledger**: every step of the derivation marked as a premise (with its source), a theorem (core Lean or Mathlib) or a numerical test (with its bound);
  - engineer — `docs/engineer/en/` 00 Quick start, 01 Level L0, 02 Level L1, 03 The formal layer, 04 Level L2, 05 Level L3;
  - shad — `docs/shad/` 00 Prologue, 01 Two sites, 02 The mean-field moment, 03 The Kondo logarithm, 04 Below the Kondo temperature;
  - memos — `docs/memos/` HF-MEMO-01, 02, 04 (level L2), 05 (level L3).
- **CI**: Python, Fortran, Pascal, Lean.

## Known limits of v0.2.0

- **L3 at T = 0 for dynamics.** No finite-temperature spectra, hence no resistivity ρ(T). The patching of the NRG steps is the simple scheme (no complete Fock space, no z-averaging); it loses or double-counts up to 6 % of the total spectral weight, far above T_K.
- **Λ = 2 is not claimed** at the cutoffs used: without SU(2) spin symmetry the iteration needs more states than its cap.
- **The symmetric model is the tested case** of L3's physics; asymmetric and mixed-valence cases are in the golden vectors without a physics claim.
- **Anchors**: equation numbers of the NRG literature (Bulla, Costi and Pruschke 2008; Bulla, Costi and Vollhardt 2001) and the published value of Wilson's T_K constant are cited but not yet checked against the printed papers (doctrine C3). The ratio T_K/T_H = 0.394 is this code's measurement.
- **The Mathlib proofs** compile where a Lake project with Mathlib v4.36.0 is built (`HF_MATHLIB_PROJECT`); elsewhere their tests check the recorded result by hash. The record was written on the reference workstation.
- **Development record:** some comments cite design and handoff documents of the development history; those documents are not part of this repository.

## Next (v0.3.0)

Level L4: the periodic Anderson model in the slave-boson mean field — the renormalised f level, the hybridisation gap, the heavy bands and the effective mass.

## Sibling projects

- [lege-artis/kh-sim](https://github.com/lege-artis/kh-sim) — 2D Navier–Stokes and the Kelvin–Helmholtz instability; the same multi-implementation discipline.
- [lege-artis/fourier](https://github.com/lege-artis/fourier) — the DFT/FFT canonical reference.
