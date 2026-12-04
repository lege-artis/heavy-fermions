! hf_pam.f90 -- heavy-fermions reference, level L4: the periodic Anderson model in the slave-boson
! mean field (U = infinity, spin degeneracy N = 2), Fortran.
!
! The canonical numbers are those of the Python oracle shared/physics/hf_pam.py; this module
! reproduces them with its own arithmetic, step for step: the closed forms in the band energy,
! the cancellation-free distance of the renormalised level above the lower band, and the nested
! bisection of the saddle point (NBIS halvings, stopped when the midpoint is an end point).
!
! Conventions (shared/canonical-equations/hf-l4-pam.md, HF-L4-1 .. 7):
!   * flat conduction band eps in [-D, D], rho = 1/(2D) per spin; local hybridisation V;
!   * per k the 2 x 2 problem [[eps, V~], [V~, eps_f~]], V~ = r V, eps_f~ = eps_f + lambda;
!     E_+-(eps) = ((eps + eps_f~) +- sqrt((eps - eps_f~)^2 + 4 V~^2)) / 2         (HF-L4-2)
!   * Luttinger: mu = E_-(eps*), eps* = D (n - 1); T* = eps_f~ - mu               (HF-L4-3)
!   * n_f = 2 rho V~^2 (1/T* - 1/(eps_f~ - E_lo)), E_lo = E_-(-D);
!     <c+f + f+c> = 4 rho V~ ln(T*/(eps_f~ - E_lo))                               (HF-L4-4)
!   * saddle point at fixed n: n_f + r^2 = 1 and
!     eps_f~ - eps_f = 2 rho V^2 ln((eps_f~ - E_lo)/T*)                            (HF-L4-5)
!   * m*/m = 1 + V~^2/T*^2; gaps 2 V~ (direct) and E_+(-D) - E_-(D) (indirect)    (HF-L4-6)
!
! Routines implementing a textbook method (doctrine C3):
!   pam_solve   bisection (sign test on the left end point), nested: eps_f~ for given r inside,
!               r on [1e-8, 1] outside; Press, Flannery, Teukolsky, Vetterling, Numerical
!               Recipes (1986), s. 9.1. O(NBIS^2) evaluations of closed forms.
!
! License: Apache-2.0. ASCII-only source.

module hf_pam
  use hf_ed, only: dp
  implicit none
  private

  integer, parameter, public :: NBIS = 200

  public :: pam_above, pam_tstar, pam_occupations, pam_solve, pam_mass_ratio, pam_gaps

contains

  ! eps_f~ - E_-(eps) > 0 without cancellation.
  pure function pam_above(ef, vt, eps) result(x)
    real(dp), intent(in) :: ef, vt, eps
    real(dp) :: x, a, root
    a = ef - eps
    root = sqrt(a * a + 4.0_dp * vt * vt)
    if (a >= 0.0_dp) then
      x = 0.5_dp * (a + root)
    else
      x = 2.0_dp * vt * vt / (root - a)
    end if
  end function pam_above

  ! HF-L4-3. T* = eps_f~ - mu for n electrons per site.
  pure function pam_tstar(ef, vt, n, d) result(t)
    real(dp), intent(in) :: ef, vt, n, d
    real(dp) :: t
    t = pam_above(ef, vt, d * (n - 1.0_dp))
  end function pam_tstar

  ! HF-L4-4. n_f and <c+f + f+c> per site from T*.
  pure subroutine pam_occupations(ts, ef, vt, d, nf, cf)
    real(dp), intent(in) :: ts, ef, vt, d
    real(dp), intent(out) :: nf, cf
    real(dp) :: rho, top
    rho = 0.5_dp / d
    top = pam_above(ef, vt, -d)
    nf = 2.0_dp * rho * vt * vt * (1.0_dp / ts - 1.0_dp / top)
    cf = 4.0_dp * rho * vt * log(ts / top)
  end subroutine pam_occupations

  ! The lambda equation as a function of eps_f~ (HF-L4-5).
  pure function g_ef(ef, eps_f, v, vt, n, d) result(g)
    real(dp), intent(in) :: ef, eps_f, v, vt, n, d
    real(dp) :: g, rho
    rho = 0.5_dp / d
    g = ef - eps_f - 2.0_dp * rho * v * v * log(pam_above(ef, vt, -d) / pam_tstar(ef, vt, n, d))
  end function g_ef

  ! The renormalised level for a given r: bracket widened around eps* until it holds, then bisected.
  pure function ef_of_r(r, eps_f, v, n, d) result(ef)
    real(dp), intent(in) :: r, eps_f, v, n, d
    real(dp) :: ef, vt, lo, hi, step, a, b, m, fa, fm
    integer :: it
    vt = r * v
    lo = d * (n - 1.0_dp) - d
    hi = d * (n - 1.0_dp) + d
    step = d
    do while (g_ef(lo, eps_f, v, vt, n, d) > 0.0_dp)
      lo = lo - step
      step = step * 2.0_dp
    end do
    step = d
    do while (g_ef(hi, eps_f, v, vt, n, d) < 0.0_dp)
      hi = hi + step
      step = step * 2.0_dp
    end do
    a = lo
    b = hi
    fa = g_ef(a, eps_f, v, vt, n, d)
    do it = 1, NBIS
      m = 0.5_dp * (a + b)
      if (m == a .or. m == b) exit
      fm = g_ef(m, eps_f, v, vt, n, d)
      if ((fm > 0.0_dp) .eqv. (fa > 0.0_dp)) then
        a = m
        fa = fm
      else
        b = m
      end if
    end do
    ef = 0.5_dp * (a + b)
  end function ef_of_r

  ! The constraint as a function of r: n_f(r) + r^2 - 1.
  pure function h_r(r, eps_f, v, n, d) result(h)
    real(dp), intent(in) :: r, eps_f, v, n, d
    real(dp) :: h, ef, nf, cf
    ef = ef_of_r(r, eps_f, v, n, d)
    call pam_occupations(pam_tstar(ef, r * v, n, d), ef, r * v, d, nf, cf)
    h = nf + r * r - 1.0_dp
  end function h_r

  ! The saddle point at fixed n (HF-L4-5): r, eps_f~, mu, lambda, n_f, n_c, V~, and T* = eps_f~ - mu
  ! computed directly (ef - mu would lose |mu|/T* ulps in the Kondo limit).
  pure subroutine pam_solve(eps_f, v, n, d, r, ef, mu, lam, nf, nc, vt, ts)
    real(dp), intent(in) :: eps_f, v, n, d
    real(dp), intent(out) :: r, ef, mu, lam, nf, nc, vt, ts
    real(dp) :: a, b, m, fa, fm, cf
    integer :: it
    a = 1.0e-8_dp
    b = 1.0_dp
    fa = h_r(a, eps_f, v, n, d)
    do it = 1, NBIS
      m = 0.5_dp * (a + b)
      if (m == a .or. m == b) exit
      fm = h_r(m, eps_f, v, n, d)
      if ((fm > 0.0_dp) .eqv. (fa > 0.0_dp)) then
        a = m
        fa = fm
      else
        b = m
      end if
    end do
    r = 0.5_dp * (a + b)
    ef = ef_of_r(r, eps_f, v, n, d)
    vt = r * v
    call pam_occupations(pam_tstar(ef, vt, n, d), ef, vt, d, nf, cf)
    ts = pam_tstar(ef, vt, n, d)
    mu = ef - ts
    lam = ef - eps_f
    nc = n - nf
  end subroutine pam_solve

  ! HF-L4-6, from T*.
  pure function pam_mass_ratio(ts, vt) result(m)
    real(dp), intent(in) :: ts, vt
    real(dp) :: m
    m = 1.0_dp + vt * vt / (ts * ts)
  end function pam_mass_ratio

  ! HF-L4-2. Direct gap 2 V~ and indirect gap E_+(-D) - E_-(D), as the sum of two positive distances
  ! (E_+(-D) - eps_f~) + (eps_f~ - E_-(D)); the difference of the band edges would cancel.
  pure subroutine pam_gaps(ef, vt, d, direct, indirect)
    real(dp), intent(in) :: ef, vt, d
    real(dp), intent(out) :: direct, indirect
    direct = 2.0_dp * vt
    indirect = pam_above(-d, vt, ef) + pam_above(ef, vt, d)
  end subroutine pam_gaps

end module hf_pam
