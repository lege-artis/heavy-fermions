! hf_mf.f90 -- heavy-fermions reference, level L1: the Anderson impurity in unrestricted
! Hartree-Fock (Anderson 1961), Fortran.
!
! The canonical numbers are those of the Python oracle shared/physics/hf_mf.py; this
! module reproduces them with its own arithmetic: Gauss-Legendre nodes by Newton's
! method, the imaginary-axis occupation as a written-out sum, the self-consistency by a
! scan and bisection, the split-off states by bisection, and the discrete bath with the
! Jacobi solver of level L0 (module hf_ed).
!
! Model (shared/canonical-equations/hf-l1-anderson-hartree-fock.md, HF-L1-1, HF-L1-2):
!   each spin s sees the level E_s = eps_d + U n_(-s); its occupation n_s = F(E_s).
!   Continuum bath, hybridisation width Delta = pi rho0 V^2, band half-width D
!   (D = 0: infinitely wide band). Discrete bath: site 1 = impurity, sites 2..L bath.
!
! Conventions (shared with the oracle and the Pascal backend):
!   * F(E) = 1/2 - (E/pi) int_0^inf dnu / ((nu + g(nu))^2 + E^2),        (HF-L1-4)
!     g = Delta (wide), (2 Delta/pi) atan(D/nu) (flat); nu = c t/(1-t), c = sqrt(Delta^2+E^2),
!     NQ-point Gauss-Legendre rule on (0, 1);
!   * roots of g(x) = n_d(eps_d + U n_u(eps_d + U x)) - x, x = n_down, scanned at
!     x_j = j/NSCAN and bisected to adjacent doubles (at most NBISECT halvings);
!     ascending in x, so that the up-polarised solution comes first;
!   * split-off state above the band at omega = D + s, bisection in y = ln s between
!     s = S_MIN*D and D + |E| + 2 Delta; the state below the band is the mirror image of
!     the upper state of the level -E. Reported: s and the weight Z.
!
! License: Apache-2.0. ASCII-only source (KB-039).

module hf_mf
  use hf_ed, only: dp, jacobi_eigen
  implicit none
  private

  integer,  parameter, public :: NQ = 160
  integer,  parameter, public :: NSCAN = 1001
  integer,  parameter, public :: NBISECT = 200
  integer,  parameter, public :: MAX_BATH = 8
  integer,  parameter, public :: MAX_ROOT = 8
  real(dp), parameter, public :: S_MIN = 1.0e-300_dp
  ! An end of [0, 1] is a root when |g| <= END_TOL there: the occupation of an empty or full spin
  ! species is 0 or 1 only to a few ulp, and the side of zero differs between LAPACK builds.
  real(dp), parameter, public :: END_TOL = 64.0_dp * epsilon(1.0_dp)
  real(dp), parameter :: PI = 3.141592653589793238462643383279502884_dp

  ! A Hartree-Fock problem: continuum bath (discrete = .false.: delta, d) or discrete bath
  ! (h, eps on nsite sites, site 1 the impurity), interaction u, impurity level eps_d,
  ! and for the discrete bath the electron numbers of each spin.
  type, public :: hf_problem
    logical  :: discrete = .false.
    real(dp) :: eps_d = 0.0_dp, u = 0.0_dp
    real(dp) :: delta = 0.0_dp, d = 0.0_dp
    integer  :: nsite = 0, n_up = 0, n_dn = 0
    real(dp) :: h(MAX_BATH, MAX_BATH) = 0.0_dp
    real(dp) :: eps(MAX_BATH) = 0.0_dp
  end type hf_problem

  real(dp), save :: qt(NQ), qw(NQ)
  logical,  save :: have_nodes = .false.

  public :: gauss_legendre, occupation, occupation_slope, critical_u
  public :: discrete_levels, occ, scf_roots, bound_state_upper, bound_states, spectral_density
  public :: hf_energy

contains

  ! -- quadrature ----------------------------------------------------------------------

  ! Gauss-Legendre nodes t and weights w of the n-point rule on (0, 1).
  !
  ! Reference: Press, Flannery, Teukolsky & Vetterling (1986), Numerical Recipes, S4.5,
  !            routine GAULEG: Newton's method on P_n from the starting value
  !            cos(pi (i - 1/4)/(n + 1/2)), P_n and P_n' by the three-term recurrence,
  !            weight 2/((1 - z^2) P_n'(z)^2) on (-1, 1).
  ! Convention: nodes ascending; the Newton loop stops when the step is below 1e-15 or
  !            after 100 steps; the rule is mapped from (-1, 1) to (0, 1).
  ! Complexity: O(n^2).
  subroutine gauss_legendre(n, t, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: t(n), w(n)
    integer :: i, j, it, m
    real(dp) :: z, z1, p1, p2, p3, pp
    m = (n + 1) / 2
    do i = 1, m
      z = cos(PI * (real(i, dp) - 0.25_dp) / (real(n, dp) + 0.5_dp))
      do it = 1, 100
        p1 = 1.0_dp
        p2 = 0.0_dp
        do j = 1, n
          p3 = p2
          p2 = p1
          p1 = (real(2 * j - 1, dp) * z * p2 - real(j - 1, dp) * p3) / real(j, dp)
        end do
        pp = real(n, dp) * (z * p1 - p2) / (z * z - 1.0_dp)
        z1 = z
        z = z1 - p1 / pp
        if (abs(z - z1) <= 1.0e-15_dp) exit
      end do
      ! recompute P_n' at the converged node
      p1 = 1.0_dp
      p2 = 0.0_dp
      do j = 1, n
        p3 = p2
        p2 = p1
        p1 = (real(2 * j - 1, dp) * z * p2 - real(j - 1, dp) * p3) / real(j, dp)
      end do
      pp = real(n, dp) * (z * p1 - p2) / (z * z - 1.0_dp)
      t(i) = 0.5_dp - 0.5_dp * z
      t(n + 1 - i) = 0.5_dp + 0.5_dp * z
      w(i) = 1.0_dp / ((1.0_dp - z * z) * pp * pp)
      w(n + 1 - i) = w(i)
    end do
  end subroutine gauss_legendre

  subroutine ensure_nodes()
    if (.not. have_nodes) then
      call gauss_legendre(NQ, qt, qw)
      have_nodes = .true.
    end if
  end subroutine ensure_nodes

  ! |Im Gamma(i nu)|: Delta (wide band), (2 Delta/pi) atan(D/nu) (flat band)
  pure real(dp) function gnu(nu, delta, d)
    real(dp), intent(in) :: nu, delta, d
    if (d == 0.0_dp) then
      gnu = delta
    else
      gnu = (2.0_dp * delta / PI) * atan(d / nu)
    end if
  end function gnu

  ! F(E): occupation of one spin of a level at E, continuum bath (HF-L1-4)
  real(dp) function occupation(e, delta, d)
    real(dp), intent(in) :: e, delta, d
    real(dp) :: c, nu, a, s
    integer :: k
    if (e == 0.0_dp) then
      occupation = 0.5_dp
      return
    end if
    call ensure_nodes()
    c = sqrt(delta * delta + e * e)
    s = 0.0_dp
    do k = 1, NQ
      nu = c * qt(k) / (1.0_dp - qt(k))
      a = nu + gnu(nu, delta, d)
      s = s + qw(k) * c / (1.0_dp - qt(k))**2 / (a * a + e * e)
    end do
    occupation = 0.5_dp - (e / PI) * s
  end function occupation

  ! F'(E) = -(1/pi) int dnu (a^2 - E^2)/(a^2 + E^2)^2, a = nu + g(nu)
  real(dp) function occupation_slope(e, delta, d)
    real(dp), intent(in) :: e, delta, d
    real(dp) :: c, nu, a2, s
    integer :: k
    call ensure_nodes()
    c = sqrt(delta * delta + e * e)
    s = 0.0_dp
    do k = 1, NQ
      nu = c * qt(k) / (1.0_dp - qt(k))
      a2 = (nu + gnu(nu, delta, d))**2
      s = s + qw(k) * c / (1.0_dp - qt(k))**2 * (a2 - e * e) / (a2 + e * e)**2
    end do
    occupation_slope = -s / PI
  end function occupation_slope

  ! U_c = 1/|F'(0)|: the symmetric-point instability of the non-magnetic solution (HF-L1-7)
  real(dp) function critical_u(delta, d)
    real(dp), intent(in) :: delta, d
    critical_u = -1.0_dp / occupation_slope(0.0_dp, delta, d)
  end function critical_u

  ! -- discrete bath -------------------------------------------------------------------

  ! Occupation of the impurity and the sum of the nel lowest levels of the single-particle
  ! matrix of the discrete bath with the impurity level at e_d (HF-L1-8).
  subroutine discrete_levels(p, e_d, nel, nd, esum)
    type(hf_problem), intent(in) :: p
    real(dp), intent(in) :: e_d
    integer, intent(in) :: nel
    real(dp), intent(out) :: nd, esum
    real(dp) :: a(p%nsite, p%nsite), lam(p%nsite), v(p%nsite, p%nsite)
    integer :: i, k, nsweep
    a = p%h(1:p%nsite, 1:p%nsite)
    do i = 1, p%nsite
      a(i, i) = p%eps(i)
    end do
    a(1, 1) = e_d
    call jacobi_eigen(a, p%nsite, lam, v, nsweep)
    nd = 0.0_dp
    esum = 0.0_dp
    do k = 1, nel
      nd = nd + v(1, k)**2
      esum = esum + lam(k)
    end do
  end subroutine discrete_levels

  ! Occupation of spin `spin` (0 up, 1 down) for impurity level e
  real(dp) function occ(p, e, spin)
    type(hf_problem), intent(in) :: p
    real(dp), intent(in) :: e
    integer, intent(in) :: spin
    real(dp) :: esum
    if (p%discrete) then
      call discrete_levels(p, e, merge(p%n_up, p%n_dn, spin == 0), occ, esum)
    else
      occ = occupation(e, p%delta, p%d)
    end if
  end function occ

  ! g(x) = n_dn(eps_d + U n_up(eps_d + U x)) - x
  real(dp) function gfun(p, x)
    type(hf_problem), intent(in) :: p
    real(dp), intent(in) :: x
    gfun = occ(p, p%eps_d + p%u * occ(p, p%eps_d + p%u * x, 0), 1) - x
  end function gfun

  ! -- self-consistency ----------------------------------------------------------------

  ! All roots x = n_down of g on [0, 1], ascending: sign changes on the scan grid
  ! x_j = j/NSCAN, each refined by bisection to adjacent doubles; an exact zero at an
  ! end is a root, an exact zero inside sets ok = .false.
  !
  ! Reference: bisection, Press et al. (1986), S9.1 (routine RTBIS), with the stopping
  !            rule "the midpoint equals an end point" instead of an absolute accuracy.
  ! Complexity: NSCAN + NBISECT * nroot evaluations of g.
  subroutine scf_roots(p, x, nroot, ok)
    type(hf_problem), intent(in) :: p
    real(dp), intent(out) :: x(MAX_ROOT)
    integer, intent(out) :: nroot
    logical, intent(out) :: ok
    real(dp) :: xs(0:NSCAN), gs(0:NSCAN)
    integer :: j
    ok = .true.
    nroot = 0
    x = 0.0_dp
    do j = 0, NSCAN
      xs(j) = real(j, dp) / real(NSCAN, dp)
      gs(j) = gfun(p, xs(j))
    end do
    if (abs(gs(0)) <= END_TOL) then
      call push(0.0_dp)
      gs(0) = 1.0_dp
    end if
    do j = 0, NSCAN - 1
      if (j + 1 == NSCAN .and. abs(gs(j + 1)) <= END_TOL) then
        call push(1.0_dp)
        exit
      end if
      if (gs(j + 1) == 0.0_dp) then
        ok = .false.
        return
      end if
      if ((gs(j) < 0.0_dp) .neqv. (gs(j + 1) < 0.0_dp)) call push(bisect_x(xs(j), xs(j + 1), gs(j)))
    end do
  contains
    subroutine push(v)
      real(dp), intent(in) :: v
      if (nroot >= MAX_ROOT) then
        ok = .false.
        return
      end if
      nroot = nroot + 1
      x(nroot) = v
    end subroutine push
    real(dp) function bisect_x(a0, b0, fa0)
      real(dp), intent(in) :: a0, b0, fa0
      real(dp) :: a, b, fa, m, fm
      integer :: it
      a = a0
      b = b0
      fa = fa0
      do it = 1, NBISECT
        m = 0.5_dp * (a + b)
        if (m <= a .or. m >= b) exit
        fm = gfun(p, m)
        if ((fm < 0.0_dp) .eqv. (fa < 0.0_dp)) then
          a = m
          fa = fm
        else
          b = m
        end if
      end do
      bisect_x = 0.5_dp * (a + b)
    end function bisect_x
  end subroutine scf_roots

  ! Hartree-Fock energy of a discrete-bath solution: the occupied levels of both spins
  ! minus the double counting U n_u n_d (HF-L1-8)
  real(dp) function hf_energy(p, n_dn)
    type(hf_problem), intent(in) :: p
    real(dp), intent(in) :: n_dn
    real(dp) :: n_up, eu, nd2, ed
    call discrete_levels(p, p%eps_d + p%u * n_dn, p%n_up, n_up, eu)
    call discrete_levels(p, p%eps_d + p%u * n_up, p%n_dn, nd2, ed)
    hf_energy = eu + ed - p%u * n_up * n_dn
  end function hf_energy

  ! -- flat band: split-off states and spectral density (HF-L1-6) ----------------------

  pure real(dp) function upper_f(s, e, delta, d)
    real(dp), intent(in) :: s, e, delta, d
    upper_f = (d + s) - e - (delta / PI) * log((2.0_dp * d + s) / s)
  end function upper_f

  ! Split-off state above the band at omega = D + s, weight z; ok = .false. if it lies
  ! closer to the edge than the search resolves.
  subroutine bound_state_upper(e, delta, d, s, z, ok)
    real(dp), intent(in) :: e, delta, d
    real(dp), intent(out) :: s, z
    logical, intent(out) :: ok
    real(dp) :: a, b, fa, m, fm
    integer :: it
    a = log(S_MIN * d)
    b = log(d + abs(e) + 2.0_dp * delta)
    fa = upper_f(exp(a), e, delta, d)
    ok = fa < 0.0_dp
    s = 0.0_dp
    z = 0.0_dp
    if (.not. ok) return
    do it = 1, NBISECT
      m = 0.5_dp * (a + b)
      if (m <= a .or. m >= b) exit
      fm = upper_f(exp(m), e, delta, d)
      if ((fm < 0.0_dp) .eqv. (fa < 0.0_dp)) then
        a = m
        fa = fm
      else
        b = m
      end if
    end do
    s = exp(0.5_dp * (a + b))
    z = 1.0_dp / (1.0_dp + (delta / PI) * 2.0_dp * d / (s * (2.0_dp * d + s)))
  end subroutine bound_state_upper

  ! (s_low, Z_low, s_high, Z_high): states at -D - s_low and D + s_high
  subroutine bound_states(e, delta, d, b, ok)
    real(dp), intent(in) :: e, delta, d
    real(dp), intent(out) :: b(4)
    logical, intent(out) :: ok
    logical :: ok1, ok2
    call bound_state_upper(-e, delta, d, b(1), b(2), ok1)
    call bound_state_upper(e, delta, d, b(3), b(4), ok2)
    ok = ok1 .and. ok2
  end subroutine bound_states

  ! rho(omega) = (1/pi) Delta / ((omega - E - Lambda(omega))^2 + Delta^2), |omega| < D;
  ! Lambda = (Delta/pi) ln((D + omega)/(D - omega)), zero for the wide band
  pure real(dp) function spectral_density(w, e, delta, d)
    real(dp), intent(in) :: w, e, delta, d
    real(dp) :: x
    x = w - e
    if (d /= 0.0_dp) x = x - (delta / PI) * log((d + w) / (d - w))
    spectral_density = delta / (PI * (x * x + delta * delta))
  end function spectral_density

end module hf_mf
