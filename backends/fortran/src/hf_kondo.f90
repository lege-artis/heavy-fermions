! hf_kondo.f90 -- heavy-fermions reference, level L2: the Schrieffer-Wolff exchange, poor man's
! scaling of the Kondo coupling and the Kondo temperature, Fortran.
!
! The canonical numbers are those of the Python oracle shared/physics/hf_kondo.py; this module
! reproduces them with its own arithmetic: the closed forms, classical RK4 for the flow, the
! scaling length by Gauss-Legendre (nodes of module hf_mf), and the two-site splitting by the
! Jacobi solver of level L0 (module hf_ed).
!
! Conventions (shared/canonical-equations/hf-l2-kondo-scaling.md, HF-L2-1 .. 7):
!   * H_K = J S . s_0, s_0 = (1/2) c+ sigma c; two spins coupled by J split by exactly J;
!   * Schrieffer-Wolff:  J = 2 V^2 (1/(-eps_d) + 1/(eps_d + U)),  -U < eps_d < 0   (HF-L2-1)
!   * g = rho0 J, l = ln(D0/D);  dg/dl = g^2 (one loop),  g^2 - g^3/2 (two loops)  (HF-L2-3, 5)
!   * T_K = D exp(-1/g) (one loop),  D exp(-1/g) sqrt(g/(2 - g)) (two loops)      (HF-L2-4, 6)
!   * symmetric Anderson point, flat band of half-width D: g = 8 Delta/(pi U)        (HF-L2-7)
!
! Routines implementing a textbook method (doctrine C3):
!   flow_rk4        classical fourth-order Runge-Kutta, NRK equal steps from l = 0.
!                   Press, Flannery, Teukolsky, Vetterling, Numerical Recipes (1986), s. 15.1,
!                   eq. 15.1.3 (RK4); O(NRK).
!   scaling_length  Gauss-Legendre quadrature in s = ln g of l = int g/beta(g) ds,
!                   nodes from gauss_legendre (Numerical Recipes 1986, s. 4.5); O(NQ).
!
! License: Apache-2.0. ASCII-only source.

module hf_kondo
  use hf_ed, only: dp, hf_model, hf_sector, diagonalise
  use hf_mf, only: gauss_legendre, NQ
  implicit none
  private

  integer,  parameter, public :: NRK = 2000
  real(dp), parameter :: PI = 3.141592653589793238462643383279502884_dp
  real(dp), save :: qt(NQ), qw(NQ)
  logical,  save :: have_nodes = .false.

  public :: sw_exchange, two_site_splitting, beta, flow_rk4, scaling_length
  public :: kondo_temperature, anderson_coupling

contains

  ! HF-L2-1. The caller keeps -U < eps_d < 0.
  pure function sw_exchange(eps_d, u, v) result(j)
    real(dp), intent(in) :: eps_d, u, v
    real(dp) :: j
    j = 2.0_dp * v * v * (1.0_dp / (-eps_d) + 1.0_dp / (eps_d + u))
  end function sw_exchange

  ! HF-L2-2. E_triplet - E_singlet of the two-site Anderson model with two electrons (L0).
  function two_site_splitting(eps_d, u, v, ndim) result(split)
    real(dp), intent(in) :: eps_d, u, v
    integer, intent(out) :: ndim
    real(dp) :: split
    type(hf_model) :: m
    type(hf_sector) :: st, ss
    m = hf_model()
    m%nsite = 2
    m%h(1, 2) = v
    m%h(2, 1) = v
    m%eps(1) = eps_d
    m%u(1) = u
    call diagonalise(m, 2, 2, st)
    call diagonalise(m, 2, 0, ss)
    ndim = ss%ndim
    split = st%energies(1) - ss%energies(1)
  end function two_site_splitting

  pure function beta(g, loops) result(b)
    real(dp), intent(in) :: g
    integer, intent(in) :: loops
    real(dp) :: b
    if (loops == 1) then
      b = g * g
    else
      b = g * g - 0.5_dp * g * g * g
    end if
  end function beta

  pure function flow_rk4(g0, l, loops) result(g)
    real(dp), intent(in) :: g0, l
    integer, intent(in) :: loops
    real(dp) :: g, h, k1, k2, k3, k4
    integer :: i
    h = l / real(NRK, dp)
    g = g0
    do i = 1, NRK
      k1 = beta(g, loops)
      k2 = beta(g + 0.5_dp * h * k1, loops)
      k3 = beta(g + 0.5_dp * h * k2, loops)
      k4 = beta(g + h * k3, loops)
      g = g + h * (k1 + 2.0_dp * k2 + 2.0_dp * k3 + k4) / 6.0_dp
    end do
  end function flow_rk4

  function scaling_length(g0, g1, loops) result(l)
    real(dp), intent(in) :: g0, g1
    integer, intent(in) :: loops
    real(dp) :: l, s0, s1, g
    integer :: k
    if (.not. have_nodes) then
      call gauss_legendre(NQ, qt, qw)
      have_nodes = .true.
    end if
    s0 = log(g0)
    s1 = log(g1)
    l = 0.0_dp
    do k = 1, NQ
      g = exp(s0 + (s1 - s0) * qt(k))
      l = l + qw(k) * g / beta(g, loops)
    end do
    l = (s1 - s0) * l
  end function scaling_length

  pure function kondo_temperature(d, g, loops) result(t)
    real(dp), intent(in) :: d, g
    integer, intent(in) :: loops
    real(dp) :: t
    t = d * exp(-1.0_dp / g)
    if (loops == 2) t = t * sqrt(g / (2.0_dp - g))
  end function kondo_temperature

  ! HF-L2-7: rho0 = 1/(2D), V^2 = Delta/(pi rho0), g = rho0 8 V^2/U.
  pure function anderson_coupling(u, delta, d) result(g)
    real(dp), intent(in) :: u, delta, d
    real(dp) :: g, rho0, v2
    rho0 = 1.0_dp / (2.0_dp * d)
    v2 = delta / (PI * rho0)
    g = rho0 * 8.0_dp * v2 / u
  end function anderson_coupling

end module hf_kondo
