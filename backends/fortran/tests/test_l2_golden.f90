! test_l2_golden.f90 -- the Fortran backend against the L2 golden vectors.
!
! Reads shared/golden-vectors/l2-kondo.dat (written by tools/make_golden.py from the Python
! oracle hf_kondo.py), recomputes every case with hf_kondo and compares number by number:
!   Schrieffer-Wolff: J, and the two-site splitting E_T - E_S (Jacobi solver of level L0);
!   flow:             g(l) by RK4 at every l, the scaling length L(g0 -> g1), T_K(1, g0);
!   Anderson:         g = 8 Delta/(pi U), T_K at one and two loops.
!
! Tolerance (doctrine C2), with TOL_ULP stated once and eps = epsilon(1d0):
!   J:                TOL_ULP eps J
!   splitting:        2 TOL_ULP eps sqrt(ndim) max(1, U, |eps_d|)   (two L0 energies)
!   g(l):             TOL_ULP eps sqrt(NRK) max(g, g0) bmax / beta(g0)
!                     (a rounding error made at l' is carried to l by beta(g(l))/beta(g(l'));
!                     bmax = beta(g), or 16/27, the maximum of the two-loop beta, once g > 4/3)
!   L(g0 -> g1):      TOL_ULP eps sqrt(NQ) |L|
!   T_K:              TOL_ULP eps T_K max(1, 1/g)    (the exponent -1/g carries eps/g)
!   g (Anderson):     TOL_ULP eps g
!
!   test_l2_golden <path to l2-kondo.dat>
! Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or
! "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l2_golden
  use hf_ed, only: dp
  use hf_mf, only: NQ
  use hf_kondo
  implicit none

  real(dp), parameter :: TOL_ULP = 64.0_dp
  character(len=512) :: path, name, magic
  integer :: un, ios, version, nrk_ref, nq_ref, nsw, nflow, nand, ic, i, loops, nl, ndim_ref, ndim
  integer :: nfail, ntot
  real(dp) :: eps, worst, eps_d, u, v, j_ref, split_ref, g0, g1, sl_ref, tk_ref, delta, d
  real(dp) :: g_ref, t1_ref, t2_ref, g, bmax
  real(dp) :: ls(16), gs(16)
  logical :: case_ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l2-kondo.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=un, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(un, *) magic, version
  if (trim(magic) /= 'HF-L2-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L2-GOLDEN 1 file'
    error stop 1
  end if
  read(un, *) nrk_ref, nq_ref
  if (nrk_ref /= NRK .or. nq_ref /= NQ) then
    print '(a)', 'RESULT: FAIL step count or quadrature size differs from the golden file'
    error stop 1
  end if
  eps = epsilon(1.0_dp)
  nfail = 0
  ntot = 0
  worst = 0.0_dp

  ! -- Schrieffer-Wolff -----------------------------------------------------------------
  read(un, *) nsw
  do ic = 1, nsw
    read(un, '(a)') name
    read(un, *) eps_d, u, v
    read(un, *) j_ref, split_ref, ndim_ref
    ntot = ntot + 1
    case_ok = .true.
    call cmp(sw_exchange(eps_d, u, v), j_ref, TOL_ULP * eps * j_ref, 'J')
    g = two_site_splitting(eps_d, u, v, ndim)
    if (ndim /= ndim_ref) then
      case_ok = .false.
      print '(a)', '  sector dimension differs'
    end if
    call cmp(g, split_ref, 2.0_dp * TOL_ULP * eps * sqrt(real(ndim_ref, dp)) * max(1.0_dp, u, abs(eps_d)), 'E_T-E_S')
    call report()
  end do

  ! -- flow ---------------------------------------------------------------------------------
  read(un, *) nflow
  do ic = 1, nflow
    read(un, '(a)') name
    read(un, *) g0, loops, nl
    read(un, *) (ls(i), i = 1, nl)
    read(un, *) (gs(i), i = 1, nl)
    read(un, *) g1, sl_ref
    read(un, *) tk_ref
    ntot = ntot + 1
    case_ok = .true.
    do i = 1, nl
      bmax = beta(gs(i), loops)
      if (loops == 2 .and. gs(i) > 4.0_dp / 3.0_dp) bmax = 16.0_dp / 27.0_dp
      call cmp(flow_rk4(g0, ls(i), loops), gs(i), &
               TOL_ULP * eps * sqrt(real(NRK, dp)) * max(gs(i), g0) * bmax / beta(g0, loops), 'g(l)')
    end do
    call cmp(scaling_length(g0, g1, loops), sl_ref, TOL_ULP * eps * sqrt(real(NQ, dp)) * abs(sl_ref), 'L(g0->g1)')
    call cmp(kondo_temperature(1.0_dp, g0, loops), tk_ref, TOL_ULP * eps * tk_ref * max(1.0_dp, 1.0_dp / g0), 'T_K')
    call report()
  end do

  ! -- Anderson parameters -------------------------------------------------------------------
  read(un, *) nand
  do ic = 1, nand
    read(un, '(a)') name
    read(un, *) u, delta, d
    read(un, *) g_ref, t1_ref, t2_ref
    ntot = ntot + 1
    case_ok = .true.
    g = anderson_coupling(u, delta, d)
    call cmp(g, g_ref, TOL_ULP * eps * g_ref, 'g')
    call cmp(kondo_temperature(d, g, 1), t1_ref, TOL_ULP * eps * t1_ref * max(1.0_dp, 1.0_dp / g_ref), 'T_K1')
    call cmp(kondo_temperature(d, g, 2), t2_ref, TOL_ULP * eps * t2_ref * max(1.0_dp, 1.0_dp / g_ref), 'T_K2')
    call report()
  end do
  close(un)

  if (nfail == 0) then
    print '(a,i0,a,i0,a,f6.2,a)', 'RESULT: PASS ', ntot, '/', ntot, ' worst ', worst, ' of the tolerance'
  else
    print '(a,i0,a,i0)', 'RESULT: FAIL ', ntot - nfail, '/', ntot
    error stop 1
  end if

contains

  subroutine cmp(got, ref, tol, what)
    real(dp), intent(in) :: got, ref, tol
    character(len=*), intent(in) :: what
    real(dp) :: r
    r = abs(got - ref) / tol
    worst = max(worst, r)
    if (.not. (r <= 1.0_dp)) then
      case_ok = .false.
      print '(a,a,a,es24.16,a,es24.16,a,es10.2)', '  differs  ', what, ' got ', got, ' ref ', ref, ' tol ', tol
    end if
  end subroutine cmp

  subroutine report()
    if (case_ok) then
      print '(a,a)', 'PASS  ', trim(name)
    else
      nfail = nfail + 1
      print '(a,a)', 'FAIL  ', trim(name)
    end if
  end subroutine report

end program test_l2_golden
