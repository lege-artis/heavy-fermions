! test_l3_su2_golden.f90 -- the Fortran backend against the L3 golden vectors of the SU(2) iteration.
! Transformed from test_l3_golden.f90.
!
! Reads shared/golden-vectors/l3-su2.dat (written by tools/make_golden.py from the Python oracle
! hf_nrg_su2.py), reruns every case with hf_nrg_su2 and compares step by step:
!   nmult, nstates, nkept   the multiplets of H_n, its states (sum of 2S + 1) and the multiplets kept: exactly
!                    (the generator checked that the truncation does not depend on rounding);
!   E_1 .. E_nlow    the lowest multiplet energies of H_n:  tol_e   (absolute)
!   T chi_imp(n):                                  tol_c   (absolute)
!   T_K (Wilson):                                  tol_tk  (relative), and whether it exists.
! The tolerances are in the file: measured by the generator as 64 times the largest change of each quantity
! when every block of the oracle is perturbed by its backward rounding error (doctrine C2; make_golden.py,
! write_l3_su2).
!
!   test_l3_su2_golden <path to l3-su2.dat>
! Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or "RESULT: FAIL ...";
! exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l3_su2_golden
  use hf_ed, only: dp
  use hf_nrg_su2
  implicit none

  character(len=512) :: path, name, magic
  integer :: un, ios, version, ncase, nlow, ic, nmax, cap, n, nref, nm_ref, ns_ref, nk_ref, has_tk, i
  integer :: nfail, ntot
  real(dp) :: eps_d, u, gamma, lam, emax, tol_e, tol_c, tol_tk, tc_ref, tk_ref, tk, worst
  real(dp), allocatable :: t(:), tc(:), el(:, :), el_ref(:)
  integer, allocatable :: nm(:), ns(:), nk(:)
  logical :: case_ok, ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l3-su2.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=un, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(un, *) magic, version
  if (trim(magic) /= 'HF-L3SU2-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L3SU2-GOLDEN 1 file'
    error stop 1
  end if
  read(un, *) ncase, nlow, cap
  allocate(el_ref(nlow))
  nfail = 0
  ntot = 0
  worst = 0.0_dp
  do ic = 1, ncase
    read(un, '(a)') name
    read(un, *) eps_d, u, gamma, lam, nmax, emax
    read(un, *) tol_e, tol_c, tol_tk
    allocate(t(0:nmax), tc(0:nmax), el(nlow, 0:nmax), nm(0:nmax), ns(0:nmax), nk(0:nmax))
    call impurity_susceptibility_su2(eps_d, u, gamma, lam, nmax, emax, cap, t, tc, nlow, el, nm, ns, nk, tk, ok)
    ntot = ntot + 1
    case_ok = .true.
    do n = 0, nmax
      read(un, *) nref, nm_ref, ns_ref, nk_ref, tc_ref, (el_ref(i), i = 1, nlow)
      if (nref /= n .or. nm(n) /= nm_ref .or. ns(n) /= ns_ref .or. nk(n) /= nk_ref) then
        case_ok = .false.
        print '(a,i0,a,3i8,a,3i8)', '  step ', n, ': nmult, nstates, nkept ', nm(n), ns(n), nk(n), ' ref ', &
            nm_ref, ns_ref, nk_ref
      end if
      do i = 1, nlow
        call cmp(el(i, n), el_ref(i), tol_e, 'E')
      end do
      call cmp(tc(n), tc_ref, tol_c, 'T chi_imp')
    end do
    read(un, *) has_tk, tk_ref
    if (ok .neqv. (has_tk == 1)) then
      case_ok = .false.
      print '(a)', '  T_K: crossing found differs'
    else if (ok) then
      call cmp(tk, tk_ref, tol_tk * tk_ref, 'T_K')
    end if
    if (case_ok) then
      print '(a,a)', 'PASS  ', trim(name)
    else
      nfail = nfail + 1
      print '(a,a)', 'FAIL  ', trim(name)
    end if
    deallocate(t, tc, el, nm, ns, nk)
  end do
  close(un)

  if (nfail == 0) then
    print '(a,i0,a,i0,a,f6.3,a)', 'RESULT: PASS ', ntot, '/', ntot, ' worst ', worst, ' of the tolerance'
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

end program test_l3_su2_golden
