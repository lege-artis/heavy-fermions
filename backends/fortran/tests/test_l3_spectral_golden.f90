! test_l3_spectral_golden.f90 -- the Fortran backend against the L3 spectral golden vectors.
!
! Reads shared/golden-vectors/l3-spectral.dat (tools/make_golden.py, write_l3_spectral, from the Python oracle
! hf_nrg.py with dynamics), reruns every case with hf_nrg and compares step by step:
!   ground           size of the ground multiplet: exactly;
!   n_d              <n_d> of the ground multiplet:             tol_nd (absolute)
!   W, M             weight and first moment of the particle and hole poles in the step's window: tol_w (absolute)
!   W_total          the weight of all patched poles:          tol_w (absolute)
!   A(omega)         a_smoothed at the case's frequencies:     tol_a (relative)
! The tolerances are in the file, measured by the generator under its rounding model (doctrine C2).
!
!   test_l3_spectral_golden <path to l3-spectral.dat>
! Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or "RESULT: FAIL ...";
! exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l3_spectral_golden
  use hf_ed, only: dp
  use hf_nrg
  implicit none

  character(len=512) :: path, name, magic
  integer :: un, ios, version, ncase, nfreq, ic, nmax, cap, n, nref, gref, i, nfail, ntot, np
  real(dp) :: x0, b, eps_d, u, gamma, lam, emax, tol_w, tol_nd, tol_a, ndref, wref(4), wtot_ref, w0, aref, worst
  real(dp), allocatable :: tc(:), el(:, :), nd(:), wsum(:, :), om(:), wt(:)
  integer, allocatable :: ns(:), nk(:), ground(:)
  logical :: case_ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l3-spectral.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=un, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(un, *) magic, version
  if (trim(magic) /= 'HF-L3S-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L3S-GOLDEN 1 file'
    error stop 1
  end if
  read(un, *) ncase, nfreq, x0, b
  if (x0 /= X_WINDOW .or. b /= B_BROAD) then
    print '(a)', 'RESULT: FAIL window or broadening differs from the golden file'
    error stop 1
  end if
  nfail = 0
  ntot = 0
  worst = 0.0_dp
  do ic = 1, ncase
    read(un, '(a)') name
    read(un, *) eps_d, u, gamma, lam, nmax, emax, cap
    read(un, *) tol_w, tol_nd, tol_a
    allocate(tc(0:nmax), el(1, 0:nmax), ns(0:nmax), nk(0:nmax), ground(0:nmax), nd(0:nmax), wsum(4, 0:nmax))
    call nrg_run(eps_d, u, gamma, lam, nmax, emax, cap, .true., 1, tc, ns, nk, el, ground, nd, wsum, om, wt)
    np = size(om)
    ntot = ntot + 1
    case_ok = .true.
    do n = 0, nmax
      read(un, *) nref, gref, ndref, (wref(i), i = 1, 4)
      if (nref /= n .or. ground(n) /= gref) then
        case_ok = .false.
        print '(a,i0,a,i0,a,i0)', '  step ', n, ': ground multiplet ', ground(n), ' ref ', gref
      end if
      call cmp(nd(n), ndref, tol_nd, 'n_d')
      do i = 1, 4
        call cmp(wsum(i, n), wref(i), tol_w, 'window')
      end do
    end do
    read(un, *) wtot_ref
    call cmp(sum(wt), wtot_ref, tol_w, 'W_total')
    do i = 1, nfreq
      read(un, *) w0, aref
      call cmp(a_smoothed(np, om, wt, w0, lam, B_BROAD), aref, tol_a * abs(aref), 'A')
    end do
    if (case_ok) then
      print '(a,a)', 'PASS  ', trim(name)
    else
      nfail = nfail + 1
      print '(a,a)', 'FAIL  ', trim(name)
    end if
    deallocate(tc, el, ns, nk, ground, nd, wsum)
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

end program test_l3_spectral_golden
