! test_l4_golden.f90 -- the Fortran backend against the L4 golden vectors.
!
! Reads shared/golden-vectors/l4-pam.dat (written by tools/make_golden.py from the Python oracle
! hf_pam.py), solves every case with hf_pam and compares nine numbers per case: r, eps_f~, mu,
! lambda, n_f, T*, m*/m, the direct and the indirect gap.
!
! Tolerance (doctrine C2): the relative tolerance stored with each number in the golden file. The
! generator measured it as 64 times the largest relative change of that number when the inputs
! eps_f, V, n are perturbed by a few eps, floored at 64 eps; it carries the conditioning of the
! saddle point (m*/m and T* in the deep Kondo case most).
!
!   test_l4_golden <path to l4-pam.dat>
! Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or
! "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l4_golden
  use hf_ed, only: dp
  use hf_pam
  implicit none

  integer, parameter :: NQUANT = 9
  character(len=16), parameter :: QNAME(NQUANT) = [character(len=16) :: 'r', 'eps_f~', 'mu', &
       'lambda', 'n_f', 'T*', 'm*/m', 'gap_direct', 'gap_indirect']
  character(len=512) :: path, name, magic
  integer :: un, ios, version, ncase, nq, ic, i, nfail
  real(dp) :: worst, ratio, eps_f, v, n, r, ef, mu, lam, nf, nc, vt, ts, direct, indirect
  real(dp) :: ref(NQUANT), tol(NQUANT), got(NQUANT)
  logical :: case_ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l4-pam.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=un, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(un, *) magic, version
  if (trim(magic) /= 'HF-L4-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L4-GOLDEN 1 file'
    error stop 1
  end if
  read(un, *) ncase, nq
  if (nq /= NQUANT) then
    print '(a)', 'RESULT: FAIL the golden file carries a different set of quantities'
    error stop 1
  end if
  nfail = 0
  worst = 0.0_dp
  do ic = 1, ncase
    read(un, '(a)') name
    read(un, *) eps_f, v, n
    read(un, *) ref
    read(un, *) tol
    call pam_solve(eps_f, v, n, 1.0_dp, r, ef, mu, lam, nf, nc, vt, ts)
    call pam_gaps(ef, vt, 1.0_dp, direct, indirect)
    got = [r, ef, mu, lam, nf, ts, pam_mass_ratio(ts, vt), direct, indirect]
    case_ok = .true.
    do i = 1, NQUANT
      ratio = abs(got(i) - ref(i)) / (tol(i) * abs(ref(i)))
      worst = max(worst, ratio)
      if (.not. (ratio <= 1.0_dp)) then
        case_ok = .false.
        print '(a,a,a,es24.16,a,es24.16,a,es10.2)', '  differs  ', trim(QNAME(i)), ' got ', got(i), &
             ' ref ', ref(i), ' tol_rel ', tol(i)
      end if
    end do
    if (case_ok) then
      print '(a,a)', 'PASS  ', trim(name)
    else
      nfail = nfail + 1
      print '(a,a)', 'FAIL  ', trim(name)
    end if
  end do
  close(un)
  if (nfail == 0) then
    print '(a,i0,a,i0,a,es10.3,a)', 'RESULT: PASS ', ncase, '/', ncase, ' worst ', worst, ' of the tolerance'
  else
    print '(a,i0,a,i0)', 'RESULT: FAIL ', ncase - nfail, '/', ncase
    error stop 1
  end if
end program test_l4_golden
