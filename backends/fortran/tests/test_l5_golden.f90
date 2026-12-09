! test_l5_golden.f90 -- the Fortran backend against the L5 golden vectors.
!
! Reads shared/golden-vectors/l5-two-impurities.dat (written by tools/make_golden.py from the Python oracle
! hf_two_imp.py), solves every case with hf_two_imp and compares six numbers per case: the ground-state energy,
! its spin (exactly), <S_1 . S_2>, the lowest singlet and triplet levels and J_RKKY; then the Doniach crossings on
! both real branches of Lambert's W.
!
! Tolerance (doctrine C2): the relative tolerance stored with each number in the golden file (see write_l5 in
! tools/make_golden.py: 64 times the change under inputs perturbed by a few eps, floored by the rounding scale of
! each quantity).
!
!   test_l5_golden <path to l5-two-impurities.dat>
! Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or
! "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l5_golden
  use hf_ed, only: dp
  use hf_two_imp
  implicit none

  integer, parameter :: NQUANT = 6
  character(len=16), parameter :: QNAME(NQUANT) = [character(len=16) :: 'e0', 'spin', 's1s2', &
       'e_singlet', 'e_triplet', 'j_rkky']
  character(len=512) :: path, name, magic
  integer :: un, ios, version, ncase, nq, ic, i, nfail, nchain, r1, r2, spin, ndon, ntot
  real(dp) :: worst, ratio, t, jk, e0, s1s2, es, et, c, gref(2), gtol(2), g
  real(dp) :: ref(NQUANT), tol(NQUANT), got(NQUANT)
  logical :: case_ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l5-two-impurities.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=un, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(un, *) magic, version
  if (trim(magic) /= 'HF-L5-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L5-GOLDEN 1 file'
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
    read(un, *) nchain, r1, r2, t, jk
    read(un, *) ref
    read(un, *) tol
    call ti_two_impurity(nchain, t, jk, r1, r2, e0, spin, s1s2, es, et)
    got = [e0, real(spin, dp), s1s2, es, et, ti_rkky_chain(nchain, t, jk, r1, r2)]
    case_ok = .true.
    do i = 1, NQUANT
      if (i == 2) then
        ratio = merge(0.0_dp, 2.0_dp, nint(ref(2)) == spin)
      else
        ratio = abs(got(i) - ref(i)) / (tol(i) * abs(ref(i)))
        worst = max(worst, ratio)
      end if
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
  read(un, *) ndon
  do ic = 1, ndon
    read(un, *) c, gref, gtol
    case_ok = .true.
    do i = 1, 2
      g = ti_doniach_crossing(c, i - 2)
      ratio = abs(g - gref(i)) / (gtol(i) * abs(gref(i)))
      worst = max(worst, ratio)
      if (.not. (ratio <= 1.0_dp)) then
        case_ok = .false.
        print '(a,i0,a,es24.16,a,es24.16)', '  differs  g_c branch ', i - 2, ' got ', g, ' ref ', gref(i)
      end if
    end do
    if (case_ok) then
      print '(a,es10.3)', 'PASS  doniach c = ', c
    else
      nfail = nfail + 1
      print '(a,es10.3)', 'FAIL  doniach c = ', c
    end if
  end do
  close(un)
  ntot = ncase + ndon
  if (nfail == 0) then
    print '(a,i0,a,i0,a,es10.3,a)', 'RESULT: PASS ', ntot, '/', ntot, ' worst ', worst, ' of the tolerance'
  else
    print '(a,i0,a,i0)', 'RESULT: FAIL ', ntot - nfail, '/', ntot
    error stop 1
  end if
end program test_l5_golden
