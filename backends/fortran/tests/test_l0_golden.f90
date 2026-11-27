! test_l0_golden.f90 -- the Fortran backend against the L0 golden vectors.
!
! Reads shared/golden-vectors/l0-clusters.dat (written by tools/make_golden.py from the
! Python oracle), recomputes every case with hf_ed, and compares, number by number:
! ground-state energy and gap, the whole sector spectrum, <n_iu n_id>, <Sz_i Sz_j>, and
! the Green's function poles (count, positions, weights).
!
! Tolerance (doctrine C2), from the reference numbers alone, with the factor TOL_ULP
! stated here once (Higham 2002: rounding of an accumulation of ndim terms; Parlett
! 1998: eigenvector perturbation ~ ||H|| / gap):
!   energies, gap, spectrum, pole positions:
!       tol_e = TOL_ULP * eps * sqrt(ndim) * hnorm,         hnorm = max(1, max |E|)
!   ground-state observables and pole weights (eigenvector quantities, of size <= 1):
!       tol_v = TOL_ULP * eps * sqrt(ndim) * max(1, hnorm / gap)
!
!   test_l0_golden <path to l0-clusters.dat>
! Prints one line per case and a last line "RESULT: PASS n/n worst <x> ulp-units" or
! "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l0_golden
  use hf_ed
  implicit none

  real(dp), parameter :: TOL_ULP = 64.0_dp
  character(len=512) :: path, name, magic
  type(hf_model) :: m
  integer :: u, ncase, ic, nel, twosz, i, j, ndim_ref, npole_ref, npole, version, nfail, ios
  real(dp) :: e0_ref, gap_ref, e0, gap, worst, scale, tol_e, tol_v
  real(dp), allocatable :: spec_ref(:), poles_ref(:, :), spectrum(:), poles(:, :)
  real(dp) :: docc_ref(MAX_SITE), szsz_ref(MAX_SITE, MAX_SITE), docc(MAX_SITE), szsz(MAX_SITE, MAX_SITE)
  logical :: ok, case_ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l0-clusters.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(u, *) magic, version
  if (trim(magic) /= 'HF-L0-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L0-GOLDEN 1 file'
    error stop 1
  end if
  read(u, *) ncase
  nfail = 0
  worst = 0.0_dp
  do ic = 1, ncase
    read(u, '(a)') name
    m = hf_model()
    read(u, *) m%nsite, nel, twosz
    do i = 1, m%nsite
      read(u, *) (m%h(i, j), j = 1, m%nsite)
    end do
    read(u, *) (m%eps(i), i = 1, m%nsite)
    read(u, *) (m%u(i), i = 1, m%nsite)
    read(u, *) e0_ref, gap_ref
    read(u, *) ndim_ref
    backspace(u)
    if (allocated(spec_ref)) deallocate(spec_ref)
    allocate(spec_ref(ndim_ref))
    read(u, *) ndim_ref, (spec_ref(i), i = 1, ndim_ref)
    docc_ref = 0.0_dp
    szsz_ref = 0.0_dp
    read(u, *) (docc_ref(i), i = 1, m%nsite)
    do i = 1, m%nsite
      read(u, *) (szsz_ref(i, j), j = 1, m%nsite)
    end do
    read(u, *) npole_ref
    if (allocated(poles_ref)) deallocate(poles_ref)
    allocate(poles_ref(npole_ref, 2))
    do i = 1, npole_ref
      read(u, *) poles_ref(i, 1), poles_ref(i, 2)
    end do

    call ground_state(m, nel, twosz, e0, gap, spectrum, docc, szsz, poles, npole, ok)
    case_ok = ok .and. size(spectrum) == ndim_ref .and. npole == npole_ref
    scale = max(1.0_dp, maxval(abs(spec_ref)))
    tol_e = TOL_ULP * epsilon(1.0_dp) * sqrt(real(max(ndim_ref, 1), dp)) * scale
    tol_v = TOL_ULP * epsilon(1.0_dp) * sqrt(real(max(ndim_ref, 1), dp)) * max(1.0_dp, scale / gap_ref)
    if (case_ok) then
      call cmp(e0, e0_ref, tol_e)
      call cmp(gap, gap_ref, tol_e)
      do i = 1, ndim_ref
        call cmp(spectrum(i), spec_ref(i), tol_e)
      end do
      do i = 1, m%nsite
        call cmp(docc(i), docc_ref(i), tol_v)
        do j = 1, m%nsite
          call cmp(szsz(i, j), szsz_ref(i, j), tol_v)
        end do
      end do
      do i = 1, npole_ref
        call cmp(poles(i, 1), poles_ref(i, 1), tol_e)
        call cmp(poles(i, 2), poles_ref(i, 2), tol_v)
      end do
    end if
    if (case_ok) then
      print '(a, a, i4, a, i3, a)', 'PASS  ', name(1:30), ndim_ref, ' states', npole, ' poles'
    else
      nfail = nfail + 1
      print '(a, a, a, l1, 2(a, i4))', 'FAIL  ', name(1:30), ' ok=', ok, ' ndim=', size(spectrum), ' npole=', npole
    end if
  end do
  close(u)
  if (nfail == 0) then
    print '(a, i0, a, i0, a, f6.2, a)', 'RESULT: PASS ', ncase, '/', ncase, ' worst ', worst, ' of the tolerance'
  else
    print '(a, i0, a, i0)', 'RESULT: FAIL ', ncase - nfail, '/', ncase
    error stop 1
  end if

contains

  subroutine cmp(got, ref, tol)
    real(dp), intent(in) :: got, ref, tol
    real(dp) :: r
    r = abs(got - ref) / tol
    worst = max(worst, r)
    if (r > 1.0_dp) then
      case_ok = .false.
      print '(a, a, 2(a, es24.16))', '  differs  ', name(1:30), ' got ', got, ' ref ', ref
    end if
  end subroutine cmp

end program test_l0_golden
