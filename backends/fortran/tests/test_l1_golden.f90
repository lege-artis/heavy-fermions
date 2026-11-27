! test_l1_golden.f90 -- the Fortran backend against the L1 golden vectors.
!
! Reads shared/golden-vectors/l1-hartree-fock.dat (written by tools/make_golden.py from
! the Python oracle hf_mf.py), recomputes every case with hf_mf (and, for the exact
! energies of the discrete baths, hf_ed of level L0), and compares number by number:
!   continuum: F(E) at fixed levels, U_c, the number of self-consistent solutions, each
!              solution's n_up and n_dn, the split-off states (s, Z) of both spin levels,
!              the spectral density at fixed omega;
!   discrete:  the exact sector energy (L0), the number of solutions, n_up, n_dn, E_HF of
!              each, and the variational bound E_HF >= E_exact.
!
! Tolerance (doctrine C2), with TOL_ULP stated once, eps = epsilon(1d0), sq = sqrt(NQ):
!   F(E):            TOL_ULP eps sq
!   U_c:             TOL_ULP eps sq U_c
!   n_up, n_dn:      tol_n = TOL_ULP eps sq kappa,  kappa = max(1, U/Delta) / min(1, gp)
!                    (gp = |g'| at the root: an error dg in g moves the root by dg/gp)
!   s (relative):    tol_s = TOL_ULP eps max(1, |ln s|) + Z U tol_n / s   (ds/dE = Z)
!   Z (relative):    2 tol_s + TOL_ULP eps
!   rho:             (1/(pi Delta)) (8 TOL_ULP eps + U tol_n / Delta)
!   discrete n:      TOL_ULP eps sqrt(L) hn / min(1, fgap) * max(1, U) / min(1, gp)
!                    (eigenvector accuracy ~ ||H|| / gap at the Fermi level, Parlett 1998)
!   discrete E_HF:   TOL_ULP eps sqrt(L) hn max(1, U)   (E_HF is stationary in n at a root)
!   exact energy:    TOL_ULP eps sqrt(ndim) max(1, |E|, U L)
!   with hn = max(1, U, max_i |eps_i| + sum_j |h_ij|).
!
!   test_l1_golden <path to l1-hartree-fock.dat>
! Prints one line per case and "RESULT: PASS n/n worst <x> of the tolerance" or
! "RESULT: FAIL ..."; exit status 0 on PASS, 1 on FAIL.
!
! License: Apache-2.0. ASCII-only source.

program test_l1_golden
  use hf_ed, only: dp, hf_model, hf_sector, diagonalise
  use hf_mf
  implicit none

  real(dp), parameter :: TOL_ULP = 64.0_dp
  real(dp), parameter :: PI = 3.141592653589793238462643383279502884_dp
  character(len=512) :: path, name, magic
  integer :: un, ios, version, nq_ref, nscan_ref, ne, nw, ncont, ndisc, ic, i, j, k, nroot_ref, nroot
  integer :: nfail, ntot, ndim_ref
  real(dp), allocatable :: elev(:), wfac(:), f_ref(:)
  real(dp) :: eps_d, u, delta, d, uc_ref, eps, sq, worst, kappa, tol_n, tol_s, tol_rho, tol_e, hn, rowsum
  real(dp) :: r_up(MAX_ROOT), r_dn(MAX_ROOT), r_gp(MAX_ROOT), r_b(MAX_ROOT, 8), r_rho(MAX_ROOT, 10)
  real(dp) :: r_e(MAX_ROOT), r_fgap(MAX_ROOT), x(MAX_ROOT), b(4), e_lev(2), n_up, e_ex_ref, e_hf, scale
  type(hf_problem) :: p
  type(hf_model) :: m
  type(hf_sector) :: sec
  logical :: ok, case_ok

  if (command_argument_count() < 1) then
    path = '../../shared/golden-vectors/l1-hartree-fock.dat'
  else
    call get_command_argument(1, path)
  end if
  open(newunit=un, file=trim(path), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print '(a)', 'RESULT: FAIL cannot open '//trim(path)
    error stop 1
  end if
  read(un, *) magic, version
  if (trim(magic) /= 'HF-L1-GOLDEN' .or. version /= 1) then
    print '(a)', 'RESULT: FAIL not an HF-L1-GOLDEN 1 file'
    error stop 1
  end if
  read(un, *) nq_ref, nscan_ref
  if (nq_ref /= NQ .or. nscan_ref /= NSCAN) then
    print '(a)', 'RESULT: FAIL quadrature or scan size differs from the golden file'
    error stop 1
  end if
  read(un, *) ne
  backspace(un)
  allocate(elev(ne), f_ref(ne))
  read(un, *) ne, (elev(i), i = 1, ne)
  read(un, *) nw
  backspace(un)
  allocate(wfac(nw))
  read(un, *) nw, (wfac(i), i = 1, nw)

  eps = epsilon(1.0_dp)
  sq = sqrt(real(NQ, dp))
  nfail = 0
  ntot = 0
  worst = 0.0_dp

  ! -- continuum baths ------------------------------------------------------------------
  read(un, *) ncont
  do ic = 1, ncont
    read(un, '(a)') name
    read(un, *) eps_d, u, delta, d
    read(un, *) (f_ref(i), i = 1, ne)
    read(un, *) uc_ref
    read(un, *) nroot_ref
    do k = 1, nroot_ref
      read(un, *) r_up(k), r_dn(k), r_gp(k)
      read(un, *) (r_b(k, i), i = 1, 8)
      read(un, *) (r_rho(k, i), i = 1, 2 * nw)
    end do
    ntot = ntot + 1
    case_ok = .true.
    do i = 1, ne
      call cmp(occupation(elev(i), delta, d), f_ref(i), TOL_ULP * eps * sq, 'F(E)')
    end do
    call cmp(critical_u(delta, d), uc_ref, TOL_ULP * eps * sq * uc_ref, 'U_c')
    p = hf_problem(discrete=.false., eps_d=eps_d, u=u, delta=delta, d=d)
    call scf_roots(p, x, nroot, ok)
    if (.not. ok .or. nroot /= nroot_ref) then
      case_ok = .false.
      print '(a,i0,a,i0)', '  roots: got ', nroot, ' expected ', nroot_ref
    else
      do k = 1, nroot
        kappa = max(1.0_dp, u / delta) / min(1.0_dp, r_gp(k))
        tol_n = TOL_ULP * eps * sq * kappa
        n_up = occupation(eps_d + u * x(k), delta, d)
        call cmp(x(k), r_dn(k), tol_n, 'n_dn')
        call cmp(n_up, r_up(k), tol_n, 'n_up')
        e_lev(1) = eps_d + u * x(k)
        e_lev(2) = eps_d + u * n_up
        do j = 1, 2
          if (d /= 0.0_dp) then
            call bound_states(e_lev(j), delta, d, b, ok)
            if (.not. ok) then
              case_ok = .false.
              print '(a)', '  split-off state not resolved'
            end if
            do i = 0, 1
              tol_s = TOL_ULP * eps * max(1.0_dp, abs(log(r_b(k, 4 * (j - 1) + 2 * i + 1)))) &
                      + r_b(k, 4 * (j - 1) + 2 * i + 2) * u * tol_n / r_b(k, 4 * (j - 1) + 2 * i + 1)
              call cmp(b(2 * i + 1), r_b(k, 4 * (j - 1) + 2 * i + 1), tol_s * r_b(k, 4 * (j - 1) + 2 * i + 1), 's')
              call cmp(b(2 * i + 2), r_b(k, 4 * (j - 1) + 2 * i + 2), &
                       (2.0_dp * tol_s + TOL_ULP * eps) * r_b(k, 4 * (j - 1) + 2 * i + 2), 'Z')
            end do
          end if
          scale = 1.0_dp
          if (d /= 0.0_dp) scale = d
          tol_rho = (8.0_dp * TOL_ULP * eps + u * tol_n / delta) / (PI * delta)
          do i = 1, nw
            call cmp(spectral_density(wfac(i) * scale, e_lev(j), delta, d), r_rho(k, (j - 1) * nw + i), tol_rho, 'rho')
          end do
        end do
      end do
    end if
    call report()
  end do

  ! -- discrete baths --------------------------------------------------------------------
  read(un, *) ndisc
  do ic = 1, ndisc
    read(un, '(a)') name
    p = hf_problem(discrete=.true.)
    read(un, *) p%nsite, p%n_up, p%n_dn, p%u
    do i = 1, p%nsite
      read(un, *) (p%h(i, j), j = 1, p%nsite)
    end do
    read(un, *) (p%eps(i), i = 1, p%nsite)
    p%eps_d = p%eps(1)
    read(un, *) e_ex_ref, ndim_ref
    read(un, *) nroot_ref
    do k = 1, nroot_ref
      read(un, *) r_up(k), r_dn(k), r_e(k), r_gp(k), r_fgap(k)
    end do
    ntot = ntot + 1
    case_ok = .true.
    hn = max(1.0_dp, p%u)
    do i = 1, p%nsite
      rowsum = abs(p%eps(i))
      do j = 1, p%nsite
        rowsum = rowsum + abs(p%h(i, j))
      end do
      hn = max(hn, rowsum)
    end do
    ! exact ground state of the sector with the L0 machinery
    m = hf_model()
    m%nsite = p%nsite
    m%h(1:p%nsite, 1:p%nsite) = p%h(1:p%nsite, 1:p%nsite)
    m%eps(1:p%nsite) = p%eps(1:p%nsite)
    m%u(1) = p%u
    call diagonalise(m, p%n_up + p%n_dn, p%n_up - p%n_dn, sec)
    if (sec%ndim /= ndim_ref) then
      case_ok = .false.
      print '(a)', '  sector dimension differs'
    else
      call cmp(sec%energies(1), e_ex_ref, &
               TOL_ULP * eps * sqrt(real(ndim_ref, dp)) * max(1.0_dp, abs(e_ex_ref), p%u * p%nsite), 'E_exact')
    end if
    call scf_roots(p, x, nroot, ok)
    if (.not. ok .or. nroot /= nroot_ref) then
      case_ok = .false.
      print '(a,i0,a,i0)', '  roots: got ', nroot, ' expected ', nroot_ref
    else
      do k = 1, nroot
        tol_n = TOL_ULP * eps * sqrt(real(p%nsite, dp)) * hn / min(1.0_dp, r_fgap(k)) &
                * max(1.0_dp, p%u) / min(1.0_dp, r_gp(k))
        n_up = occ(p, p%eps_d + p%u * x(k), 0)
        call cmp(x(k), r_dn(k), tol_n, 'n_dn')
        call cmp(n_up, r_up(k), tol_n, 'n_up')
        e_hf = hf_energy(p, x(k))
        tol_e = TOL_ULP * eps * sqrt(real(p%nsite, dp)) * hn * max(1.0_dp, p%u)
        call cmp(e_hf, r_e(k), tol_e, 'E_HF')
        if (sec%ndim > 0) then
          if (e_hf < sec%energies(1) - tol_e) then
            case_ok = .false.
            print '(a)', '  E_HF below the exact energy'
          end if
        end if
      end do
    end if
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

end program test_l1_golden
