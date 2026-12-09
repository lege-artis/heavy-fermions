! hf_nrg_su2.f90 -- heavy-fermions reference, level L3: the numerical renormalisation group with the spin SU(2)
! symmetry used, for the single-impurity Anderson model, Fortran.
!
! The canonical numbers are those of the Python oracle shared/physics/hf_nrg_su2.py; this module reproduces them
! with its own arithmetic, line for line with the Pascal unit backends/pascal/src/hf_nrg_su2.pas. The chain, the
! eigensolver (tred2/tql2), the sort and Wilson's T_K are those of module hf_nrg.
!
! Blocks and operators (shared/canonical-equations/hf-l3-nrg.md, HF-L3-4):
!   * a block is labelled by the charge Q and the doubled total spin 2S, and holds one entry per multiplet;
!   * operators are reduced matrix elements (Wigner-Eckart, Condon-Shortley phases),
!     <r' S' m'| f+_sigma |r S m> = <S m; 1/2 sigma | S' m'> <r'|| f+ ||r>;
!   * a multiplet of step N+1 couples a kept multiplet r with the new site in configuration 0 (empty), p or m (the
!     doublet coupled to S_r + 1/2 or S_r - 1/2) or 3 (the pair c+_up c+_dn |0>); the coefficients of the hopping
!     and of the new site's f+ are computed from the highest-weight states, expanded in the product basis with
!     Clebsch-Gordan coefficients; the fermion sign is that of hf_nrg: the new site's operators stand to the left;
!   * truncation by energy in multiplets (at most cap of them, whole degenerate sets), thermodynamics from all
!     multiplets of H_N weighted by 2S + 1.
!
! License: Apache-2.0. ASCII-only source.

module hf_nrg_su2
  use hf_ed, only: dp
  use hf_nrg, only: DEGEN_TOL, BETA_BAR, wilson_hopping, impurity_coupling, sym_eigen, heapsort, &
                    kondo_temperature_wilson
  implicit none
  private

  integer, parameter, public :: NKEEP_CAP_SU2 = 4000                ! multiplets
  integer, parameter :: PAR(0:3) = [1, -1, -1, 1]                   ! (-1)^n(s), site states 0, up, dn, updown

  type :: sblk_t
    integer :: n = 0
    real(dp), allocatable :: e(:)
    real(dp), allocatable :: v(:, :)
    integer :: off(0:3) = 0, len(0:3) = 0
  end type sblk_t

  type :: smat_t
    real(dp), allocatable :: a(:, :)
  end type smat_t

  public :: cg_half, nrg_run_su2, impurity_susceptibility_su2

contains

  ! <j m; 1/2 sigma | J M>, all doubled, sigma = +-1, Condon-Shortley.
  pure real(dp) function cg_half(j2, m2, sig, jj2, mm2) result(c)
    integer, intent(in) :: j2, m2, sig, jj2, mm2
    c = 0.0_dp
    if (mm2 /= m2 + sig .or. abs(m2) > j2 .or. abs(mm2) > jj2) return
    if (jj2 == j2 + 1) then
      c = sqrt(real(j2 + sig * m2 + 2, dp) / real(2 * (j2 + 1), dp))
    else if (jj2 == j2 - 1) then
      c = -real(sig, dp) * sqrt(real(j2 - sig * m2, dp) / real(2 * (j2 + 1), dp))
    end if
  end function cg_half

  ! <s'| c_sigma |s> in the site basis (0, up, dn, updown = c+_up c+_dn |0>)
  pure real(dp) function cval(sig, sp, s) result(v)
    integer, intent(in) :: sig, sp, s
    v = 0.0_dp
    if (sig == 1) then
      if (sp == 0 .and. s == 1) v = 1.0_dp
      if (sp == 2 .and. s == 3) v = 1.0_dp
    else
      if (sp == 0 .and. s == 2) v = 1.0_dp
      if (sp == 1 .and. s == 3) v = -1.0_dp
    end if
  end function cval

  ! the highest-weight state |S S> of a new multiplet built from (r, 2S_r) and configuration c, in the product
  ! basis: nterm entries (m2_r, site state, coefficient)
  pure subroutine expand(s2new, s2r, c, nterm, m2, st, co)
    integer, intent(in) :: s2new, s2r, c
    integer, intent(out) :: nterm, m2(2), st(2)
    real(dp), intent(out) :: co(2)
    integer :: sig, s, i
    real(dp) :: k
    nterm = 0
    m2 = 0
    st = 0
    co = 0.0_dp
    if (c == 0 .or. c == 3) then
      nterm = 1
      m2(1) = s2r
      st(1) = c
      co(1) = 1.0_dp
      return
    end if
    do i = 1, 2
      if (i == 1) then
        sig = 1
        s = 1
      else
        sig = -1
        s = 2
      end if
      k = cg_half(s2r, s2new - sig, sig, s2new, s2new)
      if (k /= 0.0_dp) then
        nterm = nterm + 1
        m2(nterm) = s2new - sig
        st(nterm) = s
        co(nterm) = k
      end if
    end do
  end subroutine expand

  ! the hopping between segment (r, c) and segment (r', c') of a new block of spin S, per unit <r'||f+||r>
  pure real(dp) function k_hop(s2, s2rp, cp, s2r, c) result(tot)
    integer, intent(in) :: s2, s2rp, cp, s2r, c
    integer :: na, nb, ma(2), sa(2), mb(2), sb(2), i, j, sig
    real(dp) :: ka(2), kb(2), v, cg
    tot = 0.0_dp
    call expand(s2, s2rp, cp, na, ma, sa, ka)
    call expand(s2, s2r, c, nb, mb, sb, kb)
    do i = 1, na
      do j = 1, nb
        do sig = 1, -1, -2
          v = cval(sig, sa(i), sb(j))
          if (v == 0.0_dp) cycle
          cg = cg_half(s2r, mb(j), sig, s2rp, ma(i))
          if (cg /= 0.0_dp) tot = tot + ka(i) * kb(j) * real(PAR(sa(i)), dp) * v * cg
        end do
      end do
    end do
  end function k_hop

  ! <a' S' S'| f+_new,sigma |a S S> for a, a' built on the same old multiplet (spin S_r); sigma = +1 if S' = S + 1/2
  pure real(dp) function k_newsite(s2p, cp, s2, c, s2r) result(tot)
    integer, intent(in) :: s2p, cp, s2, c, s2r
    integer :: na, nb, ma(2), sa(2), mb(2), sb(2), i, j, sig
    real(dp) :: ka(2), kb(2), v
    sig = -1
    if (s2p == s2 + 1) sig = 1
    tot = 0.0_dp
    call expand(s2p, s2r, cp, na, ma, sa, ka)
    call expand(s2, s2r, c, nb, mb, sb, kb)
    do i = 1, na
      do j = 1, nb
        if (ma(i) /= mb(j)) cycle
        v = cval(sig, sb(j), sa(i))                    ! <s'|c+_sig|s> = <s|c_sig|s'>
        if (v /= 0.0_dp) tot = tot + ka(i) * kb(j) * v
      end do
    end do
  end function k_newsite

  ! the old block feeding new block (q, s2) through configuration c
  pure subroutine old_of(q, s2, c, oq, os)
    integer, intent(in) :: q, s2, c
    integer, intent(out) :: oq, os
    select case (c)
    case (0)
      oq = q
      os = s2
    case (1)
      oq = q - 1
      os = s2 - 1
    case (2)
      oq = q - 1
      os = s2 + 1
    case default
      oq = q - 2
      os = s2
    end select
  end subroutine old_of

  ! -- one step ------------------------------------------------------------------------------------------------
  ! red(q, s2, 1|2) = <(q+1, s2+1 | s2-1)|| f+ ||(q, s2)> of the kept multiplets; the same for the new site in nred.
  subroutine add_site_su2(qm, sm, old, red, hop, scale, new, nred)
    integer, intent(in) :: qm, sm
    type(sblk_t), intent(in) :: old(0:qm, 0:sm)
    type(smat_t), intent(in) :: red(0:qm, 0:sm, 2)
    real(dp), intent(in) :: hop, scale
    type(sblk_t), intent(inout) :: new(0:qm, 0:sm)
    type(smat_t), intent(inout) :: nred(0:qm, 0:sm, 2)
    integer :: q, s2, c, cp, oq, os, opq, ops, dim, k, t, s2p, qt
    real(dp) :: kk, cg
    real(dp), allocatable :: h(:, :)
    do q = 0, qm
      do s2 = 0, sm
        new(q, s2)%n = 0
        new(q, s2)%off = 0
        new(q, s2)%len = 0
        if (allocated(new(q, s2)%e)) deallocate(new(q, s2)%e)
        if (allocated(new(q, s2)%v)) deallocate(new(q, s2)%v)
        dim = 0
        do c = 0, 3
          call old_of(q, s2, c, oq, os)
          if (oq < 0 .or. os < 0 .or. os > sm) cycle
          if (old(oq, os)%n == 0) cycle
          new(q, s2)%off(c) = dim
          new(q, s2)%len(c) = old(oq, os)%n
          dim = dim + old(oq, os)%n
        end do
        if (dim == 0) cycle
        allocate(h(dim, dim))
        h = 0.0_dp
        do c = 0, 3
          call old_of(q, s2, c, oq, os)
          do k = 1, new(q, s2)%len(c)
            h(new(q, s2)%off(c) + k, new(q, s2)%off(c) + k) = scale * old(oq, os)%e(k)
          end do
        end do
        do cp = 0, 3
          if (new(q, s2)%len(cp) == 0) cycle
          call old_of(q, s2, cp, opq, ops)
          do c = 0, 3
            if (new(q, s2)%len(c) == 0) cycle
            call old_of(q, s2, c, oq, os)
            if (opq /= oq + 1) cycle
            if (ops == os + 1) then
              t = 1
            else if (ops == os - 1) then
              t = 2
            else
              cycle
            end if
            if (.not. allocated(red(oq, os, t)%a)) cycle
            kk = k_hop(s2, ops, cp, os, c)
            if (kk == 0.0_dp) cycle
            associate(o => new(q, s2)%off(c), m => new(q, s2)%len(c), op => new(q, s2)%off(cp), &
                      mp => new(q, s2)%len(cp))
              h(op + 1:op + mp, o + 1:o + m) = h(op + 1:op + mp, o + 1:o + m) + hop * kk * red(oq, os, t)%a
              h(o + 1:o + m, op + 1:op + mp) = h(o + 1:o + m, op + 1:op + mp) + transpose(hop * kk * red(oq, os, t)%a)
            end associate
          end do
        end do
        allocate(new(q, s2)%e(dim))
        call sym_eigen(dim, h, new(q, s2)%e)
        call move_alloc(h, new(q, s2)%v)
        new(q, s2)%n = dim
      end do
    end do
    ! the reduced elements of the new site's f+ in the new eigenbasis
    do q = 0, qm
      do s2 = 0, sm
        do t = 1, 2
          if (allocated(nred(q, s2, t)%a)) deallocate(nred(q, s2, t)%a)
          if (new(q, s2)%n == 0) cycle
          s2p = s2 + 1
          if (t == 2) s2p = s2 - 1
          qt = q + 1
          if (s2p < 0 .or. s2p > sm .or. qt > qm) cycle
          if (new(qt, s2p)%n == 0) cycle
          allocate(nred(q, s2, t)%a(new(qt, s2p)%n, new(q, s2)%n))
          nred(q, s2, t)%a = 0.0_dp
          do cp = 0, 3
            if (new(qt, s2p)%len(cp) == 0) cycle
            call old_of(qt, s2p, cp, opq, ops)
            do c = 0, 3
              if (new(q, s2)%len(c) == 0) cycle
              call old_of(q, s2, c, oq, os)
              if (opq /= oq .or. ops /= os) cycle
              kk = k_newsite(s2p, cp, s2, c, os)
              if (kk == 0.0_dp) cycle
              associate(o => new(q, s2)%off(c), m => new(q, s2)%len(c), op => new(qt, s2p)%off(cp), &
                        mp => new(qt, s2p)%len(cp))
                nred(q, s2, t)%a = nred(q, s2, t)%a &
                    + kk * matmul(transpose(new(qt, s2p)%v(op + 1:op + mp, :)), new(q, s2)%v(o + 1:o + m, :))
              end associate
            end do
          end do
          if (t == 1) then
            cg = cg_half(s2, s2, 1, s2p, s2p)
          else
            cg = cg_half(s2, s2, -1, s2p, s2p)
          end if
          nred(q, s2, t)%a = nred(q, s2, t)%a / cg
        end do
      end do
    end do
  end subroutine add_site_su2

  ! -- the iteration -------------------------------------------------------------------------------------------
  ! impurity = .true.: d, f_0 .. f_N; .false.: the free chain. Per step n = 0 .. nmax: tchi(n) from all multiplets
  ! of H_n, nmult(n) their number, nstates(n) the states (sum of 2S + 1), nkept(n) the multiplets kept,
  ! elow(1:nlow, n) the lowest multiplet energies (ground state 0; 0 where H_n has fewer).
  subroutine nrg_run_su2(eps_d, u, gamma, lam, nmax, emax, cap, impurity, nlow, tchi, nmult, nstates, nkept, elow)
    real(dp), intent(in) :: eps_d, u, gamma, lam, emax
    integer, intent(in) :: nmax, cap, nlow
    logical, intent(in) :: impurity
    real(dp), intent(out) :: tchi(0:nmax), elow(nlow, 0:nmax)
    integer, intent(out) :: nmult(0:nmax), nstates(0:nmax), nkept(0:nmax)
    integer :: qm, sm, q, s2, n, first, ntot, k, i, nk, t, qt, s2p
    type(sblk_t), allocatable :: old(:, :), new(:, :)
    type(smat_t), allocatable :: red(:, :, :), nred(:, :, :)
    real(dp), allocatable :: alle(:), es(:)
    integer, allocatable :: alls(:)
    real(dp) :: hop, shift, ecut, w, zsum, s1, ss, e0(3)
    qm = 2 * (nmax + 3)
    sm = nmax + 4
    allocate(old(0:qm, 0:sm), new(0:qm, 0:sm), red(0:qm, 0:sm, 2), nred(0:qm, 0:sm, 2))
    elow = 0.0_dp
    if (impurity) then
      e0 = [0.0_dp, eps_d, 2.0_dp * eps_d + u] / lam
    else
      e0 = 0.0_dp
    end if
    old(0, 0)%n = 1
    old(1, 1)%n = 1
    old(2, 0)%n = 1
    allocate(old(0, 0)%e(1), old(1, 1)%e(1), old(2, 0)%e(1))
    old(0, 0)%e(1) = e0(1)
    old(1, 1)%e(1) = e0(2)
    old(2, 0)%e(1) = e0(3)
    allocate(red(0, 0, 1)%a(1, 1), red(1, 1, 2)%a(1, 1))
    red(0, 0, 1)%a = 1.0_dp               ! <1/2|| d+ ||0> = 1
    red(1, 1, 2)%a = -sqrt(2.0_dp)        ! <2|| d+ ||1/2> = -sqrt(2): <ud|d+_dn|up> = -1
    first = 0
    if (.not. impurity) then
      tchi(0) = 0.125_dp
      nmult(0) = 3
      nstates(0) = 4
      nkept(0) = 3
      first = 1
    end if
    do n = first, nmax
      if (impurity .and. n == 0) then
        hop = impurity_coupling(gamma)
      else
        hop = wilson_hopping(n - 1, lam)
      end if
      call add_site_su2(qm, sm, old, red, lam**(real(n - 1, dp) / 2.0_dp) * hop, sqrt(lam), new, nred)
      ntot = 0
      do q = 0, qm
        do s2 = 0, sm
          ntot = ntot + new(q, s2)%n
        end do
      end do
      allocate(alle(ntot), alls(ntot))
      i = 0
      do q = 0, qm
        do s2 = 0, sm
          do k = 1, new(q, s2)%n
            i = i + 1
            alle(i) = new(q, s2)%e(k)
            alls(i) = s2
          end do
        end do
      end do
      shift = minval(alle)
      zsum = 0.0_dp
      s1 = 0.0_dp
      nstates(n) = 0
      do i = 1, ntot
        w = exp(-BETA_BAR * (alle(i) - shift)) * real(alls(i) + 1, dp)
        ss = real(alls(i), dp) / 2.0_dp
        zsum = zsum + w
        s1 = s1 + w * ss * (ss + 1.0_dp) / 3.0_dp
        nstates(n) = nstates(n) + alls(i) + 1
      end do
      tchi(n) = s1 / zsum
      allocate(es(ntot))
      es = alle - shift
      call heapsort(ntot, es)
      k = count(es <= emax)
      if (cap > 0) k = min(k, cap)
      k = max(k, 1)
      do while (k < ntot)
        if (es(k + 1) - es(k) >= DEGEN_TOL) exit
        k = k + 1
      end do
      ecut = es(k)
      nmult(n) = ntot
      nkept(n) = k
      elow(1:min(nlow, ntot), n) = es(1:min(nlow, ntot))
      deallocate(alle, alls, es)
      do q = 0, qm
        do s2 = 0, sm
          old(q, s2)%n = 0
          if (allocated(old(q, s2)%e)) deallocate(old(q, s2)%e)
          if (new(q, s2)%n == 0) cycle
          nk = count(new(q, s2)%e - shift <= ecut + 0.5_dp * DEGEN_TOL)   ! margin: the cut lies in a gap >= DEGEN_TOL
          old(q, s2)%n = nk
          if (nk > 0) then
            allocate(old(q, s2)%e(nk))
            old(q, s2)%e = new(q, s2)%e(1:nk) - shift
          end if
        end do
      end do
      do q = 0, qm
        do s2 = 0, sm
          do t = 1, 2
            if (allocated(red(q, s2, t)%a)) deallocate(red(q, s2, t)%a)
            if (.not. allocated(nred(q, s2, t)%a)) cycle
            s2p = s2 + 1
            if (t == 2) s2p = s2 - 1
            qt = q + 1
            if (old(q, s2)%n == 0 .or. old(qt, s2p)%n == 0) cycle
            allocate(red(q, s2, t)%a(old(qt, s2p)%n, old(q, s2)%n))
            red(q, s2, t)%a = nred(q, s2, t)%a(1:old(qt, s2p)%n, 1:old(q, s2)%n)
          end do
        end do
      end do
    end do
  end subroutine nrg_run_su2

  ! T chi_imp(T_n) = T chi(impurity chain) - T chi(free chain), both truncated alike; t(n) = T_n; T_K (Wilson)
  subroutine impurity_susceptibility_su2(eps_d, u, gamma, lam, nmax, emax, cap, t, tchi_imp, nlow, elow, nmult, &
                                         nstates, nkept, tk, has_tk)
    real(dp), intent(in) :: eps_d, u, gamma, lam, emax
    integer, intent(in) :: nmax, cap, nlow
    real(dp), intent(out) :: t(0:nmax), tchi_imp(0:nmax), elow(nlow, 0:nmax), tk
    integer, intent(out) :: nmult(0:nmax), nstates(0:nmax), nkept(0:nmax)
    logical, intent(out) :: has_tk
    real(dp) :: tf(0:nmax), ef(nlow, 0:nmax)
    integer :: nmf(0:nmax), nsf(0:nmax), nkf(0:nmax), n
    call nrg_run_su2(eps_d, u, gamma, lam, nmax, emax, cap, .true., nlow, tchi_imp, nmult, nstates, nkept, elow)
    call nrg_run_su2(0.0_dp, 0.0_dp, 0.0_dp, lam, nmax, emax, cap, .false., nlow, tf, nmf, nsf, nkf, ef)
    do n = 0, nmax
      t(n) = lam**(-real(n - 1, dp) / 2.0_dp) / BETA_BAR
      tchi_imp(n) = tchi_imp(n) - tf(n)
    end do
    call kondo_temperature_wilson(nmax, t, tchi_imp, tk, has_tk)
  end subroutine impurity_susceptibility_su2

end module hf_nrg_su2
