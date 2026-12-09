! hf_two_imp.f90 -- heavy-fermions Fortran backend, level L5 (first increment): two Kondo spins on an open
! tight-binding chain (exact diagonalisation by sectors of total Sz), the RKKY coupling of the chain at second
! order in J_K, and Doniach's crossing of the Kondo and RKKY scales by Lambert's W.
!
! Line for line with shared/physics/hf_two_imp.py (canonical tier shared/canonical-equations/
! hf-l5-two-impurities.md, HF-L5-1 .. HF-L5-4). Conventions as the oracle: chain mode 2 i + s (site i =
! 0 .. L-1, spin s = 0 up, 1 down), Jordan-Wigner sign (-1)^(occupied modes below); the two impurity spins are
! the bits 0 and 1 of a separate index (bit set = spin up) and carry no fermion sign. The sector basis is the
! oracle's: impurity index 0 .. 3 outer, chain states of the matching chain 2Sz in increasing bit-mask order
! inner. Eigenvalues by hf_ed's Jacobi rotations (ascending).
!
! License: Apache-2.0. ASCII-only source.

module hf_two_imp
  use hf_ed, only: dp, MAX_SITE, sector_states, jacobi_eigen
  implicit none
  private

  real(dp), parameter, public :: TI_DEGEN = 1.0e-9_dp   ! levels closer than this are one multiplet

  public :: ti_sector_basis, ti_hamiltonian, ti_spin_correlation, ti_two_impurity
  public :: ti_chain_orbitals, ti_rkky_chain, ti_lambert_w, ti_doniach_crossing

contains

  pure real(dp) function jw_sign(state, m)
    integer, intent(in) :: state, m
    if (mod(popcnt(iand(state, ishft(1, m) - 1)), 2) == 1) then
      jw_sign = -1.0_dp
    else
      jw_sign = 1.0_dp
    end if
  end function jw_sign

  ! c+_{mto} c_{mfrom} |state>: ok = .false. if it vanishes
  pure subroutine flip(state, mfrom, mto, out, sg, ok)
    integer, intent(in) :: state, mfrom, mto
    integer, intent(out) :: out
    real(dp), intent(out) :: sg
    logical, intent(out) :: ok
    integer :: s1
    ok = .false.
    out = 0
    sg = 0.0_dp
    if (.not. btest(state, mfrom)) return
    sg = jw_sign(state, mfrom)
    s1 = ibclr(state, mfrom)
    if (btest(s1, mto)) return
    sg = sg * jw_sign(s1, mto)
    out = ibset(s1, mto)
    ok = .true.
  end subroutine flip

  ! sector basis: chain states st(k), impurity bits im(k), total 2Sz = twosz, nel chain electrons
  subroutine ti_sector_basis(nchain, nel, twosz, st, im, ndim)
    integer, intent(in) :: nchain, nel, twosz
    integer, allocatable, intent(out) :: st(:), im(:)
    integer, intent(out) :: ndim
    integer :: imp, tsi, nd, k, pass
    integer, allocatable :: cs(:)
    do pass = 1, 2
      ndim = 0
      do imp = 0, 3
        tsi = merge(1, -1, btest(imp, 0)) + merge(1, -1, btest(imp, 1))
        call sector_states(nchain, nel, twosz - tsi, cs, nd)
        if (pass == 2) then
          do k = 1, nd
            st(ndim + k) = cs(k)
            im(ndim + k) = imp
          end do
        end if
        ndim = ndim + nd
        deallocate(cs)
      end do
      if (pass == 1) allocate(st(ndim), im(ndim))
    end do
  end subroutine ti_sector_basis

  subroutine ti_hamiltonian(nchain, t, jk, r1, r2, st, im, ndim, h)
    integer, intent(in) :: nchain, r1, r2, ndim
    real(dp), intent(in) :: t, jk
    integer, intent(in) :: st(ndim), im(ndim)
    real(dp), intent(out) :: h(ndim, ndim)
    integer, allocatable :: index(:, :)
    integer :: k, i, s, a, r, imp, out, nu, nd
    real(dp) :: sg
    logical :: ok, up
    integer :: sites(2)
    sites = [r1, r2]
    allocate(index(0:ishft(1, 2 * nchain) - 1, 0:3))
    index = 0
    do k = 1, ndim
      index(st(k), im(k)) = k
    end do
    h = 0.0_dp
    do k = 1, ndim
      imp = im(k)
      ! hopping between neighbours, both directions
      do i = 0, nchain - 2
        do s = 0, 1
          call flip(st(k), 2 * (i + 1) + s, 2 * i + s, out, sg, ok)
          if (ok) h(index(out, imp), k) = h(index(out, imp), k) - t * sg
          call flip(st(k), 2 * i + s, 2 * (i + 1) + s, out, sg, ok)
          if (ok) h(index(out, imp), k) = h(index(out, imp), k) - t * sg
        end do
      end do
      ! J_K S_a . s(r_a)
      do a = 1, 2
        r = sites(a)
        up = btest(imp, a - 1)
        nu = merge(1, 0, btest(st(k), 2 * r))
        nd = merge(1, 0, btest(st(k), 2 * r + 1))
        h(k, k) = h(k, k) + jk * merge(0.5_dp, -0.5_dp, up) * 0.5_dp * real(nu - nd, dp)
        if (.not. up) then
          call flip(st(k), 2 * r, 2 * r + 1, out, sg, ok)           ! s- with S+
          if (ok) h(index(out, ibset(imp, a - 1)), k) = h(index(out, ibset(imp, a - 1)), k) + 0.5_dp * jk * sg
        else
          call flip(st(k), 2 * r + 1, 2 * r, out, sg, ok)           ! s+ with S-
          if (ok) h(index(out, ibclr(imp, a - 1)), k) = h(index(out, ibclr(imp, a - 1)), k) + 0.5_dp * jk * sg
        end if
      end do
    end do
  end subroutine ti_hamiltonian

  ! <S_1 . S_2> of a normalised vector in the sector basis
  real(dp) function ti_spin_correlation(vec, st, im, ndim, nchain) result(val)
    integer, intent(in) :: ndim, nchain
    real(dp), intent(in) :: vec(ndim)
    integer, intent(in) :: st(ndim), im(ndim)
    integer, allocatable :: index(:, :)
    integer :: k, sw
    real(dp) :: s1, s2
    allocate(index(0:ishft(1, 2 * nchain) - 1, 0:3))
    index = 0
    do k = 1, ndim
      index(st(k), im(k)) = k
    end do
    val = 0.0_dp
    do k = 1, ndim
      if (vec(k) == 0.0_dp) cycle
      s1 = merge(0.5_dp, -0.5_dp, btest(im(k), 0))
      s2 = merge(0.5_dp, -0.5_dp, btest(im(k), 1))
      val = val + vec(k) * vec(k) * s1 * s2
      if (btest(im(k), 0) .neqv. btest(im(k), 1)) then
        sw = 3 - im(k)                       ! 1 <-> 2: the two impurity spins swapped
        val = val + 0.5_dp * vec(k) * vec(index(st(k), sw))
      end if
    end do
  end function ti_spin_correlation

  ! ground multiplet: e0, its spin, <S_1 . S_2>, lowest S = 0 and S = 1 levels (half filling, nel = nchain)
  subroutine ti_two_impurity(nchain, t, jk, r1, r2, e0, spin, s1s2, e_singlet, e_triplet)
    integer, intent(in) :: nchain, r1, r2
    real(dp), intent(in) :: t, jk
    real(dp), intent(out) :: e0, s1s2, e_singlet, e_triplet
    integer, intent(out) :: spin
    real(dp), allocatable :: lev0(:), lev2(:), lev4(:), v0(:, :), v2(:, :), v4(:, :)
    integer, allocatable :: st0(:), im0(:), st2(:), im2(:), st4(:), im4(:)
    integer :: n0, n2, n4, k, i, nmatch
    real(dp) :: e_q, best(3)
    call diag_sector(0, st0, im0, n0, lev0, v0)
    call diag_sector(2, st2, im2, n2, lev2, v2)
    call diag_sector(4, st4, im4, n4, lev4, v4)
    e_singlet = lowest_not_in(lev0, lev2)
    e_triplet = lowest_not_in(lev2, lev4)
    e_q = lev4(1)
    best = [e_singlet, e_triplet, e_q]
    spin = minloc(best, 1) - 1
    e0 = best(spin + 1)
    nmatch = 0
    k = 0
    do i = 1, n0
      if (abs(lev0(i) - e0) < TI_DEGEN) then
        nmatch = nmatch + 1
        if (k == 0) k = i
      end if
    end do
    if (nmatch /= 1) error stop 'ti_two_impurity: ground multiplet appears more than once in 2Sz = 0'
    s1s2 = ti_spin_correlation(v0(:, k), st0, im0, n0, nchain)
  contains
    subroutine diag_sector(tw, st, im, ndim, lev, vec)
      integer, intent(in) :: tw
      integer, allocatable, intent(out) :: st(:), im(:)
      integer, intent(out) :: ndim
      real(dp), allocatable, intent(out) :: lev(:), vec(:, :)
      real(dp), allocatable :: h(:, :)
      integer :: nsweep
      call ti_sector_basis(nchain, nchain, tw, st, im, ndim)
      allocate(h(ndim, ndim), lev(ndim), vec(ndim, ndim))
      call ti_hamiltonian(nchain, t, jk, r1, r2, st, im, ndim, h)
      call jacobi_eigen(h, ndim, lev, vec, nsweep)
    end subroutine diag_sector
    real(dp) function lowest_not_in(a, b) result(x)
      real(dp), intent(in) :: a(:), b(:)
      integer :: i
      x = huge(1.0_dp)
      do i = 1, size(a)
        if (minval(abs(b - a(i))) < TI_DEGEN) cycle
        x = a(i)
        return
      end do
    end function lowest_not_in
  end subroutine ti_two_impurity

  ! orbitals of the open chain: levels e (ascending) and real orbitals phi (columns)
  subroutine ti_chain_orbitals(nchain, t, e, phi)
    integer, intent(in) :: nchain
    real(dp), intent(in) :: t
    real(dp), intent(out) :: e(nchain), phi(nchain, nchain)
    real(dp) :: a(nchain, nchain)
    integer :: i, nsweep
    a = 0.0_dp
    do i = 1, nchain - 1
      a(i, i + 1) = -t
      a(i + 1, i) = -t
    end do
    call jacobi_eigen(a, nchain, e, phi, nsweep)
  end subroutine ti_chain_orbitals

  ! J_RKKY of HF-L5-2 at half filling (closed shell); sites 0-based
  real(dp) function ti_rkky_chain(nchain, t, jk, r1, r2) result(j)
    integer, intent(in) :: nchain, r1, r2
    real(dp), intent(in) :: t, jk
    real(dp) :: e(nchain), phi(nchain, nchain)
    integer :: n, m, nocc, a, b
    call ti_chain_orbitals(nchain, t, e, phi)
    nocc = nchain / 2
    a = r1 + 1
    b = r2 + 1
    j = 0.0_dp
    do n = 1, nocc
      do m = nocc + 1, nchain
        j = j - phi(a, n) * phi(a, m) * phi(b, n) * phi(b, m) / (e(m) - e(n))
      end do
    end do
    j = jk * jk * j
  end function ti_rkky_chain

  ! Lambert's W on [-1/e, 0): branch -1 (W <= -1) or 0 (W >= -1), by Halley's iteration
  real(dp) function ti_lambert_w(z, branch) result(w)
    real(dp), intent(in) :: z
    integer, intent(in) :: branch
    real(dp) :: p, ew, f, wn, l1
    integer :: it
    if (z < -exp(-1.0_dp) .or. z >= 0.0_dp) error stop 'ti_lambert_w: z outside [-1/e, 0)'
    p = sqrt(max(0.0_dp, 2.0_dp * (1.0_dp + exp(1.0_dp) * z)))
    if (branch == -1) then
      if (p < 0.5_dp) then
        w = -1.0_dp - p - p * p / 3.0_dp
      else
        l1 = log(-z)
        w = l1 - log(-l1)
      end if
    else
      if (p < 0.5_dp) then
        w = -1.0_dp + p - p * p / 3.0_dp
      else
        w = z
      end if
    end if
    do it = 1, 100
      ew = exp(w)
      f = w * ew - z
      if (f == 0.0_dp) exit
      wn = w - f / (ew * (w + 1.0_dp) - (w + 2.0_dp) * f / (2.0_dp * w + 2.0_dp))
      if (abs(wn - w) <= 4.0_dp * epsilon(1.0_dp) * abs(wn)) then
        w = wn
        exit
      end if
      w = wn
    end do
  end function ti_lambert_w

  ! the g at which D exp(-1/g) = c D g^2: branch -1 Doniach's point, branch 0 the second crossing
  real(dp) function ti_doniach_crossing(c, branch) result(g)
    real(dp), intent(in) :: c
    integer, intent(in) :: branch
    g = -1.0_dp / (2.0_dp * ti_lambert_w(-sqrt(c) / 2.0_dp, branch))
  end function ti_doniach_crossing

end module hf_two_imp
