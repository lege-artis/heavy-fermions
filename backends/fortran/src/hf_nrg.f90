! hf_nrg.f90 -- heavy-fermions reference, level L3: Wilson's numerical renormalisation group for the
! single-impurity Anderson model, Fortran.
!
! The canonical numbers are those of the Python oracle shared/physics/hf_nrg.py; this module reproduces
! them with its own arithmetic, line for line with the Pascal unit backends/pascal/src/hf_nrg.pas.
!
! Model and chain (shared/canonical-equations/hf-l3-nrg.md, HF-L3-1 .. 3):
!   H = eps_d n_d + U n_du n_dd + flat band of half-width 1, Gamma = pi rho0 V^2;
!   t_n = (1 + 1/L)(1 - L^-(n+1)) / (2 sqrt(1 - L^-(2n+1)) sqrt(1 - L^-(2n+3))) L^(-n/2),  V0 = sqrt(2 Gamma/pi);
!   H_N+1 = sqrt(L) H_N + L^(N/2) t_N sum_s (f+_Ns f_N+1,s + h.c.)   (energies of H_N are O(1)).
!
! Iteration (HF-L3-4, 5), the same as the oracle's:
!   * blocks of fixed charge Q and 2Sz; a state of step N+1 is |r, s> = S+_s |r>, the new site's operators to
!     the left: <r', s'| f+_N f_N+1 |r, s> = (-1)^n(s') <s'|c|s> <r'|f+_N|r>, and f+_N+1 acts on s alone;
!   * truncation: the states with E - E_0 <= emax are kept, at most cap of them, the cut moved up to the next
!     gap larger than DEGEN_TOL (no multiplet is split);
!   * thermodynamics at T_N = L^(-(N-1)/2)/BETA_BAR from every eigenstate of H_N before truncation;
!     T chi_imp = T chi(impurity chain) - T chi(free chain f_0 .. f_N, the same truncation) (HF-L3-6);
!   * Wilson's T_K: T chi_imp(T_K) = 0.0701 on the even-odd averaged curve, linear in ln T (HF-L3-7).
!
! Routines implementing a textbook method (doctrine C3):
!   tred2      Householder reduction of a real symmetric matrix to tridiagonal form, the transformations
!              accumulated. Wilkinson and Reinsch, Handbook for Automatic Computation II (1971),
!              contribution II/2 (tred2); EISPACK (Smith et al. 1976). O(n^3).
!   tql2       eigenvalues and eigenvectors of the tridiagonal matrix by the QL algorithm with implicit
!              Wilkinson shifts. Handbook II/4 (tql2, Bowdler, Martin, Reinsch, Wilkinson 1968); EISPACK. O(n^3).
!   heapsort   ascending sort of the energies of one step (Williams 1964; Knuth, TAOCP vol. 3, s. 5.2.3).
!
! License: Apache-2.0. ASCII-only source (KB-039).

module hf_nrg
  use hf_ed, only: dp
  implicit none
  private

  real(dp), parameter, public :: DEGEN_TOL = 1.0e-8_dp
  real(dp), parameter, public :: BETA_BAR = 0.6_dp
  real(dp), parameter, public :: TK_LEVEL = 0.0701_dp
  real(dp), parameter, public :: X_WINDOW = 2.0_dp     ! dynamics: step N contributes its poles with E in [x0, x0 L)
  real(dp), parameter, public :: B_BROAD = 0.6_dp      ! width of the logarithmic Gaussian
  real(dp), parameter :: PI_ = 3.141592653589793238462643383279502884_dp

  integer, parameter :: SQ(0:3) = [0, 1, 1, 2]        ! charge of the site states 0, up, dn, updown
  integer, parameter :: SZ(0:3) = [0, 1, -1, 0]       ! 2 Sz
  integer, parameter :: PAR(0:3) = [1, -1, -1, 1]     ! (-1)^n(s)
  ! non-zero elements (s', s, value) of c_up and c_dn in the basis (0, up, dn, updown = c+_up c+_dn |0>)
  integer, parameter :: CUP(3, 2) = reshape([0, 1, 1, 2, 3, 1], [3, 2])
  integer, parameter :: CDN(3, 2) = reshape([0, 2, 1, 1, 3, -1], [3, 2])

  type :: blk_t
    integer :: n = 0
    real(dp), allocatable :: e(:)
    real(dp), allocatable :: v(:, :)
    integer :: off(0:3) = 0, len(0:3) = 0
  end type blk_t

  type :: mat_t
    real(dp), allocatable :: a(:, :)
  end type mat_t

  public :: wilson_hopping, impurity_coupling, a_lambda, sym_eigen, heapsort, nrg_run, impurity_susceptibility, &
            broaden, a_smoothed, &
            averaged, kondo_temperature_wilson

contains

  pure real(dp) function wilson_hopping(n, lam) result(t)
    integer, intent(in) :: n
    real(dp), intent(in) :: lam
    t = (1.0_dp + 1.0_dp / lam) * (1.0_dp - lam**(-n - 1)) &
        / (2.0_dp * sqrt(1.0_dp - lam**(-2 * n - 1)) * sqrt(1.0_dp - lam**(-2 * n - 3))) * lam**(-real(n, dp) / 2.0_dp)
  end function wilson_hopping

  pure real(dp) function impurity_coupling(gamma) result(v0)
    real(dp), intent(in) :: gamma
    v0 = sqrt(2.0_dp * gamma / PI_)
  end function impurity_coupling

  pure real(dp) function a_lambda(lam) result(a)
    real(dp), intent(in) :: lam
    a = 0.5_dp * log(lam) * (1.0_dp + 1.0_dp / lam) / (1.0_dp - 1.0_dp / lam)
  end function a_lambda

  ! -- eigensolver: Householder tridiagonalisation and implicit QL ---------------------------------
  ! On entry a(n, n) symmetric; on exit its columns are the eigenvectors and w the eigenvalues, ascending.
  subroutine sym_eigen(n, a, w)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n, n)
    real(dp), intent(out) :: w(n)
    real(dp), allocatable :: e(:), col(:)
    integer :: i, k, j
    real(dp) :: p
    allocate(e(n), col(n))
    if (n == 1) then
      w(1) = a(1, 1)
      a(1, 1) = 1.0_dp
      return
    end if
    call tred2(n, a, w, e)
    call tql2(n, w, e, a)
    ! selection sort of the eigenvalues, the vectors with them (n swaps at most)
    do i = 1, n - 1
      k = i
      p = w(i)
      do j = i + 1, n
        if (w(j) < p) then
          k = j
          p = w(j)
        end if
      end do
      if (k /= i) then
        w(k) = w(i)
        w(i) = p
        col = a(:, i)
        a(:, i) = a(:, k)
        a(:, k) = col
      end if
    end do
  end subroutine sym_eigen

  ! Householder: a -> Q (accumulated), d diagonal, e(2:n) subdiagonal of Q^T A Q (e(1) = 0).
  subroutine tred2(n, a, d, e)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n, n)
    real(dp), intent(out) :: d(n), e(n)
    integer :: i, j, k, l
    real(dp) :: f, g, h, hh, scale
    do i = n, 2, -1
      l = i - 1
      h = 0.0_dp
      if (l > 1) then
        scale = sum(abs(a(i, 1:l)))
        if (scale == 0.0_dp) then
          e(i) = a(i, l)
        else
          a(i, 1:l) = a(i, 1:l) / scale
          h = sum(a(i, 1:l)**2)
          f = a(i, l)
          g = -sign(sqrt(h), f)
          e(i) = scale * g
          h = h - f * g
          a(i, l) = f - g
          f = 0.0_dp
          do j = 1, l
            a(j, i) = a(i, j) / h
            g = 0.0_dp
            do k = 1, j
              g = g + a(j, k) * a(i, k)
            end do
            do k = j + 1, l
              g = g + a(k, j) * a(i, k)
            end do
            e(j) = g / h
            f = f + e(j) * a(i, j)
          end do
          hh = f / (h + h)
          do j = 1, l
            f = a(i, j)
            g = e(j) - hh * f
            e(j) = g
            do k = 1, j
              a(j, k) = a(j, k) - (f * e(k) + g * a(i, k))
            end do
          end do
        end if
      else
        e(i) = a(i, l)
      end if
      d(i) = h
    end do
    d(1) = 0.0_dp
    e(1) = 0.0_dp
    do i = 1, n
      l = i - 1
      if (d(i) /= 0.0_dp) then
        do j = 1, l
          g = 0.0_dp
          do k = 1, l
            g = g + a(i, k) * a(k, j)
          end do
          do k = 1, l
            a(k, j) = a(k, j) - g * a(k, i)
          end do
        end do
      end if
      d(i) = a(i, i)
      a(i, i) = 1.0_dp
      do j = 1, l
        a(j, i) = 0.0_dp
        a(i, j) = 0.0_dp
      end do
    end do
  end subroutine tred2

  ! QL with implicit shifts on the tridiagonal (d, e(2:n)); z holds Q on entry, the eigenvectors on exit.
  subroutine tql2(n, d, e, z)
    integer, intent(in) :: n
    real(dp), intent(inout) :: d(n), e(n), z(n, n)
    integer :: i, k, l, m, iter
    real(dp) :: b, c, dd, f, g, p, r, s
    real(dp), allocatable :: zi(:)
    logical :: underflow
    allocate(zi(n))
    do i = 2, n
      e(i - 1) = e(i)
    end do
    e(n) = 0.0_dp
    do l = 1, n
      iter = 0
      do
        m = n
        do k = l, n - 1
          dd = abs(d(k)) + abs(d(k + 1))
          if (abs(e(k)) <= epsilon(1.0_dp) * dd) then
            m = k
            exit
          end if
        end do
        if (m == l) exit
        iter = iter + 1
        if (iter > 60) error stop 'tql2: no convergence'
        g = (d(l + 1) - d(l)) / (2.0_dp * e(l))
        r = hypot(g, 1.0_dp)
        g = d(m) - d(l) + e(l) / (g + sign(r, g))
        s = 1.0_dp
        c = 1.0_dp
        p = 0.0_dp
        underflow = .false.
        do i = m - 1, l, -1
          f = s * e(i)
          b = c * e(i)
          r = hypot(f, g)
          e(i + 1) = r
          if (r == 0.0_dp) then
            d(i + 1) = d(i + 1) - p
            e(m) = 0.0_dp
            underflow = .true.
            exit
          end if
          s = f / r
          c = g / r
          g = d(i + 1) - p
          r = (d(i) - g) * s + 2.0_dp * c * b
          p = s * r
          d(i + 1) = g + p
          g = c * r - b
          zi = z(:, i + 1)
          z(:, i + 1) = s * z(:, i) + c * zi
          z(:, i) = c * z(:, i) - s * zi
        end do
        if (underflow) cycle
        d(l) = d(l) - p
        e(l) = g
        e(m) = 0.0_dp
      end do
    end do
  end subroutine tql2

  ! ascending heapsort of x(1:n)
  subroutine heapsort(n, x)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n)
    integer :: i, last
    real(dp) :: t
    do i = n / 2, 1, -1
      call sift(i, n)
    end do
    do last = n, 2, -1
      t = x(1)
      x(1) = x(last)
      x(last) = t
      call sift(1, last - 1)
    end do
  contains
    subroutine sift(top, bottom)
      integer, intent(in) :: top, bottom
      integer :: root, child
      real(dp) :: v
      root = top
      v = x(root)
      do
        child = 2 * root
        if (child > bottom) exit
        if (child < bottom) then
          if (x(child + 1) > x(child)) child = child + 1
        end if
        if (x(child) <= v) exit
        x(root) = x(child)
        root = child
      end do
      x(root) = v
    end subroutine sift
  end subroutine heapsort

  ! -- one NRG step ------------------------------------------------------------------------------
  ! Add one site to the kept blocks (old, fd) with H' = scale E_r + hop sum_s (f+_old f_new + h.c.):
  ! the new blocks (energies, vectors, segments) and nf(q, z, spin) = <w'| f+_new,spin |w> from (q, z).
  subroutine add_site(qm, zm, old, fd, hop, scale, new, nf)
    integer, intent(in) :: qm, zm
    type(blk_t), intent(in) :: old(0:qm, -zm:zm)
    type(mat_t), intent(in) :: fd(0:qm, -zm:zm, 2)
    real(dp), intent(in) :: hop, scale
    type(blk_t), intent(inout) :: new(0:qm, -zm:zm)
    type(mat_t), intent(inout) :: nf(0:qm, -zm:zm, 2)
    integer :: q, z, s, sp, oq, oz, dim, spin, k, dz, qt, zt
    integer :: ent(3, 2)
    real(dp), allocatable :: h(:, :)
    do q = 0, qm
      do z = -zm, zm
        new(q, z)%n = 0
        new(q, z)%off = 0
        new(q, z)%len = 0
        if (allocated(new(q, z)%e)) deallocate(new(q, z)%e)
        if (allocated(new(q, z)%v)) deallocate(new(q, z)%v)
        dim = 0
        do s = 0, 3
          oq = q - SQ(s)
          oz = z - SZ(s)
          if (oq < 0 .or. oq > qm .or. abs(oz) > zm) cycle
          if (old(oq, oz)%n == 0) cycle
          new(q, z)%off(s) = dim
          new(q, z)%len(s) = old(oq, oz)%n
          dim = dim + old(oq, oz)%n
        end do
        if (dim == 0) cycle
        allocate(h(dim, dim))
        h = 0.0_dp
        do s = 0, 3
          if (new(q, z)%len(s) == 0) cycle
          do k = 1, new(q, z)%len(s)
            h(new(q, z)%off(s) + k, new(q, z)%off(s) + k) = scale * old(q - SQ(s), z - SZ(s))%e(k)
          end do
        end do
        do spin = 1, 2
          if (spin == 1) then
            ent = CUP
          else
            ent = CDN
          end if
          do k = 1, 2
            sp = ent(1, k)
            s = ent(2, k)
            if (new(q, z)%len(s) == 0 .or. new(q, z)%len(sp) == 0) cycle
            oq = q - SQ(s)
            oz = z - SZ(s)
            if (.not. allocated(fd(oq, oz, spin)%a)) cycle
            associate(o => new(q, z)%off(s), m => new(q, z)%len(s), op => new(q, z)%off(sp), mp => new(q, z)%len(sp))
              h(op + 1:op + mp, o + 1:o + m) = h(op + 1:op + mp, o + 1:o + m) &
                  + hop * real(PAR(sp) * ent(3, k), dp) * fd(oq, oz, spin)%a
              h(o + 1:o + m, op + 1:op + mp) = h(o + 1:o + m, op + 1:op + mp) &
                  + transpose(hop * real(PAR(sp) * ent(3, k), dp) * fd(oq, oz, spin)%a)
            end associate
          end do
        end do
        allocate(new(q, z)%e(dim))
        call sym_eigen(dim, h, new(q, z)%e)
        call move_alloc(h, new(q, z)%v)
        new(q, z)%n = dim
      end do
    end do
    ! f+ of the new site in the new eigenbasis: <r', s'| f+_new |r, s> = delta_rr' <s'|c+|s>
    do spin = 1, 2
      if (spin == 1) then
        ent = CUP
        dz = 1
      else
        ent = CDN
        dz = -1
      end if
      do q = 0, qm
        do z = -zm, zm
          if (allocated(nf(q, z, spin)%a)) deallocate(nf(q, z, spin)%a)
          qt = q + 1
          zt = z + dz
          if (new(q, z)%n == 0 .or. qt > qm .or. abs(zt) > zm) cycle
          if (new(qt, zt)%n == 0) cycle
          allocate(nf(q, z, spin)%a(new(qt, zt)%n, new(q, z)%n))
          nf(q, z, spin)%a = 0.0_dp
          do k = 1, 2
            ! c+ = transpose of c: element (s', s) of c becomes (s, s') of c+
            s = ent(1, k)
            sp = ent(2, k)
            if (new(q, z)%len(s) == 0 .or. new(qt, zt)%len(sp) == 0) cycle
            associate(o => new(q, z)%off(s), m => new(q, z)%len(s), op => new(qt, zt)%off(sp), mp => new(qt, zt)%len(sp))
              nf(q, z, spin)%a = nf(q, z, spin)%a + real(ent(3, k), dp) &
                  * matmul(transpose(new(qt, zt)%v(op + 1:op + mp, :)), new(q, z)%v(o + 1:o + m, :))
            end associate
          end do
        end do
      end do
    end do
  end subroutine add_site

  ! -- the iteration ---------------------------------------------------------------------------
  ! impurity = .true.: d, f_0 .. f_N; .false.: the free chain f_0 .. f_N. Per step n = 0 .. nmax:
  ! tchi(n) T chi of the chain from all states of H_n, nstates(n) its dimension, nkept(n) the states kept,
  ! elow(1:nlow, n) the lowest nlow energies of H_n (ground state 0; 0 where H_n has fewer).
  !
  ! Dynamics (the optional arguments, impurity chain only; HF-L3-8, 9): d+_up and n_d are carried as operators of
  ! the old sites, <r', s'| d+ |r, s> = delta_ss' (-1)^n(s) <r'|d+|r>, <r', s'| n_d |r, s> = delta_ss' <r'|n_d|r>;
  ! per step: ground(n) the size of the ground multiplet (E - E_0 <= DEGEN_TOL/2), nd(n) its <n_d>, wsum(1:4, n)
  ! weight and first moment of its particle and hole poles with E in [X_WINDOW, X_WINDOW L); om, wt: the poles
  ! patched from the steps of nmax's parity (as hf_nrg.spectral_poles).
  subroutine nrg_run(eps_d, u, gamma, lam, nmax, emax, cap, impurity, nlow, tchi, nstates, nkept, elow, &
                     ground, nd, wsum, om, wt)
    real(dp), intent(in) :: eps_d, u, gamma, lam, emax
    integer, intent(in) :: nmax, cap, nlow
    logical, intent(in) :: impurity
    real(dp), intent(out) :: tchi(0:nmax), elow(nlow, 0:nmax)
    integer, intent(out) :: nstates(0:nmax), nkept(0:nmax)
    integer, intent(out), optional :: ground(0:nmax)
    real(dp), intent(out), optional :: nd(0:nmax), wsum(4, 0:nmax)
    real(dp), allocatable, intent(out), optional :: om(:), wt(:)
    integer :: qm, zm, q, z, s, n, first, ntot, k, i, nk, spin, dz, firstuse
    type(blk_t), allocatable :: old(:, :), new(:, :)
    type(mat_t), allocatable :: fd(:, :, :), nf(:, :, :), dop(:, :), nop(:, :), dn(:, :), nn(:, :)
    real(dp), allocatable :: alle(:), allz(:), es(:)
    real(dp) :: hop, shift, ecut, w, zsum, s1, s2, e0(0:3)
    logical :: dyn
    dyn = present(ground) .and. impurity
    qm = 2 * (nmax + 3)
    zm = nmax + 3
    allocate(old(0:qm, -zm:zm), new(0:qm, -zm:zm), fd(0:qm, -zm:zm, 2), nf(0:qm, -zm:zm, 2))
    elow = 0.0_dp
    if (impurity) then
      e0 = [0.0_dp, eps_d, eps_d, 2.0_dp * eps_d + u] / lam
    else
      e0 = 0.0_dp
    end if
    do s = 0, 3
      old(SQ(s), SZ(s))%n = 1
      allocate(old(SQ(s), SZ(s))%e(1))
      old(SQ(s), SZ(s))%e(1) = e0(s)
    end do
    allocate(fd(0, 0, 1)%a(1, 1), fd(1, -1, 1)%a(1, 1), fd(0, 0, 2)%a(1, 1), fd(1, 1, 2)%a(1, 1))
    fd(0, 0, 1)%a = 1.0_dp        ! c+_up |0> = |up>
    fd(1, -1, 1)%a = 1.0_dp       ! c+_up |dn> = |updown>
    fd(0, 0, 2)%a = 1.0_dp        ! c+_dn |0> = |dn>
    fd(1, 1, 2)%a = -1.0_dp       ! c+_dn |up> = -|updown>
    allocate(dop(0:qm, -zm:zm), nop(0:qm, -zm:zm), dn(0:qm, -zm:zm), nn(0:qm, -zm:zm))
    if (dyn) then
      allocate(dop(0, 0)%a(1, 1), dop(1, -1)%a(1, 1))
      dop(0, 0)%a = 1.0_dp          ! d+_up on the impurity alone (= f+_-1,up)
      dop(1, -1)%a = 1.0_dp
      do s = 0, 3
        allocate(nop(SQ(s), SZ(s))%a(1, 1))
        nop(SQ(s), SZ(s))%a = real(SQ(s), dp)   ! n_d = Q of the impurity alone
      end do
      allocate(om(0), wt(0))
      firstuse = mod(nmax, 2)
    end if
    first = 0
    if (.not. impurity) then
      tchi(0) = 0.125_dp
      nstates(0) = 4
      nkept(0) = 4
      if (nlow >= 1) elow(1:min(nlow, 4), 0) = 0.0_dp
      first = 1
    end if
    do n = first, nmax
      if (impurity .and. n == 0) then
        hop = impurity_coupling(gamma)
      else
        hop = wilson_hopping(n - 1, lam)
      end if
      call add_site(qm, zm, old, fd, lam**(real(n - 1, dp) / 2.0_dp) * hop, sqrt(lam), new, nf)
      if (dyn) call transform_impurity(qm, zm, new, dop, nop, dn, nn)
      ntot = 0
      do q = 0, qm
        do z = -zm, zm
          ntot = ntot + new(q, z)%n
        end do
      end do
      allocate(alle(ntot), allz(ntot))
      i = 0
      do q = 0, qm
        do z = -zm, zm
          do k = 1, new(q, z)%n
            i = i + 1
            alle(i) = new(q, z)%e(k)
            allz(i) = real(z, dp) / 2.0_dp
          end do
        end do
      end do
      shift = minval(alle)
      zsum = 0.0_dp
      s1 = 0.0_dp
      s2 = 0.0_dp
      do i = 1, ntot
        w = exp(-BETA_BAR * (alle(i) - shift))
        zsum = zsum + w
        s1 = s1 + w * allz(i)
        s2 = s2 + w * allz(i) * allz(i)
      end do
      tchi(n) = s2 / zsum - (s1 / zsum)**2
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
      nstates(n) = ntot
      nkept(n) = k
      elow(1:min(nlow, ntot), n) = es(1:min(nlow, ntot))
      deallocate(alle, allz, es)
      if (dyn) call impurity_poles(qm, zm, new, dn, nn, shift, lam, n, nmax, firstuse, ground(n), nd(n), wsum(:, n), om, wt)
      do q = 0, qm
        do z = -zm, zm
          old(q, z)%n = 0
          if (allocated(old(q, z)%e)) deallocate(old(q, z)%e)
          if (new(q, z)%n == 0) cycle
          nk = count(new(q, z)%e - shift <= ecut + 0.5_dp * DEGEN_TOL)   ! margin: the cut lies in a gap >= DEGEN_TOL
          old(q, z)%n = nk
          if (nk > 0) then
            allocate(old(q, z)%e(nk))
            old(q, z)%e = new(q, z)%e(1:nk) - shift
          end if
        end do
      end do
      do spin = 1, 2
        dz = 1
        if (spin == 2) dz = -1
        do q = 0, qm
          do z = -zm, zm
            if (allocated(fd(q, z, spin)%a)) deallocate(fd(q, z, spin)%a)
            if (.not. allocated(nf(q, z, spin)%a)) cycle
            if (old(q, z)%n == 0 .or. old(q + 1, z + dz)%n == 0) cycle
            allocate(fd(q, z, spin)%a(old(q + 1, z + dz)%n, old(q, z)%n))
            fd(q, z, spin)%a = nf(q, z, spin)%a(1:old(q + 1, z + dz)%n, 1:old(q, z)%n)
          end do
        end do
      end do
      if (dyn) then
        do q = 0, qm
          do z = -zm, zm
            if (allocated(dop(q, z)%a)) deallocate(dop(q, z)%a)
            if (allocated(nop(q, z)%a)) deallocate(nop(q, z)%a)
            if (old(q, z)%n == 0) cycle
            allocate(nop(q, z)%a(old(q, z)%n, old(q, z)%n))
            nop(q, z)%a = nn(q, z)%a(1:old(q, z)%n, 1:old(q, z)%n)
            if (.not. allocated(dn(q, z)%a)) cycle
            if (old(q + 1, z + 1)%n == 0) cycle
            allocate(dop(q, z)%a(old(q + 1, z + 1)%n, old(q, z)%n))
            dop(q, z)%a = dn(q, z)%a(1:old(q + 1, z + 1)%n, 1:old(q, z)%n)
          end do
        end do
      end if
    end do
  end subroutine nrg_run

  ! d+_up (from (q, z) to (q + 1, z + 1)) and n_d of the old sites in the new eigenbasis (HF-L3-8).
  subroutine transform_impurity(qm, zm, new, dop, nop, dn, nn)
    integer, intent(in) :: qm, zm
    type(blk_t), intent(in) :: new(0:qm, -zm:zm)
    type(mat_t), intent(in) :: dop(0:qm, -zm:zm), nop(0:qm, -zm:zm)
    type(mat_t), intent(inout) :: dn(0:qm, -zm:zm), nn(0:qm, -zm:zm)
    integer :: q, z, s, oq, oz
    do q = 0, qm
      do z = -zm, zm
        if (allocated(dn(q, z)%a)) deallocate(dn(q, z)%a)
        if (allocated(nn(q, z)%a)) deallocate(nn(q, z)%a)
        if (new(q, z)%n == 0) cycle
        allocate(nn(q, z)%a(new(q, z)%n, new(q, z)%n))
        nn(q, z)%a = 0.0_dp
        do s = 0, 3
          if (new(q, z)%len(s) == 0) cycle
          oq = q - SQ(s)
          oz = z - SZ(s)
          associate(o => new(q, z)%off(s), m => new(q, z)%len(s))
            nn(q, z)%a = nn(q, z)%a + matmul(transpose(new(q, z)%v(o + 1:o + m, :)), &
                                              matmul(nop(oq, oz)%a, new(q, z)%v(o + 1:o + m, :)))
          end associate
        end do
        if (q + 1 > qm .or. z + 1 > zm) cycle
        if (new(q + 1, z + 1)%n == 0) cycle
        allocate(dn(q, z)%a(new(q + 1, z + 1)%n, new(q, z)%n))
        dn(q, z)%a = 0.0_dp
        do s = 0, 3
          if (new(q, z)%len(s) == 0 .or. new(q + 1, z + 1)%len(s) == 0) cycle
          oq = q - SQ(s)
          oz = z - SZ(s)
          if (.not. allocated(dop(oq, oz)%a)) cycle
          associate(o => new(q, z)%off(s), m => new(q, z)%len(s), &
                    op => new(q + 1, z + 1)%off(s), mp => new(q + 1, z + 1)%len(s))
            dn(q, z)%a = dn(q, z)%a + real(PAR(s), dp) * matmul(transpose(new(q + 1, z + 1)%v(op + 1:op + mp, :)), &
                                                                 matmul(dop(oq, oz)%a, new(q, z)%v(o + 1:o + m, :)))
          end associate
        end do
      end do
    end do
  end subroutine transform_impurity

  ! The ground multiplet of step n and its poles (HF-L3-9): window sums, and the poles patched in om, wt.
  subroutine impurity_poles(qm, zm, new, dn, nn, shift, lam, n, nmax, firstuse, ground, ndv, wsum, om, wt)
    integer, intent(in) :: qm, zm, n, nmax, firstuse
    type(blk_t), intent(in) :: new(0:qm, -zm:zm)
    type(mat_t), intent(in) :: dn(0:qm, -zm:zm), nn(0:qm, -zm:zm)
    real(dp), intent(in) :: shift, lam
    integer, intent(out) :: ground
    real(dp), intent(out) :: ndv, wsum(4)
    real(dp), allocatable, intent(inout) :: om(:), wt(:)
    real(dp), allocatable :: pe(:), pw(:), he(:), hw(:)
    integer :: q, z, k
    real(dp) :: lo, hi, scale
    logical :: use
    allocate(pe(0), pw(0), he(0), hw(0))
    ground = 0
    ndv = 0.0_dp
    do q = 0, qm
      do z = -zm, zm
        do k = 1, new(q, z)%n
          if (new(q, z)%e(k) - shift > 0.5_dp * DEGEN_TOL) cycle
          ground = ground + 1
          ndv = ndv + nn(q, z)%a(k, k)
          if (allocated(dn(q, z)%a)) then                               ! d+ |g>: into (q + 1, z + 1)
            pe = [pe, new(q + 1, z + 1)%e - shift]
            pw = [pw, dn(q, z)%a(:, k)**2]
          end if
          if (q >= 1 .and. z - 1 >= -zm) then
            if (allocated(dn(q - 1, z - 1)%a)) then                     ! d |g>: <r|d|g> = <g|d+|r>
              he = [he, new(q - 1, z - 1)%e - shift]
              hw = [hw, dn(q - 1, z - 1)%a(k, :)**2]
            end if
          end if
        end do
      end do
    end do
    ndv = ndv / ground
    pw = pw / ground
    hw = hw / ground
    wsum(1) = sum(pw, mask=(pe >= X_WINDOW .and. pe < X_WINDOW * lam))
    wsum(2) = sum(pw * pe, mask=(pe >= X_WINDOW .and. pe < X_WINDOW * lam))
    wsum(3) = sum(hw, mask=(he >= X_WINDOW .and. he < X_WINDOW * lam))
    wsum(4) = sum(hw * he, mask=(he >= X_WINDOW .and. he < X_WINDOW * lam))
    use = mod(nmax - n, 2) == 0
    if (.not. use) return
    lo = X_WINDOW
    hi = X_WINDOW * lam
    if (n == nmax) lo = 0.5_dp * DEGEN_TOL
    if (n == firstuse) hi = huge(1.0_dp)
    scale = lam**(-real(n - 1, dp) / 2.0_dp)
    om = [om, pack(pe, pe >= lo .and. pe < hi) * scale, -pack(he, he >= lo .and. he < hi) * scale]
    wt = [wt, pack(pw, pe >= lo .and. pe < hi), pack(hw, he >= lo .and. he < hi)]
  end subroutine impurity_poles

  ! A(omega) = sum_p w_p exp(-b^2/4) / (b |p| sqrt(pi)) exp(-(ln(omega/p)/b)^2) for omega p > 0 (HF-L3-9).
  pure real(dp) function broaden(omega, np, om, wt, b) result(a)
    real(dp), intent(in) :: omega, b
    integer, intent(in) :: np
    real(dp), intent(in) :: om(np), wt(np)
    integer :: i
    a = 0.0_dp
    do i = 1, np
      if (om(i) * omega <= 0.0_dp) cycle
      a = a + wt(i) * exp(-b * b / 4.0_dp) / (b * abs(om(i)) * sqrt(PI_)) * exp(-(log(omega / om(i)) / b)**2)
    end do
  end function broaden

  ! The broadened A averaged over one log-period (a factor L^2) around +-w0, divided by exp(-b^2/4).
  pure real(dp) function a_smoothed(np, om, wt, w0, lam, b) result(a)
    integer, intent(in) :: np
    real(dp), intent(in) :: om(np), wt(np), w0, lam, b
    integer, parameter :: NPTS = 120
    integer :: i
    real(dp) :: w
    a = 0.0_dp
    do i = 0, NPTS - 1
      w = w0 * exp(-log(lam) + real(i, dp) * (2.0_dp * log(lam) / real(NPTS, dp)))
      a = a + 0.5_dp * (broaden(w, np, om, wt, b) + broaden(-w, np, om, wt, b))
    end do
    a = a / real(NPTS, dp) * exp(b * b / 4.0_dp)
  end function a_smoothed

  ! T chi_imp(T_n) = T chi(impurity chain) - T chi(free chain), both truncated alike; t(n) = T_n.
  subroutine impurity_susceptibility(eps_d, u, gamma, lam, nmax, emax, cap, t, tchi_imp, nlow, elow, nstates, nkept)
    real(dp), intent(in) :: eps_d, u, gamma, lam, emax
    integer, intent(in) :: nmax, cap, nlow
    real(dp), intent(out) :: t(0:nmax), tchi_imp(0:nmax), elow(nlow, 0:nmax)
    integer, intent(out) :: nstates(0:nmax), nkept(0:nmax)
    real(dp) :: tf(0:nmax), ef(nlow, 0:nmax)
    integer :: nsf(0:nmax), nkf(0:nmax), n
    call nrg_run(eps_d, u, gamma, lam, nmax, emax, cap, .true., nlow, tchi_imp, nstates, nkept, elow)
    call nrg_run(0.0_dp, 0.0_dp, 0.0_dp, lam, nmax, emax, cap, .false., nlow, tf, nsf, nkf, ef)
    do n = 0, nmax
      t(n) = lam**(-real(n - 1, dp) / 2.0_dp) / BETA_BAR
      tchi_imp(n) = tchi_imp(n) - tf(n)
    end do
  end subroutine impurity_susceptibility

  ! the mean of consecutive steps at the geometric mean temperature (n = 1 .. nmax)
  subroutine averaged(nmax, t, tc, ta, ca)
    integer, intent(in) :: nmax
    real(dp), intent(in) :: t(0:nmax), tc(0:nmax)
    real(dp), intent(out) :: ta(nmax), ca(nmax)
    integer :: n
    do n = 1, nmax
      ta(n) = sqrt(t(n - 1) * t(n))
      ca(n) = (tc(n - 1) + tc(n)) / 2.0_dp
    end do
  end subroutine averaged

  ! Wilson's T_K: the last crossing of TK_LEVEL from low T upwards, linear in ln T; ok = .false. if none.
  subroutine kondo_temperature_wilson(nmax, t, tc, tk, ok)
    integer, intent(in) :: nmax
    real(dp), intent(in) :: t(0:nmax), tc(0:nmax)
    real(dp), intent(out) :: tk
    logical, intent(out) :: ok
    real(dp) :: ta(nmax), ca(nmax), x
    integer :: k
    call averaged(nmax, t, tc, ta, ca)
    ok = .false.
    tk = 0.0_dp
    do k = nmax, 2, -1
      if (ca(k) < TK_LEVEL .and. TK_LEVEL <= ca(k - 1)) then
        x = (ca(k - 1) - TK_LEVEL) / (ca(k - 1) - ca(k))
        tk = exp(log(ta(k - 1)) + x * (log(ta(k)) - log(ta(k - 1))))
        ok = .true.
        return
      end if
    end do
  end subroutine kondo_temperature_wilson

end module hf_nrg
