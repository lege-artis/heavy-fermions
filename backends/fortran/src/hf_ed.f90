! hf_ed.f90 -- heavy-fermions reference, level L0: exact diagonalisation of small
! fermionic clusters (Hubbard and Anderson models on a few sites), Fortran.
!
! The canonical numbers are those of the Python oracle shared/physics/hf_ed.py;
! this module reproduces them with its own arithmetic: the Fock-space Hamiltonian is
! built element by element and diagonalised by cyclic Jacobi rotations written out
! below, so that every step can be followed with a pencil.
!
! Model (shared/canonical-equations/hf-l0-two-site-models.md, HF-L0-1):
!   H = sum_{i /= j, s} h_ij c+_is c_js + sum_{i, s} eps_i n_is + sum_i U_i n_iu n_id
!
! Conventions (shared with the oracle and the Pascal backend):
!   * mode m = 2*(i-1) + s for site i = 1..L, spin s = 0 (up) or 1 (down); bit m of a
!     Fock state is the occupation of mode m;
!   * ordering sign of c_m and c+_m: (-1)**(number of occupied modes below m);
!   * a sector (N, 2Sz) lists its states in increasing bit-mask order;
!   * Green's function of mode 0 (site 1, spin up): addition poles E_n(N+1) - E_0,
!     removal poles E_0 - E_m(N-1), weights |<n|c+_0|0>|**2 and |<m|c_0|0>|**2;
!     poles closer than POLE_MERGE are merged, weights below POLE_DROP dropped.
!
! License: Apache-2.0. ASCII-only source (KB-039).

module hf_ed
  implicit none
  private

  integer,  parameter, public :: dp = kind(1.0d0)
  integer,  parameter, public :: MAX_SITE = 6
  real(dp), parameter, public :: POLE_MERGE = 1.0e-8_dp
  real(dp), parameter, public :: POLE_DROP  = 1.0e-10_dp

  type, public :: hf_model
    integer  :: nsite = 0
    real(dp) :: h(MAX_SITE, MAX_SITE) = 0.0_dp
    real(dp) :: eps(MAX_SITE) = 0.0_dp
    real(dp) :: u(MAX_SITE) = 0.0_dp
  end type hf_model

  type, public :: hf_sector
    integer :: nel = 0, twosz = 0, ndim = 0
    integer,  allocatable :: states(:)
    real(dp), allocatable :: energies(:)
    real(dp), allocatable :: vectors(:, :)   ! column k = eigenvector of energies(k)
  end type hf_sector

  public :: sector_states, hamiltonian, jacobi_eigen, diagonalise
  public :: ground_state, green_poles

contains

  ! -- Fock space -------------------------------------------------------------------

  ! Number of spin-up electrons: the occupied even modes.
  pure integer function nup_of(state)
    integer, intent(in) :: state
    integer :: m
    nup_of = 0
    do m = 0, 2 * MAX_SITE - 1, 2
      if (btest(state, m)) nup_of = nup_of + 1
    end do
  end function nup_of

  ! (-1)**(number of occupied modes below mode m)
  pure real(dp) function sign_below(state, m)
    integer, intent(in) :: state, m
    if (mod(popcnt(iand(state, ishft(1, m) - 1)), 2) == 1) then
      sign_below = -1.0_dp
    else
      sign_below = 1.0_dp
    end if
  end function sign_below

  ! The states of sector (nel, twosz) of an L-site cluster, increasing bit mask.
  subroutine sector_states(nsite, nel, twosz, states, ndim)
    integer, intent(in) :: nsite, nel, twosz
    integer, allocatable, intent(out) :: states(:)
    integer, intent(out) :: ndim
    integer :: s, nu, pass
    ndim = 0
    do pass = 1, 2
      if (pass == 2) allocate(states(ndim))
      ndim = 0
      do s = 0, ishft(1, 2 * nsite) - 1
        if (popcnt(s) /= nel) cycle
        nu = nup_of(s)
        if (nu - (nel - nu) /= twosz) cycle
        ndim = ndim + 1
        if (pass == 2) states(ndim) = s
      end do
    end do
  end subroutine sector_states

  ! Dense Hamiltonian of one sector, rows and columns in the order of `states`.
  subroutine hamiltonian(model, states, ndim, hmat)
    type(hf_model), intent(in) :: model
    integer, intent(in) :: ndim, states(ndim)
    real(dp), intent(out) :: hmat(ndim, ndim)
    integer, allocatable :: index(:)
    integer :: k, i, j, spin, s, s1, s2, mi, mj, nu, nd
    real(dp) :: diag, sg

    allocate(index(0:ishft(1, 2 * model%nsite) - 1))
    index = 0
    do k = 1, ndim
      index(states(k)) = k
    end do
    hmat = 0.0_dp
    do k = 1, ndim
      s = states(k)
      diag = 0.0_dp
      do i = 1, model%nsite
        nu = merge(1, 0, btest(s, 2 * (i - 1)))
        nd = merge(1, 0, btest(s, 2 * (i - 1) + 1))
        diag = diag + model%eps(i) * real(nu + nd, dp) + model%u(i) * real(nu * nd, dp)
      end do
      hmat(k, k) = diag
      do i = 1, model%nsite
        do j = 1, model%nsite
          if (i == j .or. model%h(i, j) == 0.0_dp) cycle
          do spin = 0, 1
            mj = 2 * (j - 1) + spin
            mi = 2 * (i - 1) + spin
            if (.not. btest(s, mj)) cycle             ! c_j annihilates nothing
            sg = sign_below(s, mj)
            s1 = ibclr(s, mj)
            if (btest(s1, mi)) cycle                  ! c+_i: mode already occupied
            sg = sg * sign_below(s1, mi)
            s2 = ibset(s1, mi)
            hmat(index(s2), k) = hmat(index(s2), k) + model%h(i, j) * sg
          end do
        end do
      end do
    end do
  end subroutine hamiltonian

  ! -- eigenvalues ---------------------------------------------------------------------

  ! Eigenvalues d (ascending) and eigenvectors (columns of v) of the real symmetric
  ! matrix a(n, n) by cyclic Jacobi rotations; the upper triangle of a is destroyed.
  !
  ! Reference: Press, Teukolsky, Vetterling & Flannery (1986), Numerical Recipes,
  !            S11.1, eqs. 11.1.8 (rotation angle, smaller root t), 11.1.14-11.1.18
  !            (updates written with tau = s/(1+c)); Rutishauser (1971), the threshold
  !            strategy of the first three sweeps and the accumulation of the
  !            diagonal increments.
  ! Convention: each rotation zeroes a(p,q); after the fourth sweep an off-diagonal
  !            element negligible against both diagonal elements is set to zero.
  ! Complexity: O(n**3) per sweep; quadratic convergence, typically 6-10 sweeps.
  subroutine jacobi_eigen(a, n, d, v, nsweep)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n, n)
    real(dp), intent(out) :: d(n), v(n, n)
    integer, intent(out) :: nsweep
    real(dp) :: b(n), z(n), off, tresh, g, h, theta, t, c, s, tau
    integer :: p, q, j, k

    v = 0.0_dp
    do p = 1, n
      v(p, p) = 1.0_dp
      d(p) = a(p, p)
    end do
    b = d
    z = 0.0_dp
    nsweep = 0
    do
      off = 0.0_dp
      do p = 1, n - 1
        do q = p + 1, n
          off = off + abs(a(p, q))
        end do
      end do
      if (off == 0.0_dp) exit
      nsweep = nsweep + 1
      if (nsweep > 100) error stop 'jacobi_eigen: no convergence in 100 sweeps'
      if (nsweep < 4) then
        tresh = 0.2_dp * off / real(n * n, dp)
      else
        tresh = 0.0_dp
      end if
      do p = 1, n - 1
        do q = p + 1, n
          g = 100.0_dp * abs(a(p, q))
          if (nsweep > 4 .and. abs(d(p)) + g == abs(d(p)) .and. abs(d(q)) + g == abs(d(q))) then
            a(p, q) = 0.0_dp
          else if (abs(a(p, q)) > tresh) then
            h = d(q) - d(p)
            if (abs(h) + g == abs(h)) then
              t = a(p, q) / h
            else
              theta = 0.5_dp * h / a(p, q)
              t = 1.0_dp / (abs(theta) + sqrt(1.0_dp + theta * theta))
              if (theta < 0.0_dp) t = -t
            end if
            c = 1.0_dp / sqrt(1.0_dp + t * t)
            s = t * c
            tau = s / (1.0_dp + c)
            h = t * a(p, q)
            z(p) = z(p) - h
            z(q) = z(q) + h
            d(p) = d(p) - h
            d(q) = d(q) + h
            a(p, q) = 0.0_dp
            do j = 1, p - 1
              call rotate(a(j, p), a(j, q))
            end do
            do j = p + 1, q - 1
              call rotate(a(p, j), a(j, q))
            end do
            do j = q + 1, n
              call rotate(a(p, j), a(q, j))
            end do
            do j = 1, n
              call rotate(v(j, p), v(j, q))
            end do
          end if
        end do
      end do
      b = b + z
      d = b
      z = 0.0_dp
    end do
    ! ascending order, eigenvectors along (selection sort)
    do p = 1, n - 1
      k = p
      do j = p + 1, n
        if (d(j) < d(k)) k = j
      end do
      if (k /= p) then
        call swap(d(p), d(k))
        do j = 1, n
          call swap(v(j, p), v(j, k))
        end do
      end if
    end do

  contains

    subroutine rotate(x, y)
      real(dp), intent(inout) :: x, y
      real(dp) :: gx, hy
      gx = x
      hy = y
      x = gx - s * (hy + gx * tau)
      y = hy + s * (gx - hy * tau)
    end subroutine rotate

    subroutine swap(x, y)
      real(dp), intent(inout) :: x, y
      real(dp) :: w
      w = x
      x = y
      y = w
    end subroutine swap

  end subroutine jacobi_eigen

  subroutine diagonalise(model, nel, twosz, sec)
    type(hf_model), intent(in) :: model
    integer, intent(in) :: nel, twosz
    type(hf_sector), intent(out) :: sec
    real(dp), allocatable :: hmat(:, :)
    integer :: nsweep
    sec%nel = nel
    sec%twosz = twosz
    if (nel < 0 .or. nel > 2 * model%nsite) then
      sec%ndim = 0
      allocate(sec%states(0), sec%energies(0), sec%vectors(0, 0))
      return
    end if
    call sector_states(model%nsite, nel, twosz, sec%states, sec%ndim)
    allocate(hmat(sec%ndim, sec%ndim), sec%energies(sec%ndim), sec%vectors(sec%ndim, sec%ndim))
    if (sec%ndim == 0) return
    call hamiltonian(model, sec%states, sec%ndim, hmat)
    call jacobi_eigen(hmat, sec%ndim, sec%energies, sec%vectors, nsweep)
  end subroutine diagonalise

  ! -- ground state and observables ------------------------------------------------------

  ! Ground state of sector (nel, twosz), which must be non-degenerate (gap > 1e-8):
  ! energy, gap, the whole sector spectrum, <n_iu n_id>, <Sz_i Sz_j>, and the
  ! Lehmann poles of the mode-0 Green's function. ok = .false. if degenerate or empty.
  subroutine ground_state(model, nel, twosz, e0, gap, spectrum, docc, szsz, poles, npole, ok)
    type(hf_model), intent(in) :: model
    integer, intent(in) :: nel, twosz
    real(dp), intent(out) :: e0, gap
    real(dp), allocatable, intent(out) :: spectrum(:), poles(:, :)
    real(dp), intent(out) :: docc(MAX_SITE), szsz(MAX_SITE, MAX_SITE)
    integer, intent(out) :: npole
    logical, intent(out) :: ok
    type(hf_sector) :: sec
    real(dp) :: p, szi, szj
    integer :: k, i, j, s

    docc = 0.0_dp
    szsz = 0.0_dp
    e0 = 0.0_dp
    gap = 0.0_dp
    npole = 0
    call diagonalise(model, nel, twosz, sec)
    ok = sec%ndim > 0
    if (.not. ok) return
    allocate(spectrum(sec%ndim))
    spectrum = sec%energies
    e0 = sec%energies(1)
    gap = huge(1.0_dp)
    if (sec%ndim > 1) gap = sec%energies(2) - sec%energies(1)
    ok = gap > 1.0e-8_dp
    if (.not. ok) return
    do k = 1, sec%ndim
      s = sec%states(k)
      p = sec%vectors(k, 1) ** 2
      do i = 1, model%nsite
        if (btest(s, 2 * (i - 1)) .and. btest(s, 2 * (i - 1) + 1)) docc(i) = docc(i) + p
        szi = 0.5_dp * real(merge(1, 0, btest(s, 2 * (i - 1))) - merge(1, 0, btest(s, 2 * (i - 1) + 1)), dp)
        do j = 1, model%nsite
          szj = 0.5_dp * real(merge(1, 0, btest(s, 2 * (j - 1))) - merge(1, 0, btest(s, 2 * (j - 1) + 1)), dp)
          szsz(i, j) = szsz(i, j) + p * szi * szj
        end do
      end do
    end do
    call green_poles(model, sec, poles, npole)
  end subroutine ground_state

  ! Lehmann poles (omega, weight) of the Green's function of mode 0 (site 1, spin up)
  ! from the ground state (column 1) of `sec`, ascending in omega, merged and dropped
  ! as described in the module header.
  subroutine green_poles(model, sec, poles, npole)
    type(hf_model), intent(in) :: model
    type(hf_sector), intent(in) :: sec
    real(dp), allocatable, intent(out) :: poles(:, :)
    integer, intent(out) :: npole
    type(hf_sector) :: tgt
    real(dp), allocatable :: raw(:, :), phi(:)
    integer, allocatable :: index(:)
    real(dp) :: amp, sg, e0, w(2)
    integer :: nraw, dn, k, n, s, s2, m, j

    e0 = sec%energies(1)
    allocate(raw(2, 2 * 4 ** model%nsite))
    nraw = 0
    allocate(index(0:ishft(1, 2 * model%nsite) - 1))
    do dn = 1, -1, -2
      call diagonalise(model, sec%nel + dn, sec%twosz + dn, tgt)
      if (tgt%ndim == 0) cycle
      index = 0
      do k = 1, tgt%ndim
        index(tgt%states(k)) = k
      end do
      if (allocated(phi)) deallocate(phi)
      allocate(phi(tgt%ndim))
      phi = 0.0_dp
      do k = 1, sec%ndim
        s = sec%states(k)
        if (dn == 1 .eqv. btest(s, 0)) cycle      ! c+_0 needs mode 0 empty, c_0 occupied
        sg = sign_below(s, 0)                     ! = +1 for mode 0; kept for the record
        if (dn == 1) then
          s2 = ibset(s, 0)
        else
          s2 = ibclr(s, 0)
        end if
        phi(index(s2)) = phi(index(s2)) + sg * sec%vectors(k, 1)
      end do
      do n = 1, tgt%ndim
        amp = 0.0_dp
        do m = 1, tgt%ndim
          amp = amp + tgt%vectors(m, n) * phi(m)
        end do
        nraw = nraw + 1
        if (dn == 1) then
          raw(1, nraw) = tgt%energies(n) - e0
        else
          raw(1, nraw) = e0 - tgt%energies(n)
        end if
        raw(2, nraw) = amp * amp
      end do
    end do
    ! sort by omega (insertion sort), merge, drop
    do k = 2, nraw
      w = raw(:, k)
      j = k - 1
      do while (j >= 1)
        if (raw(1, j) <= w(1)) exit
        raw(:, j + 1) = raw(:, j)
        j = j - 1
      end do
      raw(:, j + 1) = w
    end do
    allocate(poles(nraw, 2))
    npole = 0
    do k = 1, nraw
      if (npole > 0) then
        if (raw(1, k) - poles(npole, 1) < POLE_MERGE) then
          poles(npole, 2) = poles(npole, 2) + raw(2, k)
          cycle
        end if
      end if
      npole = npole + 1
      poles(npole, :) = raw(:, k)
    end do
    j = 0
    do k = 1, npole
      if (poles(k, 2) >= POLE_DROP) then
        j = j + 1
        poles(j, :) = poles(k, :)
      end if
    end do
    npole = j
  end subroutine green_poles

end module hf_ed
