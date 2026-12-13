module precise_nonlinear_shrinkage
  !! Online analytical nonlinear shrinkage of the covariance spectrum (Ledoit & Wolf 2020,
  !! "Analytical Nonlinear Shrinkage of Large-Dimensional Covariance Matrices", Annals of
  !! Statistics 48(5) 3043-3065; equation numbers refer to that paper).
  !!
  !! Fortran translation of precise/nonlinear_shrinkage.py (microprediction/precise, MIT).
  !! The accumulation is a plain online update; the spectral work happens on read, in
  !! state_to_cov. (The Python memoization of the shrunk matrix per state is dropped so that the
  !! read functions stay pure: each read decomposes once.)
  use precise_kinds, only: dp
  use precise_linalg, only: eigh, outer, zeros, zeros2, pi
  use precise_base, only: online_cov, base_init
  use precise_estimators, only: empirical_cov, ewa_cov
  implicit none
  private
  public :: nonlinear_shrinkage_cov, windowed_nonlinear_shrinkage_cov, &
            ewa_nonlinear_shrinkage_cov, nonlinear_shrinkage_spectrum, effective_sample_size, &
            shrink_spectrum

  real(dp), parameter :: sqrt5 = 2.23606797749978969640917366873127624_dp
  integer, parameter :: min_obs = 12  !! below this the kernel bandwidth is too wide
  real(dp), parameter :: trace_lo = 0.5_dp, trace_hi = 2.0_dp

  !> Nonlinear shrinkage over the expanding sample (empirical accumulation).
  type, extends(empirical_cov) :: nonlinear_shrinkage_cov
  contains
    procedure :: state_to_cov => ns_to_cov
    procedure :: name => ns_name
  end type nonlinear_shrinkage_cov

  !> Nonlinear shrinkage over a rolling window of the last `window` observations.
  type, extends(online_cov) :: windowed_nonlinear_shrinkage_cov
    integer :: window = 250
    integer :: w = 0, fill = 0, pos = 1
    real(dp), allocatable :: buf(:, :)  !! (w, p) ring buffer
    real(dp), allocatable :: s1(:), s2(:, :)
  contains
    procedure :: uses_rate => wns_uses_rate
    procedure :: init_state => wns_init
    procedure :: update_state => wns_update
    procedure :: state_to_mean => wns_to_mean
    procedure :: state_to_cov => wns_to_cov
    procedure :: name => wns_name
  end type windowed_nonlinear_shrinkage_cov

  !> Nonlinear shrinkage of an exponentially weighted covariance at n = (2-r)/r (approximate).
  type, extends(ewa_cov) :: ewa_nonlinear_shrinkage_cov
  contains
    procedure :: state_to_cov => ens_to_cov
    procedure :: name => ens_name
  end type ewa_nonlinear_shrinkage_cov

contains

  pure subroutine nonlinear_shrinkage_spectrum(lam, n, dtilde, ok)
    !! Map ascending sample eigenvalues lam, seen over n observations, to nonlinearly shrunk
    !! ones. ok is false when the analytical map is not usable. Eigenvalues below sqrt(eps) of
    !! the largest are treated as null and excluded from the density estimate.
    real(dp), intent(in) :: lam(:)
    integer, intent(in) :: n
    real(dp), intent(out) :: dtilde(:)
    logical, intent(out) :: ok
    real(dp), allocatable :: lt(:), hmat(:, :), x(:, :), hf(:, :), ftilde(:), hftilde(:)
    real(dp) :: h, tol, q, hftilde0, dtilde0
    integer :: p, k, i, j
    ok = .false.
    dtilde = 0.0_dp
    p = size(lam)
    if (n < min_obs .or. p == 0) return
    if (lam(p) <= 0.0_dp) return
    h = real(n, dp)**(-1.0_dp / 3.0_dp)  ! kernel bandwidth exponent, eq. (4.9)
    tol = lam(p) * max(p * epsilon(1.0_dp), sqrt(epsilon(1.0_dp)))
    k = min(count(lam > tol), n)
    if (k < 1) return
    lt = lam(p - k + 1:p)
    allocate (hmat(k, k), x(k, k), hf(k, k))
    do j = 1, k
      do i = 1, k
        hmat(i, j) = h * lt(j)
        x(i, j) = (lt(i) - lt(j)) / hmat(i, j)
      end do
    end do
    ! Epanechnikov kernel estimate of the sample spectral density, eq. (4.9)
    ftilde = (3.0_dp / 4.0_dp / sqrt5) * sum(max(1.0_dp - x**2 / 5.0_dp, 0.0_dp) / hmat, dim=2) / k
    ! its Hilbert transform, eq. (4.7); finite at |x| = sqrt(5) by continuity
    do j = 1, k
      do i = 1, k
        if (abs(abs(x(i, j)) - sqrt5) < 1.0e-12_dp) then
          hf(i, j) = (-3.0_dp / 10.0_dp / pi) * x(i, j)
        else
          hf(i, j) = (-3.0_dp / 10.0_dp / pi) * x(i, j) + (3.0_dp / 4.0_dp / sqrt5 / pi) * &
                     (1.0_dp - x(i, j)**2 / 5.0_dp) * log(abs((sqrt5 - x(i, j)) / (sqrt5 + x(i, j))))
        end if
      end do
    end do
    hftilde = sum(hf / hmat, dim=2) / k
    if (k >= p .or. n >= p) then
      ! shrink within the spanned subspace, eq. (4.3); null directions stay null
      q = real(k, dp) / n
      dtilde(p - k + 1:p) = lt / ((pi * q * lt * ftilde)**2 + (1.0_dp - q - pi * q * lt * hftilde)**2)
      ok = .true.
      return
    end if
    ! fewer observations than variables: eqs. (C.4), (C.5), (C.8) with p - k nulls
    if (sqrt5 * h >= 1.0_dp) return
    hftilde0 = (1.0_dp / pi) * (3.0_dp / 10.0_dp / h**2 + 3.0_dp / 4.0_dp / sqrt5 / h * &
               (1.0_dp - 1.0_dp / 5.0_dp / h**2) * log((1.0_dp + sqrt5 * h) / (1.0_dp - sqrt5 * h))) * &
               (sum(1.0_dp / lt) / k)
    dtilde0 = 1.0_dp / (pi * real(p - k, dp) / k * hftilde0)
    dtilde(1:p - k) = dtilde0
    dtilde(p - k + 1:p) = lt / (pi**2 * lt**2 * (ftilde**2 + hftilde**2))
    ok = .true.
  end subroutine nonlinear_shrinkage_spectrum

  pure function shrink_spectrum(cov, n) result(c)
    !! Nonlinearly shrink the spectrum of cov, seen over n (mean-adjusted) observations; returns
    !! cov unchanged if the map fails or moves the trace outside [0.5, 2] of the raw trace.
    real(dp), intent(in) :: cov(:, :)
    integer, intent(in) :: n
    real(dp) :: c(size(cov, 1), size(cov, 1))
    real(dp) :: lam(size(cov, 1)), q(size(cov, 1), size(cov, 1)), dt(size(cov, 1)), raw, shr
    logical :: ok
    integer :: j
    c = cov
    call eigh(0.5_dp * (cov + transpose(cov)), lam, q)
    call nonlinear_shrinkage_spectrum(lam, n, dt, ok)
    if (.not. ok) return
    if (any(dt /= dt) .or. any(abs(dt) > huge(1.0_dp)) .or. any(dt < 0.0_dp)) return
    raw = sum(lam)
    shr = sum(dt)
    if (raw > 0.0_dp .and. .not. (trace_lo * raw <= shr .and. shr <= trace_hi * raw)) return
    do j = 1, size(cov, 1)
      c(:, j) = matmul(q, dt * q(j, :))
    end do
  end function shrink_spectrum

  elemental real(dp) function effective_sample_size(r)
    !! (sum w)^2 / sum w^2 = (2-r)/r for normalized geometric weights
    real(dp), intent(in) :: r
    effective_sample_size = (2.0_dp - r) / r
  end function effective_sample_size

  !------------------------------------------------------------ expanding
  pure function ns_name(self) result(nm)
    class(nonlinear_shrinkage_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'NonlinearShrinkageCovariance'
  end function ns_name

  pure function ns_to_cov(self) result(c)
    class(nonlinear_shrinkage_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = shrink_spectrum(self%cov, self%n_samples - 1)
  end function ns_to_cov

  !------------------------------------------------------------ windowed
  pure function wns_name(self) result(nm)
    class(windowed_nonlinear_shrinkage_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'WindowedNonlinearShrinkageCovariance'
  end function wns_name

  pure logical function wns_uses_rate(self)
    class(windowed_nonlinear_shrinkage_cov), intent(in) :: self
    wns_uses_rate = .false.
  end function wns_uses_rate

  pure subroutine wns_init(self, n_dim)
    class(windowed_nonlinear_shrinkage_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim, alloc_cov=.false.)
    self%w = max(self%window, 2)
    self%fill = 0
    self%pos = 1
    self%buf = zeros2(self%w, n_dim)
    self%s1 = zeros(n_dim)
    self%s2 = zeros2(n_dim, n_dim)
  end subroutine wns_init

  pure subroutine wns_update(self, x)
    class(windowed_nonlinear_shrinkage_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: old(size(x))
    if (self%fill == self%w) then  ! evict the observation leaving the window
      old = self%buf(self%pos, :)
      self%s1 = self%s1 - old
      self%s2 = self%s2 - outer(old, old)
    else
      self%fill = self%fill + 1
    end if
    self%buf(self%pos, :) = x
    self%s1 = self%s1 + x
    self%s2 = self%s2 + outer(x, x)
    self%pos = mod(self%pos, self%w) + 1
    self%n_samples = self%n_samples + 1
    if (mod(self%n_samples, self%w) == 0) then
      ! recompute from the buffer once per window to cancel accumulated rounding error
      self%s1 = sum(self%buf(1:self%fill, :), dim=1)
      self%s2 = matmul(transpose(self%buf(1:self%fill, :)), self%buf(1:self%fill, :))
    end if
  end subroutine wns_update

  pure function wns_to_mean(self) result(m)
    class(windowed_nonlinear_shrinkage_cov), intent(in) :: self
    real(dp), allocatable :: m(:)
    m = self%s1 / max(self%fill, 1)
  end function wns_to_mean

  pure function wns_to_cov(self) result(c)
    class(windowed_nonlinear_shrinkage_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp), allocatable :: m(:)
    integer :: fill
    fill = max(self%fill, 1)
    m = self%s1 / fill
    c = shrink_spectrum(self%s2 / fill - outer(m, m), fill - 1)
  end function wns_to_cov

  !------------------------------------------------------------ exponentially weighted
  pure function ens_name(self) result(nm)
    class(ewa_nonlinear_shrinkage_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'EwaNonlinearShrinkageCovariance'
  end function ens_name

  pure function ens_to_cov(self) result(c)
    class(ewa_nonlinear_shrinkage_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp) :: n_eff
    n_eff = min(real(self%n_samples, dp), effective_sample_size(self%r))
    c = shrink_spectrum(self%cov, int(n_eff) - 1)
  end function ens_to_cov

end module precise_nonlinear_shrinkage
