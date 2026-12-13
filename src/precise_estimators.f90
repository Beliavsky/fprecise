module precise_estimators
  !! The established online covariance estimators.
  !!
  !! Fortran translation of empirical.py, diagonal.py, block_covariance.py, ewa.py, adaptive.py,
  !! ledoitwolf.py, oas.py, shrunk.py, partialmoments.py, huber.py, tyler.py, geodesic.py,
  !! dcc.py and factor.py from microprediction/precise (MIT licence).
  use precise_kinds, only: dp, fail
  use precise_linalg, only: outer, eye, diag_of, diag_mat, trace, to_symmetric, make_pos_def, &
                            nearest_pos_def, cov_to_corrcoef, try_invert, inverse, geodesic_step, &
                            block_slices, zeros, zeros2
  use precise_base, only: online_cov, base_init, check_rate, ewa_burn_n, emp_step, ewa_step
  implicit none
  private
  public :: empirical_cov, diagonal_cov, block_cov, ewa_cov, adaptive_ewa_cov, ledoit_wolf_cov, &
            oas_cov, shrunk_cov, partial_moments_cov, huber_cov, tyler_cov, geodesic_ewa_cov, &
            dcc_cov, factor_cov

  !> Running sample covariance over the whole history (Welford).
  type, extends(online_cov) :: empirical_cov
  contains
    procedure :: uses_rate => no_rate
    procedure :: update_state => empirical_update
    procedure :: name => empirical_name
  end type empirical_cov

  !> Recency-weighted variances only (independent variables); O(p) per step.
  type, extends(online_cov) :: diagonal_cov
    real(dp), allocatable :: var(:)
  contains
    procedure :: init_state => diagonal_init
    procedure :: update_state => diagonal_update
    procedure :: state_to_cov => diagonal_to_cov
    procedure :: name => diagonal_name
  end type diagonal_cov

  type :: block_t
    real(dp), allocatable :: cov(:, :)
  end type block_t

  !> Block-diagonal EWA covariance with O(p*b) state.
  type, extends(online_cov) :: block_cov
    integer :: n_blocks = 4
    integer, allocatable :: slices(:, :)
    type(block_t), allocatable :: blocks(:)
  contains
    procedure :: init_state => block_init
    procedure :: update_state => block_update
    procedure :: state_to_cov => block_to_cov
    procedure :: precision => block_precision
    procedure :: name => block_name
  end type block_cov

  !> Exponentially weighted (RiskMetrics-style) covariance. Also the parent of the estimators
  !> that only post-process an EWA covariance on read (OAS, Shrunk, Schur, ...).
  type, extends(online_cov) :: ewa_cov
  contains
    procedure :: update_state => ewa_update
    procedure :: name => ewa_name
  end type ewa_cov

  !> EWMA whose forgetting rate speeds up when observations are surprising.
  type, extends(online_cov) :: adaptive_ewa_cov
    real(dp) :: max_r = 0.5_dp
    real(dp) :: sbar = 1.0_dp
  contains
    procedure :: validate => adaptive_validate
    procedure :: init_state => adaptive_init
    procedure :: update_state => adaptive_update
    procedure :: name => adaptive_name
  end type adaptive_ewa_cov

  !> Online Ledoit-Wolf shrinkage towards a scaled identity.
  type, extends(online_cov) :: ledoit_wolf_cov
    real(dp) :: pi_bar = 0.0_dp
  contains
    procedure :: init_state => lw_init
    procedure :: update_state => lw_update
    procedure :: state_to_cov => lw_to_cov
    procedure :: name => lw_name
  end type ledoit_wolf_cov

  !> Online Oracle Approximating Shrinkage.
  type, extends(ewa_cov) :: oas_cov
  contains
    procedure :: state_to_cov => oas_to_cov
    procedure :: name => oas_name
  end type oas_cov

  !> Fixed-intensity shrinkage towards a constant-correlation or identity target.
  type, extends(ewa_cov) :: shrunk_cov
    real(dp) :: delta = 0.1_dp
    character(len=20) :: target = 'constant_correlation'  !! or 'identity'
  contains
    procedure :: validate => shrunk_validate
    procedure :: state_to_cov => shrunk_to_cov
    procedure :: name => shrunk_name
  end type shrunk_cov

  !> Exponentially weighted partial-moment (semi-)covariance.
  type, extends(online_cov) :: partial_moments_cov
    real(dp), allocatable :: quadrants(:, :, :)  !! (p, p, 4)
  contains
    procedure :: init_state => pm_init
    procedure :: update_state => pm_update
    procedure :: state_to_cov => pm_to_cov
    procedure :: name => pm_name
  end type partial_moments_cov

  !> Robust EWA covariance with Huber downweighting of outliers.
  type, extends(online_cov) :: huber_cov
    real(dp) :: c = 2.5_dp  !! Mahalanobis cutoff in standard deviations
  contains
    procedure :: update_state => huber_update
    procedure :: name => huber_name
  end type huber_cov

  !> Recursive Tyler M-estimator; covariance() is a robust correlation. cov holds the shape.
  type, extends(online_cov) :: tyler_cov
  contains
    procedure :: init_state => tyler_init
    procedure :: update_state => tyler_update
    procedure :: state_to_cov => tyler_to_cov
    procedure :: name => tyler_name
  end type tyler_cov

  !> Recency-weighted update along the affine-invariant SPD geodesic.
  type, extends(online_cov) :: geodesic_ewa_cov
  contains
    procedure :: update_state => geodesic_update
    procedure :: name => geodesic_name
  end type geodesic_ewa_cov

  !> Dynamic conditional correlation: EWMA volatilities times an EWMA correlation.
  type, extends(online_cov) :: dcc_cov
    real(dp) :: vol_r = -1.0_dp  !! decay of the volatilities; <= 0 means "same as r"
    real(dp), allocatable :: h(:), q(:, :)
  contains
    procedure :: validate => dcc_validate
    procedure :: init_state => dcc_init
    procedure :: update_state => dcc_update
    procedure :: state_to_cov => dcc_to_cov
    procedure :: name => dcc_name
  end type dcc_cov

  !> Online low-rank + diagonal (approximate factor) covariance via CCIPCA; O(p*k) per step.
  type, extends(online_cov) :: factor_cov
    integer :: k = 2
    integer :: k_eff = 0
    real(dp), allocatable :: var(:), v(:, :)  !! v(k, p): rows have norm == eigenvalue
  contains
    procedure :: init_state => factor_init
    procedure :: update_state => factor_update
    procedure :: state_to_cov => factor_to_cov
    procedure :: name => factor_name
  end type factor_cov

  real(dp), parameter :: outlier_cap = 10.0_dp  !! LedoitWolf winsorization of one draw
  real(dp), parameter :: adaptive_detect = 0.1_dp

contains

  pure logical function no_rate(self)
    class(empirical_cov), intent(in) :: self
    no_rate = .false.
  end function no_rate

  !============================================================ empirical
  pure function empirical_name(self) result(nm)
    class(empirical_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'EmpiricalCovariance'
  end function empirical_name

  pure subroutine empirical_update(self, x)
    class(empirical_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    call emp_step(self%n_samples, self%mean, self%cov, x)
    self%n_samples = self%n_samples + 1
  end subroutine empirical_update

  !============================================================ diagonal
  pure function diagonal_name(self) result(nm)
    class(diagonal_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'DiagonalCovariance'
  end function diagonal_name

  pure subroutine diagonal_init(self, n_dim)
    class(diagonal_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim, alloc_cov=.false.)
    self%var = zeros(n_dim)
  end subroutine diagonal_init

  pure subroutine diagonal_update(self, x)
    class(diagonal_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: dev(size(x))
    integer :: n
    n = self%n_samples + 1
    dev = x - self%mean
    if (n <= self%n_burn) then
      self%mean = self%mean + dev / n
      self%var = self%var + (dev * dev - self%var) / n
    else
      self%mean = (1.0_dp - self%r) * self%mean + self%r * x
      self%var = (1.0_dp - self%r) * self%var + self%r * dev * dev
    end if
    self%n_samples = n
  end subroutine diagonal_update

  pure function diagonal_to_cov(self) result(c)
    class(diagonal_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = diag_mat(self%var)
  end function diagonal_to_cov

  !============================================================ block
  pure function block_name(self) result(nm)
    class(block_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'BlockCovariance'
  end function block_name

  pure subroutine block_init(self, n_dim)
    class(block_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    integer :: b, sz
    call base_init(self, n_dim, alloc_cov=.false.)
    self%slices = block_slices(n_dim, self%n_blocks)
    if (allocated(self%blocks)) deallocate (self%blocks)
    allocate (self%blocks(size(self%slices, 2)))
    do b = 1, size(self%blocks)
      sz = self%slices(2, b) - self%slices(1, b) + 1
      self%blocks(b)%cov = zeros2(sz, sz)
    end do
  end subroutine block_init

  pure subroutine block_update(self, x)
    class(block_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    integer :: b, lo, hi
    do b = 1, size(self%blocks)
      lo = self%slices(1, b)
      hi = self%slices(2, b)
      call ewa_step(self%n_samples, self%n_burn, self%r, self%mean(lo:hi), &
                    self%blocks(b)%cov, x(lo:hi))
    end do
    self%n_samples = self%n_samples + 1
  end subroutine block_update

  pure function block_to_cov(self) result(c)
    class(block_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    integer :: b, lo, hi
    c = zeros2(self%n_dim, self%n_dim)
    do b = 1, size(self%blocks)
      lo = self%slices(1, b)
      hi = self%slices(2, b)
      c(lo:hi, lo:hi) = make_pos_def(to_symmetric(self%blocks(b)%cov))
    end do
  end function block_to_cov

  pure function block_precision(self) result(p)
    !! Block-wise inverse, O(p*b^2), never forming the dense p x p inverse.
    class(block_cov), intent(in) :: self
    real(dp), allocatable :: p(:, :), blk(:, :), binv(:, :)
    integer :: b, lo, hi
    logical :: ok
    call self%check_fitted()
    p = zeros2(self%n_dim, self%n_dim)
    do b = 1, size(self%blocks)
      lo = self%slices(1, b)
      hi = self%slices(2, b)
      blk = make_pos_def(to_symmetric(self%blocks(b)%cov))
      allocate (binv(hi - lo + 1, hi - lo + 1))
      call inverse(blk, binv, ok)
      if (.not. ok) binv = try_invert(blk)
      p(lo:hi, lo:hi) = binv
      deallocate (binv)
    end do
  end function block_precision

  !============================================================ ewa (shared update)
  pure function ewa_name(self) result(nm)
    class(ewa_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'EwaCovariance'
  end function ewa_name

  pure subroutine ewa_update(self, x)
    !! EWA update shared by every estimator that only post-processes an EWA covariance
    class(ewa_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    call ewa_step(self%n_samples, self%n_burn, self%r, self%mean, self%cov, x)
    self%n_samples = self%n_samples + 1
  end subroutine ewa_update

  !============================================================ adaptive
  pure function adaptive_name(self) result(nm)
    class(adaptive_ewa_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'AdaptiveEwaCovariance'
  end function adaptive_name

  pure subroutine adaptive_validate(self)
    class(adaptive_ewa_cov), intent(in) :: self
    call check_rate(self%name(), 'r', self%r)
    call check_rate(self%name(), 'max_r', self%max_r)
    if (self%max_r < self%r) call fail(self%name()// &
      ': max_r must be at least the baseline rate r; otherwise the baseline is never used.')
  end subroutine adaptive_validate

  pure subroutine adaptive_init(self, n_dim)
    class(adaptive_ewa_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim)
    self%sbar = 1.0_dp
  end subroutine adaptive_init

  pure subroutine adaptive_update(self, x)
    class(adaptive_ewa_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: dev(size(x)), maha2, ratio, r_eff
    integer :: p
    if (self%n_samples < self%n_burn) then
      call emp_step(self%n_samples, self%mean, self%cov, x)
      self%n_samples = self%n_samples + 1
      return
    end if
    p = self%n_dim
    dev = x - self%mean
    maha2 = dot_product(dev, matmul(try_invert(self%cov), dev))
    ratio = 1.0_dp
    if (p > 0) ratio = maha2 / p
    self%sbar = (1.0_dp - adaptive_detect) * self%sbar + adaptive_detect * ratio
    r_eff = min(max(self%r * self%sbar, self%r), self%max_r)
    self%mean = (1.0_dp - r_eff) * self%mean + r_eff * x
    self%cov = (1.0_dp - r_eff) * self%cov + r_eff * outer(dev, dev)
    self%n_samples = self%n_samples + 1
  end subroutine adaptive_update

  !============================================================ Ledoit-Wolf
  pure function lw_name(self) result(nm)
    class(ledoit_wolf_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'LedoitWolfCovariance'
  end function lw_name

  pure subroutine lw_init(self, n_dim)
    class(ledoit_wolf_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim)
    self%pi_bar = 0.0_dp
  end subroutine lw_init

  pure subroutine lw_update(self, x)
    class(ledoit_wolf_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: delta(size(x)), scatter(size(x), size(x)), q, r
    if (self%n_samples < self%n_burn) then
      call emp_step(self%n_samples, self%mean, self%cov, x)
      self%n_samples = self%n_samples + 1
      return
    end if
    r = self%r
    delta = x - self%mean
    scatter = outer(delta, delta)
    q = sum((scatter - self%cov)**2) / self%n_dim
    ! winsorize one draw's contribution so a fat tail cannot saturate the intensity
    if (self%pi_bar > 0.0_dp) q = min(q, outlier_cap * self%pi_bar)
    self%mean = (1.0_dp - r) * self%mean + r * x
    self%cov = (1.0_dp - r) * self%cov + r * scatter
    self%pi_bar = (1.0_dp - r) * self%pi_bar + r * q
    self%n_samples = self%n_samples + 1
  end subroutine lw_update

  pure function lw_to_cov(self) result(c)
    class(ledoit_wolf_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp) :: mu, d2, b2, intensity
    integer :: p
    p = self%n_dim
    c = self%cov
    mu = trace(c) / p
    d2 = sum((c - mu * eye(p))**2) / p
    if (d2 <= 0.0_dp .or. self%pi_bar <= 0.0_dp) return
    b2 = min(self%pi_bar * self%r, d2)  ! effective sample size of the EWA is ~ 1/r
    intensity = min(max(b2 / d2, 0.0_dp), 1.0_dp)
    c = (1.0_dp - intensity) * c + intensity * mu * eye(p)
  end function lw_to_cov

  !============================================================ OAS
  pure function oas_name(self) result(nm)
    class(oas_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'OASCovariance'
  end function oas_name

  pure function oas_to_cov(self) result(c)
    class(oas_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp) :: n, tr, tr2, mu, num, den, rho, p
    p = real(self%n_dim, dp)
    c = self%cov
    n = max(1.0_dp / self%r, 2.0_dp)
    tr = trace(c)
    tr2 = sum(c * transpose(c))  ! trace(S @ S)
    mu = tr / p
    num = (1.0_dp - 2.0_dp / p) * tr2 + tr * tr
    den = (n + 1.0_dp - 2.0_dp / p) * (tr2 - tr * tr / p)
    if (den <= 0.0_dp) then
      rho = 1.0_dp
    else
      rho = min(max(num / den, 0.0_dp), 1.0_dp)
    end if
    c = (1.0_dp - rho) * c + rho * mu * eye(self%n_dim)
  end function oas_to_cov

  !============================================================ shrunk
  pure function shrunk_name(self) result(nm)
    class(shrunk_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'ShrunkCovariance'
  end function shrunk_name

  pure subroutine shrunk_validate(self)
    class(shrunk_cov), intent(in) :: self
    call check_rate(self%name(), 'r', self%r)
    if (trim(self%target) /= 'constant_correlation' .and. trim(self%target) /= 'identity') &
      call fail(self%name()//": target must be 'constant_correlation' or 'identity'.")
    if (.not. (self%delta >= 0.0_dp .and. self%delta <= 1.0_dp)) &
      call fail(self%name()//': delta must be a number in [0, 1].')
  end subroutine shrunk_validate

  pure function shrunk_to_cov(self) result(c)
    class(shrunk_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp), allocatable :: tgt(:, :), d(:), corr(:, :)
    real(dp) :: rbar
    integer :: p, i
    p = self%n_dim
    c = self%cov
    if (trim(self%target) == 'identity') then
      tgt = (trace(c) / p) * eye(p)
    else
      d = sqrt(max(diag_of(c), 1.0e-12_dp))
      corr = c / outer(d, d)
      rbar = 0.0_dp
      if (p > 1) rbar = (sum(corr) - trace(corr)) / (p * (p - 1))
      tgt = rbar * outer(d, d)
      do i = 1, p
        tgt(i, i) = c(i, i)
      end do
    end if
    c = (1.0_dp - self%delta) * c + self%delta * tgt
  end function shrunk_to_cov

  !============================================================ partial moments
  pure function pm_name(self) result(nm)
    class(partial_moments_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'PartialMomentsCovariance'
  end function pm_name

  pure subroutine pm_init(self, n_dim)
    class(partial_moments_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim, alloc_cov=.false.)
    if (allocated(self%quadrants)) deallocate (self%quadrants)
    allocate (self%quadrants(n_dim, n_dim, 4))
    self%quadrants = 0.0_dp
  end subroutine pm_init

  pure subroutine pm_update(self, x)
    class(partial_moments_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    integer, parameter :: sign1(4) = [1, -1, 1, -1], sign2(4) = [1, 1, -1, -1]
    real(dp) :: centered(size(x)), leg1(size(x)), leg2(size(x)), scatter(size(x), size(x))
    integer :: count, q
    count = self%n_samples + 1
    centered = x - self%mean  ! centred on the mean before this observation
    if (count <= self%n_burn) then
      self%mean = self%mean + (x - self%mean) / count
    else
      self%mean = (1.0_dp - self%r) * self%mean + self%r * x
    end if
    do q = 1, 4
      leg1 = max(centered * sign1(q), 0.0_dp) * sign1(q)
      leg2 = max(centered * sign2(q), 0.0_dp) * sign2(q)
      scatter = outer(leg1, leg2)
      if (count <= self%n_burn) then
        self%quadrants(:, :, q) = self%quadrants(:, :, q) + &
                                  (scatter - self%quadrants(:, :, q)) / count
      else
        self%quadrants(:, :, q) = (1.0_dp - self%r) * self%quadrants(:, :, q) + self%r * scatter
      end if
    end do
    self%n_samples = count
  end subroutine pm_update

  pure function pm_to_cov(self) result(c)
    class(partial_moments_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = nearest_pos_def(to_symmetric(sum(self%quadrants, dim=3)))
  end function pm_to_cov

  !============================================================ Huber
  pure function huber_name(self) result(nm)
    class(huber_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'HuberCovariance'
  end function huber_name

  pure subroutine huber_update(self, x)
    class(huber_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: delta(size(x)), weighted(size(x)), maha2, threshold, w
    if (self%n_samples < self%n_burn) then
      call emp_step(self%n_samples, self%mean, self%cov, x)
      self%n_samples = self%n_samples + 1
      return
    end if
    delta = x - self%mean
    maha2 = dot_product(delta, matmul(try_invert(self%cov), delta))
    threshold = self%c**2 * self%n_dim
    w = 1.0_dp
    if (maha2 > threshold) w = sqrt(threshold / maha2)
    weighted = w * delta
    self%mean = self%mean + self%r * weighted
    self%cov = (1.0_dp - self%r) * self%cov + self%r * outer(weighted, weighted)
    self%n_samples = self%n_samples + 1
  end subroutine huber_update

  !============================================================ Tyler
  pure function tyler_name(self) result(nm)
    class(tyler_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'TylerCovariance'
  end function tyler_name

  pure subroutine tyler_init(self, n_dim)
    class(tyler_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim)
    self%cov = eye(n_dim)  ! shape matrix, normalized to trace == n_dim
  end subroutine tyler_init

  pure subroutine tyler_update(self, x)
    class(tyler_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: dev(size(x)), lr, q
    integer :: n, p
    p = self%n_dim
    n = self%n_samples + 1
    dev = x - self%mean
    if (n <= self%n_burn) then
      lr = 1.0_dp / n
      self%mean = self%mean + (x - self%mean) / n
    else
      lr = self%r
      self%mean = (1.0_dp - self%r) * self%mean + self%r * x
    end if
    q = max(dot_product(dev, matmul(try_invert(self%cov), dev)), 1.0e-12_dp)
    self%cov = (1.0_dp - lr) * self%cov + lr * p * outer(dev, dev) / q
    self%cov = p * self%cov / trace(self%cov)
    self%n_samples = n
  end subroutine tyler_update

  pure function tyler_to_cov(self) result(c)
    class(tyler_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = cov_to_corrcoef(self%cov)
  end function tyler_to_cov

  !============================================================ geodesic
  pure function geodesic_name(self) result(nm)
    class(geodesic_ewa_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'GeodesicEwaCovariance'
  end function geodesic_name

  pure subroutine geodesic_update(self, x)
    class(geodesic_ewa_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: delta(size(x))
    if (self%n_samples < self%n_burn) then
      call emp_step(self%n_samples, self%mean, self%cov, x)
      self%n_samples = self%n_samples + 1
      return
    end if
    delta = x - self%mean
    self%mean = (1.0_dp - self%r) * self%mean + self%r * x
    self%cov = geodesic_step(self%cov, outer(delta, delta), self%r)
    self%n_samples = self%n_samples + 1
  end subroutine geodesic_update

  !============================================================ DCC
  pure function dcc_name(self) result(nm)
    class(dcc_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'DCCCovariance'
  end function dcc_name

  pure real(dp) function dcc_vol_r(self)
    class(dcc_cov), intent(in) :: self
    dcc_vol_r = self%vol_r
    if (self%vol_r <= 0.0_dp) dcc_vol_r = self%r
  end function dcc_vol_r

  pure subroutine dcc_validate(self)
    class(dcc_cov), intent(in) :: self
    call check_rate(self%name(), 'r', self%r)
    if (self%vol_r > 0.0_dp) call check_rate(self%name(), 'vol_r', self%vol_r)
  end subroutine dcc_validate

  pure subroutine dcc_init(self, n_dim)
    class(dcc_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim, alloc_cov=.false.)
    self%h = spread(1.0_dp, 1, n_dim)  ! per-series variances
    self%q = eye(n_dim)                ! quasi-correlation
    self%n_burn = ewa_burn_n(min(self%r, dcc_vol_r(self)))
  end subroutine dcc_init

  pure subroutine dcc_update(self, x)
    class(dcc_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: dev(size(x)), eps(size(x)), r, rv
    integer :: n
    n = self%n_samples + 1
    r = self%r
    rv = dcc_vol_r(self)
    dev = x - self%mean
    if (n <= self%n_burn) then
      self%mean = self%mean + dev / n
      self%h = self%h + (dev * dev - self%h) / n
    else
      self%mean = (1.0_dp - rv) * self%mean + rv * x
      self%h = (1.0_dp - rv) * self%h + rv * dev * dev
    end if
    eps = dev / sqrt(max(self%h, 1.0e-12_dp))  ! standardized residual
    if (n <= self%n_burn) then
      self%q = self%q + (outer(eps, eps) - self%q) / n
    else
      self%q = (1.0_dp - r) * self%q + r * outer(eps, eps)
    end if
    self%n_samples = n
  end subroutine dcc_update

  pure function dcc_to_cov(self) result(c)
    class(dcc_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp), allocatable :: q_inv(:), d(:)
    q_inv = 1.0_dp / sqrt(max(diag_of(self%q), 1.0e-12_dp))
    d = sqrt(max(self%h, 1.0e-12_dp))
    c = self%q * outer(q_inv, q_inv) * outer(d, d)  ! H = D R D
  end function dcc_to_cov

  !============================================================ factor
  pure function factor_name(self) result(nm)
    class(factor_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'FactorCovariance'
  end function factor_name

  pure subroutine factor_init(self, n_dim)
    class(factor_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim, alloc_cov=.false.)
    self%k_eff = min(self%k, n_dim)
    self%var = zeros(n_dim)
    self%v = zeros2(self%k_eff, n_dim)
    self%n_burn = self%k_eff + 1
  end subroutine factor_init

  pure subroutine factor_update(self, x)
    class(factor_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: dev(size(x)), u(size(x)), vhat(size(x)), lr, nrm, proj
    integer :: n, j
    n = self%n_samples + 1
    dev = x - self%mean
    if (n <= self%n_burn) then
      lr = 1.0_dp / n
      self%mean = self%mean + (x - self%mean) / n
      self%var = self%var + (dev * dev - self%var) / n
    else
      lr = self%r
      self%mean = (1.0_dp - self%r) * self%mean + self%r * x
      self%var = (1.0_dp - self%r) * self%var + self%r * dev * dev
    end if
    u = dev
    do j = 1, self%k_eff
      nrm = norm2(self%v(j, :))
      if (nrm < 1.0e-12_dp) then
        self%v(j, :) = u  ! seed an empty component, one per early step
        exit
      end if
      vhat = self%v(j, :) / nrm
      proj = dot_product(u, vhat)
      self%v(j, :) = (1.0_dp - lr) * self%v(j, :) + lr * proj * u
      u = u - proj * vhat  ! deflate so the next component finds the next direction
    end do
    self%n_samples = n
  end subroutine factor_update

  pure function factor_to_cov(self) result(c)
    class(factor_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp) :: captured(self%n_dim), vj(self%n_dim), nrm
    integer :: j, i
    c = zeros2(self%n_dim, self%n_dim)
    captured = 0.0_dp
    do j = 1, self%k_eff
      vj = self%v(j, :)
      nrm = norm2(vj)
      if (nrm > 1.0e-12_dp) then
        c = c + outer(vj, vj) / nrm  ! lambda * vhat vhat^T since ||vj|| == lambda
        captured = captured + nrm * (vj / nrm)**2
      end if
    end do
    do i = 1, self%n_dim  ! idiosyncratic residual matches the tracked total variance
      c(i, i) = c(i, i) + max(self%var(i) - captured(i), 0.0_dp)
    end do
  end function factor_to_cov

end module precise_estimators
