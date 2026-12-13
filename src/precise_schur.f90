module precise_schur
  !! Experimental Schur-family estimators: damp the cross-block coupling of an EWA covariance.
  !!
  !! Fortran translation of schurcov.py, schur_ledoit_wolf.py and schur_conditional.py from
  !! microprediction/precise (MIT licence). These methods are new with that package: they have
  !! not been peer-reviewed or validated outside it.
  use precise_kinds, only: dp, fail
  use precise_linalg, only: outer, diag_of, diag_mat, eye, to_symmetric, make_pos_def, &
                            geodesic_step, cov_to_corrcoef, solve, block_slices, block_ids, &
                            cross_mask, zeros2
  use precise_base, only: online_cov, base_init, check_rate, emp_step
  use precise_estimators, only: ewa_cov
  implicit none
  private
  public :: schur_cov, schur_ledoit_wolf_cov, schur_conditional_cov

  !> EWA covariance whose cross-block entries are damped by a fixed gamma.
  type, extends(ewa_cov) :: schur_cov
    integer :: n_blocks = 4
    real(dp) :: gamma = 0.5_dp            !! 0 = block-diagonal, 1 = full covariance
    character(len=8) :: interpolation = 'linear'  !! or 'geodesic'
  contains
    procedure :: validate => schur_validate
    procedure :: state_to_cov => schur_to_cov
    procedure :: name => schur_name
  end type schur_cov

  !> Cross-block damping estimated as the Ledoit-Wolf reliability of the coupling.
  type, extends(online_cov) :: schur_ledoit_wolf_cov
    integer :: n_blocks = 4
    real(dp) :: pi_cross = 0.0_dp
  contains
    procedure :: init_state => slw_init
    procedure :: update_state => slw_update
    procedure :: state_to_cov => slw_to_cov
    procedure :: gamma_est => slw_gamma
    procedure :: name => slw_name
  end type schur_ledoit_wolf_cov

  !> Damped, ridge-regressed block conditionals reassembled into an SPD covariance.
  type, extends(ewa_cov) :: schur_conditional_cov
    integer :: n_blocks = 4
  contains
    procedure :: state_to_cov => sc_to_cov
    procedure :: gamma_est => sc_gamma
    procedure :: name => sc_name
  end type schur_conditional_cov

contains

  !============================================================ Schur (fixed gamma)
  pure function schur_name(self) result(nm)
    class(schur_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'SchurCovariance'
  end function schur_name

  pure subroutine schur_validate(self)
    class(schur_cov), intent(in) :: self
    call check_rate(self%name(), 'r', self%r)
    if (trim(self%interpolation) /= 'linear' .and. trim(self%interpolation) /= 'geodesic') &
      call fail(self%name()//": interpolation must be 'linear' or 'geodesic'.")
  end subroutine schur_validate

  pure function schur_to_cov(self) result(c)
    class(schur_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    logical :: cross(self%n_dim, self%n_dim)
    real(dp), allocatable :: bd(:, :)
    cross = cross_mask(self%n_dim, self%n_blocks)
    if (trim(self%interpolation) == 'geodesic') then
      bd = merge(0.0_dp, self%cov, cross)
      c = geodesic_step(make_pos_def(bd), make_pos_def(self%cov), self%gamma)
    else
      c = merge(self%gamma * self%cov, self%cov, cross)
      c = make_pos_def(to_symmetric(c))
    end if
  end function schur_to_cov

  !============================================================ Schur-Ledoit-Wolf
  pure function slw_name(self) result(nm)
    class(schur_ledoit_wolf_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'SchurLedoitWolfCovariance'
  end function slw_name

  pure subroutine slw_init(self, n_dim)
    class(schur_ledoit_wolf_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim)
    self%pi_cross = 0.0_dp
  end subroutine slw_init

  pure subroutine slw_update(self, x)
    class(schur_ledoit_wolf_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: delta(size(x)), scatter(size(x), size(x)), q, r
    logical :: cross(size(x), size(x))
    if (self%n_samples < self%n_burn) then
      call emp_step(self%n_samples, self%mean, self%cov, x)
      self%n_samples = self%n_samples + 1
      return
    end if
    r = self%r
    cross = cross_mask(self%n_dim, self%n_blocks)
    delta = x - self%mean
    scatter = outer(delta, delta)
    q = sum((scatter - self%cov)**2, mask=cross)  ! cross-block dispersion, this step
    self%mean = (1.0_dp - r) * self%mean + r * x
    self%cov = (1.0_dp - r) * self%cov + r * scatter
    self%pi_cross = (1.0_dp - r) * self%pi_cross + r * q
    self%n_samples = self%n_samples + 1
  end subroutine slw_update

  pure real(dp) function slw_gamma(self) result(gamma)
    !! data-estimated cross-block damping (Python: gamma_, set on reading covariance_)
    class(schur_ledoit_wolf_cov), intent(in) :: self
    logical :: cross(self%n_dim, self%n_dim)
    real(dp) :: m2, b2
    cross = cross_mask(self%n_dim, self%n_blocks)
    m2 = sum(self%cov**2, mask=cross)
    b2 = 0.5_dp * self%r * self%pi_cross  ! Var(s) = (r/2) E[q] for the stationary recursion
    gamma = 1.0_dp
    if (m2 > 0.0_dp) gamma = min(max(1.0_dp - b2 / m2, 0.0_dp), 1.0_dp)
  end function slw_gamma

  pure function slw_to_cov(self) result(c)
    class(schur_ledoit_wolf_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = merge(self%gamma_est() * self%cov, self%cov, cross_mask(self%n_dim, self%n_blocks))
    c = make_pos_def(to_symmetric(c))
  end function slw_to_cov

  !============================================================ Schur conditional
  pure function sc_name(self) result(nm)
    class(schur_conditional_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'SchurConditionalCovariance'
  end function sc_name

  pure real(dp) function sc_n_eff(self)
    !! empirical count during burn-in, the EWA window thereafter
    class(schur_conditional_cov), intent(in) :: self
    sc_n_eff = max(2.0_dp, min(real(self%n_samples, dp), (2.0_dp - self%r) / self%r))
  end function sc_n_eff

  pure real(dp) function gamma_star(rmat, n_blocks, n_eff)
    !! Gaussian (OAS-style) cross-block coupling reliability.
    real(dp), intent(in) :: rmat(:, :), n_eff
    integer, intent(in) :: n_blocks
    logical :: cross(size(rmat, 1), size(rmat, 1))
    real(dp) :: num, den
    cross = cross_mask(size(rmat, 1), n_blocks)
    if (.not. any(cross)) then
      gamma_star = 1.0_dp
      return
    end if
    num = sum(max(rmat**2 - (1.0_dp + rmat**2) / n_eff, 0.0_dp), mask=cross)
    den = sum(rmat**2, mask=cross)
    gamma_star = 0.0_dp
    if (den > 0.0_dp) gamma_star = min(max(num / den, 0.0_dp), 1.0_dp)
  end function gamma_star

  pure real(dp) function sc_gamma(self) result(gamma)
    !! data-estimated cross-block damping (Python: gamma_)
    class(schur_conditional_cov), intent(in) :: self
    gamma = gamma_star(cov_to_corrcoef(self%cov), self%n_blocks, sc_n_eff(self))
  end function sc_gamma

  pure function sc_to_cov(self) result(c)
    class(schur_conditional_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp), allocatable :: rmat(:, :), rg(:, :), rcc(:, :), rcc_reg(:, :), rck(:, :), rkk(:, :)
    real(dp), allocatable :: b(:, :), s(:, :), bg(:, :), sg(:, :), rprev(:, :), d(:)
    integer, allocatable :: sl(:, :)
    real(dp) :: n_eff, gamma, ridge
    integer :: p, k, ak, bk, pb
    p = self%n_dim
    sl = block_slices(p, self%n_blocks)
    d = sqrt(max(diag_of(self%cov), 1.0e-12_dp))
    rmat = cov_to_corrcoef(self%cov)
    n_eff = sc_n_eff(self)
    gamma = gamma_star(rmat, self%n_blocks, n_eff)
    rg = zeros2(p, p)
    rg(sl(1, 1):sl(2, 1), sl(1, 1):sl(2, 1)) = rmat(sl(1, 1):sl(2, 1), sl(1, 1):sl(2, 1))
    do k = 2, size(sl, 2)
      ak = sl(1, k)
      bk = sl(2, k)
      pb = ak - 1  ! condition on all previous variables 1..pb
      rcc = rmat(1:pb, 1:pb)
      ridge = min(max(real(pb, dp) / n_eff, 0.0_dp), 0.9_dp)
      rcc_reg = (1.0_dp - ridge) * rcc + ridge * diag_mat(diag_of(rcc))
      rck = rmat(1:pb, ak:bk)
      rkk = rmat(ak:bk, ak:bk)
      b = solve(rcc_reg + 1.0e-10_dp * eye(pb), rck)  ! robust (ridge) hedge
      s = make_pos_def(to_symmetric(rkk - matmul(transpose(rck), b)))
      bg = gamma * b
      sg = (1.0_dp - gamma) * rkk + gamma * s
      rprev = rg(1:pb, 1:pb)
      rg(ak:bk, 1:pb) = matmul(transpose(bg), rprev)
      rg(1:pb, ak:bk) = transpose(rg(ak:bk, 1:pb))
      rg(ak:bk, ak:bk) = sg + matmul(transpose(bg), matmul(rprev, bg))
    end do
    rg = make_pos_def(to_symmetric(rg))
    c = rg * outer(d, d)
  end function sc_to_cov

end module precise_schur
