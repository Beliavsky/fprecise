module precise_conditional
  !! Conditional covariance by composition: H = D R D with a per-series volatility model for D
  !! and any correlation estimator (run on one-step-ahead standardized residuals) for R.
  !!
  !! Fortran translation of precise/conditional.py (microprediction/precise, MIT licence).
  !! The volatility model is any estimator of this package used in 1-D (cloned per series). The
  !! Python adapter for microprediction/skaters callables (from_skater) has no Fortran
  !! counterpart; to plug in another univariate model, extend online_cov with it.
  use precise_kinds, only: dp
  use precise_linalg, only: outer
  use precise_base, only: online_cov, base_init
  use precise_estimators, only: ewa_cov
  implicit none
  private
  public :: conditional_cov, conditional_covariance

  type, extends(online_cov) :: conditional_cov
    class(online_cov), allocatable :: vol   !! prototype volatility model (default ewa_cov)
    class(online_cov), allocatable :: corr  !! prototype correlation estimator (default ewa_cov)
    class(online_cov), allocatable :: vol_models(:)
    class(online_cov), allocatable :: corr_model
    real(dp), allocatable :: var(:)
  contains
    procedure :: uses_rate => cond_uses_rate
    procedure :: init_state => cond_init
    procedure :: update_state => cond_update
    procedure :: state_to_cov => cond_to_cov
    procedure :: name => cond_name
  end type conditional_cov

contains

  pure recursive function conditional_covariance(vol, corr) result(est)
    !! Build a conditional_cov from prototype volatility and correlation estimators.
    class(online_cov), intent(in), optional :: vol, corr
    type(conditional_cov) :: est
    if (present(vol)) then
      allocate (est%vol, source=vol)
    else
      allocate (ewa_cov :: est%vol)
    end if
    if (present(corr)) then
      allocate (est%corr, source=corr)
    else
      allocate (ewa_cov :: est%corr)
    end if
  end function conditional_covariance

  pure recursive function cond_name(self) result(nm)
    class(conditional_cov), intent(in) :: self
    character(len=:), allocatable :: nm
    nm = 'ConditionalCovariance'
  end function cond_name

  pure recursive logical function cond_uses_rate(self)
    class(conditional_cov), intent(in) :: self
    cond_uses_rate = .false.
  end function cond_uses_rate

  pure recursive subroutine cond_init(self, n_dim)
    class(conditional_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    integer :: i
    call base_init(self, n_dim, alloc_cov=.false.)
    if (.not. allocated(self%vol)) allocate (ewa_cov :: self%vol)
    if (.not. allocated(self%corr)) allocate (ewa_cov :: self%corr)
    if (allocated(self%vol_models)) deallocate (self%vol_models)
    if (allocated(self%corr_model)) deallocate (self%corr_model)
    allocate (self%vol_models(n_dim), source=self%vol)
    do i = 1, n_dim
      call self%vol_models(i)%reset()
    end do
    allocate (self%corr_model, source=self%corr)
    call self%corr_model%reset()
    self%var = spread(1.0_dp, 1, n_dim)
  end subroutine cond_init

  pure recursive subroutine vol_forecast(model, m, v)
    !! one-step-ahead mean and variance of a 1-D volatility model
    class(online_cov), intent(in) :: model
    real(dp), intent(out) :: m, v
    real(dp), allocatable :: loc(:), c(:, :)
    if (model%n_samples > 0) then
      loc = model%location()
      c = model%covariance()
      m = loc(1)
      v = c(1, 1)
    else
      m = 0.0_dp
      v = 1.0_dp
    end if
    v = max(v, 1.0e-12_dp)
  end subroutine vol_forecast

  pure recursive subroutine cond_update(self, x)
    class(conditional_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: m(size(x)), v(size(x))
    integer :: i
    ! standardize by the forecast made before x was seen, then advance the volatility models
    do i = 1, size(x)
      call vol_forecast(self%vol_models(i), m(i), v(i))
    end do
    call self%corr_model%partial_fit((x - m) / sqrt(v))
    do i = 1, size(x)
      call self%vol_models(i)%partial_fit([x(i)])
      call vol_forecast(self%vol_models(i), self%mean(i), self%var(i))
    end do
    self%n_samples = self%n_samples + 1
  end subroutine cond_update

  pure recursive function cond_to_cov(self) result(c)
    class(conditional_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    real(dp), allocatable :: d(:)
    d = sqrt(max(self%var, 1.0e-12_dp))
    c = self%corr_model%correlation() * outer(d, d)
  end function cond_to_cov

end module precise_conditional
