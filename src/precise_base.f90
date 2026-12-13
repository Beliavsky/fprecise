module precise_base
  !! The estimator contract: the abstract type online_cov.
  !!
  !! Fortran translation of precise/base.py, precise/_state.py and precise/_conventions.py
  !! (microprediction/precise, MIT licence).
  !!
  !! An extension of online_cov implements two hooks, update_state (fold in one observation)
  !! and name, and may override init_state, state_to_cov, state_to_mean and validate. Everything
  !! else is inherited:
  !!
  !!  * fitting: partial_fit(x) for one observation x(n_features) or a batch x(n_samples,
  !!    n_features), and fit(x) (reset, then fit a batch);
  !!  * fitted quantities: covariance(), correlation(), precision(), location(), n_samples,
  !!    n_features_in();
  !!  * scoring: score(x) (mean Gaussian log-likelihood) and mahalanobis(x).
  !!
  !! Hyperparameters are public components (sklearn's get_params / set_params). The whole
  !! estimator is a derived-type value, so a checkpoint is an assignment (saved = est, or
  !! allocate(saved, source=est) for a polymorphic object): the JSON get_state / set_state of the
  !! Python package is not needed.
  !!
  !! Errors that Python reports with ValueError stop the program with error stop, which
  !! Fortran 2018 allows in pure procedures, so the procedures stay pure.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precise_kinds, only: dp, fail
  use precise_linalg, only: to_symmetric, cov_to_corrcoef, try_invert, slogdet, zeros, zeros2, &
                            outer, pi
  implicit none
  private
  public :: online_cov, base_init, check_rate, ewa_burn_n, emp_step, ewa_step, &
            check_finite_rows

  type, abstract :: online_cov
    real(dp) :: r = 0.05_dp            !! weight of the most recent observation, in (0, 1]
    logical :: diff = .false.          !! estimate on first differences of the stream
    logical :: initialized = .false.   !! state exists (Python: _state is not None)
    integer :: n_dim = 0               !! number of variables
    integer :: n_samples = 0           !! observations folded in so far
    integer :: n_burn = 0              !! empirical burn-in length before exponential weighting
    logical :: have_prev = .false.     !! diff=.true.: a previous level is stored
    real(dp), allocatable :: prev_x(:) !! diff=.true.: the previous level
    real(dp), allocatable :: mean(:)   !! running mean (location)
    real(dp), allocatable :: cov(:, :) !! running covariance (or shape matrix)
  contains
    procedure :: uses_rate => base_uses_rate
    procedure :: validate => base_validate
    procedure :: init_state => base_init_state
    procedure(update_iface), deferred :: update_state
    procedure(name_iface), deferred :: name
    procedure :: state_to_cov => base_state_to_cov
    procedure :: state_to_mean => base_state_to_mean
    procedure :: partial_fit_one, partial_fit_rows
    generic :: partial_fit => partial_fit_one, partial_fit_rows
    procedure :: fit
    procedure :: reset
    procedure :: n_features_in
    procedure :: location
    procedure :: covariance
    procedure :: correlation
    procedure :: precision => base_precision
    procedure :: mahalanobis_rows, mahalanobis_one
    generic :: mahalanobis => mahalanobis_rows, mahalanobis_one
    procedure :: score
    procedure :: check_fitted
  end type online_cov

  abstract interface
    pure recursive subroutine update_iface(self, x)
      import :: online_cov, dp
      class(online_cov), intent(inout) :: self
      real(dp), intent(in) :: x(:)
    end subroutine update_iface
    pure recursive function name_iface(self) result(nm)
      import :: online_cov
      class(online_cov), intent(in) :: self
      character(len=:), allocatable :: nm
    end function name_iface
  end interface

contains

  !--------------------------------------------------------------- conventions
  pure recursive subroutine check_rate(owner, nm, value)
    !! Stop unless value is a finite number in (0, 1].
    character(len=*), intent(in) :: owner, nm
    real(dp), intent(in) :: value
    character(len=40) :: buf
    if (.not. (ieee_is_finite(value) .and. value > 0.0_dp .and. value <= 1.0_dp)) then
      write (buf, '(g0)') value
      call fail(owner//': '//nm//' must be a finite number in (0, 1], got '//trim(buf)//'.')
    end if
  end subroutine check_rate

  elemental integer function ewa_burn_n(r)
    !! Burn-in observations before switching from empirical to exponential: ~1/r in [5, 250].
    real(dp), intent(in) :: r
    ewa_burn_n = int(min(250.0_dp, max(5.0_dp, real(ceiling(1.0_dp / r), dp))))
  end function ewa_burn_n

  pure recursive subroutine emp_step(n_prev, mean, cov, x)
    !! One Welford step of the population covariance (divide by n), as numpy.cov(bias=True).
    integer, intent(in) :: n_prev
    real(dp), intent(inout) :: mean(:), cov(:, :)
    real(dp), intent(in) :: x(:)
    real(dp) :: delta_prev(size(x)), count
    count = real(n_prev + 1, dp)
    delta_prev = x - mean
    mean = mean + delta_prev / count
    cov = cov * (count - 1.0_dp) / count + outer(delta_prev, (x - mean) / count)
  end subroutine emp_step

  pure recursive subroutine ewa_step(n_prev, n_burn, r, mean, cov, x)
    !! Exponentially weighted covariance update (RiskMetrics-style), empirical during burn-in.
    integer, intent(in) :: n_prev, n_burn
    real(dp), intent(in) :: r
    real(dp), intent(inout) :: mean(:), cov(:, :)
    real(dp), intent(in) :: x(:)
    real(dp) :: delta(size(x))
    if (n_prev < n_burn) then
      call emp_step(n_prev, mean, cov, x)
      return
    end if
    delta = x - mean
    mean = (1.0_dp - r) * mean + r * x
    cov = (1.0_dp - r) * cov + r * outer(delta, delta)
  end subroutine ewa_step

  pure recursive subroutine check_finite_rows(owner, x)
    !! Stop before any state is touched if an observation is not finite.
    character(len=*), intent(in) :: owner
    real(dp), intent(in) :: x(:, :)
    integer :: loc(2)
    character(len=80) :: buf
    if (all(ieee_is_finite(x))) return
    loc = findloc(ieee_is_finite(x), .false.)
    write (buf, '(a,g0,a,i0,a,i0)') 'got ', x(loc(1), loc(2)), ' in row ', loc(1), &
      ', column ', loc(2)
    call fail(owner//': observations must be finite, '//trim(buf)//'. Nothing was updated.')
  end subroutine check_finite_rows

  !--------------------------------------------------------------- default hooks
  pure recursive logical function base_uses_rate(self)
    !! whether the estimator has a decay rate r to validate
    class(online_cov), intent(in) :: self
    base_uses_rate = .true.
  end function base_uses_rate

  pure recursive subroutine base_validate(self)
    !! Stop if a hyperparameter is outside its documented domain.
    class(online_cov), intent(in) :: self
    if (self%uses_rate()) call check_rate(self%name(), 'r', self%r)
  end subroutine base_validate

  pure recursive subroutine base_init(self, n_dim, alloc_cov)
    !! Shared initial state: zero mean and covariance, burn-in length from r.
    class(online_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    logical, intent(in), optional :: alloc_cov
    logical :: want_cov
    want_cov = .true.
    if (present(alloc_cov)) want_cov = alloc_cov
    self%n_dim = n_dim
    self%n_samples = 0
    self%mean = zeros(n_dim)
    if (want_cov) then
      self%cov = zeros2(n_dim, n_dim)
    else if (allocated(self%cov)) then
      deallocate (self%cov)
    end if
    self%n_burn = 0
    if (self%uses_rate()) self%n_burn = ewa_burn_n(self%r)
    self%initialized = .true.
  end subroutine base_init

  pure recursive subroutine base_init_state(self, n_dim)
    class(online_cov), intent(inout) :: self
    integer, intent(in) :: n_dim
    call base_init(self, n_dim)
  end subroutine base_init_state

  pure recursive function base_state_to_cov(self) result(c)
    class(online_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = self%cov
  end function base_state_to_cov

  pure recursive function base_state_to_mean(self) result(m)
    class(online_cov), intent(in) :: self
    real(dp), allocatable :: m(:)
    m = self%mean
  end function base_state_to_mean

  !--------------------------------------------------------------- fitting
  pure recursive subroutine partial_fit_one(self, x)
    !! Update the estimate with one observation x(n_features).
    class(online_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:)
    call partial_fit_rows(self, reshape(x, [1, size(x)]))
  end subroutine partial_fit_one

  pure recursive subroutine partial_fit_rows(self, x)
    !! Update the estimate with a batch of observations, one per row of x(n_samples, n_features).
    class(online_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:, :)
    real(dp) :: xi(size(x, 2))
    integer :: i, expected
    character(len=80) :: buf
    call self%validate()
    expected = -1
    if (self%initialized) then
      expected = self%n_dim
    else if (self%have_prev) then
      expected = size(self%prev_x)
    end if
    if (size(x, 1) > 0 .and. size(x, 2) == 0) &
      call fail(self%name()//': an observation needs at least one feature.')
    if (expected >= 0 .and. size(x, 2) /= expected) then
      write (buf, '(a,i0,a,i0)') ' has ', expected, ' features but got rows with ', size(x, 2)
      call fail(self%name()//trim(buf)//'. The positional estimators have a fixed dimension; '// &
        'use a keyed universe for a changing one.')
    end if
    call check_finite_rows(self%name(), x)
    do i = 1, size(x, 1)
      xi = x(i, :)
      if (self%diff) then
        if (.not. self%have_prev) then
          self%prev_x = xi
          self%have_prev = .true.
          cycle
        end if
        xi = x(i, :) - self%prev_x
        self%prev_x = x(i, :)
      end if
      if (.not. self%initialized) call self%init_state(size(xi))
      call self%update_state(xi)
    end do
  end subroutine partial_fit_rows

  pure recursive subroutine reset(self)
    !! Forget all data seen (hyperparameters are kept).
    class(online_cov), intent(inout) :: self
    self%initialized = .false.
    self%n_samples = 0
    self%n_dim = 0
    self%have_prev = .false.
  end subroutine reset

  pure recursive subroutine fit(self, x)
    !! Reset and fit on a batch x(n_samples, n_features) (sklearn drop-in).
    class(online_cov), intent(inout) :: self
    real(dp), intent(in) :: x(:, :)
    call self%reset()
    call self%partial_fit(x)
  end subroutine fit

  pure recursive subroutine check_fitted(self)
    class(online_cov), intent(in) :: self
    call self%validate()
    if (.not. self%initialized .or. self%n_samples < 1) &
      call fail(self%name()//' has not seen any observations yet; call partial_fit or fit first.')
  end subroutine check_fitted

  !--------------------------------------------------------------- fitted quantities
  pure recursive integer function n_features_in(self)
    !! dimension of the stream, or 0 before any data
    class(online_cov), intent(in) :: self
    n_features_in = 0
    if (self%initialized) then
      n_features_in = self%n_dim
    else if (self%have_prev) then
      n_features_in = size(self%prev_x)
    end if
  end function n_features_in

  pure recursive function location(self) result(m)
    !! running mean (Python: location_)
    class(online_cov), intent(in) :: self
    real(dp), allocatable :: m(:)
    call self%check_fitted()
    m = self%state_to_mean()
  end function location

  pure recursive function covariance(self) result(c)
    !! the covariance estimate (Python: covariance_)
    class(online_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    call self%check_fitted()
    c = to_symmetric(self%state_to_cov())
  end function covariance

  pure recursive function correlation(self) result(c)
    !! unit-diagonal correlation (Python: correlation_)
    class(online_cov), intent(in) :: self
    real(dp), allocatable :: c(:, :)
    c = cov_to_corrcoef(self%covariance())
  end function correlation

  pure recursive function base_precision(self) result(p)
    !! inverse covariance (Python: precision_)
    class(online_cov), intent(in) :: self
    real(dp), allocatable :: p(:, :)
    p = try_invert(self%covariance())
  end function base_precision

  !--------------------------------------------------------------- scoring
  pure recursive function modeled_rows(self, x) result(rows)
    !! Rows in the space the estimate describes: with diff, differences within the batch.
    class(online_cov), intent(in) :: self
    real(dp), intent(in) :: x(:, :)
    real(dp), allocatable :: rows(:, :)
    integer :: n
    call self%check_fitted()
    if (size(x, 2) /= self%n_dim) call fail(self%name()//': rows have the wrong number of features.')
    if (self%diff) then
      n = size(x, 1)
      if (n < 2) call fail(self%name()//' was fitted with diff=.true., so mahalanobis and '// &
        'score take levels and difference them within the batch; pass at least two rows.')
      rows = x(2:n, :) - x(1:n - 1, :)
    else
      rows = x
    end if
  end function modeled_rows

  pure recursive function maha(self, rows) result(d)
    class(online_cov), intent(in) :: self
    real(dp), intent(in) :: rows(:, :)
    real(dp) :: d(size(rows, 1))
    real(dp), allocatable :: prec(:, :), m(:)
    real(dp) :: c(size(rows, 2))
    integer :: i
    prec = self%precision()
    m = self%location()
    do i = 1, size(rows, 1)
      c = rows(i, :) - m
      d(i) = dot_product(c, matmul(prec, c))
    end do
  end function maha

  pure recursive function mahalanobis_rows(self, x) result(d)
    !! Squared Mahalanobis distance of each row of x from the location. With diff, x holds levels
    !! and the size(x,1)-1 differences within it are scored.
    class(online_cov), intent(in) :: self
    real(dp), intent(in) :: x(:, :)
    real(dp), allocatable :: d(:)
    d = maha(self, modeled_rows(self, x))
  end function mahalanobis_rows

  pure recursive real(dp) function mahalanobis_one(self, x) result(d)
    !! squared Mahalanobis distance of one observation (not for diff=.true.)
    class(online_cov), intent(in) :: self
    real(dp), intent(in) :: x(:)
    real(dp) :: dd(1)
    dd = maha(self, reshape(x, [1, size(x)]))
    d = dd(1)
  end function mahalanobis_one

  pure recursive real(dp) function score(self, x)
    !! Mean Gaussian log-likelihood of the rows of x under the fitted estimate.
    class(online_cov), intent(in) :: self
    real(dp), intent(in) :: x(:, :)
    real(dp), allocatable :: rows(:, :), quad(:)
    real(dp) :: sgn, logdet
    integer :: p
    rows = modeled_rows(self, x)
    call slogdet(self%precision(), sgn, logdet)
    p = size(rows, 2)
    quad = maha(self, rows)
    score = sum(0.5_dp * logdet - 0.5_dp * quad - 0.5_dp * p * log(2.0_dp * pi)) / size(quad)
  end function score

end module precise_base
