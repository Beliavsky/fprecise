module precise_keyed
  !! Adapters that let any positional estimator consume observations keyed by name.
  !!
  !! Fortran translation of precise/keyed.py (microprediction/precise, MIT licence). A Python
  !! dict observation {"AAPL": 0.01, "MSFT": -0.02} becomes two arrays, keys(:) and values(:).
  !!
  !!  * fixed_universe: a fixed set of names; one wrapped estimator; missing names are imputed
  !!    ('ffill' last seen value, 'mean' running mean, or 'zero').
  !!  * dynamic_universe: names enter and leave; one wrapped estimator per distinct key-set, and a
  !!    matrix assembled per query from the longest-lived, least-stale universe holding each pair.
  !!
  !! Neither adds covariance math of its own. Keys are at most key_len characters.
  use precise_kinds, only: dp, fail
  use precise_linalg, only: cov_to_corrcoef, nearest_pos_def, to_symmetric
  use precise_base, only: online_cov
  use precise_estimators, only: ewa_cov
  implicit none
  private
  public :: key_len, fixed_universe, dynamic_universe, universe_t

  integer, parameter :: key_len = 32

  type :: fixed_universe
    character(len=key_len), allocatable :: keys(:)  !! the universe (from the first observation)
    character(len=8) :: impute = 'ffill'
    class(online_cov), allocatable :: est           !! wrapped estimator (default ewa_cov)
    real(dp), allocatable :: last(:)
    logical :: started = .false.
  contains
    procedure :: update => fixed_update
    procedure :: cov_array => fixed_cov_array
    procedure :: get_corr => fixed_get_corr
  end type fixed_universe

  type :: universe_t
    character(len=key_len), allocatable :: keys(:)
    integer :: staleness = 0, longevity = 0
    class(online_cov), allocatable :: est
  end type universe_t

  type :: dynamic_universe
    class(online_cov), allocatable :: proto  !! configured estimator cloned per universe
    integer :: max_universes = 10
    integer :: max_staleness = 50
    type(universe_t), allocatable :: states(:)
    character(len=key_len), allocatable :: last_keys(:)
  contains
    procedure :: update => dynamic_update
    procedure :: cov_array => dynamic_cov_array
    procedure :: get_corr => dynamic_get_corr
    procedure :: n_universes
  end type dynamic_universe

contains

  pure integer function key_pos(keys, k)
    !! 1-based position of k in keys, 0 if absent
    character(len=*), intent(in) :: keys(:), k
    integer :: i
    key_pos = 0
    do i = 1, size(keys)
      if (keys(i) == k) then
        key_pos = i
        return
      end if
    end do
  end function key_pos

  pure function unit_diag_corr(cov) result(c)
    real(dp), intent(in) :: cov(:, :)
    real(dp) :: c(size(cov, 1), size(cov, 1))
    integer :: i
    c = cov_to_corrcoef(cov)
    do i = 1, size(c, 1)
      c(i, i) = 1.0_dp
    end do
  end function unit_diag_corr

  !============================================================ fixed universe
  pure subroutine fixed_update(self, keys, values)
    !! fold in one keyed observation
    class(fixed_universe), intent(inout) :: self
    character(len=*), intent(in) :: keys(:)
    real(dp), intent(in) :: values(:)
    real(dp), allocatable :: y(:), loc(:)
    logical, allocatable :: seen(:)
    integer :: i, j, n
    if (size(keys) /= size(values)) call fail('fixed_universe: keys and values differ in size.')
    if (.not. allocated(self%keys)) self%keys = keys
    if (.not. allocated(self%est)) allocate (ewa_cov :: self%est)
    n = size(self%keys)
    if (.not. self%started) then
      self%last = spread(0.0_dp, 1, n)
      self%started = .true.
    end if
    allocate (y(n), seen(n))
    seen = .false.
    do i = 1, n
      j = key_pos(keys, self%keys(i))
      if (j > 0) then
        y(i) = values(j)
        seen(i) = .true.
      else if (trim(self%impute) == 'ffill') then
        y(i) = self%last(i)
      else if (trim(self%impute) == 'mean') then
        if (self%est%n_samples > 0) then
          loc = self%est%location()
          y(i) = loc(i)
        else
          y(i) = self%last(i)
        end if
      else
        y(i) = 0.0_dp
      end if
    end do
    call self%est%partial_fit(y)
    where (seen) self%last = y
  end subroutine fixed_update

  pure function fixed_cov_array(self, keys) result(c)
    !! covariance over keys (default: the whole universe, in its order)
    class(fixed_universe), intent(in) :: self
    character(len=*), intent(in), optional :: keys(:)
    real(dp), allocatable :: c(:, :)
    real(dp), allocatable :: full(:, :)
    integer, allocatable :: idx(:)
    integer :: i
    if (.not. self%started) call fail('fixed_universe: no observation has been seen yet.')
    full = self%est%covariance()
    if (.not. present(keys)) then
      c = full
      return
    end if
    allocate (idx(size(keys)))
    do i = 1, size(keys)
      idx(i) = key_pos(self%keys, keys(i))
      if (idx(i) == 0) call fail('fixed_universe: unknown key '//trim(keys(i))//'.')
    end do
    c = full(idx, idx)
  end function fixed_cov_array

  pure function fixed_get_corr(self, keys) result(c)
    class(fixed_universe), intent(in) :: self
    character(len=*), intent(in), optional :: keys(:)
    real(dp), allocatable :: c(:, :)
    c = unit_diag_corr(self%cov_array(keys))
  end function fixed_get_corr

  !============================================================ dynamic universe
  pure integer function n_universes(self)
    class(dynamic_universe), intent(in) :: self
    n_universes = 0
    if (allocated(self%states)) n_universes = size(self%states)
  end function n_universes

  pure logical function is_subset(a, b)
    !! every key of a is in b
    character(len=*), intent(in) :: a(:), b(:)
    integer :: i
    is_subset = .true.
    do i = 1, size(a)
      if (key_pos(b, a(i)) == 0) then
        is_subset = .false.
        return
      end if
    end do
  end function is_subset

  pure logical function same_set(a, b)
    character(len=*), intent(in) :: a(:), b(:)
    same_set = is_subset(a, b) .and. is_subset(b, a)
  end function same_set

  pure subroutine universe_update(u, keys, values)
    type(universe_t), intent(inout) :: u
    character(len=*), intent(in) :: keys(:)
    real(dp), intent(in) :: values(:)
    real(dp) :: y(size(u%keys))
    integer :: i
    do i = 1, size(u%keys)
      y(i) = values(key_pos(keys, u%keys(i)))
    end do
    call u%est%partial_fit(y)
    u%staleness = 0
    u%longevity = u%longevity + 1
  end subroutine universe_update

  pure subroutine drop_states(self, keep)
    class(dynamic_universe), intent(inout) :: self
    logical, intent(in) :: keep(:)
    type(universe_t), allocatable :: tmp(:)
    integer :: i, j
    allocate (tmp(count(keep)))
    j = 0
    do i = 1, size(self%states)
      if (keep(i)) then
        j = j + 1
        tmp(j) = self%states(i)
      end if
    end do
    call move_alloc(tmp, self%states)
  end subroutine drop_states

  pure subroutine dynamic_update(self, keys, values)
    !! fold in one keyed observation whose key-set may differ from earlier ones
    class(dynamic_universe), intent(inout) :: self
    character(len=*), intent(in) :: keys(:)
    real(dp), intent(in) :: values(:)
    type(universe_t), allocatable :: tmp(:)
    logical, allocatable :: keep(:)
    logical :: known
    integer :: i, n, victim
    if (size(keys) /= size(values)) call fail('dynamic_universe: keys and values differ in size.')
    if (.not. allocated(self%proto)) allocate (ewa_cov :: self%proto)
    if (.not. allocated(self%states)) allocate (self%states(0))
    self%last_keys = keys
    n = size(self%states)
    do i = 1, n
      if (is_subset(self%states(i)%keys, keys)) then
        call universe_update(self%states(i), keys, values)
      else
        self%states(i)%staleness = self%states(i)%staleness + 1
      end if
    end do
    keep = [(self%states(i)%staleness <= self%max_staleness, i=1, n)]
    if (.not. all(keep)) call drop_states(self, keep)
    known = .false.
    do i = 1, size(self%states)
      if (same_set(self%states(i)%keys, keys)) known = .true.
    end do
    if (known) return
    n = size(self%states)
    allocate (tmp(n + 1))
    do i = 1, n
      tmp(i) = self%states(i)
    end do
    tmp(n + 1)%keys = keys
    allocate (tmp(n + 1)%est, source=self%proto)
    call tmp(n + 1)%est%reset()
    call universe_update(tmp(n + 1), keys, values)
    call move_alloc(tmp, self%states)
    if (size(self%states) > self%max_universes) then
      ! evict the stalest, then the shortest-lived, then the oldest entry
      victim = 1
      do i = 2, size(self%states)
        if (self%states(i)%staleness > self%states(victim)%staleness .or. &
            (self%states(i)%staleness == self%states(victim)%staleness .and. &
             self%states(i)%longevity < self%states(victim)%longevity)) victim = i
      end do
      keep = [(i /= victim, i=1, size(self%states))]
      call drop_states(self, keep)
    end if
  end subroutine dynamic_update

  pure function dynamic_cov_array(self, keys) result(c)
    !! Covariance over keys (default: the keys of the last observation). Each pair is read from
    !! the longest-lived, least-stale universe holding both; pairs never seen together get the
    !! grand off-diagonal mean; the result is projected to the nearest positive-definite matrix.
    class(dynamic_universe), intent(in) :: self
    character(len=*), intent(in), optional :: keys(:)
    real(dp), allocatable :: c(:, :)
    character(len=key_len), allocatable :: ks(:)
    real(dp), allocatable :: covs(:, :, :)
    logical, allocatable :: have(:), known(:, :)
    integer, allocatable :: dims(:)
    real(dp) :: fill
    integer :: n, i, j, u, best, a, b, nu, nmax, nknown
    if (present(keys)) then
      ks = keys
    else
      if (.not. allocated(self%last_keys)) &
        call fail('dynamic_universe: no keys supplied and no observation seen yet.')
      ks = self%last_keys
    end if
    nu = self%n_universes()
    allocate (dims(nu), have(nu))
    nmax = 1
    do u = 1, nu
      dims(u) = size(self%states(u)%keys)
      nmax = max(nmax, dims(u))
    end do
    allocate (covs(nmax, nmax, nu))
    covs = 0.0_dp
    do u = 1, nu
      have(u) = self%states(u)%est%n_samples > 0
      if (have(u)) covs(1:dims(u), 1:dims(u), u) = self%states(u)%est%covariance()
    end do
    n = size(ks)
    allocate (c(n, n), known(n, n))
    c = 0.0_dp
    known = .false.
    do i = 1, n
      do j = i, n
        best = 0
        do u = 1, nu
          if (.not. have(u)) cycle
          if (key_pos(self%states(u)%keys, ks(i)) == 0) cycle
          if (key_pos(self%states(u)%keys, ks(j)) == 0) cycle
          if (best == 0) then
            best = u
          else if (self%states(u)%longevity > self%states(best)%longevity .or. &
                   (self%states(u)%longevity == self%states(best)%longevity .and. &
                    self%states(u)%staleness < self%states(best)%staleness)) then
            best = u
          end if
        end do
        if (best > 0) then
          a = key_pos(self%states(best)%keys, ks(i))
          b = key_pos(self%states(best)%keys, ks(j))
          c(i, j) = covs(a, b, best)
          c(j, i) = c(i, j)
          known(i, j) = .true.
          known(j, i) = .true.
        end if
      end do
    end do
    fill = 0.0_dp
    nknown = 0
    do j = 1, n
      do i = 1, n
        if (i /= j .and. known(i, j)) then
          fill = fill + c(i, j)
          nknown = nknown + 1
        end if
      end do
    end do
    if (nknown > 0) fill = fill / nknown
    where (.not. known) c = fill
    c = nearest_pos_def(to_symmetric(c))
  end function dynamic_cov_array

  pure function dynamic_get_corr(self, keys) result(c)
    class(dynamic_universe), intent(in) :: self
    character(len=*), intent(in), optional :: keys(:)
    real(dp), allocatable :: c(:, :)
    c = unit_diag_corr(self%cov_array(keys))
  end function dynamic_get_corr

end module precise_keyed
