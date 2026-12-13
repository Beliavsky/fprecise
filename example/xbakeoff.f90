program xbakeoff
  !! Fit every registered estimator on the same stream and judge each estimate with every
  !! assessor (higher is better), then ask the recommender which estimators to try.
  use precise
  use precise_kinds, only: dp
  use random_data, only: correlated_normal
  implicit none
  integer, parameter :: n_train = 150, n_test = 100, p = 12
  real(dp) :: train(n_train, p), test(n_test, p), true_cov(p, p)
  type(estimator_holder), allocatable :: zoo(:)
  character(len=name_len) :: nm(n_estimators)
  character(len=name_len), allocatable :: best(:)
  character(len=24) :: an(n_assessors)
  real(dp), allocatable :: cov(:, :)
  real(dp) :: scores(n_assessors)
  integer :: i, j
  real(dp), parameter :: rho = 0.7_dp

  call random_seed()
  call correlated_normal(rho, train)
  call correlated_normal(rho, test)
  do j = 1, p
    do i = 1, p
      true_cov(i, j) = rho**abs(i - j)
    end do
  end do

  nm = estimator_names()
  an = assessor_names()
  call all_estimators(zoo)
  print '(a,i0,a,i0,a,i0,a)', 'p = ', p, ', ', n_train, ' training and ', n_test, ' test rows'
  print '(a38,*(a12))', 'estimator', (an(j)(1:min(11, len_trim(an(j)))), j=1, n_assessors)
  do i = 1, n_estimators
    call zoo(i)%est%fit(train)
    cov = zoo(i)%est%covariance()
    do j = 1, n_assessors
      scores(j) = assess(an(j), cov, test, true_cov)
    end do
    print '(a38,*(f12.3))', trim(nm(i)), scores
  end do

  best = suggest(train, top=3)
  print '(/,a)', 'suggest(train) recommends:'
  do i = 1, size(best)
    print '(2x,a)', trim(best(i))
  end do
end program xbakeoff
