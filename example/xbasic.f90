program xbasic
  !! Stream observations into an EWA covariance, one at a time, as in the precise README.
  use precise
  use precise_kinds, only: dp
  use random_data, only: correlated_normal
  implicit none
  type(ewa_cov) :: est
  real(dp) :: stream(500, 4)
  integer :: t, i

  call random_seed()
  call correlated_normal(0.6_dp, stream)
  est%r = 0.05_dp
  do t = 1, size(stream, 1)    ! one observation at a time; partial_fit also takes a 2-D batch
    call est%partial_fit(stream(t, :))
  end do

  print '(a,i0,a)', 'after ', est%n_samples, ' observations'
  call show('covariance', est%covariance())
  call show('correlation (true: 0.6**|i-j|)', est%correlation())
  call show('precision', est%precision())
  print '(a,*(f9.4))', 'location   ', est%location()
  call est%fit(stream)         ! sklearn-style batch drop-in
  print '(a,f9.4)', 'mean log-likelihood of the stream: ', est%score(stream)

contains

  subroutine show(title, a)
    character(len=*), intent(in) :: title
    real(dp), intent(in) :: a(:, :)
    print '(/,a)', title
    do i = 1, size(a, 1)
      print '(*(f9.4))', a(i, :)
    end do
  end subroutine show

end program xbasic
