program xkeyed
  !! Keyed observations whose universe of names changes over time (river-style), and a
  !! volatility x correlation composition.
  use precise
  use precise_kinds, only: dp
  use random_data, only: correlated_normal
  implicit none
  type(dynamic_universe) :: d
  type(conditional_cov) :: hc
  character(len=key_len) :: names(3) = [character(len=key_len) :: 'AAPL', 'MSFT', 'NVDA']
  real(dp) :: x(400, 3)
  real(dp), allocatable :: c(:, :)
  integer :: t, i

  call random_seed()
  call correlated_normal(0.5_dp, x)
  d%proto = ewa_cov(r=0.05_dp)  ! any configured estimator
  do t = 1, size(x, 1)
    if (t <= 200) then
      call d%update(names(1:2), x(t, 1:2))     ! AAPL, MSFT
    else
      call d%update(names(2:3), x(t, 2:3))     ! AAPL leaves, NVDA enters
    end if
  end do
  c = d%cov_array(names)
  print '(a,i0)', 'universes alive: ', d%n_universes()
  print '(a)', 'covariance over AAPL, MSFT, NVDA (AAPL-NVDA never seen together):'
  do i = 1, 3
    print '(a6,*(f9.4))', trim(names(i)), c(i, :)
  end do

  ! H = D R D with per-series EWA volatilities and a Ledoit-Wolf correlation
  hc = conditional_covariance(vol=ewa_cov(r=0.02_dp), corr=ledoit_wolf_cov(r=0.05_dp))
  call hc%fit(x)
  c = hc%covariance()
  print '(/,a)', 'ConditionalCovariance(vol=EWA, corr=Ledoit-Wolf):'
  do i = 1, 3
    print '(6x,*(f9.4))', c(i, :)
  end do
end program xkeyed
