program test_properties
  !! Behavioural checks that do not need the Python reference.
  use precise
  use precise_kinds, only: dp
  implicit none
  type(estimator_holder), allocatable :: zoo(:), zoo2(:)
  class(online_cov), allocatable :: saved
  real(dp) :: x(120, 5)
  real(dp), allocatable :: c1(:, :), c2(:, :), p1(:, :)
  character(len=name_len) :: nm(n_estimators)
  integer :: i, t, nfail
  type(block_cov) :: blk

  nfail = 0
  call fill_data(x)
  nm = estimator_names()
  call all_estimators(zoo)
  call all_estimators(zoo2)
  do i = 1, n_estimators
    ! streaming one row at a time equals a batch fit
    do t = 1, size(x, 1)
      call zoo(i)%est%partial_fit(x(t, :))
    end do
    call zoo2(i)%est%fit(x)
    c1 = zoo(i)%est%covariance()
    c2 = zoo2(i)%est%covariance()
    call check(maxval(abs(c1 - c2)) == 0.0_dp, trim(nm(i))//': streaming == batch')
    call check(zoo(i)%est%name() == trim(nm(i)), trim(nm(i))//': name')
    call check(all(abs(c1 - transpose(c1)) <= 1.0e-12_dp * maxval(abs(c1))), &
               trim(nm(i))//': symmetric')
    ! a checkpoint is a copy: resuming it reproduces the uninterrupted stream
    call zoo(i)%est%fit(x(1:60, :))
    allocate (saved, source=zoo(i)%est)
    call saved%partial_fit(x(61:, :))
    c1 = saved%covariance()
    call check(maxval(abs(c1 - c2)) == 0.0_dp, trim(nm(i))//': checkpoint resume')
    deallocate (saved)
    call check(zoo2(i)%est%n_samples == size(x, 1), trim(nm(i))//': n_samples')
  end do

  ! block precision is the inverse of the block covariance
  blk%n_blocks = 2
  call blk%fit(x)
  c1 = blk%covariance()
  p1 = blk%precision()
  call check(maxval(abs(matmul(c1, p1) - eye5())) < 1.0e-10_dp, 'block precision')

  if (nfail > 0) then
    print '(i0,a)', nfail, ' property checks failed'
    error stop 1
  end if
  print '(a)', 'all property checks passed'

contains

  subroutine check(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      nfail = nfail + 1
      print '(a)', 'FAIL '//what
    end if
  end subroutine check

  pure function eye5() result(a)
    real(dp) :: a(5, 5)
    integer :: k
    a = 0.0_dp
    do k = 1, 5
      a(k, k) = 1.0_dp
    end do
  end function eye5

  pure subroutine fill_data(a)
    !! deterministic, correlated, non-degenerate data
    real(dp), intent(out) :: a(:, :)
    integer :: r, j
    do r = 1, size(a, 1)
      do j = 1, size(a, 2)
        a(r, j) = sin(0.37_dp * r * j + j) + 0.5_dp * cos(1.3_dp * r) + 0.1_dp * j * sin(2.1_dp * r)
      end do
    end do
  end subroutine fill_data

end program test_properties
