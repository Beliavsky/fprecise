module random_data
  !! Simulated data for the examples.
  use precise_kinds, only: dp
  implicit none
  private
  public :: random_normal, correlated_normal

contains

  subroutine random_normal(z)
    !! fill z with standard normal deviates (Box-Muller)
    real(dp), intent(out) :: z(:)
    real(dp) :: u1(size(z)), u2(size(z))
    call random_number(u1)
    call random_number(u2)
    u1 = max(u1, tiny(1.0_dp))
    z = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * acos(-1.0_dp) * u2)
  end subroutine random_normal

  subroutine correlated_normal(rho, x)
    !! rows of x: draws from N(0, R) with R(i,j) = rho**|i-j| (an AR(1) correlation)
    real(dp), intent(in) :: rho
    real(dp), intent(out) :: x(:, :)
    real(dp) :: z(size(x, 1))
    integer :: j
    call random_normal(x(:, 1))
    do j = 2, size(x, 2)
      call random_normal(z)
      x(:, j) = rho * x(:, j - 1) + sqrt(1.0_dp - rho**2) * z
    end do
  end subroutine correlated_normal

end module random_data
