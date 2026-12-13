module precise_kinds
  !! Kind parameters for fprecise.
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  private
  integer, parameter, public :: dp = real64
  public :: fail
contains
  pure subroutine fail(msg)
    !! Stop with an error message (Python: raise ValueError). error stop is allowed in pure
    !! procedures since Fortran 2018, so callers stay pure.
    character(len=*), intent(in) :: msg
    error stop msg
  end subroutine fail
end module precise_kinds
