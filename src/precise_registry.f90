module precise_registry
  !! Registry of the online covariance estimators, in the order of precise/registry.py.
  !! Fortran translation of precise/registry.py (microprediction/precise, MIT licence).
  use precise_kinds, only: fail
  use precise_base, only: online_cov
  use precise_estimators, only: empirical_cov, diagonal_cov, block_cov, ewa_cov, &
                                adaptive_ewa_cov, ledoit_wolf_cov, oas_cov, shrunk_cov, &
                                partial_moments_cov, huber_cov, tyler_cov, geodesic_ewa_cov, &
                                dcc_cov, factor_cov
  use precise_nonlinear_shrinkage, only: nonlinear_shrinkage_cov, &
                                         windowed_nonlinear_shrinkage_cov, &
                                         ewa_nonlinear_shrinkage_cov
  use precise_schur, only: schur_cov, schur_ledoit_wolf_cov, schur_conditional_cov
  implicit none
  private
  public :: name_len, n_estimators, estimator_names, new_estimator, estimator_holder, &
            all_estimators, estimator_index

  integer, parameter :: name_len = 40
  integer, parameter :: n_estimators = 20

  character(len=name_len), parameter :: names(n_estimators) = [character(len=name_len) :: &
    'EmpiricalCovariance', 'DiagonalCovariance', 'BlockCovariance', 'EwaCovariance', &
    'AdaptiveEwaCovariance', 'LedoitWolfCovariance', 'OASCovariance', 'ShrunkCovariance', &
    'NonlinearShrinkageCovariance', 'WindowedNonlinearShrinkageCovariance', &
    'EwaNonlinearShrinkageCovariance', 'SchurCovariance', 'SchurConditionalCovariance', &
    'SchurLedoitWolfCovariance', 'PartialMomentsCovariance', 'HuberCovariance', &
    'TylerCovariance', 'GeodesicEwaCovariance', 'DCCCovariance', 'FactorCovariance']

  !> holder so that estimators of different types can share an array
  type :: estimator_holder
    class(online_cov), allocatable :: est
  end type estimator_holder

contains

  pure function estimator_names() result(nm)
    !! class names of the registered estimators, in registry order
    character(len=name_len) :: nm(n_estimators)
    nm = names
  end function estimator_names

  pure integer function estimator_index(name)
    !! position of name in the registry, 0 if unknown
    character(len=*), intent(in) :: name
    integer :: i
    estimator_index = 0
    do i = 1, n_estimators
      if (trim(names(i)) == trim(name)) then
        estimator_index = i
        return
      end if
    end do
  end function estimator_index

  subroutine new_estimator(name, est)
    !! Allocate est as a new estimator, with default hyperparameters, of the class called name.
    !! (A subroutine rather than a function: with gfortran, copying a polymorphic function
    !! result can read uninitialized allocatable components. Not pure, because a pure
    !! procedure may not have a polymorphic allocatable intent(out) argument.)
    character(len=*), intent(in) :: name
    class(online_cov), allocatable, intent(out) :: est
    select case (trim(name))
    case ('EmpiricalCovariance'); allocate (empirical_cov :: est)
    case ('DiagonalCovariance'); allocate (diagonal_cov :: est)
    case ('BlockCovariance'); allocate (block_cov :: est)
    case ('EwaCovariance'); allocate (ewa_cov :: est)
    case ('AdaptiveEwaCovariance'); allocate (adaptive_ewa_cov :: est)
    case ('LedoitWolfCovariance'); allocate (ledoit_wolf_cov :: est)
    case ('OASCovariance'); allocate (oas_cov :: est)
    case ('ShrunkCovariance'); allocate (shrunk_cov :: est)
    case ('NonlinearShrinkageCovariance'); allocate (nonlinear_shrinkage_cov :: est)
    case ('WindowedNonlinearShrinkageCovariance'); allocate (windowed_nonlinear_shrinkage_cov :: est)
    case ('EwaNonlinearShrinkageCovariance'); allocate (ewa_nonlinear_shrinkage_cov :: est)
    case ('SchurCovariance'); allocate (schur_cov :: est)
    case ('SchurConditionalCovariance'); allocate (schur_conditional_cov :: est)
    case ('SchurLedoitWolfCovariance'); allocate (schur_ledoit_wolf_cov :: est)
    case ('PartialMomentsCovariance'); allocate (partial_moments_cov :: est)
    case ('HuberCovariance'); allocate (huber_cov :: est)
    case ('TylerCovariance'); allocate (tyler_cov :: est)
    case ('GeodesicEwaCovariance'); allocate (geodesic_ewa_cov :: est)
    case ('DCCCovariance'); allocate (dcc_cov :: est)
    case ('FactorCovariance'); allocate (factor_cov :: est)
    case default
      call fail('Unknown estimator '//trim(name)//'.')
    end select
  end subroutine new_estimator

  subroutine all_estimators(h)
    !! one default-configured instance of every registered estimator (a bake-off in one loop)
    type(estimator_holder), allocatable, intent(out) :: h(:)
    integer :: i
    allocate (h(n_estimators))
    do i = 1, n_estimators
      call new_estimator(names(i), h(i)%est)
    end do
  end subroutine all_estimators

end module precise_registry
