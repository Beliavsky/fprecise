module precise_assessment
  !! Covariance-estimate assessors (higher score == better).
  !!
  !! Fortran translation of precise/assessment/{base,assessors,registry}.py
  !! (microprediction/precise, MIT licence). Each assessor is a pure function of the covariance
  !! estimate and a held-out sample x_test(n_samples, n_features) or the true covariance; the
  !! registry dispatches on the Python class name.
  use precise_kinds, only: dp, fail
  use precise_linalg, only: try_invert, slogdet, make_pos_def, to_symmetric, geodesic_step, &
                            cross_mask, sample_cov, diag_of, trace, pi
  implicit none
  private
  public :: gaussian_loglik, log_likelihood, block_pseudo_likelihood, schur_likelihood, &
            stein_loss, frobenius_to_truth, gmv_variance, variogram_score, &
            n_assessors, assessor_names, assessor_needs_data, assessor_needs_truth, &
            assessor_usable, assess

  integer, parameter :: n_assessors = 7
  character(len=24), parameter :: names(n_assessors) = [character(len=24) :: &
    'LogLikelihood', 'BlockPseudoLikelihood', 'SchurLikelihood', 'SteinLoss', &
    'FrobeniusToTruth', 'GMVVariance', 'VariogramScore']

contains

  pure real(dp) function gaussian_loglik(cov, x)
    !! mean Gaussian log-likelihood of the (uncentred) rows of x under N(0, cov)
    real(dp), intent(in) :: cov(:, :), x(:, :)
    real(dp) :: prec(size(cov, 1), size(cov, 1)), sgn, logdet, quad
    integer :: i, p
    p = size(cov, 1)
    prec = try_invert(cov)
    call slogdet(prec, sgn, logdet)
    gaussian_loglik = 0.0_dp
    do i = 1, size(x, 1)
      quad = dot_product(x(i, :), matmul(prec, x(i, :)))
      gaussian_loglik = gaussian_loglik + 0.5_dp * logdet - 0.5_dp * quad - 0.5_dp * p * log(2 * pi)
    end do
    gaussian_loglik = gaussian_loglik / size(x, 1)
  end function gaussian_loglik

  pure real(dp) function log_likelihood(cov, x_test)
    !! held-out Gaussian log-likelihood: the logarithmic (strictly proper) score
    real(dp), intent(in) :: cov(:, :), x_test(:, :)
    log_likelihood = gaussian_loglik(cov, x_test)
  end function log_likelihood

  pure real(dp) function block_pseudo_likelihood(cov, x_test, block_size)
    !! sum of log-likelihoods on contiguous blocks of block_size variables (default 10)
    real(dp), intent(in) :: cov(:, :), x_test(:, :)
    integer, intent(in), optional :: block_size
    integer :: bs, s, e, p
    bs = 10
    if (present(block_size)) bs = block_size
    p = size(cov, 1)
    block_pseudo_likelihood = 0.0_dp
    do s = 1, p, bs
      e = min(s + bs - 1, p)
      block_pseudo_likelihood = block_pseudo_likelihood + &
                                gaussian_loglik(cov(s:e, s:e), x_test(:, s:e))
    end do
  end function block_pseudo_likelihood

  pure real(dp) function schur_likelihood(cov, x_test, gamma, n_blocks, interpolation)
    !! Experimental gamma-regularized Schur likelihood: damp the cross-block coupling by gamma
    !! (default 0.5, n_blocks 4, 'linear' or 'geodesic' interpolation) and score.
    real(dp), intent(in) :: cov(:, :), x_test(:, :)
    real(dp), intent(in), optional :: gamma
    integer, intent(in), optional :: n_blocks
    character(len=*), intent(in), optional :: interpolation
    real(dp) :: g, cg(size(cov, 1), size(cov, 1))
    logical :: cross(size(cov, 1), size(cov, 1)), geo
    integer :: nb
    g = 0.5_dp
    nb = 4
    geo = .false.
    if (present(gamma)) g = gamma
    if (present(n_blocks)) nb = n_blocks
    if (present(interpolation)) geo = trim(interpolation) == 'geodesic'
    cross = cross_mask(size(cov, 1), nb)
    if (geo) then
      cg = geodesic_step(make_pos_def(merge(0.0_dp, cov, cross)), make_pos_def(cov), g)
    else
      cg = merge(g * cov, cov, cross)
    end if
    schur_likelihood = gaussian_loglik(make_pos_def(cg), x_test)
  end function schur_likelihood

  pure real(dp) function stein_loss(cov, x_test)
    !! negative Stein (entropy) loss against the held-out sample covariance
    real(dp), intent(in) :: cov(:, :), x_test(:, :)
    real(dp) :: m(size(cov, 1), size(cov, 1)), sgn, logdet
    m = matmul(try_invert(cov), sample_cov(x_test))
    call slogdet(m, sgn, logdet)
    stein_loss = -(trace(m) - logdet - size(cov, 1))
  end function stein_loss

  pure real(dp) function frobenius_to_truth(cov, true_cov)
    !! negative relative Frobenius distance to the true covariance (synthetic data only)
    real(dp), intent(in) :: cov(:, :), true_cov(:, :)
    frobenius_to_truth = -norm2(cov - true_cov) / norm2(true_cov)
  end function frobenius_to_truth

  pure real(dp) function gmv_variance(cov, x_test)
    !! negative out-of-sample variance of the global-minimum-variance portfolio w ~ cov^-1 1
    real(dp), intent(in) :: cov(:, :), x_test(:, :)
    real(dp) :: w(size(cov, 1))
    w = sum(try_invert(cov), dim=2)
    w = w / sum(w)
    gmv_variance = -sum(matmul(x_test, w)**2) / size(x_test, 1)
  end function gmv_variance

  pure real(dp) function variogram_score(cov, x_test)
    !! negative order-1 variogram score, a proper scoring rule that never inverts the covariance
    real(dp), intent(in) :: cov(:, :), x_test(:, :)
    real(dp) :: c(size(cov, 1), size(cov, 1)), d(size(cov, 1)), expected(size(cov, 1), size(cov, 1))
    real(dp) :: tot
    integer :: i, j, k, p
    p = size(cov, 1)
    c = to_symmetric(cov)
    d = diag_of(c)
    do j = 1, p
      do i = 1, p
        expected(i, j) = sqrt(max(d(i) + d(j) - 2 * c(i, j), 0.0_dp) * (2.0_dp / pi))
      end do
    end do
    tot = 0.0_dp
    do k = 1, size(x_test, 1)
      do j = 1, p
        do i = 1, p
          tot = tot + (abs(x_test(k, i) - x_test(k, j)) - expected(i, j))**2
        end do
      end do
    end do
    variogram_score = -tot / size(x_test, 1)
  end function variogram_score

  !------------------------------------------------------------ registry
  pure function assessor_names() result(nm)
    character(len=24) :: nm(n_assessors)
    nm = names
  end function assessor_names

  pure logical function assessor_needs_data(name)
    character(len=*), intent(in) :: name
    assessor_needs_data = trim(name) /= 'FrobeniusToTruth'
  end function assessor_needs_data

  pure logical function assessor_needs_truth(name)
    character(len=*), intent(in) :: name
    assessor_needs_truth = trim(name) == 'FrobeniusToTruth'
  end function assessor_needs_truth

  pure logical function assessor_usable(name, have_data, have_truth)
    !! whether the assessor can run given what is available
    character(len=*), intent(in) :: name
    logical, intent(in) :: have_data, have_truth
    assessor_usable = (have_data .or. .not. assessor_needs_data(name)) .and. &
                      (have_truth .or. .not. assessor_needs_truth(name))
  end function assessor_usable

  pure real(dp) function assess(name, cov, x_test, true_cov)
    !! score cov with the assessor called name, at its default parameters
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: cov(:, :)
    real(dp), intent(in), optional :: x_test(:, :), true_cov(:, :)
    if (assessor_needs_data(name) .and. .not. present(x_test)) &
      call fail(trim(name)//' needs x_test.')
    if (assessor_needs_truth(name) .and. .not. present(true_cov)) &
      call fail(trim(name)//' needs true_cov.')
    select case (trim(name))
    case ('LogLikelihood'); assess = log_likelihood(cov, x_test)
    case ('BlockPseudoLikelihood'); assess = block_pseudo_likelihood(cov, x_test)
    case ('SchurLikelihood'); assess = schur_likelihood(cov, x_test)
    case ('SteinLoss'); assess = stein_loss(cov, x_test)
    case ('FrobeniusToTruth'); assess = frobenius_to_truth(cov, true_cov)
    case ('GMVVariance'); assess = gmv_variance(cov, x_test)
    case ('VariogramScore'); assess = variogram_score(cov, x_test)
    case default
      assess = 0.0_dp
      call fail('Unknown assessor '//trim(name)//'.')
    end select
  end function assess

end module precise_assessment
