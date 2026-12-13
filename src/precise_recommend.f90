module precise_recommend
  !! Recommend an online covariance estimator from observable properties of the data.
  !!
  !! Fortran translation of precise/recommend.py (microprediction/precise, MIT licence).
  !! Experimental: a heuristic ruleset plus a decision tree trained on simulated data; treat the
  !! output as a starting point to check, not a verdict.
  use precise_kinds, only: dp
  use precise_linalg, only: sample_cov, eigvalsh, diag_of, outer
  use precise_registry, only: name_len, n_estimators, estimator_names
  use precise_recommender_model, only: n_tree_features, n_classes, tree_classes, tree_mean, &
                                       tree_std, tree_feature, tree_threshold, tree_left, &
                                       tree_right, tree_value
  implicit none
  private
  public :: cov_features, covariance_features, heuristic_scores, trained_weights, suggest

  !> observable descriptors of a data window, computed without knowing the true covariance
  type :: cov_features
    integer :: n = 0, p = 0
    real(dp) :: p_over_n = 0, effective_rank = 0, sphericity = 0, condition_number = 0
    real(dp) :: mean_abs_offdiag_corr = 0, avg_excess_kurtosis = 0
  end type cov_features

contains

  pure function covariance_features(x) result(f)
    !! descriptors of a data window x(n_samples, n_features)
    real(dp), intent(in) :: x(:, :)
    type(cov_features) :: f
    real(dp), allocatable :: s(:, :), ev(:), var(:), corr(:, :), cen(:, :), m4(:)
    real(dp) :: total
    integer :: n, p, j
    n = size(x, 1)
    p = size(x, 2)
    s = sample_cov(x)
    ev = max(eigvalsh(s), 1.0e-12_dp)
    total = sum(ev)
    f%n = n
    f%p = p
    f%p_over_n = real(p, dp) / n
    f%effective_rank = 1.0_dp
    if (total > 0.0_dp) f%effective_rank = total**2 / sum(ev**2)  ! participation ratio
    f%sphericity = f%effective_rank / p
    f%condition_number = maxval(ev) / minval(ev)
    var = max(diag_of(s), 1.0e-12_dp)
    corr = s / sqrt(outer(var, var))
    if (p > 1) then
      f%mean_abs_offdiag_corr = (sum(abs(corr)) - sum(abs(diag_of(corr)))) / (p * (p - 1))
    else
      f%mean_abs_offdiag_corr = 0.0_dp
    end if
    allocate (cen(n, p), m4(p))
    do j = 1, p
      cen(:, j) = x(:, j) - sum(x(:, j)) / n
      m4(j) = sum(cen(:, j)**4) / n
    end do
    f%avg_excess_kurtosis = sum(m4 / var**2 - 3.0_dp) / p
  end function covariance_features

  pure function heuristic_scores(f) result(score)
    !! frozen heuristic ruleset: preference score per registered estimator (higher = better)
    type(cov_features), intent(in) :: f
    real(dp) :: score(n_estimators)
    character(len=name_len) :: nm(n_estimators)
    logical :: high_dim, ill, heavy
    integer :: i
    nm = estimator_names()
    score = 0.0_dp
    high_dim = f%p_over_n > 0.25_dp .or. f%sphericity < 0.6_dp
    ill = f%condition_number > 50.0_dp
    heavy = f%avg_excess_kurtosis > 1.0_dp
    do i = 1, n_estimators
      select case (trim(nm(i)))
      case ('FactorCovariance', 'LedoitWolfCovariance', 'OASCovariance', 'ShrunkCovariance', &
            'SchurCovariance', 'NonlinearShrinkageCovariance')
        if (high_dim .or. ill) score(i) = score(i) + 2.0_dp
      case ('EmpiricalCovariance', 'EwaCovariance')
        if (.not. (high_dim .or. ill)) score(i) = score(i) + 2.0_dp
      case ('HuberCovariance', 'TylerCovariance')
        if (heavy) score(i) = score(i) + 1.5_dp
      end select
      ! safe default when nothing else separates the candidates
      if (trim(nm(i)) == 'NonlinearShrinkageCovariance') score(i) = score(i) + 0.5_dp
    end do
  end function heuristic_scores

  pure function trained_weights(f) result(w)
    !! walk the frozen decision tree: leaf class count per registered estimator (0 if absent)
    type(cov_features), intent(in) :: f
    real(dp) :: w(n_estimators)
    real(dp) :: xv(n_tree_features), xs(n_tree_features)
    character(len=name_len) :: nm(n_estimators)
    integer :: node, i, c
    xv = [f%p_over_n, f%effective_rank, f%sphericity, f%condition_number, &
          f%mean_abs_offdiag_corr, f%avg_excess_kurtosis, real(f%p, dp)]
    xs = (xv - tree_mean) / tree_std
    node = 0  ! 0-based, as in the tables
    do while (tree_feature(node + 1) /= -2)
      if (xs(tree_feature(node + 1) + 1) <= tree_threshold(node + 1)) then
        node = tree_left(node + 1)
      else
        node = tree_right(node + 1)
      end if
    end do
    nm = estimator_names()
    w = 0.0_dp
    do i = 1, n_estimators
      do c = 1, n_classes
        if (trim(tree_classes(c)) == trim(nm(i))) w(i) = tree_value(c, node + 1)
      end do
    end do
  end function trained_weights

  pure function suggest(x, top) result(best)
    !! Recommend estimator names for data x(n_samples, n_features), best first (default top 3):
    !! the trained tree leads, the heuristic breaks ties, registry order breaks remaining ties.
    real(dp), intent(in) :: x(:, :)
    integer, intent(in), optional :: top
    character(len=name_len), allocatable :: best(:)
    type(cov_features) :: f
    real(dp) :: w(n_estimators), h(n_estimators)
    character(len=name_len) :: nm(n_estimators)
    integer :: order(n_estimators), i, k, t, ntop
    ntop = 3
    if (present(top)) ntop = min(max(top, 0), n_estimators)
    f = covariance_features(x)
    w = trained_weights(f)
    h = heuristic_scores(f)
    nm = estimator_names()
    order = [(i, i=1, n_estimators)]
    do i = 2, n_estimators  ! stable insertion sort by (-w, -h)
      t = order(i)
      k = i - 1
      do while (k >= 1)
        if (.not. before(t, order(k))) exit
        order(k + 1) = order(k)
        k = k - 1
      end do
      order(k + 1) = t
    end do
    best = nm(order(1:ntop))
  contains
    pure logical function before(a, b)
      integer, intent(in) :: a, b
      if (w(a) /= w(b)) then
        before = w(a) > w(b)
      else
        before = h(a) > h(b)
      end if
    end function before
  end function suggest

end module precise_recommend
