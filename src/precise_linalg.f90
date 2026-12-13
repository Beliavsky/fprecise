module precise_linalg
  !! Linear-algebra helpers acting on covariance / correlation / precision matrices.
  !!
  !! Fortran translation of precise/_linalg.py (microprediction/precise, MIT licence).
  !!
  !! Reused code, with attribution (both MIT licence):
  !!   * eigh: the Jacobi rotation formulas come from symmetric_eigen in
  !!     https://github.com/beliavsky/fscikit-learn (src/sklearn_common.f90). Changed here to
  !!     cyclic sweeps (O(p^3) per sweep instead of a maximum-pivot search per rotation),
  !!     ascending eigenvalue order as numpy.linalg.eigh returns, and no error stop.
  !!   * cholesky: lower_cholesky from https://github.com/beliavsky/fstatsmodels
  !!     (src/core.f90), with the relative pivot cutoff replaced by a plain positivity test so
  !!     that it decides definiteness as numpy.linalg.cholesky does.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precise_kinds, only: dp
  implicit none
  private
  public :: eps_small, pi, eye, zeros, zeros2, outer, diag_of, diag_mat, trace, to_symmetric
  public :: cov_to_corrcoef, cholesky, is_positive_def, eigh, eigvalsh, nearest_pos_def
  public :: make_pos_def, affine_shrink, inverse, pinv_sym, try_invert, solve, slogdet
  public :: geodesic_step, block_slices, block_ids, cross_mask, sample_cov, clip_low

  real(dp), parameter :: eps_small = 1.0e-12_dp  !! EPS in _linalg.py
  real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp

contains

  pure function eye(n) result(a)
    !! n x n identity matrix
    integer, intent(in) :: n
    real(dp) :: a(n, n)
    integer :: i
    a = 0.0_dp
    do i = 1, n
      a(i, i) = 1.0_dp
    end do
  end function eye

  pure function zeros(n) result(v)
    integer, intent(in) :: n
    real(dp) :: v(n)
    v = 0.0_dp
  end function zeros

  pure function zeros2(n, m) result(a)
    integer, intent(in) :: n, m
    real(dp) :: a(n, m)
    a = 0.0_dp
  end function zeros2

  pure function outer(x, y) result(a)
    !! outer product x y^T
    real(dp), intent(in) :: x(:), y(:)
    real(dp) :: a(size(x), size(y))
    integer :: j
    do j = 1, size(y)
      a(:, j) = x * y(j)
    end do
  end function outer

  pure function diag_of(a) result(d)
    !! main diagonal of a square matrix
    real(dp), intent(in) :: a(:, :)
    real(dp) :: d(min(size(a, 1), size(a, 2)))
    integer :: i
    do i = 1, size(d)
      d(i) = a(i, i)
    end do
  end function diag_of

  pure function diag_mat(d) result(a)
    !! diagonal matrix with diagonal d
    real(dp), intent(in) :: d(:)
    real(dp) :: a(size(d), size(d))
    integer :: i
    a = 0.0_dp
    do i = 1, size(d)
      a(i, i) = d(i)
    end do
  end function diag_mat

  pure real(dp) function trace(a)
    real(dp), intent(in) :: a(:, :)
    trace = sum(diag_of(a))
  end function trace

  elemental real(dp) function clip_low(x, lo)
    !! max(x, lo), as numpy.clip(x, lo, None)
    real(dp), intent(in) :: x, lo
    clip_low = max(x, lo)
  end function clip_low

  pure function to_symmetric(a) result(b)
    real(dp), intent(in) :: a(:, :)
    real(dp) :: b(size(a, 1), size(a, 2))
    b = 0.5_dp * (a + transpose(a))
  end function to_symmetric

  pure function cov_to_corrcoef(a) result(c)
    !! Normalize a covariance matrix to a correlation matrix (unit diagonal). Each variance is
    !! floored at EPS times the largest, a relative guard that keeps the unit diagonal at every
    !! data scale.
    real(dp), intent(in) :: a(:, :)
    real(dp) :: c(size(a, 1), size(a, 2))
    real(dp) :: v(size(a, 1)), largest, floor
    integer :: j
    v = diag_of(a)
    largest = 0.0_dp
    if (size(v) > 0) largest = maxval(v)
    floor = eps_small
    if (largest > 0.0_dp) floor = eps_small * largest
    v = sqrt(max(v, floor))
    do j = 1, size(a, 2)
      c(:, j) = a(:, j) / (v * v(j))
    end do
  end function cov_to_corrcoef

  pure subroutine cholesky(a, l, ok)
    !! Lower Cholesky factor a = l l^T; ok is false if a is not positive definite.
    !! Adapted from lower_cholesky in beliavsky/fstatsmodels (MIT).
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(out) :: l(:, :)
    logical, intent(out) :: ok
    real(dp) :: t
    integer :: d, i, j
    ok = .false.
    d = size(a, 1)
    l = 0.0_dp
    do i = 1, d
      do j = 1, i - 1
        t = a(i, j) - dot_product(l(i, 1:j - 1), l(j, 1:j - 1))
        l(i, j) = t / l(j, j)
      end do
      t = a(i, i) - dot_product(l(i, 1:i - 1), l(i, 1:i - 1))
      if (.not. ieee_is_finite(t) .or. t <= 0.0_dp) return
      l(i, i) = sqrt(t)
    end do
    ok = .true.
  end subroutine cholesky

  pure logical function is_positive_def(a)
    !! True when a is positive-definite, tested via Cholesky.
    real(dp), intent(in) :: a(:, :)
    real(dp) :: l(size(a, 1), size(a, 1))
    call cholesky(a, l, is_positive_def)
  end function is_positive_def

  pure subroutine eigh(a, values, vectors)
    !! Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations.
    !! values ascending, vectors(:, i) the unit eigenvector of values(i).
    !! Rotation formulas from symmetric_eigen in beliavsky/fscikit-learn (MIT).
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(out) :: values(:), vectors(:, :)
    real(dp) :: w(size(a, 1), size(a, 1)), c, s, t, tau, ap, aq, apq, off, scale
    integer :: n, i, j, p, q, sweep, k
    real(dp) :: vtmp(size(a, 1)), vk
    n = size(a, 1)
    w = 0.5_dp * (a + transpose(a))
    vectors = eye(n)
    if (n == 0) return
    scale = sqrt(sum(w**2))
    do sweep = 1, 100
      off = 0.0_dp
      do q = 2, n
        do p = 1, q - 1
          off = off + w(p, q)**2
        end do
      end do
      if (off == 0.0_dp) exit
      do q = 2, n
        do p = 1, q - 1
          apq = w(p, q)
          if (apq == 0.0_dp) cycle
          ! an element below this is rounding noise: zero it rather than rotate
          if (abs(apq) <= 1.0e-3_dp * epsilon(1.0_dp) * scale) then
            w(p, q) = 0.0_dp
            w(q, p) = 0.0_dp
            cycle
          end if
          tau = (w(q, q) - w(p, p)) / (2.0_dp * apq)
          t = sign(1.0_dp, tau) / (abs(tau) + sqrt(1.0_dp + tau * tau))
          c = 1.0_dp / sqrt(1.0_dp + t * t)
          s = t * c
          ap = w(p, p)
          aq = w(q, q)
          w(p, p) = ap - t * apq
          w(q, q) = aq + t * apq
          w(p, q) = 0.0_dp
          w(q, p) = 0.0_dp
          do j = 1, n
            if (j /= p .and. j /= q) then
              ap = w(j, p)
              aq = w(j, q)
              w(j, p) = c * ap - s * aq
              w(p, j) = w(j, p)
              w(j, q) = s * ap + c * aq
              w(q, j) = w(j, q)
            end if
            ap = vectors(j, p)
            aq = vectors(j, q)
            vectors(j, p) = c * ap - s * aq
            vectors(j, q) = s * ap + c * aq
          end do
        end do
      end do
    end do
    do i = 1, n
      values(i) = w(i, i)
    end do
    ! insertion sort into ascending order
    do i = 2, n
      vk = values(i)
      vtmp = vectors(:, i)
      k = i - 1
      do while (k >= 1)
        if (values(k) <= vk) exit
        values(k + 1) = values(k)
        vectors(:, k + 1) = vectors(:, k)
        k = k - 1
      end do
      values(k + 1) = vk
      vectors(:, k + 1) = vtmp
    end do
  end subroutine eigh

  pure function eigvalsh(a) result(values)
    !! ascending eigenvalues of a symmetric matrix
    real(dp), intent(in) :: a(:, :)
    real(dp) :: values(size(a, 1))
    real(dp) :: vectors(size(a, 1), size(a, 1))
    call eigh(a, values, vectors)
  end function eigvalsh

  pure function nearest_pos_def(a) result(a3)
    !! Nearest positive-definite matrix to a, after Higham (1988) / D'Errico's nearestSPD.
    !! For a symmetric b the polar factor H = V S V^T of its SVD is Q |Lambda| Q^T.
    real(dp), intent(in) :: a(:, :)
    real(dp) :: a3(size(a, 1), size(a, 1))
    real(dp) :: b(size(a, 1), size(a, 1)), h(size(a, 1), size(a, 1))
    real(dp) :: lam(size(a, 1)), q(size(a, 1), size(a, 1)), spc, mineig
    integer :: k, n, j
    n = size(a, 1)
    b = to_symmetric(a)
    call eigh(b, lam, q)
    do j = 1, n
      h(:, j) = matmul(q, abs(lam) * q(j, :))
    end do
    a3 = to_symmetric(0.5_dp * (b + h))
    if (is_positive_def(a3)) return
    spc = spacing(norm2(a))
    k = 1
    do while (.not. is_positive_def(a3))
      lam = eigvalsh(a3)
      mineig = lam(1)
      a3 = a3 + eye(n) * (-mineig * k**2 + spc)
      k = k + 1
      if (k > 1000) exit
    end do
  end function nearest_pos_def

  pure function make_pos_def(a, eps) result(b)
    !! Symmetrize and clip eigenvalues up to eps times the largest (relative floor). Always SPD.
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(in), optional :: eps
    real(dp) :: b(size(a, 1), size(a, 1))
    real(dp) :: lam(size(a, 1)), q(size(a, 1), size(a, 1)), e, largest, floor
    integer :: j, n
    n = size(a, 1)
    e = 1.0e-8_dp
    if (present(eps)) e = eps
    call eigh(to_symmetric(a), lam, q)
    largest = 0.0_dp
    if (n > 0) largest = lam(n)
    floor = e
    if (largest > 0.0_dp) floor = e * largest
    lam = max(lam, floor)
    do j = 1, n
      b(:, j) = matmul(q, lam * q(j, :))
    end do
    b = to_symmetric(b)
  end function make_pos_def

  pure function affine_shrink(a, phi, lmbd) result(b)
    !! Ridge the diagonal (phi) then shrink towards the grand-mean diagonal (lmbd).
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(in), optional :: phi, lmbd
    real(dp) :: b(size(a, 1), size(a, 2)), ph, lm, mu
    integer :: i, n
    ph = 1.01_dp
    lm = 0.01_dp
    if (present(phi)) ph = phi
    if (present(lmbd)) lm = lmbd
    n = size(a, 1)
    b = a
    do i = 1, n
      b(i, i) = b(i, i) * ph
    end do
    mu = sum(diag_of(b)) / n
    b = (1.0_dp - lm) * b + lm * mu * eye(n)
  end function affine_shrink

  pure subroutine inverse(a, ainv, ok)
    !! Gauss-Jordan inverse with partial pivoting. ok is false when a pivot is exactly zero
    !! (as numpy.linalg.inv raises LinAlgError) or the result is not finite.
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(out) :: ainv(:, :)
    logical, intent(out) :: ok
    real(dp) :: w(size(a, 1), size(a, 1)), rowtmp(size(a, 1)), piv, f
    integer :: n, i, k, ip
    n = size(a, 1)
    w = a
    ainv = eye(n)
    ok = .false.
    do k = 1, n
      ip = k - 1 + maxloc(abs(w(k:n, k)), dim=1)
      if (w(ip, k) == 0.0_dp) return
      if (ip /= k) then
        rowtmp = w(k, :); w(k, :) = w(ip, :); w(ip, :) = rowtmp
        rowtmp = ainv(k, :); ainv(k, :) = ainv(ip, :); ainv(ip, :) = rowtmp
      end if
      piv = w(k, k)
      w(k, :) = w(k, :) / piv
      ainv(k, :) = ainv(k, :) / piv
      do i = 1, n
        if (i /= k) then
          f = w(i, k)
          if (f /= 0.0_dp) then
            w(i, :) = w(i, :) - f * w(k, :)
            ainv(i, :) = ainv(i, :) - f * ainv(k, :)
          end if
        end if
      end do
    end do
    ok = all(ieee_is_finite(ainv))
  end subroutine inverse

  pure function pinv_sym(a) result(b)
    !! Moore-Penrose pseudo-inverse of a symmetric matrix (numpy's default rcond=1e-15).
    real(dp), intent(in) :: a(:, :)
    real(dp) :: b(size(a, 1), size(a, 1))
    real(dp) :: lam(size(a, 1)), q(size(a, 1), size(a, 1)), inv_lam(size(a, 1)), cut
    integer :: j, n
    n = size(a, 1)
    call eigh(to_symmetric(a), lam, q)
    cut = 0.0_dp
    if (n > 0) cut = 1.0e-15_dp * maxval(abs(lam))
    where (abs(lam) > cut)
      inv_lam = 1.0_dp / lam
    elsewhere
      inv_lam = 0.0_dp
    end where
    do j = 1, n
      b(:, j) = matmul(q, inv_lam * q(j, :))
    end do
  end function pinv_sym

  pure function try_invert(a, phi, lmbd) result(b)
    !! Invert a matrix, falling back to pseudo-inverse then ridge+shrinkage.
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(in), optional :: phi, lmbd
    real(dp) :: b(size(a, 1), size(a, 1))
    logical :: ok
    call inverse(a, b, ok)
    if (ok) return
    b = pinv_sym(a)
    if (all(ieee_is_finite(b))) return
    call inverse(affine_shrink(a, phi, lmbd), b, ok)
  end function try_invert

  pure function solve(a, b) result(x)
    !! Solve a x = b (b with one column per right-hand side) by Gaussian elimination with
    !! partial pivoting.
    real(dp), intent(in) :: a(:, :), b(:, :)
    real(dp) :: x(size(b, 1), size(b, 2))
    real(dp) :: w(size(a, 1), size(a, 1)), rhs(size(b, 1), size(b, 2))
    real(dp) :: rowtmp(max(size(a, 1), size(b, 2))), f
    integer :: n, m, i, k, ip
    n = size(a, 1)
    m = size(b, 2)
    w = a
    rhs = b
    do k = 1, n
      ip = k - 1 + maxloc(abs(w(k:n, k)), dim=1)
      if (ip /= k) then
        rowtmp(1:n) = w(k, :); w(k, :) = w(ip, :); w(ip, :) = rowtmp(1:n)
        rowtmp(1:m) = rhs(k, :); rhs(k, :) = rhs(ip, :); rhs(ip, :) = rowtmp(1:m)
      end if
      do i = k + 1, n
        f = w(i, k) / w(k, k)
        w(i, k:n) = w(i, k:n) - f * w(k, k:n)
        rhs(i, :) = rhs(i, :) - f * rhs(k, :)
      end do
    end do
    do i = n, 1, -1
      x(i, :) = (rhs(i, :) - matmul(w(i, i + 1:n), x(i + 1:n, :))) / w(i, i)
    end do
  end function solve

  pure subroutine slogdet(a, sgn, logdet)
    !! sign and log|det| of a square matrix via LU with partial pivoting.
    real(dp), intent(in) :: a(:, :)
    real(dp), intent(out) :: sgn, logdet
    real(dp) :: w(size(a, 1), size(a, 1)), rowtmp(size(a, 1)), f
    integer :: n, i, k, ip
    n = size(a, 1)
    w = a
    sgn = 1.0_dp
    logdet = 0.0_dp
    do k = 1, n
      ip = k - 1 + maxloc(abs(w(k:n, k)), dim=1)
      if (w(ip, k) == 0.0_dp) then
        sgn = 0.0_dp
        logdet = -huge(1.0_dp)
        return
      end if
      if (ip /= k) then
        rowtmp = w(k, :); w(k, :) = w(ip, :); w(ip, :) = rowtmp
        sgn = -sgn
      end if
      if (w(k, k) < 0.0_dp) sgn = -sgn
      logdet = logdet + log(abs(w(k, k)))
      do i = k + 1, n
        f = w(i, k) / w(k, k)
        w(i, k:n) = w(i, k:n) - f * w(k, k:n)
      end do
    end do
  end subroutine slogdet

  pure function geodesic_step(start, end, gamma) result(c)
    !! Move a fraction gamma along the affine-invariant Riemannian geodesic between SPD
    !! matrices start (gamma=0) and end (gamma=1). Reimplemented in _linalg.py from
    !! randomcov.covutil.geodesicinterpolation (microprediction/randomcov).
    real(dp), intent(in) :: start(:, :), end(:, :), gamma
    real(dp) :: c(size(start, 1), size(start, 1))
    real(dp), dimension(size(start, 1), size(start, 1)) :: s, e, qs, s_sqrt, s_isqrt, mid, qm, mp
    real(dp) :: ls(size(start, 1)), lm(size(start, 1))
    integer :: j, n
    n = size(start, 1)
    s = make_pos_def(start)
    e = make_pos_def(end)
    call eigh(s, ls, qs)
    ls = max(ls, eps_small)
    do j = 1, n
      s_sqrt(:, j) = matmul(qs, sqrt(ls) * qs(j, :))
      s_isqrt(:, j) = matmul(qs, (1.0_dp / sqrt(ls)) * qs(j, :))
    end do
    mid = to_symmetric(matmul(s_isqrt, matmul(e, s_isqrt)))
    call eigh(mid, lm, qm)
    lm = max(lm, 0.0_dp)**gamma
    do j = 1, n
      mp(:, j) = matmul(qm, lm * qm(j, :))
    end do
    c = to_symmetric(matmul(s_sqrt, matmul(mp, s_sqrt)))
  end function geodesic_step

  pure function block_slices(p, n_blocks) result(sl)
    !! Contiguous blocks as numpy.array_split(arange(p), nb), nb = min(max(1,n_blocks), p):
    !! sl(1,b) .. sl(2,b) are the (1-based, inclusive) indices of block b.
    integer, intent(in) :: p, n_blocks
    integer, allocatable :: sl(:, :)
    integer :: nb, b, base, extra, lo, sz
    nb = min(max(1, n_blocks), p)
    allocate (sl(2, nb))
    base = p / nb
    extra = mod(p, nb)
    lo = 1
    do b = 1, nb
      sz = base
      if (b <= extra) sz = sz + 1
      sl(1, b) = lo
      sl(2, b) = lo + sz - 1
      lo = lo + sz
    end do
  end function block_slices

  pure function block_ids(p, n_blocks) result(bid)
    !! block number of each of the p variables
    integer, intent(in) :: p, n_blocks
    integer :: bid(p)
    integer :: nb, b, base, extra, lo, sz
    nb = min(max(1, n_blocks), p)
    base = p / nb
    extra = mod(p, nb)
    lo = 1
    do b = 1, nb
      sz = base
      if (b <= extra) sz = sz + 1
      bid(lo:lo + sz - 1) = b
      lo = lo + sz
    end do
  end function block_ids

  pure function cross_mask(p, n_blocks) result(cross)
    !! true for entries (i,j) in different blocks
    integer, intent(in) :: p, n_blocks
    logical :: cross(p, p)
    integer :: bid(p), j
    bid = block_ids(p, n_blocks)
    do j = 1, p
      cross(:, j) = bid /= bid(j)
    end do
  end function cross_mask

  pure function sample_cov(x) result(s)
    !! population (bias=True) covariance of the rows of x(n_samples, n_features)
    real(dp), intent(in) :: x(:, :)
    real(dp) :: s(size(x, 2), size(x, 2))
    real(dp) :: c(size(x, 1), size(x, 2))
    integer :: j
    do j = 1, size(x, 2)
      c(:, j) = x(:, j) - sum(x(:, j)) / size(x, 1)
    end do
    s = matmul(transpose(c), c) / size(x, 1)
  end function sample_cov

end module precise_linalg
