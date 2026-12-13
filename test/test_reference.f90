program test_reference
  !! Compare fprecise with reference results written by the Python package precise
  !! (tools/make_reference.py writes test/data.txt and test/reference.txt).
  use precise
  use precise_kinds, only: dp
  implicit none
  type :: mat_t
    real(dp), allocatable :: m(:, :)
  end type mat_t
  type(mat_t) :: dat(4), hold(4)
  real(dp), allocatable :: true_a(:, :), ref(:, :), cov(:, :), x(:, :)
  class(online_cov), allocatable :: est
  type(fixed_universe) :: fu, fm
  type(dynamic_universe) :: du
  type(cov_features) :: f
  character(len=name_len), allocatable :: best(:)
  character(len=key_len) :: keys4(4)
  character(len=64) :: label
  character(len=1000) :: line
  integer :: u, i, k, t, nfail, ncheck
  real(dp), parameter :: tol = 1.0e-7_dp
  character(len=20), parameter :: cases(36) = [character(len=20) :: &
    'Empirical', 'EmpiricalDiff', 'Diagonal', 'Block3', 'Ewa', 'Ewa02B', 'EwaDiff', &
    'AdaptiveB', 'LedoitWolf', 'LedoitWolfB', 'OAS', 'OASC', 'Shrunk', 'ShrunkId', 'NLS', &
    'NLSC', 'WNLS50', 'WNLS14C', 'EwaNLS', 'EwaNLS01', 'Schur', 'SchurGeo', 'SchurCond', &
    'SchurCondC', 'SchurLW', 'PartialMoments', 'HuberB', 'TylerB', 'Geodesic', 'DCC', &
    'DCCvol', 'Factor', 'Factor3C', 'Conditional', 'ConditionalLW', 'ConditionalHuberB']
  character(len=1), parameter :: dset(36) = ['A', 'D', 'A', 'A', 'A', 'B', 'D', 'B', 'A', 'B', &
    'A', 'C', 'A', 'A', 'A', 'C', 'A', 'C', 'A', 'A', 'A', 'A', 'A', 'C', 'A', 'A', 'B', 'B', &
    'A', 'A', 'A', 'A', 'C', 'A', 'A', 'B']

  nfail = 0
  ncheck = 0
  open (newunit=u, file='test/data.txt', status='old', action='read')
  do k = 1, 4
    call read_mat(u, dat(k)%m)
    call read_mat(u, hold(k)%m)
  end do
  call read_mat(u, true_a)
  close (u)

  open (newunit=u, file='test/reference.txt', status='old', action='read')
  do i = 1, size(cases)
    k = index('ABCD', dset(i))
    call make_case(cases(i), est)
    call est%fit(dat(k)%m)
    call expect(trim(cases(i))//'_cov', est%covariance())
    call expect(trim(cases(i))//'_loc', reshape(est%location(), [1, est%n_dim]))
    ! Tyler's score is rounding noise on this data (see tools/make_reference.py)
    if (cases(i) /= 'TylerB') &
      call expect(trim(cases(i))//'_score', reshape([est%score(hold(k)%m)], [1, 1]))
    select type (est)
    type is (schur_ledoit_wolf_cov)
      call expect(trim(cases(i))//'_gamma', reshape([est%gamma_est()], [1, 1]))
    type is (schur_conditional_cov)
      call expect(trim(cases(i))//'_gamma', reshape([est%gamma_est()], [1, 1]))
    end select
  end do

  ! assessors on the Ewa estimate of A
  deallocate (est)
  allocate (ewa_cov :: est)
  call est%fit(dat(1)%m)
  cov = est%covariance()
  call expect('assess', reshape([(assess(assessor_names_i(t), cov, hold(1)%m, true_a), &
                                  t=1, n_assessors)], [1, n_assessors]))
  call expect('assess_geo', reshape([schur_likelihood(cov, hold(1)%m, 0.3_dp, 2, 'geodesic')], &
                                    [1, 1]))

  ! features and suggestions
  do k = 1, 3
    f = covariance_features(dat(k)%m)
    call expect('features_'//'ABC'(k:k), reshape([real(f%n, dp), real(f%p, dp), f%p_over_n, &
                f%effective_rank, f%sphericity, f%condition_number, f%mean_abs_offdiag_corr, &
                f%avg_excess_kurtosis], [1, 8]))
    best = suggest(dat(k)%m, top=5)
    read (u, '(a)') line
    ncheck = ncheck + 1
    label = 'suggest_'//'ABC'(k:k)
    if (trim(line) /= trim(label)//' '//join(best)) then
      nfail = nfail + 1
      print '(a)', 'FAIL '//trim(label)//': '//join(best)
      print '(a)', '   expected '//trim(line)
    end if
  end do

  ! keyed adapters
  keys4 = [character(len=key_len) :: 'a', 'b', 'c', 'd']
  allocate (ewa_cov :: fu%est)
  do t = 1, size(dat(1)%m, 1)
    if (t > 1 .and. mod(t - 1, 7) == 0) then
      call fu%update(keys4([1, 2, 4]), dat(1)%m(t, [1, 2, 4]))
    else
      call fu%update(keys4, dat(1)%m(t, 1:4))
    end if
  end do
  call expect('fixed_cov', fu%cov_array())
  call expect('fixed_corr_db', fu%get_corr(keys4([4, 2])))
  fm%impute = 'mean'
  do t = 1, size(dat(1)%m, 1)
    if (t > 1 .and. mod(t - 1, 5) == 0) then
      call fm%update(keys4(2:4), dat(1)%m(t, 2:4))
    else
      call fm%update(keys4, dat(1)%m(t, 1:4))
    end if
  end do
  call expect('fixed_mean_cov', fm%cov_array())
  do t = 1, size(dat(1)%m, 1)
    if (t <= 120) then
      call du%update(keys4(1:3), dat(1)%m(t, 1:3))
    else if (t <= 200) then
      call du%update(keys4(2:4), dat(1)%m(t, 2:4))
    else
      call du%update(keys4([4, 3]), dat(1)%m(t, [4, 3]))
    end if
  end do
  call expect('dynamic_cov', du%cov_array(keys4))
  call expect('dynamic_cov_last', du%cov_array())
  call expect('dynamic_n', reshape([real(du%n_universes(), dp)], [1, 1]))
  close (u)

  print '(i0,a,i0,a)', ncheck - nfail, ' of ', ncheck, ' reference checks passed'
  if (nfail > 0) error stop 1

contains

  subroutine read_mat(unit, m)
    integer, intent(in) :: unit
    real(dp), allocatable, intent(out) :: m(:, :)
    integer :: n, p, r
    read (unit, *) n, p
    allocate (m(n, p))
    do r = 1, n
      read (unit, *) m(r, :)
    end do
  end subroutine read_mat

  subroutine expect(lab, got)
    !! read the next reference block and compare it with got
    character(len=*), intent(in) :: lab
    real(dp), intent(in) :: got(:, :)
    character(len=64) :: rlab
    integer :: n, p, r
    real(dp) :: err, scale
    read (u, *) rlab, n, p
    if (trim(rlab) /= lab) then
      print '(a)', 'reference out of step: expected '//lab//', found '//trim(rlab)
      error stop 2
    end if
    allocate (ref(n, p))
    do r = 1, n
      read (u, *) ref(r, :)
    end do
    ncheck = ncheck + 1
    if (any(shape(got) /= [n, p])) then
      nfail = nfail + 1
      print '(a)', 'FAIL '//lab//': shape mismatch'
    else
      scale = max(maxval(abs(ref)), 1.0e-300_dp)
      err = maxval(abs(got - ref)) / scale
      if (err > tol) then
        nfail = nfail + 1
        print '(a,es10.3)', 'FAIL '//lab//': max relative error ', err
      end if
    end if
    deallocate (ref)
  end subroutine expect

  function assessor_names_i(t) result(nm)
    integer, intent(in) :: t
    character(len=24) :: nm
    character(len=24) :: all(n_assessors)
    all = assessor_names()
    nm = all(t)
  end function assessor_names_i

  function join(names) result(s)
    character(len=*), intent(in) :: names(:)
    character(len=:), allocatable :: s
    integer :: j
    s = trim(names(1))
    do j = 2, size(names)
      s = s//' '//trim(names(j))
    end do
  end function join

  subroutine make_case(lab, e)
    character(len=*), intent(in) :: lab
    class(online_cov), allocatable, intent(out) :: e
    select case (trim(lab))
    case ('Empirical'); allocate (empirical_cov :: e)
    case ('EmpiricalDiff'); e = empirical_cov(diff=.true.)
    case ('Diagonal'); allocate (diagonal_cov :: e)
    case ('Block3'); e = block_cov(n_blocks=3)
    case ('Ewa'); allocate (ewa_cov :: e)
    case ('Ewa02B'); e = ewa_cov(r=0.2_dp)
    case ('EwaDiff'); e = ewa_cov(r=0.1_dp, diff=.true.)
    case ('AdaptiveB'); allocate (adaptive_ewa_cov :: e)
    case ('LedoitWolf'); allocate (ledoit_wolf_cov :: e)
    case ('LedoitWolfB'); e = ledoit_wolf_cov(r=0.1_dp)
    case ('OAS'); allocate (oas_cov :: e)
    case ('OASC'); e = oas_cov(r=0.1_dp)
    case ('Shrunk'); allocate (shrunk_cov :: e)
    case ('ShrunkId'); e = shrunk_cov(delta=0.3_dp, target='identity')
    case ('NLS', 'NLSC'); allocate (nonlinear_shrinkage_cov :: e)
    case ('WNLS50'); e = windowed_nonlinear_shrinkage_cov(window=50)
    case ('WNLS14C'); e = windowed_nonlinear_shrinkage_cov(window=14)
    case ('EwaNLS'); allocate (ewa_nonlinear_shrinkage_cov :: e)
    case ('EwaNLS01'); e = ewa_nonlinear_shrinkage_cov(r=0.1_dp)
    case ('Schur'); e = schur_cov(n_blocks=3)
    case ('SchurGeo'); e = schur_cov(n_blocks=2, gamma=0.3_dp, interpolation='geodesic')
    case ('SchurCond'); e = schur_conditional_cov(n_blocks=3)
    case ('SchurCondC'); allocate (schur_conditional_cov :: e)
    case ('SchurLW'); e = schur_ledoit_wolf_cov(n_blocks=3)
    case ('PartialMoments'); allocate (partial_moments_cov :: e)
    case ('HuberB'); allocate (huber_cov :: e)
    case ('TylerB'); allocate (tyler_cov :: e)
    case ('Geodesic'); allocate (geodesic_ewa_cov :: e)
    case ('DCC'); allocate (dcc_cov :: e)
    case ('DCCvol'); e = dcc_cov(vol_r=0.02_dp)
    case ('Factor'); allocate (factor_cov :: e)
    case ('Factor3C'); e = factor_cov(k=3, r=0.1_dp)
    case ('Conditional'); e = conditional_covariance()
    case ('ConditionalLW'); e = conditional_covariance(ewa_cov(r=0.02_dp), ledoit_wolf_cov())
    case ('ConditionalHuberB'); e = conditional_covariance(huber_cov(), ledoit_wolf_cov())
    case default
      error stop 'unknown test case'
    end select
  end subroutine make_case

end program test_reference
