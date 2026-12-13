module precise
  !! fprecise: online (incremental) covariance and correlation estimation.
  !!
  !! A Fortran translation of the Python package precise, https://github.com/microprediction/precise
  !! (Peter Cotton, MIT licence). `use precise` brings in the whole public interface.
  use precise_kinds, only: dp
  use precise_linalg, only: to_symmetric, cov_to_corrcoef, is_positive_def, nearest_pos_def, &
                            make_pos_def, try_invert, geodesic_step, eigh, eigvalsh
  use precise_base, only: online_cov
  use precise_estimators, only: empirical_cov, diagonal_cov, block_cov, ewa_cov, &
                                adaptive_ewa_cov, ledoit_wolf_cov, oas_cov, shrunk_cov, &
                                partial_moments_cov, huber_cov, tyler_cov, geodesic_ewa_cov, &
                                dcc_cov, factor_cov
  use precise_nonlinear_shrinkage, only: nonlinear_shrinkage_cov, &
                                         windowed_nonlinear_shrinkage_cov, &
                                         ewa_nonlinear_shrinkage_cov, &
                                         nonlinear_shrinkage_spectrum, effective_sample_size
  use precise_schur, only: schur_cov, schur_ledoit_wolf_cov, schur_conditional_cov
  use precise_conditional, only: conditional_cov, conditional_covariance
  use precise_registry, only: name_len, n_estimators, estimator_names, new_estimator, &
                              estimator_holder, all_estimators
  use precise_assessment, only: log_likelihood, block_pseudo_likelihood, schur_likelihood, &
                                stein_loss, frobenius_to_truth, gmv_variance, variogram_score, &
                                n_assessors, assessor_names, assessor_usable, assess
  use precise_recommend, only: cov_features, covariance_features, suggest
  use precise_keyed, only: key_len, fixed_universe, dynamic_universe
  implicit none
  public
  character(len=*), parameter :: precise_version = '0.1.0'
end module precise
