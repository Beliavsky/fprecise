# fprecise

**Online (incremental) covariance and correlation estimation in Fortran.** A translation of the
Python package [precise](https://github.com/microprediction/precise) by Peter Cotton, packaged
for the [Fortran Package Manager](https://fpm.fortran-lang.org).

Every estimator is truly online: a constant amount of work per observation, no growing buffers.
Twenty estimators share one interface, so they can be compared on the same stream, scored with the
same assessors, and swapped without changing calling code. There are no dependencies beyond a
Fortran 2018 compiler.

```
fpm build
fpm test
fpm run --example xbasic      # also xbakeoff, xkeyed
```

To use it from another fpm project:

```toml
[dependencies]
fprecise = { path = "../fprecise" }   # or a git url
```

## Use

```fortran
use precise
type(ewa_cov) :: est
est%r = 0.05_dp                       ! hyperparameters are public components
do t = 1, n
   call est%partial_fit(stream(t, :)) ! one observation; a 2-D array is a batch of rows
end do
print *, est%covariance()             ! (p, p)
print *, est%correlation()            ! unit diagonal
print *, est%precision()              ! inverse covariance
print *, est%location()               ! running mean
call est%fit(x)                       ! reset, then fit a batch x(n_samples, n_features)
print *, est%score(x_test), est%mahalanobis(x_test)
```

Hyperparameters can also be set in a structure constructor, for example
`est = shrunk_cov(delta=0.3_dp, target='identity')` or `est = ewa_cov(r=0.1_dp, diff=.true.)`.
An estimator is an ordinary derived-type value, so a checkpoint is an assignment (`saved = est`,
or `allocate(saved, source=est)` for a polymorphic object); this replaces Python's
`get_state` / `set_state` and pickling.

## Estimators

| Fortran type | Python class | What it does |
|---|---|---|
| `empirical_cov` | `EmpiricalCovariance` | running sample covariance (Welford) |
| `diagonal_cov` | `DiagonalCovariance` | variances only |
| `block_cov` | `BlockCovariance` | block-diagonal with O(p·b) state; block-wise precision |
| `ewa_cov` | `EwaCovariance` | exponentially weighted |
| `adaptive_ewa_cov` | `AdaptiveEwaCovariance` | EWMA that forgets faster after surprises |
| `ledoit_wolf_cov` | `LedoitWolfCovariance` | online Ledoit-Wolf shrinkage to scaled identity |
| `oas_cov` | `OASCovariance` | online Oracle Approximating Shrinkage |
| `shrunk_cov` | `ShrunkCovariance` | fixed shrinkage to constant correlation or identity |
| `nonlinear_shrinkage_cov` | `NonlinearShrinkageCovariance` | analytical nonlinear spectrum shrinkage (Ledoit-Wolf 2020) |
| `windowed_nonlinear_shrinkage_cov` | `WindowedNonlinearShrinkageCovariance` | the same over a rolling window |
| `ewa_nonlinear_shrinkage_cov` | `EwaNonlinearShrinkageCovariance` | the same over an EWA sample (approximate) |
| `partial_moments_cov` | `PartialMomentsCovariance` | EWA partial-moment (semi-)covariance |
| `huber_cov` | `HuberCovariance` | robust, Huber-downweighted outliers |
| `tyler_cov` | `TylerCovariance` | recursive Tyler M-estimator (robust correlation) |
| `geodesic_ewa_cov` | `GeodesicEwaCovariance` | update along the SPD geodesic |
| `dcc_cov` | `DCCCovariance` | dynamic conditional correlation |
| `factor_cov` | `FactorCovariance` | low rank + diagonal (CCIPCA), O(p·k) per step |
| `schur_cov` | `SchurCovariance` | *experimental*: damps cross-block coupling by `gamma` |
| `schur_ledoit_wolf_cov` | `SchurLedoitWolfCovariance` | *experimental*: damping from a Ledoit-Wolf reliability (`gamma_est()`) |
| `schur_conditional_cov` | `SchurConditionalCovariance` | *experimental*: damped ridge-regressed block conditionals (`gamma_est()`) |
| `conditional_cov` | `ConditionalCovariance` | H = D R D from any volatility model and any correlation estimator |

All extend the abstract type `online_cov`. To add an estimator, extend it and implement
`update_state` and `name` (optionally `init_state`, `state_to_cov`, `state_to_mean`, `validate`).

```fortran
type(conditional_cov) :: hc
hc = conditional_covariance(vol=ewa_cov(r=0.02_dp), corr=ledoit_wolf_cov())
```

The registry mirrors Python's: `estimator_names()`, `call new_estimator(name, est)` and
`call all_estimators(holders)` (an array of `estimator_holder`, each with a polymorphic `est`).

## Keyed / dynamic universes

A Python dict observation becomes two arrays, `keys(:)` (`character(len=key_len)`) and `values(:)`.

```fortran
type(dynamic_universe) :: d
d%proto = ewa_cov(r=0.05_dp)
call d%update(['AAPL', 'MSFT'], [0.01_dp, -0.02_dp])
call d%update(['MSFT', 'NVDA'], [0.00_dp, 0.03_dp])   ! AAPL leaves, NVDA enters
c = d%cov_array(names)                                 ! assembled, nearest positive definite
```

`fixed_universe` wraps one estimator over a fixed set of names and imputes missing ones
(`impute = 'ffill'`, `'mean'` or `'zero'`).

## Assess and recommend

Assessors are pure functions (higher is better): `log_likelihood`, `block_pseudo_likelihood`,
`schur_likelihood` (experimental), `stein_loss`, `frobenius_to_truth`, `gmv_variance` and
`variogram_score`, plus `assess(name, cov, x_test, true_cov)`, `assessor_names()` and
`assessor_usable(name, have_data, have_truth)`.

`covariance_features(x)` computes the observable descriptors and `suggest(x, top)` returns the
recommended estimator names (experimental, as in Python: the frozen decision tree from
`precise/_recommender_model.py`, regenerated by `tools/gen_recommender_model.py`, with the
heuristic ruleset breaking ties).

## Design notes

* **Purity.** Every library procedure is `pure` (or `elemental` where it is scalar), except
  `new_estimator` and `all_estimators`: a pure procedure may not have a polymorphic allocatable
  `intent(out)` argument. Invalid arguments stop with `error stop` and a message, which Fortran
  2018 permits in pure procedures; this replaces Python's `ValueError`. Procedures of the base type
  and of `conditional_cov` are also `recursive`, because a composite estimator calls its
  sub-estimators through the same bindings.
* **Linear algebra** is self-contained: a cyclic Jacobi eigensolver (rotation formulas from
  `symmetric_eigen` in [fscikit-learn](https://github.com/beliavsky/fscikit-learn)), Cholesky
  (from `lower_cholesky` in [fstatsmodels](https://github.com/beliavsky/fstatsmodels)),
  Gauss-Jordan inverse, LU `slogdet`, and a symmetric pseudo-inverse. Jacobi is accurate but costs
  O(p³) per sweep, which is fine for the hundreds of variables these estimators target.
* **Not translated:** the `from_skater` adapter (it wraps Python callables from
  microprediction/skaters), `to_frame` (pandas), the JSON `get_state` / `set_state` (replaced by
  assignment), and the memoization of the shrunk spectrum (dropped to keep reads pure).

## Tests

`test/test_reference.f90` checks 36 estimator configurations (covariance, location and held-out
score), the assessors, the features, `suggest` and both keyed adapters against values produced by
the Python package: 124 checks, all within a relative tolerance of 1e-7.
`tools/make_reference.py PATH/TO/precise` regenerates `test/data.txt` and `test/reference.txt`.
`test/test_properties.f90` checks, for every estimator, that streaming row by row equals a batch
fit, that a checkpoint resumes exactly, and that the block precision inverts the block covariance.

## Behaviour inherited from the Python original

The translation reproduces the original, including some behaviour you may want to know about:

* `TylerCovariance` can collapse towards rank one (condition numbers of about 1e9 were seen on
  heavy-tailed test data), so its precision and score are dominated by rounding error. A 1e-14
  relative perturbation of the data moved the Python score by five orders of magnitude, so the
  reference test compares Tyler's covariance only.
* `GeodesicEwaCovariance` also shrank to a near-zero estimate on 12-variable AR(1) data in both
  languages (see `fpm run --example xbakeoff`).

## Licence

MIT, as the original. See `LICENSE`.
