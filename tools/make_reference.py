"""Write test data and reference results from the Python package precise.

Usage (from the fprecise root):
    python tools/make_reference.py PATH/TO/precise_checkout

Writes test/data.txt and test/reference.txt, read by test/test_reference.f90. The order of the
cases here must match the Fortran test.
"""

import sys

sys.path.insert(0, sys.argv[1])

import numpy as np  # noqa: E402

import precise as P  # noqa: E402
from precise.assessment import all_assessors  # noqa: E402

rng = np.random.default_rng(42)


def corr_gauss(n, p, rng):
    a = rng.standard_normal((p, p))
    cov = a @ a.T / p + np.diag(np.linspace(0.5, 2.0, p))
    return rng.multivariate_normal(np.linspace(-1, 1, p), cov, size=n), cov


A, TRUE_A = corr_gauss(300, 6, rng)
B = rng.standard_t(3, size=(200, 5)) @ np.triu(np.ones((5, 5))) * 0.5
C, _ = corr_gauss(16, 20, rng)
D = np.cumsum(A, axis=0)  # levels, for diff=True
HA, _ = corr_gauss(40, 6, rng)  # held-out sets
HB = rng.standard_t(3, size=(40, 5)) @ np.triu(np.ones((5, 5))) * 0.5
HC, _ = corr_gauss(40, 20, rng)
HD = np.cumsum(HA, axis=0)
DATA = {"A": A, "B": B, "C": C, "D": D}
HOLD = {"A": HA, "B": HB, "C": HC, "D": HD}

CASES = [
    ("Empirical", P.EmpiricalCovariance(), "A"),
    ("EmpiricalDiff", P.EmpiricalCovariance(diff=True), "D"),
    ("Diagonal", P.DiagonalCovariance(), "A"),
    ("Block3", P.BlockCovariance(n_blocks=3), "A"),
    ("Ewa", P.EwaCovariance(), "A"),
    ("Ewa02B", P.EwaCovariance(r=0.2), "B"),
    ("EwaDiff", P.EwaCovariance(r=0.1, diff=True), "D"),
    ("AdaptiveB", P.AdaptiveEwaCovariance(), "B"),
    ("LedoitWolf", P.LedoitWolfCovariance(), "A"),
    ("LedoitWolfB", P.LedoitWolfCovariance(r=0.1), "B"),
    ("OAS", P.OASCovariance(), "A"),
    ("OASC", P.OASCovariance(r=0.1), "C"),
    ("Shrunk", P.ShrunkCovariance(), "A"),
    ("ShrunkId", P.ShrunkCovariance(delta=0.3, target="identity"), "A"),
    ("NLS", P.NonlinearShrinkageCovariance(), "A"),
    ("NLSC", P.NonlinearShrinkageCovariance(), "C"),
    ("WNLS50", P.WindowedNonlinearShrinkageCovariance(window=50), "A"),
    ("WNLS14C", P.WindowedNonlinearShrinkageCovariance(window=14), "C"),
    ("EwaNLS", P.EwaNonlinearShrinkageCovariance(), "A"),
    ("EwaNLS01", P.EwaNonlinearShrinkageCovariance(r=0.1), "A"),
    ("Schur", P.SchurCovariance(n_blocks=3), "A"),
    ("SchurGeo", P.SchurCovariance(n_blocks=2, gamma=0.3, interpolation="geodesic"), "A"),
    ("SchurCond", P.SchurConditionalCovariance(n_blocks=3), "A"),
    ("SchurCondC", P.SchurConditionalCovariance(), "C"),
    ("SchurLW", P.SchurLedoitWolfCovariance(n_blocks=3), "A"),
    ("PartialMoments", P.PartialMomentsCovariance(), "A"),
    ("HuberB", P.HuberCovariance(), "B"),
    ("TylerB", P.TylerCovariance(), "B"),
    ("Geodesic", P.GeodesicEwaCovariance(), "A"),
    ("DCC", P.DCCCovariance(), "A"),
    ("DCCvol", P.DCCCovariance(r=0.05, vol_r=0.02), "A"),
    ("Factor", P.FactorCovariance(), "A"),
    ("Factor3C", P.FactorCovariance(k=3, r=0.1), "C"),
    ("Conditional", P.ConditionalCovariance(), "A"),
    (
        "ConditionalLW",
        P.ConditionalCovariance(vol=P.EwaCovariance(r=0.02), corr=P.LedoitWolfCovariance()),
        "A",
    ),
    ("ConditionalHuberB", P.ConditionalCovariance(vol=P.HuberCovariance(), corr=P.LedoitWolfCovariance()), "B"),
]

out = []


def put(label, arr):
    arr = np.atleast_2d(np.asarray(arr, dtype=float))
    out.append(f"{label} {arr.shape[0]} {arr.shape[1]}")
    for row in arr:
        out.append(" ".join(repr(float(v)) for v in row))


with open("test/data.txt", "w") as f:
    for key in ["A", "B", "C", "D"]:
        for m in (DATA[key], HOLD[key]):
            f.write(f"{m.shape[0]} {m.shape[1]}\n")
            for row in m:
                f.write(" ".join(repr(float(v)) for v in row) + "\n")
    f.write(f"{TRUE_A.shape[0]} {TRUE_A.shape[1]}\n")
    for row in TRUE_A:
        f.write(" ".join(repr(float(v)) for v in row) + "\n")

for label, est, key in CASES:
    est.fit(DATA[key])
    put(label + "_cov", est.covariance_)
    put(label + "_loc", est.location_)
    # Tyler collapses towards rank one on this data (condition number ~1e9), so its score is
    # rounding noise: a 1e-14 relative perturbation of the data moves it by 1e5. Not compared.
    if label != "TylerB":
        put(label + "_score", [[est.score(HOLD[key])]])
    if label in ("SchurLW", "SchurCond", "SchurCondC"):
        put(label + "_gamma", [[est.gamma_]])

# assessors on the Ewa estimate of A
cov = P.EwaCovariance().fit(A).covariance_
put("assess", [[a.score(cov, X_test=HA, true_cov=TRUE_A) for a in all_assessors()]])
put("assess_geo", [[P.assessment.SchurLikelihood(gamma=0.3, n_blocks=2, interpolation="geodesic").score(cov, X_test=HA)]])

# features and suggestions
feat_keys = ["n", "p", "p_over_n", "effective_rank", "sphericity", "condition_number",
             "mean_abs_offdiag_corr", "avg_excess_kurtosis"]
for key in ["A", "B", "C"]:
    f = P.covariance_features(DATA[key])
    put("features_" + key, [[f[k] for k in feat_keys]])
    names = [cls.__name__ for cls in P.suggest(DATA[key], top=5)]
    out.append("suggest_" + key + " " + " ".join(names))

# keyed: fixed universe with gaps (ffill), dynamic universe with a changing key-set
keys = ["a", "b", "c", "d"]
fu = P.keyed(P.EwaCovariance(r=0.05))
for t, row in enumerate(A[:, :4]):
    x = {k: float(v) for k, v in zip(keys, row)}
    if t > 0 and t % 7 == 0:
        del x["c"]
    fu.update(x)
put("fixed_cov", fu.get_cov())
put("fixed_corr_db", fu.get_corr(["d", "b"]))
fm = P.keyed(P.EwaCovariance(r=0.05), impute="mean")
for t, row in enumerate(A[:, :4]):
    x = {k: float(v) for k, v in zip(keys, row)}
    if t > 0 and t % 5 == 0:
        del x["a"]
    fm.update(x)
put("fixed_mean_cov", fm.get_cov())

du = P.keyed(P.EwaCovariance(r=0.05), dynamic=True)
for t, row in enumerate(A[:, :4]):
    if t < 120:
        x = {"a": row[0], "b": row[1], "c": row[2]}
    elif t < 200:
        x = {"b": row[1], "c": row[2], "d": row[3]}
    else:
        x = {"d": row[3], "c": row[2]}
    du.update({k: float(v) for k, v in x.items()})
put("dynamic_cov", du.get_cov(keys))
put("dynamic_cov_last", du.get_cov())
put("dynamic_n", [[len(du.states)]])

with open("test/reference.txt", "w") as f:
    f.write("\n".join(out) + "\n")
print("wrote test/data.txt and test/reference.txt with", len(CASES), "estimator cases")
