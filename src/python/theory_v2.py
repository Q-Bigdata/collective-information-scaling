"""theory_v2.py -- theory calculations for collective information scaling.

Implementation notes:
  * correlated-voter accuracies are integrated exactly over the distribution of members' conditional accuracy
    (closed-form distribution function, 12,001-point grid on the logit scale; agrees with adaptive quadrature to
    about 1e-6), replacing an 80-node Gauss-Hermite rule that produced spurious declines at large N;
  * in the shared-cue model, a curve is classified as peaked only if its maximum over odd sizes exceeds its value
    at N = 101 by more than 1e-6 (the earlier tie-breaking term flagged flat sequences as peaks);
  * the scaling slope is computed on odd sizes (with random tie-breaking, A(2j) = A(2j - 1)), and the
    half-saturation size uses the information at N = 101, as stated in the legend;
  * notation: in the shared-cue model a member uses its private cue (reliability rL) with probability p and the
    shared cue (reliability rH) with probability 1 - p.
New outputs:
  * design dependence of the slope: delta for the same mechanism on narrow, medium and wide size designs, and the
    effective correlation rho_eff (I/I_ind = (1 + (N0 - 1) rho) / (1 + (N - 1) rho)) on the same designs;
  * identifiability examples: mechanisms with independent members (biased estimates, heterogeneous difficulty,
    concentrated wrong answers, group-level lapses, size-dependent member accuracy, following a random leader)
    and pairs of populations with equal mean accuracy and equal pairwise correlation but different slopes.
Usage: python theory_v2.py OUT_DIR
"""
import sys, os, itertools
import numpy as np, pandas as pd
from scipy.stats import norm, binom, spearmanr
from scipy.special import gammaln
from scipy.optimize import minimize_scalar

OUT = sys.argv[1] if len(sys.argv) > 1 else "theory_v2_out"
os.makedirs(OUT, exist_ok=True)
NMAX = 101
ODD = np.arange(1, NMAX + 1, 2)
DESIGNS = {"narrow (1, 3)": np.array([1, 3]), "medium (1, 3, 5, 9, 17)": np.array([1, 3, 5, 9, 17]),
           "wide (odd 1-51)": np.arange(1, 52, 2)}
MED = DESIGNS["medium (1, 3, 5, 9, 17)"]

def maj(N, c):
    c = np.asarray(c, float)
    if N % 2: return binom.sf((N - 1) // 2, N, c)
    return binom.sf(N // 2, N, c) + 0.5 * binom.pmf(N // 2, N, c)
def dprime(p): return np.sqrt(2) * norm.ppf(np.clip(p, 0.5 + 1e-12, 1 - 1e-15))
def e_cat(Ns, A, a1):
    B = np.array([maj(N, a1) for N in Ns]); return 2 * np.log(dprime(A)) - 2 * np.log(dprime(B))
def slope0(Ns, e):
    x = np.log(Ns / Ns[0]); k = x > 0; return float(np.sum(x[k] * np.asarray(e)[k]) / np.sum(x[k] ** 2))
def rho_eff(Ns, e):
    """Least-squares effective correlation for e(N) = ln[(1 + (N0 - 1) rho)/(1 + (N - 1) rho)]."""
    N0 = Ns[0]; k = Ns > N0
    f = lambda r: np.sum((np.asarray(e)[k] - np.log((1 + (N0 - 1) * r) / (1 + (Ns[k] - 1) * r))) ** 2)
    return float(minimize_scalar(f, bounds=(-1 / (Ns.max() - 1) + 1e-9, 0.999), method="bounded").x)

# ---------------------------------------------------------------- models
# shared cue (Kao & Couzin 2014): private cue (rL) with probability p, shared cue (rH) otherwise
def kao_curve(Ns, rL, rH, p):
    c1 = p * rL + (1 - p); c0 = p * rL
    return np.array([rH * maj(N, c1) + (1 - rH) * maj(N, c0) for N in Ns])
def kao_a1(rL, rH, p): return p * rL + (1 - p) * rH
def kao_phi(rL, rH, p):
    c1 = p * rL + (1 - p); c0 = p * rL; a1 = kao_a1(rL, rH, p)
    return (rH * c1 ** 2 + (1 - rH) * c0 ** 2 - a1 ** 2) / (a1 * (1 - a1))
# exchangeable correlated voters: latent z_i = mu + sqrt(r) s + sqrt(1 - r) e_i; correct if z_i > 0
TG = np.linspace(-32, 32, 12001); UG = 1 / (1 + np.exp(-TG)); UM = 0.5 * (UG[1:] + UG[:-1])
_MAJ = {}
def _majtab(N):
    if N not in _MAJ: _MAJ[N] = maj(N, UM)
    return _MAJ[N]
def gauss_curve(Ns, a1, r):
    if r <= 0: return np.array([maj(N, a1) for N in Ns])
    mu = norm.ppf(a1); Fg = norm.cdf((np.sqrt(1 - r) * norm.ppf(UG) - mu) / np.sqrt(r))
    w = np.diff(Fg); tail = 1 - Fg[-1]
    return np.array([np.sum(_majtab(N) * w) + tail for N in Ns])
def gauss_phi(a1, r):
    from scipy.stats import multivariate_normal
    mu = norm.ppf(a1); both = multivariate_normal(mean=[0, 0], cov=[[1, r], [r, 1]]).cdf([mu, mu])
    return (both - a1 ** 2) / (a1 * (1 - a1))
def avg_e(Ns, rho): N0 = Ns[0]; return np.log((1 + (N0 - 1) * rho) / (1 + (Ns - 1) * rho))

# ---------------------------------------------------------------- 1. example curves
a1 = 0.65; exr = []
for model, A in [("independent", gauss_curve(ODD, a1, 0.0)), ("correlated_r0.05", gauss_curve(ODD, a1, 0.05)),
                 ("correlated_r0.20", gauss_curve(ODD, a1, 0.20)),
                 ("shared_cue", kao_curve(ODD, 0.75, 0.55, (a1 - 0.55) / (0.75 - 0.55)))]:
    e = e_cat(ODD, A, a1)
    exr += [dict(N=int(N), model=model, acc=float(x), e=float(y)) for N, x, y in zip(ODD, A, e)]
pd.DataFrame(exr).to_csv(os.path.join(OUT, "example_curves.csv"), index=False)

# ---------------------------------------------------------------- 2. parameter sweep
rng = np.random.default_rng(20261228)
recs = []
for _ in range(4000):
    rL = rng.uniform(0.55, 0.95); rH = rng.uniform(0.50, 0.95); p = rng.uniform(0, 1)
    a = kao_a1(rL, rH, p)
    if a < 0.55 or a > 0.92: continue
    A = kao_curve(ODD, rL, rH, p); j = int(np.argmax(A))
    peaked = (A[j] - A[-1] > 1e-6) and j < len(ODD) - 1
    rec = dict(model="shared_cue", rL=rL, rH=rH, p=p, a1=a, phi=kao_phi(rL, rH, p),
               nstar=int(ODD[j]) if peaked else np.nan, A_101=A[-1], shape="peaked" if peaked else "monotone")
    for dn, Ns in DESIGNS.items():
        e = e_cat(Ns, kao_curve(Ns, rL, rH, p), a)
        rec[f"delta[{dn}]"] = slope0(Ns, e); rec[f"rho_eff[{dn}]"] = rho_eff(Ns, e)
    recs.append(rec)
for _ in range(2000):
    a = rng.uniform(0.55, 0.90); r = rng.uniform(0.0, 0.6)
    A = gauss_curve(ODD, a, r); I = (dprime(A) / dprime(a)) ** 2
    nhalf = int(ODD[np.argmax(I - 1 >= (I[-1] - 1) / 2)])
    rec = dict(model="correlated", a1=a, r_latent=r, phi=gauss_phi(a, r), nhalf=nhalf, A_101=A[-1], I_101=I[-1],
               monotone=bool(np.all(np.diff(A) >= -1e-9)))
    for dn, Ns in DESIGNS.items():
        e = e_cat(Ns, gauss_curve(Ns, a, r), a)
        rec[f"delta[{dn}]"] = slope0(Ns, e); rec[f"rho_eff[{dn}]"] = rho_eff(Ns, e)
    recs.append(rec)
for rho in np.linspace(0, 0.6, 61):
    rec = dict(model="averaging", rho=rho, phi=rho, nhalf=(1 - rho) / rho if rho > 0 else np.inf)
    for dn, Ns in DESIGNS.items():
        e = avg_e(Ns, rho); rec[f"delta[{dn}]"] = slope0(Ns, e); rec[f"rho_eff[{dn}]"] = rho_eff(Ns, e)
    recs.append(rec)
sw = pd.DataFrame(recs); sw.to_csv(os.path.join(OUT, "parameter_sweep.csv"), index=False)
col = "delta[medium (1, 3, 5, 9, 17)]"
summ = []
for m_ in ["shared_cue", "correlated", "averaging"]:
    d = sw[sw.model == m_]
    s = dict(model=m_, draws=len(d), spearman_phi_delta=spearmanr(d.phi, d[col]).correlation)
    band = d[(d[col] > -0.55) & (d[col] < -0.43)]
    if len(band) > 1: s.update(band_n=len(band), band_phi_median=band.phi.median(), band_phi_p05=band.phi.quantile(0.05), band_phi_p95=band.phi.quantile(0.95))
    if m_ == "shared_cue": s.update(peaked=int((d["shape"] == "peaked").sum()))
    if m_ == "correlated": s.update(non_monotone=int((d.monotone == False).sum()))
    # design dependence: ratio of wide- to medium-design values
    big = d[col].abs() > 0.05; rm = d["rho_eff[medium (1, 3, 5, 9, 17)]"]
    s.update(delta_wide_over_medium_median=float(np.median(d.loc[big, "delta[wide (odd 1-51)]"] / d.loc[big, col])),
             delta_narrow_over_medium_median=float(np.median(d.loc[big, "delta[narrow (1, 3)]"] / d.loc[big, col])),
             rho_wide_over_medium_median=float(np.median(d.loc[rm.abs() > 0.01, "rho_eff[wide (odd 1-51)]"] / rm[rm.abs() > 0.01])),
             rho_narrow_over_medium_median=float(np.median(d.loc[rm.abs() > 0.01, "rho_eff[narrow (1, 3)]"] / rm[rm.abs() > 0.01])))
    if m_ == "shared_cue": s.update(peaked_with_both_cues_above_half=int(((d["shape"] == "peaked") & (d.p * d.rL > 0.5)).sum()))
    summ.append(s)
pd.DataFrame(summ).to_csv(os.path.join(OUT, "sweep_summary.csv"), index=False)
print(pd.DataFrame(summ).round(3).to_string(index=False))

# ---------------------------------------------------------------- 3. design dependence of the averaging model
dd = []
designs_emp = {"1-3 (product matching)": np.array([1, 2, 3.]), "1-16": np.arange(1, 17.), "1-50 (robots)": np.arange(1, 51.),
               "5-25 (live crowd)": np.array([5, 10, 15, 20, 25.]), "5-1,400": np.array([5, 10, 15, 20, 25, 1400.])}
for rho in [0.05, 0.1, 0.2, 0.3]:
    for dn, Ns in designs_emp.items():
        dd.append(dict(rho=rho, design=dn, delta=slope0(Ns, avg_e(Ns, rho)), rho_eff=rho_eff(Ns, avg_e(Ns, rho)),
                       retained_10x=float((1 + (Ns[0] - 1) * rho) / (1 + (10 * Ns[0] - 1) * rho))))
pd.DataFrame(dd).to_csv(os.path.join(OUT, "design_dependence_averaging.csv"), index=False)

# ---------------------------------------------------------------- 4. identifiability examples
def plur_wr(q, N):
    """Plurality accuracy (random ties) of N independent draws from answer distribution q; correct option 0."""
    m = len(q); out = 0.0
    for S in itertools.product(range(N + 1), repeat=m - 1):
        s0 = N - sum(S)
        if s0 < 0: continue
        cnt = np.array((s0,) + S); mx = cnt.max()
        if cnt[0] < mx: continue
        lp = gammaln(N + 1) - gammaln(cnt + 1).sum() + np.sum(cnt * np.log(np.maximum(q, 1e-300)))
        out += np.exp(lp) / (cnt == mx).sum()
    return out
from scipy.interpolate import PchipInterpolator
_dg = np.concatenate([np.linspace(0, 1, 201), np.linspace(1.01, 9, 800)]); _x = np.linspace(-12, 16, 6001); _w = np.gradient(_x)
_pg4 = np.array([np.sum(norm.pdf(_x - d) * norm.cdf(_x) ** 3 * _w) for d in _dg]); _pg4[0] = 0.25
_inv4 = PchipInterpolator(_pg4, _dg)
def d4(p): return _inv4(np.clip(p, 0.25 + 1e-9, _pg4.max() - 1e-12))
ex = []
def add(name, independent, phi, Ns, e, limit, note):
    ex.append(dict(example=name, members_independent=independent, phi=phi, design=f"{int(Ns[0])}-{int(Ns[-1])}",
                   delta=slope0(Ns, e), limit_accuracy=limit, note=note))
Ns = MED.astype(float)
# (a) independent estimates with a common bias
rho = 0.2; add("Averaged estimates, independent errors with a common bias (b^2 = 0.2 MSE)", "yes", np.nan, Ns,
               avg_e(Ns, rho), np.nan, "MSE(N) = b^2 + s^2/N is identical to correlated errors with rho = b^2/(b^2 + s^2)")
# (b) heterogeneous difficulty, conditionally independent voters
pv, wv = np.array([0.90, 0.55]), np.array([0.5, 0.5]); abar = pv @ wv
A = np.array([wv @ np.array([maj(int(N), p) for p in pv]) for N in Ns])
add("Choices, conditionally independent members, items of two difficulties (0.90, 0.55)", "given the item",
    (wv @ pv ** 2 - abar ** 2) / (abar * (1 - abar)), Ns, e_cat(Ns, A, abar), 1.0, "every item is solved as N grows")
# (c) concentrated wrong answers, four options, independent members
a4 = 0.69597; Ns4 = np.arange(1, 11.)
Aconc = np.array([plur_wr(np.array([a4, 0.9 * (1 - a4), 0.05 * (1 - a4), 0.05 * (1 - a4)]), int(N)) for N in Ns4])
Bunif = np.array([plur_wr(np.array([a4] + [(1 - a4) / 3] * 3), int(N)) for N in Ns4])
Ne4 = np.where(Ns4 == 2, 1, Ns4)
e4 = 2 * np.log(d4(Aconc)) - 2 * np.log(d4(Bunif))
k = Ns4 != 2
ex.append(dict(example="Four options, independent members, wrong answers 90:5:5 (accuracy 0.696)", members_independent="yes",
               phi=0.0, design="1-10", delta=slope0(Ne4[k], e4[k]), limit_accuracy=1.0,
               note="benchmark assumes wrong answers spread evenly"))
# (d) equal mean accuracy and equal pairwise correlation, different higher moments
for pv, wv, lab in [(np.array([0.45, 0.85]), np.array([0.5, 0.5]), "items 0.45/0.85 (equal shares)"),
                    (np.array([0.25, 0.75]), np.array([0.2, 0.8]), "items 0.25/0.75 (shares 0.2/0.8)")]:
    abar = pv @ wv; A = np.array([wv @ np.array([maj(int(N), p) for p in pv]) for N in Ns])
    lim = float(wv @ (pv > 0.5))
    add(f"Mean accuracy 0.65 and phi = 0.176: {lab}", "given the item", (wv @ pv ** 2 - abar ** 2) / (abar * (1 - abar)),
        Ns, e_cat(Ns, A, abar), lim, "same mean and pairwise correlation")
# (e) group-level lapse
for eps in [0.01, 0.03]:
    a = 0.75; A = np.array([(1 - eps) * maj(int(N), a) + eps / 2 for N in Ns])
    add(f"Independent members (0.75); group decision random with probability {eps}", "yes", 0.0, Ns, e_cat(Ns, A, a),
        1 - eps / 2, "a lapse at the group level caps accuracy")
# (f) member accuracy declining with group size (interference, dilution of effort)
a = 0.75; A = np.array([maj(int(N), 0.75 - 0.04 * np.log(N)) for N in Ns])
add("Independent members whose accuracy falls with size, a(N) = 0.75 - 0.04 ln N", "yes", 0.0, Ns, e_cat(Ns, A, a), np.nan,
    "competence changes with N")
# (g) following one random member
A = np.full(len(Ns), 0.75); add("Group follows one randomly chosen member (accuracy 0.75)", "yes", 0.0, Ns, e_cat(Ns, A, 0.75),
                                0.75, "aggregation discards the other members")
exd = pd.DataFrame(ex); exd.to_csv(os.path.join(OUT, "identifiability_examples.csv"), index=False)
print(exd[["example", "phi", "design", "delta", "limit_accuracy"]].round(3).to_string(index=False))
print(pd.DataFrame(dd).round(3).to_string(index=False))
