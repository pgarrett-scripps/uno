"""Significance tests on fixed protein abundances. Values are never changed here.

Abundances Y are log2, groups x runs, NaN = missing. `cond` maps condition -> run columns.
  welch          two-sided Welch t (the baseline; same numbers as the paper's metric module)
  moderated      limma: one variance per group from all conditions, shrunk to a common prior
  deqms          the same with the prior variance a smooth function of the peptide count
  agreement      moderated variance of the runs plus the moderated variance of the group's
                 peptide fold changes over their number, Satterthwaite degrees of freedom
Each returns (effect, standard error, degrees of freedom); `pvalue` tests effect = 0, or
|effect| <= lfc in the way limma's treat does."""
import numpy as np
from scipy import special, stats
from statsmodels.nonparametric.smoothers_lowess import lowess


def trigamma_inverse(x):
    """Solve trigamma(y) = x by limma's Newton iteration."""
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        t = special.polygamma(1, y)
        step = t * (1 - t / x) / special.polygamma(2, y)
        y += step
        if -step / y < 1e-8:
            break
    return y


def squeeze(var, df, trend=None):
    """Empirical-Bayes variances: (posterior variance, prior df). `trend` = covariate for DEqMS."""
    var, df = np.asarray(var, float), np.asarray(df, float)
    ok = (df > 0) & np.isfinite(var)
    v = np.maximum(np.where(ok, var, np.nan), 1e-5 * np.nanmedian(var[ok]))
    z, half = np.log(v[ok]), df[ok] / 2
    if trend is None:
        centre = np.full(ok.sum(), np.mean(z - special.digamma(half) + np.log(half)))
        spread = np.var(z - special.digamma(half) + np.log(half), ddof=1)
        prior = np.full(len(var), centre[0])
    else:
        x = np.log2(trend)
        fit = lowess(z, x[ok], frac=0.75, it=3, return_sorted=True)
        ux, first = np.unique(fit[:, 0], return_index=True)
        smooth = np.interp(x, ux, fit[first, 1])
        spread = np.mean((z - smooth[ok]) ** 2)
        prior = smooth - np.mean(special.digamma(half) - np.log(half))
    left = spread - np.mean(special.polygamma(1, half))
    if left > 0:
        d0 = 2 * trigamma_inverse(left)
        s0 = np.exp(prior + special.digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s0 = np.inf, np.exp(prior)
    if np.isinf(d0):
        return s0, d0
    return (d0 * s0 + np.where(ok, df * np.nan_to_num(v), 0)) / (d0 + np.where(ok, df, 0)), d0


def residual_variance(Y, cond):
    """Pooled within-condition variance of each group and its degrees of freedom."""
    ss, df = np.zeros(len(Y)), np.zeros(len(Y))
    for c in cond.values():
        x = Y[:, c]
        n = np.isfinite(x).sum(1)
        m = np.where(n > 0, np.nansum(x, 1) / np.maximum(n, 1), 0)
        ss += np.nansum((x - m[:, None]) ** 2, 1)
        df += np.maximum(n - 1, 0)
    return np.where(df > 0, ss / np.maximum(df, 1), np.nan), df


def effect(Y, lo, hi):
    n1, n2 = np.isfinite(Y[:, lo]).sum(1), np.isfinite(Y[:, hi]).sum(1)
    d = np.nansum(Y[:, hi], 1) / np.maximum(n2, 1) - np.nansum(Y[:, lo], 1) / np.maximum(n1, 1)
    return d, n1, n2


def welch(Y, cond, lo, hi, **_):
    d, n1, n2 = effect(Y, lo, hi)
    a, b = np.nanvar(Y[:, lo], 1, ddof=1) / n1, np.nanvar(Y[:, hi], 1, ddof=1) / n2
    with np.errstate(all="ignore"):
        df = (a + b) ** 2 / (a**2 / (n1 - 1) + b**2 / (n2 - 1))
    return d, np.sqrt(a + b), df


def _run_part(Y, cond, lo, hi, counts, trend):
    d, n1, n2 = effect(Y, lo, hi)
    var, df = residual_variance(Y, cond)
    post, d0 = squeeze(var, df, counts if trend else None)
    return d, post * (1 / n1 + 1 / n2), np.minimum(df + d0, df.sum())


def moderated(Y, cond, lo, hi, counts=None, **_):
    d, v, df = _run_part(Y, cond, lo, hi, counts, False)
    return d, np.sqrt(v), df


def deqms(Y, cond, lo, hi, counts=None, **_):
    d, v, df = _run_part(Y, cond, lo, hi, counts, True)
    return d, np.sqrt(v), df


def peptide_changes(peptides, lo, hi):
    """Per group: one fold change per peptide (its features averaged), needing two runs a side."""
    out = []
    for group in peptides:
        change = {}
        for name, x in group:
            a, b = x[lo], x[hi]
            if np.isfinite(a).sum() >= 2 and np.isfinite(b).sum() >= 2:
                change.setdefault(name, []).append(np.nanmean(b) - np.nanmean(a))
        out.append(np.array([np.mean(v) for v in change.values()]))
    return out


def agreement(Y, cond, lo, hi, counts=None, peptides=None, **_):
    d, v, df = _run_part(Y, cond, lo, hi, counts, False)
    changes = peptide_changes(peptides, lo, hi)
    n = np.array([len(c) for c in changes])
    var = np.array([np.var(c, ddof=1) if len(c) > 1 else np.nan for c in changes])
    post, d0 = squeeze(var, np.maximum(n - 1, 0))
    dfp = np.maximum(n - 1, 0) + d0
    w = post / np.maximum(n, 1)
    return d, np.sqrt(v + w), (v + w) ** 2 / (v**2 / df + w**2 / dfp)


def pvalue(d, se, df, lfc=0.0):
    with np.errstate(all="ignore"):
        if lfc:  # limma::treat
            p = stats.t.sf((np.abs(d) - lfc) / se, df) + stats.t.sf((np.abs(d) + lfc) / se, df)
        else:
            p = 2 * stats.t.sf(np.abs(d) / se, df)
    return np.where(np.isfinite(p), p, np.where(d == 0, 1.0, 0.0))


ARMS = {"1 welch": (welch, 0), "2 moderated": (moderated, 0), "3 deqms": (deqms, 0), "4 agreement": (agreement, 0)}


def selftest():
    rng = np.random.default_rng(1)
    assert abs(special.polygamma(1, trigamma_inverse(0.3)) - 0.3) < 1e-9
    # Prior of 6 df and variance 0.04 must be recovered; null p-values must be uniform.
    n, d0, s0 = 20000, 6.0, 0.04
    sig2 = s0 * d0 / rng.chisquare(d0, n)
    Y = rng.normal(0, np.sqrt(sig2)[:, None], (n, 12))
    cond = {"a": [0, 1, 2, 3], "b": [4, 5, 6, 7], "c": [8, 9, 10, 11]}
    var, df = residual_variance(Y, cond)
    _, est = squeeze(var, df)
    counts = rng.integers(2, 20, n)
    print(f"prior df: true {d0}, estimated {est:.2f}; DEqMS prior df {squeeze(var, df, counts)[1]:.2f}")
    assert abs(est - d0) < 0.6
    pep_sd = 0.3
    peptides = [[(j, Y[g] + rng.normal(0, 0.0, 12) + (np.arange(12) // 4) * 0 + np.repeat(rng.normal(0, pep_sd, 3), 4)) for j in range(counts[g])] for g in range(3000)]
    for name, (f, _) in ARMS.items():
        m = 3000 if name.startswith("4") else n
        p = pvalue(*f(Y[:m], cond, cond["a"], cond["b"], counts=counts[:m], peptides=peptides))
        print(f"{name}: null p < 0.05 in {np.mean(p < 0.05):.2%}, < 0.001 in {np.mean(p < 0.001):.3%}")
        assert np.mean(p < 0.05) < 0.06
    # A variance that falls with the peptide count: DEqMS must follow it, plain limma cannot.
    sig2 = 0.4 / counts * d0 / rng.chisquare(d0, n)
    Y = rng.normal(0, np.sqrt(sig2)[:, None], (n, 12))
    for name in ("2 moderated", "3 deqms"):
        p = pvalue(*ARMS[name][0](Y, cond, cond["a"], cond["b"], counts=counts))
        print(f"{name}, variance 0.4/count: null p < 0.05 at 2-3 peptides {np.mean(p[counts <= 3] < 0.05):.1%}, at 15+ {np.mean(p[counts >= 15] < 0.05):.1%}")
    # treat: at a true effect equal to the bound the error rate stays at or below nominal.
    Y = rng.normal(0, 0.2, (n, 12))
    Y[:, 4:8] += np.log2(1.2)
    p = pvalue(*moderated(Y, cond, cond["a"], cond["b"]), lfc=np.log2(1.2))
    print(f"treat at the bound: p < 0.05 in {np.mean(p < 0.05):.2%}")
    assert np.mean(p < 0.05) < 0.06
    w = stats.ttest_ind(Y[:, :4], Y[:, 4:8], axis=1, equal_var=False).pvalue
    assert np.allclose(w, pvalue(*welch(Y, cond, cond["a"], cond["b"])))
    print("Welch equals scipy; self-test passed")


if __name__ == "__main__":
    selftest()
