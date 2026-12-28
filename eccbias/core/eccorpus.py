"""Corpus-level bias test: the thing EC keys actually support.

A single EC key carries essentially no origin information, so the per-key
checks in :mod:`eccbias.core.eccheck` can only catch gross corruption. A
*corpus* from one source is different: with N keys, a deviation of d bits of
Kullback-Leibler divergence per key accumulates, and the exact nulls in
:mod:`eccbias.core.ecnulls` give a test with no reference sample at all.

This is the module to point at a batch of keys from one smartcard, one HSM or
one library build. It answers "is this generator's output distinguishable from
uniform, and how small a deviation could this many keys have revealed".
"""
import math

from .ecfeatures import PRIVATE_FEATURES, PUBLIC_FEATURES, exact_null_pmf, extract


def pool_keys(pmf, n, min_expected=5.0):
    """Categories kept un-pooled: a function of the null pmf and N only."""
    return [i for i, p in enumerate(pmf) if p * n >= min_expected]


def _pool(pmf, counts, n, keep):
    probs = [pmf[i] for i in keep]
    obs = [counts.get(i, 0) for i in keep]
    tail_p, tail_c = 1.0 - sum(probs), n - sum(obs)
    if tail_p > 0 or tail_c > 0:
        probs.append(max(tail_p, 0.0))
        obs.append(tail_c)
    return probs, obs


def g_statistic(probs, obs):
    n = sum(obs)
    g = 0.0
    df = -1
    for p, c in zip(probs, obs):
        if p <= 0:
            continue
        df += 1
        if c > 0:
            g += 2.0 * c * math.log(c / (p * n))
    return g, max(df, 0)


def _chi2_sf(x, df):
    """Upper tail of chi-square. Uses scipy when present, else a series."""
    try:
        from scipy import stats
        return float(stats.chi2.sf(x, df))
    except ImportError:
        pass
    if df <= 0:
        return 1.0
    # regularised upper incomplete gamma Q(df/2, x/2) by series / continued fraction
    a, xx = df / 2.0, x / 2.0
    if xx < a + 1.0:
        term, s, n = 1.0 / a, 1.0 / a, 0
        while abs(term) > abs(s) * 1e-15 and n < 10000:
            n += 1
            term *= xx / (a + n)
            s += term
        return max(0.0, min(1.0, 1.0 - s * math.exp(-xx + a * math.log(xx) - math.lgamma(a))))
    b, c, d, h = xx + 1.0 - a, 1e300, 1.0 / (xx + 1.0 - a), 1.0 / (xx + 1.0 - a)
    for i in range(1, 10000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-300:
            d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return max(0.0, min(1.0, h * math.exp(-xx + a * math.log(xx) - math.lgamma(a))))


def kl_bits(probs, obs):
    """Plug-in KL(empirical || null), bits per key. Biased up by ~(k-1)/(2N ln2)."""
    n = sum(obs)
    t = 0.0
    for p, c in zip(probs, obs):
        if c > 0 and p > 0:
            q = c / n
            t += q * math.log2(q / p)
    return t


def kl_floor(k_categories, n):
    """Expected plug-in KL when the sample really does come from the null.

    The reference a measured KL must beat: (k-1)/(2 N ln 2) bits, from the
    chi-square expectation of the plug-in estimator. Zero is the wrong
    reference.
    """
    return (k_categories - 1) / (2.0 * n * math.log(2)) if n else float("inf")


def test_corpus(keys, alpha=0.05, features=None):
    """Test a corpus of keys from one source against the exact uniform null.

    ``keys`` is an iterable of :class:`~eccbias.core.eckey.ECKey` on one curve.
    Only private features are tested: the public ones have no closed-form null
    and need a matched reference sample (see the study note).

    Returns a dict with one entry per feature plus a Bonferroni verdict.
    """
    keys = list(keys)
    if not keys:
        raise ValueError("empty corpus")
    curves = {k.curve for k in keys}
    if len(curves) != 1:
        raise ValueError(f"corpus mixes curves: {sorted(curves)} -- test each separately")
    if not all(k.has_private() for k in keys):
        raise ValueError("corpus-level testing needs private scalars; "
                         "a certificate carries no scalar")
    curve = curves.pop()
    order = keys[0].order
    feats = tuple(features) if features else PRIVATE_FEATURES
    n = len(keys)

    counts = {f: {} for f in feats}
    for k in keys:
        fv = extract(k, feats)
        for f in feats:
            counts[f][fv[f]] = counts[f].get(fv[f], 0) + 1

    m = len(feats)
    alpha_corrected = alpha / m
    out = {"curve": curve, "n_keys": n, "features": list(feats),
           "alpha": alpha, "m_tests": m, "alpha_corrected": alpha_corrected,
           "results": {}}
    flagged = []
    for f in feats:
        pmf = exact_null_pmf(f, order)
        keep = pool_keys(pmf, n)
        probs, obs = _pool(pmf, counts[f], n, keep)
        g, df = g_statistic(probs, obs)
        p = _chi2_sf(g, df) if df > 0 else 1.0
        kl = kl_bits(probs, obs)
        floor = kl_floor(len(probs), n)
        sig = bool(df > 0 and p < alpha_corrected)
        out["results"][f] = {
            "G": g, "df": df, "p": p,
            "has_resolution": bool(df > 0),
            "n_categories": len(probs),
            "kl_bits_plugin": kl, "kl_bits_floor": floor,
            "kl_bits_excess": max(0.0, kl - floor),
            "significant": sig,
        }
        if sig:
            flagged.append(f)
    out["flagged_features"] = flagged
    out["verdict"] = ("biased on " + ", ".join(flagged)) if flagged else \
                     "within the uniform null at this N"
    # smallest per-key deviation this corpus size could resolve on a 1-bit
    # feature, at 5 sigma: |dp| = 2.5/sqrt(N), KL ~ 2.885 * dp^2
    dp = 2.5 / math.sqrt(n)
    out["resolution_bits_per_key_1bit_feature"] = 2.885 * dp * dp
    return out
