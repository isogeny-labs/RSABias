"""Per-key checks, with thresholds calibrated per curve instead of borrowed.

badkeys' ``rsabias`` flags a modulus whose set-bit percentage is more than
10-17 points from 50. Porting that band to EC keys unchanged is wrong, and the
table below says by how much: the band is a *percentage*, an EC key is three to
sixteen times shorter than an RSA modulus, so the same band is a far looser
constraint in absolute bits. Exact false-positive rates, computed in
``workspace:docs/notes/eccbias-20261228/analysis/hamming_thresholds.py``:

    curve        badkeys t=17        t for 1e-6   t for 1e-9
    p192         4.764e-06           19           23
    p224         8.845e-07           17           21
    p256         1.678e-07           16           20
    p384         1.220e-10           13           17
    p521         1.107e-13           12           15
    (for reference, where badkeys applies the rule: RSA-2048 at t=10 is 1.5e-16)

So the ported rule would fire on about 1 in 210 000 sound P-192 keys, against
1 in 7e15 for the RSA case it was tuned on. ``HAMMING_THRESHOLD`` is therefore
indexed by curve and by the false-positive rate the caller is willing to accept.

What these checks can and cannot do is the point of the study: a single EC key
carries essentially no origin information, so ``hamming_bias`` is a
corruption/vanity check, never an attribution. Use
:mod:`eccbias.core.eccorpus` to test a *corpus* against the exact null.
"""
import math

from .ecfeatures import extract

#: threshold on |percentage of set bits - 50| per curve, by target FPR.
#: Computed exactly, not fitted; see the module docstring.
HAMMING_THRESHOLD = {
    "p192": {1e-6: 18, 1e-9: 22},
    "p224": {1e-6: 16, 1e-9: 20},
    "p256": {1e-6: 15, 1e-9: 19},
    "p384": {1e-6: 13, 1e-9: 16},
    "p521": {1e-6: 11, 1e-9: 14},
    "secp256k1": {1e-6: 15, 1e-9: 19},
}
DEFAULT_FPR = 1e-9


def _pct(v, bits):
    return bin(v).count("1") * 100 // bits if bits else 0


def hamming_bias(key, fpr=DEFAULT_FPR):
    """Flag a key whose coordinate set-bit percentage is implausibly far from 50.

    Returns False when nothing is wrong, else a dict naming the offending part.
    Reports the private scalar too when it is available.
    """
    t = HAMMING_THRESHOLD[key.curve][fpr]
    bits = key.field_bits
    findings = []
    for part, value, width in (("x", key.x, bits), ("y", key.y, bits),
                               ("d", key.d, key.order.bit_length())):
        if value is None:
            continue
        pct = _pct(value, width)
        # Symmetric in both tails. This was once written as
        #   not (50 - t < pct <= 50 + t)
        # which fires at pct == 50 - t but not at pct == 50 + t; with the
        # integer percentage that one-step asymmetry raised the real
        # false-positive rate by 10.9x on P-256 and 15.9x on P-384 at the same
        # threshold, so the table no longer meant what it said. Found by
        # cross-checking against an independent Rust implementation.
        if abs(pct - 50) > t:
            findings.append({"part": part, "biaspct": pct})
    if not findings:
        return False
    return {"subtest": "hamming", "threshold": t, "target_fpr": fpr,
            "findings": findings}


def clamped_scalar(key):
    """Clamping signature of ONE scalar: low 3 bits clear and the top bit set.

    NOT a per-key check, and deliberately not in :data:`DEFAULT_CHECKS`. A sound
    uniform scalar satisfies this by chance with probability 1/8 * 1/2 = 1/16,
    so on its own it is a 6.25 % false-positive rate -- useless as a verdict and
    actively misleading in a report. (An earlier revision did ship it as a
    default check; the test suite caught it at a 1-in-6 failure rate over three
    keys, which is exactly the arithmetic above.)

    Clamping is real and it is the one EC scalar structure that is a hard
    fingerprint, but it is only visible over a *corpus*: see
    :func:`eccbias.core.eccorpus.test_corpus`, where it shows up as exactly
    3 bits/key on ``low3`` and 1 bit/key on ``msb``. On Curve25519 clamping is
    mandated by the curve anyway, so even then it identifies the protocol, not
    the library.

    Returns the raw indicator so a corpus-level caller can aggregate it.
    """
    if not key.has_private():
        return False
    L = key.order.bit_length()
    if (key.d & 7) == 0 and ((key.d >> (L - 1)) & 1):
        return {"subtest": "clamped_indicator", "low3": 0, "msb": 1,
                "per_key_false_positive_rate": 1 / 16,
                "note": "indicator only; a single key proves nothing. "
                        "Aggregate over a corpus with eccorpus.test_corpus."}
    return False


def short_scalar(key, max_bits=None, fpr=DEFAULT_FPR):
    """Flag a private scalar materially shorter than the group order.

    The EC analogue of badkeys' ``rsasmalld``: a short scalar is directly
    attackable by a bounded kangaroo/BSGS search. Needs the private key; to
    find the same thing from a public key alone use
    :func:`eccbias.core.ecsmalld.search_small_scalar`.

    The default cut is derived from ``fpr``, not picked by eye. A uniform
    scalar is short by at least k bits with probability about 2**-k, so k is
    ceil(-log2(fpr)): 30 bits at 1e-9, 20 at 1e-6. An earlier revision cut at
    8 bits, a 1-in-256 per-key false-positive rate, which made a 400-key report
    fail four runs in five -- the same mistake as porting badkeys' RSA Hamming
    band to a 256-bit curve.
    """
    if not key.has_private():
        return False
    L = key.order.bit_length()
    if max_bits is None:
        k = int(math.ceil(-math.log2(fpr)))
        max_bits = L - k
    if key.d.bit_length() <= max_bits:
        return {"subtest": "shortscalar", "scalar_bits": key.d.bit_length(),
                "order_bits": L, "missing_bits": L - key.d.bit_length(),
                "target_fpr": fpr}
    return False


ALL_CHECKS = {
    "hamming_bias": hamming_bias,
    "clamped_scalar": clamped_scalar,
    "short_scalar": short_scalar,
}

#: Checks whose per-key false-positive rate is low enough to report as a
#: verdict. ``clamped_scalar`` is excluded on purpose: see its docstring.
DEFAULT_CHECKS = ("hamming_bias", "short_scalar")


def check(key, checks=None, **kw):
    """Run the per-key checks; returns {name: finding} for those that fired.

    Defaults to :data:`DEFAULT_CHECKS`. Pass ``checks=list(ALL_CHECKS)`` to
    include the indicator-only checks, and read their false-positive rates
    before believing a hit.
    """
    names = list(checks) if checks else list(DEFAULT_CHECKS)
    out = {}
    for name in names:
        fn = ALL_CHECKS[name]
        res = fn(key, **kw) if name in ("hamming_bias", "short_scalar") else fn(key)
        if res:
            out[name] = res
    return out
