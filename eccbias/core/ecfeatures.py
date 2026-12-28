"""Features of an EC key, and the exact null distribution of each.

Where ``rsabias`` reads structure a prime *search* leaves behind, an EC private
key is a single draw from [1, n-1]. So every private feature here has an exact
closed-form null (``ecnulls``) and the interesting quantity is not "which source
does this match" but "how far is this from uniform, and how far could we even
see". Public features -- all a certificate exposes -- have no closed form,
because the valid abscissae are the x with x^3+ax+b a square, so they are
tested against a reference sample instead.

Feature names and semantics are frozen: they are the ones the study
``workspace:docs/notes/eccbias-20261228`` measured.
"""
from . import ecnulls

PRIVATE_FEATURES = ("msb", "top4", "bitlen_deficit", "low3", "low8",
                    "mod3", "mod5", "mod7", "popcount_d")
PUBLIC_FEATURES = ("popcount_x", "popcount_y", "top8_x", "low8_x")
ALL_FEATURES = PRIVATE_FEATURES + PUBLIC_FEATURES


def extract(key, features=ALL_FEATURES):
    """Feature values for one :class:`~eccbias.core.eckey.ECKey`.

    Private features are omitted when the key has no scalar, rather than being
    faked: a certificate simply does not carry them.
    """
    L = key.order.bit_length()
    out = {}
    for f in features:
        if f in PRIVATE_FEATURES:
            if not key.has_private():
                continue
            d = key.d
            out[f] = {
                "msb": lambda: (d >> (L - 1)) & 1,
                "top4": lambda: d >> (L - 4),
                "bitlen_deficit": lambda: min(L - d.bit_length(), 7),
                "low3": lambda: d & 7,
                "low8": lambda: d & 255,
                "mod3": lambda: d % 3,
                "mod5": lambda: d % 5,
                "mod7": lambda: d % 7,
                "popcount_d": lambda: bin(d).count("1"),
            }[f]()
        elif f in PUBLIC_FEATURES:
            out[f] = {
                "popcount_x": lambda: bin(key.x).count("1"),
                "popcount_y": lambda: bin(key.y).count("1"),
                "top8_x": lambda: key.x >> max(0, key.x.bit_length() - 8) if key.x else 0,
                "low8_x": lambda: key.x & 255,
            }[f]()
        else:
            raise KeyError(f)
    return out


def exact_null_pmf(feature, order):
    """Exact pmf of a private feature for d uniform on [1, order-1]."""
    if feature == "msb":
        return [float(v) for v in ecnulls.msb_pmf(order)]
    if feature == "top4":
        return [float(v) for v in ecnulls.topbits_pmf(order, 4)]
    if feature == "bitlen_deficit":
        return [float(v) for v in ecnulls.bitlen_deficit_pmf(order)]
    if feature == "low3":
        return [float(v) for v in ecnulls.low_bits_pmf(order, 3)]
    if feature == "low8":
        return [float(v) for v in ecnulls.low_bits_pmf(order, 8)]
    if feature.startswith("mod"):
        return [float(v) for v in ecnulls.residue_pmf(order, int(feature[3:]))]
    if feature == "popcount_d":
        return [float(v) for v in ecnulls.popcount_pmf(order)]
    raise KeyError(f"no closed-form null for {feature!r}")
