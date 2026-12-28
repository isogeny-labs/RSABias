"""Exact null distributions for features of a uniform EC private scalar.

A scalar drawn correctly is uniform on [1, n-1]. Every feature below therefore
has an exact closed-form or DP-computable null pmf -- no sampling noise. Only
popcount of the public x-coordinate has no closed form (the valid abscissae are
the x with x^3+ax+b a square), so that one uses an empirical null arm.
"""
from fractions import Fraction


def _count_le(n, pred_bits):
    raise NotImplementedError


def popcount_pmf(order):
    """Exact pmf of popcount(d) for d uniform on [1, order-1], as Fractions.

    Digit DP over the bits of (order-1): counts integers in [0, order-1] by
    popcount, then removes d = 0.
    """
    hi = order - 1                      # inclusive upper bound
    L = hi.bit_length()
    # counts[w] = #{0 <= v <= hi : popcount(v) == w}
    counts = [0] * (L + 1)
    ones_so_far = 0
    for i in range(L - 1, -1, -1):
        if (hi >> i) & 1:
            # fix this bit to 0, remaining i bits free
            for j in range(i + 1):
                counts[ones_so_far + j] += _binom(i, j)
            ones_so_far += 1
    counts[ones_so_far] += 1            # v == hi itself
    counts[0] -= 1                      # drop d = 0
    total = order - 1
    assert sum(counts) == total, (sum(counts), total)
    return [Fraction(c, total) for c in counts]


_BINOM_CACHE = {}


def _binom(n, k):
    if k < 0 or k > n:
        return 0
    key = (n, k)
    v = _BINOM_CACHE.get(key)
    if v is None:
        num, den = 1, 1
        for i in range(min(k, n - k)):
            num *= n - i
            den *= i + 1
        v = num // den
        _BINOM_CACHE[key] = v
    return v


def residue_pmf(order, m):
    """Exact pmf of d mod m for d uniform on [1, order-1]."""
    total = order - 1
    # #{1 <= d <= order-1 : d % m == r}
    counts = []
    for r in range(m):
        if r == 0:
            c = (order - 1) // m
        else:
            c = (order - 1 - r) // m + 1 if r <= order - 1 else 0
        counts.append(c)
    assert sum(counts) == total, (sum(counts), total)
    return [Fraction(c, total) for c in counts]


def low_bits_pmf(order, k):
    """Exact pmf of (d & (2^k - 1))."""
    return residue_pmf(order, 1 << k)


def topbits_pmf(order, k):
    """Exact pmf of d >> (bitlen(order) - k) for d uniform on [1, order-1]."""
    L = order.bit_length()
    shift = L - k
    total = order - 1
    counts = []
    for v in range(1 << k):
        lo_bound = v << shift                       # smallest d with this prefix
        hi_bound = ((v + 1) << shift) - 1           # largest
        lo_bound = max(lo_bound, 1)
        hi_bound = min(hi_bound, order - 1)
        counts.append(max(0, hi_bound - lo_bound + 1))
    assert sum(counts) == total, (sum(counts), total)
    return [Fraction(c, total) for c in counts]


def msb_pmf(order):
    """Exact pmf of bit (bitlen(order)-1) of d."""
    return topbits_pmf(order, 1)


def bitlen_deficit_pmf(order, cap=7):
    """Exact pmf of min(bitlen(order) - bitlen(d), cap)."""
    L = order.bit_length()
    total = order - 1
    counts = [0] * (cap + 1)
    for b in range(1, L + 1):                       # bitlen(d) == b
        lo_bound = max(1, 1 << (b - 1))
        hi_bound = min((1 << b) - 1, order - 1)
        if hi_bound < lo_bound:
            continue
        c = hi_bound - lo_bound + 1
        counts[min(L - b, cap)] += c
    assert sum(counts) == total, (sum(counts), total)
    return [Fraction(c, total) for c in counts]
