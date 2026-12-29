"""Recover a small private scalar from a public key alone.

This is the one bias-style check that really does work on certificate input,
and it is the EC analogue of badkeys' ``rsasmalld`` (Wiener's attack on a small
RSA d). Everything else in :mod:`eccbias` needs the private key or a corpus,
because a public point from a uniform scalar is a uniform group element and
carries nothing.

A scalar is "small" here if it lies in [1, 2^bits). Baby-step/giant-step finds
it in about 2^(bits/2) group operations and 2^(bits/2) stored points, so the
default bound of 40 bits costs ~2^20 steps -- a second or so. Raise ``bits``
only with the memory in mind: 48 bits needs ~16.8 million stored points.

A hit is a real finding: it means the key's private scalar is recoverable by
anyone, usually because a counter, a test vector or a broken RNG was used.
"""
from cryptography.hazmat.primitives.asymmetric import ec

from .eckey import CURVES, ECKey

# short Weierstrass parameters, a = -3 for the NIST curves
_P = {
    "p192": (0xfffffffffffffffffffffffffffffffeffffffffffffffff,
             0x64210519e59c80e70fa7e9ab72243049feb8deecc146b9b1),
    "p224": (0xffffffffffffffffffffffffffffffff000000000000000000000001,
             0xb4050a850c04b3abf54132565044b0b7d7bfd8ba270b39432355ffb4),
    "p256": (0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff,
             0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b),
    "p384": (0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffeffffffff0000000000000000ffffffff,
             0xb3312fa7e23ee7e4988e056be3f82d19181d9c6efe8141120314088f5013875ac656398d8a2ed19d2a85c8edd3ec2aef),
    "p521": (0x1ff, 0x51),   # placeholder, replaced below
    "secp256k1": (0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f, 7),
}
_P["p521"] = (
    0x1ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff,
    0x0051953eb9618e1c9a1f929a21a0b68540eea2da725b99b315f3b8b489918ef109e156193951ec7e937b1652c0bd3bb1bf073573df883d2c34f1ef451fd46b503f00,
)
_A = {c: (-3) % _P[c][0] for c in _P}
_A["secp256k1"] = 0


def _curve_cls(curve):
    return {"p192": ec.SECP192R1, "p224": ec.SECP224R1, "p256": ec.SECP256R1,
            "p384": ec.SECP384R1, "p521": ec.SECP521R1,
            "secp256k1": ec.SECP256K1}[curve]


def _generator(curve):
    """G as (x, y), taken from the library rather than hardcoded."""
    pn = ec.derive_private_key(1, _curve_cls(curve)()).public_key().public_numbers()
    return pn.x, pn.y


class _Group:
    """Minimal affine group law, enough for BSGS. Exact integer arithmetic."""

    def __init__(self, curve):
        self.p, _b = _P[curve]
        self.a = _A[curve]

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        if P[0] == Q[0]:
            if (P[1] + Q[1]) % p == 0:
                return None
            lam = (3 * P[0] * P[0] + self.a) * pow(2 * P[1] % p, -1, p) % p
        else:
            lam = (Q[1] - P[1]) * pow((Q[0] - P[0]) % p, -1, p) % p
        xr = (lam * lam - P[0] - Q[0]) % p
        return (xr, (lam * (P[0] - xr) - P[1]) % p)

    def mul(self, k, P):
        R, Q = None, P
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)


def search_small_scalar(key, bits=40, progress=None):
    """Return d if the key's scalar is below 2**bits, else None.

    Baby-step/giant-step: ~2^(bits/2) stored baby steps and as many giant
    steps. Verifies any candidate by recomputing dG, so a hit is never a
    false positive.
    """
    if bits < 2:
        raise ValueError("bits must be >= 2")
    curve = key.curve
    g = _Group(curve)
    G = _generator(curve)
    bound = 1 << bits
    m = 1 << ((bits + 1) // 2)

    baby = {}
    P = None
    for j in range(m):
        baby.setdefault(None if P is None else P[0], j)
        P = g.add(P, G)
    # P is now [m]G
    stride = g.neg(P)
    Q = (key.x, key.y)
    for i in range(m + 1):
        j = baby.get(None if Q is None else Q[0])
        if j is not None:
            for cand in (i * m + j, i * m - j):
                if 1 <= cand < bound and g.mul(cand, G) == (key.x, key.y):
                    return cand
        Q = g.add(Q, stride)
        if progress and i % 4096 == 0:
            progress(i, m)
    return None


class BabyTable:
    """Shared baby-step table, so a corpus costs one table plus a few steps per key.

    Plain BSGS spends ~2*sqrt(B) group operations *per key*, which is seconds
    each and hours over a corpus. The baby half depends only on the curve, not
    on the key, so building a large table once and giving each key a short giant
    walk is far better amortised: with a table of M points and G giant steps per
    key the search covers M*G, so M = 2**22 and G = 2**8 reaches 2**30 for about
    256 group operations per key instead of 65 536.

    x-coordinates are stored truncated to 64 bits in a sorted array (8 bytes
    each, 34 MB at M = 2**22) and looked up by binary search. A truncation
    collision only costs a verification, because every candidate is checked by
    recomputing d*G.
    """

    def __init__(self, curve, log2_m=22, progress=None):
        import numpy as np
        self.curve = curve
        self.m = 1 << log2_m
        self.g = _Group(curve)
        self.G = _generator(curve)
        xs = np.empty(self.m, dtype=np.uint64)
        js = np.empty(self.m, dtype=np.uint64)
        P = None
        mask = (1 << 64) - 1
        for j in range(self.m):
            xs[j] = 0 if P is None else (P[0] & mask)
            js[j] = j
            P = self.g.add(P, self.G)
            if progress and (j & 0xfffff) == 0:
                progress(j, self.m)
        order = np.argsort(xs, kind="stable")
        self.xs = xs[order]
        self.js = js[order]
        self.stride = self.g.neg(P)          # -[m]G

    def find(self, key, giant_steps=256):
        """Return d < m * giant_steps if the key's scalar is that small, else None."""
        import numpy as np
        mask = (1 << 64) - 1
        target = (key.x, key.y)
        Q = target
        bound = self.m * giant_steps
        for i in range(giant_steps + 1):
            xq = np.uint64(0 if Q is None else (Q[0] & mask))
            lo = int(np.searchsorted(self.xs, xq, side="left"))
            hi = int(np.searchsorted(self.xs, xq, side="right"))
            for t in range(lo, hi):
                j = int(self.js[t])
                for cand in (i * self.m + j, i * self.m - j):
                    if 1 <= cand < bound and self.g.mul(cand, self.G) == target:
                        return cand
            Q = self.g.add(Q, self.stride)
        return None


def scan_corpus(keys, log2_m=22, giant_steps=256, progress=None):
    """Search a whole corpus for recoverable scalars, one table per curve.

    Yields (key, d) for every key whose scalar is below ``2**log2_m *
    giant_steps``. Reports nothing for the rest.
    """
    by_curve = {}
    for k in keys:
        by_curve.setdefault(k.curve, []).append(k)
    for curve, ks in sorted(by_curve.items()):
        table = BabyTable(curve, log2_m=log2_m, progress=progress)
        for k in ks:
            d = table.find(k, giant_steps=giant_steps)
            if d is not None:
                yield k, d


def small_scalar_check(key, bits=40):
    """badkeys-shaped wrapper: False, or a finding naming the recovered scalar's size."""
    d = search_small_scalar(key, bits=bits)
    if d is None:
        return False
    return {"subtest": "smallscalar", "scalar_bits": d.bit_length(),
            "searched_bits": bits, "recovered": True}
