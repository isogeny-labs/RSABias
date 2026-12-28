"""Parsing EC keys into the (curve, d, x, y) tuple the features are defined on.

Accepts what a user actually has: a PKCS#1/PKCS#8 private key, an SPKI public
key, an X.509 certificate, a JWK, or a raw scalar. PEM and DER are both read --
unlike ``rsabias``' ``classify``, which opens the file as text and so fails on
DER (AGENTS.md, "Known pitfalls in the current code").

The p and q ordering problem of RSA has no analogue here: an EC key is a single
scalar. The analogous trap is the curve: a scalar is only meaningful against its
own group order, so the curve name travels with every key.
"""
import json
from dataclasses import dataclass

from cryptography import x509
from cryptography.hazmat.primitives import serialization
from cryptography.hazmat.primitives.asymmetric import ec

#: group order and field size of every curve the feature set is calibrated for
CURVES = {
    "p192": dict(order=0xffffffffffffffffffffffff99def836146bc9b1b4d22831, field_bits=192),
    "p224": dict(order=0xffffffffffffffffffffffffffff16a2e0b8f03e13dd29455c5c2a3d, field_bits=224),
    "p256": dict(order=0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551, field_bits=256),
    "p384": dict(order=0xffffffffffffffffffffffffffffffffffffffffffffffffc7634d81f4372ddf581a0db248b0a77aecec196accc52973, field_bits=384),
    "p521": dict(order=0x1fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffa51868783bf2f966b7fcc0148f709a5d03bb5c9b8899c47aebb6fb71e91386409, field_bits=521),
    "secp256k1": dict(order=0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141, field_bits=256),
}

_NAME_MAP = {"secp192r1": "p192", "prime192v1": "p192",
             "secp224r1": "p224",
             "secp256r1": "p256", "prime256v1": "p256",
             "secp384r1": "p384", "secp521r1": "p521",
             "secp256k1": "secp256k1"}


class ECKeyException(Exception):
    pass


@dataclass(frozen=True)
class ECKey:
    """One EC key. ``d`` is None when only the public point is known."""
    curve: str
    x: int
    y: int
    d: int = None
    source: str = ""

    @property
    def order(self):
        return CURVES[self.curve]["order"]

    @property
    def field_bits(self):
        return CURVES[self.curve]["field_bits"]

    def has_private(self):
        return self.d is not None

    def to_dict(self):
        return {"curve": self.curve, "d": None if self.d is None else f"{self.d:x}",
                "x": f"{self.x:x}", "y": f"{self.y:x}", "source": self.source}


def _curve_name(curve):
    name = _NAME_MAP.get(curve.name)
    if name is None:
        raise ECKeyException(f"curve not calibrated: {curve.name}")
    return name


def _from_public(pub, source=""):
    pn = pub.public_numbers()
    return ECKey(_curve_name(pub.curve), pn.x, pn.y, None, source)


def _from_private(priv, source=""):
    pn = priv.public_key().public_numbers()
    return ECKey(_curve_name(priv.curve), pn.x, pn.y,
                 priv.private_numbers().private_value, source)


def load(data, password=None, source=""):
    """Load one EC key from bytes in any of the accepted encodings."""
    if isinstance(data, str):
        data = data.encode()
    loaders = [
        lambda: _from_private(serialization.load_pem_private_key(data, password=password), source),
        lambda: _from_private(serialization.load_der_private_key(data, password=password), source),
        lambda: _from_public(serialization.load_pem_public_key(data), source),
        lambda: _from_public(serialization.load_der_public_key(data), source),
        lambda: _from_public(x509.load_pem_x509_certificate(data).public_key(), source),
        lambda: _from_public(x509.load_der_x509_certificate(data).public_key(), source),
    ]
    errors = []
    for fn in loaders:
        try:
            key = fn()
        except Exception as exc:                      # noqa: BLE001 - try the next encoding
            errors.append(repr(exc))
            continue
        if not isinstance(key, ECKey):
            continue
        return key
    try:
        return from_jwk(json.loads(data.decode()), source)
    except ECKeyException:
        raise
    except Exception:                                  # noqa: BLE001
        pass
    raise ECKeyException(f"not an EC key in any accepted encoding; tried: {errors}")


def from_jwk(obj, source=""):
    """Load from a JWK dict (RFC 7518 'EC' key type)."""
    if obj.get("kty") != "EC":
        raise ECKeyException("JWK is not an EC key")
    crv = {"P-192": "p192", "P-224": "p224", "P-256": "p256",
           "P-384": "p384", "P-521": "p521", "secp256k1": "secp256k1"}.get(obj.get("crv"))
    if crv is None:
        raise ECKeyException(f"JWK curve not calibrated: {obj.get('crv')}")
    import base64

    def b64(v):
        pad = "=" * (-len(v) % 4)
        return int.from_bytes(base64.urlsafe_b64decode(v + pad), "big")
    d = b64(obj["d"]) if obj.get("d") else None
    return ECKey(crv, b64(obj["x"]), b64(obj["y"]), d, source)


def from_scalar(d, curve, source=""):
    """Build a key from a bare private scalar by deriving its public point."""
    if curve not in CURVES:
        raise ECKeyException(f"curve not calibrated: {curve}")
    order = CURVES[curve]["order"]
    if not 1 <= d < order:
        raise ECKeyException(f"scalar out of range [1, n-1] for {curve}")
    cls = {"p192": ec.SECP192R1, "p224": ec.SECP224R1, "p256": ec.SECP256R1,
           "p384": ec.SECP384R1, "p521": ec.SECP521R1, "secp256k1": ec.SECP256K1}[curve]
    pn = ec.derive_private_key(d, cls()).public_key().public_numbers()
    return ECKey(curve, pn.x, pn.y, d, source)
