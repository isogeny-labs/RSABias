"""Tests for the eccbias package.

The exact null distributions are checked against brute-force enumeration on
small moduli -- that is what makes the corpus test trustworthy, since it has no
reference sample to fall back on.
"""
import json
import random
import secrets
import subprocess
import sys

import pytest

from eccbias.cli import main as cli_main
from eccbias.core import eccheck, eccorpus, ecfeatures, ecnulls, ecsmalld
from eccbias.core.eckey import CURVES, ECKey, ECKeyException, from_scalar, load

P256 = CURVES["p256"]["order"]


# --- exact nulls ----------------------------------------------------------

@pytest.mark.parametrize("mod", [97, 1000, 65537])
def test_popcount_pmf_matches_brute_force(mod):
    ref = [0] * (mod.bit_length() + 1)
    for d in range(1, mod):
        ref[bin(d).count("1")] += 1
    got = [int(v * (mod - 1)) for v in ecnulls.popcount_pmf(mod)]
    assert got == ref[:len(got)]


@pytest.mark.parametrize("mod", [97, 1000, 65537])
@pytest.mark.parametrize("m", [3, 5, 7, 8])
def test_residue_pmf_matches_brute_force(mod, m):
    ref = [0] * m
    for d in range(1, mod):
        ref[d % m] += 1
    assert [int(v * (mod - 1)) for v in ecnulls.residue_pmf(mod, m)] == ref


@pytest.mark.parametrize("mod", [97, 1000, 65537])
def test_bitlen_deficit_pmf_matches_brute_force(mod):
    L = mod.bit_length()
    ref = [0] * 8
    for d in range(1, mod):
        ref[min(L - d.bit_length(), 7)] += 1
    assert [int(v * (mod - 1)) for v in ecnulls.bitlen_deficit_pmf(mod)] == ref


@pytest.mark.parametrize("k", [1, 4])
def test_topbits_pmf_matches_brute_force(k):
    mod = 65537
    L = mod.bit_length()
    ref = [0] * (1 << k)
    for d in range(1, mod):
        ref[d >> (L - k)] += 1
    assert [int(v * (mod - 1)) for v in ecnulls.topbits_pmf(mod, k)] == ref


def test_pmfs_are_normalised():
    for f in ecfeatures.PRIVATE_FEATURES:
        pmf = ecfeatures.exact_null_pmf(f, P256)
        assert abs(sum(pmf) - 1.0) < 1e-12, f


# --- key parsing ----------------------------------------------------------

def test_pem_and_der_agree(tmp_path):
    pem = tmp_path / "k.pem"
    subprocess.run(["openssl", "ecparam", "-name", "prime256v1", "-genkey",
                    "-noout", "-out", str(pem)], check=True, capture_output=True)
    der = tmp_path / "k.der"
    subprocess.run(["openssl", "ec", "-in", str(pem), "-outform", "DER",
                    "-out", str(der)], check=True, capture_output=True)
    a = load(pem.read_bytes())
    b = load(der.read_bytes())
    assert a.d == b.d and a.x == b.x and a.curve == b.curve == "p256"


def test_public_key_has_no_scalar(tmp_path):
    pem = tmp_path / "k.pem"
    subprocess.run(["openssl", "ecparam", "-name", "prime256v1", "-genkey",
                    "-noout", "-out", str(pem)], check=True, capture_output=True)
    pub = tmp_path / "p.pem"
    subprocess.run(["openssl", "ec", "-in", str(pem), "-pubout", "-out", str(pub)],
                   check=True, capture_output=True)
    k = load(pub.read_bytes())
    assert not k.has_private() and k.d is None
    assert "popcount_x" in ecfeatures.extract(k)
    assert "msb" not in ecfeatures.extract(k)


def test_scalar_out_of_range_is_rejected():
    with pytest.raises(ECKeyException):
        from_scalar(P256, "p256")
    with pytest.raises(ECKeyException):
        from_scalar(0, "p256")


def test_uncalibrated_input_is_rejected():
    with pytest.raises(ECKeyException):
        load(b"not a key at all")


# --- per-key checks -------------------------------------------------------

def test_sound_key_is_not_flagged():
    k = from_scalar(1 + secrets.randbelow(P256 - 1), "p256")
    assert eccheck.hamming_bias(k) is False


def test_clamped_scalar_is_an_indicator_not_a_default_check():
    d = ((1 << 255) | secrets.randbelow(1 << 255)) & ~7
    k = from_scalar(d % P256 or 1, "p256")
    assert eccheck.clamped_scalar(k)["subtest"] == "clamped_indicator"
    # it must NOT be reported as a verdict by default: 1 sound key in 16 trips it
    assert "clamped_scalar" not in eccheck.DEFAULT_CHECKS
    assert "clamped_scalar" not in eccheck.check(k)
    assert "clamped_scalar" in eccheck.check(k, checks=list(eccheck.ALL_CHECKS))


def test_default_checks_do_not_fire_on_sound_keys():
    """The regression this encodes: clamped_scalar used to be a default check
    and tripped 1 uniform key in 16, so a three-key report failed ~18 % of runs.
    """
    keys = [from_scalar(1 + secrets.randbelow(P256 - 1), "p256") for _ in range(400)]
    fired = [(k.d, eccheck.check(k)) for k in keys if eccheck.check(k)]
    assert fired == [], fired


def test_short_scalar_is_detected():
    k = from_scalar(0xdeadbeef, "p256")
    f = eccheck.short_scalar(k)
    assert f["subtest"] == "shortscalar" and f["missing_bits"] > 200


def test_short_scalar_cut_is_derived_from_the_target_fpr():
    L = 256
    # 30 bits short at 1e-9, 20 at 1e-6: a uniform scalar is k bits short with
    # probability ~2**-k, so the cut must track the requested rate
    just_under = from_scalar((1 << (L - 30)) - 1, "p256")
    assert eccheck.short_scalar(just_under, fpr=1e-9)
    just_over = from_scalar((1 << (L - 29)) | 1, "p256")
    assert eccheck.short_scalar(just_over, fpr=1e-9) is False
    assert eccheck.short_scalar(from_scalar((1 << (L - 21)) | 1, "p256"), fpr=1e-6)


def test_hamming_thresholds_are_curve_specific():
    # a shorter curve must tolerate a WIDER band to hold the same FPR, because
    # the relative spread of a binomial popcount grows as 1/sqrt(bits)
    t = eccheck.HAMMING_THRESHOLD
    for fpr in (1e-6, 1e-9):
        bands = [t[c][fpr] for c in ("p192", "p224", "p256", "p384", "p521")]
        assert bands == sorted(bands, reverse=True), (fpr, bands)
    # badkeys' RSA band of 17 is not a safe port: at 1e-9 the short curves need
    # a wider band than 17 (so 17 over-fires) and P-521 needs a much narrower
    # one (so 17 under-detects).
    assert t["p192"][1e-9] > 17 and t["p224"][1e-9] > 17
    assert t["p521"][1e-9] < 17


def test_private_only_checks_skip_public_keys():
    k = from_scalar(0xdeadbeef, "p256")
    pub = ECKey("p256", k.x, k.y, None)
    assert eccheck.short_scalar(pub) is False
    assert eccheck.clamped_scalar(pub) is False


# --- corpus test ----------------------------------------------------------

def _scalar_corpus(n, rng, curve="p256"):
    """Keys carrying only a scalar. test_corpus uses private features only, so
    the public point is not derived -- this keeps the calibration test cheap."""
    order = CURVES[curve]["order"]
    return [ECKey(curve, 0, 0, 1 + rng.randrange(order - 1)) for _ in range(n)]


def test_uniform_corpus_is_within_the_null():
    # seeded, so this is deterministic: a 5 %-FPR test fires on sound input
    # about one run in twenty, which is calibration, not a defect -- see
    # test_corpus_false_positive_rate_matches_alpha for that.
    r = eccorpus.test_corpus(_scalar_corpus(400, random.Random(20261228)))
    assert r["flagged_features"] == []
    assert r["verdict"].startswith("within the uniform null")


@pytest.mark.slow
def test_corpus_false_positive_rate_matches_alpha():
    """The corpus test must fire on sound input at its NOMINAL rate.

    This is what makes a 'within the null' verdict meaningful: too high a rate
    and the verdict is noise, too low and the test has no power. Bonferroni is
    conservative over correlated features, so the realised rate is expected at
    or below alpha, never far above it.
    """
    rng = random.Random(4242)
    trials, flagged = 300, 0
    for _ in range(trials):
        r = eccorpus.test_corpus(_scalar_corpus(400, rng))
        flagged += bool(r["flagged_features"])
    rate = flagged / trials
    # 3-sigma band around alpha = 0.05 for 300 trials is about +-0.038
    assert rate <= 0.05 + 0.038, (flagged, trials, rate)


def test_clamped_corpus_is_flagged_with_the_designed_effect_size():
    keys = []
    while len(keys) < 400:
        d = (((1 << 255) | secrets.randbelow(1 << 255)) & ~7) % P256
        if d:
            keys.append(from_scalar(d, "p256"))
    r = eccorpus.test_corpus(keys)
    assert "low3" in r["flagged_features"] and "msb" in r["flagged_features"]
    # clearing 3 low bits removes exactly 3 bits; forcing the top bit exactly 1
    assert abs(r["results"]["low3"]["kl_bits_plugin"] - 3.0) < 0.01
    assert abs(r["results"]["msb"]["kl_bits_plugin"] - 1.0) < 0.01


def test_corpus_rejects_mixed_curves_and_public_keys():
    a = from_scalar(12345, "p256")
    b = from_scalar(12345, "p384")
    with pytest.raises(ValueError, match="mixes curves"):
        eccorpus.test_corpus([a, b])
    with pytest.raises(ValueError, match="private scalars"):
        eccorpus.test_corpus([ECKey("p256", a.x, a.y, None)])


def test_kl_floor_is_the_reference_not_zero():
    # the plug-in estimator is biased up; the floor must be positive and shrink with N
    assert eccorpus.kl_floor(256, 1000) > eccorpus.kl_floor(256, 100000) > 0


@pytest.mark.parametrize("x,df", [(3.2, 1), (12.5, 7), (300.0, 27), (0.5, 2)])
def test_chi2_fallback_matches_scipy(x, df, monkeypatch):
    scipy = pytest.importorskip("scipy")
    ref = float(scipy.stats.chi2.sf(x, df))
    real_import = __builtins__["__import__"] if isinstance(__builtins__, dict) \
        else __builtins__.__import__

    def no_scipy(name, *args, **kwargs):
        if name == "scipy" or name.startswith("scipy."):
            raise ImportError(name)
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr("builtins.__import__", no_scipy)
    got = eccorpus._chi2_sf(x, df)
    assert abs(got - ref) <= 1e-9 * max(ref, 1e-12)


# --- small scalar recovery from a public key ------------------------------

@pytest.mark.parametrize("curve,d", [("p256", 0xdeadbe), ("p384", 0xc0ffee),
                                     ("secp256k1", 0xbadc0de)])
def test_small_scalar_recovered_from_public_key_only(curve, d):
    k = from_scalar(d, curve)
    pub = ECKey(curve, k.x, k.y, None)
    assert ecsmalld.search_small_scalar(pub, bits=30) == d


def test_random_scalar_is_not_recovered():
    k = from_scalar(1 + secrets.randbelow(P256 - 1), "p256")
    pub = ECKey("p256", k.x, k.y, None)
    assert ecsmalld.search_small_scalar(pub, bits=22) is None


def test_hamming_threshold_table_matches_its_stated_fpr():
    """Each table entry must be the smallest threshold meeting its target FPR
    under the predicate the code actually applies -- symmetric, on the integer
    percentage. The table and the predicate drifted apart once already."""
    from math import comb

    def fpr(bits, t):
        return sum(comb(bits, pc) for pc in range(bits + 1)
                   if abs(pc * 100 // bits - 50) > t) / 2 ** bits

    for curve, row in eccheck.HAMMING_THRESHOLD.items():
        bits = ECKey(curve, 1, 1, None).field_bits
        for target, t in row.items():
            assert fpr(bits, t) <= target, (curve, target, t, fpr(bits, t))
            assert fpr(bits, t - 1) > target, (
                curve, target, t, "not the smallest threshold meeting the target")


def test_hamming_predicate_is_symmetric():
    """Firing must depend only on |percentage - 50|, never on which tail.

    The predicate was once ``not (50 - t < pct <= 50 + t)``, which fired at
    exactly ``50 - t`` but not at ``50 + t``. Sweeping popcounts across both
    tails and demanding agreement with ``abs(pct - 50) > t`` pins that shut.
    """
    for curve in ("p256", "p384"):
        t = eccheck.HAMMING_THRESHOLD[curve][1e-9]
        bits = ECKey(curve, 1, 1, None).field_bits
        checked_low = checked_high = 0
        for pc in range(0, bits + 1):
            pct = eccheck._pct((1 << pc) - 1, bits)
            if not (t - 2 <= abs(pct - 50) <= t + 2):
                continue
            x = (1 << pc) - 1                      # exactly pc set bits
            fired = bool(eccheck.hamming_bias(ECKey(curve, x, x, None), fpr=1e-9))
            assert fired == (abs(pct - 50) > t), (curve, pc, pct, t, fired)
            if pct < 50:
                checked_low += 1
            elif pct > 50:
                checked_high += 1
        assert checked_low and checked_high, (curve, checked_low, checked_high)


def test_baby_table_covers_exactly_its_bound():
    """The amortised scanner must find everything below m*giant_steps and
    nothing above it -- an over-claimed bound would turn a miss into a false
    'no recoverable scalar' verdict over a whole corpus."""
    table = ecsmalld.BabyTable("p256", log2_m=12)
    bound = table.m * 64                      # 2**12 * 64 = 2**18
    for d in (1, 2, 1000, bound - 1):
        k = from_scalar(d, "p256")
        pub = ECKey("p256", k.x, k.y, None)
        assert table.find(pub, giant_steps=64) == d, d
    for d in (bound + 1, bound * 4):
        k = from_scalar(d, "p256")
        pub = ECKey("p256", k.x, k.y, None)
        assert table.find(pub, giant_steps=64) is None, d


def test_baby_table_agrees_with_plain_bsgs():
    table = ecsmalld.BabyTable("p256", log2_m=10)
    for d in (3, 777, 65535):
        k = from_scalar(d, "p256")
        pub = ECKey("p256", k.x, k.y, None)
        assert table.find(pub, giant_steps=128) == ecsmalld.search_small_scalar(pub, bits=20) == d


def test_scan_corpus_finds_only_the_planted_keys():
    planted = {0x4242, 0xbeef}
    keys = [from_scalar(d, "p256") for d in planted]
    keys += [from_scalar(1 + secrets.randbelow(P256 - 1), "p256") for _ in range(20)]
    pubs = [ECKey(k.curve, k.x, k.y, None) for k in keys]
    found = {d for _, d in ecsmalld.scan_corpus(pubs, log2_m=10, giant_steps=64)}
    assert found == planted


def test_scan_corpus_handles_mixed_curves():
    keys = [ECKey(c, *(lambda k: (k.x, k.y))(from_scalar(0x1234, c)), None)
            for c in ("p256", "p384")]
    found = sorted(k.curve for k, _ in ecsmalld.scan_corpus(keys, log2_m=10, giant_steps=8))
    assert found == ["p256", "p384"]


def test_group_law_agrees_with_the_library():
    g = ecsmalld._Group("p256")
    G = ecsmalld._generator("p256")
    for k in (1, 2, 3, 7, 1000, 123456789):
        ref = from_scalar(k, "p256")
        assert g.mul(k, G) == (ref.x, ref.y)


# --- CLI ------------------------------------------------------------------

def test_cli_thresholds_and_check(tmp_path, capsys):
    assert cli_main(["-a", "thresholds", "-o", str(tmp_path)]) == 0
    data = json.loads((tmp_path / "eccbias_thresholds.json").read_text())
    assert data["hamming_threshold_by_curve"]["p256"]["1e-09"] == 19

    kd = tmp_path / "keys"
    kd.mkdir()
    for i in range(3):
        subprocess.run(["openssl", "ecparam", "-name", "prime256v1", "-genkey",
                        "-noout", "-out", str(kd / f"k{i}.pem")],
                       check=True, capture_output=True)
    assert cli_main(["-a", "check", "-i", str(kd), "-o", str(tmp_path)]) == 0
    report = json.loads((tmp_path / "eccbias_check.json").read_text())
    assert len(report) == 3 and all(r["findings"] is None for r in report)

    assert cli_main(["-a", "corpus", "-i", str(kd), "-o", str(tmp_path)]) == 0
    corpus = json.loads((tmp_path / "eccbias_corpus.json").read_text())
    assert corpus["p256"]["n_keys"] == 3


def test_cli_creates_missing_output_directory(tmp_path):
    # rsabias' classify/evaluate/group crash when -o does not exist; eccbias must not
    dest = tmp_path / "does" / "not" / "exist"
    assert cli_main(["-a", "thresholds", "-o", str(dest)]) == 0
    assert (dest / "eccbias_thresholds.json").is_file()
