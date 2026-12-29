# eccbias

Bias analysis for elliptic-curve keys: the sibling of [`rsabias`](../rsabias/model/readme.md).

This package exists because "does the RSA bias work carry over to ECC keys?"
has a specific, measured answer, and the answer changes what is worth shipping.
The measurement is
[`workspace:docs/notes/eccbias-20261228`](https://github.com/isogeny-labs/workspace/tree/main/docs/notes/eccbias-20261228)
(frozen protocol, 960 000 keys, 834 real CA keys).

## What does not carry over

**Origin attribution does not.** `rsabias` can name the library that produced
an RSA key because prime generation is a *search*, and the search leaves
traces: which candidates were skipped, how the top bits were fixed, which small
primes were avoided. An EC private key is a single draw from `[1, n-1]`. A
correct draw is uniform, a uniform value carries no information about its
source, and `dG` is then a uniform group element.

Measured: five independent implementations (OpenSSL 3.0.13, OpenSSL 4.0.2 via
`cryptography`, OpenSSL 3.5.10 via Node, Go 1.27 `crypto/ecdsa`, Java SunEC),
50 000 P-256 keys each, 13 features. **0 of 78 tests significant.** A
naive-Bayes classifier in the shape of the `rsabias` one reached 0.2020 against
a chance level of 0.2000; that excess did not reproduce on a fresh, independent
50 000 keys per arm (permutation p 0.038 → 0.150). There is no attribution
signal to build on. Detection floor: any per-key deviation above roughly
`4e-4` bits on a one-bit feature would have been seen.

**badkeys' Hamming-weight band does not carry over either — not unchanged.**
`badkeys/rsakeys/rsabias.py` flags a modulus whose set-bit percentage is more
than 10–17 points from 50. That band is a *percentage*, and an EC key is 3 to
16 times shorter than an RSA modulus, so the same band is a far looser
constraint in absolute bits. Exact false-positive rates of the ported rule:

| curve | badkeys' band (t=17) | t for 1e-6 | t for 1e-9 |
|:--|--:|--:|--:|
| P-192 | 4.76e-06 | 18 | 22 |
| P-224 | 8.85e-07 | 16 | 20 |
| P-256 | 1.68e-07 | 15 | 19 |
| P-384 | 1.22e-10 | 13 | 16 |
| P-521 | 1.11e-13 | 11 | 14 |
| *RSA-2048, where the rule is actually tuned (t=10)* | *1.47e-16* | | |

So the unported rule fires on about 1 sound P-192 key in 210 000, against 1 in
7e15 for the RSA case it was written for. `eccheck.HAMMING_THRESHOLD` is
therefore indexed by curve and by the false-positive rate you ask for.

## What does carry over

1. **Corpus-level testing against an exact null** — `eccbias.core.eccorpus`.
   Every private-scalar feature has a closed-form null distribution
   (`ecnulls`, each cross-checked against brute force on small moduli), so a
   batch of keys from one card, HSM or library build can be tested with *no
   reference sample at all*. Realised family-wise false-positive rate on sound
   input: 0.0500 at N=400 and 0.0333 at N=5000, against a nominal 0.05.
   A clamped corpus is flagged at exactly 3.000 bits/key on `low3` and 1.000 on
   `msb`, matching the arithmetic.
2. **Small private scalar recovered from a public key** — `eccbias.core.ecsmalld`.
   The EC analogue of badkeys' `rsasmalld`. A scalar below `2**bits` falls to
   baby-step/giant-step in `~2**(bits/2)` group operations, and a hit is
   verified by recomputing `dG`, so it is never a false positive. This is the
   only check here that works on certificate input, because it is the only one
   that does not need the key to be biased in a *statistical* sense.
3. **Gross per-key corruption** — `eccheck.hamming_bias`, with the calibrated
   band above.

## What a certificate can never tell you

Nothing about its generator. 834 unique EC public keys from the CCADB root and
intermediate programmes were tested against the null on the public-coordinate
features: within the null (`popcount_x` p = 0.10 on P-256, 0.56 on P-384), and
0 of 1 668 coordinates flagged by the Hamming rule, with set-bit percentages
spanning 39–58 against a predicted standard deviation of 2.8. The 52 EC roots
are too few to test at all — every feature collapses to zero degrees of
freedom. If someone proposes an `eccbias` check that attributes a certificate
to a library, this is the evidence against it.

## Two defects worth not repeating

Both were caught by the test suite at a visible failure rate, and both are the
same mistake as porting badkeys' band unchanged — a threshold chosen by eye
rather than from a false-positive rate:

- `clamped_scalar` shipped as a default per-key check. A sound uniform scalar
  has its low 3 bits clear and its top bit set with probability 1/16, so it
  fired on 6.25 % of good keys. It is now an indicator, excluded from
  `DEFAULT_CHECKS`, and clamping is detected over a corpus instead.
- `short_scalar` cut at 8 bits below the order: a 1-in-256 per-key rate. The
  cut is now derived from the requested FPR (30 bits at 1e-9).

## Use

```bash
eccbias -a thresholds                          # the exact per-curve band table
eccbias -a check   -i key.pem                  # per-key checks (PEM or DER)
eccbias -a check   -i keydir --smalld-bits 40  # also hunt a recoverable scalar
eccbias -a corpus  -i keydir                   # the real test: a batch vs the exact null
eccbias -a features -i keydir -o out/          # feature dump, JSON
```

`check` and `corpus` exit 1 when something fired, 0 when nothing did, so they
drop into a pipeline. Unlike `rsabias`' `classify`, DER input is read, the
output directory is created rather than crashing, and the output file is not
overwritten by every run.

## Layout

- `core/eckey.py` — parsing to `(curve, d, x, y)`; PEM, DER, SPKI, certificate, JWK, raw scalar
- `core/ecnulls.py` — exact null distributions, brute-force verified
- `core/ecfeatures.py` — the frozen feature set
- `core/eccheck.py` — per-key checks with calibrated bands
- `core/eccorpus.py` — corpus test against the exact null (works without scipy)
- `core/ecsmalld.py` — small-scalar recovery from a public key
- `cli.py` — `eccbias -a <task>`

Tests: `tests/test_eccbias.py` (`pytest -m "not slow"` to skip the calibration run).

## Changed 2026-12-29: eccbias' band is symmetric, and deliberately unlike badkeys'

The `badkeys' band` column above is badkeys' own rule, reproduced exactly: the
percentage divides by the **value's** bit length, the threshold comes from that
bit length (17 at or below 1000 bits, 12 above, 10 above 2000), and the band is
**asymmetric** -- `50 - t < pct <= 50 + t` passes, so a value at exactly `50 - t`
fires while one at `50 + t` does not.

`eccbias` originally copied that predicate. It is now symmetric,
`abs(pct - 50) > t`, which is what a two-sided threshold ought to mean, and the
`t for ...` columns were regenerated as the smallest threshold meeting each
target under the symmetric rule: the 1e-9 column is 22/20/19/16/14, where the
asymmetric rule needed 23/21/20/17/15 for the same guarantee. The asymmetry is
worth about one threshold step, 10.9x the false-positive rate on P-256 and 15.9x
on P-384 at a fixed `t`.

**This is an intentional divergence from badkeys, not a bug fix of it.** Ported
faithfully, badkeys' rule is still the thing the table measures, and it is still
9 orders of magnitude looser on a P-256 coordinate (1.68e-07) than on the
RSA-2048 modulus it was written for (1.47e-16).

Two tests pin the new behaviour: the table must hold the smallest threshold
meeting its stated FPR under the predicate actually applied, and firing must
depend only on `|pct - 50|`. The cross-check that prompted this is an
independent Rust implementation,
`workspace:docs/notes/eccbias-20261228/tools/eccbias-agg`, which reproduces
badkeys' exact rule and agrees with this table on all six curves.
