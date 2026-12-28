"""Command line for eccbias: ``eccbias -a <task> -i <input> [-o <out>]``.

Deliberately shaped like ``rsabias``' CLI, with the pitfalls listed in
AGENTS.md fixed: DER input is read, the output directory is created rather
than crashing, and the output file is named after the input instead of being
overwritten on every run.
"""
import argparse
import glob
import json
import os
import sys

from eccbias.core import eccheck, eccorpus, ecfeatures, ecsmalld
from eccbias.core.eckey import ECKeyException, load


def _iter_keys(path):
    if os.path.isdir(path):
        paths = sorted(p for p in glob.glob(os.path.join(path, "**", "*"), recursive=True)
                       if os.path.isfile(p))
    else:
        paths = [path]
    for p in paths:
        try:
            yield load(open(p, "rb").read(), source=p)
        except ECKeyException as exc:
            print(f"skip {p}: {exc}", file=sys.stderr)


def _write(out_dir, name, obj):
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        dest = os.path.join(out_dir, name)
        with open(dest, "w") as fh:
            json.dump(obj, fh, indent=1)
        print(f"wrote {dest}", file=sys.stderr)
    else:
        json.dump(obj, sys.stdout, indent=1)
        print()


def main(argv=None):
    ap = argparse.ArgumentParser(prog="eccbias",
                                 description="Bias analysis for elliptic-curve keys")
    ap.add_argument("-a", "--action", required=True,
                    choices=["check", "corpus", "features", "thresholds"])
    ap.add_argument("-i", "--inp", help="key file, or a directory of key files")
    ap.add_argument("-o", "--out", help="output directory (created if missing)")
    ap.add_argument("--fpr", type=float, default=eccheck.DEFAULT_FPR,
                    choices=[1e-6, 1e-9], help="target false-positive rate for the Hamming check")
    ap.add_argument("--smalld-bits", type=int, default=0,
                    help="also search the public key for a scalar below 2**BITS "
                         "(costs ~2**(BITS/2) group operations and as much memory)")
    ap.add_argument("--alpha", type=float, default=0.05)
    a = ap.parse_args(argv)

    if a.action == "thresholds":
        _write(a.out, "eccbias_thresholds.json",
               {"hamming_threshold_by_curve": {c: {str(k): v for k, v in d.items()}
                                               for c, d in eccheck.HAMMING_THRESHOLD.items()},
                "note": eccheck.__doc__.strip()})
        return 0

    if not a.inp:
        ap.error("-i/--inp is required for this action")

    if a.action == "check":
        report = []
        for key in _iter_keys(a.inp):
            findings = eccheck.check(key, fpr=a.fpr)
            if a.smalld_bits:
                res = ecsmalld.small_scalar_check(key, bits=a.smalld_bits)
                if res:
                    findings["small_scalar_public"] = res
            report.append({"source": key.source, "curve": key.curve,
                           "has_private": key.has_private(),
                           "findings": findings or None})
        n_flag = sum(1 for r in report if r["findings"])
        print(f"{len(report)} keys checked, {n_flag} flagged", file=sys.stderr)
        _write(a.out, "eccbias_check.json", report)
        return 1 if n_flag else 0

    if a.action == "features":
        rows = [dict(key.to_dict(), **{"features": ecfeatures.extract(key)})
                for key in _iter_keys(a.inp)]
        _write(a.out, "eccbias_features.json", rows)
        return 0

    if a.action == "corpus":
        keys = [k for k in _iter_keys(a.inp)]
        if not keys:
            print("no EC keys found", file=sys.stderr)
            return 2
        by_curve = {}
        for k in keys:
            by_curve.setdefault(k.curve, []).append(k)
        out = {}
        for curve, ks in sorted(by_curve.items()):
            try:
                out[curve] = eccorpus.test_corpus(ks, alpha=a.alpha)
            except ValueError as exc:
                out[curve] = {"error": str(exc), "n_keys": len(ks)}
            v = out[curve].get("verdict", out[curve].get("error"))
            print(f"{curve}: {len(ks)} keys -- {v}", file=sys.stderr)
        _write(a.out, "eccbias_corpus.json", out)
        return 1 if any(r.get("flagged_features") for r in out.values()) else 0

    return 2


if __name__ == "__main__":
    sys.exit(main())
