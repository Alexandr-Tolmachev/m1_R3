"""Verify the accompanying unit-distance avoidance witnesses with Python 3.10+."""
from pathlib import Path
from fractions import Fraction
from tempfile import TemporaryDirectory
import argparse
import gzip
import hashlib
import subprocess
import sys

from check_compact import COMPACT, check as check_compact
from prism_certificate import certificate
from thin import thin
from verify import check_diameter, check_separation, load_points

ROOT = Path(__file__).resolve().parent
CASES = {
    "hcp": ("93f0defbdafc63c5d762a642c382251879b9b6bfa4c7d5fb35b0bc5a608fd8a1",
            1390068624239629204, 99435444),
    "ab": ("1f96cdc076a591c6e04fbed945d1a7a73a501e415a59a36e1721f2d5e0b13098",
           1390227841538526396, 99453352),
}


def run_full(name):
    path = ROOT / "data" / (name + ".txt.gz")
    expected_hash, reference_volume, expected_digits = CASES[name]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected_hash:
        raise ValueError(f"{name}: input hash mismatch")
    s, d, h, sections = load_points(path)
    points = [(x,y,z) for z,section in sections for x,y in section]
    print(f"{name}: checking {len(points)} points", flush=True)
    check_separation(points, s, d, h)
    check_diameter(points, s)
    total, bound, standard = certificate(path)
    digits = bound.numerator * 10**9 // bound.denominator
    if (total, digits) != (reference_volume, expected_digits):
        raise ValueError(f"{name}: computed volume certificate differs")
    print(f"{name}: 12W = {total}; certified density >= 0.{digits:09d}", flush=True)
    if name == "ab":
        # The old separating normals still work after raising H to D/3.
        # On adjacent offsets, the unnormalized gain in projection is
        # the weighted dot product of the old offset with the displacement.
        standard_height = d // 3
        standard_far = min(3*d*d, 4*d*d//3 + 6*standard_height**2, 24*standard_height**2)
        if 6*h*(standard_height-h) <= 0 or 25*standard_far <= 121*s*s:
            raise ValueError("Standard-height placement not certified")
        ratio = bound / standard
        if ratio != Fraction(319833, 316327) or ratio != Fraction(standard_height, h):
            raise ValueError("Unexpected fixed-body density ratio")
        print(f"height: {h} vs {standard_height} at fixed spacing {d}")
        print(f"height: exact density ratio = {ratio}", flush=True)


def regenerate_compact():
    with TemporaryDirectory() as work:
        generated = Path(work) / "compact.txt.gz"
        thin(ROOT / "data/ab.txt.gz", generated, stride=8, order=5)
        with gzip.open(generated, "rb") as rebuilt, gzip.open(COMPACT, "rb") as supplied:
            if rebuilt.read() != supplied.read():
                raise ValueError("Regenerated compact coordinates differ")
        print("compact: regenerated coordinates match the supplied witness", flush=True)
        check_compact(generated)


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O or -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("all","compact","regenerate","hcp","ab"), default="all", nargs="?")
    case = parser.parse_args().case
    if case in ("all", "regenerate"):
        regenerate_compact()
    if case == "compact":
        check_compact()
    if case in ("all","hcp"):
        subprocess.run([sys.executable, "-B", str(ROOT/"check_radius.py")], check=True)
    for name in CASES:
        if case in ("all", name):
            run_full(name)


if __name__ == "__main__":
    main()
