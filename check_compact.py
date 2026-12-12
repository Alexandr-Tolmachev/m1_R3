"""Check a 2,150-point witness by direct pair enumeration."""
from itertools import combinations
from pathlib import Path
import sys

from prism_certificate import certificate
from verify import check_separation, load_points, squared_distance

COMPACT = Path(__file__).resolve().parent / "compact-ab.txt.gz"


def check(path=COMPACT):
    scale, spacing, height, layers = load_points(path)
    points = [(x, y, z) for z, section in layers for x, y in section]
    if (scale, spacing, height, len(layers), len(points)) != (10**6, 1918998, 632654, 41, 2150):
        raise ValueError("Unexpected compact witness parameters")
    check_separation(points, scale, spacing, height)
    maximum = max(squared_distance(p, q) for p, q in combinations(points, 2))
    if maximum != 999962513398 or maximum > scale**2:
        raise ValueError("Unexpected compact witness diameter")
    total, bound, _ = certificate(path)
    digits = (10**9 * bound.numerator) // bound.denominator
    if (total, digits) != (1384457542176896584, 99040560):
        raise ValueError("Compact volume check failed")
    print(f"compact: {len(points)} points, {len(points)*(len(points)-1)//2} pairs")
    print(f"compact: max g(p-q) = {maximum}")
    print(f"compact: 12W = {total}, certified density >= 0.{digits:09d}", flush=True)


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) == 2 else COMPACT)
