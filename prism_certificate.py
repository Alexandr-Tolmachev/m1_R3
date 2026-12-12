"""Exact inner-prism volumes. Run with a path to hcp.txt.gz or ab.txt.gz."""
import gzip
import sys
from fractions import Fraction
from itertools import pairwise


def cross(a, b):
    return a[0]*b[1] - a[1]*b[0]


def minus(a, b):
    return a[0]-b[0], a[1]-b[1]


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def hull(points):
    ordered = sorted(set(points))
    def chain(sequence):
        path = []
        for p in sequence:
            while len(path) > 1 and cross(minus(path[-1], path[-2]), minus(p, path[-1])) <= 0:
                path.pop()
            path.append(p)
        return path[:-1]
    poly = chain(ordered) + chain(reversed(ordered))
    if len(poly) < 3:
        raise ValueError("Degenerate section")
    first = min(range(len(poly)), key=lambda i: (poly[i][1], poly[i][0]))
    return poly[first:] + poly[:first]


def doubled_area(poly):
    return sum(cross(poly[i-1], p) for i, p in enumerate(poly))


def edges(poly):
    return [minus(q, p) for p, q in pairwise(poly + poly[:1])]


def half(edge):
    return int(edge[1] < 0 or (edge[1] == 0 and edge[0] < 0))


def minkowski(a, b):
    u, v = edges(a), edges(b)
    i = j = 0
    vertices = [plus(a[0], b[0])]
    while i < len(u) or j < len(v):
        if i == len(u):
            cmp = 1
        elif j == len(v):
            cmp = -1
        else:
            cmp = half(u[i]) - half(v[j]) or -cross(u[i], v[j])
        step = (0, 0)
        if cmp <= 0:
            step = u[i]
            i += 1
        if cmp >= 0:
            step = plus(step, v[j])
            j += 1
        vertices.append(plus(vertices[-1], step))
    assert vertices[-1] == vertices[0]
    return vertices[:-1]


def certificate(path):
    with gzip.open(path, "rt") as stream:
        scale, spacing, height, count = map(int, stream.readline().split())
        sections = []
        for _ in range(count):
            z, n = map(int, stream.readline().split())
            poly = hull(tuple(map(int, stream.readline().split())) for _ in range(n))
            sections.append((z, poly))
        assert not stream.read().strip()
    total = 0
    for (z, p), (w, q) in pairwise(sections):
        assert w > z
        total += (w-z)*(doubled_area(p)+doubled_area(q)+doubled_area(minkowski(p,q)))
    ratio = Fraction(total, 6*spacing**2*height)
    baseline = Fraction(total, 2*spacing**3)
    return total, ratio, baseline


def report(path):
    total, ratio, baseline = certificate(path)
    print(path)
    print("12 times inner volume =", total)
    print("Density lower bound =", ratio)
    print("Standard-height lower bound =", baseline)


if __name__ == "__main__":
    for path in sys.argv[1:]:
        report(path)

