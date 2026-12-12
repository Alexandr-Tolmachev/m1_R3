"""Independent exact check on the published cyclic section lists (requires NumPy)."""
import gzip
import sys
from functools import cmp_to_key
from itertools import pairwise

import numpy as np


def graham(points):
    origin = min(points, key=lambda p: (p[1], p[0]))
    def turn(a, b, c):
        return (b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1])
    def order(a, b):
        cross = turn(origin, a, b)
        if cross:
            return -1 if cross > 0 else 1
        return sum((x-y)**2-(z-y)**2 for x,y,z in zip(a,origin,b))
    vertices = [origin]
    for p in sorted(set(points)-{origin}, key=cmp_to_key(order)):
        while len(vertices) > 1 and turn(vertices[-2], vertices[-1], p) <= 0:
            vertices.pop()
        vertices.append(p)
    return np.array(vertices, dtype=np.int64)


def area(poly):
    return sum(int(x)*int(v)-int(y)*int(u) for (x,y),(u,v) in zip(poly, np.roll(poly,-1,axis=0)))


def supports(p, q):
    other_x, other_y = q.T
    total = 0
    for dx, dy in np.roll(p,-1,axis=0)-p:
        total += int((dy*other_x - dx*other_y).max())
    return total


def check(path):
    layers = []
    with gzip.open(path, "rt") as stream:
        scale, d, h, n = map(int, stream.readline().split())
        for _ in range(n):
            z, size = map(int, stream.readline().split())
            points = [tuple(map(int, stream.readline().split())) for _ in range(size)]
            # Products and differences in the vectorized support computation fit int64.
            assert max(abs(k) for p in points for k in p) <= 10**6
            p = graham(points)
            layers.append((z,p,area(p)))
    total = 0
    for (z,p,a),(w,q,b) in pairwise(layers):
        s = supports(p,q)
        assert s == supports(q,p)
        total += 2*(w-z)*(a+b+s)
    print(path, "12 times inner volume", total, "lower numerator over 10^9", total*10**9//(6*d*d*h))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    for path in sys.argv[1:]:
        check(path)
