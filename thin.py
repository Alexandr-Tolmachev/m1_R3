"""Subsample boundary directions and heights in integer coordinates."""
import argparse
import gzip
from math import gcd


def thin(source, output, stride, order):
    dirs = [(a, b) for a in range(-order, order+1) for b in range(-order, order+1)
            if (a or b) and gcd(a, b) == 1]
    with gzip.open(source, 'rt') as stream:
        s,d,h,k = map(int,stream.readline().split())
        selected = []
        for i in range(k):
            z,n = map(int,stream.readline().split())
            points = [tuple(map(int,stream.readline().split())) for _ in range(n)]
            if i % stride and i != k-1:
                continue
            points = sorted(set(max(points, key=lambda p: (a*p[0]+b*p[1],p)) for a,b in dirs))
            if len(points) >= 3:
                selected.append((z, points))
    with gzip.open(output, 'wt') as out:
        print(s,d,h,len(selected),file=out)
        for z,points in selected:
            print(z,len(points),file=out)
            for x,y in points:
                print(x,y,file=out)
    return sum(len(poly) for _,poly in selected)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('output')
    parser.add_argument('stride',type=int)
    parser.add_argument('order',type=int)
    opts=parser.parse_args()
    print(thin(opts.source,opts.output,opts.stride,opts.order))
