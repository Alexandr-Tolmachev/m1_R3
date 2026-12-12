"""Check six points of the standard HCP body and a circumradius lower bound."""
from pathlib import Path
from fractions import Fraction
from verify import load_points, dot
from itertools import combinations

path = Path(__file__).resolve().parent / "data/hcp.txt.gz"
scale, d, h, layers = load_points(path)
points = {(x, y, z) for z, section in layers for x,y in section}
six = [(-281757,-93922,-167120), (-281761,-93919,167120),
       (281758,-93917,-167120), (281767,-93923,167120),
       (13,187845,-167120), (-6,187837,167120)]
if not all(p in points for p in six):
    raise ValueError("Missing point")
squared_sum = 0
for p,q in combinations(six,2):
    v = tuple(a-b for a,b in zip(p,q))
    squared_sum += dot(v,v)
variance = Fraction(squared_sum,36*scale**2)
if squared_sum != 9843368926595 or variance <= Fraction(3,11):
    raise ValueError("Incorrect variance")
print("Sum of 15 squared distances before division by S^2:", squared_sum)
print("R^2 >=", variance, "> 3/11")
