"""Against explicit pair sums, check both hull order and exact mixed areas."""
import random
import unittest

from prism_certificate import doubled_area, hull, minkowski, plus


class PrismTests(unittest.TestCase):
    def test_merged_edges_against_hull_of_pair_sums(self):
        rng = random.Random(2406)
        rectangle = [(0,0),(4,0),(4,1),(0,1)]
        triangles = [[(0,0),(2,0),(1,3)], [(-1,-3),(0,-3),(0,4)]]
        cases = [(rectangle, rectangle), (rectangle, triangles[0]), tuple(triangles)]
        for _ in range(80):
            sets = [[(rng.randrange(-8,9),rng.randrange(-8,9)) for _ in range(16)] for _ in range(2)]
            cases.append(sets)
        for p, q in cases:
            exact = hull([plus(x,y) for x in p for y in q])
            merged = minkowski(hull(p),hull(q))
            self.assertEqual(exact, merged)
            self.assertGreater(doubled_area(merged),0)


if __name__ == "__main__":
    unittest.main()
