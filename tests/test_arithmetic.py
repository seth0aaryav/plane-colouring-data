import itertools
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import check_edges
import compfield as cf
import cyclo
import udg


def point(x=0, y=0):
    v = [0] * 16
    v[0], v[8] = x, y
    return v


class RadicalArithmetic(unittest.TestCase):
    def test_basis_products(self):
        for i, j in itertools.product(range(8), repeat=2):
            common = math.gcd(udg.RAD[i], udg.RAD[j])
            self.assertEqual(udg.COEF[i][j], common)
            self.assertEqual(udg.RAD[i ^ j] * common**2, udg.RAD[i] * udg.RAD[j])

    def test_edges_and_strict_boundary(self):
        apex = point(48)
        apex[9] = 48
        pts = np.array([point(), point(96), apex, point(97)], dtype=np.int64)
        expected = [(0, 1), (0, 2), (1, 2)]
        self.assertEqual(udg.unit_edges(pts), expected)
        self.assertEqual(check_edges.integer_edges(pts), expected)
        self.assertFalse(udg.inside_open_disk(pts[:3], 0, 0, "1"))
        self.assertTrue(udg.inside_open_disk(pts[:3], "1/2", 0, "9/10"))
        self.assertFalse(udg.inside_open_disk(pts[:1], 0, 0, "-1"))

    def test_nonunit_almost_one(self):
        # 1351^2 - 3*780^2 = 1. Squaring this small difference puts
        # a nonunit pair inside the floating-point candidate tolerance.
        near = point(96 + 1351**2 + 3*780**2)
        near[1] = -2*1351*780
        pts = np.array([point(), near])
        self.assertEqual(udg.unit_edges(pts), [])
        self.assertEqual(check_edges.integer_edges(pts), [])

    def test_large_integer_cancellation(self):
        offset = 2**62
        pts = np.array([point(offset), point(offset + 96), point(-offset)], dtype=np.int64)
        self.assertEqual(udg.unit_edges(pts), [(0, 1)])
        self.assertEqual(udg.exact_sq_dist(np.array([point(-2**63)]))[0, 0], 2**126)

    def test_empty_shortlist(self):
        for rows in ([point()], [point(), point(20)]):
            self.assertEqual(udg.unit_edges(np.array(rows)), [])

    def test_invalid_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "points"
            for bad in ("0 1\n", ("0 " * 16 + "\n") * 2):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    udg.load_points(path)

    def test_cnf_matches_triangle(self):
        edges = [(0, 1), (1, 2), (0, 2)]
        for k in (2, 3):
            clauses = udg.colouring_cnf(3, edges, k)
            assignments = itertools.product([False, True], repeat=3*k)
            ok = any(all(any(bits[abs(t)-1] == (t > 0) for t in clause)
                         for clause in clauses) for bits in assignments)
            self.assertEqual(ok, k == 3)


class CyclotomicArithmetic(unittest.TestCase):
    def test_root_order_and_conjugation(self):
        one = (49,) + (0,)*11
        xi = (0, 49) + (0,)*10
        p = one
        for j in range(1, 43):
            p = cyclo.mul(p, xi)
            self.assertEqual(p == one, j == 42)
            self.assertEqual(cyclo.mul(p, cyclo.conj(p)), one)
            self.assertTrue(cyclo.is_unit(p))
        self.assertFalse(cyclo.inside_disk(one, "1"))
        self.assertTrue(cyclo.inside_disk(xi, "101/100"))

    def test_heptagon_directions(self):
        original, reflected = cyclo.directions()
        self.assertEqual((len(original), len(reflected)), (84, 126))
        self.assertTrue(all(cyclo.is_unit(d) for d in reflected))
        self.assertFalse(cyclo.is_unit(cyclo.sub(original[0], original[0])))


class CompositumArithmetic(unittest.TestCase):
    def test_same_sixty_degree_rotation_in_both_fields(self):
        u = point(48)
        u[9] = 48
        v = cf.from_shukla(u)
        self.assertEqual(v, cf.from_hept(cyclo.element(cyclo.x**7)))
        self.assertTrue(cf.is_unit(v))
        self.assertFalse(cf.is_unit(cf.from_shukla(point(95))))
        self.assertFalse(cf.inside_disk(v, 0, 0, "1"))
        self.assertTrue(cf.inside_disk(v, "1/2", 0, "9/10"))

    def test_radical_squares_and_conjugation(self):
        for m, square in enumerate((1, 5, 11, 55)):
            a = np.zeros((4, 24), dtype=object)
            a[m, 0] = 1
            expected = np.zeros_like(a)
            expected[0, 0] = square
            np.testing.assert_array_equal(cf.mul(a, a), expected)
        v = cf.as_obj(cf.from_hept(cyclo.Q_H[1]))
        np.testing.assert_array_equal(cf.conj(cf.conj(v)), v)
