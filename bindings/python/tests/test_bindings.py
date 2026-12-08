import math
import unittest
from clothoid_rust import Curve, fresnel


class BindingTests(unittest.TestCase):
    def near(self, a, b):
        self.assertAlmostEqual(a, b, places=8)

    def test_line(self):
        c = Curve(0, 0, 0, 0, 0, 5)
        p = c.sample(2.5)
        self.assertEqual((p.x, p.y, p.heading, p.curvature), (2.5, 0, 0, 0))
        self.assertEqual(c.sample_many([0, 2.5, 5]), [(0, 0, 0, 0), (2.5, 0, 0, 0), (5, 0, 0, 0)])
        self.assertEqual(c.offset_position(2, 1), (2, 1))
        q = c.project(2, 3)
        self.assertEqual((q.s, q.x, q.y, q.distance, q.lateral), (2, 2, 0, 3, 3))
        b = c.bounds()
        for actual, expected in zip((b.min_x, b.min_y, b.max_x, b.max_y), (0, 0, 5, 0)):
            self.near(actual, expected)
        self.assertEqual(c.segments(), [(0, 0, 0, 0, 0, 5)])

    def test_fitting(self):
        g1 = Curve.fit_g1((0, 0, 0), (5, 2, 0.5))
        p = g1.sample(g1.length)
        self.near(p.x, 5)
        self.near(p.y, 2)
        self.near(p.heading, 0.5)
        g2 = Curve.fit_g2((0, 0, 0, 0), (5, 2, 0.5, 0))
        p = g2.sample(g2.length)
        self.near(p.x, 5)
        self.near(p.y, 2)
        self.near(p.curvature, 0)
        self.assertEqual(len(g2.segments()), 3)

    def test_splines(self):
        points = [(0, 0), (2, 1), (4, 0), (6, 1)]
        spline = Curve.spline(points)
        for (x, y), s in zip(points, spline.waypoint_parameters(), strict=True):
            p = spline.sample(s)
            self.near(p.x, x)
            self.near(p.y, y)
        self.near(spline.sample(0).curvature, 0)
        self.near(spline.sample(spline.length).curvature, 0)
        clamped = Curve.spline_clamped(points, 0, 0)
        self.near(clamped.sample(0).heading, 0)
        self.near(clamped.sample(clamped.length).heading, 0)
        loop = Curve.spline_periodic([(0, 0), (2, 0), (2, 2), (0, 2)])
        a, b = loop.sample(0), loop.sample(loop.length)
        self.near(a.x, b.x)
        self.near(a.y, b.y)
        self.near(math.sin(a.heading), math.sin(b.heading))
        self.near(a.curvature, b.curvature)

    def test_fresnel_and_errors(self):
        self.assertEqual(fresnel(0, 0, 0), (1, 0))
        c, s = fresnel(math.pi, 0, 0)
        self.near(c, 0.7798934003768228)
        self.near(s, 0.4382591473903548)
        with self.assertRaises(ValueError):
            Curve(0, 0, 0, 0, 0, -1)
        with self.assertRaises(ValueError):
            Curve(0, 0, 0, 0, 0, 1).sample(float('nan'))
        with self.assertRaises(ValueError):
            Curve.fit_g1((0, 0, 0), (0, 0, 0))


if __name__ == '__main__':
    unittest.main()
