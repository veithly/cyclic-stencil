import unittest
from fractions import Fraction as F
from random import Random
from cyclic_stencil import enclose


class Test(unittest.TestCase):
    def test_exact(self):
        b = enclose([0, 2, 4, -2], [(F(1, 8), 2)], 8)
        self.assertEqual(b.samples, (2, 6, 2, -2))
        self.assertEqual((b.index, b.shift_error, b.sweep_error, b.lower),
                         (3, F(1, 8), F(1, 8), F(-9, 4)))

    def test_empty_terms(self):
        b = enclose([1, 2, 0], [], 100)
        self.assertEqual((b.samples, b.lower, b.index), ((0, 0, 0), 0, 0))

    def test_periodic(self):
        x = [F(-1, 5), 4, 0]
        self.assertEqual(enclose(x, [(F(2, 7), 3)], 7),
                         enclose(x, [(F(2, 7)-10**100, 3)], 7))

    def test_random(self):
        rng = Random(2701)
        for _ in range(120):
            n = rng.randint(2, 20)
            y = [rng.randint(-50, 50) for _ in range(n)]
            terms = [(F(rng.randint(-80, 80), 9), F(rng.randrange(21), 3))
                     for _ in range(11)]
            res = enclose(y, terms, 2)
            for j, g in enumerate(res.samples):
                expected = F(0)
                for x, w in terms:
                    t = (x+F(j, n)) % 1
                    i = int(t*n)
                    expected += w*(y[i]+(t*n-i)*(y[(i+1) % n]-y[i]))
                self.assertEqual(g, expected)

    def test_curve(self):
        # f(x) = x²(1-x)² on [0,1], joined periodically. |f''| <= 2.
        def f(x):
            t = x % 1
            return t*t*(1-t)*(1-t)
        terms = [(0, 1), (F(8, 19), 2)]
        res = enclose((f(F(i, 16)) for i in range(16)), terms, 2)
        for i in range(1024):
            self.assertLessEqual(res.lower, sum(w*f(x+F(i, 1024)) for x, w in terms))

    def test_invalid(self):
        for args in [([1], [], 0), ([1, 2], [], -1), ([1, 2], [(1, -1)], 0)]:
            with self.assertRaises(ValueError):
                enclose(*args)
        for args in [([0.1, 0], [], 8), ([1, 2], [(True, 2)], 1)]:
            with self.assertRaises(TypeError):
                enclose(*args)
