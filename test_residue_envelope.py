from itertools import combinations
from math import prod
from random import Random
import unittest

from residue_envelope import bounds


def direct(start, step, length, rules):
    sets = [(p, {a % p for a in values}) for p, values in rules]
    return sum(all((start + step * j) % p not in bad for p, bad in sets)
               for j in range(length))


class TestEnvelope(unittest.TestCase):
    def check_case(self, start, step, length, rules, **options):
        a, b = bounds(length, rules, step=step, **options)
        count = direct(start, step, length, rules)
        self.assertTrue(0 <= a <= count <= b <= length,
                        (start, step, length, rules, options, a, count, b))

    def test_exhaustive_small(self):
        subsets = lambda p: [s for k in range(p + 1) for s in combinations(range(p), k)]
        for two in subsets(2):
            for three in subsets(3):
                for start in range(6):
                    for step in (-1, 5):
                        for length in range(13):
                            self.check_case(start, step, length, [(2, two), (3, three)])

    def test_random_arithmetic_progressions(self):
        rng = Random(845)
        for _ in range(700):
            rules = [(m, [rng.randrange(-m, 2*m) for _ in range(rng.randrange(5))])
                     for m in rng.sample([4, 9, 5, 7, 11, 13, 17], rng.randint(1, 7))]
            self.check_case(rng.randrange(-500, 501), rng.choice([-19, 1, 23]), rng.randrange(256),
                        rules, scale=rng.choice([1, 3, 91, 6**19]), extra=range(1, 24, 2))

    def test_cycles_and_complement(self):
        rules = [(4, [0, 3]), (9, [-1]), (5, [1, 6])]
        period = prod(m for m, _ in rules)
        copies = 10**35
        self.assertEqual(bounds(period * copies, rules), (64 * copies, 64 * copies))
        for length in (period - 1, period + 1, 2 * period - 1, 3 * period + 49):
            self.check_case(-8, 13, length, rules)

    def test_unrestricted_and_empty(self):
        self.assertEqual(bounds(0, [(7, [1])]), (0, 0))
        self.assertEqual(bounds(17, []), (17, 17))
        self.assertEqual(bounds(130, [(13, [])]), (130, 130))
        self.assertEqual(bounds(130, [(13, range(13))]), (0, 0))

    def test_grid(self):
        rules = [(m, [0, 1]) for m in (7, 11, 13, 17, 19, 23)]
        self.check_case(381, -29, 100000, rules, extra=range(1, 301))
        self.assertEqual(bounds(100000, rules, extra=range(1, 301)), (35165, 36128))

    def test_validation(self):
        for kw in (dict(step=0), dict(step=6), dict(extra=[0]), dict(scale=0)):
            with self.assertRaises(ValueError):
                bounds(10, [(3, [1])], **kw)
        for rules in ([(0, [0])], [(1, [0])], [(4, []), (6, [1])]):
            with self.assertRaises(ValueError):
                bounds(4, rules)
        for bad in (1.5, True, "x"):
            with self.assertRaises(TypeError):
                bounds(bad, [])
            with self.assertRaises(TypeError):
                bounds(8, [(4, [bad])])
        with self.assertRaises(ValueError):
            bounds(-5, [])


if __name__ == "__main__":
    unittest.main()
