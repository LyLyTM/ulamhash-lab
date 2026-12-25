import unittest
from fractions import Fraction
from itertools import permutations

from ulamhash.core import (
    MIXTURES, family_stats, family_vectors, fresh_record_collision,
    inc_subseq_count, ksub_collision, lis_length, lis_length_dp,
    mixture_distortion, parity, random_sigma, record_hash, record_sequence,
    relative_perm, structured_sigmas, ulam_similarity,
)


class TestBasics(unittest.TestCase):
    def test_lis_vs_dp_oracle(self):
        for n in range(1, 8):
            for sigma in permutations(range(n)):
                self.assertEqual(lis_length(sigma), lis_length_dp(sigma))

    def test_ulam_similarity(self):
        self.assertEqual(ulam_similarity((0, 1, 2), (2, 1, 0)), Fraction(1, 3))
        self.assertEqual(ulam_similarity((2, 0, 1), (2, 0, 1)), Fraction(1))
        # relabelling invariance: s(pi, sigma) depends only on relative perm
        pi, sigma = (2, 0, 3, 1), (1, 3, 0, 2)
        rel = relative_perm(pi, sigma)
        self.assertEqual(ulam_similarity(pi, sigma),
                         Fraction(lis_length(rel), 4))

    def test_lis_census_counts(self):
        # known LIS distribution rows (Robinson-Schensted)
        expected = {
            4: {1: 1, 2: 13, 3: 9, 4: 1},
            5: {1: 1, 2: 41, 3: 61, 4: 16, 5: 1},
            6: {1: 1, 2: 131, 3: 381, 4: 181, 5: 25, 6: 1},
        }
        from collections import Counter
        for n, row in expected.items():
            got = Counter(lis_length(s) for s in permutations(range(n)))
            self.assertEqual(dict(got), row)

    def test_parity(self):
        self.assertEqual(parity((0, 1, 2)), 0)
        self.assertEqual(parity((1, 0, 2)), 1)
        self.assertEqual(parity((2, 1, 0)), 1)


class TestRecordHash(unittest.TestCase):
    def test_record_sequence(self):
        self.assertEqual(record_sequence((0, 1, 2, 3), (3, 1, 2, 0)), (0, 1, 3))

    def test_same_prio_alternating_collapses(self):
        # depth >= 2 with reused priorities = global minimum element only
        for n in range(2, 7):
            for order in permutations(range(n)):
                for prio in permutations(range(n)):
                    gmin = min(range(n), key=lambda e: prio[e])
                    self.assertEqual(record_hash(order, prio, 2), (gmin,))
                    self.assertEqual(record_hash(order, prio, 5), (gmin,))

    def test_record1_support_is_first_element_zero(self):
        for n in range(2, 7):
            perms, lis, fams = family_vectors(n)
            support = {s for s in perms if fams["record1"][s] > 0}
            self.assertEqual(support, {s for s in perms if s[0] == 0})
            self.assertEqual(len(support), len(perms) // n)

    def test_fresh_record_mc_identity(self):
        # sigma = identity collides with probability 1 at any depth
        self.assertEqual(
            fresh_record_collision((0, 1, 2, 3), 3, 50, seed=1), 1.0)


class TestFamilies(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = {n: family_vectors(n) for n in range(2, 7)}

    def test_position_never_violates(self):
        # fixed points form an increasing subsequence: p <= s always
        for n, (perms, lis, fams) in self.data.items():
            st = family_stats(n, fams["position"], lis)
            self.assertEqual(st["violations"], 0)

    def test_ksub_at_least_3_never_violates_census(self):
        for n, (perms, lis, fams) in self.data.items():
            for k in range(3, n + 1):
                st = family_stats(n, fams[f"ksub{k}"], lis)
                self.assertEqual(st["violations"], 0, (n, k))

    def test_ksub2_violates_from_n4(self):
        for n in range(4, 7):
            perms, lis, fams = self.data[n]
            self.assertGreater(
                family_stats(n, fams["ksub2"], lis)["violations"], 0)

    def test_record1_ratio_range_n6(self):
        perms, lis, fams = self.data[6]
        st = family_stats(6, fams["record1"], lis)
        self.assertEqual(st["zeros"], 600)
        self.assertEqual(st["max_ratio"], Fraction(5, 3))
        self.assertEqual(st["min_ratio"], Fraction(5, 6))
        self.assertEqual(st["scaled_distortion"], Fraction(2))

    def test_trivial_scaled_distortion_is_n(self):
        for n, (perms, lis, fams) in self.data.items():
            st = family_stats(n, fams["trivial"], lis)
            self.assertEqual(st["scaled_distortion"], Fraction(n))

    def test_ksub_collision_matches_census(self):
        # BIT DP count vs brute-force subset enumeration in the census
        for n in range(2, 7):
            perms, lis, fams = self.data[n]
            for sigma in perms[::37]:
                for k in range(2, n + 1):
                    self.assertEqual(ksub_collision(sigma, k),
                                     fams[f"ksub{k}"][sigma])

    def test_inc_subseq_count_identity(self):
        import math
        for n in (5, 9):
            for k in range(1, n + 1):
                self.assertEqual(
                    inc_subseq_count(tuple(range(n)), k), math.comb(n, k))
                self.assertEqual(
                    inc_subseq_count(tuple(range(n - 1, -1, -1)), k),
                    n if k == 1 else 0)


class TestMixtures(unittest.TestCase):
    def test_mixture_weights_sum_to_one(self):
        for n, (weights, _d) in MIXTURES.items():
            self.assertEqual(sum(weights.values()), Fraction(1))

    def test_mixture_exact_distortion(self):
        for n, (weights, d) in MIXTURES.items():
            perms, lis, fams = family_vectors(n)
            lo, hi, _worst = mixture_distortion(n, weights, perms, lis, fams)
            # p <= s everywhere and s/p <= D everywhere, exactly
            self.assertGreaterEqual(lo, Fraction(1))
            self.assertLessEqual(hi, d)
            self.assertEqual(hi, d)  # bound is attained in the census

    def test_n3_distortion_one_is_optimal(self):
        # D >= 1 for any hash with s/D <= p <= s; mixture attains D = 1,
        # i.e. p_mix(sigma) = s(sigma) exactly for every sigma at n = 3.
        weights, d = MIXTURES[3]
        self.assertEqual(d, Fraction(1))
        perms, lis, fams = family_vectors(3)
        lo, hi, _ = mixture_distortion(3, weights, perms, lis, fams)
        self.assertEqual((lo, hi), (Fraction(1), Fraction(1)))


class TestStructured(unittest.TestCase):
    def test_structured_lis(self):
        sig = structured_sigmas(64)
        self.assertEqual(lis_length(sig["reverse"]), 1)
        self.assertEqual(lis_length(sig["blockswap"]), 32)
        self.assertEqual(lis_length(sig["rotation"]), 63)
        self.assertEqual(lis_length(sig["grid-transpose"]), 15)
        self.assertEqual(lis_length(sig["decblocks4"]), 16)

    def test_ksub2_blockswap_formula(self):
        # agreeing pairs = pairs inside one block: 2*C(n/2,2)/C(n,2)
        import math
        for n in (16, 64, 256):
            sigma = structured_sigmas(n)["blockswap"]
            self.assertEqual(ksub_collision(sigma, 2),
                             Fraction(2 * math.comb(n // 2, 2),
                                      math.comb(n, 2)))

    def test_random_sigma_deterministic(self):
        self.assertEqual(random_sigma(32, 7), random_sigma(32, 7))
        self.assertEqual(sorted(random_sigma(32, 7)), list(range(32)))


if __name__ == "__main__":
    unittest.main()
