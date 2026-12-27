"""Tests for portable configuration-count logarithms."""

import math
import unittest

from GOAC.configuration_counts import (
    log10_multinomial,
    total_log10_configuration_count,
)


class ConfigurationCountTests(unittest.TestCase):
    def test_matches_exact_multinomial_counts(self):
        cases = [
            (8, [4], 70),
            (8, [3, 2], 560),
            (4, [1, 1, 1], 24),
            (4, [4], 1),
            (4, [], 1),
        ]

        for num_positions, ion_counts, expected_count in cases:
            with self.subTest(num_positions=num_positions, ion_counts=ion_counts):
                self.assertAlmostEqual(
                    log10_multinomial(num_positions, ion_counts),
                    math.log10(expected_count),
                    places=12,
                )

    def test_large_count_matches_exact_integer_combinatorics(self):
        num_positions = 10_000
        ion_count = num_positions // 2
        expected = math.log10(math.comb(num_positions, ion_count))

        self.assertAlmostEqual(
            log10_multinomial(num_positions, [ion_count]),
            expected,
            places=9,
        )

    def test_total_is_sum_of_per_site_logs(self):
        site_logs = [
            log10_multinomial(8, [4]),
            log10_multinomial(4, [2]),
        ]

        self.assertAlmostEqual(
            total_log10_configuration_count(site_logs),
            math.log10(70 * 6),
            places=12,
        )

    def test_no_iterative_sites_has_zero_log_count(self):
        self.assertEqual(total_log10_configuration_count([]), 0.0)


if __name__ == "__main__":
    unittest.main()
