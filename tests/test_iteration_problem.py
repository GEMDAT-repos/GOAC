"""Regression tests for Iteration_Problem configuration counting."""

import math
from pathlib import Path
import unittest

import numpy as np

from GOAC.IterationProblem import Iteration_Problem


class IterationProblemConfigurationCountTests(unittest.TestCase):
    def test_constructor_without_float128(self):
        float128 = getattr(np, "float128", None)
        if float128 is not None:
            del np.float128

        try:
            problem = Iteration_Problem(
                cif_file=str(Path(__file__).parents[1] / "LCO.cif"),
                fixed_sites=[],
                charges={
                    "Li*": (1.0, 0.1),
                    "Co*": (3.0, 0.1),
                    "O*": (-2.0, 0.1),
                },
                supercell=[1, 1, 1],
            )
        finally:
            if float128 is not None:
                np.float128 = float128

        # LCO.cif has 36 half-occupied Li positions: 18 Li ions and 18 vacancies.
        self.assertAlmostEqual(
            problem.total_combinations,
            math.log10(math.comb(36, 18)),
            places=9,
        )


if __name__ == "__main__":
    unittest.main()
