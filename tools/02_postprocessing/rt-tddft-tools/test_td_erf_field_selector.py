import argparse
import importlib.util
import sys
import unittest
from pathlib import Path

import numpy as np


SCRIPT = Path(__file__).with_name("td_erf_field_selector.py")
SPEC = importlib.util.spec_from_file_location("td_erf_field_selector", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class ErfFieldSelectorTests(unittest.TestCase):
    def test_normalized_field_contract(self):
        values = MODULE.shifted_erf(np.asarray([0.0, 100.0]), 0.5, 1.0e-4)
        self.assertAlmostEqual(values[0], 0.0, places=15)
        self.assertAlmostEqual(values[1], 1.0, places=15)

    def test_common_time_quantum(self):
        self.assertAlmostEqual(MODULE.common_time_quantum((0.01, 0.10, 0.15)), 0.30)

    def test_card_fingerprint_is_deterministic(self):
        args = argparse.Namespace(
            gap_ev=2.0,
            eta=1.0e-4,
            h1_fs=0.1,
            h2_fs=0.15,
            amplitude_v_per_angstrom=0.001,
            delta=1.0e-3,
            sample_fs=0.6,
        )
        candidate = MODULE.Candidate(0.5, 1.0e-4, 5.0, 8.0, 9.0, 100, (1e-5, 2e-5, 3e-5), (2.0, 2.1, 2.2))
        first = MODULE.make_card(args, candidate)
        second = MODULE.make_card(args, candidate)
        self.assertEqual(first["field_fingerprint_sha256"], second["field_fingerprint_sha256"])
        self.assertEqual(first["selection"]["steps_fs"], [0.01, 0.1, 0.15])

    def test_joint_selection_meets_target_for_all_steps(self):
        candidate = MODULE.select_field(2.0, 1.0e-4, 0.10, 0.15, 1.0e-3, 1.0)
        self.assertLessEqual(candidate.lambda_max, 1.0e-4)
        self.assertEqual(len(candidate.lambda_each), 3)


if __name__ == "__main__":
    unittest.main()
