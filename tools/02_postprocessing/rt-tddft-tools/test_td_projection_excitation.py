import importlib.util
import struct
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np


SCRIPT = Path(__file__).with_name("td_projection_excitation.py")
SPEC = importlib.util.spec_from_file_location("td_projection_excitation", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class ProjectionPostprocessorTests(unittest.TestCase):
    def test_binary_complex_wfc_reader(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "wfk2g5_nao.dat"
            nbands, nbasis = 2, 3
            with path.open("wb") as handle:
                handle.write(struct.pack("<i3d2i", 2, 0.1, 0.2, 0.3, nbands, nbasis))
                for band in range(nbands):
                    handle.write(struct.pack("<i2d", band + 1, band + 0.5, 0.25))
                    for orbital in range(nbasis):
                        handle.write(struct.pack("<2d", band + orbital, band - orbital))
            wfc = MODULE.read_binary_complex_wfc(path)
            self.assertEqual(wfc.k_index, 2)
            self.assertEqual(wfc.coefficients.shape, (3, 2))
            self.assertEqual(wfc.coefficients[2, 1], 3 - 1j)
            np.testing.assert_allclose(wfc.weights, [0.25, 0.25])

    def test_hcontainer_csr_reader_and_phase(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "matrix.csr"
            path.write_text(
                """ --- Ionic Step 1 ---
 1 # number of spin directions
 1 # spin index
 2 # number of localized basis
 2 # number of Bravais lattice vector R

 test
 1.0
 2 0 0
 0 3 0
 0 0 4
 X
 1
 Direct
 0 0 0

 # CSR Format
 0 0 0 2
 # CSR values
 (1.0,0.0) (2.0,0.0)
 # CSR column indices
 0 1
 # CSR row pointers
 0 1 2
 1 0 0 1
 # CSR values
 (0.0,1.0)
 # CSR column indices
 1
 # CSR row pointers
 0 1 1
""",
                encoding="utf-8",
            )
            matrix_r = MODULE.read_hcontainer_csr(path)
            folded = MODULE.fold_matrix(
                matrix_r,
                np.asarray([0.25, 0.0, 0.0]),
                np.asarray([0.0, 0.0, 0.0]),
            )
            expected = np.diag([1.0, 2.0]).astype(complex)
            expected[0, 1] = -1.0
            np.testing.assert_allclose(folded, expected, atol=1e-14)

    def test_subspace_loss_is_rotation_invariant(self):
        rng = np.random.default_rng(7)
        raw = rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5))
        overlap = raw.conj().T @ raw + np.eye(5)
        evals, evecs = np.linalg.eigh(overlap)
        metric_inv_sqrt = evecs @ np.diag(evals ** -0.5) @ evecs.conj().T
        c_ref = metric_inv_sqrt[:, :3]
        c_td = c_ref.copy()
        q1, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        q2, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
        loss, sigma, trace_loss = MODULE.occupied_subspace_loss(
            c_ref @ q1, c_td @ q2, overlap
        )
        self.assertAlmostEqual(loss, 0.0, places=12)
        self.assertAlmostEqual(trace_loss, 0.0, places=12)
        np.testing.assert_allclose(sigma, np.ones(3), atol=1e-12)

    def test_loss_detects_one_orthogonal_excitation(self):
        overlap = np.eye(4, dtype=complex)
        c_ref = np.eye(4, dtype=complex)[:, :2]
        c_td = np.column_stack([c_ref[:, 0], np.eye(4)[:, 2]])
        loss, sigma, trace_loss = MODULE.occupied_subspace_loss(c_ref, c_td, overlap)
        self.assertAlmostEqual(loss, 1.0, places=14)
        self.assertAlmostEqual(trace_loss, 1.0, places=14)
        np.testing.assert_allclose(sigma, [1.0, 0.0], atol=1e-14)

    def test_metric_orthonormalization_preserves_subspace(self):
        overlap = np.diag([1.0, 2.0, 3.0, 4.0]).astype(complex)
        c_ref = np.column_stack(
            [np.asarray([1.0, 0.0, 0.0, 0.0]),
             np.asarray([0.0, 2.0 ** -0.5, 0.0, 0.0])]
        ).astype(complex)
        c_drifted = c_ref @ np.asarray([[1.0001, 0.02], [0.0, 0.9998]])
        repaired, gram_min, gram_max = MODULE.metric_orthonormalize(
            c_drifted, overlap
        )
        self.assertGreater(gram_min, 0.0)
        self.assertGreater(gram_max, 0.0)
        self.assertLess(MODULE.orthonormality_error(repaired, overlap), 1e-12)
        loss, _, trace_loss = MODULE.occupied_subspace_loss(c_ref, repaired, overlap)
        self.assertAlmostEqual(loss, 0.0, places=12)
        self.assertAlmostEqual(trace_loss, 0.0, places=12)


if __name__ == "__main__":
    unittest.main()

