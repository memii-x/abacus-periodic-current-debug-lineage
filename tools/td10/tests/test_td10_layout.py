"""Offline launcher regression tests. Run with python3 tools/test_td10_layout.py."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import unittest


LAYOUT = Path(__file__).resolve().parents[1] / "bin" / "td10-layout"
BASE = """INPUT_PARAMETERS
calculation md
esolver_type tddft
basis_type lcao
smearing_method fixed
td_orthonormalize 1
td_stype 2
td_propagator 3
dft_functional pbe
symmetry -1
md_type nve
estep_per_md 5
nz 96
"""


class LayoutTest(unittest.TestCase):
    def run_case(self, extra, shape, reason, site="125", cores=32, predict="motion",
                 mesh="4 4 4", orbital=None, base=BASE):
        env = {k: v for k, v in os.environ.items() if not k.startswith("ABACUS_RT_")}
        env["ABACUS_RT_MOVING_GAUGE_PROBE"] = "1"
        env["ABACUS_RT_PREDICT"] = predict
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "KPT").write_text("K_POINTS\n0\nGamma\n%s 0 0 0\n" % mesh)
            if orbital is not None:
                (root / "STRU").write_text("ATOMIC_SPECIES\nX 1 X.upf\nNUMERICAL_ORBITAL\nX.orb\n")
                (root / "OrbDir").mkdir()
                (root / "OrbDir/X.orb").write_text(orbital)
            (root / "INPUT").write_text(base + extra + "\n")
            result = subprocess.run([sys.executable, "-B", str(LAYOUT), str(cores), site],
                                    cwd=folder, env=env, universal_newlines=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            self.assertEqual((root / "INPUT").read_text(), base + extra + "\n")
        self.assertEqual(result.returncode == 0, shape is not None, result.stderr)
        self.assertEqual(result.stdout.strip(), shape or "")
        self.assertIn(reason, result.stderr)
        return result.stderr

    def test_periodic_support_and_cost_terms(self):
        """Names, charge storage order and equivalent images cannot set the score."""
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "KPT").write_text("K_POINTS\n0\nGamma\n7 7 3 0 0 0\n")
            env = {k: v for k, v in os.environ.items() if not k.startswith("ABACUS_RT_")}
            env["ABACUS_RT_MOVING_GAUGE_PROBE"] = "1"
            text = BASE + "nbands 10\nnx 48\nny 48\necutwfc 80\nout_current 2\n"
            (root / "INPUT").write_text(text)
            (root / "basis.orb").write_text("Radius Cutoff(a.u.) 7\nNumber of Sorbital--> 2\n"
                                           "Number of Porbital--> 2\nNumber of Dorbital--> 1\n")

            def run(label, mode, point, nz, extra=""):
                (root / "STRU").write_text(
                    "ATOMIC_SPECIES\n%s 1 a.upf\nNUMERICAL_ORBITAL\nbasis.orb\n"
                    "LATTICE_CONSTANT\n1\nLATTICE_VECTORS\n8 0 0\n2 7 0\n0 0 %d\n"
                    "ATOMIC_POSITIONS\n%s\n%s\n0\n1\n0 0 %s 1 1 1\n" % (label, nz, mode, label, point))
                (root / "INPUT").write_text(text + extra)
                r = subprocess.run([sys.executable, "-B", str(LAYOUT), "32", "125"],
                                   cwd=folder, env=env, universal_newlines=True,
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
                self.assertEqual((root / "INPUT").read_text(), text + extra)
                return r.stdout, r.stderr
            ref = run("X", "Direct", .5, 28)
            self.assertEqual(ref, run("Y", "Direct", 1.5, 28))
            self.assertEqual(ref, run("Z", "Cartesian", 14, 28))
            for key in ("joint workload AO=13", "active=0.50", "setup=", "grid=", "fft=", "exchange=", "output=", "entries=", "banks="):
                self.assertIn(key, ref[1])
            self.assertIn("active=1.00", run("X", "Direct", .5, 10)[1])
            self.assertNotEqual(ref[1], run("X", "Direct", .5, 28, "out_current_k 1\n")[1])
            text = text.replace("out_current 2", "out_current 0")
            def buffers(log):
                return float(log.split("banks=")[1].split(",")[0])
            self.assertGreaterEqual(buffers(ref[1]) - buffers(run("X", "Direct", .5, 28)[1]), 3)
            for param in ("bz 3", "mixing_tau 1"):
                self.assertNotIn("joint workload", run("X", "Direct", .5, 28, param + "\n")[1])
            self.assertNotIn("joint workload", run("X", "Direct", "NaN", 28)[1])

    def test_support_is_independent_of_fft_axis(self):
        # A slab normal to x, y or z has the same work but different slab traffic.
        import runpy
        model = runpy.run_path(str(LAYOUT))
        volume = model["overlap_volume"]
        self.assertAlmostEqual(volume(2, 1, .5), 4*3.141592653589793/3)
        self.assertEqual(volume(1, 1, 2), 0.0)
        self.assertAlmostEqual(volume(1, 1, 1), 5*3.141592653589793/12)
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "a.orb").write_text("Radius Cutoff(a.u.) 6\nNumber of Sorbital--> 7\n")
            inp = dict(orbital_dir=str(root), stru_file=str(root / "STRU"), ecutwfc="100")
            vec = ["7 0 0", "2 6 0", "0 0 35"]
            pos = [".7", ".4", ".48"]
            runs = []
            for _ in range(3):
                (root / "STRU").write_text(
                    "ATOMIC_SPECIES\nX 1 x\nNUMERICAL_ORBITAL\na.orb\nLATTICE_CONSTANT\n1\n"
                    "LATTICE_VECTORS\n%s\nATOMIC_POSITIONS\nDirect\nX\n0\n2\n0 0 0\n%s\n"
                    % ("\n".join(vec), " ".join(pos)))
                runs.append(model["plane_work"](inp))
                vec, pos = vec[1:]+vec[:1], pos[1:]+pos[:1]
            self.assertNotEqual(runs[0][3], runs[1][3])
            self.assertAlmostEqual(runs[0][2], runs[1][2], places=10)
            self.assertAlmostEqual(runs[0][2], runs[2][2], places=10)
            self.assertEqual(runs[0][-1], runs[1][-1])
            self.assertEqual(runs[0][-1], runs[2][-1])

    def test_grid_setup_parallelism(self):
        import runpy
        setup = runpy.run_path(str(LAYOUT))["grid_setup"]
        # Two singleton types cannot share an OpenMP loop. Multiple
        # images of the same atom stay with its owner.
        singletons = [(1, 2.5), (1, 2.5)]
        self.assertEqual(setup(singletons, 1024, 4, 1), setup(singletons, 1024, 4, 8))
        self.assertEqual(setup(singletons, 1024, 8, 4), setup([(2, 2.5)], 1024, 4, 8))
        self.assertEqual(setup([(8, 2.5)], 1024, 4, 2), setup([(8, 2.5)], 1024, 2, 4))

    def test_periodic_matrix_entries(self):
        import runpy
        model = runpy.run_path(str(LAYOUT))
        vectors = [(8, 0, 0), (0, 8, 0), (0, 0, 8)]
        # One onsite block and both signs of three axial translations.
        _, entries = model["pair_work"]([(7, 5, (0, 0, 0))], vectors, (8, 8, 8), 512)
        self.assertEqual(entries, 7*7*7)

    def test_threshold(self):
        for extra, value, source, shape in [
            ("scf_thr 1e-10\ntd_scf_thr 1e-6", "1e-06", "td_scf_thr", "4 8"),
            ("scf_thr 1e-6\nTD_SCF_THR 1E-8 # boundary", "1e-08", "td_scf_thr", "8 4"),
            ("scf_thr 1e-6\ntd_scf_thr 1e-10", "1e-10", "td_scf_thr", "8 4"),
            ("scf_thr 1e-6\ntd_scf_thr 0", "1e-06", "scf_thr", "4 8"),
            ("scf_thr 1e-10\ntd_scf_thr -2", "1e-10", "scf_thr", "8 4"),
            ("scf_thr 1e-10", "1e-10", "scf_thr", "8 4"),
            ("scf_thr -1", "1e-07", "scf_thr (LCAO default)", "4 8"),
            ("", "1e-07", "scf_thr (LCAO default)", "4 8"),
        ]:
            with self.subTest(extra=extra):
                log = self.run_case(extra, shape, "threshold=%s from %s" % (value, source))
                self.assertIn("threshold > 1e-8" if shape == "4 8" else "threshold <= 1e-8", log)

    def test_other_rules(self):
        for site in ("235", "wsl", "standard"):
            self.run_case("td_scf_thr 1e-10", "4 8", "four-team", site=site)
        self.run_case("td_scf_thr 1e-6", "8 4", "k-count", predict="off")
        self.run_case("td_scf_thr 1e-6", "8 8", "k-count", cores=64)
        self.run_case("td_scf_thr 1e-10\nnbands 3", "4 8", "band blocks")
        self.run_case("nspin 4", "4 8", "four-team")
        self.run_case("td_scf_thr 1e-10", "4 8", "four-team", base=BASE.replace("td_propagator 3\n", ""))
        self.run_case("td_orthonormalize_every 2", "4 8", "four-team")
        self.run_case("kpar 2", None, "explicit -n and -c")
        self.run_case("md_restart 1\ntd_kpoint_symmetry 1", None, "Native restart")
        self.run_case("td_scf_thr nan", None, "must be finite")

    def test_gaussian_alias_and_default(self):
        base = BASE.replace("smearing_method fixed\n", "")
        for method in ("", "smearing_method gauss", "smearing_method gaussian"):
            self.run_case(method + "\nnbands 24\nnz 375", "8 8", "Gaussian, dense",
                          cores=64, mesh="18 18 1", base=base)

    def test_gaussian_large_band_count(self):
        gauss = "smearing_method gaussian\nnbands 24\nscf_thr 1e-6\nnz 375"
        self.run_case(gauss, "8 8", "Gaussian, dense", cores=64, mesh="18 18 1")
        self.run_case(gauss, "4 8", "Gaussian, conservative")
        self.run_case(gauss, "4 16", "conservative", cores=64, predict="off")
        self.run_case(gauss, "4 16", "four-team", cores=64, site="235")
        self.run_case(gauss+"\ntd_kpoint_symmetry 1", "4 16", "upper bound", cores=64)
        self.run_case(gauss+"\nnspin 2", "4 16", "four-team", cores=64)
        self.run_case(gauss+"\nbx 4", "4 16", "conservative", cores=64)

    def test_shallow_grid_and_orbital_width(self):
        info = "symmetry -1\nmd_type nve\nnbands 14\nnz 50\ntd_scf_thr 1e-8\norbital_dir OrbDir"
        plain = ("Radius Cutoff(a.u.) 9\nNumber of Sorbital--> 2\n"
                 "Number of Porbital--> 2\nNumber of Dorbital--> 1\n")
        wide = plain+"Number of Forbital--> 1\n"
        self.run_case(info, "8 4", "up to 25 z groups", orbital=wide)
        for header in (None, "", plain):
            self.run_case(info, "4 8", "uneven shallow", orbital=header)
        self.run_case(info+"\nbz 5", "4 8", "uneven shallow", orbital=wide)
        self.run_case(info+"\nnbands 2", "4 8", "band blocks", orbital=wide)

    def test_gaussian_short_solves(self):
        info = "smearing_method gaussian\nnbands 14\nnz 50\norbital_dir OrbDir\ntd_scf_thr 1e-8"
        wide = ("Radius Cutoff(a.u.) 9\nNumber of Sorbital--> 2\nNumber of Porbital--> 2\n"
                "Number of Dorbital--> 2\nNumber of Forbital--> 1\n")
        self.run_case(info, "8 4", "narrow bands", orbital=wide, mesh="6 6 6")
        self.run_case(info, "16 4", "narrow bands", cores=64, orbital=wide, mesh="7 7 7")
        self.run_case(info, "4 16", "conservative", cores=64, orbital=wide, mesh="4 4 4")
        self.run_case(info, "4 16", "conservative", cores=64, mesh="7 7 7")
        for item in ("nbands 24", "bz 5", "nz 30", "symmetry 0", "mixing_tau 1"):
            self.run_case(info+"\n"+item, "4 16", "conservative", cores=64, orbital=wide, mesh="7 7 7")

    def test_force_and_k_balance(self):
        one = "estep_per_md 1\nnbands 100\ncal_force 1\nnz 480"
        self.run_case(one, "8 8", "deep grid", cores=64, mesh="4 4 1")
        self.run_case(one, "4 16", "standard k-count", cores=64, mesh="5 5 1")
        self.run_case(one, "4 8", "force every")
        self.run_case(one+"\nnbands 40", "8 4", "standard k-count")
        self.run_case(one+"\ncal_force 0", "4 8", "force every")
        base = BASE.replace("estep_per_md 5\n", "")
        self.run_case("nbands 100\nnz 480", "4 8", "force every", base=base)
        self.run_case(one, "8 4", "standard k-count", predict="off")

    def test_semilocal_capability_and_exx_tau_boundaries(self):
        for functional in ("PBEsol", "pbesol", "lda", "pwlda"):
            with self.subTest(functional=functional):
                base = BASE.replace("dft_functional pbe\n", "dft_functional %s\n" % functional)
                self.run_case("td_scf_thr 1e-10", "8 4", "threshold <= 1e-8", base=base)
        for blocked in ("hse", "pbe0", "scan", "default"):
            with self.subTest(blocked=blocked):
                base = BASE.replace("dft_functional pbe\n", "dft_functional %s\n" % blocked)
                self.run_case("td_scf_thr 1e-10", "4 8", "four-team", base=base)
        gauss_pbesol = ("INPUT_PARAMETERS\ncalculation md\nesolver_type tddft\nbasis_type lcao\n"
                        "smearing_method gaussian\ntd_orthonormalize 1\ntd_stype 2\ntd_propagator 3\n"
                        "dft_functional PBEsol\nsymmetry -1\nmd_type nve\nestep_per_md 5\n"
                        "nbands 14\nnz 50\norbital_dir OrbDir\ntd_scf_thr 1e-8\n")
        wide = ("Radius Cutoff(a.u.) 9\nNumber of Sorbital--> 2\nNumber of Porbital--> 2\n"
                "Number of Dorbital--> 2\nNumber of Forbital--> 1\n")
        self.run_case("", "16 4", "narrow bands", cores=64, orbital=wide, mesh="7 7 7", base=gauss_pbesol)
        self.run_case("mixing_tau 1", "4 16", "conservative", cores=64, orbital=wide, mesh="7 7 7", base=gauss_pbesol)


if __name__ == "__main__":
    unittest.main()
