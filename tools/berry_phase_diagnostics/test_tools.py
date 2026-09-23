#!/usr/bin/env python3
"""Small local tests for the Berry diagnostic evidence and comparison tools."""

from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


TOOLS = Path(__file__).resolve().parent
SOURCE_ROOT = TOOLS.parents[1]


def run_tool(name: str, *arguments: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-X", "utf8", str(TOOLS / name), *arguments],
        text=True,
        capture_output=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )


class BerryDiagnosticToolsTest(unittest.TestCase):
    def test_real_ao_link_reference_gate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest = root / "manifest.json"
            payload = {
                "logs": {
                    "factor1": {"metrics": {"record_count": 5, "max_Q_abs_error": 1.5e-3}},
                    "factor8": {
                        "metrics": {
                            "record_count": 5,
                            "max_S_abs_error": 1.8e-6,
                            "max_T_abs_error": 9.0e-7,
                            "max_Q_abs_error": 1.9e-5,
                            "max_observed_link_order2_abs_error": 1.4e-4,
                        }
                    },
                },
                "q_scaling_factor8": {
                    "doubling_q_error_ratios": {
                        "order1_00125_to_0025": 4.0,
                        "order1_0025_to_005": 4.0,
                        "order2_00125_to_0025": 8.0,
                        "order2_0025_to_005": 8.0,
                    }
                },
            }
            manifest.write_text(json.dumps(payload), encoding="utf-8")
            command = run_tool("evaluate_ao_link_reference.py", "--manifest", str(manifest))
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("real_ao_link_gate=PASS", command.stdout)

            payload["q_scaling_factor8"]["doubling_q_error_ratios"]["order2_0025_to_005"] = 6.0
            manifest.write_text(json.dumps(payload), encoding="utf-8")
            command = run_tool("evaluate_ao_link_reference.py", "--manifest", str(manifest))
            self.assertNotEqual(command.returncode, 0)
            self.assertIn("real_ao_link_gate=FAIL", command.stdout)

    def test_independent_exact_link_reference_gate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            manifest = root / "manifest.json"
            payload = {
                "logs": {
                    "factor1": {"metrics": {"record_count": 5, "max_observed_link_order1_abs_error": 1.0e-2, "max_observed_link_order2_abs_error": 1.5e-4}},
                    "factor8": {"metrics": {"record_count": 5, "max_observed_link_order1_abs_error": 9.8e-3, "max_observed_link_order2_abs_error": 1.4e-4}},
                },
                "q_scaling_factor8": {
                    "metrics": {
                        "00125": {"max_observed_link_order1_abs_error": 6.0e-4, "max_observed_link_order2_abs_error": 2.0e-6},
                        "0025": {"max_observed_link_order1_abs_error": 2.4e-3, "max_observed_link_order2_abs_error": 1.6e-5},
                        "005": {"max_observed_link_order1_abs_error": 9.8e-3, "max_observed_link_order2_abs_error": 1.4e-4},
                    },
                    "doubling_q_error_ratios": {
                        "order1_00125_to_0025": 4.0,
                        "order1_0025_to_005": 4.0,
                        "order2_00125_to_0025": 8.0,
                        "order2_0025_to_005": 8.0,
                    },
                },
            }
            manifest.write_text(json.dumps(payload), encoding="utf-8")
            command = run_tool("evaluate_exact_link_reference.py", "--manifest", str(manifest))
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("exact_link_reference_gate=PASS", command.stdout)

            payload["q_scaling_factor8"]["metrics"]["005"]["max_observed_link_order2_abs_error"] = 1.0e-2
            manifest.write_text(json.dumps(payload), encoding="utf-8")
            command = run_tool("evaluate_exact_link_reference.py", "--manifest", str(manifest))
            self.assertNotEqual(command.returncode, 0)
            self.assertIn("exact_link_reference_gate=FAIL", command.stdout)

    def test_independent_determinant_reference_gate(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            log = root / "reference.log"
            log.write_text(
                "\n".join(
                    [
                        " BERRY_DETERMINANT_REFERENCE ik_L=0 ik_R=1 "
                        "delta_phase=3.0e-15 delta_log_abs=-4.0e-16 status=PASS",
                        " BERRY_DETERMINANT_REFERENCE ik_L=1 ik_R=2 "
                        "delta_phase=-2.0e-15 delta_log_abs=1.0e-16 status=PASS",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            metrics = root / "metrics.json"
            command = run_tool(
                "evaluate_determinant_reference.py", "--log", str(log), "--metrics-out", str(metrics)
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("determinant_reference_gate=PASS", command.stdout)
            payload = json.loads(metrics.read_text(encoding="utf-8"))
            self.assertEqual(payload["independent_determinant_reference"]["record_count"], 2)

            log.write_text(
                " BERRY_DETERMINANT_REFERENCE ik_L=0 ik_R=1 "
                "delta_phase=2.0e-10 delta_log_abs=0.0 status=PASS\n",
                encoding="utf-8",
            )
            command = run_tool("evaluate_determinant_reference.py", "--log", str(log))
            self.assertNotEqual(command.returncode, 0)
            self.assertIn("determinant_reference_gate=FAIL", command.stdout)

    def test_precision_gate_accepts_and_rejects_declared_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            metrics = root / "metrics.json"
            metrics.write_text(
                json.dumps(
                    {
                        "fixed_wavefunction": {
                            "record_count": 3300,
                            "status_counts": {"PASS": 3300},
                            "max_nonfinite_records": 0,
                            "max_first_order_info": 0,
                            "max_abs_determinant_phase_delta_rad": 3.8e-3,
                        },
                        "short_td_pj": {
                            "field_V_per_m": 1.0e4,
                            "integrated_current_polarization_corr": 0.998,
                            "integrated_rms_residual_over_peak_delta_P": 0.04,
                        },
                    }
                ),
                encoding="utf-8",
            )
            command = run_tool("evaluate_precision_gates.py", "--metrics", str(metrics))
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("precision_gate=PASS", command.stdout)

            failed = json.loads(metrics.read_text(encoding="utf-8"))
            failed["fixed_wavefunction"]["max_abs_determinant_phase_delta_rad"] = 6.0e-3
            metrics.write_text(json.dumps(failed), encoding="utf-8")
            command = run_tool("evaluate_precision_gates.py", "--metrics", str(metrics))
            self.assertNotEqual(command.returncode, 0)
            self.assertIn("precision_gate=FAIL", command.stdout)

    def test_ao_moment_reference_parser_and_direct_fixture(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            orbital = root / "simple.orb"
            orbital.write_text(
                "\n".join(
                    [
                        "Element Si",
                        "Mesh 5",
                        "dr 0.5",
                        "Type                   L                   N",
                        "                   0                   0                   0",
                        "1.0 0.8 0.5 0.2 0.0",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            probe = root / "probe.log"
            probe.write_text(
                " BERRY_MOMENT_PROBE index=0 iw1=0 iw2=0 atom1=0 atom2=0 "
                "R=(0,0,0) S=0 rcut_sum=1 Q=(0,0,0,0,0,0)\n",
                encoding="utf-8",
            )
            command = run_tool(
                "ao_moment_reference.py",
                "--orbital",
                str(orbital),
                "--probe-log",
                str(probe),
                "--radial-order",
                "20",
                "--cosine-order",
                "12",
                "--azimuth-order",
                "16",
                "--q",
                "0.01,0.0,0.0",
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            payload = json.loads(command.stdout)
            self.assertEqual(len(payload["records"]), 1)
            self.assertGreater(payload["records"][0]["reference_S"], 0.0)
            self.assertGreater(payload["records"][0]["reference_Q"][0], 0.0)
            self.assertIn("observed_link_order2_abs_error", payload["records"][0])
            self.assertIn("link_order3_abs_error", payload["records"][0])

    def test_ao_moment_reference_accepts_real_low_l_channels(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            orbital = root / "low_l.orb"
            orbital.write_text(
                "\n".join(
                    [
                        "Element Si",
                        "Mesh 5",
                        "dr 0.5",
                        "Type                   L                   N",
                        "                   0                   0                   0",
                        "1.0 0.8 0.5 0.2 0.0",
                        "Type                   L                   N",
                        "                   0                   1                   0",
                        "0.7 0.6 0.4 0.1 0.0",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            probe = root / "probe.log"
            probe.write_text(
                " BERRY_MOMENT_PROBE index=0 iw1=0 iw2=0 atom1=0 atom2=0 "
                "L1=1 N1=0 m1=0 L2=0 N2=0 m2=0 "
                "R=(0,0,0) S=0 rcut_sum=1 Q=(0,0,0,0,0,0)\n",
                encoding="utf-8",
            )
            command = run_tool(
                "ao_moment_reference.py",
                "--orbital",
                str(orbital),
                "--probe-log",
                str(probe),
                "--radial-order",
                "20",
                "--cosine-order",
                "12",
                "--azimuth-order",
                "16",
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            payload = json.loads(command.stdout)
            record = payload["records"][0]
            self.assertEqual((record["L1"], record["L2"]), (1, 0))
            self.assertLess(record["S_abs_error"], 1.0e-12)
            self.assertLess(record["Q_abs_error_max"], 1.0e-12)

    def test_ao_moment_reference_r3_and_four_direction_q_halving(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            orbital = root / "s.orb"
            orbital.write_text(
                "\n".join(
                    [
                        "Element Si",
                        "Mesh 5",
                        "dr 0.5",
                        "Type                   L                   N",
                        "                   0                   0                   0",
                        "1.0 0.8 0.5 0.2 0.0",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            probe = root / "probe.log"
            probe.write_text(
                " BERRY_MOMENT_KMESH factor=4 base=100 auxiliary=400\n"
                " BERRY_MOMENT_PROBE index=0 iw1=0 iw2=0 atom1=0 atom2=1 "
                "R=(0.25,-0.35,0.45) S=0 rcut_sum=1 Q=(0,0,0,0,0,0) "
                "R3=(0,0,0,0,0,0,0,0,0,0)\n",
                encoding="utf-8",
            )
            json_output = root / "reference.json"
            command = run_tool(
                "ao_moment_reference.py",
                "--orb",
                str(orbital),
                "--probe-log",
                str(probe),
                "--factor",
                "4",
                "--json-out",
                str(json_output),
                "--radial-order",
                "20",
                "--cosine-order",
                "12",
                "--azimuth-order",
                "16",
                "--q-halving",
                "0.24",
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            payload = json.loads(json_output.read_text(encoding="utf-8"))
            self.assertEqual(payload["moment_kmesh_factor"], 4)
            self.assertEqual(payload["moment_kmesh_factor_source"], "probe_log")
            self.assertEqual(payload["probe_log"], str(probe))
            record = payload["records"][0]
            self.assertEqual(
                record["reference_R3_component_order"],
                ["xxx", "xxy", "xxz", "xyy", "xyz", "xzz", "yyy", "yyz", "yzz", "zzz"],
            )
            r3 = record["reference_R3"]
            self.assertEqual(len(r3), 10)
            self.assertTrue(all(math.isfinite(value) for value in r3))
            self.assertTrue(all(abs(value) > 1.0e-8 for value in r3))
            self.assertEqual(record["observed_R3_component_order"], record["reference_R3_component_order"])
            self.assertEqual(record["observed_R3"], [0.0] * 10)
            self.assertEqual(record["R3_nonfinite_count"], 0)
            self.assertAlmostEqual(record["R3_abs_error_max"], max(abs(value) for value in r3))

            directions = record["q_halving"]["directions"]
            self.assertEqual([entry["direction"] for entry in directions], ["x", "y", "z", "oblique_123"])
            for direction in directions:
                levels = direction["levels"]
                self.assertEqual(len(levels), 4)
                self.assertEqual([entry["scale"] for entry in levels], [1.0, 0.5, 0.25, 0.125])
                for entry in levels:
                    self.assertEqual(len(entry["direct_exp_minus_iqr"]), 2)
                    self.assertGreater(entry["order2_abs_error"], 0.0)
                    self.assertGreater(entry["order3_abs_error"], 0.0)
                    self.assertLess(entry["order3_abs_error"], entry["order2_abs_error"])
                # In the small-q regime, adding the independently integrated
                # cubic moment must change the leading residual from O(q^3)
                # to O(q^4), giving approximately 8x and 16x per halving.
                for index in range(3):
                    order2_ratio = levels[index]["order2_abs_error"] / levels[index + 1]["order2_abs_error"]
                    order3_ratio = levels[index]["order3_abs_error"] / levels[index + 1]["order3_abs_error"]
                    self.assertGreater(order2_ratio, 6.0)
                    self.assertLess(order2_ratio, 10.0)
                    self.assertGreater(order3_ratio, 12.0)
                    self.assertLess(order3_ratio, 20.0)

            mismatch = run_tool(
                "ao_moment_reference.py",
                "--orb",
                str(orbital),
                "--probe-log",
                str(probe),
                "--factor",
                "2",
            )
            self.assertEqual(mismatch.returncode, 1)
            self.assertIn("does not match probe-log factor=4", mismatch.stdout + mismatch.stderr)

    def test_independent_link_taylor_reference_orders_and_origin_shift(self) -> None:
        for q in ("0.1,0.0,0.0", "0.07,-0.05,0.03"):
            command = run_tool("link_taylor_reference.py", "--q", q, "--json")
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            payload = json.loads(command.stdout)
            self.assertGreater(payload["record"]["order1_abs_error"], 0.0)
            self.assertGreater(payload["record"]["order2_abs_error"], 0.0)
            self.assertGreater(payload["order1_halving_ratio"], 3.0)
            self.assertLess(payload["order1_halving_ratio"], 5.0)
            self.assertGreater(payload["order2_halving_ratio"], 6.0)
            self.assertLess(payload["order2_halving_ratio"], 10.0)
            self.assertLess(payload["origin_shift_abs_error"], 1.0e-14)

    def test_complex_link_matrix_reference_covers_directions_and_closed_chain(self) -> None:
        command = run_tool("link_taylor_reference.py", "--json")
        self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
        payload = json.loads(command.stdout)
        reference = payload["matrix_link_reference"]
        self.assertEqual(set(reference["directions"]), {"x", "y", "z", "xyz"})
        self.assertLess(max(record["factorization_abs_error"] for record in reference["directions"].values()), 1.0e-14)
        for record in reference["directions"].values():
            self.assertGreater(record["order1_matrix_abs_error"], 0.0)
            self.assertGreater(record["order2_matrix_abs_error"], 0.0)
            self.assertGreater(record["order1_matrix_halving_ratio"], 3.5)
            self.assertLess(record["order1_matrix_halving_ratio"], 4.5)
            self.assertGreater(record["order2_matrix_halving_ratio"], 7.5)
            self.assertLess(record["order2_matrix_halving_ratio"], 8.5)
        closed_chain = reference["closed_chain"]
        self.assertEqual(closed_chain["q_sum"], [0.0, 0.0, 0.0])
        self.assertGreater(closed_chain["order1_phase_halving_ratio"], 3.0)
        self.assertLess(closed_chain["order1_phase_halving_ratio"], 6.0)
        self.assertGreater(closed_chain["order2_phase_halving_ratio"], 6.0)
        self.assertLess(closed_chain["order2_phase_halving_ratio"], 10.0)

    def test_copied_runner_uses_external_absolute_tool_dir(self) -> None:
        wsl_executable = shutil.which("wsl.exe") or "wsl.exe"

        def wsl_path(path: Path) -> str:
            windows_path = str(path).replace("\\", "/")
            drive, remainder = windows_path[0].lower(), windows_path[2:]
            return f"/mnt/{drive}{remainder}"

        with tempfile.TemporaryDirectory() as temporary:
            copied = Path(temporary) / "copied-runner.sbatch"
            shutil.copy2(TOOLS / "run_64core_dt0100_pair.sbatch", copied)
            try:
                command = subprocess.run(
                    [
                        wsl_executable,
                        "--",
                        "env",
                        f"BERRY_TOOL_DIR={wsl_path(TOOLS)}",
                        "BERRY_PREFLIGHT_ONLY=1",
                        "bash",
                        wsl_path(copied),
                    ],
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                    capture_output=True,
                    check=False,
                )
            except FileNotFoundError:
                self.skipTest("wsl.exe is unavailable")
            if command.returncode != 0 and "distribution" in (command.stdout + command.stderr).lower():
                self.skipTest("WSL distribution is unavailable")
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("RUNNER_PREFLIGHT_PASS", command.stdout)
            self.assertNotIn("No such file or directory", command.stdout + command.stderr)

    def test_observable_gate_separates_text_from_numeric_and_provenance(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            baseline = root / "baseline.log"
            instrumented = root / "instrumented.log"
            baseline.write_text(
                "\n".join(
                    [
                        "TD_OBSERVABLE_SAMPLE step 1 time_fs 0.100000",
                        "P = 1.000000000000000 2.000000000000000",
                        "TD_OBSERVABLE_SAMPLE step 2 time_fs 0.200000",
                        "P = 1.100000000000000 2.100000000000000",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            instrumented.write_text(
                "\n".join(
                    [
                        "TD_OBSERVABLE_SAMPLE step 1 time_fs 0.100000",
                        "P = 1.000000000000100 2.000000000000000",
                        "BERRY_DIAGNOSTICS sample=1 direction=0",
                        "TD_OBSERVABLE_SAMPLE step 2 time_fs 0.200000",
                        "P = 1.100000000000000 2.100000000000000",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            base_current = root / "base.current"
            inst_current = root / "inst.current"
            base_current.write_text("2 1.0e-01 2.0e-01 3.0e-01\n3 4.0e-01 5.0e-01 6.0e-01\n", encoding="utf-8")
            inst_current.write_text("2 1.0e-01 2.0e-01 3.000000000001e-01\n3 4.0e-01 5.0e-01 6.0e-01\n", encoding="utf-8")
            (root / "run-identity.json").write_text(
                json.dumps(
                    {
                        "source_identity_sha256": "test",
                        "baseline_binary_sha256": "off",
                        "instrumented_binary_sha256": "on",
                        "baseline_ldd_normalized_sha256": "ldd-off",
                        "instrumented_ldd_normalized_sha256": "ldd-on",
                        "input_bundle_sha256": "inputs",
                    }
                ),
                encoding="utf-8",
            )
            command = run_tool(
                "compare_observables.py",
                str(baseline),
                str(instrumented),
                "--baseline-current",
                str(base_current),
                "--instrumented-current",
                str(inst_current),
                "--run-identity",
                str(root / "run-identity.json"),
                "--require-diagnostics",
            )
            self.assertEqual(command.returncode, 2, command.stdout + command.stderr)
            self.assertIn("strict_text=FAIL", command.stdout)
            self.assertIn("physical_numeric=PASS", command.stdout)
            self.assertIn("current_numeric=PASS", command.stdout)
            self.assertIn("result=UNDETERMINED", command.stdout)

            pair = root / "pair.json"
            repeat = root / "repeat.json"
            pair.write_text(
                '{"verdict": "PASS", "source_identity_sha256": "test", '
                '"off": {"binary_sha256": "off", "ldd_normalized_sha256": "ldd-off"}, '
                '"on": {"binary_sha256": "on", "ldd_normalized_sha256": "ldd-on"}}\n',
                encoding="utf-8",
            )
            repeat.write_text(
                '{"verdict": "PASS", "source_identity_sha256": "test", '
                '"baseline_binary_sha256": "off", "instrumented_binary_sha256": "on", '
                '"baseline_ldd_normalized_sha256": "ldd-off", '
                '"instrumented_ldd_normalized_sha256": "ldd-on", '
                '"input_bundle_sha256": "inputs", '
                '"baseline_vs_baseline": {"verdict": "PASS"}, '
                '"instrumented_vs_instrumented": {"verdict": "PASS"}}\n',
                encoding="utf-8",
            )
            pair_data = json.loads(pair.read_text(encoding="utf-8"))
            pair_data["receipt_sha256_placeholder"] = True
            pair.write_text(json.dumps(pair_data), encoding="utf-8")
            run_identity = root / "run-identity.json"
            run_identity.write_text(
                json.dumps(
                    {
                        "source_identity_sha256": "test",
                        "baseline_binary_sha256": "off",
                        "instrumented_binary_sha256": "on",
                        "baseline_ldd_normalized_sha256": "ldd-off",
                        "instrumented_ldd_normalized_sha256": "ldd-on",
                        "input_bundle_sha256": "inputs",
                    }
                ),
                encoding="utf-8",
            )
            command = run_tool(
                "compare_observables.py",
                str(baseline),
                str(instrumented),
                "--pair-manifest",
                str(pair),
                "--repeatability-receipt",
                str(repeat),
                "--run-identity",
                str(run_identity),
                "--require-diagnostics",
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("result=PASS", command.stdout)

            run_identity.write_text(
                json.dumps(
                    {
                        "source_identity_sha256": "test",
                        "baseline_binary_sha256": "off",
                        "instrumented_binary_sha256": "on",
                        "baseline_ldd_normalized_sha256": "wrong-ldd",
                        "instrumented_ldd_normalized_sha256": "ldd-on",
                        "input_bundle_sha256": "inputs",
                    }
                ),
                encoding="utf-8",
            )
            command = run_tool(
                "compare_observables.py",
                str(baseline),
                str(instrumented),
                "--pair-manifest",
                str(pair),
                "--repeatability-receipt",
                str(repeat),
                "--run-identity",
                str(run_identity),
                "--require-diagnostics",
            )
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("baseline-ldd-not-bound-to-run", command.stdout)

            empty_current = root / "empty.current"
            empty_current.write_text("2 0.1 0.2 0.3\n", encoding="utf-8")
            command = run_tool(
                "compare_observables.py",
                str(baseline),
                str(instrumented),
                "--baseline-current",
                str(empty_current),
                "--instrumented-current",
                str(empty_current),
                "--pair-manifest",
                str(pair),
                "--repeatability-receipt",
                str(repeat),
                "--run-identity",
                str(run_identity),
                "--require-diagnostics",
            )
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("current/sample mapping mismatch", command.stdout)

    def test_observable_gate_rejects_nonfinite_value(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            baseline = root / "baseline.log"
            instrumented = root / "instrumented.log"
            text = "TD_OBSERVABLE_SAMPLE step 1 time_fs 0.1\nP = 1.0 2.0\n"
            baseline.write_text(text, encoding="utf-8")
            instrumented.write_text(
                "TD_OBSERVABLE_SAMPLE step 1 time_fs 0.1\nP = nan 2.0\n"
                "BERRY_DIAGNOSTICS sample=1\n",
                encoding="utf-8",
            )
            command = run_tool("compare_observables.py", str(baseline), str(instrumented), "--require-diagnostics")
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("physical_numeric=FAIL", command.stdout)
            self.assertIn("result=FAIL", command.stdout)

    def test_prepare_input_checks_frozen_timestep(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "INPUT"
            output = root / "derived" / "INPUT"
            source.write_text(
                "td_dt 0.1\ntd_tend 68\nscf_thr 1.0e-8\nmd_nstep 10\nestep_per_md 20\nsuffix production\n",
                encoding="utf-8",
            )
            command = run_tool(
                "prepare_smoke_input.py",
                "--input",
                str(source),
                "--output",
                str(output),
                "--td-dt",
                "0.10000000",
                "--td-tend",
                "68",
                "--scf-thr",
                "1.5e-1",
                "--md-nstep",
                "1",
                "--estep-per-md",
                "4",
                "--suffix",
                "berry_diag_32x2",
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            derived = output.read_text(encoding="utf-8")
            self.assertIn("td_dt 0.1", derived)
            self.assertIn("td_tend 68", derived)
            self.assertIn("scf_thr 1.5e-1", derived)
            self.assertIn("md_nstep 1", derived)
            self.assertIn("estep_per_md 4", derived)
            self.assertIn("suffix berry_diag_32x2", derived)

            bad_output = root / "bad" / "INPUT"
            command = run_tool(
                "prepare_smoke_input.py",
                "--input",
                str(source),
                "--output",
                str(bad_output),
                "--td-dt",
                "0.05",
                "--td-tend",
                "68",
                "--scf-thr",
                "1.5e-1",
                "--md-nstep",
                "1",
                "--estep-per-md",
                "4",
                "--suffix",
                "berry_diag_32x2",
            )
            self.assertNotEqual(command.returncode, 0)
            self.assertIn("expected 0.05", command.stderr)

    def test_source_identity_and_build_pair_receipt(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            identity = root / "source-identity.json"
            command = run_tool("source_identity.py", "--root", str(SOURCE_ROOT), "--output", str(identity))
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            identity_data = json.loads(identity.read_text(encoding="utf-8"))
            inventory = {entry["path"] for entry in identity_data["changed_file_inventory"]}
            source_paths = {
                "source/source_io/module_unk/berryphase_lcao_determinant.cpp",
                "source/source_io/test/berry_lcao_determinant_test.cpp",
            }
            # A clean committed tree has no source patch to inventory. When a
            # source path is dirty, both members of this diagnostic patch must
            # remain visible in the identity manifest.
            if inventory & source_paths:
                self.assertTrue(source_paths.issubset(inventory))
            self.assertIn("tools/berry_phase_diagnostics/regression_tolerances.json", inventory)
            self.assertIn("tools/berry_phase_diagnostics/current_tot_contract.json", inventory)
            self.assertIn("tools/berry_phase_diagnostics/precision_gates.json", inventory)
            self.assertTrue(identity_data["tracked_patch_sha256"])
            self.assertTrue(identity_data["identity_sha256"])

            off_cache = root / "off.CMakeCache.txt"
            on_cache = root / "on.CMakeCache.txt"
            cache_common = "CMAKE_BUILD_TYPE:STRING=Release\nCMAKE_CXX_COMPILER:FILEPATH=/opt/c++\nENABLE_MPI:BOOL=ON\nENABLE_LCAO:BOOL=ON\nENABLE_LIBRI:BOOL=OFF\nENABLE_MLALGO:BOOL=OFF\n"
            off_cache.write_text(cache_common + "ENABLE_BERRY_DIAGNOSTICS:BOOL=OFF\n", encoding="utf-8")
            on_cache.write_text(cache_common + "ENABLE_BERRY_DIAGNOSTICS:BOOL=ON\n", encoding="utf-8")
            off_binary = root / "abacus-off"
            on_binary = root / "abacus-on"
            off_binary.write_bytes(b"off")
            on_binary.write_bytes(b"on")
            off_binary.chmod(0o755)
            on_binary.chmod(0o755)
            off_ldd = root / "off.ldd"
            on_ldd = root / "on.ldd"
            ldd = "linux-vdso.so.1 (0x0000000000000000)\nlibmpi.so => /opt/libmpi.so (0x00007f00)\n"
            off_ldd.write_text(ldd, encoding="utf-8")
            on_ldd.write_text(ldd.replace("0x00007f00", "0x00008f00"), encoding="utf-8")
            receipt = root / "build-pair.json"
            command = run_tool(
                "verify_build_pair.py",
                "--source-identity",
                str(identity),
                "--off-cache",
                str(off_cache),
                "--on-cache",
                str(on_cache),
                "--off-binary",
                str(off_binary),
                "--on-binary",
                str(on_binary),
                "--off-ldd",
                str(off_ldd),
                "--on-ldd",
                str(on_ldd),
                "--output",
                str(receipt),
            )
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            receipt_data = json.loads(receipt.read_text(encoding="utf-8"))
            self.assertEqual(receipt_data["verdict"], "PASS")
            self.assertTrue(receipt_data["off"]["ldd_normalized_sha256"])
            check_arguments = (
                "--check-receipt",
                str(receipt),
                "--source-identity",
                str(identity),
                "--off-binary",
                str(off_binary),
                "--on-binary",
                str(on_binary),
                "--off-ldd",
                str(off_ldd),
                "--on-ldd",
                str(on_ldd),
            )
            command = run_tool("verify_build_pair.py", *check_arguments)
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            off_binary.write_bytes(b"off-stale")
            command = run_tool("verify_build_pair.py", *check_arguments)
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("does not match receipt", command.stdout)
            off_binary.write_bytes(b"off")

            off_ldd.write_text(ldd.replace("/opt/libmpi.so", "/opt/libmpi-stale.so"), encoding="utf-8")
            command = run_tool("verify_build_pair.py", *check_arguments)
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("normalized ldd hash", command.stdout)
            off_ldd.write_text(ldd, encoding="utf-8")

            on_cache.write_text(cache_common + "ENABLE_BERRY_DIAGNOSTICS:BOOL=ON\nCMAKE_CXX_FLAGS:STRING=-O0\n", encoding="utf-8")
            command = run_tool(
                "verify_build_pair.py",
                "--source-identity",
                str(identity),
                "--off-cache",
                str(off_cache),
                "--on-cache",
                str(on_cache),
                "--off-binary",
                str(off_binary),
                "--on-binary",
                str(on_binary),
                "--off-ldd",
                str(off_ldd),
                "--on-ldd",
                str(on_ldd),
                "--output",
                str(root / "build-pair-fail.json"),
            )
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)

    def test_actual_path_reference_parser_has_six_cases(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            log = Path(temporary) / "berry-lu-probe.log"
            log.write_text(
                "\n".join(
                    [
                        "BERRY_LU_PROBE case=pivot_2x2 info=0 real=-5 imag=-5 finite=1 phase_defined=1",
                        "BERRY_LU_PROBE case=near_singular_2x2 info=0 real=0 imag=1e-12 finite=1 phase_defined=1",
                        "BERRY_LU_PROBE case=singular_2x2 info=2 real=0 imag=0 finite=1 phase_defined=0",
                        "BERRY_LU_PROBE case=overflow_2x2 info=0 real=inf imag=nan finite=0 phase_defined=0",
                        "BERRY_LU_PROBE case=underflow_2x2 info=0 real=0 imag=0 finite=1 phase_defined=0",
                        "BERRY_LU_PROBE case=nan_1x1 info=0 real=nan imag=nan finite=0 phase_defined=0",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            command = run_tool("reference_lu.py", "--actual-log", str(log))
            self.assertEqual(command.returncode, 0, command.stdout + command.stderr)
            self.assertIn("cases=6", command.stdout)

            wrong_phase = Path(temporary) / "wrong-phase.log"
            wrong_phase.write_text(
                log.read_text(encoding="utf-8").replace(
                    "case=near_singular_2x2 info=0 real=0 imag=1e-12",
                    "case=near_singular_2x2 info=0 real=0 imag=-1e-12",
                ),
                encoding="utf-8",
            )
            command = run_tool("reference_lu.py", "--actual-log", str(wrong_phase))
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("phase error", command.stdout)

            wrong_finite = Path(temporary) / "wrong-finite.log"
            wrong_finite.write_text(
                log.read_text(encoding="utf-8").replace(
                    "case=pivot_2x2 info=0 real=-5 imag=-5",
                    "case=pivot_2x2 info=0 real=nan imag=nan",
                ),
                encoding="utf-8",
            )
            command = run_tool("reference_lu.py", "--actual-log", str(wrong_finite))
            self.assertEqual(command.returncode, 1, command.stdout + command.stderr)
            self.assertIn("finite marker", command.stdout)


if __name__ == "__main__":
    unittest.main()
