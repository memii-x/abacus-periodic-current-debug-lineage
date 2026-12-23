#!/usr/bin/env python3
"""Small data-only tests for the shipped restart inspector. No job, BLAS or solver."""
import runpy
import subprocess
import sys
import struct
import tarfile
import tempfile
import unittest
from pathlib import Path


tool = Path(__file__).resolve().parents[1] / "bin" / "td10-restart"
restart = runpy.run_path(str(tool))


class RestartInspector(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)
        self.tar = self.path / "wfg6_nao.tar"
        self.coords = [(0.2, 0.0, 0.0), (0.0, 0.3, 0.1)]

    def check(self, spin):
        return restart["wave_files"](self.path, 5, 2, spin, 1, self.coords)

    def test_generation_ignores_later_intermediate_outputs(self):
        marker = "1 0.002 RT_PBE_1 5 5 1 1 1 4\n5 4 2 0.2 0\n0 0 0\n1 2 3\n"
        (self.path/"Restart_td.txt").write_text("6 5 2 0.2 0\n")
        (self.path/"ABACUS-CHARGE-DENSITY.restart").write_bytes(b"later")
        (self.path/"Restart_density_5.bin").write_bytes(b"history")
        committed = self.path/"Restart_g5-CHARGE-DENSITY.restart"
        committed.write_bytes(b"left")
        read = restart["read_generation"]
        field, charge, scale, mode = read(self.path, marker, 5, 1)
        self.assertEqual((charge, scale, mode), (committed, 1, 1))
        self.assertTrue(field.startswith("5 4 2 "))
        committed.write_bytes(b"bad")
        with self.assertRaisesRegex(SystemExit, "charge backup"):
            read(self.path, marker, 5, 1)
        with self.assertRaisesRegex(SystemExit, "field clock"):
            read(self.path, marker.replace("5 4 2", "6 5 2"), 5, 1)

    def test_generation_requires_history_even_without_charge(self):
        read = restart["read_generation"]
        self.assertIsNone(read(self.path, "1\n0.002\n", 5, 2))
        marker = "1 0.002 RT_PBE_1 5 5 2 1 0 0\n5 4 2 0.2 0\n0 0 0\n1 2 3\n"
        with self.assertRaisesRegex(SystemExit, "Restart_density"):
            read(self.path, marker, 5, 2)
        (self.path/"Restart_density_5.bin").write_bytes(b"history")
        self.assertIsNone(read(self.path, marker, 5, 2)[1])
        for bad in ("1", "1 0.002", marker.replace("PBE_1", "PBE_9"), marker.replace("5 5 2", "6 5 2")):
            with self.assertRaises(SystemExit):
                read(self.path, bad, 5, 2)

    def test_stage_committed_parent_after_later_electronic_dump(self):
        parent = self.path/"parent"
        child = self.path/"next"
        out = parent/"OUT.ABACUS"
        (out/"WFC").mkdir(parents=True)
        (out/"STRU").mkdir()
        inp = ("suffix ABACUS\nesolver_type tddft\nmd_type nve\ntd_stype 2\n"
               "out_wfc_lcao 2\nnspin 1\nnbands 1\nestep_per_md 5\nsmearing_method fixed\n")
        (parent/"INPUT").write_text(inp)
        (out/"INPUT.info").write_text(inp)
        (parent/"KPT").write_text("K_POINTS\n0\nGamma\n2 1 1 0 0 0\n")
        (out/"KPT.info").write_text("nkstot now = 2\n")
        (out/"STRU"/"STRU_MD_1").write_text("structure")
        (out/"Restart_td.txt").write_text("6 5 2 0.2 0\n")
        (out/"Restart_md.txt").write_text("1 0.002 RT_PBE_1 5 5 1 1 1 4\n5 4 2 0.2 0\n0 0 0\n1 2 3\n")
        (out/"Restart_g5-CHARGE-DENSITY.restart").write_bytes(b"left")
        (out/"ABACUS-CHARGE-DENSITY.restart").write_bytes(b"later")
        header = struct.pack("<11i", 0x52544432, 5, 2, 3, 4, 1, 1, 0, 5, 5, 2)
        (out/"Restart_density_5.bin").write_bytes(header + bytes(8*(14+10+24)))
        self.write(1, True)
        self.tar.rename(out/"WFC"/self.tar.name)
        command = [sys.executable, "-B", str(tool), str(child), "4"]
        subprocess.run(command+["--check"], cwd=parent, check=True)
        self.assertFalse(child.exists())
        subprocess.run(command, cwd=parent, check=True)
        self.assertEqual((child/"TD10_FORCE_MODE").read_text().strip(), "1")
        self.assertTrue((child/"seed"/"Restart_td.txt").read_text().startswith("5 4 2 "))
        self.assertEqual((child/"seed"/"Restart_g5-CHARGE-DENSITY.restart").read_bytes(), b"left")
        self.assertFalse((child/"seed"/"ABACUS-CHARGE-DENSITY.restart").exists())

        pbesol_inp = inp + "dft_functional PBEsol\n"
        (parent/"INPUT").write_text(pbesol_inp)
        (out/"INPUT.info").write_text(pbesol_inp)
        bad = subprocess.run(command+["--check"], cwd=parent,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn("RT_PBE_1", bad.stderr)

    def write(self, spin, packed, renumber=False, swap=False):
        tags = {1: [""], 2: ["s1", "s2"], 4: ["s4"]}[spin]
        parts = []
        names = []
        for channel, tag in enumerate(tags):
            for k, xyz in enumerate(self.coords, 1):
                index = k if renumber else k + 2*channel
                name = "wfk%d%sg6_nao.dat" % (k, tag)
                entry = struct.pack("<i3diii4d", index, *xyz, 1, 1, 1, 0.0, 0.5, 0.0, 1.0)
                names.append(self.path/name)
                if not packed:
                    names[-1].write_bytes(entry)
                else:
                    head = tarfile.TarInfo(name)
                    head.size = len(entry)
                    parts.append(head.tobuf(format=tarfile.USTAR_FORMAT) + entry + bytes((-len(entry))%512))
        if not packed:
            return names
        if swap:
            parts[-1], parts[0] = parts[0], parts[-1]
        self.tar.write_bytes(b"".join(parts) + bytes(1024))
        return [self.tar]

    def test_all_spin_layouts(self):
        for spin in (1, 2, 4):
            for packed in (False, True):
                names = self.write(spin, packed)
                self.assertEqual(self.check(spin), names)
                for name in names:
                    name.unlink()

    def test_collinear_index_uses_both_channels(self):
        for packed in (False, True):
            names = self.write(2, packed, renumber=True)
            with self.assertRaisesRegex(SystemExit, "Unexpected wavefunction"):
                self.check(2)
            for name in names:
                name.unlink()

    def test_collinear_density_includes_both_histories(self):
        density = self.path / "Restart_density_5.bin"
        header = struct.pack("<11i", 0x52544434, 5, 2, 3, 4, 2, 3, 2, 5, 5, 2)
        identity = bytes(8*(14 + 5*2 + 9*2))
        channel = bytes(8*2*3*4)
        fixed = {"smearing_method": "fixed"}
        check = restart["check_density"]
        density.write_bytes(header + identity + channel*6)
        self.assertIsNone(check(density, 5, 5, 2, 3, 1, fixed, fixed))
        with self.assertRaisesRegex(SystemExit, "two-channel companion"):
            check(density, 5, 5, 2, 3, 1, {"smearing_method": "gaussian"}, fixed)
        with self.assertRaisesRegex(SystemExit, "Inconsistent"):
            check(density, 5, 5, 1, 3, 1, fixed, fixed)
        density.write_bytes(header + identity + channel*5)
        with self.assertRaisesRegex(SystemExit, "two-channel density"):
            check(density, 5, 5, 2, 3, 1, fixed, fixed)

    def test_wrong_channel_and_partial(self):
        self.write(2, True, swap=True)
        with self.assertRaisesRegex(SystemExit, "Unexpected archive"):
            self.check(2)
        self.write(4, True)
        with self.assertRaisesRegex(SystemExit, "Unexpected archive"):
            self.check(1)
        self.tar.write_bytes(self.tar.read_bytes()[:-1])
        with self.assertRaisesRegex(SystemExit, "archive trailer"):
            self.check(4)
        self.write(4, True)
        (self.path/"wfk2s4g6_nao.dat").touch()
        with self.assertRaisesRegex(SystemExit, "Mixed archive"):
            self.check(4)

    def shard(self, z, start=None, q=5):
        start = z if start is None else start
        envelope = struct.pack("<8sii", b"RTHSEND4", q, 16)
        mats = struct.pack("<QQ", 0, 0)
        grid = struct.pack("<9i", 1, 4, 4, 1, 1, 1, 2, start, 1) + bytes(64)
        history = struct.pack("<6i", 4, 1, 3, 1, 1, 5) + bytes(8*(12+9+12))
        tail = struct.pack("<QdQddd", 1, 1., 1, .1, .2, .3)
        f = self.path/("RT_HS_ENDPOINT_5_0_%d.bin" % z)
        f.write_bytes(envelope + mats*2 + grid + history + mats + tail)
        return f

    def test_native_hs_envelope(self):
        (self.path/"running_md.log").write_text(" DSIZE = 2\n")
        files = restart["native_files"]
        a = self.shard(0)
        with self.assertRaisesRegex(SystemExit, "MPI size"):
            files(self.path, 5)
        b = self.shard(1)
        self.assertEqual(set(files(self.path, 5)), {a, b})
        b.write_bytes(b.read_bytes()[:-1])
        with self.assertRaisesRegex(SystemExit, "Hubbard endpoint"):
            files(self.path, 5)
        self.shard(1, start=0)
        with self.assertRaisesRegex(SystemExit, "FFT slabs"):
            files(self.path, 5)
        self.shard(1, q=4)
        with self.assertRaisesRegex(SystemExit, "Hubbard endpoint"):
            files(self.path, 5)

    def test_fixed_frame_accepts_pbesol_and_rejects_mismatch_or_tau(self):
        parent = self.path / "parent_ff"
        child = self.path / "next_ff"
        out = parent / "OUT.ABACUS"
        (out / "WFC").mkdir(parents=True)
        (out / "STRU").mkdir()
        inp = (
            "suffix ABACUS\nesolver_type tddft\nmd_type nve\ntd_stype 2\n"
            "out_wfc_lcao 2\nnspin 1\nnbands 1\nestep_per_md 5\n"
            "smearing_method fixed\ntd_fixed_sewing_frame 1\nfixed_atoms 1\n"
            "symmetry 1\ndft_functional PBEsol\n"
        )
        (parent / "INPUT").write_text(inp)
        (out / "INPUT.info").write_text(inp)
        (parent / "KPT").write_text("K_POINTS\n0\nGamma\n2 1 1 0 0 0\n")
        (out / "KPT.info").write_text("nkstot now = 2\n")
        (out / "STRU" / "STRU_MD_1").write_text("structure")
        (out / "Restart_md.txt").write_text("1\n0.002\n")
        (out / "Restart_td.txt").write_text("5 4 2 0.2 0\n0 0 0\n1 2 3\n")
        (out / "ABACUS-CHARGE-DENSITY.restart").write_bytes(b"charge")
        self.write(1, True)
        self.tar.rename(out / "WFC" / self.tar.name)
        command = [sys.executable, "-B", str(tool), "--fixed-frame", str(child), "4"]
        subprocess.run(command + ["--check"], cwd=parent, check=True)

        (parent / "INPUT").write_text(inp.replace("dft_functional PBEsol", "dft_functional pbe"))
        bad_mismatch = subprocess.run(command + ["--check"], cwd=parent,
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertNotEqual(bad_mismatch.returncode, 0)
        self.assertIn("dft_functional", bad_mismatch.stderr)

        for invalid in ("dft_functional scan\n", "dft_functional PBEsol\nmixing_tau 1\n"):
            text_bad = inp.replace("dft_functional PBEsol\n", invalid)
            (parent / "INPUT").write_text(text_bad)
            (out / "INPUT.info").write_text(text_bad)
            bad = subprocess.run(command + ["--check"], cwd=parent,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
            self.assertNotEqual(bad.returncode, 0)


if __name__ == "__main__":
    unittest.main()
