#!/usr/bin/env python3
"""Small data-only tests for the shipped restart inspector. No job, BLAS or solver."""
import runpy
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


if __name__ == "__main__":
    unittest.main()
