import io
from pathlib import Path
import struct
import tempfile
import unittest

import numpy as np
from scc_force_oracle import audit, radial_transform, read_snapshot, replay_force, validate_layout


def fixture(path, rank, endian='<', wrong_consumer=False, native=False):
    # Two ranks deliberately own reverse-ordered z slabs. G ownership is also
    # independent of the slab, and must be reconstructed from recorded values.
    startz = 2 if rank == 0 else 0
    values = np.broadcast_to(np.sin(2*np.pi*np.arange(4)/4), (1,2,2,4)).copy()
    slab = values[..., startz:startz+2].reshape(1,8)
    gd = np.array([[0,0,1], [0,0,-1]])[rank:rank+1]
    stream = io.BytesIO()
    def integer(v):
        stream.write(struct.pack(endian+'q', v))
    def doubles(v):
        stream.write(np.asarray(v, dtype=endian+'f8').tobytes())
    stream.write(b'RTSCC001')
    stream.write(struct.pack(endian+'Q', 0x0102030405060708))
    for v in (2,2,4,startz,2,rank,2,1,2,-1):
        integer(v)
    doubles([1.0])
    integer(1)
    doubles(np.column_stack([gd,gd,np.ones(1)]))
    integer(1)
    integer(0)
    doubles([0,0,0])
    integer(1)
    integer(3)
    doubles([[0,0.5,1], [0.5,0.5,0.5], [0,1,0]])
    tags = (b'SCCNATF1', b'SCCUSEF1') if native else (b'SCCNAT01', b'SCCUSE01')
    for tag in tags:
        stream.write(tag)
        for v in (int(native), 7, 1, int(not native)):
            integer(v)
        doubles([0,0,0,0])
        integer(1)
        integer(8)
        if tag == tags[0]:
            for v in (np.zeros_like(slab),slab,slab,np.ones_like(slab),np.ones_like(slab)):
                doubles(v)
        else:
            doubles(slab + int(wrong_consumer)*1e-6)
    path.write_bytes(stream.getvalue())


class SccOracleTests(unittest.TestCase):
    def test_native_accepted_full_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            force = -4/3*np.sin(0.5)/0.5
            raw = 'step\titer\tsource_version\tsewing_generation\ttime_fs\tAx\tAy\tAz\tterm\tatom\tFx\tFy\tFz\n'
            raw += f'1\t7\t1\t0\t0\t0\t0\t0\tscc\t0\t0\t0\t{force:.17e}\n'
            for rank in (0,1):
                fixture(root/f'td_trial_scc_r0_c{rank}.bin', rank, native=True)
                (root/f'td_trial_force_r0_c{rank}.tsv').write_text(raw)
            result = audit(root, native_trial=True)
            self.assertLess(result['steps'][0]['max_abs_residual_Ry_bohr'], 1e-15)

    def test_analytic_sine_force_and_spin_average(self):
        radial = np.array([[0,0.5,1], [0.5,0.5,0.5], [0,1,0]])
        transform = radial_transform(np.array([1.0]),radial)[0]
        self.assertAlmostEqual(transform, (2/3)*np.sin(0.5)/0.5, places=15)
        v = np.broadcast_to(np.sin(2*np.pi*np.arange(8)/8), (1,2,3,8)).copy()
        grid = dict(nspin=1,tpiba=1.0,types=[0],tau=[[0,0,0]])
        gd = np.array([[0,0,1], [0,0,-1]])
        f = replay_force(v,grid,gd,gd,np.ones(2),[np.full(2,transform)])
        np.testing.assert_allclose(f,[[0,0,-2*transform]],rtol=0,atol=1e-15)
        grid['nspin']=2
        fspin = replay_force(np.concatenate([v,3*v]),grid,gd,gd,np.ones(2),[np.full(2,transform)])
        np.testing.assert_allclose(fspin,2*f,rtol=0,atol=2e-15)

    def test_full_audit_reversed_slabs_endian_and_consumer(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for rank in (0,1):
                fixture(root/f'td_scc_vnew_r0_c{rank}.bin',rank,('<' if rank==0 else '>'))
                force = -4/3*np.sin(0.5)/0.5
                text = 'step\titer\tsource_version\tsewing_generation\ttime_fs\tAx\tAy\tAz\tterm\tatom\tFx\tFy\tFz\n'
                text += f'0\t7\t1\t1\t0\t0\t0\t0\tscc\t0\t0\t0\t{force:.17e}\n'
                (root/f'td_raw_force_r0_c{rank}.tsv').write_text(text)
            result = audit(root)
            self.assertLess(result['steps'][0]['max_abs_residual_Ry_bohr'],1e-15)
            fixture(root/'td_scc_vnew_r0_c1.bin',1,wrong_consumer=True)
            with self.assertRaisesRegex(ValueError,'Consumer potential differs'):
                audit(root)
            for rank in (0,1):
                path = root/f'td_scc_vnew_r0_c{rank}.bin'
                fixture(path,rank)
                payload = path.read_bytes()
                path.write_bytes(payload[:payload.index(b'SCCUSE01')])
                raw = root/f'td_raw_force_r0_c{rank}.tsv'
                raw.write_text(raw.read_text().splitlines()[0]+'\n')
            with self.assertRaisesRegex(ValueError,'No consumed SCC endpoint'):
                audit(root)

    def test_missing_or_duplicate_rank_and_truncation(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'s.bin'
            fixture(p,0)
            shard=read_snapshot(p)
            with self.assertRaisesRegex(ValueError,'pool rank'):
                validate_layout([shard])
            with self.assertRaisesRegex(ValueError,'pool rank'):
                validate_layout([shard,shard])
            p.write_bytes(p.read_bytes()[:-7])
            with self.assertRaisesRegex(ValueError,'Truncated'):
                read_snapshot(p)


if __name__=='__main__':
    unittest.main()
