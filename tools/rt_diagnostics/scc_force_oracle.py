"""Independent FFT/Simpson SCC replay from opt-in source-bound snapshots.

This verifies a force consumer, not convergence of the physical force. Inputs
are an OUT directory with td_scc_vnew_*.bin and td_raw_force_*.tsv. No ABACUS
calculation is launched and no raw output is modified.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import struct

import numpy as np


class Reader:
    def __init__(self, path):
        self.data = path.read_bytes()
        self.offset = 0
        self.endian = '<'

    def take(self, count):
        if count < 0 or self.offset + count > len(self.data):
            raise ValueError('Truncated SCC snapshot')
        result = self.data[self.offset:self.offset + count]
        self.offset += count
        return result

    def integer(self):
        return struct.unpack(self.endian + 'q', self.take(8))[0]

    def doubles(self, count):
        result = np.frombuffer(self.take(8 * count), dtype=self.endian + 'f8').copy()
        if not np.isfinite(result).all():
            raise ValueError('Nonfinite snapshot payload')
        return result


def read_snapshot(path):
    r = Reader(path)
    if r.take(8) != b'RTSCC001':
        raise ValueError('Unknown SCC snapshot format')
    marker = r.take(8)
    if marker == struct.pack('<Q', 0x0102030405060708):
        r.endian = '<'
    elif marker == struct.pack('>Q', 0x0102030405060708):
        r.endian = '>'
    else:
        raise ValueError('Invalid endian marker')
    keys = ('nx', 'ny', 'nz', 'startz', 'nplane', 'rank', 'size', 'nspin', 'total_g', 'ig0')
    grid = {k: r.integer() for k in keys}
    grid['tpiba'] = r.doubles(1)[0]
    ng = r.integer()
    g = r.doubles(7 * ng).reshape(ng, 7)
    grid.update(gdirect=g[:, :3], gcar=g[:, 3:6], g2=g[:, 6])
    nat = r.integer()
    atoms = [(r.integer(), r.doubles(3)) for _ in range(nat)]
    grid['types'] = np.array([a[0] for a in atoms], dtype=int)
    grid['tau'] = np.array([a[1] for a in atoms])
    grid['species'] = []
    for _ in range(r.integer()):
        mesh = r.integer()
        if mesh < 3 or mesh % 2 != 1:
            raise ValueError('Invalid radial mesh')
        grid['species'].append(r.doubles(3 * mesh).reshape(3, mesh))
    if any(grid[k] <= 0 for k in ('nx', 'ny', 'nz', 'size')):
        raise ValueError('Invalid grid dimensions')
    if not (0 <= grid['rank'] < grid['size'] and 0 <= grid['startz'] <= grid['nz']
            and 0 <= grid['nplane'] <= grid['nz'] - grid['startz']
            and grid['nspin'] in (1, 2, 4) and -1 <= grid['ig0'] < ng):
        raise ValueError('Invalid grid layout')
    if not np.allclose(g[:, :3], np.rint(g[:, :3]), rtol=0, atol=1e-8):
        raise ValueError('Noninteger reciprocal indices')
    if not (grid['tpiba'] > 0 and np.all(grid['g2'] >= 0)):
        raise ValueError('Invalid reciprocal metric')
    zero_indices = np.flatnonzero(np.all(g[:, :3] == 0, axis=1))
    expected_zero = [] if grid['ig0'] == -1 else [grid['ig0']]
    if zero_indices.tolist() != expected_zero:
        raise ValueError('G=0 index does not match reciprocal members')
    if not np.array_equal(grid['g2'] < 1e-8, np.all(g[:, :3] == 0, axis=1)):
        raise ValueError('Near-zero nonzero G shell is outside this SCC oracle contract')
    if np.any(grid['types'] < 0) or np.any(grid['types'] >= len(grid['species'])):
        raise ValueError('Invalid atom type')
    frames = {}
    while r.offset < len(r.data):
        tag = r.take(8)
        native = tag in (b'SCCNATF1', b'SCCUSEF1')
        if not native and tag not in (b'SCCNAT01', b'SCCUSE01'):
            raise ValueError('Unknown record type')
        ident = tuple(r.integer() for _ in range(4)) + tuple(r.doubles(4))
        if ident[0] < int(native) or min(ident[1:3]) <= 0 or (ident[3] != 0 if native else ident[3] <= 0):
            raise ValueError('Invalid accepted identity')
        shape = (r.integer(), r.integer())
        if shape != (grid['nspin'], grid['nx'] * grid['ny'] * grid['nplane']):
            raise ValueError('Potential/force grid mismatch')
        names = ('before', 'after', 'vnew', 'rho_before', 'rho_after') if tag in (b'SCCNAT01', b'SCCNATF1') else ('consumer',)
        frame = frames.setdefault(ident, {})
        for name in names:
            if name in frame:
                raise ValueError('Duplicate accepted record')
            frame[name] = r.doubles(shape[0] * shape[1]).reshape(shape)
    if not frames:
        raise ValueError('No accepted SCC records')
    return grid, frames


def radial_transform(q, radial):
    """Independent vectorized Simpson quadrature, no extra r^2 or 4pi/Omega."""
    r, rab, rho = radial
    if len(r) < 3 or len(r) % 2 != 1:
        raise ValueError('Simpson requires odd mesh')
    weights = np.full(len(r), 2.0)
    weights[1:-1:2] = 4.0
    weights[[0, -1]] = 1.0
    weighted = weights * rab * rho / 3.0
    result = np.empty(len(q))
    for start in range(0, len(q), 128):
        qr = q[start:start+128, None] * r
        j0 = np.sinc(qr / np.pi)
        j0[:, r < 1e-8] = 1.0
        result[start:start+128] = np.sum(j0 * weighted, axis=1)
    return result


def replay_force(vnew, grid, gdirect, gcar, g2, radial_g):
    """vnew is full-grid spin,x,y,z. Returns force in native Ry/bohr."""
    scalar_v = (vnew[0] + vnew[1]) * 0.5 if grid['nspin'] == 2 else vnew[0]
    vg = np.fft.fftn(scalar_v, norm='forward')
    indices = np.rint(gdirect).astype(int) % np.array(scalar_v.shape)
    retained = vg[tuple(indices.T)]
    forces = []
    for atom_type, tau in zip(grid['types'], grid['tau']):
        theta = 2 * np.pi * (gcar @ tau)
        real_product = np.sin(theta) * retained.real + np.cos(theta) * retained.imag
        weights = 2 * grid['tpiba'] * radial_g[atom_type] * real_product
        # The physical G=0 contribution is zero; actual retained membership is
        # supplied by the snapshot, not reconstructed using a cutoff inequality.
        weights[g2 == 0] = 0
        forces.append(np.sum(weights[:, None] * gcar, axis=0))
    return np.array(forces)


def validate_layout(shards):
    first = shards[0][0]
    shared = ('nx', 'ny', 'nz', 'size', 'nspin', 'total_g', 'tpiba')
    if sorted(g['rank'] for g, _ in shards) != list(range(first['size'])):
        raise ValueError('Missing/duplicate pool rank')
    coverage = np.zeros(first['nz'], dtype=int)
    frame_keys = set(shards[0][1])
    for grid, frames in shards:
        if any(grid[k] != first[k] for k in shared) or frames.keys() != frame_keys:
            raise ValueError('Inconsistent rank metadata/accepted identities')
        if not (np.array_equal(grid['types'], first['types']) and np.array_equal(grid['tau'], first['tau'])
                and len(grid['species']) == len(first['species'])
                and all(np.array_equal(a, b) for a, b in zip(grid['species'], first['species']))):
            raise ValueError('Rank atom/radial metadata differs')
        coverage[grid['startz']:grid['startz'] + grid['nplane']] += 1
    if not np.all(coverage == 1):
        raise ValueError('Incomplete/overlapping real-space slabs')
    gd = np.concatenate([g['gdirect'] for g, _ in shards])
    gc = np.concatenate([g['gcar'] for g, _ in shards])
    g2 = np.concatenate([g['g2'] for g, _ in shards])
    dims = np.array([first[k] for k in ('nx', 'ny', 'nz')])
    gindices = np.rint(gd).astype(int) % dims
    if len(gd) != first['total_g'] or len(np.unique(gindices, axis=0)) != len(gd):
        raise ValueError('Missing/duplicate/aliased retained G points')
    return first, gd, gc, g2


def audit(outdir, *, native_trial=False):
    file_glob = 'td_trial_scc_r*_c*.bin' if native_trial else 'td_scc_vnew_r*_c*.bin'
    raw_glob = 'td_trial_force_r*_c*.tsv' if native_trial else 'td_raw_force_r*_c*.tsv'
    files = sorted(outdir.glob(file_glob))
    if not files:
        raise ValueError('No SCC snapshot files')
    shards = [read_snapshot(p) for p in files]
    grid, gd, gc, g2 = validate_layout(shards)
    q, inverse = np.unique(grid['tpiba'] * np.sqrt(g2), return_inverse=True)
    radial_g = [radial_transform(q, s)[inverse] for s in grid['species']]
    raw = None
    raw_files = sorted(outdir.glob(raw_glob))
    if len(raw_files) != grid['size']:
        raise ValueError('Missing raw force ranks')
    for file in raw_files:
        with file.open() as stream:
            rows = csv.DictReader((x for x in stream if not x.startswith('#')), delimiter='\t')
            selected = {}
            for row in rows:
                if row['term'] != 'scc':
                    continue
                key = tuple(int(row[k]) for k in ('step', 'iter', 'source_version', 'sewing_generation'))
                key += tuple(float(row[k]) for k in ('time_fs', 'Ax', 'Ay', 'Az'))
                entry = (key, int(row['atom']))
                if entry in selected:
                    raise ValueError('Duplicate raw SCC atom')
                selected[entry] = tuple(float(row[k]) for k in ('Fx', 'Fy', 'Fz'))
        if raw is not None and selected != raw:
            raise ValueError('Rank raw SCC differs')
        raw = selected
    steps = []
    for identity in sorted(shards[0][1]):
        if (identity[3] == 0) != native_trial:
            raise ValueError('Unexpected native or sewing SCC identity')
        # A consumer record need not exist at electronic substeps without force.
        consumed = ['consumer' in frames[identity] for _, frames in shards]
        if any(consumed) != all(consumed):
            raise ValueError('Rank consumption differs')
        arrays = np.empty((grid['nspin'], grid['nx'], grid['ny'], grid['nz']))
        rho_diff = 0.0
        for layout, frames in shards:
            frame = frames[identity]
            if not {'before', 'after', 'vnew', 'rho_before', 'rho_after'} <= frame.keys():
                raise ValueError('Missing natural source')
            if not np.array_equal(frame['after'] - frame['before'], frame['vnew']):
                raise ValueError('Natural potential increment fails exact closure')
            if all(consumed) and not np.array_equal(frame['consumer'], frame['vnew']):
                raise ValueError('Consumer potential differs from natural accepted source')
            begin = layout['startz']
            size = layout['nplane']
            arrays[..., begin:begin+size] = frame['vnew'].reshape(grid['nspin'], grid['nx'], grid['ny'], size)
            rho_diff = max(rho_diff, float(np.max(np.abs(frame['rho_after']-frame['rho_before']), initial=0)))
        result = dict(identity=identity, consumed=all(consumed), charge_update_max_abs=rho_diff,
                      vnew_max_abs_Ry=float(np.max(np.abs(arrays))))
        if all(consumed):
            expected = replay_force(arrays, grid, gd, gc, g2, radial_g)
            actual = np.array([raw[(identity, atom)] for atom in range(len(grid['types']))])
            if not np.isfinite(actual).all():
                raise ValueError('Nonfinite raw force')
            result.update(oracle_force_Ry_bohr=expected.tolist(), native_force_Ry_bohr=actual.tolist(),
                          residual_Ry_bohr=(expected-actual).tolist(),
                          max_abs_residual_Ry_bohr=float(np.max(np.abs(expected-actual))))
        steps.append(result)
    if not any(s['consumed'] for s in steps):
        raise ValueError('No consumed SCC endpoint; force closure is incomplete')
    expected_keys = {(tuple(s['identity']), a) for s in steps if s['consumed'] for a in range(len(grid['types']))}
    if expected_keys != raw.keys():
        raise ValueError('Raw force identity/coverage differs from snapshots')
    return dict(format='RTSCC001', grid=[grid[k] for k in ('nx', 'ny', 'nz')], ranks=grid['size'],
                retained_G=len(gd), steps=steps,
                evidence_sha256={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files + raw_files},
                scope='Independent natural-potential/consumer/FFT/Simpson SCC closure; no physical convergence claim')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('outdir', type=Path)
    parser.add_argument('report', type=Path)
    parser.add_argument('--native-trial', action='store_true',
                        help='Audit an ordinary full-k native trial acceptance')
    args = parser.parse_args()
    result = audit(args.outdir, native_trial=args.native_trial)
    args.report.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    print(json.dumps({'report': str(args.report), 'steps': result['steps']}, allow_nan=False))


if __name__ == '__main__':
    main()
