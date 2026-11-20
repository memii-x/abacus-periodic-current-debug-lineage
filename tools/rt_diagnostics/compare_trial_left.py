"""Check that two native full-k RT runs used identical first-iteration left inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import struct

import numpy as np


def read_left(path):
    contents = path.read_bytes()
    if contents[:8] != b'RTLEFT01':
        raise ValueError(f'{path}: unexpected left-state format')
    marker = 0x0102030405060708
    endian = next((e for e in '<>' if contents[8:16] == struct.pack(e+'Q', marker)), None)
    if endian is None:
        raise ValueError(f'{path}: invalid endian marker')
    offset = 16

    def take(length):
        nonlocal offset
        if offset + length > len(contents):
            raise ValueError(f'{path}: truncated block')
        block = memoryview(contents)[offset:offset+length]
        offset += length
        return block

    def size():
        return struct.unpack(endian+'Q', take(8))[0]

    blocks = {}
    while True:
        length = size()
        if length == 0:
            break
        if length > 100:
            raise ValueError(f'{path}: invalid field name')
        name = bytes(take(length)).decode('ascii')
        if name in blocks:
            raise ValueError(f'{path}: duplicate {name}')
        blocks[name] = take(size())
    if offset != len(contents):
        raise ValueError(f'{path}: trailing data')
    layout = np.frombuffer(blocks['layout'], dtype=endian+'i8').tolist()
    (step, nk, nktot, nao, nband, nr, nc, nb, bs, nprow, npcol, prow, pcol, nx, ny, nz,
     z0, nplane, nrxx, field_step) = layout
    if (min(step, nk, nktot, nao, nband, bs, nprow, npcol, nx, ny, nz) < 1
            or min(nr, nc, nb, z0, nplane) < 0 or z0 + nplane > nz
            or not 0 <= prow < nprow or not 0 <= pcol < npcol or nrxx != nx*ny*nplane):
        raise ValueError(f'{path}: inconsistent layout')
    sizes = dict(layout=20*8, ao_rows=nr*8, ao_cols=nc*8, global_k=nk*8,
                 k_weight=nk*8, k_direct=nk*3*8, dt_Ha=8, psi_last=nk*nb*nr*16,
                 folded_H=nk*nr*nc*16, folded_S=nk*nr*nc*16,
                 occupations=nk*nband*8, rho_in=nrxx*8, V_in=nrxx*8)
    sizes.update({key: 24 for key in ('A_left_Ha','A_right_Ha','A_prop_Ha','A_state_Ha','E_Ha')})
    if {k: len(v) for k, v in blocks.items()} != sizes:
        raise ValueError(f'{path}: inconsistent or missing field')
    if nk != nktot or sorted(np.frombuffer(blocks['global_k'], dtype=endian+'i8')) != list(range(nktot)):
        raise ValueError(f'{path}: expected the complete mesh with a single k pool')
    for name, values in blocks.items():
        if name not in ('layout', 'ao_rows', 'ao_cols', 'global_k'):
            if not np.isfinite(np.frombuffer(values, dtype=endian+'f8')).all():
                raise ValueError(f'{path}: nonfinite {name}')
    return dict(layout=layout, sha256=hashlib.sha256(contents).hexdigest(),
                block_sha256={k: hashlib.sha256(v).hexdigest() for k, v in blocks.items()})


def compare(left, right):
    def ranks(root):
        result = {}
        dims = None
        for path in root.glob('td_trial_left_r*_c*.bin'):
            record = read_left(path)
            layout = record['layout']
            shape = (layout[9], layout[10])
            coord = (layout[11], layout[12])
            if dims is None:
                dims = shape
            if (coord in result or shape != dims or
                    path.name != f'td_trial_left_r{coord[0]}_c{coord[1]}.bin'):
                raise ValueError(f'{path}: inconsistent BLACS shard')
            result[coord] = record
        if not result or len(result) != dims[0]*dims[1]:
            raise ValueError(f'{root}: missing left-state rank')
        return result

    a, b = ranks(left), ranks(right)
    if a.keys() != b.keys():
        raise ValueError('Different BLACS process grids')
    report = []
    for coord in sorted(a):
        x, y = a[coord], b[coord]
        changed = [k for k in x['block_sha256'] if x['block_sha256'][k] != y['block_sha256'][k]]
        report.append(dict(blacs_coord=coord, left_sha256=x['sha256'], right_sha256=y['sha256'],
                           different_blocks=changed))
    return dict(format='RTLEFT01', identical=all(r['left_sha256'] == r['right_sha256'] for r in report),
                step=a[min(a)]['layout'][0], nk=a[min(a)]['layout'][1], ranks=report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('left', type=Path)
    parser.add_argument('right', type=Path)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    report = compare(args.left, args.right)
    text = json.dumps(report, indent=2)
    if args.report:
        args.report.write_text(text+'\n', encoding='utf-8')
    print(text)
    return 0 if report['identical'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
