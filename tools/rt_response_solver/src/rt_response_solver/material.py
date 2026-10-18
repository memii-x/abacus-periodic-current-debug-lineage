"""Material identity and geometry. The caller's cell is never standardized in place."""
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import numpy as np

BOHR_ANGSTROM = 0.529177210903


def digest(value):
    encoded = json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


@dataclass
class Material:
    lattice: np.ndarray
    positions: np.ndarray
    types: list
    labels: list
    source: dict

    def __post_init__(self):
        self.lattice = np.array(self.lattice, dtype=float, copy=True)
        self.positions = np.array(self.positions, dtype=float, copy=True)
        if self.lattice.shape != (3, 3) or self.positions.shape != (len(self.types), 3):
            raise ValueError('invalid lattice, fractional positions or atom types')
        if not len(self.types) or len(self.labels) != len(self.types):
            raise ValueError('material must contain labeled atoms')
        if not np.isfinite(self.lattice).all() or not np.isfinite(self.positions).all():
            raise ValueError('nonfinite geometry')
        if abs(np.linalg.det(self.lattice)) < 1e-10:
            raise ValueError('singular lattice')
        self.positions %= 1
        self.lattice.setflags(write=False)
        self.positions.setflags(write=False)

    @property
    def fingerprint(self):
        return digest({'lattice_A': self.lattice.tolist(), 'fractional_positions': self.positions.tolist(),
                       'physical_types': self.types, 'labels': self.labels, 'source': self.source})

    def cell(self):
        keys = {name: index + 1 for index, name in enumerate(dict.fromkeys(self.types))}
        return self.lattice, self.positions, [keys[name] for name in self.types]


def read_stru(path):
    path = Path(path).resolve()
    lines = [line.split('#', 1)[0].strip() for line in path.read_text(encoding='utf-8').splitlines()]
    lines = [line for line in lines if line]
    start = lines.index('LATTICE_CONSTANT')
    scale = float(lines[start + 1]) * BOHR_ANGSTROM
    start = lines.index('LATTICE_VECTORS')
    lattice = np.array([[float(x) for x in line.split()] for line in lines[start+1:start+4]]) * scale
    start = lines.index('ATOMIC_SPECIES') + 1
    species = []
    while start < len(lines) and len(lines[start].split()) >= 3:
        parts = lines[start].split()
        species.append((parts[0], parts[2]))
        start += 1
    if not species:
        raise ValueError('no ATOMIC_SPECIES')
    orbitals = {}
    if 'NUMERICAL_ORBITAL' in lines:
        start = lines.index('NUMERICAL_ORBITAL') + 1
        orbitals = {label: lines[start+i] for i, (label, _) in enumerate(species)}
    pseudo = dict(species)
    start = lines.index('ATOMIC_POSITIONS') + 1
    coordinate = lines[start]
    if coordinate not in ('Direct', 'Cartesian', 'Cartesian_angstrom', 'Cartesian_au'):
        raise ValueError('unsupported STRU coordinate convention: ' + coordinate)
    start += 1
    positions, labels, types, magnetism = [], [], [], []
    while start < len(lines):
        label = lines[start]
        if label not in pseudo:
            raise ValueError('unsupported trailing STRU section or unknown species: ' + label)
        moment = float(lines[start + 1])
        count = int(lines[start + 2])
        if moment != 0:
            raise ValueError('v0 geometry planner requires nonmagnetic material types')
        start += 3
        for atom in range(count):
            parts = lines[start + atom].split()
            if 'mag' in parts or 'angle1' in parts or 'angle2' in parts:
                raise ValueError('site magnetic overrides require a magnetic symmetry adapter')
            positions.append([float(v) for v in parts[:3]])
            labels.append(label + str(atom + 1))
            types.append(label + '|' + pseudo[label] + '|' + orbitals.get(label, ''))
            magnetism.append(moment)
        start += count
    positions = np.array(positions)
    if coordinate != 'Direct':
        unit = {'Cartesian': scale, 'Cartesian_angstrom': 1.0, 'Cartesian_au': BOHR_ANGSTROM}[coordinate]
        positions = positions * unit @ np.linalg.inv(lattice)
    return Material(lattice, positions, types, labels,
                    {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
                     'species_identity': 'STRU species/PP/orbital labels; execute must additionally hash actual files'})


def read_material(path):
    path = Path(path).resolve()
    if path.suffix.lower() != '.json':
        return read_stru(path)
    raw = json.loads(path.read_text(encoding='utf-8'))
    return Material(raw['lattice_A'], raw['fractional_positions'], raw['physical_types'], raw['labels'],
                    {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
