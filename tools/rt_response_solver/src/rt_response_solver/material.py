"""Material identity and geometry. The caller's cell is never standardized in place."""
from dataclasses import dataclass
import copy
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
        self.types = list(self.types)
        self.labels = list(self.labels)
        self.source = copy.deepcopy(self.source)
        if self.lattice.shape != (3, 3) or self.positions.shape != (len(self.types), 3):
            raise ValueError('invalid lattice, fractional positions or atom types')
        if not len(self.types) or len(self.labels) != len(self.types):
            raise ValueError('material must contain labeled atoms')
        if any(not isinstance(value, str) or not value.strip() for value in self.types + self.labels):
            raise ValueError('physical types and atom labels must be nonempty strings')
        if len(set(self.labels)) != len(self.labels):
            raise ValueError('atom labels must be unique')
        if not isinstance(self.source, dict):
            raise ValueError('material source must be a provenance object')
        if not np.isfinite(self.lattice).all() or not np.isfinite(self.positions).all():
            raise ValueError('nonfinite geometry')
        if abs(np.linalg.det(self.lattice)) < 1e-10:
            raise ValueError('singular lattice')
        self.positions %= 1
        self.lattice.setflags(write=False)
        self.positions.setflags(write=False)

    @property
    def fingerprint(self):
        # Staging the same source bytes at another path must not change the
        # material identity. Keep locations and descriptive provenance in
        # source, while binding file-backed identities to their actual bytes.
        # Programmatic/synthetic geometry may omit a source byte hash.
        return digest({'lattice_A': self.lattice.tolist(), 'fractional_positions': self.positions.tolist(),
                       'physical_types': self.types, 'labels': self.labels,
                       'source_sha256': self.source.get('sha256')})

    def cell(self):
        keys = {name: index + 1 for index, name in enumerate(dict.fromkeys(self.types))}
        return self.lattice, self.positions, [keys[name] for name in self.types]


def read_stru(path):
    path = Path(path).resolve()
    lines = [line.split('#', 1)[0].strip() for line in path.read_text(encoding='utf-8-sig').splitlines()]
    lines = [line for line in lines if line]

    def section(name, following):
        if lines.count(name) != 1:
            raise ValueError('STRU requires exactly one ' + name + ' section')
        index = lines.index(name)
        if index + following >= len(lines):
            raise ValueError('incomplete STRU section: ' + name)
        return index

    start = section('LATTICE_CONSTANT', 1)
    scale = float(lines[start + 1]) * BOHR_ANGSTROM
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('LATTICE_CONSTANT must be positive and finite')
    start = section('LATTICE_VECTORS', 3)
    lattice = np.array([[float(x) for x in line.split()] for line in lines[start+1:start+4]]) * scale
    start = section('ATOMIC_SPECIES', 1) + 1
    species = []
    while start < len(lines) and len(lines[start].split()) >= 3:
        parts = lines[start].split()
        species.append((parts[0], parts[2]))
        start += 1
    if not species:
        raise ValueError('no ATOMIC_SPECIES')
    if len({label for label, _ in species}) != len(species):
        raise ValueError('duplicate ATOMIC_SPECIES label')
    orbitals = {}
    if 'NUMERICAL_ORBITAL' in lines:
        start = section('NUMERICAL_ORBITAL', len(species)) + 1
        orbitals = {label: lines[start+i] for i, (label, _) in enumerate(species)}
    pseudo = dict(species)
    start = section('ATOMIC_POSITIONS', 1) + 1
    coordinate = lines[start]
    if coordinate not in ('Direct', 'Cartesian', 'Cartesian_angstrom', 'Cartesian_au'):
        raise ValueError('unsupported STRU coordinate convention: ' + coordinate)
    start += 1
    positions, labels, types = [], [], []
    seen = set()
    while start < len(lines):
        label = lines[start]
        if label not in pseudo:
            raise ValueError('unsupported trailing STRU section or unknown species: ' + label)
        if label in seen:
            raise ValueError('duplicate atomic position species block: ' + label)
        seen.add(label)
        if start + 2 >= len(lines):
            raise ValueError('incomplete atomic position species block: ' + label)
        moment = float(lines[start + 1])
        count = int(lines[start + 2])
        if not np.isfinite(moment) or moment != 0:
            raise ValueError('v0 geometry planner requires nonmagnetic material types')
        if count <= 0:
            raise ValueError('atom count must be a positive integer')
        start += 3
        if start + count > len(lines):
            raise ValueError('atomic position block is shorter than its atom count')
        for atom in range(count):
            parts = lines[start + atom].split()
            if len(parts) < 3:
                raise ValueError('atomic position needs three coordinates')
            if 'mag' in parts or 'angle1' in parts or 'angle2' in parts:
                raise ValueError('site magnetic overrides require a magnetic symmetry adapter')
            positions.append([float(v) for v in parts[:3]])
            labels.append(label + str(atom + 1))
            types.append(label + '|' + pseudo[label] + '|' + orbitals.get(label, ''))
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
    raw = json.loads(path.read_text(encoding='utf-8-sig'))
    if not isinstance(raw, dict):
        raise ValueError('material JSON must be an object')
    moments = np.asarray(raw.get('magnetic_moments', 0), dtype=float)
    if not np.isfinite(moments).all() or np.any(moments != 0):
        raise ValueError('magnetic material requires a magnetic symmetry adapter')
    return Material(raw['lattice_A'], raw['fractional_positions'], raw['physical_types'], raw['labels'],
                    {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
