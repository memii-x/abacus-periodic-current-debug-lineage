"""Nonmagnetic static response symmetries with explicit atom maps."""
from dataclasses import dataclass
import itertools
import numpy as np


@dataclass
class Operation:
    fractional: np.ndarray
    translation: np.ndarray
    cartesian: np.ndarray
    mapping: list


def atom_mapping(material, rotation, translation, tolerance):
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('symmetry tolerance must be positive and finite')
    transformed = material.positions @ rotation.T + translation
    mapping = []
    # Exact periodic closest-match search with a finite bound from sigma_min.
    # A match inside tolerance implies |fractional displacement| <= tol/sigma_min.
    radius = tolerance / np.linalg.svd(material.lattice, compute_uv=False)[-1]
    extent = int(np.ceil(radius)) + 1
    images = np.array(list(itertools.product(range(-extent, extent + 1), repeat=3)))
    for atom, point in enumerate(transformed):
        candidates = [i for i, kind in enumerate(material.types) if kind == material.types[atom]]
        delta = point - material.positions[candidates]
        delta -= np.rint(delta)
        distances = np.linalg.norm((delta[:, None, :] + images) @ material.lattice, axis=2).min(axis=1)
        matches = np.flatnonzero(distances < tolerance)
        if len(matches) != 1:
            raise ValueError('ambiguous or missing symmetry atom map')
        mapping.append(candidates[int(matches[0])])
    if len(set(mapping)) != len(material.types):
        raise ValueError('symmetry atom mapping is not bijective')
    return mapping


def inspect(material, tolerance=1e-6):
    import spglib
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('symmetry tolerance must be positive and finite')
    dataset = spglib.get_symmetry_dataset(material.cell(), symprec=tolerance)
    if dataset is None:
        raise ValueError('spglib could not identify symmetry')
    operations = []
    max_orthogonalization = 0.0
    for fractional, translation in zip(dataset.rotations, dataset.translations):
        cartesian = material.lattice.T @ fractional @ np.linalg.inv(material.lattice.T)
        u, _, vt = np.linalg.svd(cartesian)
        orthogonal = u @ vt
        max_orthogonalization = max(max_orthogonalization, float(np.max(abs(orthogonal - cartesian))))
        mapping = atom_mapping(material, fractional, translation, tolerance)
        operations.append(Operation(fractional, translation, orthogonal, mapping))
    primitive = np.asarray(dataset.primitive_lattice)
    multiplicity = int(round(abs(np.linalg.det(material.lattice) / np.linalg.det(primitive))))
    if multiplicity < 1 or len(material.types) % multiplicity:
        raise ValueError('inconsistent primitive-cell multiplicity')
    report = {'scope': 'nonmagnetic geometry; not electronic-state symmetry acceptance',
              'tolerance_A': tolerance, 'space_group': dataset.international,
              'space_group_number': int(dataset.number), 'operation_count': len(operations),
              'primitive_atom_count': len(material.types) // multiplicity,
              'is_primitive': multiplicity == 1, 'translation_multiplicity': multiplicity,
              'mapping_to_primitive': np.asarray(dataset.mapping_to_primitive).tolist(),
              'primitive_lattice_A': primitive.tolist(), 'input_cell_modified': False,
              'max_cartesian_orthogonalization': max_orthogonalization,
              'backend_support': 'geometry_only_not_confirmed',
              'spglib_version': spglib.__version__}
    # These probes diagnose sensitivity only; the nominal cell and operation
    # set above are retained even if another tolerance changes the space group.
    probes = []
    for factor in (0.1, 1.0, 10.0):
        probe_tolerance = tolerance * factor
        if not np.isfinite(probe_tolerance) or probe_tolerance <= 0:
            continue
        probe = dataset if factor == 1.0 else spglib.get_symmetry_dataset(material.cell(), symprec=probe_tolerance)
        probes.append({'tolerance_A': probe_tolerance,
                       'space_group_number': int(probe.number) if probe is not None else None,
                       'operation_count': len(probe.rotations) if probe is not None else None})
    stable = len(probes) == 3 and all(
        probe['space_group_number'] == int(dataset.number) and probe['operation_count'] == len(operations)
        for probe in probes)
    report['tolerance_stability'] = {'stable': stable, 'probes': probes,
                                     'policy': 'diagnose_only_no_automatic_cell_or_group_replacement'}
    return operations, report


def invariant_basis(rotations, symmetric=False):
    if not len(rotations):
        raise ValueError('tensor symmetry requires a nonempty group including identity')
    projector = np.mean([np.kron(r, r) for r in rotations], axis=0)
    if symmetric:
        swap = np.column_stack([e.reshape(3, 3).T.ravel() for e in np.eye(9)])
        projector = projector @ ((np.eye(9) + swap) / 2)
    if max(np.max(abs(projector - projector.T)), np.max(abs(projector @ projector - projector))) > 1e-6:
        raise ValueError('inconsistent tensor symmetry projector')
    values, vectors = np.linalg.eigh((projector + projector.T) / 2)
    return vectors[:, values > 0.5].reshape(3, 3, -1)


def tensor_orbits(material, operations):
    """Block representation avoids allocating a dense (9N)^2 global projector."""
    unseen = set(range(len(material.types)))
    orbits = []
    while unseen:
        representative = min(unseen)
        routes = {}
        for operation in operations:
            routes.setdefault(operation.mapping[representative], operation.cartesian)
        indices = sorted(routes)
        stabilizer = [op.cartesian for op in operations if op.mapping[representative] == representative]
        basis = invariant_basis(stabilizer)
        # Normalize in the global all-atom Frobenius metric.
        basis = basis / np.sqrt(len(indices))
        atom_bases = np.array([np.einsum('ik,klp,jl->ijp', routes[a], basis, routes[a]) for a in indices])
        orbits.append({'representative': representative, 'indices': indices, 'basis': atom_bases})
        unseen.difference_update(indices)
    return orbits
