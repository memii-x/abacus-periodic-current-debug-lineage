"""Analytic test observations only; no SCF or RT propagation is executed."""
import numpy as np

from rt_response_solver.estimator import EPSILON_0_F_M
from rt_response_solver.observations import ObservationBundle, SCHEMA, field_profile_values


ZSTAR = np.array([[[2.1, 0.3, -0.7], [-0.4, 1.8, 0.2], [0.5, -0.6, 3.1]],
                  [[-1.2, 0.1, 0.4], [0.7, -2.2, 0.3], [-0.8, 0.9, -2.4]]])
CHI = np.array([[2.4, 0.2, -0.1], [0.2, 3.2, 0.4], [-0.1, 0.4, 4.0]])


def make_bundle(h, direction=(0, 1, 0), zstar=ZSTAR, chi=CHI,
                family='y', force_time=None, polarization_time=None, error=True,
                zero=False, common_bias=0.0):
    direction = np.array(direction, dtype=float)
    direction /= np.linalg.norm(direction)
    profile = {'id': 'zero' if zero else family, 'kind': 'normalized_shifted_erf',
               'rate_fs_inv': 1.2, 't0_fs': 1.8,
               'amplitude_V_A': (direction * (0 if zero else 1e-5)).tolist()}
    metadata = {
        'schema': SCHEMA, 'timestep_fs': h,
        'identity': {
            'source': {'commit': 'synthetic-source'},
            'backend': {'name': 'analytic_fixture', 'api_version': '1'},
            'binary': {'sha256': 'synthetic-no-binary'},
            'material': {'fingerprint': 'synthetic-cell', 'atom_labels': [f'X{i}' for i in range(len(zstar))]},
            'snapshot': {'id': 'synthetic-mother'},
            'branch': {'id': f'{family}-{h}-' + ('zero' if zero else 'field'),
                       'family_id': family + ('-zero' if zero else ''),
                       'parent_snapshot_id': 'synthetic-mother'},
            'field_profile': profile,
            'layout': {'id': 'synthetic-full-bz'},
            'physics': {'id': 'synthetic-fixed-ion', 'scf_thr': 1e-10},
        },
        'acceptance': {'evidence_kind': 'synthetic', 'scientific_acceptance': 'unassessed'},
        'conventions': {'fixed_ions': True, 'force': 'total_including_ionic_field',
                        'polarization': 'cartesian_continuous_C_m2'},
    }
    field_time = np.arange(161) * 0.025
    if force_time is None:
        force_time = np.arange(1 + round(4 / (2 * h))) * (2 * h)
    if polarization_time is None:
        polarization_time = np.arange(round(3.8 / (2 * h))) * (2 * h) + 0.05
    force_time = np.array(force_time)
    polarization_time = np.array(polarization_time)
    force_field = field_profile_values(profile, force_time)
    polar_field = field_profile_values(profile, polarization_time)
    force_baseline = np.ones((len(zstar), 3)) * (0.16 + h)
    polar_baseline = np.array([0.1 + h, 0.3 + h, -0.2 - h])
    force = force_baseline + np.einsum('aij,tj->tai', zstar, force_field)
    polarization = polar_baseline + EPSILON_0_F_M * 1e10 * polar_field @ chi.T
    # This common bias is deliberately timestep-independent: h² cannot cure it.
    force += common_bias * force_field[:, None, :]
    polarization += common_bias * EPSILON_0_F_M * 1e10 * polar_field
    if error:
        force_error = np.arange(1, len(zstar) * 3 + 1).reshape(len(zstar), 3) * 1e-4
        force += h**2 * np.sin(force_time[:, None, None] * 0.8) * force_error
        polar_error = np.array([0.0007, -0.0012, 0.0009])
        polarization += h**2 * np.sin(polarization_time[:, None] * 0.8) * polar_error
    arrays = {'field_time_fs': field_time, 'field_V_A': field_profile_values(profile, field_time),
              'force_time_fs': force_time, 'force_eV_A': force,
              'polarization_time_fs': polarization_time, 'polarization_C_m2': polarization,
              'initial_force_eV_A': force_baseline,
              'initial_polarization_C_m2': polar_baseline}
    return ObservationBundle(metadata, arrays)
