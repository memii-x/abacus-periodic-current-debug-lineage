import numpy as np
import pytest

from rt_response_solver.material import Material


@pytest.fixture
def cubic():
    return Material(np.eye(3) * 4, [[0, 0, 0]], ['A'], ['A1'], {'fixture': 'simple cubic'})


@pytest.fixture
def triclinic():
    return Material([[3.1, 0, 0], [.6, 3.7, 0], [.4, .8, 4.4]],
                    [[.13, .27, .41], [.47, .08, .19]], ['A', 'B'], ['A1', 'B1'],
                    {'fixture': 'P1 without magnetic moments'})


@pytest.fixture
def axial():
    return Material([[3, 0, 0], [-1.5, 1.5 * 3**.5, 0], [0, 0, 5]],
                    [[0, 0, 0], [0, 0, .271]], ['A', 'B'], ['A1', 'B1'],
                    {'fixture': 'hexagonal polar axis'})


@pytest.fixture
def gamma_grid():
    return {'mesh': [4, 4, 4], 'offset': [0, 0, 0], 'type': 'Gamma'}
