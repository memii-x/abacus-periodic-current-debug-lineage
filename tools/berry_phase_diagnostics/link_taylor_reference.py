#!/usr/bin/env python3
"""Independent analytic reference for the finite-dk AO-link Taylor expansion.

This is a small Gaussian two-centre fixture.  It does not read ABACUS output and
does not reproduce the production implementation.  Its purpose is to catch
sign, order, and origin-shift mistakes before adding second moments to the
production LCAO path.
"""

from __future__ import annotations

import argparse
import cmath
import json
import math
from dataclasses import dataclass
from typing import Optional
Vec = tuple[float, float, float]


def add(a: Vec, b: Vec) -> Vec:
    return tuple(x + y for x, y in zip(a, b))  # type: ignore[return-value]


def sub(a: Vec, b: Vec) -> Vec:
    return tuple(x - y for x, y in zip(a, b))  # type: ignore[return-value]


def scale(a: Vec, factor: float) -> Vec:
    return tuple(factor * x for x in a)  # type: ignore[return-value]


def dot(a: Vec, b: Vec) -> float:
    return sum(x * y for x, y in zip(a, b))


def norm2(a: Vec) -> float:
    return dot(a, a)


@dataclass(frozen=True)
class GaussianPair:
    alpha: float
    beta: float
    center_a: Vec
    center_b: Vec
    amplitude: float = 1.0

    @property
    def p(self) -> float:
        return self.alpha + self.beta

    @property
    def reduced_exponent(self) -> float:
        return self.alpha * self.beta / self.p

    @property
    def product_center(self) -> Vec:
        return scale(
            add(scale(self.center_a, self.alpha), scale(self.center_b, self.beta)),
            1.0 / self.p,
        )

    @property
    def overlap0(self) -> float:
        separation = sub(self.center_a, self.center_b)
        prefactor = self.amplitude * math.exp(-self.reduced_exponent * norm2(separation))
        return prefactor * (math.pi / self.p) ** 1.5

    def exact(self, q: Vec) -> complex:
        """Integral of phi_a(r) phi_b(r) exp(-i q.r)."""
        damping = math.exp(-norm2(q) / (4.0 * self.p))
        phase = cmath.exp(-1j * dot(q, self.product_center))
        return self.overlap0 * damping * phase

    def relative_exact(self, q: Vec) -> complex:
        """The same integral after factoring the row-centre phase."""
        relative_center = sub(self.product_center, self.center_a)
        damping = math.exp(-norm2(q) / (4.0 * self.p))
        phase = cmath.exp(-1j * dot(q, relative_center))
        return self.overlap0 * damping * phase

    def moments(self) -> tuple[Vec, tuple[float, float, float, float, float, float]]:
        center = self.product_center
        variance = 1.0 / (2.0 * self.p)
        xx = self.overlap0 * (center[0] * center[0] + variance)
        yy = self.overlap0 * (center[1] * center[1] + variance)
        zz = self.overlap0 * (center[2] * center[2] + variance)
        xy = self.overlap0 * center[0] * center[1]
        xz = self.overlap0 * center[0] * center[2]
        yz = self.overlap0 * center[1] * center[2]
        second = (xx, xy, xz, yy, yz, zz)
        first = scale(center, self.overlap0)
        return first, second

    def taylor(self, q: Vec, order: int) -> complex:
        first, second = self.moments()
        value = complex(self.overlap0, -dot(q, first))
        if order >= 2:
            xx, xy, xz, yy, yz, zz = second
            quadratic = (
                q[0] * q[0] * xx
                + 2.0 * q[0] * q[1] * xy
                + 2.0 * q[0] * q[2] * xz
                + q[1] * q[1] * yy
                + 2.0 * q[1] * q[2] * yz
                + q[2] * q[2] * zz
            )
            value -= 0.5 * quadratic
        return value

    def relative_moments(self) -> tuple[Vec, tuple[float, float, float, float, float, float]]:
        first, second = self.moments()
        center = self.center_a
        first_relative = sub(first, scale(center, self.overlap0))
        xx, xy, xz, yy, yz, zz = second
        second_relative = (
            xx - 2.0 * center[0] * first[0] + center[0] * center[0] * self.overlap0,
            xy - center[0] * first[1] - center[1] * first[0] + center[0] * center[1] * self.overlap0,
            xz - center[0] * first[2] - center[2] * first[0] + center[0] * center[2] * self.overlap0,
            yy - 2.0 * center[1] * first[1] + center[1] * center[1] * self.overlap0,
            yz - center[1] * first[2] - center[2] * first[1] + center[1] * center[2] * self.overlap0,
            zz - 2.0 * center[2] * first[2] + center[2] * center[2] * self.overlap0,
        )
        return first_relative, second_relative

    def relative_taylor(self, q: Vec, order: int) -> complex:
        first, second = self.relative_moments()
        value = complex(self.overlap0, -dot(q, first))
        if order >= 2:
            xx, xy, xz, yy, yz, zz = second
            quadratic = (
                q[0] * q[0] * xx
                + 2.0 * q[0] * q[1] * xy
                + 2.0 * q[0] * q[2] * xz
                + q[1] * q[1] * yy
                + 2.0 * q[1] * q[2] * yz
                + q[2] * q[2] * zz
            )
            value -= 0.5 * quadratic
        return value

    def shifted(self, shift: Vec) -> "GaussianPair":
        return GaussianPair(
            self.alpha,
            self.beta,
            add(self.center_a, shift),
            add(self.center_b, shift),
            self.amplitude,
        )


ComplexMatrix = tuple[tuple[complex, ...], ...]


def matrix_det_2x2(matrix: ComplexMatrix) -> complex:
    """Return the determinant of the two-by-two link fixture matrix."""
    if len(matrix) != 2 or any(len(row) != 2 for row in matrix):
        raise ValueError("the link fixture currently expects a two-by-two matrix")
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def matrix_norm_difference(left: ComplexMatrix, right: ComplexMatrix) -> float:
    """Return the Frobenius norm of a complex matrix difference."""
    return math.sqrt(
        sum(abs(value_left - value_right) ** 2 for row_left, row_right in zip(left, right) for value_left, value_right in zip(row_left, row_right))
    )


def phase_difference(left: complex, right: complex) -> float:
    """Return the wrapped phase difference in radians."""
    if abs(left) == 0.0 or abs(right) == 0.0:
        raise ValueError("phase comparison requires nonzero complex values")
    return abs(cmath.phase(left / right))


# This fixture deliberately has nonzero row endpoints and independent static
# entry phases.  The latter stand in for the lattice/Bloch factors that make a
# determinant-phase check less symmetric than a single real Gaussian pair.
_MATRIX_PAIRS = (
    (
        GaussianPair(0.7, 1.1, (0.15, -0.25, 0.05), (1.4, -0.6, 0.8), 1.0),
        GaussianPair(0.8, 1.2, (0.15, -0.25, 0.05), (-0.7, 0.9, 0.4), 0.35),
    ),
    (
        GaussianPair(0.9, 1.3, (1.05, 0.35, -0.15), (1.4, -0.6, 0.8), 0.55),
        GaussianPair(0.6, 1.0, (1.05, 0.35, -0.15), (-0.7, 0.9, 0.4), 1.1),
    ),
)
_MATRIX_ENDPOINTS = ((0.15, -0.25, 0.05), (1.05, 0.35, -0.15))
_MATRIX_ENTRY_PHASES = (
    (cmath.exp(1j * 0.37), cmath.exp(-1j * 1.12)),
    (cmath.exp(1j * 0.83), cmath.exp(-1j * 0.51)),
)


def exact_link_matrix(q: Vec) -> ComplexMatrix:
    """Build the exact complex two-centre link matrix."""
    return tuple(
        tuple(_MATRIX_ENTRY_PHASES[row][column] * pair.exact(q) for column, pair in enumerate(pairs))
        for row, pairs in enumerate(_MATRIX_PAIRS)
    )


def taylor_link_matrix(q: Vec, order: int) -> ComplexMatrix:
    """Build a first- or second-order relative-coordinate link matrix."""
    return tuple(
        tuple(
            _MATRIX_ENTRY_PHASES[row][column]
            * cmath.exp(-1j * dot(q, _MATRIX_ENDPOINTS[row]))
            * pair.relative_taylor(q, order)
            for column, pair in enumerate(pairs)
        )
        for row, pairs in enumerate(_MATRIX_PAIRS)
    )


def matrix_factorization_abs_error(q: Vec) -> float:
    """Check exact = endpoint phase times the relative exact integral."""
    return max(
        abs(
            pair.exact(q)
            - cmath.exp(-1j * dot(q, _MATRIX_ENDPOINTS[row])) * pair.relative_exact(q)
        )
        for row, pairs in enumerate(_MATRIX_PAIRS)
        for pair in pairs
    )


def matrix_records(q: Vec) -> dict[str, object]:
    """Return entry-norm and determinant-phase errors for one finite-dk link."""
    exact = exact_link_matrix(q)
    exact_det = matrix_det_2x2(exact)
    half_q = scale(q, 0.5)
    half_exact = exact_link_matrix(half_q)
    records: dict[str, object] = {"q": q, "factorization_abs_error": matrix_factorization_abs_error(q)}
    for order in (1, 2):
        approximation = taylor_link_matrix(q, order)
        half_approximation = taylor_link_matrix(half_q, order)
        entry_error = matrix_norm_difference(approximation, exact)
        half_entry_error = matrix_norm_difference(half_approximation, half_exact)
        determinant_phase_error = phase_difference(matrix_det_2x2(approximation), exact_det)
        half_determinant_phase_error = phase_difference(
            matrix_det_2x2(half_approximation), matrix_det_2x2(half_exact)
        )
        records[f"order{order}_matrix_abs_error"] = entry_error
        records[f"order{order}_matrix_halving_ratio"] = entry_error / half_entry_error
        records[f"order{order}_det_phase_error"] = determinant_phase_error
        records[f"order{order}_det_phase_halving_ratio"] = (
            determinant_phase_error / half_determinant_phase_error
        )
    return records


_CLOSED_CHAIN_QS = ((0.07, 0.0, 0.0), (0.0, 0.05, 0.0), (-0.07, -0.05, 0.0))


def chain_det_product(qs: tuple[Vec, ...], order: Optional[int]) -> complex:
    product = complex(1.0, 0.0)
    for q in qs:
        matrix = exact_link_matrix(q) if order is None else taylor_link_matrix(q, order)
        product *= matrix_det_2x2(matrix)
    return product


def closed_chain_records() -> dict[str, object]:
    """Compare a synthetic closed increment chain in determinant phase."""
    half_qs = tuple(scale(q, 0.5) for q in _CLOSED_CHAIN_QS)
    exact = chain_det_product(_CLOSED_CHAIN_QS, None)
    half_exact = chain_det_product(half_qs, None)
    records: dict[str, object] = {
        "q_sum": tuple(sum(q[index] for q in _CLOSED_CHAIN_QS) for index in range(3)),
        "exact_phase": cmath.phase(exact),
    }
    for order in (1, 2):
        error = phase_difference(chain_det_product(_CLOSED_CHAIN_QS, order), exact)
        half_error = phase_difference(chain_det_product(half_qs, order), half_exact)
        records[f"order{order}_phase_error"] = error
        records[f"order{order}_phase_halving_ratio"] = error / half_error
    return records


def parse_vec(text: str) -> Vec:
    values = tuple(float(value) for value in text.split(","))
    if len(values) != 3:
        raise argparse.ArgumentTypeError("vector must have three comma-separated values")
    return values  # type: ignore[return-value]


def records(pair: GaussianPair, q: Vec) -> dict[str, object]:
    exact = pair.exact(q)
    first = pair.taylor(q, 1)
    second = pair.taylor(q, 2)
    return {
        "q": q,
        "exact_real": exact.real,
        "exact_imag": exact.imag,
        "order1_abs_error": abs(first - exact),
        "order2_abs_error": abs(second - exact),
    }


def relative_records(pair: GaussianPair, q: Vec) -> dict[str, object]:
    exact = pair.relative_exact(q)
    first = pair.relative_taylor(q, 1)
    second = pair.relative_taylor(q, 2)
    return {
        "q": q,
        "exact_real": exact.real,
        "exact_imag": exact.imag,
        "order1_abs_error": abs(first - exact),
        "order2_abs_error": abs(second - exact),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=parse_vec, default=(0.1, 0.0, 0.0))
    parser.add_argument("--shift", type=parse_vec, default=(0.37, -0.21, 0.13))
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    pair = GaussianPair(0.7, 1.1, (0.0, 0.0, 0.0), (1.4, -0.6, 0.8))
    q = args.q
    q_half = scale(q, 0.5)
    row = records(pair, q)
    half = records(pair, q_half)
    relative_pair = pair.shifted(args.shift)
    relative_row = relative_records(relative_pair, q)
    relative_half = relative_records(relative_pair, q_half)
    relative_factorization_abs_error = abs(
        relative_pair.exact(q)
        - cmath.exp(-1j * dot(q, relative_pair.center_a)) * relative_pair.relative_exact(q)
    )
    shifted_exact = pair.shifted(args.shift).exact(q)
    expected_shifted = pair.exact(q) * cmath.exp(-1j * dot(q, args.shift))
    matrix_directions = {
        "x": matrix_records((0.08, 0.0, 0.0)),
        "y": matrix_records((0.0, 0.08, 0.0)),
        "z": matrix_records((0.0, 0.0, 0.08)),
        "xyz": matrix_records((0.07, -0.05, 0.03)),
    }
    matrix_reference = {
        "directions": matrix_directions,
        "endpoint_norms": [math.sqrt(norm2(endpoint)) for endpoint in _MATRIX_ENDPOINTS],
        "closed_chain": closed_chain_records(),
    }
    payload = {
        "model": "two-centre-isotropic-gaussian",
        "pair": {
            "alpha": pair.alpha,
            "beta": pair.beta,
            "center_a": pair.center_a,
            "center_b": pair.center_b,
        },
        "record": row,
        "halved_q": half,
        "order1_halving_ratio": row["order1_abs_error"] / half["order1_abs_error"],
        "order2_halving_ratio": row["order2_abs_error"] / half["order2_abs_error"],
        "relative_record": relative_row,
        "relative_order1_halving_ratio": relative_row["order1_abs_error"] / relative_half["order1_abs_error"],
        "relative_order2_halving_ratio": relative_row["order2_abs_error"] / relative_half["order2_abs_error"],
        "relative_factorization_abs_error": relative_factorization_abs_error,
        "origin_shift_abs_error": abs(shifted_exact - expected_shifted),
        "matrix_link_reference": matrix_reference,
    }

    if row["order1_abs_error"] <= 0.0 or row["order2_abs_error"] <= 0.0:
        raise AssertionError("the chosen q must expose both Taylor remainders")
    if not 3.0 < payload["order1_halving_ratio"] < 5.0:
        raise AssertionError(f"first-order remainder is not quadratic: {payload['order1_halving_ratio']}")
    if not 6.0 < payload["order2_halving_ratio"] < 10.0:
        raise AssertionError(f"second-order remainder is not cubic: {payload['order2_halving_ratio']}")
    if not 3.0 < payload["relative_order1_halving_ratio"] < 5.0:
        raise AssertionError(
            f"relative first-order remainder is not quadratic: {payload['relative_order1_halving_ratio']}"
        )
    if not 6.0 < payload["relative_order2_halving_ratio"] < 10.0:
        raise AssertionError(
            f"relative second-order remainder is not cubic: {payload['relative_order2_halving_ratio']}"
        )
    if payload["relative_factorization_abs_error"] > 1.0e-14:
        raise AssertionError(f"row-centre factorization failed: {payload['relative_factorization_abs_error']}")
    if payload["origin_shift_abs_error"] > 1.0e-14:
        raise AssertionError(f"origin shift is not a pure phase: {payload['origin_shift_abs_error']}")

    if max(record["factorization_abs_error"] for record in matrix_directions.values()) > 1.0e-14:
        raise AssertionError("matrix endpoint-phase factorization failed")
    for direction, record in matrix_directions.items():
        if record["order1_matrix_abs_error"] <= 0.0 or record["order2_matrix_abs_error"] <= 0.0:
            raise AssertionError(f"matrix Taylor remainder vanished for direction {direction}")
        if not 3.5 < record["order1_matrix_halving_ratio"] < 4.5:
            raise AssertionError(
                f"matrix first-order remainder is not quadratic for {direction}: "
                f"{record['order1_matrix_halving_ratio']}"
            )
        if not 7.5 < record["order2_matrix_halving_ratio"] < 8.5:
            raise AssertionError(
                f"matrix second-order remainder is not cubic for {direction}: "
                f"{record['order2_matrix_halving_ratio']}"
            )
    closed_chain = matrix_reference["closed_chain"]
    if any(abs(value) > 1.0e-14 for value in closed_chain["q_sum"]):
        raise AssertionError(f"closed chain does not close: {closed_chain['q_sum']}")
    if not 3.0 < closed_chain["order1_phase_halving_ratio"] < 6.0:
        raise AssertionError(
            f"closed-chain first-order phase is not quadratic: {closed_chain['order1_phase_halving_ratio']}"
        )
    if not 6.0 < closed_chain["order2_phase_halving_ratio"] < 10.0:
        raise AssertionError(
            f"closed-chain second-order phase is not cubic: {closed_chain['order2_phase_halving_ratio']}"
        )

    if args.json:
        print(json.dumps(payload, sort_keys=True))
    else:
        print("LINK_TAYLOR_REFERENCE model=two-centre-isotropic-gaussian")
        print(f"q={q} order1_abs_error={row['order1_abs_error']:.16e} order2_abs_error={row['order2_abs_error']:.16e}")
        print(
            f"halving_ratio order1={payload['order1_halving_ratio']:.8f} "
            f"order2={payload['order2_halving_ratio']:.8f}"
        )
        print(f"origin_shift_abs_error={payload['origin_shift_abs_error']:.3e}")
        print(
            "LINK_MATRIX_REFERENCE directions=x,y,z,xyz "
            f"closed_chain_order1_ratio={closed_chain['order1_phase_halving_ratio']:.8f} "
            f"order2_ratio={closed_chain['order2_phase_halving_ratio']:.8f}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
