#!/usr/bin/env python3
"""Exact reduced-pair finite-step 2x2 periodic references (NumPy/SciPy).

Run remotely: python3 testsuite/Z2_NH/pair_reference.py
No Monte Carlo sampling or production ALF routines are used. Each directed
matrix entry has two independent gauge spins. Their symmetric basis is
|++>, (|+->+|-+>)/sqrt(2), |-->. The antisymmetric state has no trial overlap
and is invariant under both the kinetic and transverse factors.

Largest live tensors contain 3**12 * 4 * 4 doubles (about 65 MiB each).
The implementation keeps only a few such tensors live; expected peak memory
is below 0.6 GiB, excluding the Python/BLAS runtime. Runtime is unmeasured.
"""

import argparse
import json
import math

import numpy as np
from scipy.linalg import expm


def directed_pairs(lattice):
    """Count signs entering each entry independently from modular coordinates."""
    directions = [(1, 0), (0, 1)]
    if lattice == "Triangular":
        directions.append((-1, 1))
    counts = {}
    for y in range(2):
        for x in range(2):
            i = x+2*y
            for dx, dy in directions:
                j = (x+dx) % 2 + 2*((y+dy) % 2)
                for entry in [(i, j), (j, i)]:
                    counts[entry] = counts.get(entry, 0)+1
    assert set(counts.values()) == {2}
    pairs = sorted(counts)
    assert len(pairs) == (8 if lattice == "Square" else 12)
    return pairs


def configurations(start, stop, pair_count):
    """C-order base-three digits, matching reshape's gauge-axis ordering."""
    indices = np.arange(start, stop, dtype=np.int64)
    powers = 3**np.arange(pair_count-1, -1, -1, dtype=np.int64)
    return (indices[:, None] // powers[None, :]) % 3


def matrices_from_digits(digits, pairs, g):
    matrices = np.zeros((len(digits), 4, 4))
    for axis, (i, j) in enumerate(pairs):
        matrices[:, i, j] = g*(2-2*digits[:, axis])
    return matrices


def exponential_columns(matrices, dt, transpose=False, tolerance=2e-16):
    """Converged Taylor action on e0, with an explicit tail bound check."""
    generator = -dt*(matrices.transpose(0, 2, 1) if transpose else matrices)
    term = np.zeros((len(matrices), 4))
    term[:, 0] = 1.
    result = term.copy()
    norm_bound = np.max(np.sum(np.abs(generator), axis=2))
    for order in range(1, 81):
        term = np.einsum('bij,bj->bi', generator, term, optimize=True)/order
        result += term
        ratio = norm_bound/(order+1)
        if ratio < 1:
            tail_bound = np.max(np.abs(term))*ratio/(1-ratio)
            if tail_bound < tolerance*max(1., np.max(np.abs(result))):
                assert np.all(np.isfinite(result))
                return result
    raise ArithmeticError("Taylor exponential action did not converge")


def apply_axis(tensor, matrix, axis):
    # tensordot creates one output tensor; moveaxis returns a view.
    return np.moveaxis(np.tensordot(matrix, tensor, axes=(1, axis)), 0, axis)


def pair_benchmark(lattice, g=.8, h=.55, dt=.25, batch_size=4096):
    pairs = directed_pairs(lattice)
    axes = len(pairs)
    count = 3**axes
    pair_x = np.array([[0., math.sqrt(2.), 0.],
                       [math.sqrt(2.), 0., math.sqrt(2.)],
                       [0., math.sqrt(2.), 0.]])
    half_step = expm(.5*dt*h*pair_x)
    trial_pair = np.array([.5, 1/math.sqrt(2.), .5])
    np.testing.assert_allclose(half_step @ trial_pair,
                               np.exp(dt*h)*trial_pair, atol=2e-15, rtol=2e-15)
    right = np.empty((count, 4, 4))
    left = np.empty_like(right)
    sanity_indices = {0, count//7, count//2, count-1}
    for start in range(0, count, batch_size):
        stop = min(start+batch_size, count)
        digits = configurations(start, stop, axes)
        matrices = matrices_from_digits(digits, pairs, g)
        r = exponential_columns(matrices, dt)
        l = exponential_columns(matrices, dt, transpose=True)
        amplitude = np.prod(trial_pair[digits], axis=1)
        right[start:stop] = np.einsum('bi,bj,b->bij', r, r, amplitude)
        left[start:stop] = np.einsum('bi,bj,b->bij', l, l, amplitude)
        for index in sanity_indices:
            if start <= index < stop:
                local = index-start
                expected = expm(-dt*matrices[local])
                np.testing.assert_allclose(r[local], expected[:, 0], atol=2e-14, rtol=2e-14)
                np.testing.assert_allclose(l[local], expected[0, :], atol=2e-14, rtol=2e-14)
    # At the center of the symmetric step both stored columns contain T_half.
    shape = (3,)*axes+(4, 4)
    right = right.reshape(shape)
    left = left.reshape(shape)
    for axis in range(axes):
        right = apply_axis(right, half_step, axis)
        left = apply_axis(left, half_step, axis)
    overlap = np.sum(left*right)
    assert overlap > 0 and np.isfinite(overlap)
    transverse_numerator = 0.
    for axis in range(axes):
        transformed = apply_axis(right, pair_x, axis)
        transverse_numerator -= h*np.sum(left*transformed)
        del transformed
    # Flatten gauge indices for batched kinetic insertion. Each spin is acted
    # on separately, using K_ij c_i^dagger c_j without transposing the ket.
    right = right.reshape(count, 4, 4)
    left = left.reshape(count, 4, 4)
    kinetic_numerator = 0.
    for start in range(0, count, batch_size):
        stop = min(start+batch_size, count)
        digits = configurations(start, stop, axes)
        matrices = matrices_from_digits(digits, pairs, g)
        r, l = right[start:stop], left[start:stop]
        kinetic_numerator += np.einsum('bij,bik,bkj->', l, matrices, r, optimize=True)
        kinetic_numerator += np.einsum('bij,bjk,bik->', l, matrices, r, optimize=True)
    kinetic = kinetic_numerator/overlap
    transverse = transverse_numerator/overlap
    # The two outer T_half operators act on |+x> with scalar exp(x F/2).
    # Their product restores exp(x F), F=2*axes. Trial amplitudes are normalized.
    denominator = overlap*np.exp(dt*h*2*axes)
    assert np.all(np.isfinite([denominator, kinetic, transverse]))
    if g == 0:
        np.testing.assert_allclose(denominator, np.exp(2*dt*h*2*axes), rtol=3e-13)
        np.testing.assert_allclose([kinetic, transverse], [0., -h*2*axes], atol=3e-12)
    result = {"lattice": lattice, "N": 4, "p": 1, "g": g, "h": h,
              "dt": dt, "theta": dt, "M": 2, "pair_configurations": count,
              "denominator": float(denominator), "total": float(kinetic+transverse),
              "kinetic": float(kinetic), "transverse": float(transverse), "density": .5}
    print(json.dumps(result), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lattice", choices=["Square", "Triangular", "both"], default="both")
    parser.add_argument("--free-check", action="store_true", help="repeat both lattices at g=0")
    parser.add_argument("--batch-size", type=int, default=4096)
    args = parser.parse_args()
    if args.batch_size <= 0:
        parser.error("--batch-size must be positive")
    lattices = ["Square", "Triangular"] if args.lattice == "both" else [args.lattice]
    for lattice in lattices:
        pair_benchmark(lattice, batch_size=args.batch_size)
        if args.free_check:
            pair_benchmark(lattice, g=0., batch_size=args.batch_size)


if __name__ == "__main__":
    main()
