#!/usr/bin/env python3
"""Independent Z2_NH references (requires NumPy and SciPy).

Run on the validation host: python reference.py [--driver /path/to/cli].
Use --static for the 65,536-history periodic square sum; --all includes it.
All energies are totals. The trial occupies sites 0..p-1 for each spin.
The optional CLI protocol is documented in check_driver below.
No ALF code or model-generated matrix is used by this reference.
"""

import argparse
import itertools
import json
import math
import subprocess

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import expm_multiply


def periodic_edges(l1, l2, lattice):
    """Independent coordinates: x runs fastest; retain parallel bonds."""
    directions = [(1, 0), (0, 1)]
    if lattice == "Triangular":
        directions.append((-1, 1))
    return [(x + l1*y, (x+dx) % l1 + l1*((y+dy) % l2))
            for y in range(l2) for x in range(l1) for dx, dy in directions]


def kinetic(n, edges, signs, g):
    k = np.zeros((n, n))
    for b, (i, j) in enumerate(edges):
        k[i, j] += g*signs[2*b]
        k[j, i] += g*signs[2*b+1]
    return k


def fixed_history(n, edges, z, p, g, h, dt):
    """Direct unscaled products, independent of production stabilization.

    h is one transverse field or the pair (h>, h<)."""
    h = np.resize(h, 2*len(edges)).astype(float)
    z = np.asarray(z)
    m, fields = z.shape
    assert m % 2 == 0 and fields == 2*len(edges)
    assert np.all(np.abs(z) == 1)
    trial = np.eye(n)[:, :p]
    b = [linalg.expm(-dt*kinetic(n, edges, row, g)) for row in z]
    right, left = trial.copy(), trial.copy()
    for bt in b[:m//2]:
        right = bt @ right
    for bt in reversed(b[m//2:]):
        left = bt.T @ left
    overlap = left.T @ right
    sign, logdet = np.linalg.slogdet(overlap)
    unlike = np.count_nonzero(z[1:] != z[:-1], axis=0)
    if sign == 0 or np.any(unlike[h == 0]):
        return -np.inf, np.full(4, np.nan), np.full((n, n), np.nan)
    x = dt*h
    logcosh = np.logaddexp(x, -x)-np.log(2.)
    gauge = np.sum(x-np.log(2.)+(m-1)*logcosh)
    kinked = unlike > 0
    gauge += unlike[kinked] @ np.log(np.tanh(x[kinked]))
    d = right @ np.linalg.solve(overlap, left.T)
    s, t = z[m//2-1:m//2+1]
    zbar = (s+t)*np.exp(-x)/(1+np.exp(-2*x))
    trans = -np.sum(h[s == t]*np.tanh(x[s == t]))-np.sum(h[s != t]/np.tanh(x[s != t]))
    kin = sum(2*g*(zbar[2*b]*d[j, i]+zbar[2*b+1]*d[i, j])
              for b, (i, j) in enumerate(edges))
    return gauge+2*logdet, np.array([kin+trans, kin, trans, 2*np.trace(d)/n]), np.eye(n)-d


def occupation_basis(n, p):
    return [sum(1 << i for i in sites) for sites in itertools.combinations(range(n), p)]


def hop_matrix(n, basis, i, j):
    """Apply c_i^dagger c_j literally, annihilating before creating."""
    index = {bits: k for k, bits in enumerate(basis)}
    rows, cols, data = [], [], []
    for column, bits in enumerate(basis):
        if not (bits >> j) & 1:
            continue
        phase = (-1)**((bits & ((1 << j)-1)).bit_count())
        after = bits ^ (1 << j)
        if (after >> i) & 1:
            continue
        phase *= (-1)**((after & ((1 << i)-1)).bit_count())
        rows.append(index[after | (1 << i)])
        cols.append(column)
        data.append(phase)
    return sparse.csr_matrix((data, (rows, cols)), shape=(len(basis),)*2)


class ManyBody:
    def __init__(self, n, edges, p, g, h):
        self.n, self.edges, self.p = n, edges, p
        self.f = 2*len(edges)
        self.ng = 1 << self.f
        self.basis = occupation_basis(n, p)
        self.q = len(self.basis)
        self.nmatter = self.q**2
        self.dim = self.ng*self.nmatter
        eye = sparse.eye(self.q, format="csr")
        self.kin = sparse.csr_matrix((self.dim, self.dim))
        gauge_indices = np.arange(self.ng)
        self.signs = 1-2*((gauge_indices[:, None] >> np.arange(self.f)) & 1)
        for b, (i, j) in enumerate(edges):
            for field, a, c in [(2*b, i, j), (2*b+1, j, i)]:
                one = hop_matrix(n, self.basis, a, c)
                two = sparse.kron(one, eye)+sparse.kron(eye, one)
                self.kin += g*sparse.kron(sparse.diags(self.signs[:, field]), two)
        self.x = sparse.csr_matrix((self.dim, self.dim))
        for a in range(self.f):
            flip = sparse.csr_matrix((np.ones(self.ng), (gauge_indices ^ (1 << a), gauge_indices)),
                                     shape=(self.ng, self.ng))
            self.x += sparse.kron(flip, sparse.eye(self.nmatter))
        self.trans = -h*self.x
        self.ham = (self.kin+self.trans).tocsr()
        occupied = (1 << p)-1
        trial_index = self.basis.index(occupied)
        self.trial = np.zeros((self.ng, self.q, self.q))
        self.trial[:, trial_index, trial_index] = 1/math.sqrt(self.ng)
        self.trial = self.trial.ravel()
        self.generators = []
        for i in range(n):
            mask = sum(3 << (2*b) for b, edge in enumerate(edges) if i in edge)
            parity = np.array([(-1)**(((up >> i) & 1)+((dn >> i) & 1))
                               for up in self.basis for dn in self.basis])
            flip = sparse.csr_matrix((np.ones(self.ng), (gauge_indices ^ mask, gauge_indices)),
                                     shape=(self.ng, self.ng))
            self.generators.append(sparse.kron(flip, sparse.diags(parity)).tocsr())
        swap_indices = np.zeros(self.ng, dtype=int)
        for b in range(len(edges)):
            swap_indices |= ((gauge_indices >> (2*b)) & 1) << (2*b+1)
            swap_indices |= ((gauge_indices >> (2*b+1)) & 1) << (2*b)
        swap = sparse.csr_matrix((np.ones(self.ng), (swap_indices, gauge_indices)),
                                 shape=(self.ng, self.ng))
        self.swap = sparse.kron(swap, sparse.eye(self.nmatter)).tocsr()

    def check_symmetries(self):
        def norm(a):
            return sparse.linalg.norm(a)
        identity = sparse.eye(self.dim)
        assert norm(self.ham-self.ham.T) > 1e-3
        assert norm(self.ham.T-self.swap @ self.ham @ self.swap) < 1e-12
        for gen in self.generators:
            assert norm(gen @ gen-identity) < 1e-12
            assert norm(gen @ self.ham-self.ham @ gen) < 1e-12
            np.testing.assert_allclose(gen @ self.trial, self.trial, atol=1e-13)

    def split_action(self, v, dt, transpose=False):
        v = expm_multiply(-dt*.5*self.trans, v)
        v = expm_multiply(-dt*(self.kin.T if transpose else self.kin), v)
        return expm_multiply(-dt*.5*self.trans, v)

    def project(self, theta, dt=None, energy_shift=0.):
        if dt is None:
            generator = self.ham-energy_shift*sparse.eye(self.dim)
            right = expm_multiply(-theta*generator, self.trial)
            left = expm_multiply(-theta*generator.T, self.trial)
        else:
            steps = round(theta/dt)
            assert abs(steps*dt-theta) < 1e-12
            right, left = self.trial.copy(), self.trial.copy()
            for _ in range(steps):
                right = self.split_action(right, dt)
                left = self.split_action(left, dt, transpose=True)
        for gen in self.generators:
            np.testing.assert_allclose(gen @ right, right, atol=2e-11, rtol=2e-11)
            np.testing.assert_allclose(gen @ left, left, atol=2e-11, rtol=2e-11)
        denominator = left @ right
        kin = (left @ (self.kin @ right))/denominator
        trans = (left @ (self.trans @ right))/denominator
        return np.array([denominator, kin, trans, right @ right])

    def physical_basis(self):
        """Orbit basis for the +1 sector; product of all stars is identity."""
        visited = np.zeros(self.dim, dtype=bool)
        rows, cols, data = [], [], []
        column = 0
        for initial in range(self.dim):
            if visited[initial]:
                continue
            vector = sparse.csr_matrix(([1.], ([initial], [0])), shape=(self.dim, 1))
            for gen in self.generators[:-1]:
                vector = vector+gen @ vector
            vector = vector.tocoo()
            visited[vector.row] = True
            length = np.linalg.norm(vector.data)
            rows.extend(vector.row)
            cols.extend([column]*len(vector.data))
            data.extend(vector.data/length)
            column += 1
        return sparse.csr_matrix((data, (rows, cols)), shape=(self.dim, column))


def enumerate_cycle(n, g=.8, h=.55, dt=.25):
    """Vectorized two-slice sum, with normalized gauge boundary factors."""
    edges = [(i, (i+1) % n) for i in range(n)]
    fields = 2*n
    count = 1 << fields
    signs = 1-2*((np.arange(count)[:, None] >> np.arange(fields)) & 1)
    propagators = np.array([linalg.expm(-dt*kinetic(n, edges, s, g)) for s in signs])
    # p=1: R=B_1 e_0 and L=B_2^T e_0.
    right, left = propagators[:, :, 0], propagators[:, 0, :]
    overlap = np.einsum('ai,bi->ab', right, left)
    x = dt*h
    same = signs[:, None, :] == signs[None, :, :]
    weight = (2.**(-fields)*np.exp(fields*x)*
              np.prod(np.where(same, np.cosh(x), np.sinh(x)), axis=2)*overlap**2)
    numerator = np.zeros_like(weight)
    # W*D avoids division by zero at singular histories.
    for b, (i, j) in enumerate(edges):
        for field, a, c in [(2*b, j, i), (2*b+1, i, j)]:
            zbar = (signs[:, None, field]+signs[None, :, field])/(2*np.cosh(x))
            density_numerator = right[:, a, None]*left[None, :, c]
            np.divide(density_numerator, overlap, out=density_numerator,
                      where=overlap != 0)
            numerator += 2*g*zbar*density_numerator
    transverse = -h*np.sum(np.where(same, np.tanh(x), 1/np.tanh(x)), axis=2)
    return np.array([weight.sum(), np.sum(weight*numerator)/weight.sum(),
                     np.sum(weight*transverse)/weight.sum()])


def cycle_checks():
    anchors = {3: [5.27919115126646, -.109265081123687, -3.28876198171398, 5.89389805099331],
               4: [9.14844558063012, -.107045231145274, -4.38893694838047, 10.2146554870745]}
    for n, anchor in anchors.items():
        model = ManyBody(n, [(i, (i+1) % n) for i in range(n)], 1, .8, .55)
        model.check_symmetries()
        result = model.project(.25, .25)
        enumeration = enumerate_cycle(n)
        np.testing.assert_allclose(result, anchor, atol=1e-10, rtol=0)
        np.testing.assert_allclose(enumeration, result[:3], atol=1e-10, rtol=0)
        assert abs(result[0]-result[3]) > .1  # Wrong left evolution negative control.
        print(json.dumps({"cycle": n, "split": result.tolist(), "enumeration": enumeration.tolist()}))
        exact = model.project(.5)
        errors = [np.linalg.norm(model.project(.5, dt)[:3]-exact[:3])
                  for dt in [.25, .125, .0625]]
        ratios = np.array(errors[:-1])/errors[1:]
        assert np.all((ratios > 3.2) & (ratios < 4.8)), (errors, ratios)
        print(json.dumps({"cycle": n, "finite_time_errors": errors, "ratios": ratios.tolist()}))
        free = enumerate_cycle(n, g=0.)
        np.testing.assert_allclose(free, [np.exp(.5*.55*2*n), 0., -.55*2*n], atol=1e-10)


def asymmetric_history_check():
    """p=2 fermion signs and left ordering checked in occupation space."""
    n, p, dt, g, h = 4, 2, .125, .8, .55
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    z = np.random.default_rng(20261224).choice([-1, 1], size=(6, 2*len(edges)))
    basis = occupation_basis(n, p)
    q = len(basis)
    hops = {(i, j): hop_matrix(n, basis, i, j) for i in range(n) for j in range(n)}

    def lift(k):
        one = sum((k[i, j]*hops[i, j] for i in range(n) for j in range(n)),
                  sparse.csr_matrix((q, q)))
        return sparse.kron(one, sparse.eye(q))+sparse.kron(sparse.eye(q), one)

    matrices = [kinetic(n, edges, signs, g) for signs in z]
    assert np.linalg.norm(matrices[0] @ matrices[1]-matrices[1] @ matrices[0]) > .1
    trial = np.zeros(q*q)
    index = basis.index((1 << p)-1)
    trial[index*q+index] = 1.
    right, left = trial.copy(), trial.copy()
    for matrix in matrices[:3]:
        right = expm_multiply(-dt*lift(matrix), right)
    for matrix in reversed(matrices[3:]):
        left = expm_multiply(-dt*lift(matrix).T, left)
    overlap = left @ right
    zbar = (z[2]+z[3])/(2*np.cosh(dt*h))
    manybody_kin = left @ (lift(kinetic(n, edges, zbar, g)) @ right)/overlap
    logw, obs, green = fixed_history(n, edges, z, p, g, h, dt)
    x = dt*h
    gauge = len(zbar)*(x-np.log(2.))+np.sum(np.log(np.where(z[1:] == z[:-1], np.cosh(x), np.sinh(x))))
    np.testing.assert_allclose(np.log(overlap)+gauge, logw, atol=2e-11)
    np.testing.assert_allclose(manybody_kin, obs[1], atol=2e-11)
    density = np.eye(n)-green
    np.testing.assert_allclose(density @ density, density, atol=2e-11)
    np.testing.assert_allclose(np.trace(density), p, atol=2e-11)
    assert np.linalg.norm(green-green.T) > 1e-3
    print(json.dumps({"asymmetric_p2_history": "occupation-space overlap and kinetic agree"}))


def projection_check():
    model = ManyBody(3, [(0, 1), (1, 2), (2, 0)], 1, .8, .55)
    basis = model.physical_basis()
    physical = (basis.T @ model.ham @ basis).toarray()
    values, lefts, rights = linalg.eig(physical, left=True, right=True)
    order = np.argsort(values.real)
    leading, second = order[:2]
    energy = values[leading]
    assert abs(energy.imag) < 1e-10
    gap = values[second].real-energy.real
    assert gap > 1e-6, values[order[:4]]
    left, right = lefts[:, leading], rights[:, leading]
    trial = basis.T @ model.trial
    assert abs(left.conj() @ trial) > 1e-8 and abs(trial @ right) > 1e-8
    norm = left.conj() @ right
    kin = (left.conj() @ (basis.T @ model.kin @ basis @ right))/norm
    trans = (left.conj() @ (basis.T @ model.trans @ basis @ right))/norm
    projected = []
    # Exact continuous evolution isolates projection convergence from Trotter error.
    for theta in np.array([1., 2., 4., 8., 16.])/gap:
        result = model.project(theta, energy_shift=energy.real)
        projected.append([theta, *result[1:3]])
    np.testing.assert_allclose(np.array(projected[-1][1:]), [kin.real, trans.real], atol=2e-6, rtol=0)
    # A translated doubly occupied site is also a physical trial boundary.
    alternate = np.zeros((model.ng, model.q, model.q))
    alternate[:, 1, 1] = 1/math.sqrt(model.ng)
    model.trial = alternate.ravel()
    alternate_result = model.project(16/gap, energy_shift=energy.real)
    np.testing.assert_allclose(alternate_result[1:3], [kin.real, trans.real], atol=2e-6, rtol=0)
    print(json.dumps({"physical_leading_energy": energy.real, "real_gap": gap,
                      "left_right_observables": [kin.real, trans.real], "projection": projected}))


def check_driver(driver):
    """CLI stdin: N Nb M p; g h> h< dt; Nb 1-based edges; M rows of F signs.

    stdout: absolute logW, total, kinetic, transverse, density, then N*N
    Green entries in Fortran column-major order. Diagnostics must use stderr.
    """
    rng = np.random.default_rng(20261224)
    cases = 0
    for lattice in ["Square", "Triangular"]:
        n = 6
        edges = periodic_edges(2, 3, lattice)
        fields = 2*len(edges)
        for p, g, h in [(0, .8, .55), (1, -.8, .55), (2, .8, 1e-9),
                        (3, .8, 3.), (6, .8, .55), (2, .8, 0.),
                        (2, .8, (.4, .9)), (3, -.8, (2., .1)), (2, .8, (0., .7)), (2, .8, (.7, 0.))]:
            z = rng.choice([-1, 1], size=(6, fields))
            pair = np.resize(h, 2).astype(float)
            for s in range(2):
                if pair[s] == 0:
                    z[:, s::2] = z[0, s::2]
            expected_log, expected_obs, expected_green = fixed_history(n, edges, z, p, g, h, .125)
            # Flip a star through all times: W and energy invariant, G covariant.
            star = np.array([i == 0 or j == 0 for i, j in edges for _ in range(2)])
            flipped = z.copy()
            flipped[:, star] *= -1
            star_log, star_obs, star_green = fixed_history(n, edges, flipped, p, g, h, .125)
            np.testing.assert_allclose(star_log, expected_log, atol=2e-10)
            np.testing.assert_allclose(star_obs, expected_obs, atol=2e-10)
            gauge = np.ones(n)
            gauge[0] = -1
            np.testing.assert_allclose(star_green, gauge[:, None]*expected_green*gauge[None, :], atol=2e-10)
            for history in [z, flipped]:
                logw, obs, green = fixed_history(n, edges, history, p, g, h, .125)
                payload = [f"{n} {len(edges)} {len(history)} {p}", f"{g:.17g} {pair[0]:.17g} {pair[1]:.17g} .125"]
                payload += [f"{i+1} {j+1}" for i, j in edges]
                payload += [" ".join(map(str, row)) for row in history]
                result = subprocess.run([driver], input="\n".join(payload)+"\n", text=True,
                                        capture_output=True, check=True)
                actual = np.fromstring(result.stdout.replace("D", "E"), sep=" ")
                expected = np.r_[logw, obs, green.ravel(order="F")]
                assert actual.size == expected.size, result.stdout
                np.testing.assert_allclose(actual, expected, atol=3e-9, rtol=3e-10,
                                           err_msg=f"{lattice} p={p} g={g} h={h}")
                cases += 1
    print(json.dumps({"driver_histories_checked": cases}))


def static_square():
    """All static 2x2 square histories, g=.8, p=2, dt=.125, Theta=.25."""
    n, p, fields, g, theta = 4, 2, 16, .8, .25
    edges = periodic_edges(2, 2, "Square")
    trial = np.eye(n)[:, :p]
    denominator = kin_numerator = 0.
    for start in range(0, 1 << fields, 512):
        signs = 1-2*((np.arange(start, start+512)[:, None] >> np.arange(fields)) & 1)
        matrices = np.array([kinetic(n, edges, z, g) for z in signs])
        propagators = np.array([linalg.expm(-theta*k) for k in matrices])
        right = propagators @ trial
        left = propagators.transpose(0, 2, 1) @ trial
        overlap = left.transpose(0, 2, 1) @ right
        weights = np.linalg.det(overlap)**2/(1 << fields)
        good = weights > 0
        d = right[good] @ np.linalg.solve(overlap[good], left[good].transpose(0, 2, 1))
        kin = 2*np.einsum('bij,bji->b', matrices[good], d)
        denominator += weights.sum()
        kin_numerator += weights[good] @ kin
    print(json.dumps({"static_square": {"N": n, "p": p, "g": g, "h": 0.,
                      "dt": .125, "theta": theta, "histories": 1 << fields,
                      "denominator": denominator, "total": kin_numerator/denominator,
                      "kinetic": kin_numerator/denominator, "transverse": 0., "density": 1.}}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--driver", help="fixed-history Fortran evaluation CLI")
    parser.add_argument("--static", action="store_true", help="also enumerate static 2x2 square")
    parser.add_argument("--all", action="store_true", help="all checks including static square")
    args = parser.parse_args()
    cycle_checks()
    asymmetric_history_check()
    projection_check()
    if args.driver:
        check_driver(args.driver)
    if args.static or args.all:
        static_square()


if __name__ == "__main__":
    main()
