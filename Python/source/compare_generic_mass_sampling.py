"""Reconstruct the mass dependence of A1 using one full solve and three smaller ones.

The reference calculation starts with the supplied 201-element basis. It assumes
polynomial coefficients. The parity test uses the free ends on each vector leg,
independently of the catalog. See the supplement for the proof and scope.
"""
import json
import random
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from time import perf_counter

import numpy as np

import compare_four_vector_sampling as fixed
import four_vector_p_basis as pb


ROOT = Path(__file__).resolve().parents[2]
physical = pb.physical
P = physical.PRIME
N = 4


def mass_samples():
    """Reference interpolation grid. The four points used below form a subset."""
    base = (1,) * N
    points = [base]
    for i in range(N):
        for value in (2, 3):
            point = list(base)
            point[i] = value
            points.append(tuple(point))
    for i, j in combinations(range(N), 2):
        point = list(base)
        point[i] = point[j] = 2
        points.append(tuple(point))
    assert len(points) == 15
    return points


def exponents():
    return [e for e in product(range(3), repeat=N) if sum(e) <= 2]


def monomial_value(e, masses):
    value = 1
    for power, mass in zip(e, masses):
        value = value * pow(mass, power, P) % P
    return value


def initial_momenta(masses):
    m1, m2, m3, m4 = masses
    s = (m1 + m2) % P
    if not s or any(m % P == 0 for m in masses):
        raise ValueError("Nonzero masses and m1+m2 are required")
    trace = ((m4*m4 - s*s - m3*m3) * pow(s, -1, P)) % P
    p1 = np.diag([m1, m1])
    p2 = np.diag([m2, m2])
    p3 = np.array([[0, -m3*m3], [1, trace]], dtype=np.int64)
    p4 = -p1-p2-p3
    ps = np.array([p1, p2, p3, p4], dtype=np.int64) % P
    assert not np.any(ps.sum(axis=0) % P)
    assert all(physical.det(a) == m*m % P for a, m in zip(ps, masses))
    return ps


def prepare_at_masses(basis, masses, seed):
    rng = random.Random(seed)
    ps = initial_momenta(masses)
    points, blocks = [], []
    for _ in range(16):
        for _ in range(8):
            ps = physical.move_pair(ps, rng)
        points.append(ps.copy())
        blocks.append(physical.block(basis, ps, masses))
        if len(points) >= 6:
            matrix = np.vstack(blocks)
            minor = fixed.inverse_minor(matrix)
            if minor is not None:
                pivots, inverse = minor
                return points, pivots, inverse
    raise ValueError(f"Could not find a full-rank basis at masses {masses}")


def sample_at_masses(inputs, prepared, masses):
    points, pivots, inverse = prepared
    values = np.vstack([physical.block(inputs, ps, masses) for ps in points])[pivots]
    return inverse @ values % P


def symbolic_results(inputs, signs, basis):
    bp = pb.reduction.bp
    position = {m: i for i, m in enumerate(basis)}
    start = perf_counter()
    catalog = json.loads((ROOT / 'Catalogs/n4_d8.json').read_bytes())
    reducer = pb.reduction.latest.minimal.c.base.load_strict(catalog)
    reducer.__class__ = pb.reduction.latest.ReducedContextualReducer
    setup = perf_counter() - start
    start = perf_counter()
    results = []
    for mon, sign in zip(inputs, signs):
        numer, denominator, _ = reducer.reduce({mon: pb.reduction.b.ONE}, trace=False)
        if len(denominator) != 1 or pb.reduction.b.ZERO not in denominator:
            raise ValueError("This polynomial benchmark requires a constant denominator")
        scale = denominator[pb.reduction.b.ZERO]
        results.append({(position[term], tuple(power)): Fraction(sign*coefficient, scale)
                        for term, poly in numer.items() for power, coefficient in poly.items()
                        if coefficient})
    return setup, perf_counter() - start, results


def profile(mon):
    """Return bracket degree and mixed-pair indicators for the four legs."""
    degree = 0
    angles, ends = [0]*4, [0]*4
    for length, trace, legs, chirality in mon:
        degree += length
        if not trace:
            for k in (0,-1):
                ends[legs[k]-1] += 1
                angles[legs[k]-1] += chirality[k]
    assert ends == [2]*4
    return degree, tuple(a % 2 for a in angles)


def mass_powers(mon, basis):
    """A single allowed mass monomial, a sum of squares, or zero."""
    d, p = profile(mon)
    direct, squares = {}, []
    for j, col in enumerate(basis):
        dc, pc = profile(col)
        e = tuple(a ^ b for a,b in zip(p,pc))
        assert d-dc <= 2
        if d-dc == sum(e):
            direct[j] = e
        elif d-dc == 2 and not any(e):
            squares.append(j)
    return direct, squares


def small_matrix(basis, columns, masses, seed):
    rng = random.Random(seed)
    ps = initial_momenta(masses)
    points, blocks = [], []
    for _ in range(16):
        for _ in range(8):
            ps = physical.move_pair(ps, rng)
        points.append(ps.copy())
        blocks.append(physical.block(basis, ps, masses))
        matrix = np.vstack(blocks)
        minor = fixed.inverse_minor(matrix[:,columns])
        if minor is not None:
            pivots, inverse = minor
            return points, matrix, pivots, inverse
    raise ValueError('Could not resolve the remaining coordinates')


def run():
    freeze = pb.reduction.bp.freeze
    basis = list(map(freeze, json.loads((ROOT/'FourVector/basis.json').read_bytes())))
    a1 = json.loads((ROOT/'examples/A1.json').read_bytes())
    mon, sign = pb.canonical_image(freeze(a1[0][0]), (1,2,3,4))
    start = perf_counter()
    direct, squares = mass_powers(mon, basis)
    assert len(squares) == 6
    masses = [(1,1,1,1),(2,1,1,1),(1,2,1,1),(1,1,2,1)]
    plan = perf_counter()
    base = prepare_at_masses(basis, masses[0], 20261212)
    full = perf_counter()
    other = [small_matrix(basis, squares, m, seed)
             for m,seed in zip(masses[1:],(20261213,20261215,20261217))]
    ready = perf_counter()
    values = sign*sample_at_masses([mon],base,masses[0])[:,0] % P
    assert all(not c or j in direct or j in squares for j,c in enumerate(values))
    coeff = {(j,e):int(values[j]) for j,e in direct.items() if values[j]}
    # After subtracting terms fixed by the unit-mass solve, six columns remain.
    linear = np.zeros((4,len(squares)),dtype=np.int64)
    for i,(m,(pts,matrix,pivots,inverse)) in enumerate(zip(masses[1:],other)):
        known = np.zeros(len(basis),dtype=np.int64)
        for (j,e),c in coeff.items():
            known[j] = c*monomial_value(e,m) % P
        rhs = sign*np.vstack([physical.block([mon],ps,m) for ps in pts])[:,0]
        residual = (rhs-matrix@known) % P
        solved = inverse@residual[pivots] % P
        assert np.array_equal(matrix[:,squares]@solved % P, residual)
        linear[i] = ((solved-values[squares]) * pow(3,-1,P)) % P
    linear[3] = (values[squares]-linear[:3].sum(axis=0)) % P
    for i in range(4):
        e = tuple(2*int(k==i) for k in range(4))
        for j,c in zip(squares,linear[i]):
            if c:
                coeff[j,e] = int(c)
    rational = {key:fixed.reconstruct(c) for key,c in coeff.items()}
    end = perf_counter()

    load, red, expected = symbolic_results([mon],[sign],basis)
    assert rational == expected[0]
    holdouts = [(2,3,4,5),(3,2,5,4)]
    for i,m in enumerate(holdouts):
        test = prepare_at_masses(basis,m,20261300+i)
        obs = sign*sample_at_masses([mon],test,m)[:,0] % P
        prediction = np.zeros(len(basis),dtype=np.int64)
        for (j,e),c in rational.items():
            prediction[j] = (int(prediction[j])+physical.modfraction(c)*monomial_value(e,m)) % P
        assert np.array_equal(obs,prediction)
    return dict(input="A1",inputs=1,basis=len(basis),mass_points=masses,
                configurations=[len(base[0])]+[len(x[0]) for x in other],
                solve_sizes=[len(basis)]+[len(squares)]*3, validation_masses=holdouts,
                checked=True, nonzero_mass_terms=len(rational),
                nonzero_coordinates=len({j for j,e in rational}),
                terms=[[j+1,e,str(c)] for (j,e),c in sorted(rational.items())],
                seconds=dict(plan=plan-start,full_matrix=full-plan,small_matrices=ready-full,
                             sampling_setup=ready-start,sampling_query=end-ready,
                             sampling_total=end-start,catalog_load=load,
                             reduction_query=red,reduction_total=load+red))


if __name__ == '__main__':
    fixed.benchmark(__doc__,run,__file__)
