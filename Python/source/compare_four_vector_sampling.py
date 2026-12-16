"""Compare exact fixed-mass sampling and catalog reduction on a single input A1."""
import argparse
from hashlib import sha256
import json
import platform
import random
import sys
from fractions import Fraction
from itertools import product
from math import isqrt, lcm
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

import four_vector_p_basis as pb


ROOT = Path(__file__).resolve().parents[2]
PRIME = 1_000_003
EPS = np.array([[0, 1], [-1, 0]], dtype=object)
POL = np.array(list(product(range(3), repeat=4)), dtype=object)


def determinant(m):
    a, b, c, d = m
    return a*d - b*c


def momenta(rng, frames):
    # Integral split-signature on-shell spinors, m_i = 1 in common-mass units.
    while True:
        three = rng.sample(frames, 3)
        last = tuple(-sum(entries) for entries in zip(*three))
        if determinant(last) == 1 and all(any(a+b for a, b in zip(p, last)) for p in three):
            return [np.array(p, dtype=object).reshape(2, 2) for p in [*three, last]]


class Evaluator:
    def __init__(self, ps):
        left = [np.eye(2, dtype=object)] * 4
        right = [(-EPS @ p).T for p in ps]
        self.brackets = {(c,i+1,j+1): a.T @ EPS @ b
                         for c, frames in ((1,left),(0,right))
                         for i,a in enumerate(frames) for j,b in enumerate(frames)}
        self.factors = {}

    def factor(self, unit):
        if unit not in self.factors:
            degree, trace, labels, colors = unit
            mat = np.eye(2, dtype=object)
            for j, color in enumerate(colors):
                mat = mat @ self.brackets[color,labels[j],labels[(j+1) % len(labels)]]
                if trace or j+1 < degree:
                    mat = mat @ EPS
            if trace:
                result = -np.trace(mat)
            else:
                x, y = POL[:,labels[0]-1], POL[:,labels[-1]-1]
                result = mat[0,0]+mat[1,0]*x+mat[0,1]*y+mat[1,1]*x*y
            self.factors[unit] = result
        return self.factors[unit]

    def evaluate(self, mon):
        # The object array uses arbitrary-precision integer products.
        values = np.ones(len(POL), dtype=object)
        for unit in mon:
            values *= self.factor(unit)
        return values


def inverse_minor(matrix):
    # Select independent evaluations and invert their square matrix in one elimination.
    n = matrix.shape[1]
    aug = np.hstack((np.asarray(matrix.T % PRIME, dtype=np.int64), np.eye(n,dtype=np.int64)))
    pivots = []
    for col in range(matrix.shape[0]):
        i = len(pivots)
        choices = np.flatnonzero(aug[i:,col])
        if not choices.size:
            continue
        j = i + int(choices[0])
        aug[[i,j]] = aug[[j,i]]
        row = aug[i] * pow(int(aug[i,col]), -1, PRIME) % PRIME
        aug = (aug - aug[:,col,None] * row) % PRIME
        aug[i] = row
        pivots.append(col)
        if len(pivots) == n:
            return pivots, aug[:,-n:].T.copy()
    return None


def reconstruct(residue):
    # Rational reconstruction followed by a separate exact integer residual check.
    r0, r, t0, t = PRIME, int(residue), 0, 1
    while abs(r) > isqrt(PRIME//2):
        q = r0//r
        r0, r, t0, t = r, r0-q*r, t, t0-q*t
    return Fraction(r,t)


def prepare_sampling(basis):
    rng = random.Random(20261203)
    frames = [p for p in product(range(-4,5),repeat=4) if determinant(p) == 1]
    points, blocks = [], []
    for _ in range(24):
        point = Evaluator(momenta(rng, frames))
        points.append(point)
        blocks.append(np.column_stack([point.evaluate(mon) for mon in basis]))
        if len(points) >= 6:
            matrix = np.vstack(blocks)
            inverse = inverse_minor(matrix)
            if inverse is not None:
                pivots, inv = inverse
                return points, matrix[pivots], pivots, inv
    raise ValueError("Could not find 201 independent on-shell evaluations")


def sample(mon, sign, prepared):
    points, minor, pivots, inv = prepared
    v = sign * np.concatenate([p.evaluate(mon) for p in points])[pivots]
    residues = inv @ np.asarray(v % PRIME,dtype=np.int64) % PRIME
    indices = np.flatnonzero(residues)
    coords = {int(i): reconstruct(residues[i]) for i in indices}
    denominator = lcm(*(c.denominator for c in coords.values()))
    integers = [int(denominator*c) for c in coords.values()]
    if not np.array_equal(minor[:,indices] @ np.asarray(integers,dtype=object), denominator*v):
        raise ArithmeticError("Reconstructed solution fails exact substitution")
    return coords


def reduce_input(mon, sign, reducer, position):
    numer, den, _ = reducer.reduce({mon: pb.reduction.b.ONE}, trace=False)
    return {position[m]: Fraction(sign*sum(c.values()),sum(den.values()))
            for m,c in numer.items() if sum(c.values())}


def measure():
    freeze = pb.reduction.bp.freeze
    raw = json.loads((ROOT/'examples/A1.json').read_bytes())
    mon, sign = pb.canonical_image(freeze(raw[0][0]), (1, 2, 3, 4))
    basis = list(map(freeze, json.loads((ROOT/'FourVector/basis.json').read_bytes())))
    position = {m: i for i,m in enumerate(basis)}
    start = perf_counter()
    prepared = prepare_sampling(basis)
    ready = perf_counter()
    fitted = sample(mon,sign,prepared)
    end = perf_counter()
    load = perf_counter()
    catalog = json.loads((ROOT/'Catalogs/n4_d8.json').read_bytes())
    reducer = pb.reduction.latest.minimal.c.base.load_strict(catalog)
    reducer.__class__ = pb.reduction.latest.ReducedContextualReducer
    loaded = perf_counter()
    reduced = reduce_input(mon,sign,reducer,position)
    done = perf_counter()
    if fitted != reduced:
        raise ValueError("Coordinate mismatch at unit masses")
    return dict(input="A1", inputs=1, masses=[1]*4, points=len(prepared[0]), basis=len(basis),
                nonzero=len(fitted), checked=True, seconds=dict(
                    sampling_setup=ready-start, sampling_query=end-ready, sampling_total=end-start,
                    catalog_load=loaded-load, reduction_query=done-loaded, reduction_total=done-load))


def benchmark(label, measure_once, script):
    """Compute each total before taking the median over independent processes."""
    import subprocess
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions.")
    parser = argparse.ArgumentParser(description=label)
    parser.add_argument('--once',action='store_true')
    parser.add_argument('--out',type=Path)
    args = parser.parse_args()
    if args.once:
        report = measure_once()
    else:
        runs = [json.loads(subprocess.check_output([sys.executable,'-B',script,'--once']))
                for _ in range(5)]
        times = {key:median(r['seconds'][key] for r in runs) for key in runs[0]['seconds']}
        report = dict(catalog_sha256=sha256((ROOT/'Catalogs/n4_d8.json').read_bytes()).hexdigest(),
                      basis_sha256=sha256((ROOT/'FourVector/basis.json').read_bytes()).hexdigest(),
                      python=platform.python_version(), platform=platform.platform(),
                      numpy=np.__version__, prime=PRIME, runs=runs, median_seconds=times)
    if args.out:
        args.out.write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps(report if args.once else times,indent=2))


if __name__ == '__main__':
    benchmark(__doc__, measure, __file__)
