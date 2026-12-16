"""Certify a finite three-point quotient by exact identities and independent terminals."""
import argparse
from collections import defaultdict
from functools import cache
from itertools import product
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
import benchmark_prepared_overlaps as check

sys.path.insert(0, str(Path(__file__).with_name('validation_snapshot')))
import verify_v4_physical_basis as evaluation


class Laurent(dict):
    """Integer Laurent polynomials in three masses and three polarization variables."""
    def __add__(self, other):
        if isinstance(other, int):
            other = {ZERO: other}
        result = Laurent(self)
        for exp, value in other.items():
            result[exp] = result.get(exp, 0) + value
            if not result[exp]:
                del result[exp]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Laurent((e, -v) for e, v in self.items())

    def __mul__(self, other):
        if isinstance(other, int):
            return Laurent((e, v * other) for e, v in self.items() if other)
        result = defaultdict(int)
        for e, a in self.items():
            for f, b in other.items():
                result[tuple(x+y for x, y in zip(e, f))] += a*b
        return Laurent((e, v) for e, v in result.items() if v)

    __rmul__ = __mul__


ZERO = (0,)*6


def variable(i, power=1):
    return Laurent({tuple(power if k == i else 0 for k in range(6)): 1})


def symbolic_values():
    a, b, c, *ts = [variable(i) for i in range(6)]
    one = Laurent({ZERO: 1})
    zero = Laurent()
    epsilon = np.array([[0, 1], [-1, 0]], dtype=object)
    first = np.array([[one, zero], [zero, a*a]], dtype=object)
    second = np.array([[zero, -(b*b)], [one, c*c + -(a*a) + -(b*b)]], dtype=object)
    momenta = [first, second, -(first+second)]
    left = [np.array([[one, zero], [zero, m]], dtype=object) for m in (a, b, c)]
    right = [(np.array([[zero, -variable(i, -1)], [one, zero]], dtype=object) @ m).T
             for i, m in enumerate(momenta)]

    @cache
    def unit(u):
        d, closed, labels, colors = u
        mat = np.eye(2, dtype=object)
        for j, color in enumerate(colors):
            frames = left if color else right
            mat = mat @ frames[labels[j]-1].T @ epsilon @ frames[labels[(j+1) % len(labels)]-1]
            if closed or j < d-1:
                mat = mat @ epsilon
        if closed:
            return -mat.trace()
        x, y = ts[labels[0]-1], ts[labels[-1]-1]
        return mat[0,0] + x*mat[1,0] + y*mat[0,1] + x*y*mat[1,1]

    @cache
    def monomial(mon):
        val = one
        for u in mon:
            val = val * unit(u)
        return val
    return monomial


def certify(catalog, output, degree=4):
    start = perf_counter()
    data = json.loads(catalog.read_bytes())
    if data['summary']['particles'] != 3 or not 1 <= degree <= min(6, data['summary']['degree']):
        raise ValueError('Choose a three-point catalog and a degree within its search, up to six')
    engine = check.load({k: data[k] for k in ('summary', 'parents')})
    # At three points, closed alternating traces of length four or six
    # have repeated labels and normalize to two-momentum traces.
    units = [u for u in check.b.alphabet(degree) if max(u[2]) <= 3]
    mons = sorted(check.b.monomials(units, degree), key=check.b.mkey)
    universe = set(mons)
    value = symbolic_values()
    terminal = defaultdict(list)
    checked = 0
    for h in mons:
        actions = engine.actions(h, first_only=True)
        if not actions:
            terminal[check.b.sector(h)].append(h)
            continue
        row, _ = actions[0]
        assert max(row, key=check.b.mkey) == h and set(row) <= universe
        total = Laurent()
        for m, coeff in row.items():
            assert check.b.sector(m) == check.b.sector(h)
            assert all(not any(e[3:]) for e in coeff)
            polynomial = Laurent((tuple(e[:3]) + (0,0,0), n) for e, n in coeff.items())
            total += polynomial * value(m)
        assert not total, h
        checked += 1
    masses = [2,3,4]
    # The evaluator accepts four frames. The enumerated monomials use legs 1--3.
    ps = np.array([[[1,0],[0,4]], [[0,-9],[1,3]], [[-1,9],[-1,-7]], [[1,0],[0,1]]])
    ranks = []
    for profile, columns in sorted(terminal.items()):
        grid = list(product(*(range(s+1) for s in profile)))
        matrix = evaluation.block(columns, ps, masses+[1], grid)
        rank = evaluation.Rank().add(matrix)
        assert rank == len(columns)
        ranks.append(dict(free_indices=list(profile[:3]), columns=len(columns), rank=rank))
    report = dict(bracket_degree_bound=degree, monomials=len(mons), symbolic_identities=checked,
                  terminal_monomials=len(mons)-checked, masses_for_rank=masses,
                  prime=evaluation.PRIME, ranks_by_tensor_type=ranks, seconds=perf_counter()-start)
    output.write_text(json.dumps(report, indent=2))
    print({k:v for k,v in report.items() if k!='ranks_by_tensor_type'})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--degree', type=int, default=4)
    args = parser.parse_args()
    certify(args.catalog, args.output, args.degree)
