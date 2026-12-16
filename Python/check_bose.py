"""Check the derivative filtration and a constructive version of Table III.

Run with Python and NumPy. Reads the supplied data and never edits it.
A kinematic seed is the first stored tableau of a p-basis multiplet.
Apply that same normalized Young idempotent to the internal seed, then
average the product over S4. Overall nonzero factors are immaterial here.
"""
import json
import sys
from fractions import Fraction
from itertools import permutations
from pathlib import Path

if not __debug__:
    raise RuntimeError("This check needs Python assertions.")
sup = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(sup / 'Python/source'))
import numpy as np
import four_vector_p_basis as pb

G = list(permutations(range(4)))  # zero-based here, one-based in the supplement
shapes = [(4,), (2, 2), (2, 1, 1)]
seeds = ['Delta12|34', 'D12|34', 'X34|12']


def compose(a, b):
    return tuple(a[i] for i in b)


def on_legs(g):
    return tuple(i + 1 for i in g)


def young(shape):
    rows = pb.tableau_rows(shape, pb.LEGS)
    cols = [tuple(row[j] for row in rows if j < len(row)) for j in range(shape[0])]
    return [(pb.parity(c), G.index(compose(c, r)))
            for c in G if pb.preserves(cols, on_legs(c))
            for r in G if pb.preserves(rows, on_legs(r))]


def independent_rows(rows):
    """Exact rational elimination. Return the indices of the selected rows."""
    pivots = {}
    selected = []
    for index, row in enumerate(rows):
        x = [Fraction(int(v)) for v in row]
        for p, u in pivots.items():
            if x[p]:
                x = [a - x[p]*b for a, b in zip(x, u)]
        p = next((j for j, v in enumerate(x) if v), None)
        if p is not None:
            pivots[p] = [a/x[p] for a in x]
            selected.append(index)
    return selected


def internal(n):
    """Evaluate on a basis of traceless matrices in the complexified adjoint."""
    E = np.eye(n*n, dtype=np.int64).reshape(n, n, n, n)
    basis = np.array([E[i,j] for i in range(n) for j in range(n) if i != j]
                     + [E[i,i] - E[i+1,i+1] for i in range(n-1)])
    ab = basis[:, None] @ basis[None, :]
    sym = ab + ab.swapaxes(0, 1)
    anti = ab - ab.swapaxes(0, 1)
    trace = np.trace(ab, axis1=2, axis2=3)
    def contract(left, right):
        return np.einsum('ijab,klba->ijkl', left, right)
    # Fundamental trace normalization tr(Ta Tb) = delta_ab / 2.
    delta = 4 * np.einsum('ij,kl->ijkl', trace, trace)
    nD = 2*n*contract(sym, sym) - 2*delta
    iX_over_two = contract(anti, sym)
    raw = [delta, nD, iX_over_two.transpose(2, 3, 0, 1)]
    values = np.vstack([t.transpose(tuple(np.argsort(g))).ravel()
                        for t in raw for g in G])
    # Keep a separating set of index evaluations, exact on this entire span.
    probes = np.unique(values.T, axis=0)
    chosen = probes[independent_rows(probes)].T
    return chosen.reshape(3, 24, -1)


def main():
    r = pb.reduction
    r.latest.minimal.c.base.old.configure(4, 16)
    base = sup / 'FourVector'
    basis = list(map(r.bp.freeze, json.loads((base/'basis.json').read_bytes())))
    actions, scale = pb.action_matrices(basis, base)
    assert scale == 1
    grades = np.array([r.physical_degree(m) for m in basis])
    for mat in actions.values():
        assert not np.any(mat[grades[:, None] > grades[None, :]])
    swap = actions[(1, 2, 4, 3)]
    assert {i+1: int(c) for i, c in enumerate(swap[:,96]) if c} == {
        28: 1, 30: 1, 31: 1, 49: 1, 81: -1, 96: -1}
    print('Permutation (34), D=2 columns with D=0 terms:',
          int(np.any(swap[grades == 0][:, grades == 2], axis=0).sum()), 'of 56')
    pdata = json.loads((base/'p_basis.json').read_bytes())
    counts, traces, copies = pb.young_basis(basis, actions, scale)
    assert json.loads(json.dumps(copies)) == pdata['multiplets']
    ranks = pb.on_shell_rank(basis, actions, scale)
    assert ranks == pdata['equal_mass_modular_rank_by_point']
    print('Equal mass ranks:', ranks)
    cumulative = np.cumsum([counts[k] for k in (0, 2, 4)], axis=0)
    assert cumulative.tolist() == [[1, 0, 1, 0, 1], [5, 6, 9, 5, 4], [14, 20, 28, 20, 11]]
    assert (cumulative @ np.array([1, 3, 2, 3, 1])).tolist() == [4, 60, 201]
    print('Kinematic increments:', counts)
    print('Table II, cumulative:', cumulative.tolist())
    print('Bose sums in basis coordinates, prime', pb.physical.PRIME)
    left = np.array([[G.index(compose(a, b)) for b in G] for a in G])
    for n, target in [(2, [2,12,28]), (3, [3,25,62]), (4, [4,29,71])]:
        C = internal(n)
        assert C.shape[-1] == {2: 3, 3: 8, 4: 9}[n]
        sums = []
        orders = []
        for shape in shapes:
            idempotent = young(shape)
            # g (Y C) for each g, with the common hook product omitted.
            cg = sum(sign*C[:, left[:, i], :] for sign, i in idempotent)
            selected = independent_rows(cg[:, 0, :])
            expected = ([0] if n == 2 or (n == 3 and shape == (4,)) else [0, 1])
            if shape == (2, 1, 1):
                expected = [] if n == 2 else [2]
            assert selected == expected
            print('SU', n, shape, 'seeds', [seeds[i] for i in selected])
            for entry in copies:
                if entry['shape'] != shape:
                    continue
                first = entry['vectors'][0]
                assert tuple(i for row in first['tableau'] for i in row) == pb.LEGS
                K = np.zeros(len(basis), dtype=np.int64)
                for j, c in first['coordinates']:
                    K[j-1] = c
                kg = np.stack([actions[on_legs(g)] @ K for g in G])
                hook = 24 // pb.CHARACTERS[shape][0]
                assert np.array_equal(sum(sign*kg[i] for sign,i in idempotent), hook*K)
                for ix in selected:
                    col = kg.T @ cg[ix]
                    assert np.any(col)
                    for swap_g in pb.SWAPS:
                        h = G.index(tuple(z-1 for z in swap_g))
                        assert np.array_equal(actions[swap_g] @ (kg.T @ cg[ix,left[h]]), col)
                    sums.append(col.ravel())
                    orders.append(entry['new_at_derivative_order'])
        got = [orders.count(d) for d in (0,2,4)]
        rank = pb.physical.Rank().add(sums)
        print('SU', n, 'D=0,2,4', got, 'joint rank', rank)
        assert got == target and rank == sum(got)


if __name__ == '__main__':
    main()
