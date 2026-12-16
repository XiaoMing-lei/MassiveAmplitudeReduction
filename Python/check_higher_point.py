"""Finite spin-sector checks at five and six points. Run with --n 5 or --n 6.

The on-shell evaluator uses spinor matrices, never catalog reductions. Each
sector fixes the number of free spinors (twice the spin) on each labeled leg.
The complete set through the stated bracket degree includes trace factors.
"""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import random
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "Python/source"))
from run_minimal_contextual_reduced import ReducedContextualReducer, minimal, b

P = 1000003
E = np.array([[0, 1], [-1, 0]], dtype=np.int64)
CASES = [((), 4), ((1, 1), 4), ((2, 2), 4), ((1, 1, 2), 4), ((1, 1, 2, 2), 4)]


def enumerate_inputs(n, spins, bound):
    """Pair the external ends recursively and distribute all remaining degree."""
    labels = tuple(range(1, n+1))
    loops = {b.order.trace(pair, (1, 0)) for pair in combinations(labels, 2)}
    loops.update(b.order.trace(ll, (1, 0, 1, 0)) for ll in permutations(labels, 4))
    # A repeated label on a four-trace reduces to masses and two-traces.
    assert bound <= 5
    loops = sorted(loops)

    @lru_cache(None)
    def chains(i, j, d):
        result = set()
        for mid in product(labels, repeat=d-1):
            ll = (i, *mid, j)
            if any(a == z for a, z in zip(ll, ll[1:])):
                continue
            for first in (0, 1):
                cc = tuple((first+k) % 2 for k in range(d))
                _, unit = b.canonical_chain(ll, cc)
                if unit:
                    result.add(unit)
        return sorted(result)

    def trace_products(rem, start=0):
        yield ()
        for k in range(start, len(loops)):
            u = loops[k]
            if u[0] > rem:
                break
            for tail in trace_products(rem-u[0], k):
                yield (u, *tail)

    def visit(ends, rem):
        if not ends:
            yield from trace_products(rem)
            return
        for j in sorted(set(ends[1:])):
            rest = list(ends[1:])
            rest.remove(j)
            for d in range(1, rem-len(rest)//2+1):
                for u in chains(ends[0], j, d):
                    for tail in visit(rest, rem-d):
                        yield tuple(sorted((u, *tail)))

    ends = [i for i, s in enumerate(spins, 1) for _ in range(s)]
    return sorted(set(visit(ends, bound)), key=lambda m: (sum(u[0] for u in m), m))


def det(a):
    return (int(a[0, 0])*int(a[1, 1])-int(a[0, 1])*int(a[1, 0])) % P


def momenta(masses, rng):
    """Parametrize the final pair as K Z, K (1-Z) at fixed determinants."""
    def rand():
        return rng.randrange(1, P)
    while True:
        ps = []
        for m in masses[:-2]:
            a, b0, c = rand(), rand(), rand()
            ps.append(np.array([[a, b0], [c, (m*m+b0*c)*pow(a, -1, P) % P]], dtype=np.int64))
        K = -sum(ps) % P
        if det(K):
            break
    inv = pow(det(K), -1, P)
    u = masses[-2]**2*inv % P
    t = (1+u-masses[-1]**2*inv) % P
    a, c = rand(), rand()
    z = np.array([[a, c], [(a*(t-a)-u)*pow(c, -1, P) % P, (t-a) % P]], dtype=np.int64)
    q = K @ z % P
    ps.extend([q, (K-q) % P])
    assert not np.any(sum(ps) % P) and all(det(p) == m*m % P for p, m in zip(ps, masses))
    return ps


def block(mons, ps, masses, pols):
    # A single auxiliary spinor (1,t_i) on leg i implements symmetric external slots.
    L = [np.diag([1, m]) for m in masses]
    R = [(np.array([[0, -pow(m, -1, P)], [1, 0]]) @ p % P).T for m, p in zip(masses, ps)]
    assert all(np.array_equal(l @ E @ r.T % P, p) for l, r, p in zip(L, R, ps))
    ts = np.array(pols, dtype=np.int64).T
    br = {(c, i, j): a.T @ E @ z % P for c, data in enumerate([R, L])
          for i, a in enumerate(data, 1) for j, z in enumerate(data, 1)}
    vals = {}
    for unit in set(u for mon in mons for u in mon):
        d, kind, ll, cc = unit
        mat = np.eye(2, dtype=np.int64)
        for k, col in enumerate(cc):
            mat = mat @ br[col, ll[k], ll[(k+1) % len(ll)]] % P
            if kind or k+1 < d:
                mat = mat @ E % P
        if kind:
            vals[unit] = -int(np.trace(mat)) % P
        else:
            x, y = ts[ll[0]-1], ts[ll[-1]-1]
            vals[unit] = (mat[0, 0]+mat[1, 0]*x+mat[0, 1]*y+mat[1, 1]*x % P*y) % P
    out = np.ones((len(pols), len(mons)), dtype=np.int64)
    for k, mon in enumerate(mons):
        for u in mon:
            out[:, k] = out[:, k]*vals[u] % P
    return out

def witness(mons, masses, seed):
    """Retain a nonsingular square minor, recording row numbers and determinant."""
    rng = random.Random(seed)
    n = len(masses)
    rows = []
    pivots = {}
    det_minor = 1
    batch = min(12, max(1, np.prod([s+1 for s in profile(mons[0], n)]).item()))
    for visit in range(3*len(mons)+10):
        ps = momenta(masses, rng)
        pols = [tuple(rng.randrange(P) for _ in masses) for _ in range(batch)]
        for k, v in enumerate(block(mons, ps, masses, pols)):
            for i in sorted(pivots):
                if v[i]:
                    v = (v-int(v[i])*pivots[i]) % P
            nz = np.flatnonzero(v)
            if not len(nz):
                continue
            j = int(nz[0])
            det_minor = det_minor*int(v[j])*(-1)**sum(i > j for i in pivots) % P
            pivots[j] = v*pow(int(v[j]), -1, P) % P
            rows.append(visit*batch+k)
            if len(rows) == len(mons):
                assert det_minor
                return dict(rank=len(rows), seed=seed, batch=batch, rows=rows, minor_mod_p=det_minor)
    raise ValueError(f"Rank {len(rows)} of {len(mons)} at {masses}")


def profile(mon, n):
    c = Counter(i for _, kind, ll, _ in mon if not kind for i in [ll[0], ll[-1]])
    return tuple(c[i] for i in range(1, n+1))


def check_sector(engine, spins, bound, masses):
    n = len(masses)
    seed = int('1'+''.join(map(str, spins))+str(bound))
    mons = enumerate_inputs(n, spins, bound)
    index = {m: i for i, m in enumerate(mons)}
    print('Checking', spins, bound, len(mons), flush=True)
    assert all(profile(m, n) == spins for m in mons)
    rng = random.Random(seed+1)
    probes = np.vstack([block(mons, momenta(masses, rng), masses,
                             [tuple(rng.randrange(P) for _ in masses)]) for _ in range(3)])
    terminal, applied = [], Counter()

    @lru_cache(None)
    def power(e):
        x = 1
        assert len(e) == n
        for m, k in zip(masses, e):
            x = x*pow(m, k, P) % P
        return x

    for m in mons:
        options = engine.actions(m, first_only=True)
        if not options:
            terminal.append(m)
            continue
        rel, origin = options[0]
        applied[origin['parent']] += 1
        assert m == max(rel, key=b.mkey)
        assert all(t in index and (t == m or b.mkey(t) < b.mkey(m)) for t in rel)
        value = np.zeros(3, dtype=np.int64)
        for t, coeff in rel.items():
            a = sum(c*power(e) for e, c in coeff.items()) % P
            if t == m:
                assert a
            value = (value+a*probes[:, index[t]]) % P
        assert not np.any(value), (m, origin['parent'])
    print('Terminals', len(terminal), flush=True)
    cert = witness(terminal, masses, seed)
    print('Rank',cert['rank'],'minor',cert['minor_mod_p'],flush=True)
    return dict(free_indices=spins, degree=bound, candidates=len(mons), terminal_count=len(terminal),
                terminal_indices=[index[t] for t in terminal], selected_parents=applied,
                terminal_sha256=sha256(json.dumps(terminal).encode()).hexdigest(), **cert)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, required=True, choices=(5, 6))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    n = args.n
    catalog = ROOT/'Catalogs'/('n5_d10.json' if n == 5 else 'n6_indexed.json')
    engine = minimal.c.base.load_strict(json.loads(catalog.read_bytes()))
    engine.__class__ = ReducedContextualReducer
    masses = [2, 3, 5, 7, 11, 13][:n]
    results = dict(n=n, prime=P, masses=masses, catalog_sha256=sha256(catalog.read_bytes()).hexdigest(),
                   scope='Selected replacements on the complete labeled windows listed below. Three independent evaluation probes per relation. Zero-based row and terminal indices.', sectors=[])
    # Cover every free-index profile of the generated rules in addition to
    # five low-spin tests. Distinct ordered assignments need distinct checks.
    windows = {labels+(0,)*(n-len(labels)): d for labels, d in CASES}
    generated = set()
    for rec in json.loads(catalog.read_bytes())['parents']:
        if rec['raw'] is not None or not rec['active']:
            continue
        generated.add(rec['id'])
        degree = max(sum(u[0] for u in m) for m, _ in rec['row'])
        ends = Counter(rec['indexed_primitive']['legs'])
        spins = tuple(ends[i] for i in range(1, n+1))
        windows[spins] = max(4, degree, windows.get(spins, 0))
    # Use the largest required degree for each unordered spin content.
    # Generate all distinct placements, including the single all-scalar case.
    bounds = {}
    for spins, bound in list(windows.items()):
        content = tuple(sorted(spins))
        bounds[content] = max(bound, bounds.get(content, 0))
    windows = {assignment: bound for content, bound in bounds.items()
               for assignment in set(permutations(content))}
    for spins, d in sorted(windows.items(), key=lambda pair: (pair[1], pair[0])):
        out = check_sector(engine, spins, d, masses)
        results['sectors'].append(out)
    used = {i for z in results['sectors'] for i in z['selected_parents']}
    assert generated <= used, sorted(generated-used)
    results['generated_rules_used'] = sorted(generated & used)
    if args.out:
        args.out.write_text(json.dumps(results, indent=2)+'\n', encoding='utf8')
    else:
        ref = ROOT/'Catalogs/finite_checks'/f'n{n}_sectors.json'
        assert json.loads(json.dumps(results)) == json.loads(ref.read_bytes())
        print('All certificates reproduced.')


if __name__ == '__main__':
    main()
