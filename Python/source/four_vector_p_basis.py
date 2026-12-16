"""Construct a Young-tableau basis from the four-vector reduction map at common mass m=1."""
import argparse
import gzip
import hashlib
import json
import random
import sys
from fractions import Fraction
from itertools import permutations
from math import gcd, lcm
from pathlib import Path

import numpy as np

import benchmark_minimal_v4_basis as reduction

sys.path.insert(0, str(Path(__file__).resolve().parent / "validation_snapshot"))
import verify_v4_physical_basis as physical

LEGS = (1, 2, 3, 4)
GROUP = list(permutations(LEGS))
SWAPS = [(2, 1, 3, 4), (1, 3, 2, 4), (1, 2, 4, 3)]
CLASSES = [LEGS, SWAPS[0], (2, 1, 4, 3), (2, 3, 1, 4), (2, 3, 4, 1)]
CLASS_SIZES = (1, 6, 3, 8, 6)
CHARACTERS = {
    (4,): (1, 1, 1, 1, 1), (3, 1): (3, 1, -1, 0, -1),
    (2, 2): (2, 0, 2, -1, 0), (2, 1, 1): (3, -1, -1, 0, 1),
    (1, 1, 1, 1): (1, -1, 1, 1, -1),
}


def compose(left, right):
    return tuple(left[i-1] for i in right)


def raw_image(mon, perm):
    return tuple((d, k, tuple(perm[i-1] for i in labels), colors)
                 for d, k, labels, colors in mon)


def canonical_image(mon, perm):
    factors = []
    sign = 1
    for _, kind, labels, colors in raw_image(mon, perm):
        row = reduction.b.normalize_unit(kind, labels, colors)
        ((factor,), coeff), = row.items()
        assert len(coeff) == 1 and abs(coeff[reduction.b.ZERO]) == 1
        factors.append(factor)
        sign *= coeff[reduction.b.ZERO]
    return tuple(sorted(factors)), sign


def action_matrices(basis, directory):
    freeze = reduction.bp.freeze
    position = {m: i for i, m in enumerate(basis)}
    images = {g: [canonical_image(m, g) for m in basis] for g in GROUP}
    needed = {m for cols in images.values() for m, _ in cols}
    coordinates = {}
    scale = 1
    filtered_counts = {0: 0, 2: 0, 4: 0}
    with gzip.open(directory / "reductions.jsonl.gz", "rt") as stream:
        for line in stream:
            record = json.loads(line)
            den = sum(c for _, c in record["denominator"])
            assert den, "A catalog denominator vanishes at equal mass"
            mon = freeze(record["input"])
            derivative_order = reduction.physical_degree(mon)
            filtered_counts[derivative_order] += 1
            if derivative_order < 4:
                for term, coeff in record["numerator"]:
                    if sum(c for _, c in coeff):
                        assert reduction.physical_degree(freeze(term)) <= derivative_order
            if mon in needed:
                col = {position[freeze(term)]: Fraction(sum(c for _, c in coeff), den)
                       for term, coeff in record["numerator"]}
                coordinates[mon] = col
                scale = lcm(scale, *(v.denominator for v in col.values()))
    assert coordinates.keys() == needed
    assert filtered_counts == {0: 9, 2: 1032, 4: 38904}
    actions = {}
    for g, cols in images.items():
        matrix = np.zeros((len(basis), len(basis)), dtype=np.int64)
        for j, (mon, sign) in enumerate(cols):
            for i, value in coordinates[mon].items():
                matrix[i, j] = sign * int(scale * value)
        actions[g] = matrix
    bound = max(int(abs(a).max()) for a in actions.values())
    assert 24 * max(bound,scale)**2 * len(basis) < 2**63
    assert np.array_equal(actions[LEGS], scale*np.eye(len(basis),dtype=np.int64))
    for g in GROUP:
        for s in SWAPS:
            assert np.array_equal(actions[s] @ actions[g], scale * actions[compose(s,g)])
    return actions, scale


def on_shell_rank(basis, actions, scale):
    prime = physical.PRIME
    p, q = np.eye(2, dtype=np.int64), np.diag([2, pow(2, -1, prime)])
    momenta = np.array([p, q, -p, -q]) % prime
    rng = random.Random(310201)
    rank, ranks = physical.Rank(), []
    for _ in range(20):
        for _ in range(8):
            momenta = physical.move_pair(momenta, rng)
        assert all(physical.det(m) == 1 for m in momenta)
        assert not np.any(momenta.sum(axis=0) % prime)
        block = physical.block(basis, momenta, [1]*4)
        for s in SWAPS:
            direct = physical.block([raw_image(m,s) for m in basis], momenta, [1]*4)
            assert not np.any((block @ actions[s] - scale*direct) % prime)
        ranks.append(rank.add(block))
        if ranks[-1] == len(basis):
            return ranks
    raise ValueError(f"Equal-mass independence unconfirmed: {ranks}")


def tableau_rows(shape, entries):
    start, rows = 0, []
    for length in shape:
        rows.append(entries[start:start+length])
        start += length
    return rows


def preserves(blocks, perm):
    return all(set(block) == {perm[i-1] for i in block} for block in blocks)


def parity(g):
    return (-1)**sum(x>y for i,x in enumerate(g) for y in g[i+1:])


def young_basis(basis, actions, scale):
    grades = np.array(list(map(reduction.physical_degree, basis)))
    for matrix in actions.values():
        assert not np.any(matrix[grades[:,None] > grades[None,:]]), "Derivative filtration is not preserved"
    traces = {}
    for d in (0,2,4):
        traces[d] = []
        for g in CLASSES:
            t = int(actions[g].diagonal()[grades == d].sum())
            assert t % scale == 0
            traces[d].append(t//scale)
    full_rank, copies, counts = physical.Rank(), [], {}
    for shape, chi in CHARACTERS.items():
        rows = tableau_rows(shape, LEGS)
        cols = [tuple(row[j] for row in rows if len(row)>j) for j in range(shape[0])]
        row_group = [r for r in GROUP if preserves(rows,r)]
        col_group = [c for c in GROUP if preserves(cols,c)]
        young = sum(parity(c)*actions[compose(c,r)] for c in col_group for r in row_group)
        standard = [g for g in GROUP if all(list(compose(g,block))==sorted(compose(g,block))
                                             for block in rows+cols)]
        assert len(standard) == chi[0]
        seeds = physical.Rank()
        for d in (0,2,4):
            multiplicity, remainder = divmod(sum(n*t*c for n,t,c in zip(CLASS_SIZES,traces[d],chi)),24)
            assert remainder==0 and multiplicity>=0
            counts.setdefault(d,[]).append(multiplicity)
            found = 0
            for j in np.flatnonzero(grades==d):
                column = young[:,j]
                before = len(seeds.pivots)
                if seeds.add([column]) == before:
                    continue
                vectors = []
                for g in standard:
                    vector = actions[g] @ column
                    common = gcd(*map(int,vector))
                    vector //= common
                    before_full = len(full_rank.pivots)
                    assert full_rank.add([vector]) == before_full+1
                    vectors.append({"tableau":tableau_rows(shape,g),
                                    "coordinates":[[int(i)+1,int(vector[i])] for i in np.flatnonzero(vector)]})
                copies.append({"shape":shape,"new_at_derivative_order":d,
                               "seed_basis_index":int(j)+1,"vectors":vectors})
                found += 1
            assert found == multiplicity,(shape,d,found,multiplicity)
    assert len(full_rank.pivots)==len(basis)
    return counts,traces,copies


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,default=reduction.SUPPLEMENT)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    reduction.latest.minimal.c.base.old.configure(4,16)
    basis=list(map(reduction.bp.freeze,json.loads((args.directory/"basis.json").read_text())))
    actions,scale=action_matrices(basis,args.directory)
    ranks=on_shell_rank(basis,actions,scale)
    counts,traces,copies=young_basis(basis,actions,scale)
    data={"mass_units":"m1=m2=m3=m4=1; indices are one-based positions in basis.json",
          "basis_sha256":hashlib.sha256((args.directory/"basis.json").read_bytes()).hexdigest(),
          "construction":"column antisymmetrizer times row symmetrizer, followed by tableau relabeling; each column divided by its positive integer content",
          "class_order":["1","(12)","(12)(34)","(123)","(1234)"],"characters_by_new_derivative_order":traces,
          "shape_order":list(CHARACTERS),"multiplicities_by_new_derivative_order":counts,
          "equal_mass_modular_rank_by_point":ranks,"rank_prime":physical.PRIME,"multiplets":copies}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf8")
    print(json.dumps({k:v for k,v in data.items() if k!="multiplets"}),flush=True)


if __name__=="__main__":
    main()
