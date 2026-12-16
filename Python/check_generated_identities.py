"""Check the generic identities in Catalogs/generated_identities.pdf at n=3,...,6.

Use the supplied symbolic arithmetic and the saved catalog convention only for
comparison. No orientation or subsequent reduction is part of a family label.
Run with Python check_generated_identities.py from this directory.
"""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CAT = HERE.parent / "Catalogs"
sys.path.insert(0, str(HERE / "source"))
import benchmark_prepared_overlaps as audit

b, bp, p = audit.b, audit.bp, audit.p


def chain(i, j, angle):
    return b.normalize_unit(0, (i, j), (angle,))


def total(*rows):
    out = {}
    for row in rows:
        for m, c in row.items():
            b.add_term(out, m, c)
    return out


def times(*rows):
    out = {(): b.ONE}
    for row in rows:
        tmp = {}
        for m, c in out.items():
            for h, d in row.items():
                b.add_term(tmp, b.mono(m + h), b.pmul(c, d))
        out = tmp
    return out


def minus(row):
    return {m: {e: -a for e, a in c.items()} for m, c in row.items()}


def mass(i, power=1):
    return {(): b.mass(i, power)}


def insertion(i, labels, j, angle):
    return total(*(b.normalize_unit(0, (i, k, j), (angle, 1-angle)) for k in labels))


def scalar(n):
    # A stored closed two-bracket unit is minus the physical trace.
    return total(mass(1, 2), *(minus(mass(i, 2)) for i in range(2, n+1)),
                 *(b.normalize_unit(1, (i, j), (0, 1))
                   for i, j in combinations(range(2, n+1), 2)))


def cubic(n, j, sign):
    ch = int(sign == "+")
    A, B = chain(1, 2, ch), chain(1, 2, 1-ch)
    K = range(3, n+1)
    Y = total(times(mass(1), A), times(mass(2), B))
    return total(times(chain(2, j, ch), insertion(1, K, 1, 1-ch)),
                 times(A, insertion(1, K, j, 1-ch)),
                 minus(times(Y, chain(1, j, ch))))


def FD(n, a, z, t=None, j=None):
    """Use z for the family index b, since b is the arithmetic module."""
    def ab(i, k):
        return chain(i, k, 1)

    def sb(i, k):
        return chain(i, k, 0)

    def Q(i):
        return [k for k in range(3, n+1) if k != i]

    A, B = ab(1, 2), sb(1, 2)
    X = total(times(mass(2), A), times(mass(1), B))
    Y = total(times(mass(1), A), times(mass(2), B))
    W = total(times(X, sb(1, a), ab(2, z)), times(Y, ab(1, z), sb(2, a)),
              times(mass(z), A, sb(1, a), sb(2, z)), times(mass(a), B, ab(1, z), ab(2, a)))
    tail = total(times(B, ab(1, z), insertion(2, Q(a), a, 1)), minus(W))
    if t is None:
        return total(times(A, sb(1, a), insertion(2, Q(z), z, 0)), tail)
    # Schouten on the two angle spinors in the first term gives D.
    two = total(times(insertion(2, Q(z), t, 0), ab(z, j)),
                times(insertion(2, Q(z), j, 0), ab(t, z)))
    return total(times(A, sb(1, a), two), times(ab(t, j), tail))


def primitive_key(row):
    if not row:
        raise ValueError("Unexpected vanishing comparison row")
    return p.encode(b.primitive(row)[0])


def check(n):
    path = CAT / ("n6_indexed.json" if n == 6 else f"n{n}_d{2*n}.json")
    parents = [r for r in json.loads(path.read_bytes())["parents"] if r["active"]]
    originals = [r for r in parents if r["raw"] is not None]
    saved = [dict(r, degree=max(sum(u[0] for u in mon) for mon,_ in r["row"]))
             for r in parents if r["raw"] is None]
    config = dict(particles=n, degree=2*n, unique_momentum_lm=True)

    def load(extra):
        return audit.load(dict(summary=config, parents=originals + extra, descendants=[]))

    basic = load([])
    expected = {(f, tuple(labels)): raw for f, labels, raw in bp.originals(n)}
    assert len(expected) == len(originals)
    for r in originals:
        assert bp.freeze(r["raw"]) == expected.pop((r["family"], tuple(r["labels"])))
    assert not expected
    targets = {primitive_key(bp.read_row(r["row"])): r["id"] for r in saved}
    assert len(targets) == len(saved)
    hits = {}

    def match(tag, row, engine=None):
        if engine is not None:
            row, _, _ = engine.reduce(row)
        pid = targets[primitive_key(row)]
        assert pid not in hits, (n, pid, tag)
        hits[pid] = tag

    match(["scalar"], scalar(n))
    for j, sign in product(range(4, n+1), ("+", "-")):
        match(["C", j, sign], cubic(n, j, sign), basic)
    for a, z in product(range(3, n+1), repeat=2):
        match(["F", a, z], FD(n, a, z), basic)
    # Only lower degrees are used to compare the expanded D identities.
    lower = load([dict(id=r["id"], family="S-polynomial", raw=None, labels=None,
                       active=True, revision=0, row=r["row"], source=r["source"])
                  for r in saved if r["degree"] < 5])
    for a, t, j in product(range(3, n+1), (1, 2), range(5, n+1)):
        match(["D", a, t, j], FD(n, a, 3, t, j), lower)
    assert set(hits) == set(targets.values())
    counts = Counter(r["family"] for r in originals)
    counts.update(tag[0] for tag in hits.values())
    print(f"n={n}: {len(originals)} original + {len(hits)} generated", dict(counts))
    return {"counts": dict(counts), "generated": {f"P{i}": hits[i] for i in sorted(hits)}}


def main():
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("--out", type=Path, help="Optional path for the checked family index")
    args = opt.parse_args()
    if not __debug__:
        raise RuntimeError("This verification requires Python assertions.")
    result = {str(n): check(n) for n in range(3, 7)}
    assert [sum(r["counts"].values()) for r in result.values()] == [23, 61, 135, 255]
    index = CAT / "generated_identity_index.json"
    if index.exists():
        assert json.loads(index.read_bytes()) == result
    if args.out:
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print("All 406 original records and 68 generated symmetric projections checked.")


if __name__ == "__main__":
    main()
