"""Four-vector candidate benchmark using the distributed catalog and reducer.

Run each variant in a new process and directory.  The reduced candidate set
spans all monomials via p1 = -p2-p3-p4.  No such restriction applies to the
physical permutation action.  Compute any missing images on demand.
"""
from __future__ import annotations
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from math import lcm
from pathlib import Path
import sys
from time import perf_counter as timer

import numpy as np

SUP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SUP / "Python" / "source"))
import four_vector_p_basis as pb

red = pb.reduction
freeze = red.bp.freeze
degree = red.physical_degree
CAT = SUP / "Catalogs" / "n4_d8.json"


def peak_rss():
    if sys.platform == "win32":
        try:
            import psutil
        except ImportError:
            return None
        return psutil.Process().memory_info().peak_wset
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)


def allowed(unit):
    _, trace, labels, _ = unit
    return 1 not in (labels if trace else labels[1:-1])


def candidates_no_p1():
    """Enumerate sorted products of four chains plus traces, pruning before products."""
    units = [u for u in red.b.alphabet(5) if (not u[1] or u[0] <= 4) and allowed(u)]
    profiles = [red.b.sector((u,)) for u in units]

    def visit(start, remaining, ends, mon):
        if ends == (2, 2, 2, 2) and degree(mon) <= 4:
            yield mon
        for i in range(start, len(units)):
            u = units[i]
            if u[0] > remaining:
                break
            profile = tuple(a + b for a, b in zip(ends, profiles[i]))
            # Each missing pair of free endpoints needs another open chain.
            if max(profile) <= 2 and (8 - sum(profile)) // 2 <= remaining - u[0]:
                yield from visit(i, remaining - u[0], profile, mon + (u,))

    return sorted(visit(0, 8, (0, 0, 0, 0), ()), key=red.b.mkey)


def supplement_images(images, results, rows, catalog):
    """Close the extra, permuted inputs under the original strictly decreasing rules."""
    pending = images - results.keys()
    if not pending:
        return 0, 0.0, 0.0
    start = timer()
    engine = red.latest.minimal.c.base.load_strict(dict(summary=catalog["summary"], parents=catalog["parents"]))
    engine.__class__ = red.latest.ReducedContextualReducer
    loaded = timer() - start
    start = timer()
    todo = list(pending)
    needed = set()
    extra = 0
    while todo:
        mon = todo.pop()
        if mon in needed:
            continue
        needed.add(mon)
        if mon not in rows:
            choices = engine.actions(mon, first_only=True)
            if not choices:
                raise ValueError("Additional terminal tensor outside the candidate set")
            row, source = choices[0]
            assert max(row, key=red.b.mkey) == mon
            rows[mon] = row
            extra += 1
        todo.extend(m for m in rows[mon] or () if m != mon)
    # Reuse the standard batch expansion, including known smaller dependencies.
    ordered = sorted(needed, key=red.b.mkey)
    expanded = red.expand(ordered, [rows[m] for m in ordered])
    for mon, coords in expanded.items():
        if mon in results:
            assert results[mon] == coords
        else:
            results[mon] = coords
    return extra, loaded, timer() - start


def projection(basis, signed_images, results):
    pos = {m: i for i, m in enumerate(basis)}
    columns = {}
    scale = 1
    for cols in signed_images.values():
        for mon, _ in cols:
            if mon in columns:
                continue
            numer, denom = results[mon]
            den = sum(denom.values())
            if not den:
                raise ValueError("Singular equal-mass specialization")
            column = {pos[m]: Fraction(sum(p.values()), den) for m, p in numer.items()}
            columns[mon] = column
            scale = lcm(scale, *(c.denominator for c in column.values()))
    actions = {}
    for g, cols in signed_images.items():
        matrix = np.zeros((len(basis), len(basis)), dtype=np.int64)
        for j, (mon, sign) in enumerate(cols):
            for i, c in columns[mon].items():
                matrix[i, j] = sign * int(scale * c)
        actions[g] = matrix
    assert 24 * max(scale, *(int(abs(m).max()) for m in actions.values()))**2 * len(basis) < 2**63
    assert np.array_equal(actions[pb.LEGS], scale * np.eye(len(basis), dtype=np.int64))
    for g in pb.GROUP:
        for s in pb.SWAPS:
            assert np.array_equal(actions[s] @ actions[g], scale * actions[pb.compose(s, g)])
    ranks = pb.on_shell_rank(basis, actions, scale)
    counts, traces, copies = pb.young_basis(basis, actions, scale)
    return dict(multiplets=copies, multiplicities_by_new_derivative_order=counts,
                characters_by_new_derivative_order=traces, equal_mass_modular_rank_by_point=ranks)


def verify(basis, results, projection_data, inputs, full):
    """Use the archived complete map only after both bases have been obtained."""
    assert list(map(freeze, red.read(SUP / "FourVector" / "basis.json"))) == basis
    archived = red.read(SUP / "FourVector" / "p_basis.json")
    for name, value in json.loads(json.dumps(projection_data)).items():
        assert archived[name] == value, name
    expected = set()
    checked = set()
    with gzip.open(SUP / "FourVector" / "reductions.jsonl.gz", "rt") as stream:
        for line in stream:
            z = json.loads(line)
            m = freeze(z["input"])
            if full or all(map(allowed, m)):
                expected.add(m)
            if m not in results:
                continue
            n, d = results[m]
            assert not red.p.subtract(n, d, red.bp.read_row(z["numerator"]),
                                      {tuple(e): c for e, c in z["denominator"]})
            checked.add(m)
    assert expected == set(inputs) and checked == results.keys()
    return len(checked)


def run(out, full):
    out.mkdir(parents=True, exist_ok=False)
    red.latest.minimal.c.base.old.configure(4, 16)
    catalog = red.read(CAT)
    digest = hashlib.sha256(CAT.read_bytes()).hexdigest()
    assert catalog["summary"]["parents"] == 61
    start = timer()
    mons = [m for m in red.candidates(8) if degree(m) <= 4] if full else candidates_no_p1()
    assert len(set(mons)) == len(mons) and all(degree(m) <= 4 for m in mons)
    enumeration = timer() - start
    rows, loading, lookup = red.find_replacements(mons, catalog, out, digest)
    t = timer()
    results = red.expand(mons, rows)
    arithmetic = timer() - t
    basis = [m for m, row in zip(mons, rows, strict=True) if row is None]
    assert {m for n, _ in results.values() for m in n} == set(basis)
    assert all(degree(child) <= degree(m) for m in mons for child in results[m][0])
    candidate_wall = timer() - start
    report = dict(full=full, catalog_sha256=digest, candidates=len(mons),
                  by_order=Counter(map(degree, mons)), basis=len(basis),
                  basis_by_order=Counter(map(degree, basis)), enumeration_s=enumeration,
                  initialization_s=loading, lookup_s=lookup, substitution_s=arithmetic,
                  candidate_reduction_s=lookup+arithmetic, candidate_wall_s=candidate_wall)
    print(json.dumps(report), flush=True)
    t = timer()
    signed = {g: [pb.canonical_image(m, g) for m in basis] for g in pb.GROUP}
    images = {m for cols in signed.values() for m, _ in cols}
    missing = len(images - results.keys())
    extra, reload_s, extra_s = supplement_images(images, results, dict(zip(mons, rows)), catalog)
    prep = timer() - t
    t = timer()
    projected = projection(basis, signed, results)
    project_s = timer() - t
    report.update(distinct_images=len(images), missing_images=missing, extra_with_dependencies=extra,
                  image_reload_s=reload_s, extra_reduction_s=extra_s, image_preparation_s=prep,
                  projection_with_group_and_rank_checks_s=project_s, through_projection_s=timer()-start,
                  equal_mass_rank=projected["equal_mass_modular_rank_by_point"][-1],
                  peak_rss_bytes=peak_rss(),
                  sqlite_bytes=(out / "replacements.sqlite3").stat().st_size)
    red.write(out / "report.json", report)
    red.write(out / "basis.json", red.bp.serial(basis))
    red.write(out / "projection.json", projected)
    with gzip.open(out / "coordinates.jsonl.gz", "wt", compresslevel=2, encoding="utf8") as stream:
        for m, (n, d) in results.items():
            stream.write(json.dumps(red.bp.serial(dict(input=m, numerator=n, denominator=d)),
                                    separators=(",", ":")) + "\n")
    t = timer()
    report["verified_columns"] = verify(basis, results, projected, mons, full)
    report.update(validation_s=timer()-t, same_basis_and_p_basis=True,
                  storage_excluding_report_bytes=sum(f.stat().st_size for f in out.iterdir()
                                                     if f.name != "report.json"))
    red.write(out / "report.json", report)
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="New results directory")
    parser.add_argument("--full", action="store_true", help="Enumerate all momentum labels for comparison")
    args = parser.parse_args()
    run(args.out, args.full)
