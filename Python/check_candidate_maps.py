"""Verify the optimized coefficients and their partition against the complete reference map."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

from four_vector_candidates import allowed, red, degree, freeze, CAT, SUP


def records(path):
    with gzip.open(path, "rt", encoding="utf8") as stream:
        for line in stream:
            z = json.loads(line)
            yield (freeze(z["input"]), red.bp.read_row(z["numerator"]),
                   {tuple(e): c for e, c in z["denominator"]})


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(test, info):
    if not test:
        raise ValueError(info)


def verify():
    red.latest.minimal.c.base.old.configure(4, 16)
    root = SUP / "FourVector"
    opt = root / "optimized"
    part, whole = opt / "coordinates.jsonl.gz", root / "reductions.jsonl.gz"
    basis = set(map(freeze, red.read(root / "basis.json")))
    require(len(basis) == 201, "Basis size")
    report = red.read(opt / "report.json")
    require(sha(CAT) == report["catalog_sha256"], "Catalog digest")
    chosen, expected = {}, set()
    grades, original_grades = Counter(), Counter()
    for i, (m, a, b) in enumerate(records(part)):
        require(m not in chosen and b and a.keys() <= basis, "Invalid optimized column")
        if i < report["candidates"]:
            require(all(map(allowed, m)), "Unexpected internal p1")
            grades[degree(m)] += 1
        else:
            require(not all(map(allowed, m)), "Duplicated input in extra columns")
        chosen[m] = a, b
    require(grades == {0:9, 2:636, 4:12462}, "Optimized derivative counts")
    require(len(chosen) == report["verified_columns"] == 14232, "Optimized count")
    full, verified = set(), set()
    for m, a, b in records(whole):
        require(m not in full and b and a.keys() <= basis, "Invalid reference column")
        full.add(m)
        original_grades[degree(m)] += 1
        if all(map(allowed, m)):
            expected.add(m)
        if m in chosen:
            n, d = chosen[m]
            require(not red.p.subtract(n, d, a, b), f"Coefficient mismatch for {m}")
            verified.add(m)
    require(original_grades == {0:9, 2:1032, 4:38904}, "Full derivative counts")
    require(expected == set(list(chosen)[:report["candidates"]]), "Candidate set mismatch")
    require(verified == chosen.keys(), "Missing reference columns")
    require(basis <= expected, "Missing basis columns")
    return dict(full_columns=len(full), optimized_candidates=len(expected),
                comparison="Exact equality of the numerator polynomials after cross-multiplication by denominators",
                extra_columns=len(verified)-len(expected), compared=len(verified), mismatches=0,
                derivative_counts_full=original_grades, derivative_counts_optimized=grades,
                sha256={str(f.relative_to(SUP).as_posix()):sha(f) for f in
                        [CAT, whole, part, root/'basis.json', root/'p_basis.json']})


if __name__ == "__main__":
    result = verify()
    print(json.dumps(result, indent=2))
