"""Replay the exact archived v1 examples with the current Python reducer.

Run from a git checkout with the history of the original release. Only JSON
data are read from the old commit. No old source is checked out or executed.
"""
import gzip
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "Python" / "source"))
from reduce_amplitude import ReducedContextualReducer, minimal

V1 = "ffe702ccb769a875414f65ea2374c0a1775fa7b1"
V1_MAP = "9388fad7883c26f3cc8b92445fb8299be16aabfe7d38f57a009aee460a2bf369"
CATALOGS = {3: ("n3_d4", "n3_d6"), 4: ("n4_d6", "n4_d8"), 5: ("n5_d6", "n5_d10")}


def old_examples(n):
    path = f"Mathematica/sample_data_n{n}/PreparedApplications.json"
    data = subprocess.check_output(["git", "show", f"{V1}:{path}"], cwd=ROOT)
    return json.loads(data)["examples"]


def times_sign(row, sign):
    return {mon: {powers: sign * c for powers, c in coeff.items()}
            for mon, coeff in row.items()}


def normalized(row):
    # Some archived inputs are raw traces with repeated particle labels.
    # The reducer takes canonical chains and traces, as in Eq. (8).
    b = minimal.b
    out = {}
    for mon, coeff in row.items():
        terms = {(): coeff}
        for _, kind, labels, colors in mon:
            acc = {}
            for block, scale in b.normalize_unit(kind, labels, colors).items():
                for prefix, value in terms.items():
                    b.add_term(acc, b.mono(prefix + block), b.pmul(value, scale))
            terms = acc
        for term, value in terms.items():
            b.add_term(out, term, value)
    return out


def map_fingerprint(basis, records):
    """Hash the ordered basis, ordered inputs and exact sparse coordinates."""
    import hashlib
    digest = hashlib.sha256()

    def line(item):
        digest.update(json.dumps(item, separators=(",", ":")).encode("ascii") + b"\n")

    def key(monomial):
        return tuple((d, kind, tuple(legs), tuple(colors)) for d, kind, legs, colors in monomial)

    index = {key(m): i for i, m in enumerate(basis, start=1)}
    assert len(index) == len(basis) == 201
    line(basis)
    columns = terms = 0
    for item in records:
        [(powers, sign)] = item["denominator"]
        assert powers == [0, 0, 0, 0] and sign in (-1, 1)
        row = sorted((index[key(m)], sorted((e, sign * c) for e, c in poly))
                     for m, poly in item["numerator"])
        assert len({j for j, _ in row}) == len(row)
        line([item["input"], row])
        columns += 1
        terms += len(row)
    assert (columns, terms) == (39945, 1937892)
    return digest.hexdigest()


def check_catalog(n, old, new):
    """Test physical polynomial rows. This does not test arbitrary embeddings."""
    path = f"Catalogs/{old}.json"
    data = json.loads(subprocess.check_output(["git", "show", f"{V1}:{path}"], cwd=ROOT))
    catalog = json.loads((ROOT / "Catalogs" / (new + ".json")).read_bytes())
    engine = minimal.c.base.load_strict(catalog)
    engine.__class__ = ReducedContextualReducer
    count = 0
    for parent in data["parents"]:
        if parent["family"] != "S-polynomial":
            continue
        row = normalized(minimal.bp.read_row(parent["row"]))
        out, den, _ = engine.reduce(row, trace=True)
        assert den and not out, (n, parent["id"])
        count += 1
    assert count == {3: 6, 4: 125, 5: 962}[n]
    print(n, "legs, v1 generated relations reducing to zero:", count, flush=True)


def check_examples(n, new):
    """Compare polynomials for identical stored inputs in both versions."""
    catalog = json.loads((ROOT / "Catalogs" / (new + ".json")).read_bytes())
    engine = minimal.c.base.load_strict(catalog)
    engine.__class__ = ReducedContextualReducer
    archived = old_examples(n)
    unit = (0,) * n
    for entry in archived:
        row = normalized(minimal.bp.read_row(entry["input"]))
        expected = minimal.bp.read_row(entry["output"])
        assert entry["denominator"] == [[[0] * n, 1]]
        out, den, _ = engine.reduce(row, trace=True)
        assert den in ({unit: 1}, {unit: -1})
        assert times_sign(out, den[unit]) == expected, entry["name"]
    assert len(archived) == {4: 1110, 5: 1}[n]
    print(n, "legs, matching archived examples:", len(archived), flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    basis = json.loads((ROOT / "FourVector/basis.json").read_bytes())
    with gzip.open(ROOT / "FourVector/reductions.jsonl.gz", "rb") as stream:
        digest = map_fingerprint(basis, (json.loads(line) for line in stream))
    assert digest == V1_MAP, digest
    print("Four-vector map matches the v1 fingerprint:", digest, flush=True)
    if sys.argv[1:] == ["--map-only"]:
        return
    if sys.argv[1:]:
        raise SystemExit("Usage: python Python/compare_arxiv_v1.py [--map-only]")
    for n, (old, new) in CATALOGS.items():
        check_catalog(n, old, new)
        if n in (4, 5):
            check_examples(n, new)


if __name__ == "__main__":
    main()
