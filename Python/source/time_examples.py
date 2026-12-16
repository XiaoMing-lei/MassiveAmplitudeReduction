"""Time the three example reductions from fresh processes."""
import argparse
import hashlib
import json
import platform
import statistics
import subprocess
import sys
from pathlib import Path
from time import perf_counter

SUPPLEMENT = Path(__file__).resolve().parents[2]
CASES = ("A1", "A2", "A3")


def measure(name):
    from run_minimal_contextual_reduced import ReducedContextualReducer, minimal, p

    examples = SUPPLEMENT / "examples"
    ref = next(e for e in json.loads((examples / "reference.json").read_bytes())
               if e["name"] == name)
    inputs = json.loads((examples / f"{name}.json").read_bytes())
    assert inputs == ref["input"]
    catalog = SUPPLEMENT / "Catalogs" / {4: "n4_d8.json", 5: "n5_d10.json"}[ref['particles']]
    start = perf_counter()
    raw = catalog.read_bytes()
    data = json.loads(raw)
    engine = minimal.c.base.load_strict({"summary": data["summary"], "parents": data["parents"]})
    engine.__class__ = ReducedContextualReducer
    load = perf_counter() - start
    for entries in engine.cache.values():
        for identity, source in entries:
            assert identity == engine.parents[source["parent"]]["row"]
    row = minimal.bp.read_row(inputs)
    results = []
    for _ in range(2):
        start = perf_counter()
        numer, denom, steps = engine.reduce(row, trace=True)
        results.append((perf_counter() - start, numer, denom, len(steps)))
    start = perf_counter()
    reference = minimal.bp.read_row(ref["output"])
    reference_den = {tuple(e): c for e, c in ref["denominator"]}
    for _, numer, denom, _ in results:
        assert not p.subtract(numer, denom, reference, reference_den)
    validate = perf_counter() - start
    return dict(load_s=load, first_s=results[0][0], repeat_s=results[1][0],
                validation_s=validate, terms=len(results[0][1]), first_steps=results[0][3],
                repeat_steps=results[1][3], catalog_sha256=hashlib.sha256(raw).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, help="Time one pair of queries in this process")
    args = parser.parse_args()
    if args.case:
        print(json.dumps(measure(args.case)))
        return
    samples = {name: [] for name in CASES}
    for _ in range(5):
        for name in CASES:
            output = subprocess.check_output([sys.executable, "-B", __file__, "--case", name])
            samples[name].append(json.loads(output))
    medians = {name: {field: statistics.median(s[field] for s in rows)
                      for field in ("load_s", "first_s", "repeat_s", "validation_s")}
               for name, rows in samples.items()}
    print(json.dumps(dict(python=platform.python_version(), platform=platform.platform(),
                          processor=platform.processor(), repetitions=5, samples=samples,
                          medians=medians), indent=2))


if __name__ == "__main__":
    main()
