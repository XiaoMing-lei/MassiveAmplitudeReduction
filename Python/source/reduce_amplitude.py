"""Reduce a serialized bracket polynomial with a supplied parent catalog."""
import argparse
import json
from pathlib import Path
from run_minimal_contextual_reduced import ReducedContextualReducer, minimal


def reduce_amplitude(catalog, polynomial):
    engine = minimal.c.base.load_strict(catalog)
    engine.__class__ = ReducedContextualReducer
    row = minimal.bp.read_row(polynomial)
    reduced, denominator, steps = engine.reduce(row, trace=True)
    # Use a positive unit denominator for the displayed polynomial.
    if len(denominator) == 1:
        powers, factor = next(iter(denominator.items()))
        if not any(powers) and factor == -1:
            reduced = {m: {e: -c for e, c in poly.items()} for m, poly in reduced.items()}
            denominator = {powers: 1}
    return minimal.bp.serial(dict(numerator=reduced, denominator=denominator,
                                  applications=len(steps)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    print(json.dumps(reduce_amplitude(json.loads(args.catalog.read_bytes()),
                                      json.loads(args.input.read_bytes()))))
