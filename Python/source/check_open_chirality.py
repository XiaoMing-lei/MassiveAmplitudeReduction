"""Check the saved indexed identities, their reductions, and the leg-1 determinant in rule 55."""
import argparse
import json
from collections import Counter
from pathlib import Path

import benchmark_prepared_overlaps as bench
from indexed_derivation import symmetric_row
from open_tensor import OpenTensor


def key(record):
    return bench.p.encode(bench.b.primitive(bench.bp.read_row(record['row']))[0])


def check_rule55(engine):
    b = bench.b
    tensor, factor, denominator = engine.indexed_parent_numerator(55)
    assert not factor and denominator == 1 and tensor.legs == (1, 1, 2, 4)
    lm = max(engine.parents[55]['row'], key=b.mkey)
    projections = [symmetric_row(OpenTensor(tensor.legs, [term])) for term in tensor.terms]
    leading = next(i for i, row in enumerate(projections) if lm in row)
    diagonal, = (i for i, row in enumerate(projections) if not row)
    square13 = OpenTensor.from_graph(((1, 3), ((0, 1, 0),), ()))
    product = tensor.tensor_product(square13)
    contracted = product.contract_at_lm(leading, [(1, 4)])
    mon = b.mono([b.order.chain((2, 4), (1,)), b.order.chain((1, 3), (0,))])
    det_term = OpenTensor(contracted.legs, [contracted.terms[diagonal]])
    assert symmetric_row(det_term) == {mon: b.mass(1, 2)}
    assert not engine.reduce(contracted)[()][0]
    omitted = OpenTensor(contracted.legs, [term for i, term in enumerate(contracted.terms) if i != diagonal])
    remainder, den, _ = engine.reduce(omitted)[()]
    assert remainder == {mon: b.pmul(den, b.mass(1, 2, -1))}
    try:
        product.contract_at_lm(leading, [(0, 4)])
    except ValueError as exc:
        assert 'opposite chiralities' in str(exc)
    else:
        raise AssertionError('A square-square connection on the selected LM was accepted')


def check_rule61(data, archived):
    """Replay the old four-point ambiguity with only the parents available at insertion."""
    proof = archived['source']
    left, right = (proof[side + '_source'] for side in ('left', 'right'))
    assert [left['parent'], right['parent']] == [56, 55]
    frames = bench.construction.OpenIndexConstruction.overlap_frames(
        bench.bp.freeze(left['pattern']), bench.bp.freeze(right['pattern']))
    retained = [(shared, len(graph[1]), len(extra)) for graph, shared, _, _, extra, _ in frames]
    assert retained and set(retained) == {(2, 4, 0)}, retained

    parents = [record for record in data['parents'] if record['id'] <= 57]
    assert [record['id'] for record in parents] == list(range(58))
    cold = dict(summary=data['summary'], parents=parents)
    replays = {}
    for key, serialized in [('original_S', proof['primitive_S_polynomial']), ('old_rule', archived['row'])]:
        engine = bench.load(cold)
        remainder, _, steps = engine.reduce(bench.bp.read_row(serialized), trace=True)
        route = [step['source']['parent'] for step in steps]
        assert not remainder and route[0] == 57, (key, route, remainder)
        assert steps[0]['source'].get('pattern_term') == -1, steps[0]['source']
        replays[key] = route
    return dict(shared_brackets=2, common_degree=4, extra_contractions=0,
                parents_loaded=list(range(58)), cached_applications_loaded=0, reductions=replays)


def check(directory, reference):
    data = json.loads((directory/'catalog.json').read_bytes())
    s = data['summary']
    finished = json.loads((directory/'progress.json').read_bytes())
    assert s['status'] == 'completed_capped_parent_queue'
    engine = bench.load(data)
    old = json.loads(reference.read_bytes())
    ours = {key(r) for r in data['parents']}
    archived = {key(r): r for r in old['parents']}
    report = dict(particles=s['particles'], retained_bound=s['degree'], common_bound=s['common_input_degree_cap'],
                  active_parents=len(data['parents']), elapsed_seconds=finished['seconds'],
                  archived_only=len(archived.keys()-ours), current_only=len(ours-archived.keys()))
    recovered = {}
    for polynomial in archived.keys()-ours:
        rec = archived[polynomial]
        residual, _, steps = engine.reduce(bench.bp.read_row(rec['row']), trace=True)
        assert not residual, f"Archived identity {rec['id']} has a nonzero remainder"
        recovered[rec['id']] = [step['source']['parent'] for step in steps]
    report['archived_only_reductions'] = recovered
    degrees = Counter()
    counts = {}
    for rec in data['parents']:
        if rec['raw'] is not None:
            continue
        row = bench.bp.read_row(rec['row'])
        degrees[max(map(bench.p.degree, row))] += 1
        tensor, factor, den = engine.indexed_parent_numerator(rec['id'])
        expected = bench.bp.poly_scale(bench.p.multiply(row, factor), {bench.b.ZERO: den})
        assert symmetric_row(tensor) == expected
        components = engine.reduce(tensor)
        failed = [pairs for pairs, (out, _, _) in components.items() if out]
        assert not failed, (rec['id'], failed)
        counts[rec['id']] = len(components)
    if s['particles'] == 4:
        check_rule55(engine)
        if s.get('equal_degree_context_matching') and 61 in recovered:
            report['cold_rule61_replay'] = check_rule61(data, next(
                record for record in old['parents'] if record['id'] == 61))
    report.update(ordered_projections=counts, generated_by_degree=degrees)
    report.update(bench.verify(data, None))
    (directory/'indexed_audit.json').write_text(json.dumps(report, indent=2), encoding='utf8')
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('reference', type=Path)
    print(check(**vars(parser.parse_args())))
