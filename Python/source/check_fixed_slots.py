"""Replay stored parent derivations with fixed external slots and test the result.

The source can be a compact historical catalog or a fresh constructor archive.
Changing the indexed presentation does not recompute the original search timings.
"""
import argparse
import json
from pathlib import Path
from unittest.mock import patch

import benchmark_prepared_overlaps as bench
import indexed_derivation as lift
from strict_stages import leading_patterns

b, bp = bench.b, bench.bp


def compact(path):
    # The large archives put a separate descendant cache after the parent list.
    # Read the leading arrays only. A compact catalog may put the summary last.
    with path.open('rb') as stream:
        data = bytearray()
        while piece := stream.read(1024 * 1024):
            data.extend(piece)
            split = data.find(b',"descendants":')
            if split != -1:
                data = data[:split] + b'}'
                break
    raw = json.loads(data)
    if raw.get('interreduction_applications') or any(r.get('updates') for r in raw['parents']):
        raise ValueError('Replay the revision history for catalogs with updates')
    return dict(summary=raw['summary'], parents=raw['parents'], interreduction_applications=[])


def check_five(parents):
    """The 123 x [angle 25] versus S^a_2345 overlap, then S^a_2355."""
    left, final = parents[123], parents[134]
    proof = final['source']
    assert [proof[s+'_source']['parent'] for s in ('left','right')] == [123,60]
    assert [step['source']['parent'] for step in proof['reduction_steps']] == [61]
    raw = lift.application(left, proof['left_source'])
    assert len(raw.terms) == 22
    mon = bp.freeze(proof['common_input'])
    assert sum(tuple(u for u,_,_ in m) == mon for m in raw.named_row()) == 1
    tensor = lift.unpack(final['indexed_primitive'])
    assert all(tuple(u for u,_,_ in m) != mon for m in tensor.named_row())
    # In the stored leading graph, legs 2 at ports 1 and 6 join into p_2.
    ((index,pattern),) = tuple(leading_patterns(final))
    assert index == 0 and pattern[0] == (1,2,1,4,3,5,2,4,4,2)
    g = (*pattern[:2], pattern[2]+((1,6),))
    t = lift.indexed_image(final,pattern,g,range(5),dict(enumerate(range(10))),ordered_output=True)
    assert t.named_row() == lift.reorder(tensor.contract(1,6), (0,1,2,5,4,3)).named_row()
    h, = b.normalize_graph(*g)
    y = b.mono(((1,0,(1,4),(0,)),(1,0,(2,5),(1,)),(3,0,(1,2,4,3),(1,0,1))))
    assert b.mkey(y)[:2] > b.mkey(h)[:2]
    shapes = [tuple(u for u,_,_ in m if u[1]!=2) for m in t.named_row()]
    assert h in shapes and y not in shapes and max(shapes,key=b.mkey)==h
    return dict(parent123_terms=len(raw.terms), parent134_terms=len(tensor.terms),
                named_terms=len(tensor.named_row()), contracted_terms=len(shapes),
                target_leads=True, higher_Y_absent=True)


def replay(data):
    n = data['summary']['particles']
    if n > 4:
        import n_point_mass_arithmetic
        n_point_mass_arithmetic.install()
    bench.construction.minimal.c.base.old.configure(n, 2*(data['summary'].get('degree') or 10))
    parents = {}
    changed, epsilons, heads = [], 0, 0
    for record in data['parents']:
        pid = record['id']
        a = parents[pid] = dict(record, row=bp.read_row(record['row']), raw=bp.freeze(record['raw']))
        if a['raw'] is not None:
            continue
        old = record['indexed_primitive']
        num, prim = lift.indexed_record(parents,a,fixed=True)
        tensor = lift.unpack(prim)
        if tensor.named_row() != lift.unpack(old).named_row() or old['denominator'] != prim['denominator']:
            if old.get('fixed_slots'):
                raise ValueError(f'Ordered replay differs for parent {pid}')
            changed.append(pid)
        assert lift.symmetric_row(tensor) == bp.poly_scale(a['row'],{b.ZERO:prim['denominator']})
        assert prim['named_heads'] == lift.named_heads(tensor)
        heads += len(prim['named_heads'])
        epsilons += sum(any(u[1]==2 for u,_,_ in m) for m in tensor.named_row())
        for dest in (a,record):
            dest.update(indexed_numerator=num,indexed_primitive=prim)
    report = dict(particles=n, generated=sum(r['raw'] is None for r in parents.values()),
                  changed_open_parents=changed, named_heads=heads, terms_with_free_epsilon=epsilons)
    if n == 5 and 134 in parents and parents[134].get('source',{}).get('left_source',{}).get('parent') == 123:
        report['five_point_replay'] = check_five(parents)
    data['summary'].update(indexed_replay='fixed_slots', generated_parent_representation=
                           'Fixed indexed derivations and component lookup rows')
    return report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('catalog',type=Path)
    cli.add_argument('--output',type=Path,help='Write a new, compact parent file')
    args = cli.parse_args()
    data = compact(args.catalog)
    with patch.object(lift,'polarized_application',side_effect=AssertionError('polarized lift')):
        report = replay(data)
        # Unbounded archives use null for the search cap. The arithmetic
        # loader still needs a finite order-table size for this replay.
        header = dict(data['summary'])
        header['degree'] = header.get('degree') or 10
        engine = bench.load(dict(data, summary=header))
        for rec in engine.parents:
            if rec.get('active') and rec['raw'] is None:
                assert lift.fixed_slots(rec)
                patterns = list(engine.parent_patterns(rec))
                assert patterns and all(index < 0 for index,_ in patterns)
        if report['particles']==4:
            from check_open_chirality import check_rule55
            check_rule55(engine)
            report['epsilon_test_passed'] = True
    if args.output:
        with args.output.open('x',encoding='utf8') as stream:
            json.dump(data,stream,separators=(',',':'))
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
