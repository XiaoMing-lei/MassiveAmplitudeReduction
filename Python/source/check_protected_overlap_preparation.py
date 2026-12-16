"""Replay fixed-overlap preparations and comparisons in a completed three-point run."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmark_prepared_overlaps import verify
from durable_route_storage import Store
from run_prepared_overlaps import DeferredExtraConstruction, DeferredMinimalConstruction, OpenIndexConstruction, RetainedRuleConstruction, b, minimal, p, other_rules


def check_return_to_protected_head(catalog):
    """Exercise the two leading terms of old route 301 without polarizing rule 22."""
    from benchmark_prepared_overlaps import load
    engine = load(catalog)
    reducer = other_rules(engine.parents, 3, catalog['summary']['degree'], (22, 1))
    h = ((1,0,(1,2),(0,)), (1,0,(2,3),(1,)), (2,0,(1,3,2),(1,0)))
    x = ((1,0,(1,2),(0,)), (1,0,(1,3),(1,)), (2,0,(2,3,2),(0,1)))
    low = ((1,0,(1,2),(0,)), (1,0,(1,2),(1,)), (1,0,(2,3),(0,)))
    assert b.mkey(x) > b.mkey(h) and b.mkey(x)[:2] == b.mkey(h)[:2]
    row = {x:b.mass(3), h:b.mass(3,sign=-1)}
    out,den,steps = reducer.reduce(row, trace=True, protected_monomial=h,
                                   minimum_order_class=b.mkey(h)[:2])
    assert len(steps) == 1 and steps[0]['input'] == x and steps[0]['source']['parent'] == 13
    assert den == b.ONE and out == {h:b.mass(3,sign=-2), low:b.mass(3,2,-1)}


def deferred_replacements(head, catalog, routes):
    """Reconstruct all four offers, including one deduplicated before storage."""
    stored = {p.encode(r['identity']): r['id'] for r in routes if r['head'] == head}
    offers = {}
    minimal.sharing.install()
    with TemporaryDirectory() as tmp:
        if catalog['summary'].get('revision') == OpenIndexConstruction.revision:
            constructor = OpenIndexConstruction
        elif catalog['summary'].get('extra_search_scope') == 'retained_generated_parent_only':
            constructor = RetainedRuleConstruction
        else:
            constructor = DeferredMinimalConstruction if catalog['summary']['minimal_only'] else DeferredExtraConstruction
        task = constructor(3, 4, Path(tmp))
        task.install_store()
        try:
            scalar = catalog['parents'][21]
            task.engine.add_parent(minimal.bp.read_row(scalar['row']), scalar['source'])
            task.window = 2
            register = task.register_route

            def record(pivot, row, source, origin):
                if pivot == head:
                    offers[source['parent']] = stored[p.encode(b.primitive(row)[0])]
                return register(pivot, row, source, origin)

            task.register_route = record
            for i, j in ((12, 1), (13, 2)):
                task.process_capped_pair((2, i, j, task.pair_stamp(i, j)))
        finally:
            task.disk_store.close()
    assert set(offers) == {1, 2, 12, 13} and offers[12] == offers[13]
    return offers


def check(directory, reference):
    catalog = json.loads((directory / 'catalog.json').read_bytes())
    result = verify(catalog, reference)
    deferred = catalog['summary'].get('defer_lower_rhs', False)
    assert catalog['summary']['particles'] == 3 and catalog['summary']['degree'] in (4, 6)
    assert not result['different_new_rows'] and not result['different_reference_rows']
    manifest = json.loads((directory / 'latest_checkpoint.json').read_bytes())
    db = Store(directory / Path(manifest['directory']).name / 'records.sqlite3', readonly=True)
    try:
        routes = list(db.collection('routes', sequence=True))
        rhs_produces_pivot = 0
        denominator_changes = 0
        additional_bracket_rows = 0
        for route in routes:
            if route['origin'].get('additional_brackets', 0):
                additional_bracket_rows += 1
            source = route['source']
            head = source['protected_overlap']
            assert head == route['head'] == max(route['identity'], key=b.mkey)
            row, denominator = source['unprepared_identity'], b.ONE
            for step in source['preparation_steps']:
                mon = step['input']
                assert mon != head and row[mon] == step['input_coefficient']
                if deferred:
                    assert b.mkey(mon)[:2] >= b.mkey(head)[:2]
                relation = step['identity']
                assert mon == max(relation, key=b.mkey)
                assert relation[mon] == step['leading_coefficient']
                row = p.subtract(row, row[mon], relation, relation[mon])
                denominator = b.pmul(denominator, relation[mon])
            assert denominator == source['preparation_denominator']
            assert b.primitive(row)[0] == route['identity']
            if any(head in step['identity'] for step in source['preparation_steps']):
                rhs_produces_pivot += 1
            if denominator != b.ONE:
                denominator_changes += 1

        # Four independently registered replacements at this same three-point H.
        head = ((1, 0, (2, 3), (1,)), (3, 0, (1, 2, 3, 1), (1, 0, 1)))
        comparisons = set()
        compared_rows = set()
        for edge in db.collection('route_edges', sequence=True):
            if edge['common_input'] != head:
                continue
            left, right = (routes[edge[k]] for k in ('left_route', 'right_route'))
            a, z = left['identity'], right['identity']
            assert p.subtract(a, a[head], z, z[head]) == edge['S_polynomial']
            comparisons.add(tuple(sorted((left['source']['parent'], right['source']['parent']))))
            compared_rows.add(frozenset((left['id'], right['id'])))
        if deferred:
            offers = deferred_replacements(head, catalog, routes)
            assert all(frozenset((offers[12], offers[pid])) in compared_rows for pid in (1, 2))
            result['deferred_replacement_for_each_parent'] = offers
        else:
            assert {(1, 12), (1, 13), (1, 2)} <= comparisons
        if catalog['summary'].get('revision') == OpenIndexConstruction.revision:
            # The historical witness came from the removed polarized branch.
            # Test the same signed coefficient change explicitly on this reducer.
            check_return_to_protected_head(catalog)
            result['protected_coefficient_return_replayed'] = True
        else:
            assert rhs_produces_pivot
        if catalog['summary'].get('lm_contractions') != 'opposite_chirality_only':
            assert denominator_changes
        # The minimal opposite-chirality run can have unit preparation
        # denominators throughout. Each recorded denominator is checked above.
        result.update(protected_rows_replayed=len(routes), rows_with_additional_brackets=additional_bracket_rows,
                      rhs_produces_protected_H=rhs_produces_pivot,
                      preparations_with_changed_denominator=denominator_changes,
                      third_replacement_comparisons=sorted(comparisons))
        return result
    finally:
        db.connection.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('reference', type=Path)
    args = parser.parse_args()
    report = check(args.directory, args.reference)
    (args.directory / 'protected_rhs_audit.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report))
