"""Measure a fresh construction, then verify its parents and indexed preparations."""
import argparse
import ctypes
import json
import os
import runpy
import sys
from pathlib import Path
from time import perf_counter

import run_prepared_overlaps as construction
from benchmark_bprime import validate_certificates
from check_bprime_interreduced import replay

b, bp, p = construction.b, construction.minimal.bp, construction.p


def peak_rss():
    if os.name == 'nt':
        class Counters(ctypes.Structure):
            _fields_ = [('cb',ctypes.c_uint32),('faults',ctypes.c_uint32)] + [
                (key,ctypes.c_size_t) for key in
                ('peak','rss','max_paged','paged','max_nonpaged','nonpaged','pagefile','max_pagefile')]
        counters = Counters()
        counters.cb = ctypes.sizeof(counters)
        if not ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(-1),ctypes.byref(counters),counters.cb):
            raise ctypes.WinError()
        return counters.peak
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform=='darwin' else 1024)


def load(data):
    result = construction.minimal.c.base.load_strict(data)
    result.__class__ = construction.model.ReducedContextualReducer
    return result


def verify_retained_derivation(rec, parent):
    proof = rec['source']
    head = max(parent, key=b.mkey)
    top = {m:c for m,c in parent.items() if b.mkey(m)[:2] == b.mkey(head)[:2]}
    graph = bp.freeze(proof['contraction_graph'])
    pattern = b.graph(head)
    assert all(graph[i][:len(part)] == part for i,part in enumerate(pattern))
    image = construction.contracted_lower_row(parent, top, pattern, graph)
    assert image
    row, factor, scale = p.primitive(image)
    assert row == bp.read_row(proof['primitive_contraction'])
    assert factor == bp.freeze(proof['contraction_factor'])
    assert scale == {tuple(k):v for k,v in proof['contraction_scale']}
    reduced, den = replay(row, proof['reduction_steps'])
    assert den == {tuple(k):v for k,v in proof['denominator']}
    assert reduced == bp.poly_scale(p.multiply(bp.read_row(rec['row']),bp.freeze(proof['removed_product'])),
                                    {tuple(k):v for k,v in proof['removed_scale']})


def verify(data, reference):
    assert data['summary']['status'] == 'completed_capped_parent_queue'
    engine = load(data)
    initial = [dict(r,row=r.get('initial_row',r['row'])) for r in data['history_records']]
    checked = validate_certificates(dict(parents=[r for r in initial if
        'primitive_contraction' not in (r.get('source') or {})]))
    versions = {(r['id'],0):bp.read_row(r['row']) for r in initial}
    revisions = 0
    for event in data['journal']:
        if event['event'] == 'insert':
            continue
        pid, rev = event['parent'], event['revision']
        old = versions[pid,rev-1]
        assert old == bp.read_row(event['old_row'])
        updated = bp.read_row(event['row'])
        reduced, den = replay(old,event['reduction_steps'])
        assert den == {tuple(k):v for k,v in event['denominator']}
        assert reduced == bp.poly_scale(p.multiply(updated,bp.freeze(event['removed_product'])),
                                        {tuple(k):v for k,v in event['removed_scale']})
        versions[pid,rev] = updated
        revisions += 1
    contractions = 0
    components = 0
    for rec in initial:
        proof = rec.get('source') or {}
        if 'primitive_contraction' not in proof:
            continue
        parent = versions[proof['parent'],proof['parent_revision']]
        if proof['kind'] == 'open_epsilon_component':
            source_parent = next(r for r in initial if r['id'] == proof['parent'])
            graph = bp.freeze(proof['common_graph'])
            ports = construction.open_tensor.free_vertices(graph)
            assert ports == tuple(proof['external_slots'])
            links = tuple((ports[i], ports[j]) for i, j in proof['epsilon_pairs'])
            attached = construction.minimal.direct.attach(
                dict(source_parent, raw=bp.freeze(source_parent['raw']) if source_parent['raw'] is not None else None,
                     row=parent), bp.freeze(proof['pattern']), (*graph[:2], graph[2] + links),
                tuple(proof['selected_edges']), dict(proof['port_map']))
            primitive, factor, scale = p.primitive(attached)
            assert primitive == bp.read_row(proof['primitive_contraction'])
            assert factor == bp.freeze(proof['contraction_factor'])
            assert scale == {tuple(k): v for k, v in proof['contraction_scale']}
            reduced, den = replay(primitive, proof['reduction_steps'])
            assert den == {tuple(k): v for k, v in proof['denominator']}
            assert reduced == bp.poly_scale(
                p.multiply(bp.read_row(rec['row']), bp.freeze(proof['removed_product'])),
                {tuple(k): v for k, v in proof['removed_scale']})
            components += 1
            continue
        verify_retained_derivation(rec, parent)
        contractions += 1
    preparations = 0
    interreduced = 0
    for parent in data['parents']:
        if parent['raw'] is not None:
            continue
        row = bp.read_row(parent['row'])
        others = construction.other_rules(engine.parents,data['summary']['particles'],
                                          data['summary']['degree'],(parent['id'],))
        remainder, _, steps = others.reduce(row,trace=True)
        assert not steps and remainder == row, parent['id']
        interreduced += 1
        proof = parent['source']
        if 'primitive_contraction' in proof:
            continue
        for side in ('left','right'):
            source = proof[side+'_source']
            if 'preparation_denominator' not in source:
                continue
            pid = source['parent']
            stored = dict(engine.parents[pid],row=versions[pid,source['parent_revision']])
            raw = construction.minimal.direct.attach(stored,bp.freeze(source['pattern']),
                bp.freeze(source['common_graph']),tuple(source['selected_edges']),dict(source['port_map']),
                ordered=source.get('pattern_term', 0) < 0)
            assert raw == bp.read_row(source['unprepared_identity'])
            prepared, den = replay(raw,source['preparation_steps'])
            stored_row = bp.read_row(proof[side+'_identity'])
            assert b.primitive(prepared)[0] == b.primitive(stored_row)[0]
            assert den == {tuple(k):v for k,v in source['preparation_denominator']}
            preparations += 1
    result = dict(verified_new_parent_derivations=checked+contractions+components,verified_contraction_derivations=contractions,
                  verified_open_component_derivations=components,
                  verified_prepared_rows=preparations,
                  verified_interreduced_parents=interreduced,verified_backward_updates=revisions)
    if reference:
        other_data = json.loads(reference.read_bytes())
        assert [data['summary'][k] for k in ('particles','degree')] == [
            other_data['summary'][k] for k in ('particles','degree')]
        def originals(cat):
            return [(r['family'],r['labels'],r['raw'],r['row']) for r in cat['parents'] if r['raw'] is not None]
        assert originals(data) == originals(other_data)
        result['identical_originals'] = len(originals(data))
        def rows(cat):
            return {p.encode(b.primitive(bp.read_row(r['row']))[0]):r['id']
                    for r in cat['parents'] if r['raw'] is None}
        ours, theirs = rows(data), rows(other_data)
        result['different_new_rows'] = [ours[k] for k in ours.keys()-theirs.keys()]
        result['different_reference_rows'] = [theirs[k] for k in theirs.keys()-ours.keys()]
        def nonzero(cat, target):
            return {r['id']:len(rest) for r in cat['parents'] if r['raw'] is None
                    if (rest := target.reduce(bp.read_row(r['row']))[0])}
        result['reference_nonzero_in_new'] = nonzero(other_data,engine)
        result['new_nonzero_in_reference'] = nonzero(data,load(other_data))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--particles',type=int,required=True)
    parser.add_argument('--degree',type=int,required=True)
    parser.add_argument('--method',choices=('legacy','minimal','raw-first','protected-full-rhs','open-indices'),required=True)
    parser.add_argument('--reference',type=Path)
    args = parser.parse_args()
    script = 'run_minimal_contextual_reduced.py' if args.method=='legacy' else 'run_prepared_overlaps.py'
    sys.argv = [script,'--out',str(args.out),'--particles',str(args.particles),'--degree',str(args.degree)]
    if args.method == 'raw-first':
        sys.argv.append('--raw-first')
    if args.method == 'minimal':
        sys.argv.append('--minimal-only')
    if args.method == 'protected-full-rhs':
        sys.argv.extend(['--minimal-only', '--full-rhs'])
    if args.method == 'open-indices':
        sys.argv.append('--open-indices')
    start = perf_counter()
    runpy.run_path(str(Path(__file__).with_name(script)),run_name='__main__')
    wall = perf_counter()-start
    peak = peak_rss()
    data = json.loads((args.out/'catalog.json').read_bytes())
    status = data['summary']['status']
    result = dict(method=args.method,status=status,particles=args.particles,degree=args.degree,wall_seconds=wall,
                  construction_seconds=data['summary']['construction_compute_seconds'],peak_rss_bytes=peak,
                  archive_bytes=sum(path.stat().st_size for path in args.out.rglob('*') if path.is_file()),
                  active_parents=len(data['parents']))
    if status == 'completed_capped_parent_queue':
        result.update(verify(data,args.reference))
    (args.out/'benchmark.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print(json.dumps(result))
