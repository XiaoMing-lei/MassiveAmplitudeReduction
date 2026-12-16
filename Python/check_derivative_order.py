"""Verify the mass grading of the four-vector map and, with --steps, its replacements."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import argparse
import gzip
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'Python/source'))
import benchmark_minimal_v4_basis as red
from compare_generic_mass_sampling import profile

def check_catalog():
    """Check the input to the constant-pivot argument before physical projection."""
    parents = red.read(ROOT/'Catalogs/n4_d8.json')['parents']
    counts = Counter()
    for p in parents:
        assert p['active']
        if p['raw'] is not None:
            assert p['family'] in ('M','S') and p['raw']
            assert all(isinstance(t[0],int) and len(t[2]) == 2 for t in p['raw'])
            counts['original'] += 1
            continue
        top = max(sum(u[0] for u in mon) for mon, _ in p['row'])
        for mon, poly in p['row']:
            assert all(min(e) >= 0 and sum(e)+sum(u[0] for u in mon) == top
                       for e,c in poly if c)
        indexed = p['indexed_primitive']
        assert isinstance(indexed['denominator'],int) and indexed['denominator']
        assert max(len(g[1]) for g,_,_ in indexed['terms']) == top
        for g,_,poly in indexed['terms']:
            assert all(min(e) >= 0 and sum(e)+len(g[1]) == top for e,c in poly if c)
        counts['generated'] += 1
    assert counts == {'original':54,'generated':7}
    return dict(counts)

@lru_cache(None)
def degree(mon):
    d, bits = profile(mon)
    return d, d-sum(bits), bits


def compare(source, target, polynomial, counts):
    d, D, mix = degree(source)
    t, T, other = degree(target)
    counts['terms'] += 1
    if T > D:
        raise ValueError(('increased derivative order',source,target))
    if t < d and T == D:
        counts['lower_d_same_D'] += 1
    for powers, coefficient in polynomial.items():
        assert coefficient and len(powers) == 4 and min(powers) >= 0
        assert sum(powers) == d-t
        assert all((e & 1) == (a ^ b) for e,a,b in zip(powers,mix,other))


def engine(data):
    reducer = red.latest.minimal.c.base.load_strict(data)
    reducer.__class__ = red.latest.ReducedContextualReducer
    return reducer


def check(path, count, steps):
    stats, direct = Counter(), Counter()
    red.latest.minimal.c.base.old.configure(4,16)
    if steps:
        cat = red.read(ROOT/'Catalogs/n4_d8.json')
        data = dict(summary=cat['summary'],parents=cat['parents'])
        assert len(data['parents']) == 61
    basis = set(map(red.bp.freeze,red.read(ROOT/'FourVector/basis.json')))
    with gzip.open(path,'rt',encoding='utf8') as file:
        for index,line in enumerate(file):
            row = json.loads(line)
            mon = red.bp.freeze(row['input'])
            den = {tuple(e):c for e,c in row['denominator']}
            assert len(den)==1 and den.get((0,0,0,0))
            stats['inputs'] += 1
            for child,coeff in red.bp.read_row(row['numerator']).items():
                assert child in basis
                compare(mon,child,coeff,stats)
            if steps:
                if index == 0 or (index % 250 == 0 and red.memory().get('process_rss_bytes',0)>2_000_000_000):
                    reducer = engine(data)
                options = reducer.actions(mon,first_only=True)
                if not options:
                    assert mon in basis
                    continue
                direct['inputs'] += 1
                relation, source = options[0]
                assert max(relation,key=red.b.mkey) == mon
                pivot = relation[mon]
                assert len(pivot)==1 and pivot.get((0,0,0,0))
                for child,coeff in relation.items():
                    if child!=mon:
                        compare(mon,child,coeff,direct)
    assert stats['inputs'] == count
    if steps:
        assert direct['inputs']==count-len(basis)
    return dict(map=dict(stats),steps=dict(direct) if steps else None)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Verification requires assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--steps',action='store_true',help='Replay the selected replacements on all candidates.')
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    result={'catalog':check_catalog()}
    print('Catalog grading',result['catalog'],flush=True)
    for key,path,n in [('all','reductions.jsonl.gz',39945),('optimized','optimized/coordinates.jsonl.gz',14232)]:
        result[key]=check(ROOT/'FourVector'/path,n,args.steps and key=='all')
        print(key,result[key],flush=True)
    if args.out:
        args.out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
