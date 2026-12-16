"""Check independence of a superset of terminal tensors at four points."""
import argparse
from collections import defaultdict
from copy import copy
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random
import sys
from time import perf_counter

import run_prepared_overlaps as construction

b, p = construction.b, construction.p
sys.path.append(str(Path(__file__).with_name('validation_snapshot')))
import verify_v4_physical_basis as physical


def units_through(bound):
    units = set(b.alphabet(bound))
    if bound >= 6:
        for legs in product(range(1, 5), repeat=6):
            if len(set(legs))==4 and all(i!=j for i,j in zip(legs,legs[1:]+legs[:1])):
                for c in (0,1):
                    units.add(b.order.trace(legs,tuple((k+c)%2 for k in range(6))))
    return sorted(units)


def possible_terminals(engine, bound, scalar_only):
    units = units_through(bound)
    if scalar_only:
        units = [u for u in units if u[1]]
    terminal = {()}
    single = defaultdict(list)
    groups = {0:[()]}
    stats = {}
    for degree in range(1,bound+1):
        started = perf_counter()
        candidates = {(u,) for u in units if u[0]==degree}
        for size in range(1,degree):
            for tail in groups[degree-size]:
                for unit in single[size]:
                    if unit<=tail[0]:
                        candidates.add((unit,)+tail)
        accepted = []
        direct = lifted = 0
        for mon in sorted(candidates):
            if any(mon[:k]+mon[k+1:] not in terminal for k in range(len(mon))):
                lifted += 1
                continue
            options = engine.actions(mon,first_only=True)
            if options:
                identity = options[0][0]
                assert max(identity,key=b.mkey)==mon
                direct += 1
                continue
            accepted.append(mon)
            terminal.add(mon)
            if len(mon)==1:
                single[degree].append(mon[0])
        groups[degree] = accepted
        stats[degree] = dict(candidates=len(candidates),lifted=lifted,matched=direct,
                             possible_terminals=len(accepted),seconds=perf_counter()-started)
        print('degree',degree,stats[degree],flush=True)
    return terminal,stats


def check_point(ps, masses):
    prime = physical.PRIME
    assert all(physical.det(a) == m*m % prime for a, m in zip(ps, masses))
    assert not physical.np.any(ps.sum(axis=0) % prime)
    # The four determinants must vary independently to extend the minor
    # off the sampled mass fiber, with p4 fixed by momentum conservation.
    jacobian = physical.np.zeros((4, 12), dtype=physical.np.int64)
    gradients = [(a[1,1], -a[1,0], -a[0,1], a[0,0]) for a in ps]
    for i in range(3):
        block = slice(4*i, 4*i+4)
        jacobian[i, block] = gradients[i]
        jacobian[3, block] = [-x for x in gradients[3]]
    assert physical.Rank().add(jacobian % prime) == 4


def certificate(terminal):
    sectors = defaultdict(list)
    for m in sorted(terminal):
        sectors[b.sector(m)].append(m)
    source = Path(__file__).resolve().parents[1]/'minimal_contextual/prepared_catalog_first_run/verified/v4_basis/rank_certificate.json'
    initial = json.loads(source.read_bytes())
    prime = physical.PRIME
    assert initial['prime']==prime
    masses = initial['masses']
    ps = physical.np.array(initial['points'][0],dtype=physical.np.int64)
    ranks = {sector:physical.Rank() for sector in sectors}
    active = set(sectors)
    rng = random.Random(786997)
    witnesses = defaultdict(list)
    points = []
    for visit in range(40):
        if not active:
            break
        if visit:
            ps = physical.move_pair(ps,rng)
        check_point(ps, masses)
        ts = [tuple(rng.randrange(prime) for _ in range(4)) for _ in range(16)]
        points.append(dict(momenta=ps.tolist(),polarizations=ts))
        for sector in sorted(active):
            rank = ranks[sector]
            mons = sectors[sector]
            matrix = physical.block(mons,ps,masses,ts)
            for k in range(len(ts)):
                n = len(rank.pivots)
                rank.add(matrix[k:k+1])
                if len(rank.pivots)>n:
                    witnesses[sector].append((visit,k))
                if len(rank.pivots)==len(mons):
                    active.remove(sector)
                    break
    return dict(prime=prime,masses=masses,points=points,full_rank=not active,
                sectors=[dict(free_indices=sector,monomials=mons,
                              rank=len(ranks[sector].pivots),independent_rows=witnesses[sector])
                         for sector,mons in sorted(sectors.items())])


def replay_minors(rank):
    """Reevaluate just the recorded square minor of each tensor type."""
    freeze = construction.minimal.bp.freeze
    points = [physical.np.array(point['momenta'], dtype=physical.np.int64) for point in rank['points']]
    assert rank['prime'] == physical.PRIME
    for ps in points:
        check_point(ps, rank['masses'])
    for section in rank['sectors']:
        columns = list(map(freeze, section['monomials']))
        assert all(b.sector(m) == tuple(section['free_indices']) for m in columns)
        by_point = defaultdict(list)
        for visit, index in section['independent_rows']:
            by_point[visit].append(rank['points'][visit]['polarizations'][index])
        minor = physical.Rank()
        for visit, polarizations in by_point.items():
            minor.add(physical.block(columns, points[visit], rank['masses'], polarizations))
        assert len(section['independent_rows']) == len(minor.pivots) == len(columns)


def audit_matcher(source, bound, rank_file):
    """Query the amplitude matcher on every input, including disconnected products."""
    rank = json.loads(rank_file.read_bytes())
    assert rank['degree'] == bound and rank['full_rank'] and not rank['scalar_only']
    replay_minors(rank)
    freeze = construction.minimal.bp.freeze
    independent = {freeze(m) for sector in rank['sectors'] for m in sector['monomials']}
    universe = b.monomials(units_through(bound), bound)
    sectors = {m: b.sector(m) for m in universe}
    checked = defaultdict(int)
    terminal = defaultdict(int)
    template = construction.minimal.c.base.load_strict(source)
    template.__class__ = construction.model.ReducedContextualReducer
    for index, mon in enumerate(universe):
        # Share only the frozen catalog and structural parent indices.
        # Each query has precisely the replacement data of a fresh load.
        engine = copy(template)
        for name, value in vars(template).items():
            if isinstance(value, construction.minimal.BoundedCache):
                assert not value
                setattr(engine, name, type(value)(value.capacity))
            elif name not in ('parents', 'original_ids', 'derived_patterns', 'cache', 'cache_encodings'):
                setattr(engine, name, copy(value))
        engine.cache = defaultdict(list, {h: list(rows) for h, rows in template.cache.items()})
        engine.cache_encodings = defaultdict(set, {h: set(keys) for h, keys in template.cache_encodings.items()})
        options = engine.actions(mon, first_only=True)
        degree = sum(u[0] for u in mon)
        checked[degree] += 1
        if options:
            row = options[0][0]
            assert max(row, key=b.mkey) == mon
            assert all(sectors[t] == sectors[mon] for t in row)
        else:
            if mon not in independent:
                raise ValueError(f'Uncovered terminal at input {index}: {mon}')
            terminal[degree] += 1
        if (index+1) % 25000 == 0:
            print('audited amplitude lookups', index+1, 'of', len(universe), flush=True)
    return dict(checked=dict(checked), terminal=dict(terminal), cold_per_input=True, replayed_minors=len(rank['sectors']), rank_certificate=str(rank_file),
                rank_file_sha256=sha256(rank_file.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--catalog',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--degree',type=int,choices=range(1,7),default=6)
    parser.add_argument('--scalar-only',action='store_true')
    parser.add_argument('--audit-against', type=Path, help='Check every matcher input against an existing independent column set.')
    args = parser.parse_args()
    data = json.loads(args.catalog.read_bytes())
    # Exclude previously cached applications from this independent check.
    source = dict(summary=data['summary'],parents=data['parents'])
    engine = construction.minimal.c.base.load_strict(source)
    engine.__class__ = construction.model.ReducedContextualReducer
    rows = [(r['id'],r['raw'],r['row']) for r in source['parents']]
    digest = sha256(json.dumps(rows,sort_keys=True).encode()).hexdigest()
    if args.audit_against:
        result = audit_matcher(source, args.degree, args.audit_against)
        result['catalog_presentations_sha256'] = digest
        args.out.write_text(json.dumps(result, indent=2))
        print(result, flush=True)
        return
    terminal,work = possible_terminals(engine,args.degree,args.scalar_only)
    result = certificate(terminal)
    result.update(catalog_presentations_sha256=digest, degree=args.degree,scalar_only=args.scalar_only,work=work)
    args.out.write_text(json.dumps(result,separators=(',',':')))
    deficient = [s for s in result['sectors'] if len(s['monomials'])!=s['rank']]
    print('possible terminals',len(terminal),'sectors',len(result['sectors']),
          'sectors without full rank',len(deficient),flush=True)


if __name__=='__main__':
    main()
