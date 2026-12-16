"""Construct the filtered V4 basis with the minimal catalog and compare exact coordinates."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import sqlite3
from time import perf_counter

import run_minimal_contextual_reduced as latest
from run_route_pool_overnight import memory
from validation_snapshot.v4_physical_basis import candidates, physical_degree

b, bp, p = latest.b, latest.minimal.bp, latest.p
SUPPLEMENT = Path(__file__).resolve().parents[2] / 'FourVector'
def saved_inputs():
    with gzip.open(SUPPLEMENT/'reductions.jsonl.gz', 'rt') as stream:
        return [json.loads(line)['input'] for line in stream]



def read(path):
    return json.loads(path.read_bytes())


def write(path, data):
    path.write_text(json.dumps(data, indent=2), encoding='utf-8')


def find_replacements(mons, data, out, catalog_digest):
    # Store one decreasing equation per input. A restart can continue at an
    # input boundary without seeding a lookup with historical replacements.
    data = dict(summary=data['summary'], parents=data['parents'])
    database = sqlite3.connect(out / 'replacements.sqlite3')
    database.execute('CREATE TABLE IF NOT EXISTS actions (id INTEGER PRIMARY KEY, row BLOB, parent INTEGER)')
    database.execute('CREATE TABLE IF NOT EXISTS run (catalog TEXT, candidates TEXT)')
    signature = catalog_digest, hashlib.sha256(repr(mons).encode()).hexdigest()
    saved = database.execute('SELECT catalog,candidates FROM run').fetchone()
    count, = database.execute('SELECT count(*) FROM actions').fetchone()
    if saved is None and count == 0:
        database.execute('INSERT INTO run VALUES (?,?)', signature)
        database.commit()
    elif saved != signature:
        raise ValueError('Select a fresh directory for this catalog and candidate order')
    if count:
        last, = database.execute('SELECT max(id) FROM actions').fetchone()
        assert last == count - 1
    progress = out / 'progress.json'
    prior = read(progress)['lookup_seconds'] if count and progress.exists() else 0
    start = perf_counter()
    engine = latest.minimal.c.base.load_strict(data)
    engine.__class__ = latest.ReducedContextualReducer
    loading = perf_counter() - start
    for i in range(count, len(mons)):
        mon = mons[i]
        actions = engine.actions(mon, first_only=True)
        row, parent = None, None
        if actions:
            identity, source = actions[0]
            assert max(identity, key=b.mkey) == mon
            row, parent = pickle.dumps(identity), source['parent']
        database.execute('INSERT INTO actions VALUES (?,?,?)', (i, row, parent))
        if (i+1) % 250 == 0 or i+1 == len(mons):
            database.commit()
            rss = memory().get('process_rss_bytes',0)
            write(progress, dict(done=i+1, total=len(mons), rss_MiB=rss/2**20,
                                 lookup_seconds=prior+perf_counter()-start-loading))
            if i+1 < len(mons) and rss > 2_000_000_000:
                del engine
                engine = latest.minimal.c.base.load_strict(data)
                engine.__class__ = latest.ReducedContextualReducer
    rows = [pickle.loads(row) if row else None for (row,) in
            database.execute('SELECT row FROM actions ORDER BY id')]
    database.close()
    return rows, loading, read(progress)['lookup_seconds']


def expand(mons, rows):
    # Each child has smaller actual order. Substitute its previously computed
    # coordinates, keeping the masses as exact polynomial coefficients.
    results = {}
    for mon, row in zip(mons, rows, strict=True):
        if row is None:
            results[mon] = ({mon:b.ONE}, b.ONE)
            continue
        numer, denom = {}, b.ONE
        for child, coeff in row.items():
            if child == mon:
                continue
            sub, divisor = results[child]
            if divisor != b.ONE:
                numer = bp.poly_scale(numer, divisor)
            factor = {e:-v for e,v in b.pmul(denom, coeff).items()}
            for term, value in sub.items():
                b.add_term(numer, term, b.pmul(factor, value))
            denom = b.pmul(denom, divisor)
        results[mon] = bp.cancel_denominator(numer, b.pmul(denom, row[mon]))
    return results


def compare_individual(catalog, out):
    data = read(catalog)
    latest.minimal.c.base.old.configure(4, 16)
    mons = sorted(map(bp.freeze, saved_inputs()), key=b.mkey)
    indices = [i*(len(mons)-1)//47 for i in range(48)]
    answers = {}
    with gzip.open(out/'reductions.jsonl.gz', 'rt') as stream:
        for i, line in enumerate(stream):
            if i in indices:
                record = json.loads(line)
                assert bp.freeze(record['input']) == mons[i]
                answers[i] = (bp.read_row(record['numerator']),
                              {tuple(e):v for e,v in record['denominator']})
    measurements = {}
    for name, implementation in [('latest',latest.ReducedContextualReducer),
                                 ('previous',latest.previous.AllPreparationContextualReducer)]:
        cases = measurements[name] = []
        for i in indices:
            engine = latest.minimal.c.base.load_strict(data)
            engine.__class__ = implementation
            start = perf_counter()
            try:
                row, den, _ = engine.reduce({mons[i]: b.ONE})
            except RuntimeError as error:
                if str(error) != 'Contextual preparation search limit reached':
                    raise
                case = dict(input_index=i, seconds=perf_counter()-start, status='preparation limit')
            else:
                seconds = perf_counter()-start
                old, scale = answers[i]
                case = dict(input_index=i, seconds=seconds,
                            status='equal' if not p.subtract(row, den, old, scale) else 'different')
            cases.append(case)
            write(out/'individual_comparison.json', dict(indices=indices,cases=measurements,
                  initialization_excluded=True,fresh_engine_per_input=True))


def run(catalog, out, archived=False, generate_candidates=False):
    out.mkdir(parents=True, exist_ok=True)
    data = read(catalog)
    if not archived and data['summary']['status'] != 'completed_capped_parent_queue':
        raise ValueError('Expected a completed minimal construction')
    latest.minimal.c.base.old.configure(4,16)
    start = perf_counter()
    if generate_candidates:
        if (out / 'replacements.sqlite3').exists():
            raise ValueError('Fresh enumeration requires an empty replacement database.')
        mons = [m for m in candidates(8) if physical_degree(m) <= 4]
    else:
        mons = sorted((bp.freeze(m) for m in saved_inputs()), key=b.mkey)
    assert len(set(mons)) == len(mons) == 39945 and all(physical_degree(m) <= 4 for m in mons)
    input_seconds = perf_counter()-start
    digest = hashlib.sha256(catalog.read_bytes()).hexdigest()
    rows, loading, lookup = find_replacements(mons, data, out, digest)
    start = perf_counter()
    result = expand(mons, rows)
    arithmetic = perf_counter()-start
    basis = [m for m,row in zip(mons,rows) if row is None]
    support = {m for row,den in result.values() for m in row}
    assert support == set(basis)
    write(out/'basis.json', bp.serial(basis))
    with gzip.open(out/'reductions.jsonl.gz','wt',compresslevel=2,encoding='utf-8') as stream:
        for m in mons:
            row,den=result[m]
            stream.write(json.dumps(bp.serial(dict(input=m,numerator=row,denominator=den)),
                                    separators=(',',':'))+'\n')
    report = dict(candidates=len(mons), basis=len(basis), parents=data['summary']['parents'],
                  degrees=dict(Counter(map(physical_degree,basis))), input_seconds=input_seconds,
                  catalog_initialization_seconds=loading, lookup_seconds=lookup,
                  exact_substitution_seconds=arithmetic, support_equals_terminal_candidates=True)
    report.update(candidates_generated=generate_candidates,
                  candidate_derivative_degrees=dict(Counter(map(physical_degree, mons))),
                  preloaded_descendants=0)
    write(out/'report.json',report)
    # Read the reference only after all replacements and coordinates are fixed.
    start = perf_counter()
    canonical_basis = set(map(bp.freeze, read(SUPPLEMENT/'basis.json')))
    mismatches, seen = [], set()
    with gzip.open(SUPPLEMENT/'reductions.jsonl.gz', 'rt', encoding='utf8') as stream:
        for index, line in enumerate(stream):
            entry = json.loads(line)
            mon = bp.freeze(entry['input'])
            if mon in seen or mon not in result:
                raise ValueError(f'Unexpected or duplicate reference column {index}')
            seen.add(mon)
            row, den = result[mon]
            if p.subtract(row, den, bp.read_row(entry['numerator']),
                          {tuple(e):c for e,c in entry['denominator']}):
                mismatches.append(index)
    if seen != set(mons) or len(seen)!=39945:
        raise ValueError("Incomplete reference map")
    report.update(same_basis_as_certified_reference=(set(basis)==canonical_basis),
                  coordinate_mismatches=mismatches, comparison_including_reference_load_s=perf_counter()-start)
    write(out/'report.json', report)
    print(json.dumps({**report,'coordinate_mismatches':len(mismatches)}),flush=True)
    if mismatches or not report['same_basis_as_certified_reference']:
        raise ValueError("Computed coordinates or basis disagree with the saved reference")


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--catalog',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--archived', action='store_true', help='Compare the frozen historical catalog')
    parser.add_argument('--individual',action='store_true',help='Time ordinary independent reduction queries')
    parser.add_argument('--generate-candidates',action='store_true',help='Enumerate from scratch through bracket degree eight.')
    args=parser.parse_args()
    if args.individual:
        compare_individual(args.catalog,args.out)
    else:
        run(args.catalog,args.out,args.archived,args.generate_candidates)
