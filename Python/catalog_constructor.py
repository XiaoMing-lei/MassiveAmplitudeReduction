"""Construct an n-point rule catalog from momentum conservation and Schouten identities.

The constructor compares reductions at minimal common contractions. Use a fresh
output directory under the supplement. The supplied catalogs are used only for
comparison after construction."""
import argparse
import hashlib
import json
import math
import platform
import sys
import traceback
from collections import Counter
from pathlib import Path
from time import perf_counter

HERE = ROOT = Path(__file__).resolve().parents[1]
import psutil


def write(path, data):
    path.write_text(json.dumps(data, indent=2, default=str), encoding='utf-8')


class ProbeStop(Exception):
    pass


class Monitor:
    probe_started = None
    probe_seconds = None
    probe_next = 0
    probe_peak = 0
    probe_active = True

    def comparison_reducer(self, i, j):
        if not getattr(self, 'probe_unbounded', False):
            return super().comparison_reducer(i, j)
        # The loader's finite order-table parameter is separate
        # from the actual construction and reduction degree ceilings.
        degree = self.degree
        self.degree = self.probe_order_table
        try:
            return super().comparison_reducer(i, j)
        finally:
            self.degree = degree

    def report(self, status):
        result = super().report(status)
        if getattr(self, 'probe_unbounded', False):
            for key in ('degree', 'parent_and_output_degree_cap', 'common_input_degree_cap',
                        'parent_LM_and_retained_remainder_cutoff', 'cancellation_raw_bracket_cap'):
                result[key] = None
            result['degree_limits_removed'] = True
            result['completeness'] = 'Unbounded-degree search under selected constructor policy; unrestricted completeness unverified'
        return result

    def control(self):
        if self.probe_active and self.probe_started is not None:
            now = perf_counter()
            if now >= self.probe_next:
                self.probe_next = now + 5
                rss = psutil.Process().memory_info().rss
                self.probe_peak = max(self.probe_peak, rss)
                active = [r for r in self.engine.parents if r['active']]
                write(self.out / 'probe_progress.json', dict(
                    seconds=now-self.probe_started, rss=rss, peak_rss=self.probe_peak,
                    originals=sum(r['raw'] is not None for r in active),
                    generated=sum(r['raw'] is None for r in active),
                    generated_degrees=dict(Counter(max(map(self.engine_degree, r['row']), default=2)
                        for r in active if r['raw'] is None)),
                    pending_pairs=len(self.pair_heap), pending_remainders=len(self.s_heap)))
                if psutil.virtual_memory().available < 3*1024**3 or rss > 8*1024**3:
                    raise ProbeStop('resource_limit')
            if self.probe_seconds > 0 and now-self.probe_started >= self.probe_seconds:
                raise ProbeStop('time_limit')
        return super().control()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--particles', type=int, required=True)
    cli.add_argument('--degree', type=int, default=10)
    cli.add_argument('--common-degree', type=int, default=10)
    cli.add_argument('--raw-bound', type=int, default=10)
    cli.add_argument('--seconds', type=float, default=600, help='0 disables the time limit; resource protection remains')
    cli.add_argument('--out', type=Path, required=True)
    cli.add_argument('--unbounded', action='store_true', help='Fresh search with no parent, overlap or raw degree cap')
    args = cli.parse_args()
    if args.seconds < 0:
        cli.error('--seconds must be nonnegative')
    out = args.out.resolve()
    if not out.is_relative_to(HERE) or out.exists():
        cli.error('Use a fresh output directory under the supplement.')
    source_dir = ROOT / 'Python' / 'source'
    sys.path.insert(0, str(source_dir))
    global Probe
    import run_prepared_overlaps as module
    base, engine = module.OpenIndexConstruction, module
    assert not base.search_extra_contractions
    Probe = type('Probe', (Monitor, base), {'__module__': __name__})
    Probe.entrypoint = str(Path(__file__).resolve())
    Probe.engine_degree = staticmethod(engine.p.degree)
    Probe.requested_overlap_degree = args.common_degree
    Probe.requested_raw_bound = args.raw_bound
    out.mkdir(parents=True,exist_ok=False)
    previous_seconds=0
    previous_peak=0
    segment=1
    import sympy, numpy
    metadata = dict(arguments=vars(args), python=sys.version, sympy=sympy.__version__,
                    numpy=numpy.__version__, platform=platform.platform(),
                    source=str(module.__file__),
                    source_sha256=hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest(),
                    driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    time_limit_seconds=args.seconds or None,
                    scope='unbounded-degree minimal common contraction search' if args.unbounded else 'bounded constructor search',
                    unrestricted_completeness=False)
    write(out/'probe_metadata.json', metadata)
    engine.minimal.sharing.install()
    started = perf_counter()
    task = None
    status = 'initializing'
    catalog_path = None
    try:
        task = Probe(args.particles, args.degree, out, memo_limit=20000)
        originals = [r for r in task.engine.parents if r['raw'] is not None]
        n = args.particles
        expected = n*n + 2*(math.comb(n,4) + n*math.comb(n-1,2) + math.comb(n,2))
        assert len(originals) == expected, (len(originals), expected)
        assert sum(r['family']=='M' for r in originals) == n*n
        assert len(engine.b.ZERO) == max(n,4)
        write(out/'original_checks.json',dict(particles=n, original_rules=len(originals),
            momentum_identities=n*n, schouten_rules=expected-n*n, mass_exponent_width=len(engine.b.ZERO)))
        task.probe_started, task.probe_seconds = started, args.seconds
        task.probe_active, task.probe_next, task.probe_peak = True, 0, 0
        if args.unbounded:
            task.probe_unbounded = True
            task.probe_order_table = args.degree
            task.degree = task.engine.degree = task.overlap_degree_cap = task.extra_raw_bound = math.inf
            task.set_scope()
        task.install_store(migrate=True)
        if args.unbounded:
            while task.pair_heap or task.s_heap:
                stage = min(h[0][0] for h in (task.pair_heap, task.s_heap) if h)
                task.stabilize(stage)
                task.completed_stage = stage
                task.checkpoint('degree_stage_finished', {'parent_degree': stage})
            if task.blocked:
                raise RuntimeError('Blocked remainders in unbounded run')
            task.phase = 'complete'
            task.checkpoint('completed_unbounded_selective_queue', {'phase': 'complete'})
            catalog_path = sorted(out.glob('checkpoint-*/catalog.json'))[-1]
            status = 'unbounded_selective_queue_drained'
        else:
            task.run()
            catalog_path = sorted(out.glob('checkpoint-*/catalog.json'))[-1]
            status = 'bounded_queue_drained'
    except ProbeStop as error:
        status = str(error)
    except InterruptedError as error:
        status = 'paused_at_safe_boundary'
    except BaseException:
        status = 'error'
        (out/'probe_error.txt').write_text(traceback.format_exc(), encoding='utf-8')
    finally:
        construction_seconds = perf_counter()-started
        result = dict(status=status, construction_seconds=construction_seconds,
                      cumulative_construction_seconds=previous_seconds+construction_seconds,
                      execution_segment=segment,
                      candidate_catalog=str(catalog_path) if catalog_path else None,
                      completed=status.endswith('queue_drained'), unrestricted_completeness=False)
        if task is not None:
            task.probe_active=False
            active=[r for r in task.engine.parents if r['active']]
            result.update(originals=sum(r['raw'] is not None for r in active),
                          generated=sum(r['raw'] is None for r in active),
                          generated_degrees=dict(Counter(max(map(engine.p.degree, r['row']), default=2)
                              for r in active if r['raw'] is None)),
                          active_parents=len(active), pending_pairs=len(task.pair_heap),
                          pending_remainders=len(task.s_heap), blocked=len(task.blocked),
                          peak_rss_bytes=max(previous_peak,task.probe_peak,psutil.Process().memory_info().rss),
                          stats=dict(task.stats))
            if catalog_path is None:
                # Preserve partial evidence, explicitly not a restart checkpoint.
                engine.minimal.baseline.timed.base.compact.original.atomic_json(
                    out/'partial_parents.json', dict(parents=task.engine.parents,
                        journal=task.engine.journal, status=status, restartable=False))
            if hasattr(task,'disk_store'):
                task.disk_store.close()
        write(out/'probe_result.json', result)
    if catalog_path:
        check_start=perf_counter()
        try:
            data=json.loads(catalog_path.read_bytes())
            import benchmark_prepared_overlaps as audit
            def rows(catalog, generated):
                return {((r['family'],tuple(r['labels'])) if not generated else ()) +
                        (audit.p.encode(audit.b.primitive(audit.bp.read_row(r['row']))[0]),): r['id']
                        for r in catalog['parents'] if r.get('active',True)
                        and (r['raw'] is None) == generated}
            if args.unbounded:
                # Compatibility header for the archived algebraic verifier;
                # the stored catalog retains its actual unbounded scope.
                data = dict(data, summary=dict(data['summary'],
                    status='completed_capped_parent_queue', degree=args.degree))
            verification=audit.verify(data,None)
            if args.unbounded:
                verification['legacy_verifier_header_adapter'] = True
                verification['unrestricted_completeness'] = False
            reference=ROOT/'Catalogs'/('n6_indexed.json' if args.particles==6 else f'n{args.particles}_d{2*args.particles}.json')
            if reference.exists():
                paper=json.loads(reference.read_bytes())
                for generated,label in ((False,'original'),(True,'generated')):
                    ours,theirs=rows(data,generated),rows(paper,generated)
                    verification[label+'_match']=ours.keys()==theirs.keys()
                    verification[label+'_only_new']=[ours[k] for k in ours.keys()-theirs.keys()]
                    verification[label+'_only_reference']=[theirs[k] for k in theirs.keys()-ours.keys()]
            verification['validation_seconds']=perf_counter()-check_start
            write(out/'probe_verification.json',verification)
        except BaseException:
            (out/'verification_error.txt').write_text(traceback.format_exc(),encoding='utf-8')
            raise
    result['storage_bytes']=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    write(out/'probe_result.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='stats'},indent=2),flush=True)
    if catalog_path and any(verification.get(k) is False for k in ('original_match','generated_match')):
        raise ValueError('The recomputed catalog differs from the supplied rule rows')
    if status=='error':
        print((out/'probe_error.txt').read_text(),flush=True)
        raise SystemExit(1)


if __name__=='__main__':
    main()
