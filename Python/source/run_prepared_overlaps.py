"""Construct minimal overlaps and compare replacements at their shared actual LM."""
import argparse
import json
import os
import sys
from collections import Counter
from itertools import chain
from math import perm
from pathlib import Path
from time import perf_counter

import run_minimal_contextual_reduced as model
import proportional_contractions as contractions
import open_tensor
from construction_descendants import DescendantReducer, Descendants, PooledDescendantReducer

minimal, b, p = model.minimal, model.b, model.p


class PreparationReducer(DescendantReducer):
    def original_candidates(self, mon, only_m=False):
        cache = getattr(self, 'original_occurrences', None)
        if cache is None:
            candidates = super().original_candidates(mon, only_m)
        else:
            key = mon, only_m
            if key not in cache:
                cache[key] = tuple(super().original_candidates(mon, only_m))
            candidates = cache[key]
        for row, rest, source in candidates:
            if source['parent'] not in self.excluded:
                yield row, rest, source


def other_rules(parents, particles, degree, excluded):
    # Keep original IDs in the matcher, including nested preparations. Load
    # only independent rules, never a cache that might depend on either parent.
    records = [dict(id=r['id'], family=r['family'], labels=r['labels'], raw=r['raw'],
                    row=p.encode(r['row']), revision=r['revision'],
                    indexed_primitive=r.get('indexed_primitive'))
               for r in parents if r['active'] and (r['raw'] is not None or r['id'] not in excluded)]
    data = dict(summary=dict(particles=particles, degree=degree, unique_momentum_lm=True),
                parents=records)
    reducer = minimal.c.base.load_configured(data)
    reducer.__class__ = PreparationReducer
    reducer.excluded = frozenset(excluded)
    return reducer


def lower_difference(left, right):
    if not left or not right:
        return None
    h = max(left, key=b.mkey)
    if h != max(right, key=b.mkey):
        return None
    diff = p.subtract(left, left[h], right, right[h])
    if diff and b.mkey(max(diff, key=b.mkey))[:2] < b.mkey(h)[:2]:
        return h, diff
    return None


class PreparedConstruction(model.ReducedMinimalConstruction):
    reducer_class = DescendantReducer
    raw_first = False
    direct_cancellation = True
    retain_descendants = True
    rescan_unchanged_pairs = False
    revision = 'minimal_shared_actual_lm_descendants_v4'
    search_extra_contractions = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if self.retain_descendants:
            self.descendants = Descendants()
            self.bind_descendants()

    def bind_descendants(self):
        minimal.baseline.timed.base.compact.original.DISPOSABLE.add('descendants')
        self.engine.__class__ = self.reducer_class
        self.engine.descendants = self.descendants
        self.engine.descendant_origin = ('main',)
        self.engine.excluded = frozenset()
        self._copied_cache_lengths = {}
        self.engine.collect_before_revision = self.collect_main_descendants

    def collect_main_descendants(self):
        self.collect_descendants(self.engine, self._copied_cache_lengths)

    def collect_descendants(self, engine, sizes):
        for head, entries in engine.cache.items():
            start = sizes.get(head, 0)
            for row, source in entries[start:]:
                self.descendants.save(row, source, engine.parents, engine.descendant_origin)
            sizes[head] = len(entries)

    def process_task(self, item):
        if not self.retain_descendants:
            return super().process_task(item)
        self.engine.descendant_origin = ('S', item[1])
        try:
            super().process_task(item)
            self.collect_main_descendants()
        finally:
            self.engine.descendant_origin = ('main',)

    def presentation_event(self, pid, kind):
        if kind == 'update' and self.retain_descendants:
            self._copied_cache_lengths = {}
        super().presentation_event(pid, kind)

    def catalog_extras(self):
        if not self.retain_descendants:
            return {}
        records = list(self.descendants.records(self.engine.parents))
        return dict(descendants=records, descendant_statistics=dict(self.descendants.counts),
                    first_cross_pair_hit=self.descendants.first_cross_pair_hit)

    def checkpoint(self, status, stage, full=True):
        if self.retain_descendants:
            self.collect_main_descendants()
        return super().checkpoint(status, stage, full)

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            revision=self.revision, minimal_only=True, raw_first=self.raw_first,
            frame_generation='Shared brackets or first contraction between the two occurrences',
            preparation='Cancel the common actual LM if the entire leading class disappears, otherwise fully reduce both contextual identities before comparison',
            dependencies='Schedule pairs of newly added or revised parents',
            spectator_context_limit='Minimal common contractions only. No spectators or optional contractions.',
            completeness='Finite search with the indexed presentations in this catalog')

    @classmethod
    def restore(cls, out):
        options = json.loads((out/'progress.json').read_bytes())
        if cls is PreparedConstruction and options.get('revision') in ParentOnlyConstruction.compatible_revisions:
            return ParentOnlyConstruction.restore(out)
        if cls is PreparedConstruction and options.get('revision') in FullPreparationConstruction.compatible_revisions:
            return FullPreparationConstruction.restore(out)
        if (options.get('revision') not in getattr(cls, 'compatible_revisions', (cls.revision,))
                or options.get('minimal_only') != getattr(cls, 'minimal_only', not cls.search_extra_contractions) or options.get('spectator_degree',0) != 0
                or options.get('raw_first') != cls.raw_first):
            raise ValueError('Resume requires a minimal-only checkpoint with the same preparation policy.')
        task = super().restore(out)
        if task.retain_descendants:
            task.bind_descendants()
        return task

    def comparisons(self, parents):
        left, right = parents
        for ti, a in self.engine.parent_patterns(left):
            for tj, z in self.engine.parent_patterns(right):
                for seed, shared, ap, zp, extra, _ in minimal.minimal_frames(a,z):
                    if not shared:
                        (u,v), = extra
                        if (u in ap[1].values()) == (v in ap[1].values()):
                            continue
                    if left is right and ti == tj and ap == zp:
                        continue
                    self.stats['minimal_frames_examined'] += 1
                    self.control()
                    self.stats['contextual_pairs_examined'] += 1
                    terms = ((left,ti,a,ap),(right,tj,z,zp))
                    raw = [minimal.direct.attach(r,pat,seed,*where) for r,_,pat,where in terms]
                    if self.retain_descendants:
                        for term, row in zip(terms, raw):
                            if row:
                                self.remember_occurrence(seed, term, row, (row, b.ONE, []),
                                                         ('pair', left['id'], right['id']))
                    if all(raw) and raw[0] != raw[1]:
                        if self.direct_cancellation and self.cancel_shared_lm(seed, shared, terms, raw):
                            continue
                        yield seed, shared, terms, raw

    def cancel_shared_lm(self, graph, shared, terms, rows):
        left, right = rows
        head = max(left, key=b.mkey)
        if (not self.admitted_head(head) or head != max(right, key=b.mkey)
                or head not in b.normalize_graph(*graph)):
            return False
        difference = p.subtract(left, left[head], right, right[head])
        if not difference:
            self.stats['direct_zero_occurrences'] += 1
            return True
        if b.mkey(max(difference, key=b.mkey))[:2] >= b.mkey(head)[:2]:
            return False
        self.stats['direct_lower_occurrences'] += 1
        unchanged_rows = [(row, b.ONE, []) for row in rows]
        self.enqueue_comparison(graph, shared, terms, rows, unchanged_rows, head, difference)
        return True

    def reducer_for_pair(self, pair):
        reducer = other_rules(self.engine.parents, self.n, self.degree, pair)
        if self.retain_descendants:
            reducer.descendants = self.descendants
            reducer.descendant_origin = ('pair', *pair)
        return reducer

    def occurrence_source(self, graph, term, raw, result):
        parent, index, pattern, where = term
        _, denominator, steps = result
        dependencies = {parent['id']}
        for step in steps:
            dependencies.update(self.source_parents(step['source']))
        return dict(parent=parent['id'], parent_revision=parent['revision'], pattern_term=index,
                    kind='prepared-contraction', direct_embedding=True, pattern=pattern, common_graph=graph,
                    selected_edges=where[0], port_map=where[1], unprepared_identity=raw,
                    preparation_steps=steps, preparation_denominator=denominator,
                    equivalent_parent_ids=sorted(dependencies))

    def remember_occurrence(self, graph, term, row, result, origin):
        head = max(result[0], key=b.mkey, default=None)
        if head and head in b.normalize_graph(*graph):
            source = self.occurrence_source(graph, term, row, result)
            self.descendants.save(result[0], source, self.engine.parents, origin)

    def enqueue_comparison(self, graph, shared, terms, raw, prepared, h, diff, origin=None):
        self.stats['prepared_lower_differences'] += 1
        primitive, factor, scale = p.primitive(diff)
        task_key = p.encode(primitive)
        if task_key in self.tasks:
            return
        sources = [self.occurrence_source(graph, term, row, result)
                   for term, row, result in zip(terms, raw, prepared)]
        if getattr(self, 'protect_common_overlap', False):
            for source in sources:
                source['protected_overlap'] = h
        if origin is None:
            origin = dict(parents=[s['parent'] for s in sources], terms=[s['pattern_term'] for s in sources],
                          minimal_graph=graph, shared_brackets=shared, common_graph=graph)
        proof = dict(overlap=origin, common_input=h, left_identity=prepared[0][0],
                     right_identity=prepared[1][0], left_source=sources[0], right_source=sources[1],
                     S_polynomial=diff, primitive_S_polynomial=primitive,
                     S_common_factor=factor, S_coefficient_scale=scale)
        task = dict(proof=proof, current_row=primitive, steps=[], denominator=b.ONE, status='new')
        self.tasks[task_key] = task
        self.enqueue_task(task_key, task)
        self.stats['distinct_S_polynomials_enqueued'] += 1

    def prepared_difference(self, reducer, keys, rows, cache):
        results = []
        for key, row in zip(keys, rows):
            if key not in cache:
                try:
                    cache[key] = reducer.reduce(row, trace=True, degree_bound=self.overlap_degree_cap)
                except minimal.c.base.AboveDegreeRemainder:
                    cache[key] = None
                    self.stats['prepared_leading_terms_above_bound'] += 1
            if not cache[key] or not cache[key][0]:
                return None
            results.append(cache[key])
        difference = lower_difference(results[0][0], results[1][0])
        if difference:
            return results, *difference
        return None

    def process_capped_pair(self, item):
        _, i, j, stamp = item
        self.pair_scheduled.discard(stamp)
        parents = [self.engine.parents[k] for k in (i,j)]
        if stamp in self.pair_done or stamp != self.pair_stamp(i,j) or not all(r['active'] for r in parents):
            return
        self.current_pair = item
        self.stage = dict(parent_degree=self.window, left_parent=i, right_parent=j, phase='prepared_overlaps')
        self.stats['parent_pairs'] += 1
        reducer = None
        prepared = {}
        compared = set()
        for graph, shared, terms, raw in self.comparisons(parents):
            keys = [p.encode(row) for row in raw]
            key = frozenset(keys)
            if key in compared:
                continue
            compared.add(key)
            if self.raw_first and lower_difference(*raw) is None:
                continue
            if reducer is None:
                reducer = self.reducer_for_pair((i,j))
                reducer.budget_check = self.control
            comparison = self.prepared_difference(reducer, keys, raw, prepared)
            if self.retain_descendants:
                for term, key, row in zip(terms, keys, raw):
                    result = prepared.get(key)
                    if result and result[2]:
                        self.remember_occurrence(graph, term, row, result, ('pair', i, j))
            if comparison:
                self.enqueue_comparison(graph, shared, terms, raw, *comparison)
        if reducer is not None and self.retain_descendants:
            self.collect_descendants(reducer, {})
        self.pair_done.add(stamp)
        if compared and self.rescan_unchanged_pairs:
            if not hasattr(self, 'prepared_at'):
                self.prepared_at = {}
            self.prepared_at[stamp] = getattr(self, 'preparation_epoch', 0)
        self.current_pair = None


class PooledConstruction(PreparedConstruction):
    revision = 'minimal_shared_lm_reference_pool_v5'
    reducer_class = PooledDescendantReducer
    process_capped_pair = model.ReducedMinimalConstruction.process_capped_pair

    @staticmethod
    def write_catalog(path, data):
        """Write the complete archive in batches so nested proofs are streamed once."""
        def encode(value):
            return json.dumps(minimal.bp.serial(value), separators=(',', ':'))

        temporary = path.with_suffix(path.suffix + '.tmp')
        with temporary.open('w', encoding='utf8') as stream:
            stream.write('{')
            for field_index, (key, value) in enumerate(data.items()):
                if field_index:
                    stream.write(',')
                stream.write(json.dumps(key) + ':')
                if key != 'descendants':
                    stream.write(encode(value))
                    continue
                stream.write('[')
                for index, record in enumerate(value):
                    if index:
                        stream.write(',')
                    stream.write(encode(record))
                stream.write(']')
            stream.write('}')
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)

    @staticmethod
    def overlap_frames(left, right):
        for frame in minimal.minimal_frames(left, right):
            _, shared, first, _, extra, _ = frame
            if not shared:
                (u, v), = extra
                if (u in first[1].values()) == (v in first[1].values()):
                    continue
            yield frame

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            preparation='Register each actual LM and compare distinct replacements against its reference before reducing the S-polynomial',
            descendant_reuse='Native indexed replacements and matching successful contextual preparations')

    def bind_descendants(self):
        super().bind_descendants()
        if not hasattr(self.engine, 'preparation_cache'):
            self.engine.preparation_cache = {}

    def process_task(self, item):
        self.engine.descendant_origin = ('S', item[1])
        try:
            return model.ReducedMinimalConstruction.process_task(self, item)
        finally:
            self.engine.descendant_origin = ('main',)

    @classmethod
    def restore(cls, out):
        options = json.loads((out / 'progress.json').read_bytes())
        if cls is PooledConstruction and options.get('revision') == LeadingClassConstruction.revision:
            return LeadingClassConstruction.restore(out)
        if options.get('revision') != cls.revision:
            return PreparedConstruction.restore(out)
        return super().restore(out)


class LeadingClassConstruction(PooledConstruction):
    """Compare replacements whose complete leading order classes cancel."""
    revision = 'minimal_reference_pool_proportional_leading_classes_v1'

    def set_scope(self):
        super().set_scope()
        self.report_options.update(preparation='Compare replacements at a shared actual LM when their normalized leading order classes agree')

    def queue_route_difference(self, head, left_id, right_id, reopen=False):
        layer = b.mkey(head)[:2]

        def leading_terms(route_id):
            row = self.routes[route_id]['identity']
            return {mon: coeff for mon, coeff in row.items() if b.mkey(mon)[:2] == layer}

        right = leading_terms(right_id)

        def matches(route_id):
            left = leading_terms(route_id)
            return left.keys() == right.keys() and not p.subtract(left, left[head], right, right[head])

        if matches(left_id):
            return super().queue_route_difference(head, left_id, right_id, reopen)
        # A different replacement at H may have the same leading terms as
        # the current one. During a rebuild only surviving routes are indexed.
        for route_id in self.pools[head]['routes'].values():
            if route_id in (left_id, right_id) or (route_id > right_id and not reopen):
                continue
            if matches(route_id):
                return super().queue_route_difference(head, route_id, right_id, reopen)
        self.stats['no_reference_with_proportional_leading_layer'] += 1


class PairPreparationReducer(PooledDescendantReducer, PreparationReducer):
    """Share successful preparations and enforce the pair's original-parent exclusions."""


class PreparedPoolConstruction(LeadingClassConstruction):
    first_cancellation = False
    protect_common_overlap = False
    defer_lower_rhs = False
    revision = 'prepared_contextual_leading_class_pool_v2'
    # A prepared comparison can expose a new LM with no indexed parent match.
    # Keep its proof in the pool; test S with applications obtainable from parents.
    cache_registered_routes = False
    requested_overlap_degree = None

    @staticmethod
    def extends_pair(parents):
        return any(contractions.needs_extra_search(parent) for parent in parents)

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if self.requested_overlap_degree is not None:
            self.overlap_degree_cap = self.requested_overlap_degree
            self.set_scope()

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            preparation='Fully reduce each contextual identity with both participating parent IDs excluded. Compare proportional leading classes of the resulting rows at their actual LM.',
            dependencies='Schedule new or revised parents; keep the parent revisions used in each prepared row.')

    @classmethod
    def restore(cls, out):
        options = json.loads((out / 'progress.json').read_bytes())
        if (cls.requested_overlap_degree is not None and
                options['common_input_degree_cap'] != cls.requested_overlap_degree):
            raise ValueError('The requested overlap bound differs from the saved run.')
        if options.get('revision') != cls.revision:
            return PooledConstruction.restore(out)
        return super().restore(out)

    def register_route(self, head, row, source, origin):
        if origin.get('known_cached_product'):
            # Multiplication gives another context. Only register a comparison
            # after preparation in that context with its participating pair.
            return None
        return super().register_route(head, row, source, origin)

    def prepare_operand(self, reducer, row, pivot, degree_bound=None):
        cutoff = b.mkey(pivot)[:2] if self.defer_lower_rhs else None
        return reducer.reduce(row, trace=True, degree_bound=degree_bound,
                              protected_monomial=pivot, minimum_order_class=cutoff)

    def record_seed_comparison(self, seed, graph, shared, terms, rows, head, difference, reducer=None):
        # Two nonzero seed identities have a common *actual* LM. Keep both
        # operands in the reference pool, including comparisons with a third
        # replacement. Never insert the comparison as an amplitude rewrite.
        origin = dict(parents=[term[0]['id'] for term in terms],
                      parent_versions=[term[0]['revision'] for term in terms],
                      terms=[term[1] for term in terms], minimal_graph=seed,
                      common_graph=graph, shared_brackets=shared,
                      additional_brackets=len(graph[1])-len(seed[1]),
                      additional_contractions=graph[2][len(seed[2]):])
        results = [(row, b.ONE, []) for row in rows]
        if self.protect_common_overlap:
            results = [self.prepare_operand(reducer, row, head) for row in rows]
            left, right = (result[0] for result in results)
            # The raw common LM is actual on both sides. Strict decrease of
            # all RHS steps preserves that pivot and its nonzero coefficient.
            assert all(max(row, key=b.mkey) == head for row in (left, right))
            difference = p.subtract(left, left[head], right, right[head])
        for term, raw, result in zip(terms, rows, results):
            source = self.occurrence_source(graph, term, raw, result)
            if self.protect_common_overlap:
                source['protected_overlap'] = head
            self.register_route(head, result[0], source, origin)
        if difference and b.mkey(max(difference, key=b.mkey))[:2] >= b.mkey(head)[:2]:
            return False
        if difference:
            # Pool references can change. Submit the specific lower identity
            # as well; enqueue_comparison deduplicates its primitive polynomial.
            self.enqueue_comparison(graph, shared, terms, rows, results, head, difference, origin=origin)
        return True

    def comparison_reducer(self, i, j):
        reducer = other_rules(self.engine.parents, self.n, self.degree, (i, j))
        reducer.__class__ = PairPreparationReducer
        reducer.budget_check = self.control
        reducer.descendants = self.descendants
        reducer.preparation_cache = self.engine.preparation_cache
        if not hasattr(self.engine, 'original_occurrences'):
            self.engine.original_occurrences = minimal.BoundedCache(20000)
            minimal.baseline.timed.base.compact.original.DISPOSABLE.add('original_occurrences')
        reducer.original_occurrences = self.engine.original_occurrences
        if not hasattr(self.engine, '_full_context_embeddings'):
            self.engine._full_context_embeddings = minimal.BoundedCache(20000)
        reducer._full_context_embeddings = self.engine._full_context_embeddings
        reducer.descendant_origin = ('pair', i, j)
        return reducer

    def process_capped_pair(self, item):
        _, i, j, stamp = item
        self.pair_scheduled.discard(stamp)
        if stamp in self.pair_done or stamp != self.pair_stamp(i, j):
            return
        parents = [self.engine.parents[k] for k in (i, j)]
        if not all(r['active'] for r in parents):
            return
        self.current_pair = item
        self.stage = dict(parent_degree=self.window, left_parent=i, right_parent=j,
                          phase='prepared_minimal_overlaps')
        self.stats['parent_pairs'] += 1
        reducer = None
        prepared = {}
        extend = self.search_extra_contractions and self.extends_pair(parents)
        sums = [contractions.unbolded_leading_sum(parent) for parent in parents] if extend else ()
        for ti, a in self.engine.parent_patterns(parents[0]):
            for tj, z in self.engine.parent_patterns(parents[1]):
                # Zero on just one side rules out every nonzero proportionality
                # factor, even if a different term becomes the common LM.
                incompatible_sums = extend and contractions.excludes_by_unbolded_sum(sums, a, z)
                for graph, shared, ap, zp, extra, keys in self.overlap_frames(a, z):
                    if i == j and ti == tj and ap == zp:
                        continue
                    self.control()
                    self.stats['minimal_frames_examined'] += 1
                    terms = ((parents[0], ti, a, ap), (parents[1], tj, z, zp))
                    raw_rows = tuple(self.direct_route(parent['id'], index, pattern, graph,
                                                       where, embedding)[0]
                                     for (parent, index, pattern, where), embedding in zip(terms, keys))
                    branch = None
                    if self.first_cancellation and self.protect_common_overlap and reducer is None:
                        reducer = self.comparison_reducer(i, j)
                    if self.first_cancellation:
                        branch = self.record_minimal_cancellation(
                            graph, shared, terms, raw_rows, extend and not incompatible_sums, reducer)
                    if branch is True:
                        continue
                    if reducer is None:
                        reducer = self.comparison_reducer(i, j)
                    if branch is False:
                        self.compare_extra_contractions(graph, shared, terms, reducer, stamp)
                        continue
                    pivots = (None,)
                    if self.protect_common_overlap:
                        candidates = set(b.normalize_graph(*graph))
                        left_lm, right_lm = (max(row, key=b.mkey, default=None) for row in raw_rows)
                        if left_lm is not None and left_lm == right_lm:
                            candidates.add(left_lm)
                        pivots = sorted(filter(self.admitted_head, candidates), key=b.mkey, reverse=True)
                    for term, raw in zip(terms, raw_rows):
                        if not raw:
                            continue
                        encoded = p.encode(raw)
                        for pivot in pivots:
                            if pivot is not None and pivot not in raw and b.mkey(max(raw, key=b.mkey)) < b.mkey(pivot):
                                continue
                            key = (pivot, encoded)
                            if key not in prepared:
                                try:
                                    prepared[key] = self.prepare_operand(reducer, raw, pivot, self.overlap_degree_cap)
                                except minimal.c.base.AboveDegreeRemainder:
                                    prepared[key] = None
                                    self.stats['prepared_leading_terms_above_bound'] += 1
                            result = prepared[key]
                            if not result or not result[0]:
                                continue
                            row = result[0]
                            head = max(row, key=b.mkey)
                            if pivot is not None and head != pivot:
                                continue
                            source = self.occurrence_source(graph, term, raw, result)
                            if pivot is not None:
                                source['protected_overlap'] = pivot
                            origin = dict(parents=[i, j], parent_versions=[stamp[1], stamp[3]],
                                          terms=[ti, tj], common_graph=graph, shared_brackets=shared,
                                          additional_contractions=extra)
                            self.register_route(head, row, source, origin)
                    if incompatible_sums:
                        self.stats['unbolded_sum_exclusions'] += 1
                    elif extend:
                        self.compare_extra_contractions(graph, shared, terms, reducer, stamp)
        self.pair_done.add(stamp)
        self.current_pair = None


class ProtectedMinimalConstruction(PreparedPoolConstruction):
    protect_common_overlap = True
    revision = 'protected_overlap_minimal_rhs_v1'

    @classmethod
    def restore(cls, out):
        revision = json.loads((out/'progress.json').read_bytes()).get('revision')
        if revision != cls.revision:
            raise ValueError(f'Checkpoint {revision!r} differs from {cls.revision!r}. Use --full-rhs for full protected RHS preparation or --full-identity-minimal for whole-identity preparation.')
        return super().restore(out)

    def set_scope(self):
        super().set_scope()
        self.report_options.update(preparation='Protect the common monomial throughout RHS reduction. Compare replacements at their actual common LM across scheduled parent pairs.')


class DeferredMinimalConstruction(ProtectedMinimalConstruction):
    defer_lower_rhs = True
    revision = 'protected_minimal_deferred_lower_rhs_v1'

    def set_scope(self):
        super().set_scope()
        self.report_options.update(defer_lower_rhs=True, preparation='Protect H. Reduce other terms through its order class; retain the complete lower tail in the comparison and fully reduce the surviving S-polynomial.')


class ExtraContractionConstruction(PreparedPoolConstruction):
    revision = 'first_leading_class_cancellation_at_minimal_contraction_v2'
    search_extra_contractions = True
    requested_raw_bound = None
    first_cancellation = True
    seed_policy = 'All minimal embeddings involving an indexed repeated-leg Schouten or a generated parent, including zero projections'

    @staticmethod
    def slot_contractions(graph):
        labels, edges, eps = graph
        used = {v for edge in eps for v in edge}
        free = tuple(v for v in range(len(labels)) if v not in used)

        def extend(ports, links):
            if not ports:
                if links:
                    yield labels, edges, eps + links
                return
            first, *rest = ports
            yield from extend(rest, links)
            for i, last in enumerate(rest):
                if labels[first] == labels[last]:
                    yield from extend(rest[:i] + rest[i+1:], links + ((first, last),))

        if len({labels[v] for v in free}) < len(free):
            yield from extend(free, ())

    @staticmethod
    def indexed_projection(graph, term):
        """Return the projected component and the multiplicity of its slot sum."""
        parent, _, pattern, (selected, slots) = term
        if parent['raw'] is not None:
            return minimal.direct.attach_original(parent, pattern, graph, selected, slots), 1
        row = minimal.direct.attach_physical(parent['row'], pattern, graph, selected, slots)
        if not row:
            return row, 1
        internal = {v for edge in pattern[2] for v in edge}
        contracted = {v for edge in graph[2] for v in edge}
        counts = Counter(pattern[0][k] for k in slots if k not in internal)
        attached = Counter(pattern[0][k] for k, v in slots.items()
                           if k not in internal and v in contracted)
        weight = 1
        for leg, count in attached.items():
            weight *= perm(counts[leg], count)
        return row, weight

    def record_minimal_cancellation(self, graph, shared, terms, rows, check_open_slots, reducer=None):
        """None: ordinary preparation. True: finished. False: only the extra search remains."""
        left, right = rows
        if not left or not right:
            return None
        head = max(left, key=b.mkey)
        if not self.admitted_head(head) or max(right, key=b.mkey) != head:
            return None
        difference = p.subtract(left, left[head], right, right[head])
        if difference and b.mkey(max(difference, key=b.mkey))[:2] == b.mkey(head)[:2]:
            return None
        if not self.record_seed_comparison(graph, graph, shared, terms, rows, head, difference, reducer):
            return None
        self.stats['first_lower_difference_at_minimal_contraction' if difference
                   else 'equal_rows_at_minimal_contraction'] += 1
        if not check_open_slots:
            return True
        # The ordinary spinor expression is symmetric in the remaining slots
        # of each leg. Test the complementary tensor components before pruning.
        # For two-dimensional slots each antisymmetrizer is epsilon times an
        # epsilon contraction. Disjoint pairings followed by symmetrization on
        # the remaining slots distinguish all components.
        comparisons = []
        seed_coefficients = None
        for child in self.slot_contractions(graph):
            (left_child, dl), (right_child, dr) = (
                self.indexed_projection(child, term) for term in terms)
            if not left_child and not right_child:
                continue
            if seed_coefficients is None:
                (l0, dl0), (r0, dr0) = (self.indexed_projection(graph, t) for t in terms)
                seed_coefficients = l0[head], dl0, r0[head], dr0
            lc, dl0, rc, dr0 = seed_coefficients
            left_scale = {k: v * dr0 * dl for k, v in lc.items()}
            right_scale = {k: v * dl0 * dr for k, v in rc.items()}
            remainder = p.subtract(left_child, left_scale, right_child, right_scale)
            if not remainder:
                continue
            if not left_child or not right_child:
                self.stats['unresolved_open_components'] += 1
                return False
            h = max(left_child, key=b.mkey)
            if (not self.admitted_head(h) or h != max(right_child, key=b.mkey)
                    or b.mkey(max(remainder, key=b.mkey))[:2] >= b.mkey(h)[:2]):
                self.stats['unresolved_open_components'] += 1
                return False
            child_rows = tuple(b.primitive(row)[0] for row in (left_child, right_child))
            diff = p.subtract(child_rows[0], child_rows[0][h], child_rows[1], child_rows[1][h])
            comparisons.append((child, child_rows, h, diff))
        for context, raw, pivot, diff in comparisons:
            if not self.record_seed_comparison(graph, context, shared, terms, raw, pivot, diff, reducer):
                return False
        self.stats['additional_open_component_comparisons'] += len(comparisons)
        self.stats['extra_searches_closed_at_minimal_contraction'] += 1
        return True

    def __init__(self, *args, **kwargs):
        self.raw_bound_override = self.requested_raw_bound
        super().__init__(*args, **kwargs)

    def set_scope(self):
        super().set_scope()
        self.extra_raw_bound = self.raw_bound_override or self.overlap_degree_cap
        self.report_options.update(minimal_only=False,
            overlap_catalog_search=True, search_revision=self.revision,
            frame_generation='Minimal common contractions followed by targeted extra contractions',
            algorithm_unchanged_from=None,
            cancellation_raw_bracket_cap=self.extra_raw_bound,
            spectator_context_limit='Connected additional bracket paths and direct extra contractions through the raw bracket cap',
            cancellation_seeds=self.seed_policy,
            minimal_cancellation='Queue the lower difference at the seed and every nonzero epsilon component at the same ratio. Preserve the extra search if a component is unresolved.',
            unbolded_sum_filter='Skip the marked leading classes when exactly one signed unbolded coefficient is zero',
            cancellation_test='Compare signed raw leading classes before any RHS reduction; keep the common actual LM fixed during extra-pair preparation')

    @classmethod
    def restore(cls, out):
        options = json.loads((out/'progress.json').read_bytes())
        if options.get('revision') != cls.revision:
            raise ValueError('Checkpoint search revision differs. This archive uses a different contraction search.')
        if options.get('cancellation_seeds') != cls.seed_policy:
            raise ValueError('The checkpoint used different extra-contraction seeds. Start a fresh run.')
        saved = options['cancellation_raw_bracket_cap']
        if cls.requested_raw_bound is not None and cls.requested_raw_bound != saved:
            raise ValueError('The raw bracket bound differs from the saved extra-contraction search.')
        return super().restore(out)

    def compare_extra_contractions(self, seed, shared, terms, reducer, stamp):
        bound = self.extra_raw_bound
        if len(seed[1]) > bound:
            return
        placements = [(parent, pattern, where) for parent, _, pattern, where in terms]
        self.stats['extra_contraction_seeds'] += 1
        for graph in contractions.compatible_graphs(seed, placements, self.n, bound, self.stats,
                                                    control=self.control):
            comparison = contractions.exact_difference(graph, placements, self.admitted_head)
            if comparison is None:
                continue
            head, raw, _ = comparison
            added = len(graph[1]) - len(seed[1])
            self.stats['raw_extra_cancellations'] += 1
            if added:
                self.stats['raw_cancellations_with_added_brackets'] += 1
            if self.protect_common_overlap:
                self.record_seed_comparison(seed, graph, shared, terms, raw, head, comparison[2], reducer)
                continue
            results = []
            for row in raw:
                tail = dict(row)
                pivot = tail.pop(head)
                reduced, denominator, steps = reducer.reduce(tail, trace=True)
                b.add_term(reduced, head, b.pmul(pivot, denominator))
                results.append((reduced, denominator, steps))
            if not lower_difference(results[0][0], results[1][0]):
                self.stats['extra_comparisons_without_lower_remainder'] += 1
                continue
            origin = dict(parents=[stamp[0], stamp[2]], parent_versions=[stamp[1], stamp[3]],
                          terms=[term[1] for term in terms], minimal_graph=seed, common_graph=graph,
                          shared_brackets=shared, additional_brackets=added,
                          additional_contractions=graph[2][len(seed[2]):])
            for term, row, result in zip(terms, raw, results):
                source = self.occurrence_source(graph, term, row, result)
                self.register_route(head, result[0], source, origin)


class ProtectedExtraConstruction(ExtraContractionConstruction):
    protect_common_overlap = True
    revision = 'protected_overlap_extra_rhs_v1'

    def set_scope(self):
        super().set_scope()
        self.report_options['preparation'] = 'Protect the common monomial during minimal, epsilon-component and additional-bracket RHS preparation.'


class DeferredExtraConstruction(ProtectedExtraConstruction):
    defer_lower_rhs = True
    revision = 'protected_extra_deferred_lower_rhs_v1'

    def set_scope(self):
        super().set_scope()
        self.report_options.update(defer_lower_rhs=True, preparation='At minimal and extra contractions, protect H, reduce the other terms through its order class, and retain the lower tail for S-polynomial reduction.')


def contracted_lower_row(row, top, pattern, graph):
    """Return C(row) only if its inherited leading class has disappeared."""
    selected = tuple(range(len(pattern[1])))
    slots = dict(enumerate(range(len(pattern[0]))))
    expected = minimal.c.base.graph_prefix(graph)
    upper = minimal.direct.attach_physical(top, pattern, graph, selected, slots)
    if any(b.mkey(m)[:2] >= expected for m in upper):
        return None
    full = minimal.direct.attach_physical(row, pattern, graph, selected, slots)
    if any(b.mkey(m)[:2] >= expected for m in full):
        return None
    return full


class RetainedRuleConstruction(DeferredMinimalConstruction):
    revision = 'retained_rule_extra_deferred_rhs_v1'
    minimal_only = False
    requested_raw_bound = None

    def __init__(self, *args, **kwargs):
        self.raw_bound_override = self.requested_raw_bound
        super().__init__(*args, **kwargs)

    def set_scope(self):
        super().set_scope()
        self.extra_raw_bound = self.raw_bound_override or self.overlap_degree_cap
        self.report_options.update(minimal_only=False, defer_lower_rhs=self.defer_lower_rhs,
            cancellation_raw_bracket_cap=self.extra_raw_bound,
            extra_search_scope='retained_generated_parent_only',
            spectator_context_limit='Minimal pair overlaps. Extra contractions on retained generated parent presentations only.',
            preparation=('Protect H and defer terms below its class.' if self.defer_lower_rhs
                         else 'Protect H and fully reduce all RHS terms.'))

    @classmethod
    def restore(cls, out):
        saved = json.loads((out/'progress.json').read_bytes())
        if cls.requested_raw_bound is not None and saved.get('cancellation_raw_bracket_cap') != cls.requested_raw_bound:
            raise ValueError('The raw bracket bound differs from the retained-rule checkpoint.')
        return super().restore(out)

    def presentation_event(self, pid, kind):
        super().presentation_event(pid, kind)
        parent = self.engine.parents[pid]
        if not parent['active'] or parent['raw'] is not None:
            return
        if kind == 'insert' and (parent.get('source') or {}).get('kind') == 'retained_rule_contraction':
            parent['family'] = 'retained-rule contraction'
        self.check_retained_rule(parent)

    def check_retained_rule(self, parent, previous_bound=-1):
        self.stats['retained_rule_presentations_checked'] += 1
        level, coefficient = contractions.unbolded_leading_sum(parent)
        if coefficient:
            self.stats['retained_rules_excluded_by_signed_sum'] += 1
            return
        row = parent['row']
        pattern = b.graph(max(row, key=b.mkey))
        if len(pattern[1]) > self.extra_raw_bound:
            return
        top = {m:c for m,c in row.items() if b.mkey(m)[:2] == level}
        for graph in contractions.old.decorations(pattern, self.n, self.extra_raw_bound):
            self.control()
            if len(graph[1]) <= previous_bound:
                continue
            self.stats['retained_rule_contexts_examined'] += 1
            image = contracted_lower_row(row, top, pattern, graph)
            if image is None:
                continue
            self.stats['retained_rule_leading_class_cancellations'] += 1
            if not image:
                continue
            primitive, factor, scale = p.primitive(image)
            key = p.encode(primitive)
            if key in self.tasks:
                continue
            proof = dict(kind='retained_rule_contraction', parent=parent['id'],
                         parent_revision=parent['revision'], contraction_graph=graph,
                         primitive_contraction=primitive, contraction_factor=factor,
                         contraction_scale=scale)
            task = dict(proof=proof, current_row=primitive, steps=[], denominator=b.ONE, status='new')
            self.tasks[key] = task
            self.enqueue_task(key, task)
            self.stats['retained_rule_contractions_enqueued'] += 1


class RetainedRuleFullRHSConstruction(RetainedRuleConstruction):
    defer_lower_rhs = False
    revision = 'retained_rule_extra_full_rhs_v1'


class SimultaneousConstruction(RetainedRuleConstruction):
    revision = 'simultaneous_schouten_retained_rule_v1'
    search_extra_contractions = True

    @staticmethod
    def extends_pair(parents):
        # The admitted repeated-label Schoutens each have two indexed upper
        # terms, including when their images at the minimal contraction merge.
        return all(parent['family'] == 'S' and parent['raw'] is not None
                   and len(set(parent['labels'][1:])) < 4 for parent in parents)

    def set_scope(self):
        super().set_scope()
        self.report_options.update(extra_search_scope='retained_rules_and_simultaneous_schouten_contractions',
            spectator_context_limit='Common extensions of both indexed Schouten upper terms and case 1.2 on retained rules.')

    def compare_extra_contractions(self, seed, shared, terms, reducer, stamp):
        if len(seed[1]) > self.extra_raw_bound:
            return
        start = perf_counter()
        self.stats['simultaneous_minimal_starts'] += 1
        generated_pair = any(term[0]['raw'] is None for term in terms)
        if generated_pair:
            self.stats['generated_pair_starts'] += 1
        placements = [(parent, pattern, where) for parent, _, pattern, where in terms]
        graphs = contractions.compatible_graphs(seed, placements, self.n, self.extra_raw_bound,
                                                self.stats, self.control, check_upper=False)
        for graph in graphs:
            self.stats['simultaneous_graphs_compared'] += 1
            comparison = contractions.exact_difference(graph, placements, self.admitted_head)
            if comparison is None:
                continue
            self.stats['simultaneous_nonzero_raw_differences'] += 1
            if generated_pair:
                self.stats['generated_pair_nonzero_raw_differences'] += 1
            head, rows, difference = comparison
            self.record_seed_comparison(seed, graph, shared, terms, rows, head, difference, reducer)
        elapsed = round((perf_counter()-start)*1_000_000)
        self.stats['simultaneous_search_microseconds'] += elapsed
        if generated_pair:
            self.stats['generated_pair_search_microseconds'] += elapsed


class SimultaneousFullRHSConstruction(SimultaneousConstruction):
    defer_lower_rhs = False
    revision = 'simultaneous_schouten_retained_rule_full_rhs_v1'


class GeneratedPairConstruction(SimultaneousConstruction):
    revision = 'simultaneous_schouten_and_generated_pairs_v1'

    @staticmethod
    def extends_pair(parents):
        return (any(parent['raw'] is None for parent in parents)
                or SimultaneousConstruction.extends_pair(parents))

    def set_scope(self):
        super().set_scope()
        self.report_options.update(extra_search_scope='retained_rules_and_simultaneous_schouten_and_generated_pairs',
            spectator_context_limit='Bounded simultaneous search for repeated-label Schouten pairs and pairs containing an active generated parent; case 1.2 on retained rules.')


class GeneratedPairFullRHSConstruction(GeneratedPairConstruction):
    defer_lower_rhs = False
    revision = 'simultaneous_schouten_and_generated_pairs_full_rhs_v1'


class OpenIndexComponents:
    """Use the selected monomial to choose contractions. Keep the indexed operands."""
    overlap_frames = staticmethod(minimal.minimal_frames)
    fixed_slots = False

    def presentation_event(self, pid, kind):
        from indexed_derivation import indexed_record
        parent = self.engine.parents[pid]
        if kind == 'update':
            parent['updates'][-1]['previous_indexed_primitive'] = parent.pop('indexed_primitive', None)
        if parent['active'] and parent['raw'] is None:
            parent['indexed_numerator'], parent['indexed_primitive'] = indexed_record(
                self.engine.parents, parent, fixed=self.fixed_slots)
        patterns = [(i, idx, graph, sig) for i, idx, graph, sig in self.engine.derived_patterns if i != pid]
        for idx, graph in self.engine.parent_patterns(parent):
            labels, edges, _ = graph
            sig = Counter((c, tuple(sorted((labels[i], labels[j])))) for i, j, c in edges)
            patterns.append((pid, idx, graph, sig))
        self.engine.derived_patterns = patterns
        super().presentation_event(pid, kind)
        if kind == 'update':
            self.restore_interreduction_applications(parent['updates'][-1:])

    def set_scope(self):
        super().set_scope()
        self.report_options.update(open_indices=True, minimal_only=True, extra_search_scope='none',
            bracket_sharing='inclusion-maximal compatible copy identifications',
            equal_degree_context_matching=True,
            spectator_context_limit='Minimal unions. With disjoint brackets use one opposite-chirality connection between parents.',
            generated_parent_representation=('Fixed indexed derivations and component lookup rows'
                if self.fixed_slots else 'Symmetric coefficient rows with labelled tensor derivations'),
            lm_contractions='opposite_chirality_only')


    def restore_interreduction_applications(self, updates):
        # Updating one parent clears the reducer's lookup tables. A direct
        # application that just retired it remains valid under its own source.
        applications = getattr(self, 'interreduction_applications', {})
        parents = self.engine.parents
        for update in updates:
            for step in update['reduction_steps']:
                source = step['source']
                if not source.get('direct_embedding') or source.get('preparation_steps'):
                    continue
                parent = parents[source['parent']]
                if not parent['active'] or parent['revision'] != source.get('parent_revision'):
                    continue
                row = step['identity']
                key = (parent['id'], parent['revision'], p.encode(row))
                if key in applications:
                    continue
                head = step['input']
                if head == max(row, key=b.mkey) and minimal.direct.verifies_saved_application(parent, source, row):
                    applications[key] = (head, row, source)
        self.interreduction_applications = {}
        for key, (head, row, source) in applications.items():
            pid, revision, encoded = key
            if not parents[pid]['active'] or parents[pid]['revision'] != revision:
                continue
            self.interreduction_applications[key] = (head, row, source)
            if encoded in self.engine.cache_encodings[head]:
                continue
            self.engine.cache[head].append((row, source))
            self.engine.cache_encodings[head].add(encoded)
            for first_only in (False, True):
                self.engine.action_cache.pop((self.engine.version, head, first_only), None)
            self.stats['verified_interreduction_applications_restored'] += 1

    def catalog_extras(self):
        return dict(getattr(super(), 'catalog_extras', dict)(), interreduction_applications=[
            dict(input=head, identity=row, source=source)
            for head, row, source in getattr(self, 'interreduction_applications', {}).values()])

    @classmethod
    def restore(cls, out):
        revision = json.loads((out/'progress.json').read_bytes())['revision']
        if revision != cls.revision:
            raise ValueError(f'Checkpoint uses {revision}; current overlap and matching policy is {cls.revision}.')
        task = super().restore(out)
        task.set_scope()
        task.restore_interreduction_applications(e for e in task.engine.journal if e['event'] == 'update')
        return task


class OpenIndexConstruction(OpenIndexComponents, DeferredMinimalConstruction):
    fixed_slots = True
    revision = 'maximal_sharing_fixed_slots_v5'


class OpenIndexFullRHSConstruction(OpenIndexConstruction):
    defer_lower_rhs = False
    revision = 'maximal_sharing_fixed_slots_full_rhs_v5'

    def set_scope(self):
        super().set_scope()
        self.report_options.update(defer_lower_rhs=False, preparation='Protect the common monomial and fully prepare its RHS.')


class ArchivedOpenIndexConstruction(OpenIndexComponents, model.ReducedMinimalConstruction):
    """Use the archived comparison policy and retain the indexed operands."""
    revision = 'archived_policy_maximal_sharing_equal_degree_indexed_v4'

    def set_scope(self):
        super().set_scope()
        self.report_options.update(revision=self.revision, minimal_only=True, extra_search_scope='none',
            spectator_context_limit='Minimal unions, opposite-chirality LM contractions, indexed operands.',
            preparation='Select common actual LMs and reduce the difference of the two routes as in the archived five-point run.',
            interreduction_cache='Retain verified direct applications used in backward reduction while their source presentation is active.')

class AllExtraContractionConstruction(ExtraContractionConstruction):
    """Reproduce or resume the search that extends already compared minimal contractions."""
    first_cancellation = False
    revision = 'prepared_pool_with_raw_extra_contractions_v1'

    def set_scope(self):
        super().set_scope()
        self.report_options.pop('minimal_cancellation', None)


class ParentOnlyConstruction(PreparedConstruction):
    """Restore the direct-cancellation run predating the shared descendant archive."""
    retain_descendants = False
    revision = 'minimal_shared_actual_lm_v3'
    compatible_revisions = (revision, 'cancel_shared_actual_lm_if_top_class_disappears')


class FullPreparationConstruction(PreparedConstruction):
    """Replay the earlier full-preparation search and its checkpoints."""
    direct_cancellation = False
    retain_descendants = False
    rescan_unchanged_pairs = True
    revision = 'prepared_minimal_common_contractions_v2'
    compatible_revisions = (revision, 'prepared_contextual_parent_comparison_v1')

    def reducer_for_pair(self, pair):
        return other_rules(self.engine.parents, self.n, self.degree, pair)

    def set_scope(self):
        super().set_scope()
        self.report_options.update(preparation='Fully reduce both rows before selecting a common LM',
                                   dependencies='Revisit previous pairs on parent insertion or interreduction')

    def presentation_event(self, pid, kind):
        super().presentation_event(pid, kind)
        self.preparation_epoch = getattr(self, 'preparation_epoch', 0) + 1
        self.preparation_changed = True

    def stabilize(self, stage, allow_higher=False):
        while True:
            super().stabilize(stage, allow_higher)
            if not getattr(self, 'preparation_changed', False):
                return
            self.preparation_changed = False
            checked = getattr(self, 'prepared_at', {})
            stale = {stamp for stamp in self.pair_done
                     if checked.get(stamp, self.preparation_epoch) < self.preparation_epoch}
            self.pair_done.difference_update(stale)
            for pid in {stamp[0] for stamp in stale}:
                self.schedule_parent(pid)
            self.stats['pair_searches_reopened'] += 1


def main():
    parser = argparse.ArgumentParser(add_help=False)
    method = parser.add_mutually_exclusive_group()
    method.add_argument('--minimal-only', action='store_true', help='Use only minimal contractions and protect the common overlap during RHS preparation.')
    policy = parser.add_mutually_exclusive_group()
    policy.add_argument('--defer-lower-rhs', action='store_true',
                        help='Defer terms below the protected order class to S-polynomial reduction (default).')
    policy.add_argument('--full-rhs', action='store_true',
                        help='Use the earlier protected preparation that also reduces lower RHS terms.')
    method.add_argument('--full-identity-minimal', action='store_true', help='Use the archived minimal-only constructor that also reduced the overlap.')
    method.add_argument('--open-indices', action='store_true',
                        help='Retain indexed operands on minimal opposite-chirality overlaps (default).')
    method.add_argument('--raw-first', action='store_true', help='Control run: apply the raw leading-class filter first.')
    method.add_argument('--require-leading-class-cancellation', action='store_true',
                        help='Require proportional leading classes after full preparation (default).')
    parser.add_argument('--overlap-degree', type=int,
                        help='Bound the prepared common LM separately from the retained parent degree.')
    if any(arg in ('-h', '--help') for arg in sys.argv[1:]):
        parser.print_help()
    options, sys.argv[1:] = parser.parse_known_args()
    runner = OpenIndexFullRHSConstruction if options.full_rhs else OpenIndexConstruction
    if options.raw_first:
        runner = FullPreparationConstruction
    elif options.full_identity_minimal:
        runner = PreparedPoolConstruction
    if '--resume' in sys.argv:
        select = argparse.ArgumentParser(add_help=False)
        select.add_argument('--out', type=Path, required=True)
        output, _ = select.parse_known_args()
        revision = json.loads((output.out / 'progress.json').read_bytes())['revision']
        if not (options.full_rhs or options.defer_lower_rhs):
            if runner is OpenIndexConstruction and revision == OpenIndexFullRHSConstruction.revision:
                runner = OpenIndexFullRHSConstruction
            if runner is DeferredMinimalConstruction and revision == ProtectedMinimalConstruction.revision:
                runner = ProtectedMinimalConstruction
        if revision not in getattr(runner, 'compatible_revisions', (runner.revision,)):
            parser.error('Checkpoint uses a different search or preparation policy.')
    if (options.defer_lower_rhs or options.full_rhs) and not getattr(runner, 'protect_common_overlap', False):
        parser.error('RHS preparation options require a protected-overlap constructor')
    if options.overlap_degree is not None:
        if options.overlap_degree < 1 or options.raw_first:
            parser.error('--overlap-degree requires a positive bound and the preparation-first constructor')
        runner.requested_overlap_degree = options.overlap_degree
    runner.raw_first = options.raw_first
    minimal.sharing.install()
    PreparedConstruction.entrypoint = str(Path(__file__).resolve())
    minimal.baseline.timed.base.compact.main(runner_class=runner)


if __name__ == '__main__':
    main()
