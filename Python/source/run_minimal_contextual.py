"""Experimental minimal-overlap construction with contextual elimination.

This runner leaves run_overlap_capped.py and its reducer untouched.  It searches
only common contractions with no optional epsilon edges.  A zero-shared-bracket
pair needs one connecting edge to be a common contraction.  During reduction,
a potential parent term may become the actual LM after larger terms of its
complete contextual identity are reduced by other established rules.

The resulting prepared identity is an application, not a new parent.  Its
preparation steps are recorded so a parent-presentation change can reopen
dependent checks.  This is an experiment, not a confluence certificate.
"""
from collections import Counter
from pathlib import Path
from time import perf_counter

import run_overlap_capped as baseline
import shared_dependency_storage as sharing
from efficient_b2_restart import BoundedCache


c = baseline.c
b, bp, p, direct = c.b, c.bp, c.p, c.direct


def minimal_frames(left, right):
    """Enumerate shared-bracket unions and only mandatory cross contractions."""
    seen = set()
    for graph, shared, a, z in direct.maximally_shared_unions(left, right):
        ll, bb, ee = graph
        if shared:
            extras = ((),)
        else:
            used = {v for pair in ee for v in pair}
            color = {v: chirality for x, y, chirality in bb for v in (x, y)}
            free = [v for v in range(len(ll)) if v not in used]
            left_vertices = set(a[1].values())
            extras = (((x, y),) for index, x in enumerate(free)
                      for y in free[index + 1:]
                      if ll[x] == ll[y] and color[x] != color[y]
                      and (x in left_vertices) != (y in left_vertices))
        for extra in extras:
            whole = (ll, bb, ee + extra)
            key = (direct.marked_key(whole, a[1]),
                   direct.marked_key(whole, z[1]))
            if key in seen:
                continue
            seen.add(key)
            yield whole, shared, a, z, extra, key


class ContextualReducer(c.old.QueueReducer):
    """Test a potential LM after eliminating larger contextual terms."""

    def embedded_derived_identity(self, parent, ti, pattern, block, edges, port_map):
        # The fast matcher suppresses nonleading raw identities.  They are the
        # very candidates that the experiment needs to prepare.
        if not hasattr(self, '_full_context_embeddings'):
            self._full_context_embeddings = BoundedCache(20000)
        key = (self.version, parent['id'], parent.get('revision', 0), ti,
               block, edges, tuple(sorted(port_map.items())))
        if key not in self._full_context_embeddings:
            if (parent.get('indexed_primitive') or {}).get('fixed_slots') or (
                    ti < 0 and parent.get('indexed_primitive')):
                from indexed_derivation import indexed_image, symmetric_row
                indexed = indexed_image(parent, pattern, b.graph(block), edges, port_map)
                if indexed is not None:
                    self._full_context_embeddings[key] = symmetric_row(indexed)
                    return self._full_context_embeddings[key]
            self._full_context_embeddings[key] = bp.embed_physical(
                parent['row'], pattern, block, edges, port_map)
        return self._full_context_embeddings[key]

    def _prepare_for_input(self, row, mon, source):
        """Reduce terms above mon, excluding this exact contextual identity."""
        excluded = p.encode(p.primitive(row)[0])
        current = dict(row)
        steps = []
        while current and b.mkey(max(current, key=b.mkey)) > b.mkey(mon):
            high = max(current, key=b.mkey)
            options = [(r, s) for r, s in self.actions(high, first_only=False)
                       if p.encode(p.primitive(r)[0]) != excluded]
            if not options:
                self.stats['contextual_larger_term_irreducible'] += 1
                return None
            def tail_key(action):
                rel, _ = action
                return (tuple(sorted((b.mkey(m) for m in rel if m != high),
                                     reverse=True)), p.encode(rel))
            replacement, other = min(options, key=tail_key)
            assert max(replacement, key=b.mkey) == high
            steps.append({'input': high, 'identity': replacement, 'source': other,
                          'input_coefficient': current[high],
                          'leading_coefficient': replacement[high]})
            current = p.subtract(current, current[high], replacement,
                                 replacement[high])
            if len(steps) > 1000:
                raise RuntimeError('Contextual preparation step limit')
        if not current or mon not in current or max(current, key=b.mkey) != mon:
            return None
        dependencies = {source['parent']}
        for step in steps:
            other = step['source']
            dependencies.update(other.get('equivalent_parent_ids',
                                          [other['parent']]))
        prepared_source = {**source,
                           'kind': 'contextually-prepared-application',
                           'equivalent_parent_ids': sorted(dependencies),
                           'preparation_steps': steps,
                           'unprepared_identity': row,
                           'not_an_additional_parent': True}
        return current, prepared_source

    def _actions(self, mon, first_only=False):
        # Materialize the same candidate placements as the reference matcher.
        # Run its actual-LM gate first so all ordinary actions retain their
        # existing order.  Then revisit the nonleading raw candidates.
        actions = list(super()._actions(mon, first_only=False))
        seen = {p.encode(row) for row, _ in actions}
        candidates = list(self.original_cache.get(mon, ()))
        ml, mb, _ = b.graph(mon)
        signature = Counter((chirality, tuple(sorted((ml[x], ml[y]))))
                            for x, y, chirality in mb)
        for pid, ti, pattern, required in self.matching_derived_patterns(
                mon, signature):
            if self.parents[pid]['active'] and (pid, ti, mon) in self.derived_context_cache:
                candidates.extend(self.derived_context_cache[pid, ti, mon])
        for row, rest, source in candidates:
            if not row:
                continue
            whole = p.multiply(row, b.mono(rest))
            if mon not in whole or max(whole, key=b.mkey) == mon:
                continue
            self.stats['nonleading_contextual_candidates'] += 1
            prepared = self._prepare_for_input(whole, mon, source)
            if prepared is None:
                continue
            identity, prepared_source = prepared
            key = p.encode(identity)
            if key in seen:
                continue
            seen.add(key)
            actions.append((identity, prepared_source))
            self.stats['contextual_actions_recovered'] += 1
        self.action_cache[(self.version, mon, False)] = actions
        if first_only:
            return actions[:1]
        return actions


class MinimalContextualConstruction(baseline.OverlapCappedConstruction):
    @staticmethod
    def overlap_frames(left, right):
        return minimal_frames(left, right)

    def __init__(self, n, degree, out, *args, **kwargs):
        super().__init__(n, degree, out, *args, **kwargs)
        self.engine.__class__ = ContextualReducer

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            revision='minimal_overlaps_contextual_elimination_experiment',
            overlap_frames='shared union with no optional extra; one connector if no shared bracket',
            application='eliminate larger contextual terms before actual-LM test',
            original_code_unchanged=True,
            completeness='benchmark comparison only; no universal confluence claim')

    def process_capped_pair(self, item):
        degree, i, j, stamp = item
        self.pair_scheduled.discard(stamp)
        if stamp != self.pair_stamp(i, j) or not all(
                self.engine.parents[k]['active'] for k in (i, j)):
            self.stats['obsolete_pair_versions_skipped'] += 1
            return
        if stamp in self.pair_done:
            return
        self.current_pair = item
        self.stage = {'parent_degree': self.window, 'left_parent': i,
                      'right_parent': j, 'phase': 'minimal_parent_overlaps'}
        self.stats['parent_pairs'] += 1
        for ti, a in self.engine.parent_patterns(self.engine.parents[i]):
            for tj, z in self.engine.parent_patterns(self.engine.parents[j]):
                tick = perf_counter()
                for graph, shared, ap, zp, extra, keys in self.overlap_frames(a, z):
                    self.timings['input_generation_seconds'] += perf_counter() - tick
                    self.control()
                    self.stats['minimal_frames_examined'] += 1
                    image = b.normalize_graph(*graph)
                    eligible = {head for head in image if self.admitted_head(head)}
                    self.stats['normalized_common_terms_above_overlap_cap'] += (
                        len(image) - len(eligible))
                    if image and not eligible:
                        self.stats['overlap_frames_excluded_by_cap'] += 1
                    if eligible:
                        self.stats['overlap_frames_admitted_by_cap'] += 1
                        origin = {'parents': [i, j],
                                  'parent_versions': [stamp[1], stamp[3]],
                                  'terms': [ti, tj],
                                  'shared_brackets': shared,
                                  'common_graph': graph,
                                  'additional_contractions': extra}
                        rows = [self.direct_route(i, ti, a, graph, ap, keys[0]),
                                self.direct_route(j, tj, z, graph, zp, keys[1])]
                        actual = []
                        for row, source in rows:
                            head = max(row, key=b.mkey, default=None)
                            if head not in image:
                                self.stats['proposed_occurrence_not_actual_LM'] += 1
                                actual.append(None)
                                continue
                            if head not in eligible:
                                self.stats['actual_contextual_heads_excluded_by_cap'] += 1
                                actual.append(None)
                                continue
                            actual.append(self.register_route(head, row, source, origin))
                        if all(r is not None for r in actual) and (
                                self.routes[actual[0]]['head'] ==
                                self.routes[actual[1]]['head']):
                            self.stats['two_actual_LMs_in_supplied_pair'] += 1
                    tick = perf_counter()
                self.timings['input_generation_seconds'] += perf_counter() - tick
        self.pair_done.add(stamp)
        self.current_pair = None


if __name__ == '__main__':
    sharing.install()
    MinimalContextualConstruction.entrypoint = str(Path(__file__).resolve())
    baseline.timed.base.compact.main(runner_class=MinimalContextualConstruction)
