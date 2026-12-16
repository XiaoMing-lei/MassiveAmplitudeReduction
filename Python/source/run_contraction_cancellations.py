"""Find lower S-polynomials hidden at a rejected minimal parent placement.

The extra search is bounded in raw bracket count. Original M/S and physical
generated identities use the same attachment convention as the minimal runner.
"""
import argparse
import sys
from collections import defaultdict
from pathlib import Path

import run_minimal_contextual_reduced as model

b, p, minimal = model.b, model.p, model.minimal
direct = minimal.direct


def decorations(seed, particles, bound):
    """Connected spectators, followed by every matching of the remaining ports."""
    marks = dict(enumerate(range(len(seed[0]))))
    current = [seed]
    while current:
        following = {}
        completed = set()
        for graph in current:
            labels, brackets, eps = graph
            for extra in direct.base.matchings(*graph):
                if graph == seed and not extra:
                    continue
                extended = labels, brackets, eps + extra
                # With no spectators the original slots all have distinct marks.
                if graph != seed:
                    key = direct.marked_key(extended, marks)
                    if key in completed:
                        continue
                    completed.add(key)
                yield extended
            if len(brackets) >= bound:
                continue
            used = {v for edge in eps for v in edge}
            new = len(labels)
            for a, z, color in brackets:
                for v in (a, z):
                    if v in used:
                        continue
                    for other in range(1, particles + 1):
                        if other == labels[v]:
                            continue
                        # Orient by particle label so attachment from either end
                        # gives the same bracket up to a common overall sign.
                        edge = (new, new+1) if labels[v] < other else (new+1, new)
                        child = (labels + (labels[v], other),
                                 brackets + ((*edge, 1-color),),
                                 eps + ((v, new),))
                        key = direct.marked_key(child, marks)
                        following.setdefault(key, child)
        current = following.values()


def rejected_seed(image, rows, ordered):
    left_head, right_head = (max(row, key=b.mkey, default=None) for row in rows)
    if len(image) == 1 and left_head == right_head and left_head in image:
        return False
    if not ordered:
        return True
    for h in image.keys() & rows[0].keys() & rows[1].keys():
        order = b.mkey(h)
        for left, right in (rows, rows[::-1]):
            x, y = max(left, key=b.mkey), max(right, key=b.mkey)
            if y == h and b.mkey(x) > order and b.mkey(x)[:2] == order[:2]:
                if any(m != h and b.mkey(m)[:2] == order[:2] for m in right):
                    return True
    return False


def lower_difference(graph, placements, admitted):
    image = b.normalize_graph(*graph)
    if not image:
        return None
    rows = []
    head = None
    for parent, pattern, where in placements:
        row = direct.attach(parent, pattern, graph, *where)
        actual = max(row, key=b.mkey, default=None)
        if actual not in image or not admitted(actual) or (rows and actual != head):
            return None
        rows.append(row)
        head = actual
    left, right = rows
    difference = p.subtract(left, left[head], right, right[head])
    if not difference or b.mkey(max(difference, key=b.mkey))[:2] >= b.mkey(head)[:2]:
        return None
    return head, rows, difference


def prepare_tail(engine, row, head):
    tail = dict(row)
    coefficient = tail.pop(head)
    reduced, denominator, steps = engine.reduce(tail, trace=True)
    return {**reduced, head: b.pmul(coefficient, denominator)}, steps


class CancellationConstruction(model.ReducedMinimalConstruction):
    ordered = False
    raw_bound = None

    def __init__(self, *args, **kwargs):
        # Persist the actual search settings in the checkpoint, including when
        # a resumed process starts with different command-line defaults.
        self.ordered = type(self).ordered
        self.raw_bound = type(self).raw_bound
        self.cancellation_dependencies = defaultdict(set)
        self.cancellation_examples = {}
        super().__init__(*args, **kwargs)

    def presentation_event(self, pid, kind):
        super().presentation_event(pid, kind)
        if kind == 'update':
            for stamp in self.cancellation_dependencies.pop(pid, ()):
                if stamp in self.pair_done:
                    self.pair_done.remove(stamp)
                    self.schedule_parent(stamp[0])

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            revision='rejected_minimal_contraction_cancellations',
            cancellation_seeds='ordered x,h,y' if self.ordered else 'all rejected minimal placements',
            cancellation_raw_bracket_cap=self.raw_bound or self.overlap_degree_cap,
            spectator_context_limit='connected spectator brackets through the cancellation raw bracket cap',
            cancellation_test='nonzero raw difference strictly below the common unbolded product')

    def compare_tails(self, stamp, seed, graph, placements, terms, head, raw):
        prepared = [prepare_tail(self.engine, row, head) for row in raw]
        dependencies = []
        for (_, steps), (parent, _, _) in zip(prepared, placements):
            used = {parent['id']}
            for step in steps:
                used.update(self.source_parents(step['source']))
            for dep in used:
                if self.engine.parents[dep]['raw'] is None:
                    self.cancellation_dependencies[dep].add(stamp)
            dependencies.append(used)
        a, z = [pair[0] for pair in prepared]
        difference = p.subtract(a, a[head], z, z[head])
        if (stamp, bool(difference)) not in self.cancellation_examples:
            self.cancellation_examples[stamp, bool(difference)] = dict(
                parents=[parent['id'] for parent, _, _ in placements], terms=terms,
                parent_versions=[stamp[1], stamp[3]], minimal_graph=seed, common_graph=graph,
                placements=[where for _, _, where in placements], common_LM=head,
                contextual_identities=raw, prepared_identities=[a, z],
                reductions=[steps for _, steps in prepared], prepared_difference=difference)
        if not difference:
            self.stats['equal_prepared_RHSs'] += 1
            return
        self.stats['unequal_prepared_RHSs'] += 1
        origin = dict(parents=[parent['id'] for parent, _, _ in placements],
                      terms=terms, minimal_graph=seed, common_graph=graph, cancellation_search=True)
        ids = []
        for index, (parent, pattern, where) in enumerate(placements):
            row, steps = prepared[index]
            source = dict(parent=parent['id'], parent_revision=parent['revision'],
                          kind='prepared-contraction', pattern_term=terms[index], pattern=pattern,
                          direct_embedding=True, common_graph=graph, selected_edges=where[0],
                          port_map=where[1], unprepared_identity=raw[index],
                          preparation_steps=steps, equivalent_parent_ids=sorted(dependencies[index]))
            ids.append(self.register_route(head, row, source, origin))
        # Registration may already have compared these two. A third pool
        # reference is sufficient only if their prepared difference is covered.
        if p.encode(p.primitive(difference)[0]) not in self.tasks:
            self.queue_route_difference(head, *ids)

    def run(self):
        result = super().run()
        minimal.c.bp.save(self.out/'cancellation_examples.json',
                          list(self.cancellation_examples.values()))
        return result

    def accepts_placement(self, image, rows):
        return rejected_seed(image, rows, self.ordered)

    def candidate_graphs(self, seed, placements, bound):
        return decorations(seed, self.n, bound)

    check_difference = staticmethod(lower_difference)

    def process_capped_pair(self, item):
        _, i, j, stamp = item
        was_done = stamp in self.pair_done
        super().process_capped_pair(item)
        if was_done or stamp not in self.pair_done:
            return
        parents = [self.engine.parents[k] for k in (i, j)]
        bound = self.report_options['cancellation_raw_bracket_cap']
        for ti, left in self.engine.parent_patterns(parents[0]):
            for tj, right in self.engine.parent_patterns(parents[1]):
                if max(len(left[1]), len(right[1])) > bound:
                    continue
                for seed, _, ap, zp, _, keys in minimal.minimal_frames(left, right):
                    if len(seed[1]) > bound:
                        continue
                    placements = [(parents[0], left, ap), (parents[1], right, zp)]
                    if i == j and ti == tj and ap == zp:
                        continue
                    rows = [self.direct_route(pid, t, pattern, seed, where, key)[0]
                            for (parent, pattern, where), pid, t, key in
                            zip(placements, (i, j), (ti, tj), keys)]
                    if not self.accepts_placement(b.normalize_graph(*seed), rows):
                        continue
                    self.stats['cancellation_seeds_examined'] += 1
                    for graph in self.candidate_graphs(seed, placements, bound):
                        self.stats['cancellation_contexts_examined'] += 1
                        self.control()
                        found = self.check_difference(graph, placements, self.admitted_head)
                        if found is None:
                            continue
                        head, raw, _ = found
                        self.stats['nonzero_raw_lower_differences'] += 1
                        self.compare_tails(stamp, seed, graph, placements, (ti, tj), head, raw)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--ordered-seeds', action='store_true')
    parser.add_argument('--raw-bracket-cap', type=int)
    options, remaining = parser.parse_known_args()
    if options.raw_bracket_cap is not None and options.raw_bracket_cap < 1:
        parser.error('raw bracket cap must be positive')
    CancellationConstruction.ordered = options.ordered_seeds
    CancellationConstruction.raw_bound = options.raw_bracket_cap
    sys.argv[1:] = remaining
    minimal.sharing.install()
    CancellationConstruction.entrypoint = str(Path(__file__).resolve())
    minimal.baseline.timed.base.compact.main(runner_class=CancellationConstruction)
