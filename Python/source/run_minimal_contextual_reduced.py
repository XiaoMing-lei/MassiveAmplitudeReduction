"""Minimal parent construction with alternative preparations and RHS comparison."""
from collections import deque
from pathlib import Path

import run_minimal_contextual as minimal
import run_minimal_contextual_products_all_preparations as previous
from open_tensor import OpenTensor

b, p = minimal.b, minimal.p


def row_key(row):
    # Only coefficient content may be divided out in a fixed context.
    return p.encode(b.primitive(row)[0])


class ReducedContextualReducer(previous.AllPreparationContextualReducer):
    def indexed_parent_numerator(self, pid):
        """Ordered identity, common tensor factor of its symmetric projection, and scalar denominator."""
        from indexed_derivation import unpack
        record = self.parents[pid]['indexed_numerator']
        return unpack(record), minimal.bp.freeze(record['factor']), record['denominator']

    def reduce_open(self, tensor, **options):
        """Reduce every ordered-slot tensor component with this catalog."""
        return tensor.reduce(self, **options)

    def _actions(self, mon, first_only=False):
        if first_only:
            key = (self.version, mon, False)
            if key in self.action_cache:
                return self.action_cache[key][:1]
            direct = minimal.c.old.QueueReducer._actions(self, mon, first_only=False)
            if direct:
                # A direct match answers this reduction query. Do not expose
                # the partial list as a complete all-applications lookup.
                del self.action_cache[key]
                return direct[:1]
        return super()._actions(mon, first_only)

    def _prepare_for_input(self, row, mon, source):
        target_order = b.mkey(mon)
        excluded = row_key(row)
        def upper_part(relation):
            return {m: c for m, c in relation.items() if b.mkey(m) >= target_order}
        seen = {row_key(upper_part(row))}
        pending = deque([(row, ())])
        while pending:
            current, path = pending.popleft()
            high = max(current, key=b.mkey)
            if high == mon:
                deps = {source['parent']}
                for step in path:
                    other = step['source']
                    deps.update(other.get('equivalent_parent_ids', [other['parent']]))
                return current, dict(source, kind='contextually-prepared-application',
                                     equivalent_parent_ids=sorted(deps),
                                     preparation_steps=list(path), unprepared_identity=row,
                                     not_an_additional_parent=True)
            for relation, other in self.actions(high, first_only=False):
                if row_key(relation) == excluded:
                    continue
                reduced = p.subtract(current, current[high], relation, relation[high])
                # If no term at or above the target survives, strict decrease
                # forbids its recovery on this branch.
                upper = upper_part(reduced)
                if not upper:
                    self.stats['preparations_below_target'] += 1
                    continue
                # This is an existence query. Equal upper parts have the
                # same possible continuations down to mon. Keep a full
                # witness for the first. Lower tails must remain distinct
                # when auditing S-polynomials between applications.
                key = row_key(upper)
                if key in seen:
                    continue
                seen.add(key)
                if len(seen) > self.preparation_state_limit:
                    raise RuntimeError('Contextual preparation search limit reached')
                step = dict(input=high, identity=relation, source=other,
                            input_coefficient=current[high], leading_coefficient=relation[high])
                pending.append((reduced, path + (step,)))
        return None

    def actions(self, mon, first_only=False):
        # Keep every indexed presentation available to nested preparation.
        # The inherited action_cache stores only these raw witnesses.
        if getattr(self, '_inside_lookup', False):
            return super().actions(mon, first_only)
        self._inside_lookup = True
        try:
            actions = super().actions(mon, first_only)
            if first_only or len(actions) < 2 or getattr(self, '_allow_exclusions', False):
                return actions
            return self.distinct_applications(mon, actions)
        finally:
            self._inside_lookup = False

    def reduce(self, row, *args, **kwargs):
        if isinstance(row, OpenTensor):
            return {pairs: self.reduce(component, *args, **kwargs)
                    for pairs, component in row.components()}
        # A caller excluding a particular identity must see surviving aliases.
        saved = getattr(self, '_allow_exclusions', False)
        self._allow_exclusions = saved or bool(kwargs.get('excluded_identities')
                                               or (len(args) > 4 and args[4]))
        try:
            return super().reduce(row, *args, **kwargs)
        finally:
            self._allow_exclusions = saved

    def distinct_applications(self, mon, actions):
        groups = {}
        kept = []
        for row, source in actions:
            tail = dict(row)
            pivot = tail.pop(mon)
            reduced, denominator, _ = self.reduce(tail)
            # Two monic RHSs agree iff their numerators cross-multiply
            # equally. No division by a tensor monomial is allowed here.
            scale = b.pmul(pivot, denominator)
            support = tuple(sorted(reduced))
            bucket = groups.setdefault(support, [])
            for other, other_scale in bucket:
                if all(b.pmul(c, other_scale) == b.pmul(other[m], scale)
                       for m, c in reduced.items()):
                    self.stats['duplicate_reduced_applications'] += 1
                    break
            else:
                bucket.append((reduced, scale))
                kept.append((row, source))
        return kept


class ReducedMinimalConstruction(minimal.MinimalContextualConstruction):
    def __init__(self, *args, **kwargs):
        minimal.baseline.timed.base.compact.original.DISPOSABLE.add('_full_context_embeddings')
        super().__init__(*args, **kwargs)
        self.engine.__class__ = ReducedContextualReducer

    @classmethod
    def restore(cls, out):
        task = super().restore(out)
        task.engine.__class__ = ReducedContextualReducer
        vars(task.engine).pop('_full_context_embeddings', None)
        return task

    def set_scope(self):
        super().set_scope()
        self.report_options.update(application='alternative preparations and normalized RHS comparison')


if __name__ == '__main__':
    import argparse
    import json
    import sys
    from run_prepared_overlaps import ArchivedOpenIndexConstruction

    select = argparse.ArgumentParser(add_help=False)
    select.add_argument('--open-indices', action='store_true',
                        help='Use minimal opposite-chirality overlaps with labelled tensor derivations.')
    if any(arg in ('-h', '--help') for arg in sys.argv[1:]):
        select.print_help()
    options, sys.argv[1:] = select.parse_known_args()
    runner = ArchivedOpenIndexConstruction if options.open_indices else ReducedMinimalConstruction
    if '--resume' in sys.argv:
        paths = argparse.ArgumentParser(add_help=False)
        paths.add_argument('--out', required=True, type=Path)
        selected, _ = paths.parse_known_args()
        scope = json.loads((selected.out / 'progress.json').read_bytes())
        expected_revision = runner.revision if options.open_indices else 'minimal_overlaps_contextual_elimination_experiment'
        if bool(scope.get('open_indices')) != options.open_indices or scope.get('revision') != expected_revision:
            select.error('Index convention or search policy differs from the checkpoint.')
    minimal.sharing.install()
    runner.entrypoint = str(Path(__file__).resolve())
    minimal.baseline.timed.base.compact.main(runner_class=runner, select_overlap_degree=True)
