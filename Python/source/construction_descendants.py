"""Reusable oriented contextual identities, separate from the independent parents."""
from collections import Counter
from contextlib import contextmanager

import run_minimal_contextual_reduced as model

b, p = model.b, model.p


def dependencies(source):
    ids = set(source.get('equivalent_parent_ids', ()))
    ids.add(source['parent'])
    for field in ('momentum_steps', 'preparation_steps'):
        for step in source.get(field, ()):
            ids.update(dependencies(step['source']))
    return ids


class Descendants:
    def __init__(self):
        self.by_head = {}
        self.parent_values = {}
        self.counts = Counter()
        self.first_cross_pair_hit = None

    def save(self, row, source, parents, origin):
        if not row or source.get('saved_descendant') or source['kind'] == 'contextually-prepared-product':
            return
        pid = source['parent']
        parent = parents[pid]
        if parent['family'] == 'M' and not source.get('preparation_steps'):
            return
        if source['kind'] == 'derived-product':
            return
        primitive, factor, scale = p.primitive(row)
        head = max(primitive, key=b.mkey)
        if not head:
            return
        keep_context = b.mono(head + factor) != max(row, key=b.mkey)
        if keep_context:
            # Dividing the common tensor factor changed the orientation.
            # Keep the witnessed application at its original tensor input.
            primitive, scale = b.primitive(row)
            head, factor = max(primitive, key=b.mkey), ()
        key = p.encode(primitive)
        version = pid, parent['revision']
        if version not in self.parent_values:
            self.parent_values[version] = p.encode(p.primitive(parent['row'])[0])
        if key == self.parent_values[version]:
            return
        revisions = tuple(sorted((i, parents[i]['revision']) for i in dependencies(source)))
        records = self.by_head.setdefault(head, {})
        identifier = pid, revisions, key
        if identifier not in records:
            proof = dict(source, saved_descendant=True, parent_revisions=revisions,
                         equivalent_parent_ids=[i for i, _ in revisions],
                         descendant_factor=factor, descendant_scale=scale)
            if keep_context:
                proof['keep_full_context'] = True
            records[identifier] = primitive, proof, origin
            self.counts['stored'] += 1

    def lookup(self, mon, parents, excluded, origin, first_only):
        found = []
        for row, source, saved_at in self.by_head.get(mon, {}).values():
            if any(i in excluded or i >= len(parents) or not parents[i]['active']
                   or parents[i]['revision'] != rev for i, rev in source['parent_revisions']):
                continue
            if first_only:
                self.counts['first_application_hits'] += 1
                if saved_at != origin:
                    self.counts['hits_from_another_task'] += 1
                    if (self.first_cross_pair_hit is None and saved_at[0] == origin[0] == 'pair'):
                        self.first_cross_pair_hit = dict(saved_at=saved_at, used_at=origin,
                            head=mon, identity=row, parent=source['parent'])
            found.append((row, source))
            if first_only:
                break
        return found

    def records(self, parents):
        for records in self.by_head.values():
            for row, source, _ in records.values():
                if all(parents[i]['active'] and parents[i]['revision'] == rev
                       for i, rev in source['parent_revisions']):
                    yield dict(identity=row, source=source)


class DescendantReducer(model.ReducedContextualReducer):
    def replace_parent(self, pid, row, proof):
        if hasattr(self, 'collect_before_revision'):
            self.collect_before_revision()
        return super().replace_parent(pid, row, proof)

    @contextmanager
    def without_parent(self, pid):
        saved = self.excluded
        self.excluded = saved | {pid}
        try:
            with super().without_parent(pid):
                yield
        finally:
            self.excluded = saved

    def _prepare_for_input(self, row, mon, source):
        prepared = super()._prepare_for_input(row, mon, source)
        if prepared and hasattr(self, 'descendants'):
            self.descendants.save(*prepared, self.parents, self.descendant_origin)
        return prepared

    def actions(self, mon, first_only=False):
        if not hasattr(self, 'descendants'):
            return super().actions(mon, first_only)
        cached = self.descendants.lookup(mon, self.parents, self.excluded,
                                         self.descendant_origin, first_only)
        if first_only and cached:
            return cached
        actions = super().actions(mon, first_only)
        if self.excluded and any(self.excluded & dependencies(s) for _, s in actions):
            if first_only:
                actions = super().actions(mon, False)
            actions = [(r, s) for r, s in actions if not self.excluded & dependencies(s)]
            if first_only:
                return actions[:1]
        if not cached:
            return actions
        seen = {p.encode(row) for row, _ in actions}
        result = list(actions)
        for row, source in cached:
            key = p.encode(row)
            if key not in seen:
                seen.add(key)
                result.append((row, source))
        return result


class PooledDescendantReducer(DescendantReducer):
    """Reuse a preparation when the ordinary matcher requests that same identity."""

    def actions(self, mon, first_only=False):
        return model.ReducedContextualReducer.actions(self, mon, first_only)

    def _prepare_for_input(self, row, mon, source):
        # Only a target below the raw LM requires a search through other rules.
        if max(row, key=b.mkey) == mon:
            return super()._prepare_for_input(row, mon, source)
        key = (source['parent'], mon, p.encode(row))
        saved = self.preparation_cache.get(key)
        if saved:
            prepared, revisions, origin = saved
            if all(i not in self.excluded and i < len(self.parents) and self.parents[i]['active']
                   and self.parents[i]['revision'] == rev for i, rev in revisions):
                self.descendants.counts['reused_preparations'] += 1
                if origin != self.descendant_origin:
                    self.descendants.counts['preparations_reused_in_another_task'] += 1
                return prepared
        prepared = super()._prepare_for_input(row, mon, source)
        if prepared:
            revisions = tuple((i, self.parents[i]['revision']) for i in dependencies(prepared[1]))
            self.preparation_cache[key] = prepared, revisions, self.descendant_origin
        return prepared
