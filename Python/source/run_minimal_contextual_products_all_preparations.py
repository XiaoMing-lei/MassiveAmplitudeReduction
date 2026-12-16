"""Isolated experiment: search alternative contextual preparations.

The product-aware matcher discovers applications on proper tensor blocks.
This variant also explores competing decreasing reductions of terms above the
queried monomial. A preparation that cancels the queried term does not rule out
another preparation that makes it the actual leading monomial. Search limits
raise an error instead of silently declaring the term irreducible.
"""
from collections import deque
from pathlib import Path

import run_minimal_contextual_products as prior


b, p = prior.b, prior.p


class AllPreparationContextualReducer(prior.ProductAwareContextualReducer):
    preparation_state_limit = 4096

    def _prepare_for_input(self, row, mon, source):
        excluded = p.encode(p.primitive(row)[0])
        pending = deque([(dict(row), ())])
        visited = set()
        while pending:
            current, steps = pending.popleft()
            key = p.encode(p.primitive(current)[0]) if current else ()
            if key in visited:
                continue
            visited.add(key)
            if len(visited) > self.preparation_state_limit:
                raise RuntimeError('Contextual preparation search limit reached')
            if not current:
                continue
            high = max(current, key=b.mkey)
            if b.mkey(high) <= b.mkey(mon):
                if high != mon or mon not in current:
                    continue
                dependencies = {source['parent']}
                for step in steps:
                    other = step['source']
                    dependencies.update(other.get('equivalent_parent_ids',
                                                  [other['parent']]))
                prepared_source = {
                    **source,
                    'kind': 'contextually-prepared-application',
                    'equivalent_parent_ids': sorted(dependencies),
                    'preparation_steps': list(steps),
                    'unprepared_identity': row,
                    'not_an_additional_parent': True,
                    'alternative_preparations_examined': len(visited),
                }
                return current, prepared_source
            options = [
                (identity, other) for identity, other in
                self.actions(high, first_only=False)
                if p.encode(p.primitive(identity)[0]) != excluded
            ]
            for identity, other in options:
                step = {
                    'input': high,
                    'identity': identity,
                    'source': other,
                    'input_coefficient': current[high],
                    'leading_coefficient': identity[high],
                }
                reduced = p.subtract(current, current[high], identity,
                                     identity[high])
                pending.append((reduced, steps + (step,)))
        return None


class AllPreparationPairConstruction(prior.ProductAwarePairConstruction):
    def __init__(self, n, degree, out, *args, **kwargs):
        super().__init__(n, degree, out, *args, **kwargs)
        self.engine.__class__ = AllPreparationContextualReducer

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            revision='minimal_contextual_pairs_all_preparations_experiment',
            preparation_search='Explore all decreasing larger-term choices up to explicit state cap',
            completeness='experimental; an exhausted state cap is a coverage failure',
        )


if __name__ == '__main__':
    prior.prior.sharing.install()
    AllPreparationPairConstruction.entrypoint = str(Path(__file__).resolve())
    prior.prior.base.baseline.timed.base.compact.main(
        runner_class=AllPreparationPairConstruction)
