"""Minimal-overlap experiment that also checks encountered contextual routes.

An ambiguity found while preparing/reducing an input is inserted into the same
route pool used for supplied minimal parent overlaps.  This version changes no
reference source files and reports contextual route checks separately.
At the S32/S51 overlap in the saved (4,6) run, the S-polynomial reduces
through Q, which this reducer constructs on demand from those contextual
parent identities. This is an operational reduction under the dynamic
contextual prescription, not a certificate that a frozen parent-only list
contains every needed prepared application. Results are experimental.
"""
from pathlib import Path

import run_minimal_contextual as base
import shared_dependency_storage as sharing


b, p = base.b, base.p


class ContextualPairReducer(base.ContextualReducer):
    def _actions(self, mon, first_only=False):
        actions = super()._actions(mon, first_only=False)
        if len(actions) > 1 and hasattr(self, 'observe_contextual_actions'):
            self.observe_contextual_actions(mon, actions)
        return actions[:1] if first_only else actions


class MinimalContextualPairConstruction(base.MinimalContextualConstruction):
    def __init__(self, n, degree, out, *args, **kwargs):
        super().__init__(n, degree, out, *args, **kwargs)
        self.engine.__class__ = ContextualPairReducer
        self.engine.observe_contextual_actions = self.observe_contextual_actions

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            revision='minimal_overlaps_plus_encountered_contextual_pairs_experiment',
            contextual_ambiguities='Queue S-polynomials of distinct prepared actions encountered during reduction',
            completeness='benchmark comparison only; unvisited contexts not certified')

    def observe_contextual_actions(self, mon, actions):
        if p.degree(mon) > self.overlap_degree_cap:
            self.stats['encountered_contextual_pairs_above_cap'] += 1
            return
        self.stats['encountered_contextual_inputs_with_alternatives'] += 1
        origin = {'encountered_during_reduction': True,
                  'input_degree': p.degree(mon)}
        for row, source in actions:
            if row and max(row, key=b.mkey) == mon:
                self.register_route(mon, row, source, origin)


if __name__ == '__main__':
    sharing.install()
    MinimalContextualPairConstruction.entrypoint = str(Path(__file__).resolve())
    base.baseline.timed.base.compact.main(
        runner_class=MinimalContextualPairConstruction)
