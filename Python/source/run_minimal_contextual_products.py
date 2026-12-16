"""Isolated experiment: retain prepared contextual applications under products.

The preceding contextual reducer can prepare a rule on a proper tensor block
but fail to rediscover its decreasing product when queried from a frozen
catalog. This version recursively asks about proper subproducts, multiplies
their prepared applications by the untouched factors, and checks the actual
leading monomial of each complete product identity. Prepared rules such as
Q may be derived on demand from original contextual identities. This fixes
an application-lookup gap, but a finite sample of reductions is not a proof
that all allowed contexts are covered.
"""
from itertools import combinations
from pathlib import Path

import run_minimal_contextual_pairs as prior


b, p = prior.b, prior.p


class ProductAwareContextualReducer(prior.ContextualPairReducer):
    def _actions(self, mon, first_only=False):
        actions = list(super()._actions(mon, first_only=False))
        seen = {p.encode(p.primitive(row)[0]) for row, _ in actions}
        blocks_seen = set()
        for size in range(1, len(mon)):
            for selected in combinations(range(len(mon)), size):
                block = tuple(mon[index] for index in selected)
                if block in blocks_seen:
                    continue
                blocks_seen.add(block)
                rest = p.quotient(mon, block)
                if rest is None:
                    continue
                for row, source in self.actions(block, first_only=False):
                    if not (source.get('saved_descendant') or source.get('preparation_steps') or
                            source.get('prepared_product')):
                        continue
                    whole = p.multiply(row, b.mono(rest))
                    if not whole or max(whole, key=b.mkey) != mon:
                        continue
                    key = p.encode(p.primitive(whole)[0])
                    if key in seen:
                        continue
                    seen.add(key)
                    product_source = {**source,
                                      'kind': 'contextually-prepared-product',
                                      'prepared_product': True,
                                      'product_factor': rest,
                                      'product_block': block}
                    actions.append((whole, product_source))
                    self.stats['prepared_products_recovered'] += 1
        self.action_cache[(self.version, mon, False)] = actions
        if len(actions) > 1 and hasattr(self, 'observe_contextual_actions'):
            self.observe_contextual_actions(mon, actions)
        return actions[:1] if first_only else actions


class ProductAwarePairConstruction(prior.MinimalContextualPairConstruction):
    def __init__(self, n, degree, out, *args, **kwargs):
        super().__init__(n, degree, out, *args, **kwargs)
        self.engine.__class__ = ProductAwareContextualReducer

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            revision='minimal_contextual_pairs_with_prepared_product_lookup',
            application='Prepare proper subblocks and check decreasing product identities',
            completeness='experimental; requires independent overlap audit')


if __name__ == '__main__':
    prior.sharing.install()
    ProductAwarePairConstruction.entrypoint = str(Path(__file__).resolve())
    prior.base.baseline.timed.base.compact.main(
        runner_class=ProductAwarePairConstruction)
