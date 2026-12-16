"""Rebuild the finite example tables from parent catalogs and check exact coordinates."""
import hashlib
import json
from pathlib import Path
from run_minimal_contextual_reduced import ReducedContextualReducer, minimal, p, b
from unbolded_rule_groups import rule_group

ROOT = Path(__file__).resolve().parents[2]
bp = minimal.bp

def build(n, examples):
    catalog = ROOT / "Catalogs" / {4: "n4_d8.json", 5: "n5_d10.json"}[n]
    native = ROOT / "Mathematica" / f"NativeRules_n{n}.json"
    engine = minimal.c.base.load_strict(json.loads(catalog.read_bytes()))
    engine.__class__ = ReducedContextualReducer
    entries = {}
    for ex in examples:
        row = bp.read_row(ex["input"])
        reduced, den, steps = engine.reduce(row, trace=True)
        expected_den = dict((tuple(e),c) for e,c in ex["denominator"])
        assert not p.subtract(reduced,den,bp.read_row(ex["output"]),expected_den)
        print(ex["name"], len(reduced), len(steps), flush=True)
        pending = list(row)
        while pending:
            mon = pending.pop()
            if mon in entries:
                continue
            acts = engine.actions(mon, first_only=True)
            actions = []
            if acts:
                identity, source = acts[0]
                assert max(identity,key=b.mkey)==mon
                actions.append(dict(group=rule_group(identity), identity=bp.serial(identity),
                                    source=dict(source, python_prepared_application=True)))
                pending.extend(term for term in identity if term != mon)
            entries[mon] = dict(monomial=mon, actions=actions)
    data=dict(format="MassiveTensorPrepared-1", particles=n, order_bound=b.ORDER_BOUND,
              parent_sha256=hashlib.sha256(native.read_bytes()).hexdigest(),
              parent_records=sum(parent["active"] for parent in engine.parents), scope="Displayed notebook examples and their decreasing replacements",
              entries=list(entries.values()), examples=examples)
    folder=native.parent/f"sample_data_n{n}"
    folder.mkdir(exist_ok=True)
    (folder/"PreparedApplications.json").write_text(json.dumps(bp.serial(data),separators=(",",":")),encoding="utf8")

if __name__=="__main__":
    cases=json.loads((ROOT/"examples"/"reference.json").read_bytes())
    for n in (4,5):
        build(n,[ex for ex in cases if ex["particles"]==n])
