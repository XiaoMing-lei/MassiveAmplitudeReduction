"""Export active n-point parents and their ordered slots to Wolfram Language.

Run with no arguments to rebuild all four native catalogs. After exporting,
run prepare_examples.py to bind the sample application tables to the new files.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from run_minimal_contextual_reduced import ReducedContextualReducer, minimal
import indexed_derivation as lift

ROOT = Path(__file__).resolve().parents[2]
FILES = ("n3_d6", "n4_d8", "n5_d10", "n6_indexed")


def graph1(graph):
    labels, brackets, pairs = graph
    return [labels, [[x+1, y+1, c] for x, y, c in brackets],
            [[x+1, y+1] for x, y in pairs]]


def masses(terms, n):
    for powers, _ in terms:
        if len(powers) < n or any(powers[n:]):
            raise ValueError("Incompatible mass dimension")
    return [[powers[:n], a] for powers, a in terms]


def export(source, target):
    payload = source.read_bytes()
    data = json.loads(payload)
    engine = minimal.c.base.load_strict(data)
    engine.__class__ = ReducedContextualReducer
    n = data["summary"]["particles"]
    parents = []
    for p in engine.parents:
        if not p["active"]:
            continue
        original = p['raw'] is not None
        row = [[m, masses(c, n)] for m, c in minimal.bp.serial(p["row"])]
        entry = dict(id=p["id"], family=p["family"], labels=p["labels"],
                     original=original, row=row, patterns=[])
        if not original:
            if not lift.fixed_slots(p):
                raise ValueError(f"Parent {p['id']} has no ordered derivation")
            record = p["indexed_primitive"]
            opened = lift.unpack(record)
            heads = dict(lift.named_heads(opened))
            if opened.project() != minimal.bp.poly_scale(p['row'], {lift.b.ZERO:record['denominator']}):
                raise ValueError(f"Incorrect indexed projection for parent {p['id']}")
            terms = []
            for t in opened.terms:
                # Bare epsilon factors are represented by same-leg brackets
                # with their auxiliary mass divided out.
                co = t.coefficient
                ll, bb, _ = t.graph
                for k in t.epsilon_brackets:
                    co = lift.b.pmul(co, lift.b.mass(ll[bb[k][0]], -1))
                terms.append([graph1(t.graph), [j+1 for j in t.slots], masses(list(co.items()), n)])
            entry.update(ordered_terms=terms, denominator=record["denominator"])
        for ti, pattern in engine.parent_patterns(p):
            pat = dict(term=ti, graph=graph1(pattern))
            if not original:
                # ports[k] is the vertex to which slot k of every summand attaches.
                pivot = max(lift.b.normalize_graph(*pattern), key=lift.b.mkey)
                ref = lift.ordered(pattern)
                ports = [None] * len(opened.legs)
                for i, j in zip(lift.slot_order(ref, pivot), heads[pivot], strict=True):
                    ports[j] = 1 + ref.terms[0].slots[i]
                assert ti < 0 and tuple(pattern[0][v-1] for v in ports) == opened.legs
                pat["ports"] = ports
            entry["patterns"].append(pat)
        if not original and len(entry['patterns']) != len(heads):
            raise ValueError(f"Missing pattern for parent {p['id']}")
        parents.append(entry)
    assert len(parents) == data["summary"]["parents"]
    native = dict(format="MassiveTensorParents-2", particles=n,
                  order_bound=2*data["summary"]["degree"],
                  source_sha256=hashlib.sha256(payload).hexdigest(), parents=parents)
    target.write_bytes(json.dumps(native, separators=(",", ":")).encode("ascii"))
    print(f"{n} legs, {len(parents)} parents, {sum(not r['original'] for r in parents)} ordered derived identities")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        # The order and mass arithmetic are configured separately at each n.
        for n, name in enumerate(FILES, 3):
            subprocess.run([sys.executable, __file__, ROOT/"Catalogs"/(name+".json"),
                            ROOT/"Mathematica"/f"NativeRules_n{n}.json"], check=True)
    elif len(sys.argv) == 3:
        export(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        raise SystemExit("Usage: python export_native.py [SOURCE TARGET]")
