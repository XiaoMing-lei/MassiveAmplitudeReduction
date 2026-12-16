"""Replay derivations on labelled slots. Only legacy archives use polarization."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import lcm

import direct_tensor_overlaps as direct
from open_tensor import OpenTensor, OpenTerm, free_vertices

b, bp, p = (direct.b, direct.bp, direct.p)


def fixed_slots(parent):
    return (parent.get('indexed_primitive') or {}).get('fixed_slots', False)


def named_heads(tensor):
    """Select the maximal layer on the full ordered support, including free epsilons."""
    row = tensor.named_row()
    if not row:
        raise ValueError('Empty ordered parent')
    def shape(m):
        return tuple(u for u, _, _ in m if u[1] != 2)
    layer = max(b.mkey(shape(m))[:2] for m in row)
    heads = {}
    for m in row:
        mon = shape(m)
        if b.mkey(mon)[:2] != layer:
            continue
        # The physical matcher has one graph per bracket product and wiring.
        # Refuse an unrepresentable indexed head instead of coalescing slots.
        if len(mon) != len(m) or mon in heads:
            raise ValueError('A leading free epsilon or multiple labelled copies require distinct matching graphs')
        chains = sorted(m, key=lambda item: item[0][2:])
        heads[mon] = tuple(k for u,i,j in chains if u[1] == 0 for k in (i,j))
    return [(m, heads[m]) for m in sorted(heads, key=b.mkey, reverse=True)]


def symmetric_row(tensor):
    return tensor.project()


def ordered(graph, coefficient=None):
    ports = tuple(sorted(free_vertices(graph), key=lambda v: (graph[0][v], v)))
    return OpenTensor.from_graph(graph, ports, coefficient)


def reorder(tensor, order):
    return OpenTensor(tuple(tensor.legs[i] for i in order),
                      (OpenTerm(t.coefficient, t.graph, tuple(t.slots[i] for i in order),
                                t.epsilon_brackets) for t in tensor.terms))


def slot_order(tensor, pivot):
    """Align equal factors and their canonical chain ends at the cancelled monomial."""
    for term in tensor.terms:
        if pivot not in b.normalize_graph(*term.graph):
            continue
        labels, edges, links = term.graph
        neighbour = {v: (w, c) for x, y, c in edges for v, w in ((x, y), (y, x))}
        paired = {v: w for x, y in links for v, w in ((x, y), (y, x))}
        todo = set(term.slots)
        chains = []
        while todo:
            first = min(todo)
            v = first
            legs, colors = ([labels[v]], [])
            while True:
                w, color = neighbour[v]
                colors.append(color)
                legs.append(labels[w])
                if w not in paired:
                    break
                v = paired[w]
            todo.difference_update((first,w))
            # Strip determinants exactly as normalize_unit does, retaining the
            # identity of both external slots, including equal particle labels.
            while True:
                j = next((i for i in range(len(colors)) if legs[i] == legs[i + 1]), None)
                if j is not None:
                    del legs[j]
                    del colors[j]
                    continue
                j = next((i for i in range(1, len(colors)) if colors[i - 1] == colors[i]), None)
                if j is None:
                    break
                del legs[j]
                del colors[j]
            unit = (tuple(legs), tuple(colors))
            rev = (unit[0][::-1], unit[1][::-1])
            if rev < unit:
                chains.append((rev,w,first))
            else:
                chains.append((unit,first,w))
        ends = [v for _, x, y in sorted(chains) for v in (x, y)]
        return tuple((term.slots.index(v) for v in ends))
    raise ValueError('No labelled occurrence of the recorded pivot')


def normalized(tensor, target):
    """Recover the graph orientation and mass content of a recorded monic identity."""
    row = symmetric_row(tensor)
    if not target or row.keys() != target.keys():
        raise ValueError('Indexed substitution has a different symmetric support')
    head = max(target, key=b.mkey)
    i, j = (min(row[head]), min(target[head]))
    scale = {tuple((y - x for x, y in zip(i, j))): Fraction(target[head][j], row[head][i])}
    if any((b.pmul(co, scale) != target[m] for m, co in row.items())):
        raise ValueError('Indexed substitution has a different symmetric polynomial')
    return tensor.scaled(scale)


def subgraph(graph, keep):
    labels, edges, links = graph
    ports = sorted(keep)
    remap = {v: i for i, v in enumerate(ports)}
    return ((tuple(labels[v] for v in ports),
             tuple((remap[x],remap[y],c) for x,y,c in edges if x in keep),
             tuple((remap[x],remap[y]) for x,y in links if x in keep)),remap)


def remove_spectator(tensor, factor):
    """Divide a disconnected unit only when it occupies the same labelled slots in every term."""
    matches = []
    for term in tensor.terms:
        labels, edges, links = term.graph
        adj = [[] for _ in labels]
        for i, j in [(i, j) for i, j, c in edges] + list(links):
            adj[i].append(j)
            adj[j].append(i)
        remaining = set(range(len(labels)))
        found = {}
        while remaining:
            todo = [next(iter(remaining))]
            connected = set()
            while todo:
                v = todo.pop()
                if v in connected:
                    continue
                connected.add(v)
                todo.extend(adj[v])
            remaining -= connected
            graph, _ = subgraph(term.graph, connected)
            row = b.normalize_graph(*graph)
            if row.keys() != {(factor,)}:
                continue
            coeff = row[factor,]
            if coeff not in (b.ONE, {b.ZERO: -1}):
                continue
            slots = tuple((i for i, v in enumerate(term.slots) if v in connected))
            found[slots] = (connected, coeff)
        matches.append(found)
    common = set.intersection(*(set(m) for m in matches))
    if not common:
        raise ValueError('No common labelled spectator in the indexed numerator')
    slots = min(common)
    keep = [i for i in range(len(tensor.legs)) if i not in slots]
    terms = []
    for t, found in zip(tensor.terms, matches):
        excluded, sign = found[slots]
        graph, remap = subgraph(t.graph, set(range(len(t.graph[0]))) - excluded)
        terms.append(OpenTerm(b.pmul(t.coefficient,sign),graph,tuple(remap[t.slots[i]] for i in keep)))
    return OpenTensor([tensor.legs[i] for i in keep], terms)


def with_spectators(tensor, target):
    row = symmetric_row(tensor)
    if not row:
        raise ValueError('Zero projection at a nonzero reduction step')
    rest = p.quotient(max(target, key=b.mkey), max(row, key=b.mkey))
    if rest is None:
        excess = Counter(max(row, key=b.mkey)) - Counter(max(target, key=b.mkey))
        for factor in excess.elements():
            tensor = remove_spectator(tensor, factor)
        return with_spectators(tensor, target)
    if rest:
        tensor = tensor.tensor_product(ordered(b.graph(rest)))
    return normalized(tensor, target)


def polarized_application(row, pattern, graph, edges, mapping):
    """Historical archive replay only. The old lift averaged equal-leg slots."""
    labels, brackets, links = graph
    internal = {frozenset((mapping[i], mapping[j])) for i, j in pattern[2]}
    context = [(i, j) for i, j in links if frozenset((i, j)) not in internal]
    selected = {v for i in edges for v in brackets[i][:2]}
    rest = [edge for i, edge in enumerate(brackets) if i not in edges]
    external = sorted((v for i, j, _ in rest for v in (i, j)))
    ext = {v: i for i, v in enumerate(external)}
    output = free_vertices(graph)
    old = sorted(selected - {v for pair in internal for v in pair})
    groups = sorted({labels[v] for v in old})
    terms = []
    for mon, coeff in row.items():
        ll, bb, ee = b.graph(mon)
        free = free_vertices((ll, bb, ee))
        assignments = [permutations([v for v in free if ll[v] == leg]) for leg in groups]
        for choice in product(*assignments):
            sub = dict(ext)
            for leg, ports in zip(groups, choice):
                sub.update(zip([v for v in old if labels[v]==leg],
                               (len(ext)+v for v in ports),strict=True))
            off = len(ext)
            image=(tuple(labels[v] for v in external)+ll,
                   tuple((ext[i],ext[j],c) for i,j,c in rest)+tuple((off+i,off+j,c) for i,j,c in bb),
                   tuple((off+i,off+j) for i,j in ee)+tuple((sub[i],sub[j]) for i,j in context))
            terms.append(OpenTerm(coeff,image,tuple(sub[v] for v in output)))
    return OpenTensor([labels[v] for v in output], terms)


def indexed_image(parent, pattern, graph, selected, mapping, *, ordered_output=False):
    """Substitute at the specific LM slots, keeping that assignment on every summand."""
    record = parent.get('indexed_primitive')
    if not record:
        return None
    labels, brackets, links = graph
    internal = {frozenset((mapping[i], mapping[j])) for i, j in pattern[2]}
    context = [(i, j) for i, j in links if frozenset((i, j)) not in internal]
    ends = free_vertices(pattern)
    counts = Counter((pattern[0][i] for i in ends))
    sensitive = {mapping[i] for i in ends if counts[pattern[0][i]] > 1}
    if not ordered_output and not fixed_slots(parent) and not any(
            i in sensitive or j in sensitive for i, j in context):
        return None

    pivot = max(b.normalize_graph(*pattern), key=b.mkey)
    reference = ordered(pattern)
    original = unpack(record)
    input_order = slot_order(reference, pivot)
    if fixed_slots(parent) and 'named_heads' in record:
        output_order = next(tuple(slots) for m,slots in record['named_heads'] if bp.freeze(m) == pivot)
    else:
        output_order = slot_order(original, pivot)
    selected_slots = {mapping[reference.terms[0].slots[i]]: j
                      for i, j in zip(input_order, output_order, strict=True)}
    outside = {v for k, (x, y, _) in enumerate(brackets) if k not in selected for v in (x, y)}
    # Context links must be applied after substitution, including those whose
    # two ends lie outside the selected brackets.
    external, remap = subgraph((labels, brackets, ()), outside)
    combined = original.tensor_product(OpenTensor.from_graph(external))
    slots = dict(selected_slots)
    slots.update({v: len(original.legs) + j for v, j in remap.items()})
    remaining = list(range(len(combined.legs)))
    for i, j in context:
        a, z = (slots[i], slots[j])
        combined = combined.contract(remaining.index(a), remaining.index(z))
        remaining.remove(a)
        remaining.remove(z)
    return reorder(combined, [remaining.index(slots[v]) for v in free_vertices(graph)])


def application(parent, source):
    index = source.get('pattern_term', 0)
    use_slots = fixed_slots(parent)
    if 'common_graph' in source and 'selected_edges' in source:
        graph = bp.freeze(source['common_graph'])
        pattern = bp.freeze(source['pattern'])
        edges = tuple(source['selected_edges'])
        mapping = dict(source['port_map'])
        if parent['raw'] is not None:
            return OpenTensor.from_original(parent, pattern, graph, edges, mapping)
        indexed = indexed_image(parent, pattern, graph, edges, mapping, ordered_output=True) if use_slots or index < 0 else None
        if indexed is not None:
            return indexed
        return polarized_application(parent['row'], pattern, graph, edges, mapping)
    if 'block' not in source and parent['raw'] is None:
        # A plain product has no contraction context beyond the parent pattern.
        if use_slots:
            return unpack(parent['indexed_primitive'])
        pivot = max(parent['row'], key=b.mkey)
        graph = b.graph(pivot)
        return polarized_application(parent['row'], graph, graph,
                                     range(len(graph[1])), dict(enumerate(range(len(graph[0])))))
    graph = b.graph(bp.freeze(source['block']))
    labels, edges, links = graph
    if parent['family'] == 'M':
        x, y = source['placement']
        terms = []
        for k in range(1, bp.N + 1):
            ll = list(labels)
            ll[x] = ll[y] = k
            terms.extend(ordered((tuple(ll),edges,links)).terms)
        return OpenTensor(ordered(graph).legs, terms)
    if parent['family'] == 'S':
        i, j = source['placement']
        a, z, c = edges[i]
        x, y, _ = edges[j]
        result = ordered(graph)
        for u, v, sign in [((a, x, c), (z, y, c), -1), ((a, y, c), (z, x, c), 1)]:
            bb = list(edges)
            bb[i], bb[j] = (u, v)
            result = result + ordered((labels, tuple(bb), links), {b.ZERO: sign})
        return result
    pattern = dict(bp.parent_patterns(parent))[index if index >= 0 else -1 - index]
    indexed = indexed_image(parent, pattern, graph, tuple(source['selected_edges']), dict(source['port_map']),
                            ordered_output=True) if use_slots or index < 0 else None
    if indexed is not None:
        return indexed
    return polarized_application(parent['row'], pattern, graph, tuple(source['selected_edges']), dict(source['port_map']))


def read_row(value):
    return value if isinstance(value, dict) else bp.read_row(value)


def parent_numerator(parents, proof, updates=(), *, fixed=False):
    """Return the undivided indexed relation, including any removed tensor factor.

    The symmetric projection is exactly the stored row times its recorded tensor
    factors and scale. Division by a factor of a symmetric projection alone is
    not an operation on labelled tensors.
    """
    def coeff(serial):
        return serial if isinstance(serial, dict) else {tuple(k): v for k, v in serial}

    def sub(left, right, pivot, a, z):
        return (reorder(left,slot_order(left,pivot)).scaled(z)
                +reorder(right,slot_order(right,pivot)).scaled({k:-v for k,v in a.items()}))

    def operand(src,target):
        parent = parents[src['parent']]
        revision = src.get('parent_revision', 0)
        if parent.get('revision', 0) != revision:
            row = parent['initial_row'] if revision == 0 else parent['updates'][revision - 1]['row']
            previous = parent['updates'][revision].get('previous_indexed_primitive')
            parent = dict(parent, row=read_row(row), indexed_primitive=previous)
        if fixed and parent.get('raw') is None and not fixed_slots(parent):
            raise ValueError(f"Rebuild ordered parent {parent['id']} before its dependents")
        t = application(parent, src)
        start = read_row(src['unprepared_identity']) if 'unprepared_identity' in src else target
        t = with_spectators(t, start)
        t = steps(t, src.get('preparation_steps', ()))
        return normalized(t, target)

    def steps(t,records,factor=(),scale=None):
        for st in records:
            h = bp.freeze(st['input'])
            rel = read_row(st['identity'])
            u = operand(st['source'], rel)
            if factor:
                u = u.tensor_product(ordered(b.graph(factor)))
            if scale:
                u = u.scaled(scale)
            t = sub(t, u, b.mono(h + factor), coeff(st['input_coefficient']), coeff(st['leading_coefficient']))
        return t

    h = bp.freeze(proof['common_input'])
    a, z = (read_row(proof[k + '_identity']) for k in ('left', 'right'))
    x = operand(proof['left_source'], a)
    y = operand(proof['right_source'], z)
    tensor = sub(x, y, h, a[h], z[h])
    factor = bp.freeze(proof['S_common_factor'])
    tensor = steps(tensor, proof['reduction_steps'], factor, coeff(proof['S_coefficient_scale']))
    factor = b.mono(factor + bp.freeze(proof['removed_product']))
    for event in updates:
        tensor = normalized(tensor, p.multiply(read_row(event['old_row']), factor))
        tensor = steps(tensor, event['reduction_steps'], factor)
        factor = b.mono(factor + bp.freeze(event['removed_product']))
    return (tensor, factor)


def pack(tensor):
    """Clear integer denominators without changing the tensor or losing zero projections."""
    divisor = lcm(*(Fraction(c).denominator for t in tensor.terms for c in t.coefficient.values()))
    terms = []
    for t in tensor.terms:
        coeff = [(e, int(c * divisor)) for e, c in t.coefficient.items()]
        item = (t.graph, t.slots, coeff)
        terms.append((*item, t.epsilon_brackets) if t.epsilon_brackets else item)
    return dict(legs=tensor.legs, denominator=divisor, terms=terms)


def unpack(data):
    # The returned numerator differs from the tensor only by the scalar denominator.
    return OpenTensor(data['legs'], (OpenTerm({tuple(e):v for e,v in coeff}, bp.freeze(graph),
                                             tuple(slots), tuple(marked[0]) if marked else ())
                                    for graph, slots, coeff, *marked in data['terms']))


def indexed_record(parents, parent, *, fixed=False):
    tensor, factor = parent_numerator(parents, parent['source'], parent.get('updates', ()), fixed=fixed)
    tensor = normalized(tensor, p.multiply(parent['row'], factor))
    record = dict(pack(tensor), factor=factor)
    def mark(primitive, opened):
        if fixed:
            heads = named_heads(opened)
            if any(m not in parent['row'] for m,_ in heads):
                raise ValueError('An ordered leading term is missing from the component index')
            primitive.update(fixed_slots=True, named_heads=heads)
        return primitive
    if not factor:
        mark(record, tensor)
        return (record, record)
    # A common factor in the symmetric coefficient can have different free
    # slot assignments in the full identity. Keep the undivided numerator.
    for unit in factor:
        try:
            tensor = remove_spectator(tensor, unit)
        except ValueError:
            if fixed:
                raise ValueError('A component factor cannot be removed from the ordered identity')
            return (record, None)
    primitive = pack(normalized(tensor, parent['row']))
    return (record, mark(primitive, tensor))
