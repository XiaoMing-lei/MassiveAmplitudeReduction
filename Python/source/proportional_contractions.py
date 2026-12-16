"""Solve for spectator labels shared by the entire upper bracket product."""
import argparse
import sys
from itertools import combinations, groupby, product
from functools import lru_cache
from pathlib import Path

import run_contraction_cancellations as old

b, p = old.b, old.p


def needs_extra_search(parent):
    """A generated parent's uncontracted row alone does not certify stability."""
    if parent['raw'] is not None:
        # M has one prescribed LM. In repeated-leg Schouten the two indexed
        # wirings can project to the same monomial (or cancel) at a seed.
        return parent['family'] == 'S' and len(set(parent['labels'][1:])) < 4
    return True


def unbolded_sign(graph):
    """Orient brackets by leg and each little-group epsilon from angle to square."""
    labels, brackets, contractions = graph
    colors = {}
    sign = 1
    for a, z, color in brackets:
        if labels[a] == labels[z]:
            return 0
        if labels[a] > labels[z]:
            sign = -sign
        colors[a] = colors[z] = color
    for a, z in contractions:
        if colors[a] == colors[z]:
            return 0
        if colors[a] == 0:
            sign = -sign
    return sign


def unbolded_leading_sum(parent):
    """Leading bracket product and its signed coefficient, with masses formal."""
    if parent['raw'] is not None:
        terms = []
        for coefficient, labels, edges, links in parent['raw']:
            graph = labels, edges, links
            sign = unbolded_sign(graph)
            if sign:
                terms.append((old.minimal.c.base.graph_prefix(graph), b.ONE, coefficient * sign))
    else:
        terms = [(b.mkey(mon)[:2], coefficient, unbolded_sign(b.graph(mon)))
                 for mon, coefficient in parent['row'].items()]
    if not terms:
        return None, {}
    highest = max(level for level, _, _ in terms)
    total = {}
    for level, coefficient, sign in terms:
        if level == highest:
            total = b.padd(total, coefficient, sign)
    return highest, total


def excludes_by_unbolded_sum(sums, left_pattern, right_pattern):
    """The cancellation ratio is free, so reject only zero against nonzero."""
    (left_class, left_sum), (right_class, right_sum) = sums
    if bool(left_sum) == bool(right_sum):
        return False
    prefix = old.minimal.c.base.graph_prefix
    return prefix(left_pattern) == left_class and prefix(right_pattern) == right_class


def seed_order(image, rows):
    """Number of contextual LMs above a shared potential LM, independent of side."""
    for h in image.keys() & rows[0].keys() & rows[1].keys():
        level = b.mkey(h)[:2]
        heads = [max(row, key=b.mkey) for row in rows]
        if all(b.mkey(head)[:2] == level for head in heads) and all(
                any(m != h and b.mkey(m)[:2] == level for m in row) for row in rows):
            above = sum(head != h for head in heads)
            if above:
                return above
    return 0


def alternative_brackets(seed, placements):
    """Wirings that must match for proportionality at full bracket degree."""
    labels, brackets, _ = seed
    result = []
    for parent, pattern, (selected, slots) in placements:
        if parent['raw'] is not None and not needs_extra_search(parent):
            # The other side's alternative must coincide with the single
            # leading wiring on this side. Check the indexed leading class
            # before using this shortcut, including for prescribed M terms.
            ordinary = [(ll, edges, links) for _, ll, edges, links in parent['raw']
                        if all(ll[a] != ll[z] for a, z, _ in edges)]
            levels = [old.minimal.c.base.graph_prefix(term) for term in ordinary]
            if not levels or levels.count(max(levels)) != 1 or (
                    old.minimal.c.base.graph_prefix(pattern) != max(levels)):
                return None
            result.append(brackets)
            continue
        if parent['family'] != 'S' or pattern[2]:
            return None
        selected_wiring = {frozenset(e[:2]) for e in pattern[1]}
        alternatives = []
        lower_terms = 0
        for _, term_labels, term, eps in parent['raw']:
            if eps or any(labels[v] != term_labels[k] for k, v in slots.items()):
                return None
            if any(term_labels[a] == term_labels[z] for a, z, _ in term):
                lower_terms += 1
            elif {frozenset(e[:2]) for e in term} != selected_wiring:
                inherited = tuple(e for k, e in enumerate(brackets) if k not in selected)
                alternatives.append(inherited + tuple((slots[a], slots[z], c) for a, z, c in term))
        if lower_terms != 1 or len(alternatives) != 1:
            return None
        result.append(alternatives[0])
    return result


def exchanged_rows(seed, placements, swap):
    """Compare entire indexed polynomials under a permutation of dummy slots."""
    rows = []
    for side, (parent, pattern, (selected, slots)) in enumerate(placements):
        outside = tuple(edge for i, edge in enumerate(seed[1]) if i not in selected)
        row = {}
        for coeff, labels, edges, eps in parent['raw']:
            if eps != pattern[2] or any(labels[k] != seed[0][v] for k, v in slots.items()):
                return False
            factors = []
            indexed = outside + tuple((slots[a], slots[z], c) for a, z, c in edges)
            for a, z, c in indexed:
                if side == 0:
                    a, z = swap.get(a, a), swap.get(z, z)
                if a > z:
                    a, z, coeff = z, a, -coeff
                factors.append((a, z, c))
            key = tuple(sorted(factors))
            row[key] = row.get(key, 0) + coeff
        rows.append({k: c for k, c in row.items() if c})
    left, right = rows
    if not left or not right:
        return True  # An identically zero tensor cannot give a competing rule.
    pivot = next(iter(left))
    return left.keys() == right.keys() and all(
        c * right[pivot] == right[k] * left[pivot] for k, c in left.items())


def proportional_open_contractions(seed, placements):
    """Direct links after which the complete rows agree with all other slots open."""
    if not all(p['raw'] is not None and p['family']=='S' for p,_,_ in placements):
        return ()
    elementary = all(len(pat[1])==2 and not pat[2] for _,pat,_ in placements)
    if elementary and placements[0][1][1][0][2] == placements[1][1][1][0][2]:
        return ()
    labels, edges, eps = seed
    occupied = dict(eps) | {z:a for a,z in eps}
    by_leg = {}
    for a,z,c in edges:
        for v in (a,z):
            by_leg.setdefault(labels[v], ([],[]))[c].append(v)
    covered = []
    for square,angle in by_leg.values():
        if len(square)!=2 or len(angle)!=2:
            continue
        i,j = square
        k,l = angle
        # Two opposite elementary Schoutens give det(p_r) times the
        # remaining square and angle brackets once both r slots are paired.
        # For spectator-dressed rows prove the signed permutation on every
        # original summand, including the determinant summand.
        if not elementary and not exchanged_rows(seed, placements, {i:j,j:i,k:l,l:k}):
            continue
        for pairs in (((i,k),(j,l)),((i,l),(j,k))):
            if any(occupied.get(a,z)!=z or occupied.get(z,a)!=a for a,z in pairs):
                continue
            missing = tuple(tuple(sorted((a,z))) for a,z in pairs if a not in occupied)
            if not missing:
                return ((),)
            covered.append(missing)
    return tuple(covered)


def topologies(seed, bound, port_choices=None, covered=()):
    """A spectator component is a path from one seed port to a free end or a second port."""
    labels, brackets, eps = seed
    color = {v: c for a, z, c in brackets for v in (a, z)}
    used = {v for a, z in eps for v in (a, z)}
    free = tuple(v for v in range(len(labels)) if v not in used)

    choices, touched = port_choices or (-1, {})
    if () in covered:
        return
    last_link = {}
    for required in covered:
        *earlier, last = sorted(required)
        last_link.setdefault(last,[]).append(earlier)

    def visit(ports, graph, variables, allowed):
        if not allowed:
            return
        if not ports:
            if graph != seed:
                yield graph, variables
            return
        first, rest = ports[0], ports[1:]
        yield from visit(rest, graph, variables, allowed & ~touched.get(first, 0))
        if port_choices:
            allowed &= touched[first]
            if not allowed:
                return
        particle, edges, links = graph
        # A path with no spectator is an extra contraction between two seed ports.
        for end in rest:
            if color[first] != color[end] and particle[first] == particle[end]:
                if last_link and any(all(edge in links for edge in earlier)
                                     for earlier in last_link.get((first,end),())):
                    continue
                child = particle, edges, links + ((first, end),)
                yield from visit(tuple(v for v in rest if v != end), child, variables,
                                 allowed & touched.get(end, -1))
        tip = first
        next_color = 1 - color[first]
        for length in range(1, bound - len(graph[1]) + 1):
            q = len(particle)
            name = -(variables + length)
            particle += (particle[tip], name)
            edges += ((q, q+1, next_color),)
            links += ((tip, q),)
            child = particle, edges, links
            yield from visit(rest, child, variables + length, allowed)
            for end in rest:
                if color[end] == next_color or particle[end] == particle[tip]:
                    continue
                bridge = particle[:-1] + (particle[end],), edges, links + ((q+1, end),)
                yield from visit(tuple(v for v in rest if v != end), bridge, variables + length-1,
                                 allowed & touched.get(end, -1))
            tip = q+1
            next_color = 1 - next_color
    yield from visit(free, seed, 0, choices)


def common_contraction_ports(seed, alternatives, repeated, budget):
    """Necessary port choices for both upper wirings to give the same product."""
    labels, edges, eps = seed
    links = dict(eps) | {z: a for a, z in eps}
    free = [v for v in range(len(labels)) if v not in links]
    bit = {v: 1 << i for i, v in enumerate(free)}
    color = {v: c for a, z, c in edges for v in (a, z)}

    def paths(wiring):
        partner = {v: (w, c) for a, z, c in wiring for v, w in ((a, z), (z, a))}
        result = []
        for first in free:
            v, legs, colors = first, [labels[first]], []
            while True:
                end, c = partner[v]
                legs.append(labels[end])
                colors.append(c)
                if end not in links:
                    break
                v = links[end]
            if first < end:
                result.append((bit[first], bit[end], tuple(legs), tuple(colors)))
        return result

    left, right = map(paths, alternatives)
    constraints = []
    for targets, sources in ((left, right), (right, left)):
        side = []
        for first, last, legs, colors in targets:
            fits = []
            for a, z, seq, cc in sources:
                for u, v, seq1, cc1 in ((a,z,seq,cc), (z,a,seq[::-1],cc[::-1])):
                    for k in range(len(colors)-len(cc)+1):
                        if legs[k:k+len(seq)] != seq1 or colors[k:k+len(cc)] != cc1:
                            continue
                        # Internal ends must acquire a contraction. Ends on
                        # the boundary of the finished chain must stay free.
                        required = (u if k else 0) | (v if k+len(cc)<len(colors) else 0)
                        covered = ((1 << len(cc))-1) << k
                        fits.append((u|v, required, covered))
            side.append((first|last, len(colors), fits))
        constraints.append(side)

    repeated_masks = [bit[a]|bit[z] for a,z in repeated if a in bit and z in bit]
    @lru_cache(None)
    def least_brackets(mask):
        if not mask:
            return 0
        first = mask & -mask
        v = free[first.bit_length()-1]
        rest = mask ^ first
        best = 1 + least_brackets(rest)  # one bracket ending freely
        for w in free:
            if not rest & bit[w]:
                continue
            if labels[v] == labels[w] and color[v] != color[w]:
                best = min(best, least_brackets(rest ^ bit[w]))
            elif labels[v] != labels[w] and color[v] == color[w]:
                best = min(best, 1 + least_brackets(rest ^ bit[w]))
        return best

    def possible(mask):
        if any(not mask & pair for pair in repeated_masks) or least_brackets(mask)>budget:
            return False
        for side in constraints:
            missing = 0
            for ends, size, fits in side:
                if mask & ends:
                    continue
                covered = 0
                for both, required, span in fits:
                    if mask & both == required:
                        covered |= span
                if not covered:  # every finished open chain inherits a seed bracket
                    return False
                missing += size-covered.bit_count()
            if missing > budget:
                return False
        return True

    allowed = 0
    touched = dict.fromkeys(free, 0)
    for mask in range(1, 1 << len(free)):
        if possible(mask):
            flag = 1 << mask
            allowed |= flag
            for v in free:
                if mask & bit[v]:
                    touched[v] |= flag
    return allowed, touched


def smallest_equal_contexts(seed, particles, bound, signed_images):
    """Find the first bidegree giving equal, nonzero full images of the two terms.

    Minimize added brackets, then additional epsilon contractions. The caller
    supplies the two fixed indexed terms with their relative sign and scale.
    This witness query is independent of the S-polynomial construction.
    """
    if bound < len(seed[1]):
        return []

    def equal(graph):
        left, right = signed_images(graph)
        return bool(left) and left == right

    if equal(seed):
        return [seed]
    for degree in range(len(seed[1]), bound+1):
        best = None
        witnesses = []
        for (labels, edges, eps), variables in topologies(seed, degree):
            if len(edges) != degree or (best is not None and len(eps) > best):
                continue
            for values in product(range(1, particles+1), repeat=variables):
                concrete = tuple(v if v > 0 else values[v] for v in labels)
                if any(concrete[a] == concrete[z] for a, z, _ in edges[len(seed[1]):]):
                    continue
                graph = concrete, edges, eps
                if equal(graph):
                    if best != len(eps):
                        witnesses.clear()
                        best = len(eps)
                    witnesses.append(graph)
        if witnesses:
            return witnesses
    return []


def components(labels, brackets, eps):
    partner = {}
    for a, z, c in brackets:
        partner[a], partner[z] = (z, c), (a, c)
    links = {a: z for a, z in eps} | {z: a for a, z in eps}
    remaining = set(partner)
    result = []
    while remaining:
        ends = remaining.difference(links)
        start = min(ends or remaining)
        leg, colors, v = [labels[start]], [], start
        while True:
            w, color = partner[v]
            remaining.difference_update((v, w))
            colors.append(color)
            leg.append(labels[w])
            if w not in links or links[w] == start:
                break
            v = links[w]
        closed = not ends
        result.append((closed, tuple(leg[:-1] if closed else leg), tuple(colors)))
    return result


def trace_options(unit):
    closed, labels, colors = unit
    yield (unit,)
    # Repeated four-traces, and six-traces on at most three legs, can split
    # into two-momentum traces. The maximal-degree contribution pairs the
    # endpoints of the square brackets. Admitting excess splittings is safe.
    if closed and len(colors) in (4, 6) and len({i for i in labels if i > 0}) <= 3:
        yield tuple((True, (labels[k], labels[(k+1) % len(labels)]), (0, 1))
                    for k, c in enumerate(colors) if c == 0)


def orientations(unit):
    closed, labels, colors = unit
    if not closed:
        yield labels, colors
        yield labels[::-1], colors[::-1]
        return
    for k in range(len(labels)):
        legs = labels[k:] + labels[:k]
        cc = colors[k:] + colors[:k]
        yield legs, cc
        yield legs[:1] + legs[:0:-1], cc[::-1]


def root(v, equal):
    while v in equal:
        v = equal[v]
    return v


def match_products(left, right, equal):
    if len(left) != len(right):
        return
    if not left:
        yield equal
        return
    closed, labels, colors = left[0]
    for k, unit in enumerate(right):
        if unit[0] != closed or len(unit[2]) != len(colors):
            continue
        for other, cc in orientations(unit):
            if cc != colors:
                continue
            new = equal.copy()
            for a, z in zip(labels, other):
                a, z = root(a, new), root(z, new)
                if a == z:
                    continue
                if min(a, z) > 0:
                    break
                new[min(a, z)] = max(a, z)
            else:
                yield from match_products(left[1:], right[:k] + right[k+1:], new)


def upper_parents(placements):
    """A degree bound for each summand before normalization of its context."""
    bounds = []
    for parent, pattern, where in placements:
        if parent['raw'] is None:
            degrees = {mon: p.degree(mon) for mon in parent['row']}
        else:
            # A same-leg bracket already contributes one power of mass.
            degrees = {k: len(edges) - sum(legs[a] == legs[z] for a, z, _ in edges)
                       for k, (_, legs, edges, _) in enumerate(parent['raw'])}
        bounds.append({term: d-len(where[0]) for term, d in degrees.items()})
    offset = max(d for side in bounds for d in side.values())
    result = []
    for (parent, pattern, where), degrees in zip(placements, bounds):
        selected = [term for term, d in degrees.items() if d == offset]
        if parent['raw'] is None:
            part = dict(parent, row={term: parent['row'][term] for term in selected})
        else:
            part = dict(parent, raw=tuple(parent['raw'][k] for k in selected))
        result.append((part, pattern, where))
    return result, offset


def proportional_at_upper_degree(graph, upper, offset):
    degree = len(graph[1]) + offset
    tops = []
    for parent, pattern, where in upper:
        row = old.direct.attach(parent, pattern, graph, *where)
        terms = {m: c for m, c in row.items() if p.degree(m) == degree}
        if terms:
            level = b.mkey(max(terms, key=b.mkey))[:2]
            terms = {m: c for m, c in terms.items() if b.mkey(m)[:2] == level}
        tops.append(terms)
    left, right = tops
    if left.keys() != right.keys():
        return False
    if not left:
        # Both rows lost this degree. Lower summands can determine both LMs.
        return True
    pivot = next(iter(left))
    return all(b.pmul(left[m], right[pivot]) == b.pmul(right[m], left[pivot]) for m in left)


def fixed_legs(seed, parents):
    fixed = set(seed[0])
    for parent, _, _ in parents:
        if parent['raw'] is not None:
            for _, labels, _, _ in parent['raw']:
                fixed.update(labels)
        else:
            for mon, coeff in parent['row'].items():
                for _, _, labels, _ in mon:
                    fixed.update(labels)
                for powers in coeff:
                    fixed.update(i for i, power in enumerate(powers, 1) if power)
    return tuple(sorted(fixed))


def label_classes(variables, particles, fixed):
    """One representative per weak ordering relative to the fixed particle labels."""
    gaps = [tuple(group) for is_free, group in groupby(
        range(1, particles+1), key=lambda v: v not in fixed) if is_free]
    for sizes in product(*(range(min(len(gap), variables)+1) for gap in gaps)):
        if sum(sizes) > variables:
            continue
        chosen = tuple(v for gap, size in zip(gaps, sizes) for v in gap[:size])
        for values in product(fixed + chosen, repeat=variables):
            if all(v in values for v in chosen):
                yield values, gaps, sizes


def general_candidates(seed, placements, particles, bound, stats, upper, offset, control=None, covered=()):
    repeated = elementary_repeated_slots(placements)
    linked = {frozenset(edge) for edge in seed[2]}
    if any(frozenset(pair) in linked for pair in repeated):
        # Epsilon-contracting the two repeated Schouten slots makes the
        # three summands the same determinant tensor with coefficients 1,1,-2.
        return
    for parent, pattern, (_, slots) in placements:
        if parent['raw'] is None:
            selected = set(slots.values())
            inherited = {frozenset((slots[a], slots[z])) for a, z in pattern[2]}
            if any(a in selected and z in selected and frozenset((a,z)) not in inherited
                   for a, z in seed[2]):
                return  # This epsilon remains internal to symmetric slots in every extension.
    fixed = fixed_legs(seed, placements)
    for (labels, edges, eps), variables in topologies(seed, bound, covered=covered):
        if control:
            control()
        stats['general_spectator_topologies'] += 1
        occupied = {v for pair in eps for v in pair}
        if any(a not in occupied and b not in occupied for a,b in repeated):
            # The complete Schouten row vanishes in this symmetric projection.
            # Other contractions of this topology are visited separately.
            continue
        for values, gaps, sizes in label_classes(variables, particles, fixed):
            concrete = tuple(v if v > 0 else values[v] for v in labels)
            if any(concrete[a] == concrete[z] for a, z, _ in edges[len(seed[1]):]):
                continue
            stats['upper_product_tests'] += 1
            if not proportional_at_upper_degree((concrete, edges, eps), upper, offset):
                continue
            # All these substitutions preserve every equality and comparison
            # of used labels, including those in both parents' coefficients.
            for choices in product(*(combinations(gap, size) for gap, size in zip(gaps, sizes))):
                rename = {v: w for gap, choice in zip(gaps, choices) for v, w in zip(gap, choice)}
                yield tuple(rename.get(v, v) for v in concrete), edges, eps


def elementary_repeated_slots(placements):
    pairs = []
    for parent, (labels, edges, links), (_, slots) in placements:
        if parent['raw'] is None or parent['family'] != 'S' or len(edges) != 2 or links:
            continue
        for leg in set(labels):
            ports = [slots[i] for i, label in enumerate(labels) if label == leg]
            if len(ports) == 2:
                pairs.append(tuple(ports))
    return pairs


def compatible_graphs(seed, placements, particles, bound, stats, control=None, *, check_upper=True):
    """Match the alternatives on the same slots. A complete-row caller may test proportionality itself."""
    # Two resolutions on exactly the same four elementary Schouten slots are the
    # same alternating identity up to sign, also after any further contraction.
    if (all(parent['raw'] is not None and parent['family'] == 'S' and len(pat[1])==2
            for parent, pat, _ in placements)
            and set(placements[0][2][0]) == set(placements[1][2][0])):
        stats['identical_indexed_schouten_pairs'] += 1
        return
    covered = proportional_open_contractions(seed, placements)
    if covered:
        stats['proportional_open_contractions'] += len(covered)
        if () in covered:
            return
    alternatives = alternative_brackets(seed, placements)
    use_general = alternatives is None
    if bound > 7 and not use_general:
        legs, edges, links = seed
        colors = {v:c for a,z,c in edges for v in (a,z)}
        # For elementary binary Schoutens on alternating paths the leading
        # monomial of each wiring survives. Every normalized full-degree
        # trace is either intact or a product of two-momentum traces with
        # exactly its square edges. Thus equality of the two alternative
        # wirings is necessary, also above length seven. Other seeds use
        # the full row test.
        use_general = (not all(parent['raw'] is not None and parent['family']=='S'
                               and len(pattern[1])==2 and not pattern[2]
                               for parent,pattern,_ in placements)
                       or any(legs[a]==legs[z] for a,z,_ in edges)
                       or any(colors[a]==colors[z] for a,z in links))
    if check_upper or use_general:
        upper, offset = upper_parents(placements)
    if use_general:
        stats['general_seeds'] += 1
        yield from general_candidates(seed, placements, particles, bound, stats, upper, offset, control, covered)
        return
    # If both slots of a repeated leg are still free, exchanging them
    # negates the Schouten tensor and preserves its symmetric projection.
    # Test at the final topology, since another contraction can use a slot.
    repeated = []
    for parent, pattern, (_, slots) in placements:
        if parent['raw'] is not None and parent['family'] == 'S':
            for leg in set(pattern[0]):
                ports = [slots[k] for k, label in enumerate(pattern[0]) if label == leg]
                if len(ports) == 2:
                    repeated.append(tuple(ports))
    choices = common_contraction_ports(seed, alternatives, repeated, bound-len(seed[1]))
    for (labels, edges, eps), variables in topologies(seed, bound, choices, covered):
        if control:
            control()
        stats['spectator_topologies'] += 1
        options = []
        for alternative in alternatives:
            units = components(labels, alternative + edges[len(seed[1]):], eps)
            options.append([tuple(u for group in variant for u in group)
                            for variant in product(*(trace_options(unit) for unit in units))])
        possible = set()
        names = range(-variables, 0)
        for left, right in product(*options):
            for equal in match_products(left, right, {}):
                classes = tuple(root(v, equal) for v in names)
                possible.add(classes)
        assignments = set()
        for classes in possible:
            free = sorted({v for v in classes if v < 0})
            for values in product(range(1, particles+1), repeat=len(free)):
                sub = dict(zip(free, values))
                assignments.add(tuple(sub.get(v, v) for v in classes))
        passed = False
        for values in sorted(assignments):
            concrete = tuple(v if v > 0 else values[v] for v in labels)
            if any(concrete[a] == concrete[z] for a, z, _ in edges[len(seed[1]):]):
                continue
            passed = True
            graph = concrete, edges, eps
            if check_upper:
                stats['upper_product_tests'] += 1
                if not proportional_at_upper_degree(graph, upper, offset):
                    continue
            yield graph
        if passed:
            stats['topologies_with_compatible_labels'] += 1


def exact_difference(graph, placements, admitted):
    """Require one coefficient ratio across every term of the actual top product."""
    rows = [old.direct.attach(parent, pattern, graph, *where) for parent, pattern, where in placements]
    if not all(rows):
        return None
    a, z = rows
    h = max(a, key=b.mkey)
    if not admitted(h) or h != max(z, key=b.mkey):
        return None
    difference = p.subtract(a, a[h], z, z[h])
    if difference and b.mkey(max(difference, key=b.mkey))[:2] < b.mkey(h)[:2]:
        return h, rows, difference
    return None


class ProportionalConstruction(old.CancellationConstruction):
    all_rejected = False
    exhaustive = False

    def __init__(self, *args, **kwargs):
        self.all_rejected = type(self).all_rejected
        self.exhaustive = type(self).exhaustive
        super().__init__(*args, **kwargs)

    def set_scope(self):
        super().set_scope()
        self.report_options.update(
            cancellation_seeds='all rejected' if self.all_rejected else 'shared and alternative top terms on both sides',
            spectator_search='exhaustive' if self.exhaustive else 'simultaneous chain and trace matching or order classes of spectator labels; signed upper-product comparison',
            cancellation_test='whole upper product proportional at either common actual LM with nonzero lower difference')

    def accepts_placement(self, image, rows):
        above = seed_order(image, rows)
        if above:
            self.stats[f'seeds_with_{above}_LMs_above_h'] += 1
        return bool(above) or (self.all_rejected and old.rejected_seed(image, rows, False))

    def candidate_graphs(self, seed, placements, bound):
        if self.exhaustive:
            return old.decorations(seed, self.n, bound)
        return compatible_graphs(seed, placements, self.n, bound, self.stats)

    check_difference = staticmethod(exact_difference)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--all-rejected', action='store_true')
    parser.add_argument('--exhaustive', action='store_true')
    options, sys.argv[1:] = parser.parse_known_args()
    ProportionalConstruction.all_rejected = options.all_rejected
    ProportionalConstruction.exhaustive = options.exhaustive
    old.minimal.sharing.install()
    ProportionalConstruction.entrypoint = str(Path(__file__).resolve())
    old.minimal.baseline.timed.base.compact.main(runner_class=ProportionalConstruction)
