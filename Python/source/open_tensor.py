"""Open little-group tensors in ordered slots, with exact epsilon projections.

A term carries an oriented bracket graph and one graph vertex for each external
slot. Different terms can use different vertices for the same external slot.
Only after the requested epsilon pairs have been closed may the remaining
slots be symmetrized by the existing bracket normalizer.
"""
from dataclasses import dataclass
from functools import lru_cache

import direct_tensor_overlaps as direct

b = direct.b


@lru_cache(maxsize=512)
def pairings(legs):
    """All partial matchings of same-leg slots, oriented in slot order."""
    def visit(remaining):
        if not remaining:
            yield ()
            return
        i, *rest = remaining
        yield from visit(rest)
        for index, j in enumerate(rest):
            if legs[i] == legs[j]:
                for tail in visit(rest[:index] + rest[index + 1:]):
                    yield ((i, j),) + tail
    return tuple(visit(list(range(len(legs)))))


def free_vertices(graph):
    used = {v for pair in graph[2] for v in pair}
    return tuple(v for v in range(len(graph[0])) if v not in used)


def _named_term(term):
    """Collect oriented chains on named endpoints, before any physical projection.

    A factor is (unit, first_slot, last_slot). Kind 2 has degree zero and
    denotes a free epsilon. Closed traces have no named endpoints.
    """
    labels, edges, links = term.graph
    bracket = {v: (w,c,s) for i,j,c in edges for v,w,s in ((i,j,1),(j,i,-1))}
    link = {v: (w,s) for i,j in links for v,w,s in ((i,j,1),(j,i,-1))}
    names = {v:i for i,v in enumerate(term.slots)}
    coeff = term.coefficient
    for k in term.epsilon_brackets:
        # Undo the graph's auxiliary same-leg bracket once, including when
        # its endpoints have been contracted into different chains.
        coeff = b.pmul(coeff, b.mass(labels[edges[k][0]], -1))
    result = {(): coeff}
    todo = set(bracket)
    while todo:
        ends = todo.difference(link)
        v = start = min(ends or todo)
        path, colors, sign = [labels[v]], [], 1
        while True:
            w, color, s = bracket[v]
            todo.difference_update((v,w))
            colors.append(color)
            sign *= s
            if w not in link:
                path.append(labels[w])
                break
            v, s = link[w]
            sign *= s
            if v == start:
                break
            path.append(labels[v])
        if not ends:
            # The stored trace convention has a minus sign.
            sign *= -1
            factor = {tuple((u,-1,-1) for u in mon): c
                      for mon,c in b.normalize_unit(1,tuple(path),tuple(colors)).items()}
        else:
            scale = b.ONE
            while colors:
                j = next((i for i in range(len(colors)) if path[i] == path[i+1]), None)
                if j is None:
                    j = next((i for i in range(1,len(colors)) if colors[i-1] == colors[i]), None)
                    if j is None:
                        break
                scale = b.pmul(scale, b.mass(path[j]))
                del path[j], colors[j]
                if colors:
                    sign *= -1
            kind = 0 if colors else 2
            forward = ((len(colors),kind,tuple(path),tuple(colors)),names[start],names[w])
            reverse = ((len(colors),kind,tuple(reversed(path)),tuple(reversed(colors))),names[w],names[start])
            if reverse < forward:
                sign *= -1
                forward = reverse
            factor = {(forward,):scale}
        new = {}
        for m,c in result.items():
            for u,a in factor.items():
                b.add_term(new,tuple(sorted(m+u)),b.pmul(c,{k:sign*v for k,v in a.items()}))
        result = new
    return result


@dataclass(frozen=True)
class OpenTerm:
    coefficient: dict
    graph: tuple
    slots: tuple
    epsilon_brackets: tuple = ()


class OpenTensor:
    def __init__(self, legs, terms):
        self.legs = tuple(legs)
        self.terms = tuple(terms)
        for term in self.terms:
            labels, brackets, links = term.graph
            vertices = list(range(len(labels)))
            if sorted(v for i, j, _ in brackets for v in (i, j)) != vertices:
                raise ValueError('Each spinor vertex must occur in exactly one bracket')
            paired = [v for link in links for v in link]
            if (len(set(paired)) != len(paired) or not set(paired) <= set(vertices)
                    or any(labels[i] != labels[j] for i, j in links)):
                raise ValueError('An epsilon must join two unused slots on one leg')
            if sorted(term.slots) != list(free_vertices(term.graph)):
                raise ValueError('Supply every free graph vertex exactly once in external slot order')
            if tuple(labels[v] for v in term.slots) != self.legs:
                raise ValueError('The tensor terms have different external legs or slot order')
            if (len(set(term.epsilon_brackets)) != len(term.epsilon_brackets)
                    or any(k < 0 or k >= len(brackets)
                           or labels[brackets[k][0]] != labels[brackets[k][1]]
                           for k in term.epsilon_brackets)):
                raise ValueError('An explicit little-group epsilon has two slots on one leg')

    @classmethod
    def from_graph(cls, graph, slots=None, coefficient=None):
        labels, brackets, links = graph
        graph = tuple(labels), tuple(map(tuple, brackets)), tuple(map(tuple, links))
        if slots is None:
            slots = free_vertices(graph)
        slots = tuple(slots)
        return cls(tuple(graph[0][v] for v in slots),
                   (OpenTerm(b.ONE if coefficient is None else coefficient, graph, slots),))

    @classmethod
    def epsilon(cls, leg):
        """The open tensor E^{IJ}, E^{12}=+1, in the graph's slot orientation."""
        graph = ((leg, leg), ((0, 1, 1),), ())
        return cls((leg, leg), (OpenTerm(b.ONE, graph, (0, 1), (0,)),))

    @classmethod
    def from_original(cls, parent, pattern, graph, selected, mapping, slots=None):
        """Retain the output slots of an original M or S contextual identity."""
        if parent.get('raw') is None:
            raise ValueError('A generated row needs its indexed derivation or explicit slot assignments')
        slots = free_vertices(graph) if slots is None else tuple(slots)
        terms = (OpenTerm({b.ZERO: sign}, term, slots)
                 for sign, term in direct.original_terms(parent, pattern, graph, selected, mapping))
        return cls((graph[0][v] for v in slots), terms)

    @classmethod
    def from_row(cls, legs, row, slots_by_monomial):
        """Open a bracket polynomial using the stated slot assignment in each summand."""
        if row.keys() != slots_by_monomial.keys():
            raise ValueError('Each monomial needs its own external-slot assignment')
        return cls(legs, (OpenTerm(c, b.graph(m), tuple(slots_by_monomial[m]))
                          for m, c in row.items()))

    def tensor_product(self, other):
        terms = []
        for left in self.terms:
            for right in other.terms:
                labels, edges, links = left.graph
                rl, re, rp = right.graph
                offset = len(labels)
                graph = (tuple(labels) + tuple(rl),
                         tuple(edges) + tuple((i+offset, j+offset, color) for i, j, color in re),
                         tuple(links) + tuple((i+offset, j+offset) for i, j in rp))
                terms.append(OpenTerm(b.pmul(left.coefficient, right.coefficient), graph,
                                      left.slots + tuple(i+offset for i in right.slots),
                                      left.epsilon_brackets + tuple(len(edges)+i for i in right.epsilon_brackets)))
        return OpenTensor(self.legs + other.legs, terms)

    def __add__(self, other):
        if self.legs != other.legs:
            raise ValueError('Align the external slots before adding open tensors')
        return OpenTensor(self.legs, self.terms + other.terms)

    def scaled(self, coefficient):
        return OpenTensor(self.legs, (OpenTerm(b.pmul(term.coefficient, coefficient),
                                               term.graph, term.slots, term.epsilon_brackets)
                                      for term in self.terms))

    def contract(self, i, j):
        if not (0 <= i < len(self.legs) and 0 <= j < len(self.legs)
                and i != j and self.legs[i] == self.legs[j]):
            raise ValueError('Choose two distinct external slots of the same particle')
        keep = tuple(k for k in range(len(self.legs)) if k not in (i, j))
        def contracted(term):
            labels, edges, links = term.graph
            graph = labels, edges, tuple(links) + ((term.slots[i], term.slots[j]),)
            return OpenTerm(term.coefficient, graph, tuple(term.slots[k] for k in keep), term.epsilon_brackets)
        return OpenTensor((self.legs[k] for k in keep), map(contracted, self.terms))

    def contract_at_lm(self, leading_term, pairs):
        """Apply one labelled context, checking chirality on its selected LM term."""
        term = self.terms[leading_term]
        labels, brackets, _ = term.graph
        colors = {v: color for x, y, color in brackets for v in (x, y)}
        pairs = tuple(pairs)
        ports = [i for pair in pairs for i in pair]
        if len(ports) != len(set(ports)) or any(not 0 <= i < len(self.legs) for i in ports):
            raise ValueError('Each contraction needs two unused external slots')
        for i, j in pairs:
            x, y = term.slots[i], term.slots[j]
            if labels[x] != labels[y] or colors[x] == colors[y]:
                raise ValueError('The selected LM requires opposite chiralities on the same leg')
        result = self
        remaining = list(range(len(self.legs)))
        for i, j in pairs:
            result = result.contract(remaining.index(i), remaining.index(j))
            remaining.remove(i)
            remaining.remove(j)
        return result

    def named_row(self):
        """Add coefficients only for identical chains with identical free slots."""
        row = {}
        for term in self.terms:
            for mon, co in _named_term(term).items():
                b.add_term(row, mon, co)
        return row

    def project(self, pairs=()):
        """Close the specified epsilon pairs and symmetrize the remaining slots."""
        row = {}
        for term in self.terms:
            labels, edges, links = term.graph
            extra = tuple((term.slots[i], term.slots[j]) for i, j in pairs)
            for mon, coeff in b.normalize_graph(labels, edges, tuple(links) + extra).items():
                # The graph normalizer represents a bare epsilon on leg i
                # by the same-leg bracket m_i E. Remove its forced mass
                # factor before adding terms with other index structures.
                if term.epsilon_brackets:
                    powers = [0] * len(b.ZERO)
                    for k in term.epsilon_brackets:
                        powers[labels[edges[k][0]]-1] += 1
                    coeff = {tuple(i-j for i, j in zip(exp, powers)): v for exp, v in coeff.items()}
                    if any(min(exp) < 0 for exp in coeff):
                        raise ArithmeticError('An explicit epsilon lost its determinant mass factor')
                b.add_term(row, mon, b.pmul(term.coefficient, coeff))
        return row

    def components(self):
        for pairs in pairings(self.legs):
            yield pairs, self.project(pairs)

    def reduce(self, reducer, **options):
        """Return each labelled projection's numerator, denominator and reduction steps."""
        return {pairs: reducer.reduce(row, **options) for pairs, row in self.components()}
