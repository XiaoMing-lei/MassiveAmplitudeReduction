# Changes since arXiv v1

This note compares [arXiv:2611.14270v1](https://arxiv.org/pdf/2611.14270v1) and its [original code and catalogs](https://github.com/XiaoMing-lei/MassiveAmplitudeReduction/tree/ffe702ccb769a875414f65ea2374c0a1775fa7b1) with the [revised paper](ver_4.2.pdf) and the accompanying code. Section and equation numbers below refer to the revised paper unless marked v1.

**The monomial order is unchanged.** What changed is how we obtain a decreasing replacement in a given contraction context and which consequences of the identities we store as separate rules. In the four-vector calculation, the ordered basis and every mass-dependent coefficient of all 39,945 original reductions agree with v1. The revised four-point catalog uses 61 rules in place of 179.

## 1. Order and normal forms

### What stays fixed

Both versions apply the mass determinants first and compare tensor monomials in the same order.

1. Compare the bracket degree \(d\), counting masses as coefficients.
2. At equal degree, erase the little-group contractions and compare the resulting bracket products in graded reverse lexicographic order. The variable order in v1 Eq. (1) is illustrated by Eq. (5) of the revision. Angle brackets follow the lexicographic order of their label pairs and square brackets follow the reverse order.
3. For a tied bracket product, compare the contraction patterns. Compare factor lengths from longest to shortest, then trace counts at each length, then the sorted individual factors. A longer factor wins at the first difference. At the first differing trace count, fewer traces rank higher.

The first two comparisons define a **layer**. Naming this layer makes it possible to distinguish cancellation of one monomial from cancellation of all terms with its bracket content. It introduces no new comparison. The current [order implementation](Python/source/ssyt_order.py) also handles factors longer than the initial lookup table. Ordered free slots are retained internally when further contractions are possible.

### What we compared

A shared order alone would not establish that two finite catalogs give the same representatives. We checked both the representatives and their coefficients.

| Comparison | Result |
|---|---|
| Ordered basis of four labeled vectors through four derivatives | The same 201 tensor monomials in the same order |
| Full four-vector map at independent masses | All 39,945 columns agree, including 1,937,892 nonzero entries |
| Archived examples evaluated on identical inputs | All 1,110 four-point records and the five-point record agree |
| Generated identities stored in the v1 catalogs | All 6 three-point, 125 four-point and 962 five-point polynomial rows reduce to zero with the revised catalogs |

For the full map we matched inputs by their bracket factors and contractions. We compared coefficients as exact functions of the four masses by cross-multiplying denominators. This tests more than the dimensions of the spaces or numerical agreement at sampled momenta. The archived four-vector run used the same 179 parent records as the released v1 catalog.

The last row tests the physical projections of the stored identities. It does not test every possible additional contraction of their open indices. Likewise, the agreement of the maps is a statement about the inputs compared. A proof that both algorithms always give the same normal form outside these tests would require a separate argument.

## 2. Changes to the reducer

The v1 prescription worked at descending bracket degree. At each degree it first exhausted replacements that lowered the degree or the unbolded bracket product. It then applied replacements that only changed the contraction structure. It prepared the right-hand side of a contextual replacement before assigning it to a stage.

The revised [reducer](Python/source/reduce_amplitude.py) takes the largest remaining monomial \(x\) and looks for a strictly decreasing replacement. It uses the following steps.

1. **Match a potential leading monomial.** A candidate must divide \(x\) with its required contractions intact. The momentum identities retain their prescribed leading momentum. For an identity with several terms in its highest layer, the contraction context can determine which one leads.
2. **Prepare only as far as needed.** Embed the full identity with the same slot assignments. If \(x\) leads, solve for it directly. Otherwise protect \(x\) and use independent replacements on the larger terms. A branch succeeds only if \(x\) survives as the actual leading monomial. A different embedding or elimination sequence may succeed where the first fails.
3. **Substitute and collect.** Every resulting term is smaller than \(x\). A same-layer step is allowed as soon as the contraction tie-breaker decreases. Remaining reductions of the right-hand side proceed in the main loop. The reducer can retain the identities and contraction maps used along the way.

This distinction affects the recorded steps. For the three inputs in v1 Table II, the collected outputs still have 15, 22 and 31 monomials. The v1 table reported 14, 24 and 37 steps. In a fresh Python process per input the current [examples](examples/reference.json) take 14, 28 and 44 steps. Preparation and caching can change the selected sequence.

### Why a v1 rule can disappear

Consider the three-point rule \(R_1\) in the v1 End Matter. Write

$$
\begin{aligned}
x&=\langle\boldsymbol{23}\rangle
 [\boldsymbol{1}|\bar p_3|\boldsymbol{1}\rangle,\\
h&=\langle\boldsymbol{13}\rangle
 [\boldsymbol{1}|\bar p_3|\boldsymbol{2}\rangle .
\end{aligned}
$$

These monomials belong to the same layer, with \(h\succ x\). The embedded angle Schouten identity \(\mathsf S^{\rm a}_{1233}\) and momentum conservation \(\mathsf M_{21}\) give

$$
\begin{aligned}
x&=h+m_3\langle\boldsymbol{12}\rangle[\boldsymbol{13}],\\
h&=m_1\langle\boldsymbol{12}\rangle\langle\boldsymbol{13}\rangle
  +m_2[\boldsymbol{12}]\langle\boldsymbol{13}\rangle .
\end{aligned}
$$

The first line by itself cannot serve as a replacement for \(x\), since it introduces the larger \(h\). Substitution of the second line removes \(h\) and gives exactly the old \(R_1\) replacement. The revised catalog therefore needs no separate entry for it. Of the six v1 additions at three points, the scalar relation and the three-vector identity \(\mathsf F\) of Eq. (7) remain as generated rules.

## 3. Changes to the constructor

Both versions start from the \(n^2\) momentum identities and both chiralities of Schouten identities, including repeated particle labels. Both examine minimal common contractions and require an actual common leading monomial before cancellation. The main changes concern the preparation of the two identities and the decision to form an \(S\)-polynomial.

- **Keep the slots of an identity fixed.** The revised constructor carries the ordered little-group slots through the derivation of a generated identity. It applies the recorded embedding before projecting the remaining free indices onto a physical spin state. For example, a term proportional to \(\epsilon^{IJ}\) vanishes if \(I,J\) are symmetrized together but can contribute if one is first contracted with another factor.
- **Prepare both routes at the overlap.** At a minimal common contraction, hold the same monomial \(h\) fixed in both embedded identities. Require it to lead both prepared identities and normalize its coefficient to one in each. This incorporates overlaps exposed by the new preparation procedure.
- **Compare the entire leading layer.** In v1, cancellation of the common leading monomial triggered the comparison. The revised constructor groups the monic identities at \(h\) by all coefficients in its layer. It subtracts a reference identity from each alternative in the same group. Their entire leading layer cancels, as in Fig. 3(b) and Eq. (18). If terms survive in that layer, the constructor skips this subtraction at \(h\). In the situation of Fig. 3(a), preparation at the largest surviving term can recover the relation directly, as in the \(R_1\) example above.
- **Update the catalog.** Reduce the full difference, remove common factors and check the remainder again. A nonzero remainder gives a new rule. If a new rule simplifies an earlier generated identity, the constructor revisits the affected comparisons. The original momentum and Schouten rules are retained. A contextual application of an existing rule is counted only as an application.

The [constructor](Python/catalog_constructor.py) and the [overlap implementation](Python/source/run_prepared_overlaps.py) operate once per multiplicity. Running an individual reduction requires neither this search nor a basis or rank test.

### Catalog sizes

The counts below separate original rules from generated rules. The degree columns of v1 Table I included both. For five points the v1 total here is the size of the released finite catalog, obtained by summing those columns.

| Legs | Original | Generated in v1 | Total in v1 | Generated now | Total now | Highest retained LM degree now |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 21 | 6 | 27 | 2 | 23 | 3 |
| 4 | 54 | 125 | 179 | 7 | 61 | 4 |
| 5 | 115 | 962 | 1,077 | 20 | 135 | 5 |
| 6 | 216 | — | — | 39 | 255 | 5 |

The v1 five-point run retained rules through degree six from common inputs through degree seven. It did not reach saturation. In the revised search the scheduled comparisons finished for all four multiplicities. The three-, four- and five-point exports record bounds of 6, 8 and 10. The six-point run had no degree cutoff. The [construction records](Catalogs/table_I_unbounded.json) and [ordered-slot checks](Catalogs/fixed_slots_replay.json) give the search scope. The [identity note](Catalogs/generated_identities.pdf) collects the generic-label formulas for the 68 generated rules.

Ending the search does not by itself prove completeness. A term surviving in the leading layer at a minimal overlap may cancel or become reducible in a larger context. The revised paper separates this question from the independent proof of uniqueness in each tested sector.

## 4. New checks and applications

**Physical sectors.** At fixed labeled spins and bracket-degree bound, one decreasing replacement for each reducible monomial proves spanning by induction. Full on-shell column rank of the remaining monomials proves their independence. Any two complete reductions then agree in that sector. The [certificates](Catalogs/finite_checks) cover 1,219 labeled spin assignments at generic masses.

| Legs | Bracket degree | Labeled assignments | Scope |
|---:|---:|---:|---|
| 3 | through 6 | 150 | All assignments represented in the enumeration |
| 4 | through 5 | 397 | All assignments represented in the enumeration |
| 5 | through 4 or 5 | 171 | All labelings of the eight spin combinations in Table IV |
| 6 | through 4 or 5 | 501 | All labelings of the same eight combinations |

**Four vectors.** The derivative bound \(n_D=d-r\le4\) extends to bracket degree eight. It includes all 201 basis elements, of which 108 already occur through \(d=5\). Eliminating explicit \(p_1\) insertions by momentum conservation reduces the spanning set from 39,945 to 13,107 monomials. The [optimized map](FourVector/optimized/README.md) gives the same basis and coordinates on this subset. The [full map](FourVector/reductions.jsonl.gz) remains available. The on-shell rank is 201 for independent masses and for equal masses.

**Permutation symmetry and operators.** The revision reduces all 24 permutations of the basis at equal masses. Permutations can mix derivative orders, so the Young projections act on the cumulative spaces of dimensions 4, 60 and 201. The [explicit p-basis](FourVector/p_basis.json) gives the multiplets, and an independent [Hilbert series calculation](FourVector/HILBERT_SERIES.md) reproduces all 15 multiplicities in Table II. Combining the kinematic and internal tensors gives the following new operators at each order, as in Table III.

| Adjoint vectors | Zero derivatives | Two derivatives | Four derivatives |
|---|---:|---:|---:|
| \(SU(2)\) | 2 | 12 | 28 |
| \(SU(3)\) | 3 | 25 | 62 |
| \(SU(N)\), \(N\ge4\) | 4 | 29 | 71 |

The [construction instructions](README.md#adjoint-operators-in-table-iii) specify the internal seeds. The [Bose projection check](Python/check_bose.py) independently verifies the ranks of the simultaneous projections.

## Reproducing the comparison

Install the [Python dependencies](Python/requirements.txt) and run the following command from the repository root with assertions enabled.

~~~sh
python Python/compare_arxiv_v1.py
~~~

The [comparison script](Python/compare_arxiv_v1.py) reads only JSON from the [v1 commit](https://github.com/XiaoMing-lei/MassiveAmplitudeReduction/commit/ffe702ccb769a875414f65ea2374c0a1775fa7b1). It replays the old polynomial rows and examples with the current reducer. These checks require a Git checkout containing that commit.

The original full four-vector run was archived separately. Its ordered basis and all columns were compared directly with the revised map. The script records the SHA-256 fingerprint of the original calculation after ordering terms by basis index and mass powers and normalizing the denominator sign. Running it with `--map-only` compares the distributed map to that fingerprint without Git history. This step checks the saved result without rerunning the historical constructor.
