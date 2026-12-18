# Tensor reduction and its verification

The constructor takes a multiplicity. It has no target spin assignment or amplitude basis. The reducer takes a catalog and a polynomial. It can record a derivation without enumerating a physical sector. The final procedure below is a separate check on a specified finite space.

## Ordering and matching

Represent a term by its bracket copies, pairings and named free slots. Keep its mass coefficient separate. Apply same-leg determinants and remove contracted same-chirality pairs first. Canonicalize chain reversal and trace rotation and reversal with their signs. Combine equal terms. Retain all free slots of open identities until a physical projection is requested.

~~~text
key(T):
    d = number of brackets
    U = sorted bracket variables after erasing the pairings
    C = chain and trace data in the tie-breaker order
    return (d, U, C)

prepare(F, x, embedding):
    embed every term of F with exactly the same added factors and pairings
    apply determinants, canonicalize and collect
    protect x throughout the following elimination
    while a term larger than x remains:
        reduce the largest such term with an admissible independent rule
        discard a branch with no such rule or a repeated upper part
    accept only if x survives and is the actual leading monomial
    solve for x and retain the elimination record
~~~

The first two entries of the key define a layer. In U use graded reverse lexicographic order with Eq. (5) of the paper. In C compare the histograms of factor lengths from longest down, then the negative trace counts, then the sorted factor keys at each length. Factor keys compare type, unbolded product, labels and chiralities. For ordered slots use their incidences to resolve a remaining tie. See [ssyt_order.py](Python/source/ssyt_order.py) and the End Matter.

The original momentum identity has one prescribed head. Other identities admit their highest-layer terms as possible matches. A match must preserve the contractions on the selected bracket copies. A preparation cannot depend on the step it is meant to justify. If the protected monomial disappears, another placement of the same rule or a different sequence of reductions may work. A monomial is irreducible when it admits no direct or prepared replacement. Eliminating larger terms is a search for a decreasing identity. A provisional match never licenses a replacement by itself.

## Construction

~~~text
start with all prescribed momentum and Schouten rules of both chiralities
queue their pairs, including self-pairs
while work remains at the lowest pending degree:
    for each pending pair and compatible pair of potential heads:
        enumerate distinct maximal compatible bracket identifications
        for disjoint heads include the connecting one-pair contractions
        instantiate both identities with their recorded slot maps
        protect their common monomial h and prepare the competing rows
        retain only rows led by h after determinant preparation
        group the monic rows by the entire normalized leading layer
        within each group subtract a reference row from each alternative
        queue distinct resulting S-polynomials
    reduce all terms of each pending S-polynomial
    strip common factors, recheck and discard a zero remainder
    register a new primitive nonzero rule with its indexed derivation
    interreduce generated rules and reopen affected comparisons
    queue pairs involving new and changed rules
~~~

Fig. 3(b) and Eq. (18) illustrate cancellation of the entire leading layer. Write the monic identities as \(h-P\) and \(h-Q\). If a term in the layer of \(h\) survives subtraction, the routine skips that subtraction at \(h\). Interchange the identities if necessary so that the largest surviving term \(x\) occurs in \(P\). If we can protect \(x\) in the first identity and use \(h\to Q\) there, we obtain \(Q-P\) with leading monomial \(x\), as in Fig. 3(a). After further contractions the surviving terms can cancel or become reducible to lower layers.

An empty queue means that the scheduled comparisons have finished. The [six-point counters](Catalogs/n6_construction_result.json) record 2,205 occasions on which no reference with a matching leading layer was found. These events include the first member of each class and need not produce independent remainders.

The three-point example in the paper derives the physical relation \(\mathsf F=0\) using the two \(S_{1233}\) identities. [P22](Catalogs/n3_d6.json) records the derivation from parents 16 and 10, the two \(S_{1123}\) identities. Use the ordered slots in that record for further contractions.

## Reduction of an input

~~~text
while the collected input is nonzero:
    select its largest monomial x
    search the n-point catalog for heads dividing x
    for each compatible embedding, try a direct or prepared replacement
    if one succeeds:
        substitute, collect and record the rule, coefficient and slot map
    otherwise:
        move the term to the output
return the collected output and, when requested, the sequence of steps
~~~

Each accepted substitution replaces the pivot by strictly smaller monomials. Only finitely many monomials occur at the given multiplicity up to the input bracket degree. The [example notebook](Mathematica/AmplitudeReduceExamples.nb) displays the sequence of steps. The physical-sector checks play no role in choosing a replacement.

## Independent rank checks

| Legs | Maximum bracket degree | Labeled spin assignments | Inputs | Terminal columns | Sum of ranks |
|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 150 | 15,878 | 1,098 | 1,098 |
| 4 | 5 | 397 | 56,663 | 11,620 | 11,620 |
| 5 | 4 | 91 | 19,876 | 5,502 | 5,502 |
| 5 | 5 | 80 | 61,360 | 16,120 | 16,120 |
| 6 | 4 | 201 | 65,471 | 21,620 | 21,620 |
| 6 | 5 | 300 | 334,920 | 99,360 | 99,360 |

The three- and four-point tests cover all spin assignments in the stated degree ranges. For five and six points we start with five low-spin combinations and add the spin content of every active generated rule. For each combination we take the larger of four and the highest bracket degree required by those rules. This gives the eight rows below. The bound is on bracket degree \(d\), distinct from the derivative order \(D\) in the four-vector calculation.

### Labeled spin assignments at five and six points

Unlisted legs are scalars. For each multiplicity, \(N\) counts distinct assignments of the spins to labeled legs. The next two columns give input and terminal counts **per assignment**. Every assignment was checked separately. The rank equals the terminal count in each case.

| Nonzero spins | Maximum \(d\) | \(N_5\) | Inputs at 5 | Terminals at 5 | \(N_6\) | Inputs at 6 | Terminals at 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| None | 4 | 1 | 96 | 22 | 1 | 226 | 60 |
| 1/2, 1/2 | 4 | 10 | 216 | 38 | 15 | 410 | 88 |
| 1, 1 | 4 | 10 | 134 | 39 | 15 | 209 | 72 |
| 1/2, 1/2, 1 | 4 | 30 | 264 | 58 | 60 | 418 | 112 |
| 1, 1, 1 | 4 | 10 | 116 | 51 | 20 | 149 | 73 |
| 1/2, 1/2, 1, 1 | 4 | 30 | 240 | 82 | 90 | 310 | 122 |
| 1/2, 1, 1, 3/2 | 5 | 60 | 608 | 176 | 180 | 786 | 264 |
| 1/2, 1/2, 1/2, 1, 3/2 | 5 | 20 | 1,244 | 278 | 120 | 1,612 | 432 |

For example, two spin-1/2 particles, two vectors and one scalar give \(5!/(2!2!)=30\) assignments. At six points there are two scalars and \(6!/(2!2!2!)=90\) assignments. Each JSON record gives the ordered list \(2s_i\) in `free_indices`. The scalar row has one assignment at either multiplicity.

### Spanning and independence

At fixed spins we pair free spinors in every possible way and distribute the remaining bracket degree among alternating chains and traces. Traces of length four with a repeated label reduce to masses and shorter traces. Traces of length six exceed these bounds.

For each reducible input the script selects one admissible replacement. It checks that the pivot is nonzero and every output belongs to the same list and lies strictly below the input. This gives one triangular relation per reducible monomial. By induction every input is a linear combination of terminal monomials. At five and six points the script also evaluates each selected relation at three on-shell points as a consistency check. The identities themselves follow from the catalog derivations. The separate rank test below certifies independence.

All 20 five-point and all 39 six-point generated rules occur among the selected replacements. The counts in `selected_parents` record applications of each parent as the selected rule. Changing the order of testing can select a different admissible rule. The 1,219 labeled spin assignments in the table cover the stated degree ranges. The independence test certifies uniqueness in each such sector at generic masses. Exhausting the queue alone does not prove coverage under arbitrary further contractions.

### On-shell rank

Over the field of order 1,000,003 choose nonzero masses and the first \(n-2\) momenta on shell. Set \(K=-\sum_{i=1}^{n-2}p_i\) and require \(\det K\ne0\). Choose the final two momenta \(KZ\) and \(K(I-Z)\), where

$$
\det Z=\frac{m_{n-1}^2}{\det K},\qquad
\operatorname{tr} Z=1+\frac{m_{n-1}^2-m_n^2}{\det K}.
$$

The two determinants then give the required mass shells. On each leg contract every free index with the same auxiliary spinor \((1,t_i)\). The evaluation uses the [spinor matrices](CONVENTIONS.md) directly. Selecting independent rows gives a square minor with nonzero determinant for each listed sector. The construction is rational in the masses and free parameters, so this specialization proves independence for generic masses. Special masses can require their own rank test.

The [five-point](Catalogs/finite_checks/n5_sectors.json) and [six-point](Catalogs/finite_checks/n6_sectors.json) files include the ordered assignments, terminal indices, nonzero determinants modulo the prime, selected row numbers, seeds and rule usage. To reconstruct and compare all recorded values, run the following commands from the supplement root.

~~~sh
python Python/check_higher_point.py --n 5
python Python/check_higher_point.py --n 6
~~~

The [three-point check](Catalogs/finite_checks/n3_d6.json) covers \(d\le6\). The [four-point check](Catalogs/finite_checks/n4_d5_rank.json) and its [independent replay](Catalogs/finite_checks/n4_d5_audit.json) cover \(d\le5\). The 397 four-point assignments include all 199 from the [earlier check](Catalogs/finite_checks/n4_d4_rank.json) through \(d=4\). The four-vector sector contains 108 irreducible monomials through \(d=5\). The separate four-vector calculation through \(D=4\) includes all 201 basis elements. In that calculation, [the mass grading](FourVector/MASS_GRADING.md) ensures that the derivative window is closed. Once all terminal columns in a closed window are independent, two legal reductions of the same amplitude must give identical coordinates, since their difference lies in the kernel of a full-column-rank evaluation matrix.
