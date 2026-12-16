# Four-vector basis through four physical derivatives

Four distinguishable massive vectors, with all free little-group indices on each leg symmetrized. Both parities are included. Masses are coefficients. No Bose projection is imposed.

All columns were selected by tensor-rule irreducibility. The component evaluations below validate the complete list; they select no columns.

The physical derivative degree is \(\delta=d-r=q+n_F\), where a mixed-chirality free pair is a dimensionless vector polarization. Since there are four open chains, \(d=4+q\); hence \(\delta\le4\) implies \(d\le8\).

The 39,945 exact reductions are in [reductions.jsonl.gz](reductions.jsonl.gz). The [basis](basis.json) and [run record](report.json) give 4, 56 and 141 new amplitudes at zero, two and four derivatives. The [rank replay](rank_replay.json) verifies a nonzero minor of order 201. Two-momentum traces below use \(\operatorname{tr}(p_i\bar p_j)=2p_i\cdot p_j\).

## Index convention

The index in \(\mathcal B_i\) is the one-based position in [basis.json](basis.json). The entries below also have a local position within derivative order \(D\). Use the global index for the manuscript, [p-basis](p_basis.json) and reduction maps.

For a fixed Young diagram, process the seeds in increasing \(D\), breaking ties by global index. Keep a projected column when it increases the rank of all columns retained so far for that shape. The lower-order columns remain in the rank test.

| Fully symmetric seed | Derivative order | Position at that order |
|---|---:|---:|
| \(\mathcal B_{15}\) | 0 | 1 |
| \(\mathcal B_2\) | 2 | 1 |
| \(\mathcal B_7\) | 2 | 4 |
| \(\mathcal B_{17}\) | 2 | 12 |
| \(\mathcal B_{125}\) | 2 | 53 |

In common-mass units the part of the last projection along the order-zero monomials is

$$
\left.\mathcal Y_{[4]}\mathcal B_{125}\right|_{D=0}
=\mathcal B_{15}-\tfrac13\mathcal B_{16}-\tfrac23\mathcal B_{28}.
$$

It is not proportional to the sole invariant in that subspace. Omitting this part would therefore destroy Bose symmetry. The [Young projection test](../Python/check_young.py) checks the full list of selected symmetric seeds and this identity with the hook-length normalization.

## Physical derivative degree 0: 4 monomials

**\(\mathcal B_{15}\)** (position 1)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{16}\)** (position 2)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{28}\)** (position 3)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{29}\)** (position 4)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

## Physical derivative degree 2: 56 monomials

**\(\mathcal B_{2}\)** (position 1)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{5}\)** (position 2)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{6}\)** (position 3)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{7}\)** (position 4)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{8}\)** (position 5)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{9}\)** (position 6)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{10}\)** (position 7)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{11}\)** (position 8)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{12}\)** (position 9)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{13}\)** (position 10)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{14}\)** (position 11)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{17}\)** (position 12)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{18}\)** (position 13)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{20}\)** (position 14)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{22}\)** (position 15)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{23}\)** (position 16)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{24}\)** (position 17)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{25}\)** (position 18)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{26}\)** (position 19)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{27}\)** (position 20)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{30}\)** (position 21)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{31}\)** (position 22)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{32}\)** (position 23)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{34}\)** (position 24)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{35}\)** (position 25)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{36}\)** (position 26)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{37}\)** (position 27)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{39}\)** (position 28)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{40}\)** (position 29)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{41}\)** (position 30)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{42}\)** (position 31)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{44}\)** (position 32)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{45}\)** (position 33)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{46}\)** (position 34)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{48}\)** (position 35)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{49}\)** (position 36)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{57}\)** (position 37)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{58}\)** (position 38)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{66}\)** (position 39)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{67}\)** (position 40)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{68}\)** (position 41)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{69}\)** (position 42)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{71}\)** (position 43)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{76}\)** (position 44)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{77}\)** (position 45)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{79}\)** (position 46)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{81}\)** (position 47)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{82}\)** (position 48)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{89}\)** (position 49)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{94}\)** (position 50)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{96}\)** (position 51)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{97}\)** (position 52)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{125}\)** (position 53)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{126}\)** (position 54)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{135}\)** (position 55)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{162}\)** (position 56)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

## Physical derivative degree 4: 141 monomials

**\(\mathcal B_{1}\)** (position 1)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{3}\)** (position 2)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{4}\)** (position 3)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

**\(\mathcal B_{19}\)** (position 4)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{21}\)** (position 5)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]
$$

**\(\mathcal B_{33}\)** (position 6)

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{3}]
$$

**\(\mathcal B_{38}\)** (position 7)

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle
$$

**\(\mathcal B_{43}\)** (position 8)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{47}\)** (position 9)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{50}\)** (position 10)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{51}\)** (position 11)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{52}\)** (position 12)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

**\(\mathcal B_{53}\)** (position 13)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{54}\)** (position 14)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{55}\)** (position 15)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{56}\)** (position 16)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{59}\)** (position 17)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{60}\)** (position 18)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{61}\)** (position 19)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{62}\)** (position 20)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{63}\)** (position 21)

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{64}\)** (position 22)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{65}\)** (position 23)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{70}\)** (position 24)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{72}\)** (position 25)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{4}|p_{3}|\mathbf{4}\rangle
$$

**\(\mathcal B_{73}\)** (position 26)

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{74}\)** (position 27)

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{75}\)** (position 28)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{78}\)** (position 29)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{80}\)** (position 30)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{83}\)** (position 31)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{84}\)** (position 32)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{85}\)** (position 33)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

**\(\mathcal B_{86}\)** (position 34)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{87}\)** (position 35)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{88}\)** (position 36)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{90}\)** (position 37)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{91}\)** (position 38)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

**\(\mathcal B_{92}\)** (position 39)

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{93}\)** (position 40)

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{95}\)** (position 41)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{98}\)** (position 42)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{99}\)** (position 43)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{100}\)** (position 44)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{101}\)** (position 45)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

**\(\mathcal B_{102}\)** (position 46)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

**\(\mathcal B_{103}\)** (position 47)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

**\(\mathcal B_{104}\)** (position 48)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{105}\)** (position 49)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{106}\)** (position 50)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{107}\)** (position 51)

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{108}\)** (position 52)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{109}\)** (position 53)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{110}\)** (position 54)

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{111}\)** (position 55)

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{112}\)** (position 56)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{113}\)** (position 57)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{114}\)** (position 58)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{115}\)** (position 59)

$$
[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{116}\)** (position 60)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{117}\)** (position 61)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{118}\)** (position 62)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{119}\)** (position 63)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{120}\)** (position 64)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{121}\)** (position 65)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{122}\)** (position 66)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{123}\)** (position 67)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{124}\)** (position 68)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{127}\)** (position 69)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{128}\)** (position 70)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{129}\)** (position 71)

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{130}\)** (position 72)

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{131}\)** (position 73)

$$
[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{132}\)** (position 74)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{133}\)** (position 75)

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{134}\)** (position 76)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{136}\)** (position 77)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{137}\)** (position 78)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{138}\)** (position 79)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{139}\)** (position 80)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{140}\)** (position 81)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{141}\)** (position 82)

$$
\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{142}\)** (position 83)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{143}\)** (position 84)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{144}\)** (position 85)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{145}\)** (position 86)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{146}\)** (position 87)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{147}\)** (position 88)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{148}\)** (position 89)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{149}\)** (position 90)

$$
\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

**\(\mathcal B_{150}\)** (position 91)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{151}\)** (position 92)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{152}\)** (position 93)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{153}\)** (position 94)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{154}\)** (position 95)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{155}\)** (position 96)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{156}\)** (position 97)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{157}\)** (position 98)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{158}\)** (position 99)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{159}\)** (position 100)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{160}\)** (position 101)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{161}\)** (position 102)

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{1}|p_{3}|\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

**\(\mathcal B_{163}\)** (position 103)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{164}\)** (position 104)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{165}\)** (position 105)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

**\(\mathcal B_{166}\)** (position 106)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{167}\)** (position 107)

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{3}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{168}\)** (position 108)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{169}\)** (position 109)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{170}\)** (position 110)

$$
\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

**\(\mathcal B_{171}\)** (position 111)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{3}|\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

**\(\mathcal B_{172}\)** (position 112)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{173}\)** (position 113)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{174}\)** (position 114)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{175}\)** (position 115)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{176}\)** (position 116)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{177}\)** (position 117)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{178}\)** (position 118)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{179}\)** (position 119)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{180}\)** (position 120)

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{181}\)** (position 121)

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{182}\)** (position 122)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{183}\)** (position 123)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{184}\)** (position 124)

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{185}\)** (position 125)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{186}\)** (position 126)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{187}\)** (position 127)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{188}\)** (position 128)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{189}\)** (position 129)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{190}\)** (position 130)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{191}\)** (position 131)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{192}\)** (position 132)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{193}\)** (position 133)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{194}\)** (position 134)

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{195}\)** (position 135)

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{196}\)** (position 136)

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{197}\)** (position 137)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\operatorname{tr}(p_3\bar p_4)\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{198}\)** (position 138)

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\operatorname{tr}(p_3\bar p_4)\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{199}\)** (position 139)

$$
-[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,\operatorname{tr}(p_3\bar p_4)
$$

**\(\mathcal B_{200}\)** (position 140)

$$
-[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,\operatorname{tr}(p_2\bar p_4)
$$

**\(\mathcal B_{201}\)** (position 141)

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\operatorname{tr}(p_2\bar p_4)\,\operatorname{tr}(p_2\bar p_4)
$$
