# Derivative order and mass dependence for four vectors

## Why the pivot is constant in the four-point catalog

The [grading check](../Python/check_derivative_order.py) inspects the original indexed data of all 61 parent identities. Each of the 54 momentum and Schouten relations starts at degree two. The seven generated relations have polynomial total degrees \(2,3,3,4,4,4,4\), equal in each case to the largest bracket degree. Their indexed denominators are numerical constants. This equality of degrees is essential. The homogeneous three-vector relation in Eq. (7) of the paper, for instance, has total degree four and bracket degree three.

A degree-\(d\) input is matched on actual bracket copies. Adding the remaining brackets to the matched head raises its bracket degree and the total degree of the relation by the same amount. A determinant evaluation can replace brackets by masses, preserving total degree. A term that loses a bracket this way cannot supply a degree-\(d\) pivot. In a homogeneous polynomial of total degree \(d\), all surviving degree-\(d\) terms have numerical coefficients. Eliminating another term of this degree with an established replacement uses only numerical pivots. Induction over the steps of a successful preparation gives a nonzero constant at every admitted degree-\(d\) pivot. Terms of lower bracket degree cannot return to degree \(d\). The resulting coefficients are polynomials in the masses.

This argument covers all admissible replacements for this catalog. The additional computational replay follows one selected replacement per reducible input. Uniqueness at a special mass assignment also requires independence there. The separate equal-mass check has rank 201.

## Why the derivative order is preserved as a filtration

In the [spinor conventions](../CONVENTIONS.md), the vector on leg \(i\) has two symmetrized free little-group indices. Let \(b_i=1\) when the two free spinors have opposite chirality and \(b_i=0\) otherwise. Then \(r=\sum_i b_i\). A monomial of bracket degree \(d\) has \(d-4\) momentum insertions and \(4-r\) field strengths. Its derivative order is \(D=d-r\), and the canonical dimension of the associated four-vector operator is \(4+D\).

Treat the four masses as independent variables. On one leg make the formal substitution

$$
L_i\longmapsto {\rm i}L_i,\qquad R_i\longmapsto-{\rm i}R_i .
$$

The momentum matrix \(L_i E R_i^T\) stays fixed and both determinants change sign, so \(m_i\mapsto-m_i\). A polarization is unchanged and a same-chirality pair changes sign. The original identities respect these independent sign changes, as do homogeneous substitutions and cancellations. Equivalently, the independent basis fixes the transformation of each coordinate by uniqueness.

Consider a term \(m^e M'\) obtained from \(M\), with \(m^e=\prod_i m_i^{e_i}\). Comparing signs on each leg and total degree gives

$$
e_i\equiv b_i-b_i'\pmod 2,\qquad
\sum_i e_i=d-d'.
$$

If the coefficient is polynomial, \(e_i\ge 0\), so every leg that changes type contributes at least one power of its mass. Consequently

$$
r-r'\le\sum_i |b_i-b_i'|\le\sum_i e_i=d-d',
\qquad D'\le D .
$$

The full monomial order decreases strictly. Both \(d\) and \(D\) may stay fixed. For example, the endpoint contraction \(\langle\boldsymbol1|p_1|\boldsymbol2]=-m_1[\boldsymbol1\boldsymbol2]\) with spectator factor \([\boldsymbol1\boldsymbol2]\langle\boldsymbol3\boldsymbol4\rangle[\boldsymbol3\boldsymbol4]\) takes \((d,r)=(5,3)\) to \((4,2)\), preserving \(D=2\). A mass in the denominator would require a separate argument.

The [verification script](../Python/check_derivative_order.py) checks every nonzero term of the two supplied maps. With the option below it also replays the selected replacement on each reducible monomial in the full enumeration and tests the pivot coefficient, homogeneity, parity on every leg, and the derivative bound.

~~~sh
python Python/check_derivative_order.py --steps
~~~

The [record](derivative_order.json) covers 39,945 inputs, including 39,744 with a replacement and 201 terminal monomials. All selected pivots are constant in the masses. The complete map has 1,937,892 nonzero coordinates. The optimized map includes the extra inputs needed for relabeling and their dependencies. It has 514,085 nonzero coordinates. The checks apply to the reductions used for this four-vector calculation, with \(D\le4\).

## One amplitude with four independent masses

The [benchmark input A1](../examples/A1.json) is

$$
M=\langle\boldsymbol1\boldsymbol2\rangle
  [\boldsymbol2\boldsymbol3][\boldsymbol3\boldsymbol4]
  \langle\boldsymbol1|p_3\bar p_2|\boldsymbol4\rangle ,
\qquad (d,r,D)=(6,2,4).
$$

The [symbolic reducer](../Python/source/reduce_amplitude.py) obtains the terminal monomials and their mass polynomials from \(M\) and the four-point catalog alone. To reproduce this step from the supplement root, the following command works even if the entire FourVector directory is absent.

~~~sh
python Python/source/reduce_amplitude.py Catalogs/n4_d8.json examples/A1.json
~~~

The [sampler](../Python/source/compare_generic_mass_sampling.py) uses the supplied [201-element basis](basis.json) and assumes polynomial mass dependence. The minimum bracket degree of a four-vector monomial is four. Thus the total mass degree of a coefficient is at most two. Comparing the mixed pairs of the input and the basis element determines the allowed powers before solving for any coefficients. A related use of dimension and spinor weights to restrict mass factors appears in [Campbell, De Laurentis and Ellis, Eqs. (2.20)–(2.21)](https://arxiv.org/pdf/2504.19909#page=6).

| Mass degree | Legs changing type | Allowed coefficient |
|---|---|---|
| 0 | none | \(c\) |
| 1 | \(i\) | \(c m_i\) |
| 2 | \(i,j\) with \(i\ne j\) | \(c m_i m_j\) |
| 2 | none | \(\sum_i c_i m_i^2\) |

All other coordinates vanish. At unit masses, the program builds a reusable evaluation matrix for all 201 basis elements. It uses six on-shell momentum configurations and 81 polarization choices per configuration, selects an invertible minor and solves for the coordinates over the field of order 1,000,003. This fixes \(c\) in each of the first three cases. The last case occurs for six basis elements.

For each of \(i=1,2,3\), set \(m_i=2\) and keep the other masses at one. Evaluate the known contributions at this assignment and subtract them. The remaining six columns have full rank on one momentum configuration for each assignment. For each square combination \(f\), write \(f_0=f(1,1,1,1)\) and \(f_i=f(m_i=2)\) with the other masses fixed. Then

$$
c_i=(f_i-f_0)/3\quad(i=1,2,3),\qquad c_4=f_0-c_1-c_2-c_3.
$$

After rational reconstruction the program compares every coefficient with catalog reduction and checks two further assignments, \((2,3,4,5)\) and \((3,2,5,4)\), by independent on-shell evaluations. The [recorded runs](../examples/generic_mass_sampling.json) give all terms as a one-based basis index, four mass exponents and a rational coefficient. All 15 nonzero coefficients agree. The timing covers one input with fresh setup for the complete basis. Reusing the matrix across inputs or preparing only a restricted set of columns changes the comparison.
