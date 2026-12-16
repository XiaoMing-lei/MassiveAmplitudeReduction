# Permutation symmetry of four massive vectors from the Hilbert series

The calculation counts copies of each kinematic \(S_4\) irrep before the internal tensors are attached. Take equal masses and include both spacetime parities. The grading variable \(t\) counts derivatives. Multiply the four-field series by \(t^4\) to use canonical operator dimension.

## Character calculation

For \(g\in SO(4)\) let \(P(t,g)=1/\det_V(1-tg)\), with \(V\) the vector representation. Removing the overall field weight from the massive-vector character of [Gráf et al., Eqs. (3.19)–(3.21)](https://arxiv.org/pdf/2211.06275#page=12) gives

$$
A(t,g)=(1-t^2)(\chi_V(g)-t)P(t,g).
$$

The two subtractions impose the Klein–Gordon equation and transversality in the derivative grading. Apply the translation factor \(P^{-1}\) once to the product of all four modules, as in [Eq. (2.1)](https://arxiv.org/pdf/2211.06275#page=6).

For a cycle of length \(r\), only diagonal assignments around the cycle contribute to the trace in the tensor product. Its contribution is \(A(t^r,g^r)\). Total momentum is invariant under permutations of the four legs. For a permutation of cycle type \(\mu=1^{a_1}2^{a_2}\cdots\), the trace series is therefore

$$
T_\mu(t)=\int_{SO(4)}d\mu(g)\ P(t,g)^{-1}
             \prod_r A(t^r,g^r)^{a_r}.
$$

For example, a transposition contributes \(A(t,g)^2 A(t^2,g^2)\) under the common integral. Character orthogonality gives the generating function for the multiplicity of shape \(\lambda\),

$$
H_\lambda(t)=\frac1{24}\sum_{\mu\vdash4}|C_\mu|\,\chi_\lambda(\mu)^*\, T_\mu(t).
$$

There is no extra factor of \(\dim\lambda\) in a multiplicity. To obtain the total dimension of the isotypic component, multiply the result by that factor.

## Exact character projection

Use the class order \(1,(12),(12)(34),(123),(1234)\), with sizes \(1,6,3,8,6\). At four derivatives the five traces are \(141,1,25,-3,3\). For the shape \([2,2]\) the character is \(2,0,2,-1,0\), giving

$$
[t^4]H_{[2,2]}=\frac{2(141)+3(2)(25)+8(-1)(-3)}{24}=19 .
$$

| Derivatives | [4] | [3,1] | [2,2] | [2,1,1] | [1,1,1,1] | Dimension |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 1 | 0 | 1 | 4 |
| 2 | 4 | 6 | 8 | 5 | 3 | 56 |
| 4 | 9 | 14 | 19 | 15 | 7 | 141 |

At \(D=4\) these multiplicities account for \(9+3(14)+2(19)+3(15)+7=141\) dimensions. For a single neutral vector, the nine symmetric structures comprise eight primaries and the descendant obtained by multiplying the symmetric zero-derivative amplitude by \(s^2+t^2+u^2\).

These are the multiplicities first appearing at each derivative order. Summing the rows through each bound gives Table II, with dimensions \(4,60,201\). For instance, the cumulative multiplicity of \([2,2]\) through four derivatives is \(1+8+19=28\). The calculation recovers all 15 increments and all 15 traces of the independent reduction data. The Hilbert series gives the multiplicities without choosing explicit amplitudes or providing a reduction map.

## Related channels

Write the five multiplicity series as \(a,b,c,d,e\) in the table order. Averaging over the subgroup that permutes identical fields gives the following checks against [Arzate, Chang and Jacobo, Eq. (9)](https://arxiv.org/pdf/2312.03821#page=6), after dropping the common weight of the four vector fields.

| Fields | Identical-leg subgroup | Series | First three coefficients |
|---|---|---|---|
| \(ZZZZ\) | \(S_4\) | \(a\) | 1, 4, 9 |
| \(W^+W^+W^-W^-\) | \(S_2\times S_2\) | \(a+b+c\) | 2, 18, 42 |
| \(W^+W^-ZZ\) | \(S_2\) | \(a+2b+c+d\) | 2, 29, 71 |

These three series verify three combinations of five unknowns. The independent computation agrees with all three through ten derivatives. The script checks the amplitude data through four derivatives only.

Run [the character calculation](../Python/hilbert_s4.py) from the supplement root with the command below. The script expands in \(t\) and the two \(SU(2)\) weight variables, performs the Weyl projections and checks the [class traces and multiplicities](hilbert_s4.json). It reads the [p-basis](p_basis.json) only after computing all coefficients.

~~~sh
python Python/hilbert_s4.py
~~~
