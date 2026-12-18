# Spinor, trace and basis conventions

All momenta are outgoing. We use \(p_i^2=m_i^2\) and \(E=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). The two columns of each spinor matrix \(L_i,R_i\) carry upper little-group indices. We set \(\det L_i=\det R_i=m_i\) and define

$$
\langle\boldsymbol{i}^I\boldsymbol{j}^J\rangle=(L_i^T E L_j)^{IJ},\qquad
[\boldsymbol{i}^I\boldsymbol{j}^J]=(R_i^T E R_j)^{IJ},\qquad
P_i=L_i E R_i^T,\qquad \bar P_i=-E P_i^T E .
$$

The identity \(A^T E A=(\det A)E\) gives the same-leg brackets \(m_i E^{IJ}\) for both chiralities. Also \(P_i\bar P_i=m_i^2\mathbf1\). Joining two brackets across an internal little-group pair inserts \(E\). For example,

$$
\langle\boldsymbol{i}|p_k|\boldsymbol{j}]
=(L_i^T E L_k) E (R_k^T E R_j),\qquad
\langle\boldsymbol{i}|p_i|\boldsymbol{i}]=-m_i^2 E .
$$

For comparison, [Durieux et al., Eqs. (A.6), (A.8) and (A.13)–(A.14)](https://arxiv.org/pdf/1909.10551#page=33) use opposite signs for the two same-leg brackets with upper little-group indices. For their pure-bracket Eq. (3.30), aligning the label order and changing the sign of every angle bracket gives Eq. (7) of the paper. Expressions with momentum insertions require consistent index contractions.

## Scalar products

We reserve \(s_{ij}\) for the Mandelstam invariant. In these conventions

$$
\operatorname{tr}(p_i\bar p_j)=2p_i\cdot p_j=s_{ij}-m_i^2-m_j^2,\qquad
s_{ij}=(p_i+p_j)^2.
$$

The public Mathematica expression `TensorTrace[{i,j}]` denotes the physical two-spinor trace. Its compatibility alias `ScalarProduct[i,j]` has the same value. In the serialized contraction data, a closed unit represents minus the ordinary cyclic matrix trace of the bracket matrices with the joining \(E\)'s inserted. For example, the stored two-bracket unit on \(i,j\) represents \(-\operatorname{tr}(p_i\bar p_j)\). The public trace constructor and the displayed two-momentum formulas already include this conversion. Each open chain is read in its stored order.

## Projectors and saved vectors

For the standard tableau filled in row order, let \(R_T\) and \(C_T\) preserve its rows and columns, respectively. In the group algebra we use

$$
\mathcal Y_\lambda=\frac{1}{h_\lambda}\sum_{c\in C_T,\,r\in R_T}
\operatorname{sgn}(c)\,c r,\qquad \mathcal Y_\lambda^2=\mathcal Y_\lambda ,
$$

where \(h_\lambda\) is the product of hook lengths. The row sum acts first. The integer implementation can omit the common positive normalization when selecting independent columns. It relabels a retained column for each standard tableau, clears denominators and divides by the positive greatest common divisor of the resulting integer coefficients. These are the primitive vectors recorded in [p_basis.json](FourVector/p_basis.json). Coordinates use one-based positions in [basis.json](FourVector/basis.json), with the common mass set to one.

For the fully symmetric shape the first vector stored is \(2\mathcal{B}_{15}-\mathcal{B}_{16}-\mathcal{B}_{28}+2\mathcal{B}_{29}=3\mathcal Y_{[4]}\mathcal{B}_{15}\). For the shape \([2,2]\) the first is \(\mathcal{B}_{16}+\mathcal{B}_{28}-\mathcal{B}_{29}=\tfrac32\mathcal Y_{[2,2]}\mathcal{B}_{15}\). For both shapes this rescaling is applied only when recording basis vectors. The End Matter denotes the Young diagram by \(\mu\) and uses the same normalization.

## Reproduction

From the supplement directory, run the following checks.

~~~sh
python Python/check_signs.py
python Python/check_young.py
~~~

The first script uses exact rational matrices to test same-leg brackets, momentum conservation, the two Schouten reductions and Eq. (7) on 27 spin projections, and two- and four-momentum traces. The second reconstructs the permutation matrices from the complete map and checks the example for \(\mathcal{B}_{97}\), both Young projections given above and all five idempotents. Their traces are \(14,20,28,20,11\) as in the last row of Table II.
