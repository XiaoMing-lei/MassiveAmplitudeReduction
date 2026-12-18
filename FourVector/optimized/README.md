# Momentum elimination for the four-vector calculation

The table below gives medians from three fresh runs of the 13,107-input calculation with the released 61-rule catalog. One additional full run checked all 39,945 columns. Measurements were made on a shared machine. The [measurement record](comparison.json) lists the individual results, the catalog digest and each timing component in seconds. The [coordinate file](coordinates.jsonl.gz) and [run report](report.json) correspond to the first optimized run.

| Measurement | Optimized median (s) |
|---|---:|
| Enumeration | 1.877 |
| Catalog initialization | 0.040 |
| Replacement lookup | 58.530 |
| Exact substitution | 1.608 |
| Candidate reduction | 60.138 |
| Additional images and dependencies, including setup | 2.147 |
| Through projection, group law and rank checks | 66.892 |
| Separate comparison with archived coordinates and bases | 15.643 |

The time through projection includes enumeration, reduction, handling permutation images and checking the representation and equal-mass rank. File export and comparison with the reference map are separate. The optimized run stores 3.23 MiB in its replacement database. The full check uses 10.04 MiB.

## Why the smaller list spans

Consider a chain such as

$$
\langle\boldsymbol{2}|p_1|\boldsymbol{3}]
=-\sum_{k=2}^4\langle\boldsymbol{2}|p_k|\boldsymbol{3}].
$$

Momentum conservation permits this substitution in any open chain or trace. It changes no external spin label. It preserves the bracket degree and external chiralities before normalization. A mass determinant at an endpoint can change the number \(r\) of opposite-chirality pairs by at most one while lowering the bracket degree \(d\) by one. Internal on-shell simplifications shorten the chain without increasing \(D=d-r\). Repetition therefore gives a spanning list with no internal \(p_1\). Free spinors on leg 1 are retained. This argument concerns candidate enumeration and does not assume that such a list is irreducible or closed under relabeling.

## Checks

The smaller enumeration filters the chain and trace alphabet before forming products. It independently yields the same ordered 201 basis elements as the full enumeration. The benchmark checks the exact coordinate of every computed input against the distributed map only after forming both bases. It also checks that no candidate gains derivative order in its reduced expression.

All 24 permutations of 201 basis elements give 1,743 distinct monomials after signed canonicalization. There are 645 missing images in the smaller list. The unmodified reducer closes these under decreasing substitutions. All three optimized runs required 1,125 additional monomials including dependencies. The [saved coordinate map](coordinates.jsonl.gz) records the 13,107 initial candidates first, followed by those 1,125 extra columns. See the [individual run report](report.json) for the timings associated with this file. The resulting 24 representation matrices obey the group law. Direct on-shell evaluation checks the three adjacent transpositions. The rank at equal masses is 201 and every p-basis vector agrees with the original calculation.

For column 97 of \(R((34))\), the positive canonical input is record 453 of the [optimized map](coordinates.jsonl.gz) and record 525 of the [full map](../reductions.jsonl.gz), counting from one. Swapping legs 3 and 4 reverses the angle bracket \(\langle34\rangle\), so the permuted input carries an overall minus sign. Including that sign, both records give

$$
m_3\mathcal B_{28}+m_2\mathcal B_{30}+m_1\mathcal B_{31}
+m_4\mathcal B_{49}-\mathcal B_{81}-\mathcal B_{96}.
$$

The input has two derivatives and \(\mathcal B_{28}\) has none. The permutation acts within the same mass assignment when all masses are equal. Setting \(m_1=m_2=m_3=m_4=m\) gives Eq. (19) of the paper. Equation (E3) keeps the four masses independent. The stored permutation matrices use \(m=1\).

## Reproduction

Use Python with NumPy and the dependencies in the released Python directory. On Windows, install the optional package `psutil` for peak memory data. From the supplement directory, run each command with a fresh output directory.

```powershell
python Python/four_vector_candidates.py --out runs/four_vector_pruned
python Python/four_vector_candidates.py --full --out runs/four_vector_full
```

The [coordinate check](cross_check.json) compares every archived optimized column with the [complete map](../reductions.jsonl.gz) using exact polynomial arithmetic. The driver writes the basis, the computed coordinate map, the p-basis projection data, the replacement database and the run report to each output directory. The published full reduction map remains available for validation.
