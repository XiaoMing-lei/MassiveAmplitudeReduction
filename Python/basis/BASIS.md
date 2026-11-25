# Four-vector basis through four physical derivatives

Four distinguishable massive vectors, with all free little-group indices on each leg symmetrized. Both parities are included. Masses are coefficients. No Bose projection is imposed.

All columns were selected by tensor-rule irreducibility. The component evaluations below validate the complete list; they select no columns.

The physical derivative degree is \(\delta=d-r=q+n_F\), where a mixed-chirality free pair is a dimensionless vector polarization. Since there are four open chains, \(d=4+q\); hence \(\delta\le4\) implies \(d\le8\).

Every enumerated candidate reduces exactly into this list. Its full-column-rank evaluation certificate establishes generic independence. The global catalog retains its separately reported interreduction and overlap-cutoff limitations.

```json
{
  "basis_columns": 201,
  "new_counts_by_derivative_degree": {
    "0": 4,
    "2": 56,
    "4": 141
  },
  "cumulative_counts": {
    "0": 4,
    "2": 60,
    "4": 201
  },
  "fixed_masses": [
    2,
    4,
    2,
    6
  ],
  "prime": 1000003,
  "ranks_by_point": [
    81,
    137,
    189,
    193,
    197,
    201
  ],
  "full_column_rank": true,
  "no_component_based_column_selection": true,
  "evaluation_rows_per_kinematic_point": 81,
  "saved_reductions_checked": 39945,
  "equality_kinematic_points": 3,
  "polarizations_per_equality_point": 3,
  "denominators_nonzero": true,
  "fresh_frozen_lookup_irreducible_columns": 201,
  "data_load_seconds": 15.987986899999669,
  "independence_seconds": 0.3599718000041321,
  "equality_check_seconds": 77.61951799999224,
  "fresh_lookup_seconds": 0.8440075999969849,
  "universal_overlap_closure_claimed": false,
  "all_alternative_reduction_choices_audited": false,
  "catalog_sha256": "3946dd1e9c0281d8d3f0916537c7427a5906a816dc580a0ac6f3f000e85d6872"
}
```

## Physical derivative degree 0: 4 monomials

1.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

2.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

3.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

4.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

## Physical derivative degree 2: 56 monomials

1.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

2.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

3.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

4.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

5.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]
$$

6.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]
$$

7.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

8.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

9.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

10.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

11.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

12.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

13.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]
$$

14.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]
$$

15.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]
$$

16.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]
$$

17.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]
$$

18.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]
$$

19.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

20.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

21.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

22.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

23.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

24.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

25.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

26.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

27.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

28.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

29.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

30.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

31.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

32.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

33.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

34.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

35.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

36.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

37.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

38.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

39.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

40.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

41.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

42.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

43.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

44.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

45.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

46.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

47.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

48.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

49.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

50.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

51.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

52.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

53.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

54.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

55.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

56.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

## Physical derivative degree 4: 141 monomials

1.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

2.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

3.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]
$$

4.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]
$$

5.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]
$$

6.

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{3}]
$$

7.

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle
$$

8.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

9.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

10.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

11.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle
$$

12.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle
$$

13.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

14.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

15.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

16.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

17.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

18.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

19.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

20.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

21.

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

22.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

23.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}|p_{4}|\mathbf{3}\rangle
$$

24.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

25.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{4}|p_{3}|\mathbf{4}\rangle
$$

26.

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

27.

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

28.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

29.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

30.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

31.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

32.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

33.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]
$$

34.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

35.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

36.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

37.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

38.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

39.

$$
\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

40.

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

41.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

42.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

43.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

44.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

45.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

46.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

47.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

48.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

49.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

50.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

51.

$$
\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

52.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle
$$

53.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

54.

$$
[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

55.

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

56.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

57.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

58.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

59.

$$
[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

60.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

61.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

62.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

63.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

64.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

65.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

66.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

67.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

68.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{2}]\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

69.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

70.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}
$$

71.

$$
\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

72.

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

73.

$$
[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

74.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,s_{34}
$$

75.

$$
[\mathbf{1}\,\mathbf{4}]\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

76.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,s_{34}
$$

77.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{34}
$$

78.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

79.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

80.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

81.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{34}
$$

82.

$$
\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

83.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{34}
$$

84.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

85.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

86.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]
$$

87.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

88.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

89.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{34}
$$

90.

$$
\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]
$$

91.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

92.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

93.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

94.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}
$$

95.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,s_{24}
$$

96.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,s_{24}
$$

97.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,s_{24}
$$

98.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,s_{24}
$$

99.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,s_{24}
$$

100.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

101.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

102.

$$
[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,[\mathbf{1}|p_{3}|\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{3}\rangle
$$

103.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

104.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

105.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,[\mathbf{2}|p_{3}|\mathbf{4}\rangle
$$

106.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{1}\,\mathbf{4}\rangle\,[\mathbf{2}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

107.

$$
[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{3}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

108.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

109.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

110.

$$
\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{4}|\mathbf{2}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]
$$

111.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{1}|p_{3}|\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle
$$

112.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}
$$

113.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,s_{34}
$$

114.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{34}
$$

115.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,s_{34}
$$

116.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{34}
$$

117.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{34}
$$

118.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{34}
$$

119.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{34}
$$

120.

$$
-[\mathbf{1}\,\mathbf{2}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,s_{34}
$$

121.

$$
-\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,s_{34}
$$

122.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,s_{34}
$$

123.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{3}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{3}|\mathbf{4}]\,s_{34}
$$

124.

$$
-[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{34}
$$

125.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,s_{24}
$$

126.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{24}
$$

127.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,s_{34}
$$

128.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,s_{24}
$$

129.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,s_{34}
$$

130.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{2}|p_{4}|\mathbf{3}]\,s_{24}
$$

131.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,s_{34}
$$

132.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,s_{34}
$$

133.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,s_{24}
$$

134.

$$
-[\mathbf{1}\,\mathbf{3}]\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,s_{24}
$$

135.

$$
-\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,s_{24}
$$

136.

$$
-[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{2}]\,s_{24}
$$

137.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{2}\rangle\,[\mathbf{3}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,s_{34}\,s_{34}
$$

138.

$$
[\mathbf{1}\,\mathbf{2}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,\langle\mathbf{2}\,\mathbf{4}\rangle\,[\mathbf{3}\,\mathbf{4}]\,s_{34}\,s_{34}
$$

139.

$$
-[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,s_{34}
$$

140.

$$
-[\mathbf{1}\,\mathbf{4}]\,\langle\mathbf{3}\,\mathbf{4}\rangle\,\langle\mathbf{1}|p_{4}|\mathbf{3}]\,[\mathbf{2}|p_{4}|\mathbf{2}\rangle\,s_{24}
$$

141.

$$
[\mathbf{1}\,\mathbf{3}]\,\langle\mathbf{1}\,\mathbf{3}\rangle\,[\mathbf{2}\,\mathbf{4}]\,\langle\mathbf{2}\,\mathbf{4}\rangle\,s_{24}\,s_{24}
$$


## Final requested-descendant certificate verification

All 273,166 RHS preparation certificates passed on 26 October at 15:33 local.
See [COMPLETION.md](COMPLETION.md) for separate reduction and validation timings,
proof-file locations and the finite scope of this result.
