# Reducing Massive Scattering Amplitudes to Normal Form

[Paper (PDF)](ver_4.2.pdf) | [arXiv:2611.14270](https://arxiv.org/abs/2611.14270) | [Changes since arXiv v1](CHANGES_FROM_V1.md)

Start with [the Mathematica notebook](Mathematica/AmplitudeReduceExamples.nb) to inspect an amplitude reduction, [the identity catalog](Catalogs/generated_identities.pdf) to read the rules, or [the four-vector basis](FourVector/BASIS.md) to look up a basis element. The [conventions](CONVENTIONS.md) specify the spinor, trace and Young-operator normalizations.

The [algorithm and validation guide](ALGORITHM.md) gives pseudocode for ordering, preparation, overlap selection and amplitude reduction. It also describes how to reproduce the independent rank tests at five and six points.

Run the Python constructor with [catalog_constructor.py](Python/catalog_constructor.py), which calls the class `OpenIndexConstruction` in [run_prepared_overlaps.py](Python/source/run_prepared_overlaps.py). Run the Python reducer with [reduce_amplitude.py](Python/source/reduce_amplitude.py), which uses `ReducedContextualReducer` in [run_minimal_contextual_reduced.py](Python/source/run_minimal_contextual_reduced.py). The Mathematica package [MassiveTensorReduction.m](Mathematica/MassiveTensorReduction.m) implements `AmplitudeReduce` using the supplied catalogs.

## Reduce an amplitude

The three examples use the same inputs and [exact reference outputs](examples/reference.json) in Python and Mathematica.

| Input | External particles | Example | Catalog | Steps | Output terms |
|---|---|---|---|---:|---:|
| [A1](examples/A1.json) | Four massive vectors | Open spinor chain used in the sampling benchmark | Four-point | 14 | 15 |
| [A2](examples/A2.json) | Fermions on legs 1 and 4, vectors on legs 2 and 3 | Four-momentum trace | Four-point | 28 | 22 |
| [A3](examples/A3.json) | Four massive vectors and a scalar on leg 5 | Two-momentum trace | Five-point | 44 | 31 |

The step counts refer to the Python commands and the notebook's bundled application tables. Mathematica can prepare applications independently. It may choose a different sequence of replacements. The tests compare the complete polynomials.

### Mathematica

Keep the folder structure intact. In a fresh kernel, open [AmplitudeReduceExamples.nb](Mathematica/AmplitudeReduceExamples.nb) and evaluate its cells in order. The first section checks all four catalogs and reports their loading times. Use the slider in the last cell to inspect each step of A1, A2 or A3. The notebook and package run without Python.

To reduce a new input, evaluate the first section and select the catalog for the number of external particles. For example,

~~~wolfram
loadCatalog[4];
amp = ab[1, 2] sb[2, 3] sb[3, 4] SpinorChain[{1, 3, 2, 4}, 1];
AmplitudeReduce[amp, ReductionTrace -> True, AutoSavePreparedData -> False];
ReductionSteps[]
~~~

Use `loadCatalog[3]`, `loadCatalog[5]` or `loadCatalog[6]` for the other multiplicities. Only the four- and five-point examples have bundled application tables. A value of `False` under *Example table* is expected at three and six points. The package prepares missing applications from the loaded parents. `UsePreparedData -> False` starts with empty application caches. `AutoSavePreparedData -> False` keeps the supplied files unchanged.

The public bracket input symmetrizes the remaining free indices on each external leg. Internally, the reducer keeps the ordered slots of generated identities until the specified contractions have been applied. For tensors with separately labelled external slots, use the Python routines in [open_tensor.py](Python/source/open_tensor.py).

### Python

Run commands from the directory containing this README with Python 3.11 or later. Install the [dependencies](Python/requirements.txt) once. Leave assertions enabled for the verification scripts.

~~~sh
python -m pip install -r Python/requirements.txt
python Python/source/reduce_amplitude.py Catalogs/n4_d8.json examples/A1.json
python Python/source/reduce_amplitude.py Catalogs/n4_d8.json examples/A2.json
python Python/source/reduce_amplitude.py Catalogs/n5_d10.json examples/A3.json
~~~

Each command prints the numerator, common denominator and number of replacements. Each input is a list of monomial and coefficient pairs. A factor is encoded as `[bracket degree, trace flag, particle labels, chiralities]`. The trace flag is 0 for an open chain and 1 for a trace. Chirality is 1 for angle and 0 for square. A mass polynomial is a list of `[mass exponents, integer coefficient]` pairs. The serialized trace sign is explained in [CONVENTIONS.md](CONVENTIONS.md).

## Catalogs and Table I

| Legs | Python | Mathematica | Original | Generated | Total |
|---:|---|---|---:|---:|---:|
| 3 | [n3_d6.json](Catalogs/n3_d6.json) | [NativeRules_n3.json](Mathematica/NativeRules_n3.json) | 21 | 2 | 23 |
| 4 | [n4_d8.json](Catalogs/n4_d8.json) | [NativeRules_n4.json](Mathematica/NativeRules_n4.json) | 54 | 7 | 61 |
| 5 | [n5_d10.json](Catalogs/n5_d10.json) | [NativeRules_n5.json](Mathematica/NativeRules_n5.json) | 115 | 20 | 135 |
| 6 | [n6_indexed.json](Catalogs/n6_indexed.json) | [NativeRules_n6.json](Mathematica/NativeRules_n6.json) | 216 | 39 | 255 |

The [identity note](Catalogs/generated_identities.pdf) gives generic formulas for the momentum and Schouten identities and all 68 generated symmetric projections. Its [index](Catalogs/generated_identity_index.json) maps generated parent IDs to families and particle labels. Each native catalog records the SHA-256 digest of its Python source. The [construction checks](Catalogs/fixed_slots_replay.json) distinguish the minimal contractions of the final set from examinations made during construction.

### Verify the supplied catalogs

~~~sh
wolframscript -file Mathematica/VerifyCatalogs.wls
wolframscript -file Mathematica/VerifyExamples.wls
wolframscript -file Mathematica/VerifyColdExamples.wls
wolframscript -file Mathematica/TestTraceConvention.wls
~~~

The first command checks file digests, parent IDs, all 474 coefficient rows, the 68 ordered projections, two additional contractions and a reduction at each multiplicity. Append `--all` to test every generated leading monomial individually. This can take considerably longer. The next two commands test the actual notebook cells and the independent native preparation of A1 through A3. The last command checks the public trace convention.

~~~sh
python Python/check_generated_identities.py
python Python/source/check_fixed_slots.py Catalogs/n3_d6.json
python Python/source/check_fixed_slots.py Catalogs/n4_d8.json
python Python/source/check_fixed_slots.py Catalogs/n5_d10.json
python Python/source/check_fixed_slots.py Catalogs/n6_indexed.json
python Python/check_signs.py
~~~

The constructor collects terms with identical external slot assignments before selecting the highest layer. It retains free epsilon terms for subsequent contractions. The four-point test contracts a free epsilon with an additional square bracket. The five-point test reconstructs parent 134 from parent 123 and two Schouten identities. These checks cover the recorded identities. Uniqueness in each tested physical sector follows from spanning and the independent rank tests.

### Construct a rule catalog

To construct a catalog by examining minimal common contractions, choose a fresh output directory under this supplement. Set `--particles` to the desired multiplicity. With `--unbounded`, `--degree` initializes the order tables without limiting the degree of the search.

~~~sh
python Python/catalog_constructor.py --particles 6 --degree 6 --unbounded --seconds 0 --out runs/n6
~~~

The constructor writes `catalog.json` in the output directory. If the supplement includes a catalog for this multiplicity, the verification step compares the two sets of original and generated rules.

The [construction log](Catalogs/table_I_unbounded.json) preserves the timings of the three- through five-point runs on 13 December 2026 and the six-point run on 14 December 2026. The [constructor](Python/catalog_constructor.py) starts from momentum conservation and the Schouten identities. Catalog construction is timed separately from the single-amplitude benchmark below. Other computations ran concurrently with the six-point search. The [six-point constructor](Catalogs/n6_construction_result.json) examined 44,320 minimal common contractions and retained 39 generated rules. Construction took 4,464.01 s with a peak resident memory of 5.70 GiB. The [separate verification](Catalogs/n6_verification_result.json) took 46.27 s to replay 41 insertions and check all 39 final presentations for interreduction.

The three-, four- and five-point files use bounds of 6, 8 and 10. A minimal common contraction of rules of degrees \(d_1,d_2\) has at most \(d_1+d_2\) brackets. These bounds include every such pair in the respective catalogs. The number 12 in the six-point file sets the order-table size for loading.

~~~sh
python Python/source/run_prepared_overlaps.py --open-indices --particles 3 --degree 6 --overlap-degree 6 --out runs/n3
python Python/source/run_prepared_overlaps.py --open-indices --particles 4 --degree 8 --overlap-degree 8 --out runs/n4
python Python/source/run_prepared_overlaps.py --open-indices --particles 5 --degree 10 --overlap-degree 10 --out runs/n5
python Python/source/check_protected_overlap_preparation.py runs/n3 Catalogs/n3_d6.json
~~~

To resume the last construction, use `python Python/source/run_prepared_overlaps.py --open-indices --out runs/n5 --resume`. Each run writes restart files and `catalog.json`. To re-export the supplied Python catalogs to Mathematica, run the following commands in a working copy. They replace the native JSON files and the two example tables together.

~~~sh
python Python/source/export_native.py
python Python/source/prepare_examples.py
~~~

## Four-vector basis and Tables II and III

Eliminating explicit insertions of \(p_1\) leaves 13,107 candidates through four derivatives. The [enumeration note](FourVector/optimized/README.md) explains why they span the same space as the full 39,945. Both enumerations give the same 201 [basis elements](FourVector/basis.json) and the same [p-basis](FourVector/p_basis.json). The first 13,107 records of the [optimized map](FourVector/optimized/coordinates.jsonl.gz) give the columns of the reduction matrix \(c_{i\alpha}\). Record 1,270 is [A1](examples/A1.json), the four-derivative example used for the sampling comparison. The remaining 1,125 records cover permutation images and their dependencies. The [full map](FourVector/reductions.jsonl.gz) allows an [exact comparison](FourVector/optimized/cross_check.json).

~~~sh
python Python/check_candidate_maps.py
python Python/four_vector_candidates.py --out runs/optimized
python Python/four_vector_candidates.py --full --out runs/full
python Python/source/four_vector_p_basis.py --out runs/p_basis.json
python Python/check_young.py
python Python/hilbert_s4.py
python Python/check_derivative_order.py --steps
~~~

Use fresh output directories for the two enumerations. The p-basis script starts from the supplied full map. It constructs the 24 permutation matrices, checks the group law and the adjacent exchanges, and verifies rank 201 at equal masses. A coordinate pair `[i,c]` represents \(c\mathcal{B}_i\) with one-based indexing in `basis.json`. At equal mass, the fully symmetric sector gains 1, 4 and 9 amplitudes at zero, two and four derivatives. The [Hilbert series](FourVector/HILBERT_SERIES.md) independently checks all 15 multiplicities. The [mass grading](FourVector/MASS_GRADING.md) explains the derivative bound.

To generate the complete map from scratch and project it in a separate process, run

~~~sh
python Python/source/benchmark_minimal_v4_basis.py --catalog Catalogs/n4_d8.json --generate-candidates --out runs/v4
python Python/source/four_vector_p_basis.py --directory runs/v4 --out runs/p_basis_from_scratch.json
~~~

### Adjoint operators in Table III

**Counting.** The code and notes use \(D\) for the derivative order \(n_D\) in the paper. Table II gives cumulative multiplicities for \(D=0,\ D\le2,\ D\le4\), with dimensions \(4,60,201\). The [p-basis file](FourVector/p_basis.json) stores the increments under `multiplicities_by_new_derivative_order`. Subtracting consecutive rows of Table II gives the increments at two and four derivatives. Each pair of kinematic and internal multiplets of the same Young shape gives one invariant under simultaneous permutations. In the column order of Table II the internal multiplicities for \(SU(2)\), \(SU(3)\) and \(SU(N)\) with \(N\ge4\) are \((1,0,1,0,0)\), \((1,0,2,1,0)\) and \((2,0,2,1,0)\), respectively. Their dot products with the kinematic increments give Table III. At \(D=4\) and \(N\ge4\), for example, \((9,14,19,15,7)\cdot(2,0,2,1,0)=71\).

**Construction.** Use the first vector of each entry in `multiplets` with a shape in the table below. Its coordinates refer to the [kinematic basis](FourVector/basis.json) at unit mass. Apply the same row-filled Young symmetrizer to each indicated internal seed, as in Eq. (E2). Sum the product over all 24 simultaneous permutations and divide by 24 as in Eq. (E6). Each choice of kinematic copy and seed gives one operator amplitude. Overall nonzero factors can be dropped.

| Shape | \(SU(2)\) | \(SU(3)\) | \(SU(N)\), \(N\ge4\) |
|---|---|---|---|
| \([4]\) | \(\Delta_{12\vert34}\) | \(\Delta_{12\vert34}\) | \(\Delta_{12\vert34}, D_{12\vert34}\) |
| \([2,2]\) | \(\Delta_{12\vert34}\) | \(\Delta_{12\vert34}, D_{12\vert34}\) | \(\Delta_{12\vert34}, D_{12\vert34}\) |
| \([2,1,1]\) | None | \(X_{34\vert12}\) | \(X_{34\vert12}\) |

[The verification script](Python/check_bose.py) reconstructs the kinematic action from the reduction map, compares every stored p-basis vector, and checks Table II. It evaluates internal tensors on traceless matrices for \(N=2,3,4\). It omits common normalization factors and checks that each Bose sum is invariant under the three adjacent exchanges. The joint column ranks modulo 1,000,003 are \(42,90,104\), respectively, equal to the sums of the corresponding rows of Table III. See the [recorded output](FourVector/bose_check.txt). Run the check from the supplement root.

~~~sh
python Python/check_bose.py
~~~

## Rank checks and benchmarks

The [on-shell certificate](FourVector/physical_validation_certificate.json) gives a nonzero minor with determinant 566,269 modulo 1,000,003 at generic masses. The [replay](FourVector/fixed_slots_replay.json) records both enumerations and the independent generic- and equal-mass checks. The [three-point check](Catalogs/finite_checks/n3_d6.json) covers \(d\le 6\). The [four-point check](Catalogs/finite_checks/n4_d5_rank.json) and its [replay](Catalogs/finite_checks/n4_d5_audit.json) cover \(d\le 5\). At five and six points we checked all distinct label assignments for eight spin combinations, with bracket degree bounds of four or five. The [algorithm guide](ALGORITHM.md) lists the combinations and explains the spanning and rank tests for all 1,219 labeled assignments. These tests are performed once per sector, independently of individual reductions.

| Legs | Labeled assignments | Inputs | Terminal columns | Sum of ranks | Generated rules used |
|---:|---:|---:|---:|---:|---:|
| 5 | 171 | 81,236 | 21,622 | 21,622 | 20 |
| 6 | 501 | 400,391 | 120,980 | 120,980 | 39 |

The totals sum separate tests for each labeled assignment. The [five-point records](Catalogs/finite_checks/n5_sectors.json) and [six-point records](Catalogs/finite_checks/n6_sectors.json) contain the terminal lists by index, the on-shell witnesses and the selected rule counts.

~~~sh
python Python/source/certify_three_point_window.py Catalogs/n3_d6.json n3_check.json --degree 6
python Python/source/check_four_point_terminal_rank.py --catalog Catalogs/n4_d8.json --degree 5 --audit-against Catalogs/finite_checks/n4_d5_rank.json --out n4_check.json
python Python/check_higher_point.py --n 5
python Python/check_higher_point.py --n 6
~~~

For A1 the sampling calculation uses the existing 201-element basis. Symbolic reduction uses only the four-point rules and the input. The comparison labels the output terms by basis index afterwards. All 15 nonzero coefficients agree as polynomials in four independent masses. See the [interpolation and validation procedure](FourVector/MASS_GRADING.md) and the [five measurements](examples/generic_mass_sampling.json).

~~~sh
python Python/source/compare_generic_mass_sampling.py --out generic_mass_sampling.json
python Python/source/time_examples.py --case A1
~~~

The [five runs](examples/generic_mass_sampling.json) of the first command compare the two methods for A1. The median was 84.39 ms for symbolic reduction, including catalog loading and conversion of the result to basis labels with step recording off. The sampling code reads the existing basis before timing. Its median was 452.91 ms, including 449.63 ms for setup. Setup determines the allowed mass powers and prepares the matrices for one 201-dimensional solve and three six-dimensional solves. The driver checks all reconstructed coefficients against the symbolic result and tests the expansion at two additional mass assignments outside both timings. The [separate timing record](examples/timings.json) from the second command covers loading, first query, repeat query and validation separately.

For the [four-vector calculation](FourVector/optimized/README.md), the [measurement record](FourVector/optimized/comparison.json) gives three optimized runs and a separate check of all 39,945 inputs. Median times for the 13,107 inputs were 1.88 s for enumeration, 0.040 s for initialization, 58.53 s for lookup and 1.61 s for substitution. The median of 66.89 s through projection also includes the additional permutation images, group law and rank checks. The [independence check](FourVector/independence.json), candidate maps, reduction benchmarks and example timings use the distributed catalogs. The [construction log](Catalogs/table_I_unbounded.json) retains the archive digests of the original runs.
