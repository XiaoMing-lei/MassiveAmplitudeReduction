# Massive amplitude reduction

Keep the folder structure intact. Python constructs catalogs; Mathematica reduces supplied amplitudes. Python also reproduces the four-vector basis and all candidate reductions described below.

## Mathematica examples

Open Mathematica/AmplitudeReduceExamples.nb and evaluate its input cells in order in a fresh kernel (Wolfram 14.2). It runs the three manuscript benchmarks: a four-vector open chain, a two-fermion/two-vector trace, and a five-point four-vector/scalar amplitude, with interactive reduction histories. Expected collected term counts are 15, 22, 31, and sequential derivation lengths are 14, 24, 37. Keep the four accompanying .m packages and JSON data together. Initial loading is separate from reduction.

The default catalog is four-point. After loading the package, select any supplied catalog using:

```wolfram
LoadRuleCatalog[FileNameJoin[{NotebookDirectory[], "NativeRules_n3.json"}]]
```

Replace n3 with n4 or n5 to switch particle count. Switching catalogs clears the previous in-memory preparations and loads compatible supplied preparations.

Use ab[i,j], sb[i,j], s[i,j] = 2 p_i.p_j, SpinorChain and TensorTrace as illustrated in the notebooks. Masses remain symbolic. AmplitudeReduce[amp, AutoSavePreparedData -> False] returns the reduced expression without saving newly prepared replacements. UsePreparedData -> False bypasses existing preparations for that query; preparing new contractions can be substantially slower, particularly at five points. The implementation accepts bracket degree up to 16, but this is not a guarantee of complete catalog coverage. Generic five-point native preparation remains experimental.

By default, compatible preparations are reused for the same complete tensor monomial and contraction pattern. Enabling automatic saving merges new preparations into an existing compatible preparation file. No three-point preparation file is bundled; its preparations are held in memory. ReductionSteps displays recorded histories. PreparationProofs.json contains the derivations behind supplied prepared applications, not additional independent rules.

## Python catalog construction

From the Python directory, use Python 3 with SymPy:

```sh
python -m venv .venv
# Activate .venv for your operating system.
python -m pip install -r requirements.txt
python source/run_compact_queue.py --particles 3 --degree 4 --out runs/n3_d4
python source/run_compact_queue.py --particles 4 --degree 8 --out runs/n4_d8
python source/run_parallel_s_capped.py --particles 5 --degree 6 --workers 1 --s-workers 1 --out runs/n5_d6
```

Use a new output directory for each fresh construction. Add --resume to the same command to continue a saved run. Construction can take hours and substantial disk space. Keep the complete generated run directory for resumption.

The degree argument bounds retained-rule degree. The five-point driver additionally bounds common overlaps at degree seven. The supplied four-point catalog was extracted from the extended degree-eight run, with 179 retained identities through degree six. The compact catalogs are reference outputs, not restart checkpoints; their summaries record the finite search scope and stopping status. Finite searches do not establish unrestricted completeness.

The source directory retains the imported dependencies of the two construction drivers. Its other modules are implementation dependencies, not additional commands readers need to run.

## Supplied data

Catalogs/n3_d4.json, n4_d6.json and n5_d6.json contain 27, 179 and 1077 identity records, respectively, in construction format. Mathematica uses separate indexed exports: NativeRules_n3.json, NativeRules_n4.json and NativeRules_n5.json. The construction exports cannot be substituted directly for these Mathematica files.

The `Catalogs/n3_d8_validation` folder records a separate degree-eight three-point search. Its `comparison.json` confirms that the 27 retained parent identities agree with `n3_d4.json`, with no new identities through degree eight; `durable_verification.json` records replay and validation checks, and `catalog.json` gives the exact search scope and output. These records do not extend the stated search to arbitrary additional spectator contractions.

## Four-vector basis construction and all candidate reductions

From `Python`, with the same dependencies installed above, run:

```sh
python basis/construct_basis.py --out runs/v4_cached --generate-candidates
```

Use a new output directory. This enumerates candidates from scratch, checks the enumerated set against the archive, reduces all 39,945 candidates with supplied prepared contextual replacements, collects the output tensor monomials, and compares every result exactly with the historical reduction. Expected new counts at derivative degrees 0, 2, 4 are 4, 56, 141 (cumulative 4, 60, 201). Omit `--generate-candidates` to read the saved candidates and time reduction separately. No parent construction or new contextual preparation occurs in this cached run. This command reproduces the basis by reducing candidates; it does not simply return the stored answers.

### Candidate generation

`basis/v4_candidates.py` enumerates canonical products of open spinor chains and closed traces. Each of the four distinguishable massive vector legs has exactly two free spinors, giving external profile (2,2,2,2) and four open chains. Both chiralities are included. Canonical unit ordering avoids duplicate permutations of the factors. The recursion rejects profiles exceeding two free spinors per leg and branches with insufficient remaining bracket degree to supply the missing free pairs.

The bracket-degree bound is eight. Four open chains require at least four brackets; therefore an individual open chain has degree at most five and a closed trace at most four. With dimensionless vector polarizations, the derivative degree is bracket degree minus the number of legs whose two free spinors have opposite chirality. Keep derivative degree at most four. Masses are symbolic coefficients, not additional candidate variables. The resulting candidate counts are 9, 1,032, and 38,904 at derivative degrees 0, 2, and 4.

### Supplied data and checks

`basis/data.json.gz` contains the historical candidate list, all exact reduced numerators and denominators, the selected prepared contextual identities with their sources, and the recorded irreducible monomials. During reduction, only the contextual replacement index and recorded terminal-context coverage are consulted; archived answers are used afterward for validation. A context absent from both is an error. The cache covers this finite workload and does not certify arbitrary four-vector inputs.

The output directory contains `report.json` (separate loading, enumeration, reduction and exact-comparison times), `reductions.json.gz` (all newly computed answers, in candidate order), and `basis.json`. `basis/BASIS.md` lists the explicit basis. The supplied `physical_validation_certificate.json` and `independence.json` record the prior independent physical checks and full-rank finite-field minor; this command checks exact agreement with those validated outputs rather than rerunning the physical rank certification.

The historical parent-based run took 4,959.486 seconds, including 4,032.144 seconds of contextual preparation and 325.710 seconds of proof storage. Its separate full preparation-proof replay took 9,813.875 seconds. The cached workflow avoids those preparation and proof-generation costs. The 3.7 GB historical preparation-proof database is not included here; the full input/output reductions and applied contextual identities are included in compressed form.

### Recorded cached run (23 November 2026)

| Stage | Seconds |
|---|---:|
| Read/decode supplied data and build replacement index | 30.543 |
| Fresh candidate enumeration and set comparison | 12.878 |
| Reduce all 39,945 candidates with cached replacements | **18.524** |
| Exact comparison of every result with the archive | 14.201 |
| Total of these stages | **76.145** |

All comparisons passed; no new preparation was performed. The reduction-stage time is about 268 times shorter than the historical 4,959.486-second run, but this compares different workloads: the historical run generated preparations and stored proofs, while this run reuses them. Output-file serialization is outside these timings. The compressed supplied data occupies 16,085,933 bytes; peak process memory was not instrumented. Detailed results and the data fingerprint are in `Python/basis/cached_run/report.json`.

### Reading a column of the four-vector reduction map

Use one-based indices for the candidates in the `monomials` list of `Python/basis/data.json.gz` and the basis elements in `Python/basis/cached_run/basis.json`. For candidate \(M_{77}\), the only basis elements in its reduction are \(B_8\) and \(B_{53}\). With free little-group indices symmetrized on each leg, they are

$$
\begin{aligned}
M_{77} &= [\mathbf{1}\,\mathbf{2}][\mathbf{3}\,\mathbf{4}]^2
             \langle\mathbf{1}|p_4|\mathbf{2}],\\
B_8 &= [\mathbf{1}\,\mathbf{2}]\langle\mathbf{1}\,\mathbf{4}\rangle
          [\mathbf{2}\,\mathbf{3}][\mathbf{3}\,\mathbf{4}],\\
B_{53} &= [\mathbf{1}\,\mathbf{2}][\mathbf{2}\,\mathbf{4}]
             [\mathbf{3}\,\mathbf{4}]\langle\mathbf{1}|p_4|\mathbf{3}].
\end{aligned}
$$

Entry 77 in `Python/basis/cached_run/reductions.json.gz` gives \(M_{77}=m_4 B_8+B_{53}\). Thus an input \(gM_{77}+hB_8\) has coordinates \(b_8=m_4g+h\) and \(b_{53}=g\), with all other coordinates zero. Conversely, the two-term expression \(m_4 B_8+B_{53}\) has exactly the stored column of \(M_{77}\), so the same entry identifies a one-monomial representative.
