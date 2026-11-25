# Four-vector check through four derivatives: completed

Completed 26 October 2026 at 15:33 local. All 39,945 saved candidates reduce to
201 tensor-selected irreducibles. New counts at physical derivative degrees
0, 2 and 4 are **4, 56 and 141**; cumulative counts are **4, 60 and 201**.

The external particles are four distinguishable massive vectors, both parities
included, masses treated as coefficients, and polarizations dimensionless.
No component-based selection of rules or basis columns was used.

- All output monomials are irreducible under the tested application procedure.
- Whole-list physical rank is 201, certified by a nonzero finite-field minor.
- All 39,945 saved reductions passed three kinematic equality samples with
  three polarization choices each; all tested denominators are nonzero.
- No recorded replacement increases physical degree; no stage-return gap occurs.
- All 273,166 requested RHS preparation certificates replayed successfully,
  checking 36,993,452 recorded steps, including repeated/shared proof segments.
  These are application/proof counts, not independent rules.

| Measurement | Time |
|---|---:|
| Candidate reduction, including RHS preparation and proof storage | 4,959.486 s (82.7 min) |
| RHS preparation within that reduction | 4,032.144 s |
| Proof-record storage within that reduction | 325.710 s |
| Full RHS certificate replay, separate validation | 9,813.875 s (163.6 min) |
| Physical rank computation | 0.360 s |
| Physical equality checks | 77.620 s |
| Application checkpoint I/O, excluded from reduction | 71.020 s |

The reduction partly overlapped standalone degree-six construction. These are
observed timings, not an isolated matched comparison with an older algorithm.

Explicit expressions are in [BASIS.md](BASIS.md). The supplied `data.json.gz`
contains the candidate inputs, their exact final reductions, and the selected
contextual replacements. The independently replayed final outputs are in
`cached_run/reductions.json.gz`, with timings in `cached_run/report.json`.
The complete historical RHS proof database, detailed outer reduction logs,
and their run reports were generated and checked locally but are not included
in this submission. The separate rank and equality evidence is in
`physical_validation_certificate.json` and `independence.json`; the certificate
replay counts above describe the local verification.

The frozen catalog has 179 provisional parent records. This finite application
check does not complete universal rule construction, the hidden-trace preparation
audit, or coverage of every possible contextual matching/alternative reduction.
The paused universal catalog must not be described as finished or saturated.
