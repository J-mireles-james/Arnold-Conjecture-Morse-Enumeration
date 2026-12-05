# MATLAB–Julia source correspondence

The translation uses the three proof programs at commit
[38446b62c4c67b2f382daa8317207db1987d9791](https://github.com/J-mireles-james/Arnold-Conjecture-Morse-Enumeration/commit/38446b62c4c67b2f382daa8317207db1987d9791) on `main`.
The table gives the verified Git blob SHA for each input, also checked on the downloaded bytes.

| Repository path | Git blob SHA |
|---|---|
| `MatLab/run_MorsePaperCertificate.m` | `0f0d0bbf6041540c91044a069f099be5d38b060b` |
| `MatLab/defineFunctions_ArnoldProblem_vectorized_intval.m` | `06ec89c3ddb65daed4d8d70e3fd3e68e23859d2d` |
| `MatLab/compute_Kz_intval.m` | `90bf999a1e9b776285c323d442cab88119910902` |
| `MatLab/README.md` | `b6a5047a2bf329de0e5c2ac8ca71ec41f008afad` |
| `Certificate/proof_certificate.txt` | `5f1b9ea3aaca8dfecc2b85d0b8967046bc4b100d` |
| `LICENSE` | `45b484bbc5508b0d99e932a353315efc3d3525df` |

| MATLAB block | Julia block | Translation details |
|---|---|---|
| Driver setup | `run_MorsePaperCertificate` setup and `main` | Select arithmetic and precision, report effective precision, load integrand handles in their original order, and define the same `Qfun`. |
| Driver Part 1 | Part 1 | QuadGK replaces MATLAB `integral` for the two nonrigorous real integrals. It uses the same requested absolute and relative tolerances and the same Newton logic. |
| Driver Part 2 | Part 2 | Same K, K′, K″ evaluations and inverse derivative. The Newton disk is covered by a native complex rectangle. |
| Driver Part 3 | Part 3 | Same Y, Z, discriminant, stable small root, uniqueness radius, strict interior witness and nondegeneracy tests. The exact thin center also serves as its midpoint for the real projection. |
| Driver Part 4 | Part 4 | Same G and K′ integrals and formulas for omega, rho, C and pi. Retains all three strict endpoint checks. |
| Driver Part 5 | Part 5 | Same angular mesh, modulus and curvature formulas, and strict per-panel checks. The baseline used 100 panels. The author approved 200 panels first, then tightened the three local angular integrals from 1e-5 to 1e-6. All four modes were rerun after each change. |
| Driver Part 6 | Part 6 | Same outward endpoints, arc and chord parametrizations, comparison against the saddle lower bound, and strict margins. The author approved checking the assembled denominator enclosure before division and applying the existing bisection if the enclosure contains zero. |
| `arnold_validate_contour_piece` | Same function | Julia vectors with `pop!` and `push!` preserve the work stack and order. A typed exception identifies the same three expected quadrature refinement failures. An explicit check confirms the accepted-leaf count. The modulus lower endpoint and denominator use the same native modulus enclosure, as in MATLAB. |
| `paper_interval`, `paper_bound`, `paper_decimal` | Same functions | Both decimal endpoints are checked by rereading the proposed string. Directional `prevfloat` / `nextfloat` steps change only the displayed candidate. The recorded center has its exact binary64 hex. |
| `defineFunctions_ArnoldProblem_vectorized_intval` | Same function | Preserves historical input `a` and all twelve returned callables. |
| `arnold_value` | Same function, six cases | Broadcasted arithmetic implements the elementwise formulas. Backend scalars express exact coefficients before promotion. |
| `arnold_sixth_x` | Same function, six cases | Same q, qz, qzz, P, Pz and Pzz coefficients, recurrence, and extraction at degree 6. Native principal square root and integer powers express `q[1]^s`. |
| `poly_conv6`, `poly_scale`, `poly_lincomb2` | Same functions | Julia tuples and small coefficient vectors implement MATLAB cells. Where needed, the exact zero is passed to the helper so arithmetic never promotes a bare scalar into an unguaranteed interval. |
| `compute_Kz_intval` | Same function | Same integration tolerances, initial panels, batches, candidate branch tests, derivative recurrence evaluation, five-node matrix, summation by batch, error disk enclosure, refinement by level and safeguards. An optional diagnostic accumulator counts completed calls. |

## Backend interface

| Function | Native operation |
|---|---|
| `real_type` | Maps any of the native accepted scalar types to its real interval or real floating-point type. |
| `point` | IA `interval` / validated interval parser, Arb constructor / validated string constructor, or Float64 conversion for preliminary Newton. |
| `endpoint_interval` | IA `interval(T,lo,hi)` or Arb's enclosing pair constructor. |
| `rectangle`, `unit_disk_rectangle` | Julia `complex(re,im)` for IA, Acb's component constructor for Arb. Both components of the unit-disk enclosure contain `[-1,1]`. |
| `candidate_isfinite`, `checked` | IA guarantee, NaI, emptiness, boundedness and decoration predicates, or Arb finite checks. These do not reconstruct the value. |
| `lower`, `upper` | IA `inf` / `sup`, or Arb `lbound` / `ubound` with a directed conversion of Arf to BigFloat. |
| `modulus_lower`, `modulus_upper` | IA native absolute value followed by a checked endpoint, or Arb native `abs_lbound` / `abs_ubound` with directed conversion. |
| `branch_safe` | The same three strict endpoint comparisons on the native real and imaginary components. |
| `integer_power` | Julia's native literal integer-power dispatch, which calls the library's certified small integer powers. |
| `with_backend` | IA bound-type and rounding configuration, Julia's scoped BigFloat precision, and Arblib's scoped precision. Binary64 IA uses CRlibm's documented MPFR fallback with IA's `:correct` mode. |

The mathematical source uses the libraries' own `sqrt`, `exp`, `abs`, `conj`, arithmetic, and real and imaginary components. It uses no mutating Arb or Acb operation. Summation and panel assignment allocate values through ordinary arithmetic. The output uses the December manuscript numbering. The archived MATLAB certificate keeps its historical labels.
