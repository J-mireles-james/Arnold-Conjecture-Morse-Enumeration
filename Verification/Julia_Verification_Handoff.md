# Julia translation and computational verification handoff

**Asymptotic Enumeration of Morse Functions on the 2-Sphere**  
Bishal Dhakal, Michael Epstein, Erik Lundberg, and J.D. Mireles-James  
December 5, 2026 manuscript and review candidate

**All four arithmetic configurations independently certify the complete proof with the author-approved local settings.** The Julia runs support Lemmas 2.1 and 2.3 and the inequalities needed for Theorems 1.2–1.3. Some of the enclosures are wider than those printed in the December manuscript.

## Final execution matrix

The final runs used 200 local panels and a local quadrature tolerance of 10⁻⁶. Timings are wall-clock measurements from concurrent, independent processes. The proof timer starts after imports and setup and includes the preliminary Newton calculation and any JIT compilation that occurs during the proof. Process times also include startup, package loading, and reporting.

| Mode | Status | Proof timer | Whole process | Arc tested / bisected / accepted | Chord tested / bisected / accepted |
|---|---|---:|---:|---:|---:|
| A · IntervalArithmetic binary64 | PASS | 30.151 seconds | 44.331 s | 350 / 111 / 239 | 144 / 8 / 136 |
| B · Arb 64-bit | PASS | 17.239 seconds | 28.401 s | 216 / 44 / 172 | 138 / 5 / 133 |
| C · Arb 128-bit | PASS | 20.318 seconds | 34.922 s | 216 / 44 / 172 | 138 / 5 / 133 |
| D · IntervalArithmetic BigFloat 128-bit | PASS | 63.979 seconds | 81.319 s | 350 / 111 / 239 | 144 / 8 / 136 |

| Mode | Completed quadratures | Integration accepted / bisected / branch rejections | Abandoned quadratures |
|---|---:|---:|---:|
| A | 1099 | 37898 / 29106 / 732 | 0 |
| B | 959 | 33216 / 25544 / 658 | 0 |
| C | 959 | 33216 / 25544 / 658 | 0 |
| D | 1099 | 37898 / 29106 / 732 | 0 |

Integration counts aggregate completed quadratures, including calls on nonlocal parameter panels that were subsequently bisected.

| Mode | Local inf \|G\| lower | Local curvature lower | M₀ lower | U_arc upper | U_vert upper | Arc margin lower | Chord margin lower |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 2.819514932e-1 | 9.221285188e-3 | 7.698671419e-1 | 7.698535219e-1 | 7.691337974e-1 | 1.362005059e-5 | 7.333445662e-4 |
| B | 2.819722298e-1 | 9.733976232e-3 | 7.698671419e-1 | 7.698596539e-1 | 7.695484385e-1 | 7.488030926e-6 | 3.187034390e-4 |
| C | 2.819722298e-1 | 9.733976236e-3 | 7.698671419e-1 | 7.698596539e-1 | 7.695484371e-1 | 7.488030926e-6 | 3.187048360e-4 |
| D | 2.819514932e-1 | 9.221285188e-3 | 7.698671419e-1 | 7.698535219e-1 | 7.691337974e-1 | 1.362005069e-5 | 7.333445662e-4 |
| MATLAB | 2.817764667e-1 | 9.251488199e-3 | 7.698671419e-1 | 7.698245912e-1 | 6.557107702e-1 | 4.255078643e-5 | 1.141563717e-1 |

The original MATLAB certificate accepted 140 arc panels after 12 bisections and all 128 initial chord panels.

| Mode | r₀ | ω | ρ | C | 4ρ |
|---|---|---|---|---|---|
| A | [1.6336360859296984e+1, 1.6336360859306286e+1] | [5.21015852047083e-4, 5.21015852063426e-4] | [7.69867141928124e-1, 7.69867141930544e-1] | [1.89707645827085e+0, 1.89707645830062e+0] | [3.07946856771249e+0, 3.07946856772218e+0] |
| B | [1.6336360859296429e+1, 1.6336360859306842e+1] | [5.21015852047921e-4, 5.21015852062287e-4] | [7.69867141928510e-1, 7.69867141930151e-1] | [1.89707645827292e+0, 1.89707645829909e+0] | [3.07946856771404e+0, 3.07946856772061e+0] |
| C | [1.6336360859296429e+1, 1.6336360859306842e+1] | [5.21015852047921e-4, 5.21015852062287e-4] | [7.69867141928510e-1, 7.69867141930151e-1] | [1.89707645827292e+0, 1.89707645829909e+0] | [3.07946856771404e+0, 3.07946856772061e+0] |
| D | [1.6336360859297162e+1, 1.6336360859306108e+1] | [5.21015852047268e-4, 5.21015852063241e-4] | [7.69867141928169e-1, 7.69867141930500e-1] | [1.89707645827119e+0, 1.89707645830028e+0] | [3.07946856771267e+0, 3.07946856772200e+0] |
| MATLAB | [1.6336360859298384e+1, 1.6336360859304879e+1] | [5.21015852036220e-4, 5.21015852073207e-4] | [7.69867141928814e-1, 7.69867141929815e-1] | [1.89707645825302e+0, 1.89707645832037e+0] | [3.07946856771525e+0, 3.07946856771926e+0] |

| Mode | Y upper | Z upper | Distance upper | Uniqueness radius lower | Strict p(d) upper | Contraction upper |
|---|---:|---:|---:|---:|---:|---:|
| A | 4.649728762e-12 | 1.491808996e-1 | 4.649728762e-12 | 9.999999999e-5 | -4.999962472e-5 | 1.491808996e-5 |
| B | 5.206014173e-12 | 1.491237867e-1 | 5.206014173e-12 | 9.999999999e-5 | -4.999962458e-5 | 1.491237867e-5 |
| C | 5.205886812e-12 | 1.491237867e-1 | 5.205886812e-12 | 9.999999999e-5 | -4.999962458e-5 | 1.491237867e-5 |
| D | 4.472183824e-12 | 1.491808996e-1 | 4.472183824e-12 | 9.999999999e-5 | -4.999962481e-5 | 1.491808996e-5 |
| MATLAB | 3.243757250e-12 | 1.491539307e-1 | 3.243757250e-12 | 9.999999999e-5 | -4.999962549e-5 | 1.491539307e-5 |

The table endpoints are rounded outward. The full report precision is in the raw transcripts and successful certificate excerpts.

Recommended first run for review is IntervalArithmetic binary64. It closes the proof using IEEE decorations and guarantee checks. Use Arb at 64-bit working precision for the independent cross-check. These are the two default precisions in the combined invocation.

## Authoritative inputs

The MATLAB programs, README, original certificate and MIT license came from the authenticated GitHub repository at commit `38446b62c4c67b2f382daa8317207db1987d9791` on `main`. All three proof-file blob hashes matched the memorandum. The audit table in `Verification/Source_correspondence.md` lists all six verified blob hashes. The target is the 31-page `morse_enumeration_finalDraft2.pdf`. The archived MATLAB certificate from November 24 used MATLAB R2023b Update 2, INTLAB 13, and Apple silicon, and retains the old theorem numbering.

## Execution environment

- Julia 1.13.4, x86-64 Linux, Debian 13.7, one Julia thread per proof process. The x86-64 Julia tarball matched the project's SHA-256 checksum `cf1658f13b91facccd57d41464d7125a0e48a1d24f49062d71532d04d4ec4130`.
- IntervalArithmetic.jl 1.0.14 plus upstream fixes, pinned to `63cf591feb1bb775aea9ce10aa032c0ff19dc907`. The pin includes fixes for BigFloat precision handling and trigonometric range reduction. Binary64 uses `:correct` interval rounding and CRlibm's documented MPFR fallback. BigFloat uses directed MPFR arithmetic. The pinned CRlibm and CRlibm_jll versions are 1.2.0 and 1.0.3+0. An exploratory check of the alternative `:ulp` mode returned a weak `trv` decoration for a trial complex modulus. That mode is absent from the verified environment.
- Arblib.jl 1.8.1 uses native Arb and Acb from FLINT 3.6.0 as supplied by FLINT_jll 301.600.1+0. MPFR is 4.2.2. Effective real endpoint and complex exponential precision were checked for each execution mode.
- QuadGK 2.11.3 runs the preliminary Newton approximation in binary64. All configurations independently obtained the exact center `4030561bbeca5ae0` (decimal display 16.336360859301635), one binary64 step above the MATLAB center. Subsequent stages start with that exact input and its independently calculated interval bounds.
- A clean project and initially empty Julia depot instantiated the pinned environment without modifying either TOML file. The four arithmetic test sets passed 56 checks each, covering exact decimal and representable inputs, native complex square root, reciprocal, exponential, conjugation, modulus, branch rejection, rectangle inclusion, output rounding, and all six integrands and sixth derivatives at an exact test point.

Use Julia 1.13.4 from the package root.

```sh
julia --startup-file=no --project=Julia -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=Julia Verification/test_arithmetic.jl
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl IntervalArithmetic 53
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl Arb 64
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl Arb 128
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl IntervalArithmetic 128
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl both
```

## Original settings and consultation

With 100 local angular panels and a local quadrature tolerance of \(10^{-5}\), all four configurations passed the saddle, nondegeneracy, asymptotic constant, and endpoint computations. Each stopped on the first panel without a strictly positive lower curvature bound.

| Mode | First unresolved panel, 100 panels | Nominal angle interval | Curvature lower endpoint, rounded down | Whole process |
|---|---:|---|---:|---:|
| A · IntervalArithmetic Float64 | 39 | [0.076, 0.078] | −2.42040 × 10⁻⁴ | 41.416 s |
| B · Arb 64 bits | 16 | [0.030, 0.032] | −1.21799 × 10⁻³ | 36.283 s |
| C · Arb 128 bits | 16 | [0.030, 0.032] | −1.21799 × 10⁻³ | 36.971 s |
| D · IntervalArithmetic BigFloat 128 bits | 39 | [0.076, 0.078] | −2.42040 × 10⁻⁴ | 48.128 s |

The author approved 200 local angular panels first. With the original tolerance, A and D first failed on panel 86, nominally [0.085, 0.086]. B and C first failed on panel 31, nominally [0.030, 0.031]. The lower curvature endpoints were approximately −3.252 × 10⁻⁴ and −3.539 × 10⁻⁴ respectively, rounded down. A and D had processed 6,532 accepted integration panels and 4,428 bisections through failure. B and C had processed 2,912 accepted integration panels and 2,128 bisections. No integration branch rejections occurred through these failures. A clean-project `both` run at these settings wrote separate IntervalArithmetic and Arb transcripts, reported both failures, and exited with status 1.

A diagnostic replay with those same settings measured outward upper bounds for the sum of accepted \(G''\) quadrature remainder radii of \(5.677\cdot10^{-5}\) (A) and \(6.762\cdot10^{-5}\) (B). Their doubles accounted for about 96% and 99% of the respective real \(G''\) enclosure widths on the first unresolved panels. The curvature expression multiplies this term by \(z^2\), whose modulus is \(r_0^2\). The author then approved a change from \(10^{-5}\) to \(10^{-6}\) for the three local angular integrals, retaining 200 panels. All saddle and nonlocal tolerances, all integration limits and safeguards, and all formulas and subdivision rules retain the MATLAB settings.

With the approved tighter local tolerance, both IntervalArithmetic modes passed. Both Arb modes finished local validation and certified the outer arc, then stopped at a nonfinite reciprocal on the vertical chord. Using the same modulus enclosure in the guard and in the product, as in MATLAB, did not by itself resolve the issue. On a diagnostic replay near \(t\in[0.255,0.382]\), the native Arb enclosure of \(|G|\) was approximately \([0.863,2.111]\), but the assembled enclosure of \(|z||G|^2\) reached a negative lower endpoint (approximately \(-0.1292\)). This is overestimation in the native ball product. The author approved testing the assembled enclosure before division and sending a panel whose enclosure contains zero to the existing bisection. The implementation preserves the modulus formula, mesh, stack order, tolerance, and depth and panel limits.

The final combined invocation in the fresh Linux project wrote separate successful binary64 IntervalArithmetic and 64-bit Arb transcripts and exited with status 0. The approved denominator check triggered two chord bisections in each Arb run and none in either IntervalArithmetic run.

## December manuscript comparison

A “yes” means the independently reported enclosure implies the named inclusion or inequality. A dash means the run did not report the quantity.

| December manuscript statement | A | B | C | D |
|---|:---:|:---:|:---:|:---:|
| §4.1 K(center) in 10⁻¹⁵[−1.709, 7.780] at the run’s center | No | No | No | No |
| §4.1 K′(center) in 10⁻³[−2.401650, −2.398435] at the run’s center | Yes | Yes | Yes | Yes |
| §4.1 sup \|K″\| < 3.578 × 10⁻⁴ | No | No | No | No |
| §4.1 Y ≤ 3.244 × 10⁻¹² | No | No | No | No |
| §4.1 Z ≤ 0.14916 | No | Yes | Yes | No |
| §4.1 p(3.245 × 10⁻¹²) < −9.99 × 10⁻¹⁶ | No | No | No | No |
| §4.1 Zr* < 1.492 × 10⁻⁵ | Yes | Yes | Yes | Yes |
| §4.1 distance bound < 3.244 × 10⁻¹² | No | No | No | No |
| Lemma 2.1 r₀ in [16.3363608592983, 16.3363608593050] | No | No | No | No |
| §4.1 G(r₀) in [0.2819774954734, 0.2819774954736] | No | No | No | No |
| §4.1 K′(r₀) in [−0.002400052291009, −0.002400052290839] | Yes | Yes | Yes | Yes |
| Lemma 2.1 ω in [0.0005210158520362, 0.0005210158520733] | Yes | Yes | Yes | Yes |
| Theorem 1.2 ρ in [0.7698671419288, 0.7698671419299] | No | No | No | No |
| Theorem 1.2 C in [1.8970764582530, 1.8970764583204] | Yes | Yes | Yes | Yes |
| §4.1 r₀²ρ < 205.460 | Yes | Yes | Yes | Yes |
| §4.1 100ρ < 76.987 | Yes | Yes | Yes | Yes |
| §4.3 local inf \|G\| > 0.2817764 | Yes | Yes | Yes | Yes |
| §4.3 local curvature > 0.00925148 | No | Yes | Yes | No |
| §4.3 M₀ > 0.76986714192 | Yes | Yes | Yes | Yes |
| §4.3 U_arc < 0.76982459115 | No | No | No | No |
| §4.3 U_vert < 0.65571077019 | No | No | No | No |
| §4.3 arc margin > 4.2550 × 10⁻⁵ | No | No | No | No |
| §4.3 chord margin > 0.114156 | No | No | No | No |

The original MATLAB certificate remains the reference for its printed witnesses. The two programs propose different exact binary64 centers. A numerical subset comparison for \(K'(\bar z)\) compares the values at the two programs' respective centers. It does not establish the interval again at the manuscript's exact center. The archived certificate uses a different strict radii-polynomial witness, and the Julia run independently uses its strict interior radius if the driver’s preferred small witness fails.

## Reproducibility and repository integration

The proof file structure mirrors the MATLAB code. The sole arithmetic interface is `Julia/interval_backend.jl`. `Verification/Rectangle_enclosures.md` justifies the authorized disk-to-rectangle inclusions, limits the Newton uniqueness domain to the certified disk, and describes angular coverage and output rounding. `Verification/Source_correspondence.md` records the syntax and algorithm correspondence.

The ZIP includes the baseline raw transcripts, the successive approved variants, the denominator diagnostics, and the separate clean-project `both` transcripts. Passing certificates, when available, are exact excerpts of the raw output between their opening and closing markers. Failures retain their original exception and partial output.

The proposed `.devcontainer/julia/devcontainer.json` uses the Julia 1.13.4 Docker Official Image. The configuration is for future review. Its JSON and the pinned direct Linux installation were checked. Actual Codespaces deployment was not tested. No changes were made to the GitHub repository, manuscript, website, original certificate, or license.

- [IntervalArithmetic.jl configuration and rounding](https://juliaintervals.github.io/IntervalArithmetic.jl/stable/manual/configuration/)
- [IntervalArithmetic.jl upstream revision](https://github.com/JuliaIntervals/IntervalArithmetic.jl/tree/63cf591feb1bb775aea9ce10aa032c0ff19dc907)
- [Arblib.jl ball interface](https://kalmarek.github.io/Arblib.jl/stable/interface-ball/)
- [Arblib.jl working precision](https://kalmarek.github.io/Arblib.jl/stable/precision/)
- [GitHub Codespaces configuration](https://docs.github.com/en/codespaces/setting-up-your-project-for-codespaces/adding-a-dev-container-configuration/introduction-to-dev-containers)
