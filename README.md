# Asymptotic Enumeration of Morse Functions on the 2-Sphere

**Bishal Dhakal, Michael Epstein, Erik Lundberg, and J.D. Mireles-James**

Research code and computational certificate accompanying the paper of the same title.

[Project website](https://j-mireles-james.github.io/Arnold-Conjecture-Morse-Enumeration/) (GitHub Pages; source in [`docs/`](docs/)).

[Manuscript (PDF)](docs/paper/morse_enumeration_finalDraft2.pdf) · [Launch Jupyter proof notebook](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration?quickstart=1&devcontainer_path=.devcontainer%2Fdevcontainer.json) · [Julia source and guide](Julia/) · [Julia certificates](Verification/Certificates/) · [MATLAB source and guide](MatLab/) · [Original certificate](Certificate/proof_certificate.txt) · [License](LICENSE)

## The enumeration problem

Let $g(n)$ be the number of geometric equivalence classes of excellent Morse functions on the two-dimensional sphere with $n$ saddle points, or equivalently $2n+2$ critical points. These equivalence classes correspond bijectively to labeled Morse trees. Arnold asked for the asymptotic behavior of $g(n)$ and conjectured the existence and positivity of the limit of $g(n)/(n^2g(n-1))$.

The sequence grows superexponentially. For example, the first entries from Table 1 of the paper are:

| $n$ | $g(n)$ |
| ---: | ---: |
| 0 | 1 |
| 1 | 2 |
| 2 | 19 |
| 3 | 428 |
| 4 | 17746 |
| 5 | 1178792 |
| 6 | 114892114 |
| 7 | 15465685088 |
| 8 | 2750970320776 |
| 9 | 625218940868432 |
| 10 | 176816078759177584 |

## Main results

The paper establishes the asymptotic formula

$$
g(n)=C\frac{(2n+1)!\rho^n}{n^{3/2}}\left(1+O(n^{-1})\right),
\qquad n\to\infty,
$$

with rigorously enclosed constants

$$
\begin{aligned}
\rho &\in [0.7698671419288,\,0.7698671419299],\\
C &\in [1.8970764582530,\,1.8970764583204].
\end{aligned}
$$

In particular, Arnold's conjectured limit exists, is positive, and satisfies

$$
\lim_{n\to\infty}\frac{g(n)}{n^2g(n-1)}
=4\rho\approx 3.0794685677.
$$

This differs from Arnold's speculative value of $9/4$. The asymptotic also resolves Nicolaescu's conjecture on the form of the enumeration formula. The paper further proves a non-asymptotic upper bound, strengthening Nicolaescu's proposed bound.

### Fixed-genus extension

The December 5, 2026 revision extends the logarithmic asymptotics to closed connected orientable surfaces of any fixed genus. If $g_h(n)$ counts the corresponding geometric equivalence classes, Theorem 1.4 proves

$$
g(n-2h)\le g_h(n)\le g(n),\qquad n\ge 2h.
$$

Corollary 1.3 gives, for fixed $h$,

$$
\log g_h(n)=2n\log n+(\log(4\rho)-2)n+O_h(\log n).
$$

In particular, $\log g_h(n)\sim 2n\log n$. This extension follows by elementary combinatorics from the sphere result; it requires no additional interval computations.

## Methods

The proof combines Nicolaescu's generating function, expressed as the inverse of an elliptic integral, with Lagrange inversion, Cauchy's coefficient formula and the saddle-point method.

The computer-assisted component uses interval arithmetic to validate the saddle point and its curvature, enclose the asymptotic constants, and establish the strict contour inequalities required by the analytic proof. The numerical implementation combines adaptive Birkhoff–Young quadrature with Taylor-mode automatic differentiation and rigorous checks of the analytic square-root branch.

## Reproducing the computer-assisted proof

### Julia (supplemental open-source implementation)

The Julia translation uses two established interval arithmetic libraries: [IntervalArithmetic.jl](https://juliaintervals.github.io/IntervalArithmetic.jl/stable/) and [Arb through Arblib.jl](https://kalmarek.github.io/Arblib.jl/stable/). All four tested arithmetic configurations completed the full validation. The enclosure widths differ from the MATLAB/INTLAB reference; the numerical witnesses printed in the manuscript are unchanged.

[Launch Jupyter proof notebook](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration?quickstart=1&devcontainer_path=.devcontainer%2Fdevcontainer.json) — the Julia Codespace is configured to open `Julia/Run_Morse_Proof.ipynb` automatically. Select **Run All** (Python 3 kernel if prompted). Python is only a launcher for the existing Julia driver; the pinned Julia environment and proof algorithms are unchanged. If the notebook opens as JSON, right-click its tab, select **Reopen Editor With… → Jupyter Notebook**, and then run all cells. The cloud notebook launch has not yet been tested.

From the repository root, using Julia 1.13.4:

~~~sh
julia --startup-file=no --project=Julia -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl both
~~~

See the [Julia README](Julia/README.md), [Codespaces guide](.devcontainer/julia/CODESPACES.md), [four successful certificates](Verification/Certificates/), [verification handoff](Verification/Julia_Verification_Handoff.md), and [source correspondence](Verification/Source_correspondence.md). The `both` mode runs binary64 IntervalArithmetic and 64-bit Arb and writes distinct transcripts. The pinned Linux environment was verified; the Codespaces deployment remains to be tested.

The Julia implementation was developed entirely using generative AI (OpenAI's ChatGPT), starting from the original MATLAB programs and following a detailed translation and verification memorandum under the supervision of the authors. The AI performed the translation, computational testing, and preparation of the verification documentation. The authors specified the mathematical requirements and approved the necessary deviations from the original implementation. The translated programs were subsequently subjected to an additional AI-assisted source-level audit.

### MATLAB (original manuscript reference)

#### Requirements

- MATLAB
- [INTLAB](https://www.tuhh.de/ti3/rump/intlab/), installed and initialized separately

The reference computation was performed with MATLAB R2023b Update 2, INTLAB 13, on Apple silicon (MACA64).

#### Running the MATLAB proof

For cloud execution choose the MATLAB R2023b configuration; see the [MATLAB Codespaces setup guide](MatLab/CODESPACES.md). MATLAB and INTLAB licensing and initialization remain the reader’s responsibility.

Clone or download this repository. Start MATLAB, initialize INTLAB, and set the current folder to the directory [MatLab/](MatLab/). Run:

~~~matlab
run_MorsePaperCertificate
~~~

No additional project files are required beyond the three MATLAB files in that directory. The script recomputes the interval validations and prints a certificate. A successful run ends with:

~~~text
All interval validations succeeded.
===== END MORSE PAPER CERTIFICATE =====
~~~

The reference run on November 24, 2026 took 0.24 minutes (approximately 14 seconds). Timing and interval widths may vary with the computing environment. See the [detailed MATLAB README](MatLab/README.md) for more information on the individual files and the correspondence with the manuscript.

## Reference certificate

The [original certificate](Certificate/proof_certificate.txt) records the authors' successful run on November 24, 2026, including the software versions and all reported bounds. Selected numerical results are shown below; the displayed bounds have been rounded conservatively for readability.

| Quantity | Certified bound or enclosure |
| --- | --- |
| Saddle point $r_0$ | [16.3363608592983, 16.3363608593049] |
| Phase curvature $\omega$ | [0.0005210158520362, 0.0005210158520733] |
| Arnold limit $4\rho$ | [3.0794685677152, 3.0794685677193] |
| Local angular curvature lower bound | $\ge 0.00925148$ |
| Strict outer-arc margin | $\ge 0.0000425507$ |
| Strict vertical-chord margin | $\ge 0.114156$ |

The certificate is a record of a computation, not a substitute for running the proof. The analytic arguments and justification of the interval tests are given in the manuscript.

## Repository contents

~~~text
.
├── README.md
├── LICENSE
├── CITATION.cff
├── .devcontainer/           # Julia (default) and MATLAB configurations
├── docs/                    # Project website and manuscript PDF
├── Certificate/
│   └── proof_certificate.txt
├── MatLab/                  # Original reference implementation
│   ├── README.md
│   ├── CODESPACES.md
│   ├── run_MorsePaperCertificate.m
│   ├── defineFunctions_ArnoldProblem_vectorized_intval.m
│   └── compute_Kz_intval.m
├── Julia/                   # AI-translated open-source implementation
│   ├── README.md
│   ├── Project.toml
│   ├── Manifest.toml
│   ├── run_MorsePaperCertificate.jl
│   ├── defineFunctions_ArnoldProblem_vectorized_intval.jl
│   ├── compute_Kz_intval.jl
│   └── interval_backend.jl
└── Verification/            # Certificates, execution logs, tests and documentation
~~~

## Citing this work

If you use these results or this implementation, please cite the accompanying manuscript:

> Bishal Dhakal, Michael Epstein, Erik Lundberg, and J.D. Mireles-James.
> *Asymptotic Enumeration of Morse Functions on the 2-Sphere* (2026).

[Read the December 5, 2026 manuscript (PDF)](docs/paper/morse_enumeration_finalDraft2.pdf). An arXiv identifier will be added when available.

## License

The source code in this repository is distributed under the [MIT License](LICENSE). INTLAB is a separate dependency and is subject to its own licensing terms.
