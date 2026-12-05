# Asymptotic Enumeration of Morse Functions on the 2-Sphere

[Launch Jupyter proof notebook](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration?quickstart=1&devcontainer_path=.devcontainer%2Fdevcontainer.json) — the Julia Codespace is configured to open `Julia/Run_Morse_Proof.ipynb` automatically. Select **Run All** (Python 3 kernel if prompted). Python is only a launcher for the existing Julia driver; the pinned Julia environment and proof algorithms are unchanged. If the notebook opens as JSON, right-click its tab, select **Reopen Editor With… → Jupyter Notebook**, and then run all cells. The cloud notebook launch has not yet been tested.

This Julia translation evaluates the computer-assisted parts of Lemmas 2.1 and 2.3 and the numerical inequalities in Theorems 1.2–1.3 of the December 5, 2026 manuscript by Bishal Dhakal, Michael Epstein, Erik Lundberg, and J.D. Mireles-James.

## Run from the package root

Install Julia **1.13.4** and instantiate the pinned environment once.

```sh
julia --startup-file=no --project=Julia -e 'using Pkg; Pkg.instantiate()'
```

Each of the following commands starts a fresh proof attempt. Capture stdout and stderr together to retain the full transcript.

```sh
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl IntervalArithmetic 53
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl Arb 64
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl Arb 128
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl IntervalArithmetic 128
```

The first command uses binary64 endpoints. The last command uses BigFloat endpoints. The Arb commands set the working precision of Arb and Acb. QuadGK computes the preliminary Newton center in binary64 for every invocation. The interval stage starts over for each determination. The Julia implementation uses the two author-approved settings for Part 5: 200 local angular panels and a quadrature tolerance of `1e-6`. To reproduce the baseline, set `Ntheta = 100` and `tolLocal = int("1e-5")` in Part 5 and the tolerance setup. The archived transcripts record all four original attempts.

Change the backend and defaults at the top of the driver, or pass a backend and optional precision as above. With `both`, the driver makes a uniquely named transcript directory under the working directory, prints each file path and status, and returns a failure exit status if either backend fails. A full success requires both `All interval validations succeeded.` and the closing certificate marker in the applicable transcript.

For a full two-backend reproduction using the default precisions, run:

```sh
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl both
```

Run the arithmetic checks with the same environment.

```sh
julia --startup-file=no --threads=1 --project=Julia Verification/test_arithmetic.jl
```

See the [verification handoff](../Verification/Julia_Verification_Handoff.md) for outcomes, the [source correspondence](../Verification/Source_correspondence.md) for auditing, and the [rectangle enclosure note](../Verification/Rectangle_enclosures.md) for the inclusion arguments. The Codespaces setup is in [the Julia configuration guide](../.devcontainer/julia/CODESPACES.md).

## Source and attribution

The original MATLAB proof is attributed to Bishal Dhakal, Michael Epstein, Erik Lundberg, and J.D. Mireles-James. The Julia implementation is distributed under the project's [MIT license](../LICENSE).

The Julia implementation was developed entirely using generative AI (OpenAI's ChatGPT), starting from the original MATLAB programs and following a detailed translation and verification memorandum under the supervision of the authors. The AI performed the translation, computational testing, and preparation of the verification documentation. The authors specified the mathematical requirements and approved the necessary deviations from the original implementation. The translated programs were subsequently subjected to an additional AI-assisted source-level audit.

The original MATLAB/INTLAB implementation remains the reference for the numerical bounds reported in the manuscript. The Julia implementations verify the required qualitative inequalities independently, but some of their enclosures are wider than those printed in the paper.

The pinned project and all four successful certificates are preserved exactly as tested.

## Live progress and result comparison

The driver reports major computational milestones and stage/cumulative timings. In `both` mode it preserves separate complete transcripts, streams milestone messages to the original terminal, and writes `comparison.tsv` in the new certificate directory. The final comparison includes outward-rounded bounds, approximate enclosure widths, panel counts, proof timings and backend status. The Jupyter notebook displays the same comparison as an HTML table. Failed backends have no certified result column values. The reporting-only helper `proof_reporting.jl` does not enter any mathematical validation criterion. The original archived certificates are unchanged.
