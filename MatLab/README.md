# Asymptotic Enumeration of Morse Functions on the 2-Sphere

This folder contains the MATLAB code for the computer-assisted proofs of Lemmas 2.1 and 2.3 and the numerical constants in Theorem 1.2 (December 5, 2026 manuscript). The driver recomputes the certificate from the integral formulas in the paper using INTLAB interval arithmetic.

The archived November 24 certificate and existing driver use the earlier theorem numbering; the numerical results and supporting lemmas are unchanged. The new fixed-genus comparison (Theorem 1.4 and Corollary 1.3) does not require additional interval calculations.

For browser-based execution, see [Codespaces setup](CODESPACES.md).

## Reproduce the certificate

1. Start MATLAB and initialize INTLAB. The authors ran the computation with MATLAB R2023b Update 2 and INTLAB 13 on Apple silicon (`MACA64`). The run took approximately 14 seconds.
2. Set MATLAB's Current Folder to the directory containing the three files listed below. The driver starts with `clearvars`, so save any workspace variables you wish to keep.
3. Run the following command with the default settings.

```matlab
run_MorsePaperCertificate
```

The script takes no arguments and prints its results in the Command Window. To retain the certificate, copy the block from `===== BEGIN MORSE PAPER CERTIFICATE =====` through `===== END MORSE PAPER CERTIFICATE =====`. A completed block ends with `All interval validations succeeded.` immediately before the closing marker. If MATLAB cannot detect the INTLAB version, append the version shown in the INTLAB startup banner to the transcript.

## Files

| File | Role |
| --- | --- |
| `run_MorsePaperCertificate.m` | Main script. Locates the saddle, validates it, encloses the asymptotic constants, and checks the local and nonlocal contour bounds. |
| `defineFunctions_ArnoldProblem_vectorized_intval.m` | Defines the six integrands for the functions G and K and their first two derivatives. Computes sixth derivatives with respect to the integration variable by Taylor-mode automatic differentiation. |
| `compute_Kz_intval.m` | Performs adaptive Birkhoff–Young quadrature on [0,1]. On each accepted panel it verifies the square-root branch condition and encloses the quadrature remainder. |

## Reading the output

The preliminary floating-point Newton iteration supplies the center for the interval proof. The final certificate reports the following quantities.

| Manuscript location | Certificate output |
| --- | --- |
| Lemma 2.1 and §4.1 | The Newton center, residual and derivative enclosures, radii-polynomial bounds, isolation radius, and enclosures of the real saddle point and phase curvature. |
| Theorems 1.2–1.3 and Corollaries 1.1–1.2 | Enclosures of the asymptotic constants and the endpoint comparisons used in the non-asymptotic bound. |
| Lemma 2.3 and §4.3, Algorithm 2 | A positive lower bound for the second angular derivative of the squared modulus of G on the local arc. |
| Lemma 2.3 and §4.3, Algorithm 3 | A lower bound for the saddle modulus, upper bounds on the outer arc and vertical chord, and the resulting two strict margins. |

In the authors' run, Algorithm 2 gave a lower bound greater than 0.00925148 on 100 angular panels. Algorithm 3 accepted 140 panels on the outer arc and 128 on the vertical chord. The saddle modulus exceeded the corresponding upper bounds by more than 4.2550 × 10⁻⁵ and 0.114156, respectively.
