# Run the Morse enumeration proof in GitHub Codespaces

[Create a Codespace](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration)

For the original MATLAB implementation select **Morse enumeration — MATLAB R2023b** on the configuration page (the Julia configuration is the default).

This repository uses the official MathWorks MATLAB R2023b container image. The reference certificate was obtained on macOS with MATLAB R2023b Update 2 and INTLAB 13, not in this Linux container. The cloud configuration has not yet been execution-tested.

## Prerequisites

- GitHub account with Codespaces access (usage limits or charges may apply).
- MATLAB license valid for the cloud/container environment.
- Your own licensed INTLAB 13 distribution, compatible with Linux. INTLAB is not redistributed here.

## Start MATLAB and initialize INTLAB

1. Follow the launch link and select the MATLAB R2023b configuration before creating the Codespace.
2. Use the MathWorks MATLAB extension or start the browser desktop by entering `run.sh -browser` in the Codespace terminal. Open the privately forwarded MATLAB port if prompted; follow the MathWorks licensing/sign-in instructions. See [MathWorks' Codespaces documentation](https://www.mathworks.com/help/cloudcenter/ug/run-matlab-in-github-codespaces.html).
3. Install your licensed INTLAB distribution privately, outside the Git working tree (for example, under your home directory). Follow INTLAB's installation and initialization instructions; do not commit the distribution or license credentials.
4. In MATLAB, change the current folder to the repository's `MatLab` folder. Verify that `intval` and `cintval` are available and that INTLAB's startup checks pass.
5. Run:

```matlab
run_MorsePaperCertificate
```

A successful run ends with `All interval validations succeeded.` and the closing certificate marker. Compare the numerical results with the [archived certificate](../Certificate/proof_certificate.txt). Exact floating-point endpoints and timings may differ by platform. Do not interpret a failed interval test or an incompatible arithmetic environment as a successful proof.

The three original MATLAB proof files are unchanged. The code does not automatically run at container startup, because license activation and INTLAB installation must take place first.
