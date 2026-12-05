# Julia in GitHub Codespaces

Open [a new Codespace](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration) on `main` and select the Julia configuration (the root configuration). The container uses Julia 1.13.4 and instantiates the pinned `Julia/` environment on creation.

From the repository root, in the terminal:

```sh
julia --version
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl both
```

The driver prints the paths and status of the separate transcripts. Both must end with `All interval validations succeeded.` and the closing certificate marker. See [the Julia README](../../Julia/README.md) for individual backend/precision commands and [archived certificates](../../Verification/Certificates/).

For MATLAB, select the alternative MATLAB R2023b devcontainer when creating a Codespace; see [the MATLAB guide](../../MatLab/CODESPACES.md). MATLAB and INTLAB require separate licensing/initialization.

The Julia proof was verified in a pinned Linux environment; the actual Codespaces launch still needs to be tested.
