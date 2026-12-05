# Julia in GitHub Codespaces

[Launch Jupyter proof notebook](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration?quickstart=1&devcontainer_path=.devcontainer%2Fdevcontainer.json) — the Julia Codespace is configured to open `Julia/Run_Morse_Proof.ipynb` automatically. Select **Run All** (Python 3 kernel if prompted). Python is only a launcher for the existing Julia driver; the pinned Julia environment and proof algorithms are unchanged. If the notebook opens as JSON, right-click its tab, select **Reopen Editor With… → Jupyter Notebook**, and then run all cells. The cloud notebook launch has not yet been tested.

Open [a new Codespace](https://codespaces.new/J-mireles-james/Arnold-Conjecture-Morse-Enumeration) on `main` and select the Julia configuration (the root configuration). The container uses Julia 1.13.4 and instantiates the pinned `Julia/` environment on creation.

From the repository root, in the terminal:

```sh
julia --version
julia --startup-file=no --threads=1 --project=Julia Julia/run_MorsePaperCertificate.jl both
```

The driver prints the paths and status of the separate transcripts. Both must end with `All interval validations succeeded.` and the closing certificate marker. See [the Julia README](../../Julia/README.md) for individual backend/precision commands and [archived certificates](../../Verification/Certificates/).

For MATLAB, select the alternative MATLAB R2023b devcontainer when creating a Codespace; see [the MATLAB guide](../../MatLab/CODESPACES.md). MATLAB and INTLAB require separate licensing/initialization.

The Julia proof was verified in a pinned Linux environment; the actual Codespaces launch still needs to be tested.
