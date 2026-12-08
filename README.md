# Conservative Fractional Retention in Porous Media

Computational materials for **Conservative Fractional Retention in Porous Media: Mathematical Analysis and Numerical Simulations**.

Authors: Tulkin Begmatov, Shokhrukh Umarzoda, Rakhmon Safarov, Shamsiddin Yuldashev, Bakhodir Khusanov, Manzura Irisbayeva, Akmal Diyarov, Manzura Burkhanova, and Bekzodjon Fayziev.

This repository accompanies the manuscript version corrected on 9 December 2026. It contains the numerical programs and saved results for a conservative transport model with finite-capacity retention and a positive distribution of release rates. These are mathematical and numerical investigations; the model has not been calibrated or validated against experimental retention data.

## Complete downloads

**[Download the complete supplementary archives from release v1.0.0](https://github.com/fayzievbm/Conservative-Fractional-Retention-in-Porous-Media/releases/tag/v1.0.0).**

| File | Contents | Size |
| --- | --- | --- |
| `S1_Verification.zip` | Solver, analytical and numerical verification, three example configurations, saved outputs, and plots | 2.59 MB |
| `S2_Sensitivity_Study.zip` | Complete 516-case sensitivity study, input configurations, histories, states, diagnostics, and Figures 2–7 | 482.14 MB |
| `S3_Linear_Pulse_Controls_and_Peak_Refinement.zip` | 33 additional simulations, linear reference, pulse-superposition controls, peak refinement, cutoff checks, and Figure 8 | 85.71 MB |
| `Figures.-.600.dpi.zip` | All eight manuscript figures as 600 dpi PNG files | 3.53 MB |

The release also supplies running instructions, `OUTPUT_INDEX.csv`, `PACKAGE_AUDIT.json`, and `SHA256SUMS.txt`. The original archives are retained byte for byte. Each scientific archive includes its own integrity manifest and dependency records. GitHub replaces spaces in release asset names with dots; `RELEASE_SHA256SUMS.txt` lists the actual download names, while the original `SHA256SUMS.txt` retains the local package names.

**GitHub's automatic “Source code” ZIP/TAR downloads do not contain the complete simulation histories and states. Download the named S1–S3 release assets for those data.**

## Browsable source and summaries

The three `S1_...`, `S2_...`, and `S3_...` directories contain exact copies of the executable Python source, available input configurations, study designs, and compact result tables from the corresponding archives. The full case directories, binary states, generated plots, and superposition histories are provided in the release archives. Consequently, replotting from saved cases requires extracting the relevant complete archive first.

`docs/SOURCE_PROVENANCE.json` records the original archive member and SHA-256 hash of each browsable scientific file. `docs/SHA256SUMS.txt` applies to the 11 release companion files named in that manifest, not to the reduced Git checkout. `docs/OUTPUT_INDEX.csv` maps the manuscript's 10 tables and eight figures to their generating files across S1–S3; its paths refer to the complete archive contents.

## Windows quick start

Extract a complete S1, S2, or S3 archive to its own writable folder. Open PowerShell in its `python` subfolder. The recorded environment is Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, and Matplotlib 3.11.2.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

For the exact recorded package versions, install `requirements-verified.txt` instead. No environment activation or execution-policy change is required. Follow the README supplied with the chosen archive; commands below are run from that archive's `python` folder.

### S1: original solver verification

```powershell
.\.venv\Scripts\python.exe verify.py --output results_fresh/verification
.\.venv\Scripts\python.exe run_simulation.py --config configs/pulse.json --output results_fresh/pulse
```

Successful verification reports `"all_passed": true`. The archive README describes all three example protocols and figure generation.

### S2: sensitivity study

To regenerate summaries and figures from the supplied complete cases:

```powershell
.\.venv\Scripts\python.exe analyze_sensitivity.py
.\.venv\Scripts\python.exe plot_sensitivity.py
```

To recompute the full study separately from the archived results:

```powershell
foreach ($stage in @('exploratory','screen_refined','refinement','controls','long_time','long_refined','publication','stress')) {
    .\.venv\Scripts\python.exe run_sensitivity.py --stage $stage --output results_fresh/sensitivity --workers 1
    if ($LASTEXITCODE -ne 0) { throw "Simulation stage failed: $stage" }
}
.\.venv\Scripts\python.exe analyze_sensitivity.py --results results_fresh/sensitivity
.\.venv\Scripts\python.exe plot_sensitivity.py --results results_fresh/sensitivity --output figures_fresh
```

### S3: pulse controls and peak refinement

```powershell
.\.venv\Scripts\python.exe pulse_controls.py --verify-only
.\.venv\Scripts\python.exe analyze_controls.py
```

Fresh calculation of the 33 cases:

```powershell
.\.venv\Scripts\python.exe pulse_controls.py --output results_fresh --workers 1
.\.venv\Scripts\python.exe analyze_controls.py --results results_fresh --figures figures_fresh
```

Increasing `--workers` can reduce runtime if sufficient memory is available. The full sensitivity study is substantially more expensive than the independent verification checks. Preserve the supplied results when changing parameters or source files.

## Results and interpretation

The verification includes exact and manufactured solutions, an independent method-of-lines comparison, conservation diagnostics, physical bounds, and rate-quadrature checks. S3 adds independent linear-reference and analytical-tail checks. Summary tables are retained beside the programs.

For the finest finite-capacity pulse comparison, the remaining doses are 3.108566% for one pulse and 2.963321% for repeated pulses. The independent-pulse sum is 3.889056%, giving an interaction of −0.925735 percentage points. This interaction changes by about 0.000334 percentage points between the two finest grids. These findings concern the tested configurations; they do not establish a universal sign of nonlinear pulse interaction or experimentally validated predictive accuracy.

## Integrity and reuse

To check a downloaded archive in PowerShell, run `Get-FileHash -Algorithm SHA256 .\S2_Sensitivity_Study.zip` and compare the value with the release's `RELEASE_SHA256SUMS.txt`. Do the same for the other downloads. Internal manifests identify the files within each archive.

No software license has been specified for this repository. Publication here does not itself grant a separate software license. Please cite the manuscript by its title and authors and identify release `v1.0.0` when referring to this computational package. This repository does not assign a journal DOI to the unpublished manuscript.
