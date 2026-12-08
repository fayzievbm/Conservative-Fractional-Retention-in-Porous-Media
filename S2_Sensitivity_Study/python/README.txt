SECTION 5: PARAMETER SENSITIVITY STUDY
Conservative fractional retention - 8 December 2026

The solver and rate model are unchanged from the verified Sections 2-4 package.
The new driver records additional inventories and runs the parameter study.
All supplied results were computed. No experimental data are included.

WINDOWS INSTRUCTIONS

1. Extract the archive to a writable folder. Open PowerShell in its python folder.
2. Check that Python is available: py --version
3. Create an isolated environment: py -m venv .venv
4. Install libraries:
   .\.venv\Scripts\python.exe -m pip install -r requirements.txt
   Activation or an execution-policy change is not required.
5. Verify the original solver:
   .\.venv\Scripts\python.exe verify.py --output results/base_verification
6. Reproduce the study stages:
   .\.venv\Scripts\python.exe run_sensitivity.py --stage exploratory --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage screen_refined --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage refinement --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage controls --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage long_time --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage long_refined --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage publication --workers 4
   .\.venv\Scripts\python.exe run_sensitivity.py --stage stress --workers 4
7. Recompute audit tables and kernel comparisons:
   .\.venv\Scripts\python.exe analyze_sensitivity.py
8. Recreate all six figures from the saved data:
   .\.venv\Scripts\python.exe plot_sensitivity.py

Use --workers 1 if you prefer a single simulation process at a time.
The complete study may take substantially longer on a slower computer.
Completed cases are cached; rerunning the commands uses those cases.
To perform an independent fresh run, pass --output results/new_study to
EVERY run_sensitivity.py stage, then --results results/new_study to the
analysis and plotting programs. Changing parameters creates new case IDs.
If solver source files change, use a new output folder. Do not overwrite
the recorded evidence while retaining the old verification claim.

DESIGN AND OUTPUTS

The exploratory study consists of 69 parameter sets and three protocols,
giving 207 simulations. Every exploratory case is repeated with twice the
cells and half the time step. Further runs check time, space and rate
resolution separately, matched equilibrium, velocity scaling, strong
loading, and a longer observation interval.

All variables use the dimensionless conventions of Section 2.5:
  phi = length = velocity = 1; dispersion = 1 / Peclet number;
  capacity = B; attachment = K; release_time = R.
Velocity experiments change K, R and, in the fixed-dispersion family, Pe
together. They represent equal injected doses and equal advective-time
protocols, not equal dimensional durations.

The baseline is beta=0.7, B=K=R=1, Pe=100. The main blocks use beta values
0.4, 0.6, 0.8, 1; B and K values 0.1, 1, 10; or R values 0.1, 1, 10 and
Pe values 10, 100, 1000. Blocks share four cases. The baseline adds one.

Continuous loading: unit input over [0,30].
Single pulse: unit input over [0,1], followed by flushing.
Repeated pulses: unit input over [0,1/3], [2,7/3], [4,13/3].
The latter two protocols both inject one unit of mass.
Pulse recovery is compared 20 time units after the LAST injection ends.
The long-time extension ends 100 time units after a single pulse.

results/sensitivity/<stage>.json maps study roles to unique case IDs.
results/sensitivity/cases/<case ID>/ contains:
  configuration.json  full inputs and protocol;
  metadata.json       solver diagnostics and runtime versions;
  metrics.json        scalar outcomes, audit data and solver SHA-256 hashes;
  history.csv         outlet, total mass, flux integrals and solver residuals;
  observables.csv     separate mobile/retained inventories and maximum
                      total occupied fraction;
  states.npz          final fields, quadrature nodes/weights and snapshots
                      of all individual retention populations.
results/sensitivity/all_case_metrics.csv is a convenient combined table.
results/sensitivity/analysis.json contains all refinement and audit results.
figures/figure_sources.json gives the exact case IDs used in each figure.
figures/ contains 600 dpi PNG files and vector PDF copies.
SHA256SUMS.txt identifies the delivered sources and results.

INTERPRETATION

The screening gate is an absolute change below 0.01 in the fraction of dose
remaining after 20 flushing units, or in mean occupancy for continuous
loading. It does not assert one-percent relative error in tiny tails or
one-percent pointwise accuracy of sharp concentration fronts. Peak and
curve differences are reported separately. The article states which grids
were used in each figure. The independent kernel check uses adaptive
integration of the analytic density in log-release-rate coordinates.
Sampled kernel errors do not prove a uniform error bound for all times.

The model includes reversible finite-capacity retention and classical
spatial dispersion. No concentration, retained state or site occupancy is
clipped. Initially empty sites are used throughout this study. The original
continuous-spectrum theorem has this initial-state restriction. These are
numerical sensitivity experiments, not material calibration or laboratory
validation. Retained mass at a finite observation time is not permanent loss.
