S3: Linear pulse controls and pairwise peak refinement
Scientific revision, 9 December 2026

This supplement contains 33 additional calculations: 18 pulse controls and
15 adjacent-order peak checks. The original finite-capacity solver and rate
quadrature are unchanged. S1 and S2 retain the original verification and
516-case sensitivity study. These are numerical model results, not
experimental validation. See OUTPUT_INDEX.csv for every table and figure.

WINDOWS QUICK START
Extract the entire archive into a folder, then open PowerShell there.
Use Python 3.12. Run the following commands from the extracted folder:

  cd python
  py -3.12 -m venv .venv
  .\.venv\Scripts\python.exe -m pip install -r requirements.txt

For the exact package versions used here, replace requirements.txt with
requirements-verified.txt. The recorded environment is environment.json.
No virtual-environment activation or execution-policy change is required.

Quick independent linear-method and analytical-tail checks:
  .\.venv\Scripts\python.exe pulse_controls.py --verify-only

Recreate the analysis tables and Figure 8 from the supplied cases:
  .\.venv\Scripts\python.exe analyze_controls.py

Recompute all 33 simulations in a separate folder:
  .\.venv\Scripts\python.exe pulse_controls.py --output results_fresh --workers 3
  .\.venv\Scripts\python.exe analyze_controls.py --results results_fresh --figures figures_fresh

Use --workers 1 on a computer with limited memory. Without --output, the
simulation command reuses matching cached cases in results; it checks the
configuration and source hashes. Fresh calculation time depends on hardware.

CONTENTS
python/pulse_controls.py: production controls, unsaturated linear solver,
  independent Radau comparison, and cutoff-tail integration checks.
python/analyze_controls.py: superposition diagnostics, summary tables, figure.
python/solver.py and retention_model.py: unchanged original solver/core.
python/results/design.json: complete 33-case design.
python/results/case_index.json: case IDs, configurations, diagnostics, hashes.
python/results/cases/<ID>/: configuration, metrics, metadata, time histories,
  final states, snapshots, release nodes and weights.
python/results/verification.json: independent checks and temporal orders.
python/results/analysis.json: aggregated results used in manuscript.
python/results/pulse_comparison.csv: Table 9, with all three grid levels.
python/results/pairwise_peaks.csv: Table 10; individual_peaks.csv gives peaks.
python/results/superposition_*.csv: actual and independent-pulse sums.
python/figures/: Figure 8 as 600 dpi PNG and vector PDF, with source IDs.
OUTPUT_INDEX.csv: mappings for all 10 tables and 8 figures across S1-S3.
SHA256SUMS.txt: integrity hashes of this archive's scientific content.

INTERPRETATION
The linear reference removes the occupancy-dependent attachment reduction;
it has no hard capacity ceiling and is not an equilibrium-matched control.
Single-versus-repeated recovery compares injection schedules at a common
flushing age. Repeated response minus the sum of three independently empty
short-pulse responses measures nonlinear cross-pulse nonadditivity. The
independent pulse sum is not renormalized. Each comparison protocol injects
unit total dose. Pairwise peak differences show numerical refinement
evidence; they are not certified continuum error bounds. The new cutoff
corollary caps fast release rates while retaining their site capacities;
it does not discard or renormalize the high-rate tail. Its quadrature
checks support the analytical tail formula, not a separate continuum run.

Key outcomes at the finest pulse grid: linear outlet superposition defect
1.33e-12 or less; finite-capacity late-inventory interaction -0.925735
percentage points, changing by 0.000334 percentage points on final refinement.
All adjacent-order peak differences remain positive on the three grids.
The N=800 peak values reproduce the original Table 7 values exactly.
