CAPACITY-CONSTRAINED FRACTIONAL RETENTION
Simulation and verification package, 8 December 2026

WHAT THIS PACKAGE DOES

It solves a conservative one-dimensional transport model with finite-capacity
retention sites and a positive distribution of release rates. The implicit
update uses exactly the same retained-mass increment in the mobile balance.
It does not clip concentrations or site occupancies.

The standard open-column configurations are DIMENSIONLESS:
  length = porosity = velocity = 1
  dispersion = 1 / Peclet number
  capacity = Q / (physical porosity * reference concentration)
  attachment = k_a * reference concentration * advective residence time
  release_time = tau / advective residence time
Beta specifies the release-rate distribution. It affects the equilibrium
isotherm as well as the time response. These are numerical model studies,
not calibration or experimental validation for a material.

WINDOWS: FIRST RUN

1. Extract the ZIP to a normal writable folder, for example:
   C:\Users\Lenovo\Documents\FractionalRetention

2. Open PowerShell in the extracted python folder. If the ZIP contents
   already open directly to this README, use that folder.

3. Install Python 3.11 or later if needed. The verification was run with
   Python 3.12.16. Check the launcher:
   py --version

4. Create a virtual environment:
   py -m venv .venv

5. Install the required libraries into that environment:
   .\.venv\Scripts\python.exe -m pip install -r requirements.txt

   No activation command or PowerShell execution-policy change is needed.
   requirements-verified.txt records the exact versions used in this run;
   requirements.txt permits compatible versions on other installations.

6. Run all verification groups:
   .\.venv\Scripts\python.exe verify.py

   Expected final message: "all_passed": true
   If any group fails, the process returns a nonzero status and saves the
   failing test name. Do not describe such an installation as verified.

7. Run the three supplied examples:
   .\.venv\Scripts\python.exe run_simulation.py --config configs/pulse.json
   .\.venv\Scripts\python.exe run_simulation.py --config configs/repeated.json
   .\.venv\Scripts\python.exe run_simulation.py --config configs/loading.json

8. Regenerate the figures from the saved outputs:
   .\.venv\Scripts\python.exe plot_results.py

The supplied results and figures were already generated successfully.
Running again writes the outputs for the same named cases. Use --output
with a new directory to keep a separate simulation or verification run.

FILES

retention_model.py : parameters, rate distribution, and injection schedule.
solver.py          : implicit finite-volume solver and conservative records.
benchmarks.py      : exact Riccati and manufactured-solution references.
verify.py          : ten verification groups and reproducible CSV tables.
run_simulation.py  : JSON-configured simulation command.
plot_results.py    : 600 dpi PNG and vector PDF figures from saved results.
configs            : continuous loading, one pulse, and repeated pulses.
results            : computed verification and example outputs.
figures            : computed convergence, kernel, and example plots.

OUTPUTS

Each simulation contains:
  configuration.json : the exact input configuration;
  metadata.json      : coefficients, software versions, and diagnostics;
  history.csv        : outlet concentration, inventory, injected/recovered
                       mass, external source, residuals, and iterations;
  states.npz         : cell coordinates, rate nodes/weights, final states,
                       and selected mobile/retained snapshots.

Retained q has shape (cells, rate populations). Summing its second axis
gives total retained mass. The corresponding site capacities are capacity
times the positive weights. Plotting individual site occupancy requires
dividing each q column by its site capacity.

The accumulated external source is zero in physical examples. It is used
only in manufactured tests and must be included in their mass budget.
The mass-budget defect is compared with the sum of the nonlinear equation
residuals; a finite nonlinear tolerance permits a finite accumulated defect.

VERIFICATION SCOPE

1. Flux-divergence identity, parameter validation, and NumPy solver fallback.
2. Exact closed-system Riccati solution and temporal refinement.
3. Semidiscrete manufactured temporal refinement.
4. Continuous-PDE manufactured spatial refinement.
5. Independent Radau integration of the full finite-dimensional system.
6. Exact half-order survival kernel and equilibrium at several orders.
7. Independent adaptive-quadrature reference for prescribed loading.
8. Two-solution mass-weighted L1 contraction.
9. Nine physical loading/flushing capacity and positivity stress cases.
10. Coupled rate-population refinement with a 512-population reference.

The continuum proof in Sections 2-4 assumes initially EMPTY retention
sites. The finite-population solver accepts admissible preloaded sites.
A total preloaded mass alone does not identify its rate-population split.
Do not reset retained populations at an inlet switch. The provided pulse
schedules preserve them automatically.

The smooth manufactured convergence results do not establish the same
order for a discontinuous inlet or for arbitrary simultaneous refinement
of space, time, and the number of modes. Refine all three independently.
A finite sum of exponentials eventually has an exponential tail: verify
the rate approximation over the actual observation time window.

DIMENSIONAL AND CLOSED CASES

The Parameters class supports dimensional length, porosity, velocity,
flux dispersion, capacity, attachment, and release_time. Use consistent
mass/volume conventions from Section 2. The optional closed benchmark
requires boundary="closed" and velocity=0; both boundary fluxes are zero.

AUTHENTICITY

SHA256SUMS.txt records source, configuration, and result-file checksums.
No cloud services, sign-in, or network access are used by the solver after
the Python libraries have been installed. The package sends no data.
