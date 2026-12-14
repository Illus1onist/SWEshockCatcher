# Final numerical study — 14 December 2026

This self-contained supplement freezes the investigated C++ solver, 106 case
templates, checked measurements, compact plotting data and independent Clawpack
reference arrays. It accompanies ../report_final/main.pdf.
The original default solver and progress report remain separate.

## Requirements

Tested: OpenFOAM v2406, Ubuntu 24.04/WSL2, GCC 13.3, Python 3.12.3.
Python dependencies: NumPy and Matplotlib. Use a standard TeX Live installation
for the manuscript. GNU /usr/bin/time supplies optional CPU/RSS diagnostics.
PyClaw is needed only to regenerate the archived reference arrays.

Every solver run is serial. --workers 2 dispatches independent cases;
it is not MPI domain decomposition. No validated MPI path is provided.

## Build and smoke check

From the repository root in Linux/WSL, activate OpenFOAM and run:

    source /usr/lib/openfoam/openfoam2406/etc/bashrc
    bash final_study/build.sh
    python3 final_study/run.py --group verification --workers 1
    python3 final_study/analyze.py

Adjust the OpenFOAM path for the host. The build produces
final_study/generated/bin/SWEshockFoam-final. The verification pair tests radial
lake at rest with BJ/Euler and minmod/SSPRK2. This portable build and pair, plus
convergence/pipe1D__N250, were rerun successfully. The complete frozen campaign
was analysed for all 106 records.

## Full reproduction

    python3 final_study/run.py --group all --workers 2 --resume
    python3 final_study/analyze.py --require-all
    python3 final_study/plot_report.py --data final_study/generated/analysis
    cd report_final
    pdflatex -interaction=nonstopmode -halt-on-error main.tex
    pdflatex -interaction=nonstopmode -halt-on-error main.tex

The runner checks SHA-256 input hashes, copies cases under generated/runs,
creates the mesh, optionally runs setFields, executes the solver and requires
an End marker. It refuses to overwrite an existing incomplete run. Choose a
different --output for a fresh campaign; pass that path to analyze.py --input.
--resume skips completed cases. Default group is the small verification pair.
For a single case:

    python3 final_study/run.py --group convergence --case convergence/pipe1D__N250 --workers 1

Groups in manifest.json: matrix (56), convergence (36), shear_control (4),
extra (8), verification (2). Four original fine-grid planar results were reused,
giving 102 distinct original directories. A full portable run executes all 106
templates independently.

## Figures without simulation

    python3 final_study/plot_report.py

This reads the checked snapshot in data/ and regenerates eight English vector-PDF
figures (also PNG) and eight TeX tables in report_final/. A partial smoke run
does not supply all manuscript data. To use a fresh complete campaign, pass the
generated analysis directory as shown above.

## Evidence and interpretation

Run python3 final_study/audit_bundle.py to check all 950 frozen input hashes,
the solver hash, the complete measurement index and finite plotting data.
If portable smoke outputs are present, their principal metrics are compared
against the archived measurements to a tolerance of 1e-12.

- data/measurements.json: field errors, extrema, saved TV histories, mass changes
  and available resource metrics.
- data/mesh_orders.json: exact planar/shear errors and conservative radial self
  differences. Fits use the finest three positive points.
- data/time_orders.json: independent SSPRK2 temporal study, reference step
  0.000025 s, fitted order approximately 2.011.
- data/benchmark.json: final scheme versus two archived Clawpack methods.
- data/figure_data.npz: compact profiles and selected 2D fields.
- data/provenance.json, environment.json, regression.json, profiles_verified.json:
  source hashes, environment and independent checks.
- cases/: initial fields and complete dictionaries.
- references/clawpack/: archived NPZ arrays, metadata and generators.

Expected mesh fits: wet 1.024, dry 1.009, nearly dry 1.008, moving contact 0.705,
smooth shear 2.001, radial 1D self 0.977, radial 2D self 1.304 (latest local 1.078).
Stationary contact error is zero, so its order is undefined.
Small TV growth is not a TVD theorem; positive regularised depths are not a
positivity proof. Analytical and code benchmarks verify SWE computation;
experimental physical validation is not claimed.

The final study is available at
https://github.com/Illus1onist/SWEshockCatcher/tree/final-report-2026-12-14.
Clone the repository with --branch final-report-2026-12-14 to select the
reported release. The original progress baseline is commit
44e312063d4e74ce52ce5eaf869a453efdc74d94.
Frozen case files and solver source have Git text conversion disabled so
their SHA-256 hashes survive cross-platform checkouts.
