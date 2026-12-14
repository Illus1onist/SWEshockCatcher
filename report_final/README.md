# Final technical report

The English manuscript preserves the original progress-report structure and
incorporates the final numerical investigation. main.tex is editable; main.pdf
is the compiled report. Figures are vector PDFs with PNG previews; tables are
generated from the same checked measurements.

To regenerate figures/tables: run python3 final_study/plot_report.py from the
repository root. To build the PDF: run pdflatex twice from this directory.
The numerical reproduction guide is ../final_study/README.md.
REQUIREMENTS_RU.md maps sections to the supplied assessment criteria and
states the scope and limitations of each verification claim.

The original progress report was preserved. No experimental validation or
validated MPI solver is claimed. Final-study scripts, data and this report
are included in release tag final-report-2026-12-14:
https://github.com/Illus1onist/SWEshockCatcher/tree/final-report-2026-12-14.

The revised theory explains conservative, pressure-gradient and primitive
forms, shock jump conditions, and the geometric source in the radial reduction.
Planar analytical references are described as shallow-water Riemann solutions.
The MPI paragraph separates motivation from earlier laboratory experience
from the absence of an MPI implementation/benchmark for this solver.
