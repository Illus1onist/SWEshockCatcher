# SWEshockCatcher

## Final study — 14 December 2026

The revised [final report](report_final/main.pdf) and its
[reproduction supplement](final_study/README.md) extend the progress report
with van Leer/minmod/BJ/generalised-minmod comparisons, Euler/SSPRK2 controls,
exact shear transport, mesh and independent time-step convergence,
measured CPU/RSS and a fresh Clawpack benchmark.
See [requirements coverage](report_final/REQUIREMENTS_RU.md) for limitations.
The selected final configuration is van Leer + SSPRK2; the supplement builds a
separate solver target and retains the original solver below.

The final supplement is available under
[release tag final-report-2026-12-14](https://github.com/Illus1onist/SWEshockCatcher/tree/final-report-2026-12-14).
Descriptions below document the original progress version. In particular,
positive clipped depths do not prove positivity preservation, and an interior
pressure wall flux is not proven exact for general impinging flow.

## Original progress version

A compact, explicit finite-volume solver for the two-dimensional
shallow-water equations, implemented as an OpenFOAM application, together
with its 1D/2D verification cases and the progress report.

**Author:** Grigory Guliy  
**Course:** Modeling with Open Source Software, Skoltech, Fall 2026  
**Repository:** <https://github.com/Illus1onist/SWEshockCatcher>  
**Progress report:** [report/report.pdf](report/report.pdf)

## What is inside

The repository contains only the SWEshockCatcher project: the solver,
its cases, the analysis scripts, the report, and the reference/baseline
cases used in the project.  Generated OpenFOAM meshes, time directories,
logs, and build artifacts are intentionally not committed; they are
recreated by `blockMesh`, `setFields`, and the `Allrun` scripts.

The solver is a single C++ file
[`solvers/SWEshockFoam/SWEshockFoam.C`](solvers/SWEshockFoam/SWEshockFoam.C).
It reads and writes the usual OpenFOAM fields `h` and `hU`, so
`blockMesh`, `setFields`, and ParaView work without changes.

## Numerical method

- Cell-centred finite volumes on the OpenFOAM polyhedral mesh.
- HLL (1D) / HLLC (2D) Riemann fluxes; HLL fallback at wet/dry faces.
- MUSCL reconstruction in primitive variables with a Barth--Jespersen
  limiter; first-order fallback near drying fronts.
- Forward Euler with a CFL time step; default `CFL = 0.1`.
- Positivity floor, dry tolerance, and a well-balanced 1D radial
  (`r`-weighted) mode with the geometric source `g h^2/2`.
- Exact wall flux `(0, p_w n)` for solid walls and symmetry.

The full method, formulas, and validation are described in the
[progress report](report/report.pdf) and in
[`SWEshockFoam/README.md`](SWEshockFoam/README.md).

## Cases

| Case | Domain | Mesh | Initial state | End time |
|---|---|---|---|---|
| `SWEshockFoam/pipe1D` | `x in [-10,10]` | `2000 x 1 x 1` | wet 10:1 | 1 s |
| `SWEshockFoam/pipe1D_dry` | `x in [-10,10]` | `2000 x 1 x 1` | `h_R=0` | 1 s |
| `SWEshockFoam/pipe1D_nearly` | `x in [-160,160]` | `2000 x 1 x 1` | `h_R=1` mm | 16.5 s |
| `SWEshockFoam/radial1D` | `r in [0,10]` | `2000 x 1 x 1` | `h_L=1`, `h_R=0.1`, `R_0=1` | 2 s |
| `SWEshockFoam/radial2D` | `[-10,10]^2` | `400 x 400 x 1` | `h_L=1`, `h_R=0.1`, `R_0=1` | 2 s |
| `pipeDamBreak*` | native OpenFOAM baseline | see case READMEs | Step 1 | see READMEs |
| `radialDamBreak` | native OpenFOAM baseline | `400 x 400 x 1` | radial dam break | 2 s |

## Key results

- Wet dam break: `h_2 = 0.396180` vs Stoker `0.396175` (`+0.001%`),
  `u_2` within `+0.005%`, shock speed within `-0.07%`.
- Nearly dry (`h_R=1` mm): `h_2` within `-0.09%`, `u_2` within
  `+0.06%`, `c_s` within `-0.12%`.
- Dry bed: the depth remains positive (`h_min = 10^-10` m), mass is
  conserved, and the HLL front is smeared ahead by about `5.8%` in the
  `h > 10^-6` m metric.
- Grid convergence (`N = 128 ... 2048`): observed `L_1` order about `0.9`,
  consistent with a shock-dominated solution.
- 1D radial: `h_centre = 0.013742` m, `r_front = 5.6275` m.
- 2D radial: exactly axisymmetric (symmetry error 0), mass error
  `1.2e-10`, `r_front = 5.625` m vs `5.6275` m in 1D.

## Repository layout

```
solvers/SWEshockFoam/     C++ solver source and Make files
SWEshockFoam/             custom-solver cases, analysis, figures
SWEshockFoam/convergence/ 1D grid-convergence study
report/                   LaTeX progress report and figures
docs/                     radial dam-break analytics
customSolver/             Python 1D SWE prototype and validation
pipeDamBreak*/            Step-1 native OpenFOAM baseline cases
radialDamBreak/           native 2D baseline + Python radial prototype
PLAN.md                   four-step project plan and status
```

## Software environment and dependencies

The repository was tested with:

- Ubuntu 24.04.3 LTS under WSL2 on Windows;
- OpenFOAM v2406 (OpenCFD), including `wmake`, `blockMesh`, `setFields`,
  `foamListTimes`, and `shallowWaterFoam`;
- g++ 13.3.0 (C++17);
- Python 3.12.3, numpy 1.26.4, matplotlib 3.6.3 (analysis);
- TeX Live 2024 / pdfTeX 3.141592653-2.6-1.40.26 (report only).

The custom solver requires OpenFOAM v2406 and a C++17 compiler.  The native
Step-1 baseline cases (`pipeDamBreak*`, `radialDamBreak`) additionally require
`shallowWaterFoam`; the `SWEshockFoam` cases do not use it.  The analysis
scripts need Python 3 with `numpy` and `matplotlib`; the report needs a LaTeX
installation with the packages used in `report.tex`.  The code targets
OpenFOAM v2406; other versions may need small Make/API adjustments.

## Reproduction

All commands below are run from the repository root unless stated otherwise.

1. **Clone the repository**

```sh
git clone https://github.com/Illus1onist/SWEshockCatcher.git
cd SWEshockCatcher
```

2. **Source OpenFOAM** (the exact path depends on the installation)

```sh
source /usr/lib/openfoam/openfoam2406/etc/bashrc
# or: source "$WM_PROJECT_DIR/etc/bashrc"
```

3. **Build the custom solver**

```sh
cd solvers/SWEshockFoam
wmake
cd ../..
```

4. **Run the custom-solver cases**

```sh
cd SWEshockFoam/pipe1D
./Allrun

cd ../pipe1D_dry
./Allrun

cd ../pipe1D_nearly
./Allrun

cd ../radial1D
./Allrun

cd ../radial2D
./Allrun            # 400 x 400, about 10-15 min
cd ..
```

Each `Allrun` performs `blockMesh` -> `setFields` -> `SWEshockFoam`, so no
mesh files or initial-condition files need to be committed.  The 1D cases
finish in seconds; `radial2D` takes roughly 10-15 min on one core.

5. **Run the grid-convergence study**

```sh
cd convergence
./Allrun            # run_convergence.sh + analyze_convergence.py
cd ..
```

6. **Produce the analysis figures and summaries**

```sh
python3 analyze_all.py
python3 analyze_radial2d.py
```

Expected outputs: time directories (`0.1`, `0.2`, ...) with `h` and `hU`;
`log.blockMesh`, `log.setFields`, `log.SWEshockFoam`; `all_cases.png`,
`all_summary.json`, `radial_1d_vs_2d.png`, `radial2d_summary.json`; and in
`convergence/`, `convergence.json` and `convergence.png`.

7. **Build the report (optional)**

```sh
cd ../report
pdflatex report.tex
pdflatex report.tex
```

### Automation and cleanup

Every custom-solver case has an `Allrun` and an `Allclean`.  `Allclean` uses
OpenFOAM's `CleanFunctions` (`cleanCase`) to remove time directories, logs,
`constant/polyMesh`, and `postProcessing`; it does not remove `0/`.  The
`convergence` case also removes its generated `results/` directory, while
keeping the committed `convergence.json` and `convergence.png`.

```sh
cd SWEshockFoam/pipe1D && ./Allclean
```

The native Step-1 baseline cases (`pipeDamBreak*`, `radialDamBreak`) have
their own `Allrun`/`Allclean` and require `shallowWaterFoam`.  They are
included for the Step-1 part of the report; some are long (the long pipe runs
to 50 s of physical time), so read the case README before launching all of
them.

From the repository root, for example:

```sh
cd SWEshockFoam/pipe1D && ./Allclean
```

### Report-to-case mapping

| Report item | Reproduced by |
|---|---|
| Wet Stoker profile/table (Fig. 2, Table 6) | `SWEshockFoam/pipe1D` + `analyze_all.py` |
| Dry Ritter profile (Fig. 2) | `SWEshockFoam/pipe1D_dry` + `analyze_all.py` |
| Nearly-dry Stoker profile/table (Fig. 2, Table 6) | `SWEshockFoam/pipe1D_nearly` + `analyze_all.py` |
| Grid convergence (Fig. 3, Table 7) | `SWEshockFoam/convergence/Allrun` |
| 1D radial evolution (Fig. 4) | `SWEshockFoam/radial1D` + `analyze_all.py` |
| 2D radial map and 1D/2D comparison (Fig. 5, Table 8) | `SWEshockFoam/radial2D` + `analyze_radial2d.py` |
| Step-1 native OpenFOAM baseline | `pipeDamBreak*`, `radialDamBreak` |
| Report PDF/TeX | `report/` |

## Analysis and report

- [`SWEshockFoam/analyze_all.py`](SWEshockFoam/analyze_all.py) вЂ” wet,
  dry, nearly-dry, and radial-1D metrics and `all_cases.png`.
- [`SWEshockFoam/analyze_radial2d.py`](SWEshockFoam/analyze_radial2d.py) вЂ”
  2D radial average, symmetry, mass, and the 1D-vs-2D comparison.
- [`SWEshockFoam/convergence/analyze_convergence.py`](SWEshockFoam/convergence/analyze_convergence.py)
  вЂ” grid-convergence data and plot.
- [`report/report.pdf`](report/report.pdf) вЂ” the progress report;
  [`report/report.tex`](report/report.tex) вЂ” its LaTeX source.

The report follows the structure of the course template:
introduction, mathematical formulation, dimensional analysis, numerical
methodology, computational setup, preliminary results, conclusions,
references, and appendices.  The report PDF is built with
`pdflatex report.tex` (twice, from the `report/` directory).

## Status and limitations

This is a preliminary version of the final project report.  The main
limitations are the small stable CFL number, the diffusive dry front, a
residual oscillation in the radial velocity on the outer plateau, and the
coarse 2D mesh.  The final report will add the Clawpack 2:1 radial
benchmark, a 2D mesh-refinement study, a second-order SSP time
integrator, a smoother well-balanced radial reconstruction, and an
extension to bed slopes, friction, and wetting/drying.

