"""Clawpack clean 2:1 radial benchmark: domain [-5,5]^2, all outflow.

Same physical 2:1/R0=0.5 problem as the standard example, but without the
mixed boundary conditions that break axisymmetry.
"""
import json
from pathlib import Path

import numpy as np
from clawpack import pyclaw, riemann
from clawpack.riemann.shallow_roe_with_efix_2D_constants import (
    depth, x_momentum, y_momentum, num_eqn,
)

ROOT = Path(__file__).resolve().parent
OUT = ROOT/"generated"
OUT.mkdir(exist_ok=True)

g = 1.0
xmin, xmax = -5.0, 5.0
mx = my = 300
tfinal = 2.5
cfl = 0.5

x = pyclaw.Dimension(xmin, xmax, mx, name="x")
y = pyclaw.Dimension(xmin, xmax, my, name="y")
domain = pyclaw.Domain([x, y])
state = pyclaw.State(domain, num_eqn)
state.problem_data["grav"] = g
X, Y = state.p_centers
R = np.hypot(X, Y)
state.q[depth] = np.where(R <= 0.5, 2.0, 1.0)
state.q[x_momentum] = 0.0
state.q[y_momentum] = 0.0

solver = pyclaw.ClawSolver2D(riemann.shallow_hlle_2D)
solver.limiters = pyclaw.limiters.tvd.MC
solver.dimensional_split = 1
solver.cfl_desired = cfl
solver.cfl_max = 0.8
solver.bc_lower[0] = pyclaw.BC.extrap
solver.bc_upper[0] = pyclaw.BC.extrap
solver.bc_lower[1] = pyclaw.BC.extrap
solver.bc_upper[1] = pyclaw.BC.extrap

claw = pyclaw.Controller()
claw.tfinal = tfinal
claw.solution = pyclaw.Solution(state, domain)
claw.solver = solver
claw.output_format = None
claw.keep_copy = True
claw.num_output_times = 1
claw.verbosity = 0
claw.run()

q = claw.solution.q
h = q[depth].copy()
hu = q[x_momentum].copy()
hv = q[y_momentum].copy()
with np.errstate(divide="ignore", invalid="ignore"):
    ur = np.where(h > 1e-12, (hu*X+hv*Y)/np.maximum(R, 1e-30)/h, 0.0)

np.savez(OUT/"clawpack_2to1_clean.npz", X=X, Y=Y, h=h, hu=hu, hv=hv, ur=ur)
summary = {
    "solver": "Clawpack 5.14 PyClaw classic 2D, HLLE + MC",
    "g": g, "h_in": 2.0, "h_out": 1.0, "R0": 0.5,
    "domain": [xmin, xmax], "mx": mx, "my": my, "tfinal": tfinal,
    "cfl_desired": cfl,
    "h_min": float(h.min()), "h_max": float(h.max()),
    "symmetry_x": float(np.max(np.abs(h-h[:, ::-1]))),
    "symmetry_y": float(np.max(np.abs(h-h[::-1, :]))),
}
(OUT/"clawpack_2to1_clean.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
