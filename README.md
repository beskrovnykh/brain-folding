# brain-folding

Numerical experiments on the volumetric growth of an elastic body, written in FreeFem++ (2019).
The motivation is brain development: cortical tissue grows, builds up stress and deforms.
The code studies a simplified 2D version of that process with the finite element method.

Related theory: A. V. Beskrovnykh, *Global solvability of the regularized problem of growing hyperelastic materials*,
Journal of Applied and Industrial Mathematics, 2017, 11(3), 312-324, [doi:10.1134/S1990478917030024](https://doi.org/10.1134/S1990478917030024)
(Russian version: Sibirskii Zhurnal Industrial'noi Matematiki, 2017, 20(3), 11-23).

## Model

- The domain is the unit disk. A quarter of the boundary (`Gamma1`) is fixed, the rest (`Gamma2`) is loaded by pressure `p`.
- `u = (u1, u2)` is the position of material particles, found from an elasticity problem in weak form (P2 elements, direct solver).
- `w` is the growth factor (P1). It scales both the stiffness and the boundary load, and is updated by the exact
  step for frozen `u`: `w(t+dt) = w(t) * exp(-dt * mu * |grad u|^2)` (the 2019 code used the explicit Euler step).
- The mesh is adapted to `w` from step 1 on, and the deformed material is drawn on a moving mesh.
  `eps` scales the displacement so that the moving mesh never folds over.

## Files

| File | What it does |
|---|---|
| `freefem/01-linear-elastic.edp` | Warm-up: a single linear elastic problem for three pressures. Shows how the area changes and how to scale the displacement when the deformed mesh would fold. |
| `freefem/02-material-evolution.edp` | The main model: growth in time. Plots stress and growth factor on the deformed body, writes `time-area`, `time-w_min`, `time-w_max`, `time-u_norm`, `time-w_norm` as `.dat` files. All parameters come from the command line. |
| `python/freefem.py` | Runner: calls FreeFem++ with parameters, sweeps one parameter over a list of values, converts `.ps` to `.pdf`, merges frames and plots the `.dat` series on one chart per quantity. |
| `freefem/03-regularized-growth.edp` | 2D analogue with the second-gradient regularization of the paper (see below). |
| `python/02-material-evolution-tests.py` | Convergence and sensitivity checks: number of time steps `tt`, mesh size `nn`, end time `T`, L2 norms, and the behaviour near the singularity. |

## Parameters of `02-material-evolution.edp`

| Flag | Meaning | Default |
|---|---|---|
| `-p` | pressure on the boundary | 0.76 |
| `-mu` | elastic material factor | 1.0 |
| `-w0` | initial growth factor | 1.0 |
| `-T` | end time | 0.81 |
| `-nn` | boundary points (mesh size) | 15 |
| `-tt` | number of time steps | 10 |
| `-eps` | displacement scale for drawing | 0.1 |
| `-pn` | how many frames to save as `.ps` | 0 |
| `-o`, `-pf` | output subfolder and file postfix | none |

## Run

Requirements: FreeFem++, Python 3 with `numpy`, `matplotlib`, `PyPDF2`, and `ps2pdf` (Ghostscript).

```sh
cd freefem
freefem++ -f 02-material-evolution.edp -p 0.76 -T 0.6 -nn 20 -tt 40
```

Parameter sweeps and convergence checks:

```sh
cd python
python 02-material-evolution-tests.py   # edit __main__ to pick a check
```

Results go to `output/<name>/` (`dat/`, `ps/`, `pdf/`).

## Fixes to the 2019 code (December 2026)

Numerical problems found when the code was rerun, fixed in new commits (the 2019 history is kept):

- `adaptmesh` ran at the first step, where `w` is constant, and collapsed any mesh to about 40 vertices.
  So the 2019 mesh-size (`nn`) checks compared the same coarse mesh. Now the mesh is not adapted at step 0.
- The explicit step `w - dt*mu*|grad u|^2*w` went negative where the stress is large. Now the step uses the exact
  solution on the step, `w*exp(-dt*mu*|grad u|^2)`, and `w` is stored in P1, so interpolation to an adapted mesh
  cannot push it below zero.
- GMRES stopped converging once `w` went negative and the problem lost coercivity; a direct solver is now used.
- `python/freefem.py` called FreeFem++ and `ps2pdf` with `shell=True` and an argument list, which on Linux/macOS
  runs only the first word. Fixed.

## Results

Computed with FreeFem++ 4.17 (Docker image `freefem/freefem:v4.17-docker`) using
`freefem/03-regularized-growth.edp` on **fixed meshes** (`nn` = 20, 40, 80, `tt` = 50, `T` = 1).
Mesh adaptation is left out on purpose: in the 2019 setup it keeps refining towards the singular points
and the outcome then depends on the number of adaptations rather than on the model.

The script is a **2D scalar analogue** motivated by the paper, not the paper's model. It adds the paper's
second-gradient term `eps*|Lap u|^2/2` (Falk model, surface effects) and can use the paper's boundary conditions.
It differs from the paper in the energy (here `mu*w*|grad u|^2/2`; the paper has `(det K)^-1 W(Du K)` with a growth
tensor `K`), in dimension (2D vs 3D), in the growth law (here `G = -mu|grad u|^2`, unbounded, against assumption (e)),
and in the loads (a pressure on part of the boundary in the 2019 setup). The theorem does not apply to it directly.

The fourth-order equation `eps*Lap^2 u - div(mu*w*grad u) = 0` is solved with the Ciarlet-Raviart mixed method
(`z = Lap u` is an extra unknown, P2/P2). The time step is the explicit step of the paper's scheme (6).
Two setups (`-bc`):
- `mixed`: the 2019 setup. A quarter of the boundary is clamped (`u = x`, `du/dn = n`), the rest is free and loaded
  by the pressure `p*w`; for `eps > 0` the free edge also gets `Lap u = 0` (the natural condition of the energy).
- `clamped`: the paper's boundary conditions on the whole boundary, `u = g`, `du/dn = dg/dn`,
  with `g = x*(1 + 0.2*bump)` pushing the boundary out near the top right. At `eps = 0` only `u = g` is kept.

![mesh study](results/fixed/mesh-study.png)

| Setup | eps | Breakdown time (growth factor hits zero) for nn = 20 / 40 / 80 |
|---|---|---|
| 2019 | 0 | 0.80 / 0.60 / 0.38: earlier on finer meshes, no limit |
| 2019 | 0.01 | none / 0.92 / none, and min w ≈ 2e-5 at t = 1 on nn = 80: mesh-dependent |
| paper | 0 | 0.41 / 0.39 / 0.38: converges, a real breakdown |
| paper | 0.01 | none; min w at t = 1: 0.0295 / 0.0300 / 0.0301 |

Breakdown = the explicit step of scheme (6) gives `w <= 0`, i.e. `dt*max|grad u|^2 >= 1` at some node;
times are linear zero crossings.

- **2019 setup.** At the two points where the clamped and the loaded parts of the boundary meet, `|grad u|` is
  unbounded (for `eps = 0` it behaves like `r^(-1/2)`), so the growth factor of the continuous problem vanishes
  there at once. Discrete breakdown times only reflect how finely the mesh resolves these points.
  The regularization delays the breakdown on a given mesh but does not remove the mesh dependence.
- **Paper setup, eps = 0.** The stress localizes where the boundary is pushed out (low `w` makes `|grad u|`
  larger, which lowers `w` faster) and the growth factor reaches zero at t ≈ 0.4 on every mesh (nn = 20, 40, 80).
- **Paper setup, eps > 0.** No breakdown up to T = 1 for eps = 0.001, 0.01, 0.1; max stress stays at 1.77-2.23.
  As `w` decreases the `eps|Lap u|^2` term takes over, `u` stays smooth, and `w` decays exponentially
  (still towards zero, about `exp(-3.4 t)` for eps = 0.01), even with the unbounded growth law.

![snapshots](results/fixed/snapshots.png)

Convergence for the paper setup, eps = 0.01, nn = 40 (observed): min w at t = 1 is 0.0262, 0.0300, 0.0319, 0.0329
for `tt` = 25, 50, 100, 200. The differences halve with the time step: first order, as expected for an explicit step.

![time step and eps](results/fixed/time-and-eps.png)

The earlier pictures in `results/snapshots.png` and `results/convergence.png` show the original 2019 code
(adaptive mesh, explicit step, before the fixes above; script `results/growth-export.edp`): stress at the junctions, and a breakdown after a nearly fixed
number of steps, caused by the adaptation.

### Reproduce

```sh
./results/fixed/run.sh          # all runs above, writes results/fixed/logs and data-*
python3 results/fixed/plot.py   # pictures
```

## Motivation and next steps

The mixed setup (part of the boundary attached, part free) was meant as a model of growth localizing near the
attachment, as a possible link to cortical folding (idea of P. I. Plotnikov). Folds as such need a different model: a thin cortex growing
faster than the core, a growth tensor and nonlinear elasticity, where folds appear as a loss of stability.
A smaller next step is a well-posed version of the mixed setup: a smooth transition between the attached and free
boundary instead of a jump, and a bounded growth law as in the paper.
