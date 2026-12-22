# brain-folding

Numerical experiments on the volumetric growth of an elastic body, written in FreeFem++ (2019).
The motivation is brain development: cortical tissue grows, builds up stress and deforms.
The code studies a simplified 2D version of that process with the finite element method.

Related theory: A. V. Beskrovnykh, *Global solvability of the regularized problem of growing hyperelastic materials*,
Journal of Applied and Industrial Mathematics, 2017, 11(3), 312-324, [doi:10.1134/S1990478917030024](https://doi.org/10.1134/S1990478917030024)
(Russian version: Sibirskii Zhurnal Industrial'noi Matematiki, 2017, 20(3), 11-23).

## Model

- The domain is the unit disk. A quarter of the boundary (`Gamma1`) is fixed, the rest (`Gamma2`) is loaded by pressure `p`.
- `u = (u1, u2)` is the position of material particles, found from an elasticity problem in weak form (P2 elements, GMRES).
- `w` is the growth factor. It scales both the stiffness and the boundary load,
  and evolves in time by an explicit Euler step: `w(t+dt) = w(t) - dt * mu * |grad u|^2 * w(t)`.
- On every time step the mesh is adapted to `w`, and the deformed material is drawn on a moving mesh.
  `eps` scales the displacement so that the moving mesh never folds over.

## Files

| File | What it does |
|---|---|
| `freefem/01-linear-elastic.edp` | Warm-up: a single linear elastic problem for three pressures. Shows how the area changes and how to scale the displacement when the deformed mesh would fold. |
| `freefem/02-material-evolution.edp` | The main model: growth in time. Plots stress and growth factor on the deformed body, writes `time-area`, `time-w_min`, `time-w_max`, `time-u_norm`, `time-w_norm` as `.dat` files. All parameters come from the command line. |
| `python/freefem.py` | Runner: calls FreeFem++ with parameters, sweeps one parameter over a list of values, converts `.ps` to `.pdf`, merges frames and plots the `.dat` series on one chart per quantity. |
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

## Convergence

The checks in `02-material-evolution-tests.py` refine the time step and the mesh and compare
area, growth factor and L2 norms of the solution. While writing them I found that a convergence
test failed because the mesh was reset between runs; the fix is in the history (July 2019).
