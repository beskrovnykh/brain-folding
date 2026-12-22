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

## Results

Recomputed in December 2026 with FreeFem++ 4.17 (official Docker image `freefem/freefem:v4.17-docker`).
The 2019 model code is unchanged; `results/growth-export.edp` is a copy of `02-material-evolution.edp`
with one extra function that writes the deformed mesh, stress and growth factor at every step,
so the pictures can be drawn with matplotlib.

### Where the body grows and where it breaks down

![snapshots](results/snapshots.png)

`nn = 20`, `tt = 20`, `T = 0.2`. Stress concentrates at the two points where the fixed part of the boundary
meets the loaded part (red circles). The growth factor falls fastest there, and the adaptive mesh
keeps refining towards these points.

### Convergence check

![convergence](results/convergence.png)

The minimum of the growth factor reaches zero after roughly the same *number of steps*, not at the same *time*:
about t = 0.19 for `tt = 5`, 0.11 for `tt = 10`, 0.055 for `tt = 20`, 0.033 for `tt = 40`, 0.016 for `tt = 80`.
Refining the mesh (`nn` from 10 to 40) does not change the picture.
After that `w` turns negative, the elasticity problem degenerates and GMRES stops converging.

So the discrete scheme does not converge in time. The likely reason is the stress singularity at the boundary
junctions: each mesh adaptation resolves the singular point better, the computed `|grad u|` there grows,
and the explicit step drives `w` below zero sooner. (The July 2019 history also has a failing convergence
test, but that one was caused by a mesh reset inside the test and was fixed.) A model without such
singular behaviour needs a regularized formulation, which is the subject of the paper above.

### Reproduce

```sh
docker run --rm -v "$PWD":/work -w /work/freefem freefem/freefem:v4.17-docker \
  bash -lc 'mkdir -p ../output/x/dat ../output/x/ps ../results/data &&
            FreeFem++ -nw -f ../results/growth-export.edp -o x -nn 20 -tt 20 -T 0.2'
python3 results/plot_snapshots.py 0 2 4

# sweeps: write logs to results/logs/tt-<N>.log and nn-<N>.log, then
python3 results/plot_convergence.py
```

`results/data/` and `results/logs/` hold the raw output used for the pictures.

## Regularized model (from the paper)

The paper above proves global existence for a *regularized* problem. Compared with the 2019 code it has
three differences: a second-gradient term `eps*|Lap u|^2/2` in the stored energy (Falk model, surface effects),
the same type of boundary condition on the whole boundary (`u = g`, `du/dn = dg/dn`), and a bounded growth law.
`freefem/03-regularized-growth.edp` adds the first two. The growth law is left unbounded on purpose,
to see what the regularization alone does.

The equilibrium becomes fourth order, `eps*Lap^2 u - div(mu*w*grad u) = f`. It is solved with the
Ciarlet-Raviart mixed method: `z = Lap u` is an extra unknown, both `u` and `z` are P2.
With `-ep 0` the script reproduces `02-material-evolution.edp` (breakdown at the same step).

Two setups (`-bc`):
- `mixed`: as in 2019, a clamped quarter of the boundary and pressure on the rest;
- `clamped`: as in the paper, the whole boundary is clamped and pushed out near the top right
  (`g = x*(1 + 0.2*bump)`).

### Results

![eps sweep](results/regularized/eps-sweep.png)

| Setup | eps | Outcome |
|---|---|---|
| mixed (2019) | 0, 0.001, 0.01, 0.1 | breaks down after 6-9 steps, max stress 13-23 |
| clamped (paper) | 0 | breaks down at t ≈ 0.45, max stress grows to 10.9 |
| clamped (paper) | 0.001, 0.01, 0.1 | stable up to T = 1, max stress stays ≈ 1.9, growth factor stays positive |

- The second-gradient term alone does not save the mixed setup: the two points where the clamped and the loaded
  parts of the boundary meet keep producing a stress peak.
- With the boundary conditions of the paper the same term removes the blow-up, even with the unbounded growth law.
  Without it (`eps = 0`) the stress concentrates where the boundary is pushed out and the growth factor hits zero:

![snapshots](results/regularized/snapshots.png)

### Convergence (paper setup, eps = 0.01)

![convergence](results/regularized/convergence.png)

Final min growth factor at t = 1: 0.0165, 0.0249, 0.0294, 0.0317 for `tt` = 10, 20, 40, 80.
The differences halve with the time step, so the scheme converges with first order, as expected for an explicit step.
Mesh refinement: 0.0250, 0.0249, 0.0247 for `nn` = 10, 20, 40.

Next step: the bounded growth law from the paper.

### Reproduce

```sh
docker run --rm -v "$PWD":/work -w /work/freefem freefem/freefem:v4.17-docker \
  bash -lc 'FreeFem++ -nw -f 03-regularized-growth.edp -bc clamped -ep 0.01 -T 1 -tt 20 -nn 20'
python3 results/regularized/plot.py   # reads results/regularized/logs and data-*
```
