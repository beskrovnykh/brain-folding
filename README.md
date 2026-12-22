# Growth localization in a growing elastic body: a numerical study

A. V. Beskrovnykh

## Abstract

We study a two-dimensional model of volumetric growth in which the growth factor decreases where the elastic
stress is high. In the setup with a partly attached boundary, the stress is unbounded at the points where the
attached and free parts of the boundary meet, and the growth factor vanishes there; numerical results do not
converge under mesh refinement. With the boundary conditions and the second-gradient regularization used in
[1], the solution stays bounded up to the final time and converges in the time step and the mesh size, even with an
unbounded growth law. Without the regularization the same setup breaks down at a finite time, independently of
the mesh.

## 1. Motivation

Growing biological tissue builds up stress, and the stress feeds back on growth. The setup with part of the boundary
attached and part free was meant as a model of growth localizing near the attachment, as a possible link to cortical
folding (idea of P. I. Plotnikov). The theory of [1] proves global existence for a regularized version of the growth
problem. Here we compare the two setups numerically.

## 2. Model

The body is the unit disk. `u = (u1, u2)` is the position of material particles, `w > 0` the growth factor.
Quasi-static equilibrium with the stored energy

`E(u) = ∫ eps*|Lap u|^2/2 + mu*w*|grad u|^2/2 dx`

gives `eps*Lap^2 u - div(mu*w*grad u) = 0`. The growth factor evolves by

`dw/dt = -mu*|grad u|^2*w`, `w(0) = 1`.

The term `eps*|Lap u|^2/2` is the second-gradient (Falk) regularization of [1], which accounts for surface effects.
For `eps = 0` the equilibrium is the second-order problem.

Two boundary setups:

- **Attached + free.** A quarter of the boundary (`0 ≤ θ ≤ π/2`) is clamped: `u = x`, `du/dn = n`.
  The rest is free and loaded by the pressure `p*w`, with `Lap u = 0` for `eps > 0`.
- **Clamped, as in [1].** `u = g`, `du/dn = dg/dn` on the whole boundary, with `g = x*(1 + 0.2*bump)`
  pushing the boundary out near `θ = π/4`. For `eps = 0` only `u = g` is kept.

This is a 2D scalar analogue motivated by [1], not the model of [1]: there the energy is `(det K)^-1 W(Du K)` with a
growth tensor `K` in 3D, and the growth law is bounded (assumption (e)). The growth law used here,
`G = -mu*|grad u|^2`, is unbounded. The theorem of [1] does not apply directly.

Parameters: `mu = 1`, `p = 0.76`, `T = 1`.

## 3. Numerical method

- Finite elements on fixed meshes with `nn` = 20, 40, 80 boundary points per arc (376, 1382, 5351 vertices).
- The fourth-order problem is solved with the Ciarlet-Raviart mixed method: `z = Lap u` is an extra unknown,
  `u` and `z` are P2. Direct sparse solver.
- Time stepping follows the semi-discrete scheme of [1]: on each step the equilibrium is solved with `w` frozen,
  then `w` is updated by the explicit step `w - dt*mu*|grad u|^2*w`, with `tt` = 50 steps unless stated.
- **Breakdown** means that this step gives `w ≤ 0` at some node, i.e. `dt*max|grad u|^2 ≥ 1`.
  Breakdown times are linear zero crossings.

Code: FreeFem++ 4.17 (`freefem/03-regularized-growth.edp`).

## 4. Results

### 4.1 Mesh dependence

![mesh study](results/fixed/mesh-study.png)

| Setup | eps | Breakdown time for nn = 20 / 40 / 80 |
|---|---|---|
| attached + free | 0 | 0.80 / 0.60 / 0.38 |
| attached + free | 0.01 | none / 0.92 / none (min w ≈ 2e-5 at t = 1 for nn = 80) |
| clamped | 0 | 0.41 / 0.39 / 0.38 |
| clamped | 0.01 | none; min w at t = 1: 0.0295 / 0.0300 / 0.0301 |

**Attached + free.** Where a clamped arc meets a free arc on a smooth boundary, the solution of the second-order
problem has the standard singularity `|grad u| ~ r^(-1/2)`. The growth factor of the continuous problem therefore
vanishes at these two points at once, and the discrete breakdown time only reflects how finely the mesh resolves
them: it decreases under refinement and has no limit. The regularization delays the breakdown on a given mesh but
the results remain mesh-dependent.

**Clamped, eps = 0.** The stress localizes where the boundary is pushed out: low `w` makes `|grad u|` larger,
which lowers `w` faster. The growth factor reaches zero at t ≈ 0.4 on all three meshes, so this is a property of the
model, not of the discretization.

**Clamped, eps > 0.** No breakdown up to `T = 1` for `eps` = 0.001, 0.01, 0.1; the maximum stress stays between
1.77 and 2.23. As `w` decreases, the term `eps*|Lap u|^2` dominates, `u` stays smooth, and `w` decays exponentially
(about `exp(-3.4 t)` for `eps = 0.01`), even though the growth law is unbounded.

![snapshots](results/fixed/snapshots.png)

### 4.2 Time step and regularization parameter

![time step and eps](results/fixed/time-and-eps.png)

Clamped setup, `eps = 0.01`, `nn = 40`: min w at t = 1 is 0.0262, 0.0300, 0.0319, 0.0329 for `tt` = 25, 50, 100, 200.
The differences halve with the time step, so the observed order is one, as expected for an explicit step.

## 5. Conclusions

1. With a partly attached boundary the growth problem is singular at the attachment edges: the computed growth
   factor collapses there and the results do not converge. The second-gradient term alone does not fix this.
2. With the boundary conditions of [1] and `eps > 0` the computation is stable and convergent up to the final time,
   even for an unbounded growth law. Without the regularization the same problem breaks down at a finite time.
3. Next steps: a well-posed version of the attached setup (a smooth transition between attached and free boundary
   instead of a jump, and a bounded growth law), and, for folding itself, a two-layer model with a growth tensor and
   nonlinear elasticity, where folds appear as a loss of stability.

## References

[1] A. V. Beskrovnykh. Global solvability of the regularized problem of the volumetric growth of hyperelastic
materials. *Sib. Zh. Ind. Mat.*, 2017, 20(3), 11-23. English: *J. Appl. Ind. Math.*, 2017, 11(3), 312-324.
[doi:10.1134/S1990478917030024](https://doi.org/10.1134/S1990478917030024)

## Appendix: code and reproduction

| File | Content |
|---|---|
| `freefem/03-regularized-growth.edp` | The model of sections 2-3. Flags: `-bc mixed\|clamped`, `-ep`, `-nn`, `-tt`, `-T`, `-p`, `-mu`, `-adapt`, `-x <dir>` (export). |
| `results/fixed/run.sh` | All runs of section 4 (writes `results/fixed/logs`, `data-*`). |
| `results/fixed/plot.py` | Figures of section 4. |
| `freefem/01-linear-elastic.edp`, `freefem/02-material-evolution.edp`, `python/` | Earlier code (2019): linear elastic warm-up, the second-order growth model with mesh adaptation and plotting, and a Python runner for parameter sweeps. |

```sh
./results/fixed/run.sh          # needs Docker and freefem/freefem:v4.17-docker
python3 results/fixed/plot.py
```
