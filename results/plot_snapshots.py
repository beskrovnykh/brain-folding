"""Draw the deformed body with stress and growth factor from results/data/step-*.txt."""
import sys, glob, os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

here = os.path.dirname(os.path.abspath(__file__))
steps = [int(s) for s in sys.argv[1:]] or [0, 2, 4]


def load(ts):
    path = sorted(glob.glob(os.path.join(here, "data", "step-*.txt")))[ts]
    with open(path) as f:
        nv, nt, t = f.readline().split()
        nv, nt, t = int(nv), int(nt), float(t)
        v = np.loadtxt(f, max_rows=nv)
        tri = np.loadtxt(f, max_rows=nt, dtype=int)
    return t, mtri.Triangulation(v[:, 0], v[:, 1], tri), v[:, 2], v[:, 3]


fig, ax = plt.subplots(2, len(steps), figsize=(3.4 * len(steps), 6.4))
for j, ts in enumerate(steps):
    t, T, stress, w = load(ts)
    for i, (val, name, cmap) in enumerate([(stress, "stress |grad u|", "magma"),
                                           (w, "growth factor w", "viridis")]):
        a = ax[i, j]
        c = a.tripcolor(T, val, shading="gouraud", cmap=cmap,
                         vmin=np.percentile(val, 2), vmax=np.percentile(val, 98))
        a.triplot(T, lw=0.15, color="k", alpha=0.25)
        a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
        a.set_xlim(-1.25, 1.25); a.set_ylim(-1.25, 1.25)
        a.plot([1, 0], [0, 1], "o", ms=5, mfc="none", mec="red")  # junctions of fixed and loaded boundary
        a.set_title(f"{name}, t = {t:.2f}", fontsize=9)
        fig.colorbar(c, ax=a, shrink=0.75)
fig.suptitle("Growing disk: fixed quarter of the boundary (top right), pressure on the rest; red circles: where the two boundary parts meet", fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(here, "snapshots.png"), dpi=150)
print("saved")
