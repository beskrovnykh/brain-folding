"""Pictures for the regularized model (freefem/03-regularized-growth.edp) from logs/ and data-*/."""
import os, re, glob, sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

here = os.path.dirname(os.path.abspath(__file__))


def series(name):
    """Return times, min w after each step (at t + dt), max stress per step, breakdown flag."""
    t, w, s, brk, times = [0.0], [1.0], [], False, []
    for line in open(os.path.join(here, "logs", name + ".log"), errors="ignore"):
        if m := re.match(r"Solve process: t = ([-\d.e]+), ts", line):
            times.append(float(m.group(1)))
        elif m := re.match(r"Max stress = ([-\d.e+]+)", line):
            s.append(float(m.group(1)))
        elif m := re.match(r"Growth factor, w_min = ([-\d.e+]+)", line):
            w.append(float(m.group(1)))
        elif line.startswith("Breakdown"):
            brk = True
    dt = (times[1] - times[0]) if len(times) > 1 else 0.05
    t = [0.0] + [x + dt for x in times[:len(w) - 1]]
    return t, w, times[:len(s)], s, brk


def plot_family(ax, names, labels, title):
    for n, lab in zip(names, labels):
        t, w, ts, s, brk = series(n)
        tw = [(a, b) for a, b in zip(t, w) if b > 0]
        line, = ax[0].plot([p[0] for p in tw], [p[1] for p in tw], marker="o", ms=2.5, label=lab)
        if brk:
            ax[0].plot(t[len(tw)], 0, "x", color=line.get_color(), ms=9, mew=2)
        ax[1].semilogy(ts, s, marker="o", ms=2.5, color=line.get_color(), label=lab)
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].set_title(title + ": min growth factor", fontsize=9)
    ax[1].set_title(title + ": max stress |grad u|", fontsize=9)
    for a in ax:
        a.set_xlabel("t"); a.legend(fontsize=7)


eps = ["0", "0.001", "0.01", "0.1"]
fig, ax = plt.subplots(2, 2, figsize=(10, 7))
plot_family(ax[:, 0], [f"mixed-ep-{e}" for e in eps], [f"eps = {e}" for e in eps],
            "Setup of 2019 (clamped quarter + pressure)")
plot_family(ax[:, 1], [f"clamped-ep-{e}" for e in eps], [f"eps = {e}" for e in eps],
            "Setup of the paper (whole boundary clamped)")
fig.suptitle("Second-gradient regularization, unbounded growth law. x = growth factor reached zero", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(here, "eps-sweep.png"), dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for a, key, vals, lab in [(ax[0], "tt", ["10", "20", "40", "80"], "time steps tt (nn = 20)"),
                          (ax[1], "nn", ["10", "20", "40"], "mesh size nn (tt = 20)")]:
    for v in vals:
        t, w, *_ = series(f"clamped-{key}-{v}")
        a.plot(t, w, marker="o", ms=2, label=f"{key} = {v}")
    a.set_title("Paper setup, eps = 0.01: min growth factor, " + lab, fontsize=9)
    a.set_xlabel("t"); a.legend(fontsize=8)
ax[0].set_ylabel("min w")
fig.tight_layout(); fig.savefig(os.path.join(here, "convergence.png"), dpi=150); plt.close(fig)


def load(folder, ts):
    path = sorted(glob.glob(os.path.join(here, folder, "step-*.txt")))[ts]
    with open(path) as f:
        nv, nt, t = f.readline().split()
        v = np.loadtxt(f, max_rows=int(nv)); tri = np.loadtxt(f, max_rows=int(nt), dtype=int)
    return float(t), mtri.Triangulation(v[:, 0], v[:, 1], tri), v[:, 2], v[:, 3]


rows = [("data-clamped-ep0", "eps = 0", [0, 4, 8]), ("data-clamped-ep0.01", "eps = 0.01", [0, 8, 19])]
fig, ax = plt.subplots(2, 3, figsize=(10.5, 6.6))
for i, (folder, lab, steps) in enumerate(rows):
    for j, ts in enumerate(steps):
        t, T, st, w = load(folder, ts)
        a = ax[i, j]
        c = a.tripcolor(T, st, shading="gouraud", cmap="magma", vmin=0.8, vmax=3.0)
        a.triplot(T, lw=0.12, color="k", alpha=0.25)
        a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
        a.set_title(f"{lab}, t = {t:.2f}, max stress {st.max():.2f}", fontsize=8.5)
fig.colorbar(c, ax=ax, shrink=0.8, label="stress |grad u| (colour capped at 3)")
fig.suptitle("Paper setup: boundary pushed out near the top right. Top: no regularization, bottom: eps = 0.01", fontsize=10)
fig.savefig(os.path.join(here, "snapshots.png"), dpi=150); plt.close(fig)
print("saved")
