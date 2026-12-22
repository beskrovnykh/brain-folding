"""Pictures for the fixed-mesh study (results/fixed/run.sh)."""
import os, re, glob
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

here = os.path.dirname(os.path.abspath(__file__))


def series(name):
    """Times, min w after each step (placed at t + dt), step times, max stress, breakdown flag."""
    w, s, times, brk = [1.0], [], [], False
    for line in open(os.path.join(here, "logs", name + ".log"), errors="ignore"):
        if m := re.match(r"Solve process: t = ([-\d.e]+), ts", line):
            times.append(float(m.group(1)))
        elif m := re.match(r"Max stress = ([-\d.e+]+)", line):
            s.append(float(m.group(1)))
        elif m := re.match(r"Growth factor, w_min = ([-\d.e+]+)", line):
            w.append(float(m.group(1)))
        elif line.startswith("Breakdown"):
            brk = True
    dt = times[1] - times[0]
    t = [0.0] + [x + dt for x in times[:len(w) - 1]]
    return t, w, times[:len(s)], s, brk


def breakdown_time(name):
    t, w, _, _, brk = series(name)
    if not brk:
        return None
    k = next(i for i, v in enumerate(w) if v <= 0)
    return t[k - 1] + (t[k] - t[k - 1]) * w[k - 1] / (w[k - 1] - w[k])  # linear zero crossing


setups = [("mixed", "2019 setup (clamped quarter + pressure)"), ("clamped", "paper setup (whole boundary clamped)")]
for what, fname in [("w", "mesh-study.png"), ("s", "mesh-study-stress.png")]:
    fig, ax = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    for i, (bc, title) in enumerate(setups):
        for j, ep in enumerate(["0", "0.01"]):
            a = ax[i, j]
            for nn in ["20", "40", "80"]:
                t, w, ts, s, brk = series(f"{bc}-ep-{ep}-nn-{nn}")
                if what == "w":
                    pts = [(x, y) for x, y in zip(t, w) if y > 0]
                    ln, = a.plot(*zip(*pts), lw=1.5, label=f"nn = {nn}")
                    if brk:
                        a.plot(breakdown_time(f"{bc}-ep-{ep}-nn-{nn}"), 0, "x", color=ln.get_color(), ms=9, mew=2)
                else:
                    a.semilogy(ts, s, lw=1.5, label=f"nn = {nn}")
            if what == "w":
                a.axhline(0, color="k", lw=0.8)
            a.set_title(f"{title}, eps = {ep}", fontsize=9)
            a.legend(fontsize=8)
            if i == 1:
                a.set_xlabel("t")
        ax[i, 0].set_ylabel("min growth factor" if what == "w" else "max stress |grad u|")
    fig.suptitle("Fixed meshes, tt = 50. " + ("x = growth factor reached zero" if what == "w" else "maximum of |grad u|"), fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(here, fname), dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for tt in ["25", "50", "100", "200"]:
    name = "clamped-ep-0.01-nn-40" + ("" if tt == "50" else f"-tt-{tt}")
    t, w, *_ = series(name)
    ax[0].plot(t, w, lw=1.3, label=f"tt = {tt}")
ax[0].set_title("Paper setup, eps = 0.01, nn = 40: time step", fontsize=9)
for ep in ["0", "0.001", "0.01", "0.1"]:
    name = f"clamped-ep-{ep}-nn-40"
    t, w, _, _, brk = series(name)
    pts = [(x, y) for x, y in zip(t, w) if y > 0]
    ln, = ax[1].plot(*zip(*pts), lw=1.3, label=f"eps = {ep}")
    if brk:
        ax[1].plot(breakdown_time(name), 0, "x", color=ln.get_color(), ms=9, mew=2)
ax[1].set_title("Paper setup, nn = 40, tt = 50: regularization eps", fontsize=9)
for a in ax:
    a.axhline(0, color="k", lw=0.8); a.set_xlabel("t"); a.legend(fontsize=8)
ax[0].set_ylabel("min growth factor")
fig.tight_layout(); fig.savefig(os.path.join(here, "time-and-eps.png"), dpi=150); plt.close(fig)


def load(folder, ts):
    files = sorted(glob.glob(os.path.join(here, folder, "step-*.txt")))
    path = files[min(ts, len(files) - 1)]
    with open(path) as f:
        nv, nt, t = f.readline().split()
        v = np.loadtxt(f, max_rows=int(nv)); tri = np.loadtxt(f, max_rows=int(nt), dtype=int)
    return float(t), mtri.Triangulation(v[:, 0], v[:, 1], tri), v[:, 2], v[:, 3]


rows = [("data-mixed-ep0", "2019 setup, eps = 0"), ("data-clamped-ep0", "paper setup, eps = 0"),
        ("data-clamped-ep0.01", "paper setup, eps = 0.01")]
fig, ax = plt.subplots(3, 3, figsize=(10, 10))
for i, (folder, lab) in enumerate(rows):
    n = len(glob.glob(os.path.join(here, folder, "step-*.txt")))
    for j, ts in enumerate([0, n // 2, n - 1]):
        t, T, st, w = load(folder, ts)
        a = ax[i, j]
        c = a.tripcolor(T, st, shading="gouraud", cmap="magma", vmin=0.8, vmax=3.0)
        a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([])
        if folder.startswith("data-mixed"):
            a.plot([1, 0], [0, 1], "o", ms=6, mfc="none", mec="cyan")
        a.set_title(f"{lab}\nt = {t:.2f}, max stress {st.max():.2f}", fontsize=8)
fig.colorbar(c, ax=ax, shrink=0.6, label="stress |grad u| (colour capped at 3)")
fig.suptitle("Stress on the deformed body, nn = 40, fixed mesh (last frame = last step before breakdown or t = 0.98)", fontsize=10)
fig.savefig(os.path.join(here, "snapshots.png"), dpi=150); plt.close(fig)
print("saved")
