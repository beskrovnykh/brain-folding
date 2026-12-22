# Figures for the incompressible growth experiment (run from this folder).
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

def snap(path):
    with open(path) as f:
        nv, nt = map(int, f.readline().split())
        v = np.array([list(map(float, f.readline().split())) for _ in range(nv)])
        t = np.array([list(map(int, f.readline().split())) for _ in range(nt)])
    return v, t

def full(v, t):
    # mirror the quarter disk to the whole disk
    X, U, W, T = [], [], [], []
    for k, (sx, sy) in enumerate([(1, 1), (-1, 1), (-1, -1), (1, -1)]):
        U.append(np.c_[sx*v[:, 2], sy*v[:, 3]]); W.append(v[:, 4]); T.append(t + k*len(v))
    return np.vstack(U), np.concatenate(W), np.vstack(T)

def outline(ax, v, t, **kw):
    # boundary = arc nodes (|ref| ~ 1) mirrored
    r = np.hypot(v[:, 0], v[:, 1]); idx = np.where(r > 1 - 1e-9)[0]
    th = np.arctan2(v[idx, 1], v[idx, 0]); idx = idx[np.argsort(th)]
    q = np.c_[v[idx, 2], v[idx, 3]]
    pts = np.vstack([q, q[::-1]*[-1, 1], q*[-1, -1], q[::-1]*[1, -1], q[:1]])
    ax.plot(pts[:, 0], pts[:, 1], **kw)

s0, sl, sf = (snap(f"data/snap-{n}.dat") for n in ("t0", "loaded", "final"))
fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
ax = axs[0]
ax.plot(np.cos(np.linspace(0, 2*np.pi, 200)), np.sin(np.linspace(0, 2*np.pi, 200)), color="0.6", lw=1.5, ls="--", label="unloaded disk")
outline(ax, *s0, color="0.4", lw=1, label="t = 0, elastic response to pressure")
outline(ax, *sl, color="C3", lw=2, label="t = 1, under pressure")
outline(ax, *sf, color="C0", lw=2, label="t = 4, pressure removed")
ax.set_aspect("equal"); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), fontsize=8, ncol=2); ax.set_title("Shape (whole disk, mirrored)")
vmin = min(sl[0][:, 4].min(), sf[0][:, 4].min()); vmax = max(sl[0][:, 4].max(), sf[0][:, 4].max())
for ax, (v, t), title in ((axs[1], sl, "Growth factor w, t = 1"), (axs[2], sf, "Growth factor w, t = 4")):
    U, W, T = full(v, t)
    tc = ax.tripcolor(mtri.Triangulation(U[:, 0], U[:, 1], T), W, shading="gouraud", vmin=vmin, vmax=vmax, cmap="viridis")
    ax.plot(np.cos(np.linspace(0, 2*np.pi, 200)), np.sin(np.linspace(0, 2*np.pi, 200)), color="0.6", lw=1, ls="--")
    ax.set_aspect("equal"); ax.set_title(title)
fig.colorbar(tc, ax=axs[1:], shrink=0.85)
for ax in axs: ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.1)
fig.savefig("shapes.png", dpi=130, bbox_inches="tight")

h = np.loadtxt("data/history.dat"); hi = np.loadtxt("data-iso/history.dat")
fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
for ax in axs: ax.axvspan(0, 1, color="0.92", label="pressure on")
axs[0].plot(h[:, 0], h[:, 2], "C3", label="Rx (along strong pressure)")
axs[0].plot(h[:, 0], h[:, 3], "C0", label="Ry")
axs[0].plot(hi[:, 0], hi[:, 2], "k--", lw=1, label="uniform pressure (control)")
axs[0].set_title("Semi-axes"); axs[0].legend(fontsize=8)
axs[1].plot(h[:, 0], h[:, 4], "C2", label="cos 2θ load"); axs[1].plot(hi[:, 0], hi[:, 4], "k--", lw=1, label="uniform")
axs[1].set_title("Area / π"); axs[1].legend(fontsize=8)
axs[2].semilogy(h[:, 0], h[:, 7], "C1", label="max |1 + p|")
axs[2].semilogy(h[:, 0], h[:, 8], "C4", label="conformality defect (floor = mesh)")
axs[2].set_title("Distance from rest state"); axs[2].legend(fontsize=8)
for ax in axs: ax.set_xlabel("t")
fig.savefig("history.png", dpi=130, bbox_inches="tight")
print("ok")
