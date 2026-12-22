"""Plot min of the growth factor over time from FreeFem++ logs in results/logs/."""
import os, re, glob
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))


def series(path):
    t, w, cur = [0.0], [1.0], None
    times = []
    for line in open(path, errors="ignore"):
        m = re.match(r"Solve process: t = ([-\d.e]+), ts = (\d+)", line)
        if m:
            times.append(float(m.group(1)))
        m = re.match(r"Growth factor, w_min = ([-\d.e+]+)", line)
        if m and len(times) >= 1:
            dt = times[1] - times[0] if len(times) > 1 else None
            w.append(float(m.group(1)))
            t.append(times[-1])
    # w after step k belongs to time t_{k+1}
    if len(times) > 1:
        dt = times[1] - times[0]
        t = [0.0] + [x + dt for x in t[1:]]
    return t, w


fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for a, key, label in [(ax[0], "tt", "time steps tt (nn = 20)"), (ax[1], "nn", "mesh size nn (tt = 20)")]:
    files = sorted(glob.glob(os.path.join(here, "logs", key + "-*.log")),
                   key=lambda p: int(re.findall(r"(\d+)\.log", p)[0]))
    for f in files:
        n = re.findall(r"(\d+)\.log", f)[0]
        t, w = series(f)
        pts = [(x, y) for x, y in zip(t, w) if y > -0.5]
        a.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", ms=3, label=f"{key} = {n}")
    a.axhline(0, color="k", lw=0.8)
    a.set_title("min growth factor vs time, " + label, fontsize=9)
    a.set_xlabel("t")
    a.legend(fontsize=8)
ax[0].set_ylabel("min w")
fig.tight_layout()
fig.savefig(os.path.join(here, "convergence.png"), dpi=150)
print("saved")
