# JOB 56 Part B1 figure, redrawn from job56_data/holo_b1_stats.npz (written by job56_holo_b1.py).  MPLBACKEND=Agg python job56_holo_fig.py
import os
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
d = np.load("job56_data/holo_b1_stats.npz"); FC45 = d["FC45"]; BAND = d["BAND"]; YR_S = 365.25*86400.0
COL = {"handbuilt": "#2a78d6", "holodeck_raw": "#eb6834", "holodeck_ulcut": "#1baf7a"}
LAB = {"handbuilt": "hand-built natural skies (seeds 5100-5139)", "holodeck_raw": "holodeck, all sources", "holodeck_ulcut": "holodeck, sources above CW limit removed"}
LS = {"handbuilt": "-", "holodeck_raw": "-", "holodeck_ulcut": "--"}
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8)); x = FC45[BAND]*1e9
for ax, key, yl in zip(axes, ("hc", "s1", "n10"), ("characteristic strain per 45-yr bin", "share of bin power held by the loudest binary",
                                                   "binaries per bin above 10% of the bin power")):
    for nm in COL:
        a = d[f"{nm}__{key}"][:, BAND]; p = np.percentile(a, [50, 16, 84], axis=0)
        if key == "n10": p[0] = a.mean(0)
        if nm != "holodeck_ulcut": ax.fill_between(x, p[1], p[2], color=COL[nm], alpha=0.18, lw=0)
        ax.plot(x, p[0], color=COL[nm], lw=2, ls=LS[nm], label=LAB[nm])
    ax.set_xscale("log"); ax.set_xlabel("frequency [nHz]"); ax.set_ylabel(yl); ax.grid(alpha=0.25, lw=0.5)
    ax.xaxis.set_major_locator(FixedLocator([2, 3, 5, 10, 20, 30])); ax.xaxis.set_major_formatter(FixedFormatter(["2", "3", "5", "10", "20", "30"]))
    ax.xaxis.set_minor_locator(NullLocator())
    for s in ("top", "right"): ax.spines[s].set_visible(False)
axes[0].set_yscale("log"); axes[1].set_yscale("log")
axes[0].plot(x, 2.4e-15*(FC45[BAND]*YR_S)**(-2.0/3.0), color="#333333", ls="--", lw=1.3, label=r"NANOGrav 15 yr: $2.4\times10^{-15}\,(f\,{\rm yr})^{-2/3}$")
axes[0].plot(x, 6.4e-15*(FC45[BAND]*YR_S)**(-2.0/3.0), color="#888888", ls=":", lw=1.3, label=r"hand-built target: $6.4\times10^{-15}\,(f\,{\rm yr})^{-2/3}$")
axes[0].legend(fontsize=8, frameon=False, loc="lower left")
axes[0].set_title("median and 16-84% of 40 skies", fontsize=10); axes[1].set_title("median and 16-84% of 40 skies", fontsize=10)
axes[2].set_title("mean (line) and 16-84% (band) of 40 skies", fontsize=10)
fig.suptitle("Unrescaled holodeck (Phenom+Uniform at the hand-built parameter values) beside the hand-built population; 45 yr, Earth terms only", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig("job56_fig_holodeck_vs_handbuilt.png", dpi=150)
