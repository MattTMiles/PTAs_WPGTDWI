"""JOB 57 housekeeping, task 2: deliverable CSV + overlay figure from job57_data/hk_hasasia_variants.npz (made by job57_hk_hasasia.py).
Usage: python job57_hk_hasasia_fig.py <variant key delivered as the new curve>"""
import os, sys, csv
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
OUT = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); NK = (0, 10, 20, 40, 80, 116)
NEW = sys.argv[1]
for f in ("job57_sensitivity_hasasia.csv", "job57_sensitivity_hasasia.png", "job57_sensitivity_hasasia_fig.csv"):
    assert not os.path.exists(OUT+f), f"refusing to overwrite {f}"
Z = np.load("job57_data/hk_hasasia_variants.npz")
old = list(csv.DictReader(open("talk_data/sensitivity_hasasia.csv")))
fo = np.array([float(r["frequency_nHz"]) for r in old if int(r["n_known"]) == 0])
OLD = {n: np.array([float(r["strain_at_snr3"]) for r in old if int(r["n_known"]) == n]) for n in (0, 116)}
fn = Z[NEW+"__f"]*1e9
with open(OUT+"job57_sensitivity_hasasia.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["frequency_nHz", "n_known", "strain_at_snr3"])
    for n in NK: w.writerows([[f"{f:.5f}", n, f"{h:.5e}"] for f, h in zip(fn, Z[f"{NEW}__n{n}"])])
LIN = "cov_1overT_linear__eval_1overT_linear"; fl = Z[LIN+"__f"]*1e9
S = np.load("job56_data/sky100_sources.npz"); f2, h2 = S["f"]*1e9, S["h"]
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
fig, a = plt.subplots(figsize=(7.2, 5.2))
C0, C1 = "#1f5fa8", "#c8102e"
keep = (f2 >= 0.7) & (f2 <= 100) & (h2 > 0.1*np.interp(f2, fn, Z[f"{NEW}__n116"]))
a.plot(f2[keep], h2[keep], ".", color="0.6", ms=3, zorder=1, label="binaries of sky 100 (above 0.1 of the lower curve)")
a.plot(fo, OLD[0], "--", color=C0, lw=1.3, label="Job 56 grid (starts at 2 nHz), no distances known")
a.plot(fo, OLD[116], "--", color=C1, lw=1.3, label="Job 56 grid (starts at 2 nHz), all 116 known")
a.plot(fn, Z[f"{NEW}__n0"], "-", color=C0, lw=2, label="grid from 1/T, no distances known")
a.plot(fn, Z[f"{NEW}__n116"], "-", color=C1, lw=2, label="grid from 1/T, all 116 known")
a.plot(fl, Z[LIN+"__n0"], "o", color=C0, ms=3, mfc="none", mew=0.8, label="grid of multiples of 1/T")
a.plot(fl, Z[LIN+"__n116"], "o", color=C1, ms=3, mfc="none", mew=0.8)
a.axvline(1e9/(45*365.25*86400), color="gray", ls=":", lw=1); a.axvline(2.0, color="gray", ls=":", lw=1)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(0.6, 110)
lo = min(Z[f"{NEW}__n116"].min(), OLD[116].min()); a.set_ylim(lo/3, max(Z[f"{NEW}__n0"].max(), OLD[0].max())*2)
a.set_xlabel("gravitational-wave frequency [nHz]"); a.set_ylabel("strain amplitude detectable at S/N = 3")
a.grid(alpha=0.25, which="both"); a.legend(fontsize=8, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2)
fig.savefig(OUT+"job57_sensitivity_hasasia.png", dpi=200, bbox_inches="tight")
with open(OUT+"job57_sensitivity_hasasia_fig.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["series", "frequency_nHz", "n_known", "strain"])
    for n in (0, 116):
        w.writerows([["job56_grid_from_2nHz", f"{f:.5f}", n, f"{h:.5e}"] for f, h in zip(fo, OLD[n])])
        w.writerows([["job57_grid_from_1overT", f"{f:.5f}", n, f"{h:.5e}"] for f, h in zip(fn, Z[f"{NEW}__n{n}"])])
        w.writerows([["job57_grid_multiples_of_1overT", f"{f:.5f}", n, f"{h:.5e}"] for f, h in zip(fl, Z[f"{LIN}__n{n}"])])
    w.writerows([["sky100_binary", f"{f:.5f}", "", f"{h:.5e}"] for f, h in zip(f2[keep], h2[keep])])
    w.writerows([["vertical_line", f"{x:.5f}", "", ""] for x in (1e9/(45*365.25*86400), 2.0)])
print("delivered variant:", NEW, "; wrote job57_sensitivity_hasasia.csv/.png and job57_sensitivity_hasasia_fig.csv;", int(keep.sum()), "binaries plotted")
