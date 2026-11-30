"""JOB 58b Part E figure: Fisher sky area of one CW source against the common factor on the real array's distance
uncertainties, without and with the unmodelled sky, phases linked to the distances and phases free; likelihood 90% areas
(divided by ln 10 to sit on Taylor's area definition) where available.
Reads job58b_data/taylor_fisher_f10.npz (job58b_taylor_fisher.py) and taylor_like_src*_b*.npz (job58b_taylor_like.py).
Writes PAPER_figures/job58b_E_fisher_area.{png,pdf,csv}; the CSV holds exactly the plotted points."""
import os, csv, glob, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "job58b_data"); FIG = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures")
INK, INK2 = "#191919", "#666666"
KEY = "T45_mc3e+09"
d = np.load(os.path.join(OUT, "taylor_fisher_f10.npz")); fact = d["fact"]; A = d[KEY + "_A"]; sig_med = float(np.median(d["sig_pc"]))
sel = fact <= 1.0001e3
SER = [("no sky, phases linked to distances", 0, 0, "#257de0", "-"), ("sky in, same source (SNR 10 -> 3), linked", 1, 0, "#f47230", "-"),
       ("sky in, source raised to SNR 10, linked", 2, 0, "#00b894", "-"), ("no sky, pulsar-term phases free", 0, 1, "#257de0", "--"),
       ("sky in, same source, phases free", 1, 1, "#f47230", "--")]
fig, ax = plt.subplots(figsize=(7.4, 6.6)); rows = []
for lab, j, m, col, ls in SER:
    a = A[:, j, m, :-2][:, sel]; md = np.median(a, 0); lo = a.min(0); hi = a.max(0)
    ax.fill_between(fact[sel], lo, hi, color=col, alpha=0.10 if ls == "-" else 0.05, lw=0)
    ax.loglog(fact[sel], md, ls, color=col, lw=2, label=lab)
    rows += [[lab, "fisher_taylor_area", k, k * sig_med, x, y, z, A.shape[0]] for k, x, y, z in zip(fact[sel], md, lo, hi)]
    if m == 0:
        fl = np.median(A[:, j, m, -1]); ax.plot([1.25e-6], [fl], marker="<", ms=7, color=col, mec="white", mew=1, ls="none", clip_on=False)
        rows.append([lab, "fisher_floor_distances_known", 0.0, 0.0, fl, A[:, j, m, -1].min(), A[:, j, m, -1].max(), A.shape[0]])
        pl = np.median(A[:, j, m, -2]); rows.append([lab, "fisher_plateau_no_distance_prior", np.inf, np.inf, pl, A[:, j, m, -2].min(), A[:, j, m, -2].max(), A.shape[0]])
# likelihood points (prefer the finest grid per source and factor)
for sky, col, lab in ((False, "#257de0", "likelihood 90% area / 2.30, no sky (other source parameters fixed)"), (True, "#00b894", "likelihood 90% area / 2.30, sky in, SNR 10 (same)")):
    pts = {}
    for fn in sorted(glob.glob(os.path.join(OUT, "taylor_like_src*.npz"))):
        if ("_sky_" in fn) != sky: continue
        L = np.load(fn); b = float(os.path.basename(fn).split("_b")[1][:5]); isrc = int(os.path.basename(fn).split("src")[1].split("_")[0])
        for k, n in zip(L["kfac"], L["nph"]):
            jj = list(L["nd"]).index(n); key = (isrc, float(k))
            if key not in pts or pts[key][0] < b: pts[key] = (b, float(L["A90"][jj]) / np.log(10))
    ks = sorted({k for _, k in pts}, reverse=True)
    if not ks: continue
    md = [np.median([v[1] for (i, k), v in pts.items() if k == kk]) for kk in ks]
    lo = [np.min([v[1] for (i, k), v in pts.items() if k == kk]) for kk in ks]; hi = [np.max([v[1] for (i, k), v in pts.items() if k == kk]) for kk in ks]
    nn = [sum(1 for (i, k) in pts if k == kk) for kk in ks]
    ax.errorbar(ks, md, yerr=[np.array(md) - lo, np.array(hi) - md], fmt="o" if not sky else "s", ms=6, color=col, mec="white", mew=1, lw=1, capsize=2, label=lab, zorder=5)
    rows += [[lab, "likelihood_A90_over_ln10", k, k * sig_med, x, y, z, n] for k, x, y, z, n in zip(ks, md, lo, hi, nn)]
ax.plot([], [], marker="<", color=INK2, ls="none", label="Fisher floor, distances exactly known")
ax.set_xlim(1e3, 1e-6); ax.set_ylim(5e-6, 5e3)
ax.set_xlabel(r"common factor on the distance uncertainties $\sigma_d$ of the real array", color=INK)
ax.set_ylabel(r"sky area $2\pi\sin\theta\sqrt{\det C^{\rm sky}}$  [deg$^2$]   (90% area = 2.30 x this)", color=INK)
ax.set_title("135-pulsar array, one source at 10 nHz, array SNR 10, 45 yr: median and range over sources", color=INK, fontsize=9.5, pad=10)
sec = ax.secondary_xaxis("top", functions=(lambda k: k * sig_med, lambda s: s / sig_med)); sec.set_xlabel(r"median $\sigma_L$ [pc]   ($\lambda_{\rm GW}=0.97$ pc)", color=INK); sec.tick_params(colors=INK2)
ax.grid(True, which="major", color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
for s_ in ("right",): ax.spines[s_].set_visible(False)
ax.tick_params(colors=INK2); fig.legend(*ax.get_legend_handles_labels(), fontsize=7.4, frameon=False, loc="lower center", ncol=2, labelcolor=INK)
fig.tight_layout(rect=(0, 0.14, 1, 1))
for ext in ("png", "pdf"): fig.savefig(os.path.join(FIG, f"job58b_E_fisher_area.{ext}"), dpi=200)
with open(os.path.join(FIG, "job58b_E_fisher_area.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["series", "quantity", "common_factor", "median_sigmaL_pc", "area_median_deg2", "area_min_deg2", "area_max_deg2", "n_sources"]); w.writerows(rows)
print("wrote", len(rows), "rows")
