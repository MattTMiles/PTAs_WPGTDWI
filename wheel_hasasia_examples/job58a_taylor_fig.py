"""JOB 58a Part E figure: Fisher sky area against pulsar-distance precision (Taylor arXiv:2603.10120 anchor case).
Reads job58a_data/taylor_area_vs_sigmaL.csv and taylor_summary.csv (written by job58a_taylor_fisher.py);
writes PAPER_figures/job58a_taylor_anchor.{png,pdf} and job58a_taylor_anchor.csv (exactly the plotted points)."""
import os, csv, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "job58a_data")
FIG = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures")
INK, INK2 = "#191919", "#666666"
COL = {"ring20_50deg": "#257de0", "ring20_10deg": "#f47230", "ring10_50deg": "#00b894"}
LAB = {"ring20_50deg": "20 pulsars, 50 deg ring", "ring20_10deg": "20 pulsars, 10 deg ring", "ring10_50deg": "10 pulsars, 50 deg ring"}
rows = [r for r in csv.DictReader(open(os.path.join(OUT, "taylor_area_vs_sigmaL.csv"))) if r["azimuths"] == "even" and r["snr10_definition"] == "total"]
summ = {r["name"]: r for r in csv.DictReader(open(os.path.join(OUT, "taylor_summary.csv"))) if r["geom"] == "even" and r["snr_kind"] == "total"}
fig, ax = plt.subplots(figsize=(7.2, 5.0))
out = []
for name in COL:
    for mode, ls in (("linked", "-"), ("decoupled", "--")):
        rr = [r for r in rows if r["config"] == name and r["mode"] == mode]
        x = np.array([float(r["sigmaL_over_lambda"]) for r in rr]); y = np.array([float(r["area_taylor_deg2"]) for r in rr])
        ax.loglog(x, y, ls, color=COL[name], lw=2, label=f"{LAB[name]}, phase-{mode}")
        out += [[name, mode, a, b, b * np.log(10)] for a, b in zip(x, y)]
    s = summ[name]
    ax.plot([1.3e-3], [float(s["eq64"])], marker="<", ms=8, color=COL[name], mec="white", mew=1, ls="none")
    ax.plot([7e3], [float(s["eq53_earth"])], marker=">", ms=8, color=COL[name], mec="white", mew=1, ls="none")
    ax.plot([7e3], [float(s["eq53_tot"])], marker=">", ms=8, mfc="white", mec=COL[name], mew=1.5, ls="none")
    ax.axvline(float(s["lam_over_1mcos"]), color=COL[name], lw=0.8, ls=":", alpha=0.8)
    out += [[name, "eq64_marker", 1.3e-3, float(s["eq64"]), float(s["eq64"]) * np.log(10)],
            [name, "eq53_earthSNR_marker", 7e3, float(s["eq53_earth"]), float(s["eq53_earth"]) * np.log(10)],
            [name, "eq53_totalSNR_marker", 7e3, float(s["eq53_tot"]), float(s["eq53_tot"]) * np.log(10)],
            [name, "vline_lambda_over_1_minus_cos_xi", float(s["lam_over_1mcos"]), np.nan, np.nan]]
ax.plot([], [], marker="<", color=INK2, ls="none", label="Eq. 64 floor (distances known)")
ax.plot([], [], marker=">", color=INK2, ls="none", label="Eq. 53 with Earth-term SNR (filled), total SNR (open)")
ax.plot([], [], color=INK2, lw=0.8, ls=":", label=r"$\sigma_L=\lambda/(1-\cos\xi)$")
ax.set_xlabel(r"pulsar distance uncertainty $\sigma_L/\lambda_{\rm GW}$   ($\lambda_{\rm GW}=0.97$ pc)", color=INK)
ax.set_ylabel(r"sky area $2\pi\sqrt{\det C^{\rm sky}}$  [deg$^2$]   (90% area = 2.30 x this)", color=INK)
ax.set_title("Fisher sky area, ring of pulsars at 1 kpc, 10 nHz, total SNR 10", color=INK, fontsize=11)
ax.set_xlim(1e4, 1e-3); ax.grid(True, which="major", color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.tick_params(colors=INK2); ax.legend(fontsize=7.5, frameon=False, loc="lower left", labelcolor=INK)
fig.tight_layout()
for ext in ("png", "pdf"): fig.savefig(os.path.join(FIG, f"job58a_taylor_anchor.{ext}"), dpi=200)
with open(os.path.join(FIG, "job58a_taylor_anchor.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["config", "series", "sigmaL_over_lambda", "area_taylor_deg2", "area_90pct_deg2"]); w.writerows(out)
