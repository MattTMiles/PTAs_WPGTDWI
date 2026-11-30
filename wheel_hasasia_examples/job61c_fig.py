# ================= JOB 61c -- the array-size figure (two plots) from job61b_fisher.py =================
#   python job61c_fig.py   ->  PAPER_figures/paper_v2/fig_array_sizes_fraction.{png,pdf}, fig_array_sizes_collapse.{png,pdf}
#                              (image copies in $HOME/pulsar_dist_paper_plots/)
# Idealised arms only, "fixed" estimator (each binary's phase and amplitude unknown, other pulsars' distances fixed).
# R per realisation = median over pulsars of (information / conditional information); lines: median over realisations, bands: 16-84%.
import os, shutil
import numpy as np
import matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/"); D = WD+"job61_data/fisher/"
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper_v2/"); COPY = os.path.join(os.path.expanduser("~"), "pulsar_dist_paper_plots")
INK, SOFT, LIGHT = "#20262e", "#5c6670", "#d5dade"
TEAL5 = ["#55c2ab", "#1fa68d", "#0f8672", "#0b6456", "#083f37"]   # 34, 68, 135, 270, 540 pulsars
mpl.rcParams.update({
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 8,
    "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 8.5, "axes.edgecolor": SOFT, "axes.labelcolor": INK,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "xtick.color": SOFT, "ytick.color": SOFT, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "text.color": INK, "legend.frameon": False, "legend.fontsize": 7.2,
    "lines.linewidth": 1.4, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round",
    "pdf.fonttype": 42, "figure.facecolor": "white", "axes.facecolor": "white",
})
NS = (34, 68, 135, 270, 540)


def cross(x, y, lv=0.5):
    for i in range(len(x)-1):
        if y[i] >= lv > y[i+1]:
            t = (y[i]-lv)/(y[i]-y[i+1]); return float(np.exp(np.log(x[i])+t*np.log(x[i+1]/x[i])))
    return np.nan


def save(fig, name):
    os.makedirs(COPY, exist_ok=True)
    fig.savefig(PF+name+".png", dpi=300); fig.savefig(PF+name+".pdf"); plt.close(fig)
    for e in (".png", ".pdf"): shutil.copy(PF+name+e, COPY)


S = {}
for n in NS:
    z = np.load(D+f"b_n{n}.npz"); R = z["R_marg"]; g = z["grid"]; S[n] = dict(g=g, med=np.median(R, 0), lo=np.percentile(R, 16, 0), hi=np.percentile(R, 84, 0), nreal=len(R)); S[n]["knee"] = cross(g, S[n]["med"])
    print(f"{n:4d} pulsars: {len(R)} realisations, knee {S[n]['knee']:.1f} binaries = {S[n]['knee']/n:.3f} per pulsar")


def panel(name, per_psr):
    fig, ax = plt.subplots(figsize=(3.4, 2.0)); fig.subplots_adjust(left=0.165, right=0.855, bottom=0.2, top=0.965)
    ax.axhline(0.5, color=LIGHT, lw=0.6, zorder=0)
    for n, col in zip(NS, TEAL5):
        s = S[n]; x = s["g"]/n if per_psr else s["g"]; ax.fill_between(x, s["lo"], s["hi"], color=col, alpha=0.15, lw=0); ax.plot(x, s["med"], color=col, label=f"{n} pulsars")
    if not per_psr:
        for n, col in zip(NS, TEAL5): ax.plot([S[n]["knee"]], [0.5], "o", ms=4.6, mfc=col, mec="white", mew=0.8, zorder=5)
        ax.set_xlim(1, 5000); ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(["1", "10", "100", "1000"]); ax.set_xlabel(r"$N_{\mathrm{b}}$"); ax.legend(loc="lower left", handlelength=1.6, labelspacing=0.25, borderaxespad=0.3)
    ax.set_xscale("log")
    if per_psr: ax.set_xlim(0.01, 12); ax.set_xticks([0.01, 0.1, 1, 10]); ax.set_xticklabels(["0.01", "0.1", "1", "10"]); ax.set_xlabel(r"$N_{\mathrm{b}}/N_{\mathrm{psr}}$")
    else: ax.set_xlim(1, 5000); ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(["1", "10", "100", "1000"])
    ax.set_ylim(0, 1.04); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"]); ax.set_ylabel(r"$R$"); save(fig, name)


panel("fig_array_sizes_fraction", False); panel("fig_array_sizes_collapse", True)
# largest difference in R between any two arrays at the same number of binaries per pulsar (median curves, interpolated in log x on the common range)
lo = max(S[n]["g"][0]/n for n in NS); hi = min(S[n]["g"][-1]/n for n in NS); x = np.geomspace(lo, hi, 2000); Y = np.array([np.interp(np.log(x), np.log(S[n]["g"]/n), S[n]["med"]) for n in NS])
sp = Y.max(0)-Y.min(0); k = int(np.argmax(sp)); a, b = int(np.argmax(Y[:, k])), int(np.argmin(Y[:, k]))
print(f"largest difference in R between two arrays at the same number of binaries per pulsar: {sp[k]:.4f}, at {x[k]:.3f} binaries per pulsar, between {NS[a]} pulsars (R = {Y[a, k]:.4f}) and {NS[b]} pulsars (R = {Y[b, k]:.4f}); compared over {lo:.4f} to {hi:.3f} binaries per pulsar")
for i in range(len(NS)-1):
    d = np.abs(Y[i+1]-Y[i]); print(f"   {NS[i]} against {NS[i+1]} pulsars: largest difference {d.max():.4f} at {x[int(np.argmax(d))]:.3f} per pulsar")
print("wrote paper_v2/fig_array_sizes_fraction.png/.pdf, fig_array_sizes_collapse.png/.pdf; copies in", COPY)
