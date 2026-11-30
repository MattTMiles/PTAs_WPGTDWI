"""JOB 48c -- the information figure (two plots) and its table, from job48_data/job48c_results.npz (job48c_run.py).
    python job48c_plot.py   ->  paper_v2/fig_information_fisher.{png,pdf}, fig_information_fraction.{png,pdf}, fig_information.csv
                                 (image copies in $HOME/pulsar_dist_paper_plots/)"""
import os, csv, shutil, subprocess
import numpy as np
import matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
OUT = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); PF = OUT+"paper_v2/"
COPY = os.path.join(os.path.expanduser("~"), "pulsar_dist_paper_plots")
INK, SOFT, LIGHT = "#20262e", "#5c6670", "#d5dade"
BLUE = "#257de0"
WARM5 = ["#f79b70", "#f47230", "#d1501a", "#a13a12", "#63230b"]   # 8, 4, 2, 1 bins, single frequency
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
z = np.load(OUT+"job48_data/job48c_results.npz"); g = z["grid"]; NPSR = int(z["n_psr"]); KPC2 = 1e-6          # kpc^-2 -> pc^-2
ARMS = [("B8", "Marginal, 8 frequency bins"), ("B4", "Marginal, 4 frequency bins"), ("B2", "Marginal, 2 frequency bins"), ("B1", "Marginal, 1 frequency bin"), ("SF", "Marginal, single frequency")]
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=OUT).decode().strip(); rng = np.random.default_rng(4803)
q = lambda x: (np.median(x, 0), np.percentile(x, 16, 0), np.percentile(x, 84, 0))


def cross(x, y, lv=0.5):
    for i in range(len(x)-1):
        if y[i] >= lv > y[i+1]:
            t = (y[i]-lv)/(y[i]-y[i+1]); return float(np.exp(np.log(x[i])+t*np.log(x[i+1]/x[i])))
    return np.nan


def save(fig, name):
    os.makedirs(COPY, exist_ok=True)
    fig.savefig(PF+name+".png", dpi=300); fig.savefig(PF+name+".pdf"); plt.close(fig)
    for e in (".png", ".pdf"): shutil.copy(PF+name+e, COPY)


S = {}; print(f"{NPSR} pulsars, {z['B8_R'].shape[0]} realisations\nKNEES: number of binaries at which the across-realisation median of R crosses 0.5 (linear in log N); 16-84% from 1000 bootstrap resamplings of the realisations")
for k, lab in ARMS:
    R = z[k+"_R"]; kn = cross(g, np.median(R, 0)); bs = np.array([cross(g, np.median(R[rng.integers(0, len(R), len(R))], 0)) for _ in range(1000)])
    S[k] = dict(cond=q(z[k+"_cond"]*KPC2), marg=q(z[k+"_marg"]*KPC2), R=q(R), knee=(kn, float(np.percentile(bs, 16)), float(np.percentile(bs, 84))), nok=z[k+"_nok"])
    zero = g[np.median(R, 0) == 0]
    print(f"  {k}: knee {kn:6.1f} [{S[k]['knee'][1]:.1f}, {S[k]['knee'][2]:.1f}]; factorisation fails first at N = {S[k]['nok'].min()} (median {int(np.median(S[k]['nok']))})"+(f"; median R is zero from N = {zero[0]}" if len(zero) else ""))

# ---- plot 1: Fisher information ----
fig, ax = plt.subplots(figsize=(3.4, 2.9)); fig.subplots_adjust(left=0.165, right=0.855, bottom=0.135, top=0.975)
c = S["B8"]["cond"]; ax.fill_between(g, c[1], c[2], color=BLUE, alpha=0.15, lw=0); ax.plot(g, c[0], color=BLUE, label="Conditional")
for (k, lab), col in zip(ARMS, WARM5):
    m = S[k]["marg"]; pos = lambda y: np.where(y > 0, y, np.nan)                       # zeros (past the breakdown) are not drawn on the log axis
    ax.fill_between(g, np.where(m[1] > 0, m[1], 1e-300), np.where(m[2] > 0, m[2], 1e-300), where=m[2] > 0, color=col, alpha=0.15, lw=0); ax.plot(g, pos(m[0]), color=col, label=lab)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1, 1000); ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(["1", "10", "100", "1000"])
ylo = 10**np.floor(np.log10(c[0][0]))/10; yhi = 10**(np.ceil(np.log10(c[0][-1]))+1); ax.set_ylim(ylo, yhi)
ax.set_xlabel(r"$N_{\mathrm{b}}$"); ax.set_ylabel(r"Fisher information (pc$^{-2}$)")
sec = ax.secondary_yaxis("right", functions=(lambda I: 1/np.sqrt(np.maximum(I, 1e-300)), lambda s: 1/np.maximum(s, 1e-300)**2)); sec.set_ylabel("Pulsar distance precision (pc)")
sec.spines["right"].set_visible(True); sec.spines["right"].set_linewidth(0.6); sec.spines["right"].set_edgecolor(SOFT)
ax.legend(loc="upper left", handlelength=1.6, labelspacing=0.3, borderaxespad=0.3)
save(fig, "fig_information_fisher"); print(f"fisher plot: y from {ylo:.3g} to {yhi:.3g} pc^-2")

# ---- plot 2: surviving fraction ----
fig, ax = plt.subplots(figsize=(3.4, 2.0)); fig.subplots_adjust(left=0.165, right=0.855, bottom=0.2, top=0.965)
ax.axhline(0.5, color=LIGHT, lw=0.6, zorder=0)
for (k, lab), col in zip(ARMS, WARM5):
    r = S[k]["R"]; ax.fill_between(g, r[1], r[2], color=col, alpha=0.15, lw=0); ax.plot(g, r[0], color=col)
for (k, lab), col in zip(ARMS, WARM5): ax.plot([S[k]["knee"][0]], [0.5], "o", ms=4.6, mfc=col, mec="white", mew=0.8, zorder=5)
ax.set_xscale("log"); ax.set_xlim(1, 1000); ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(["1", "10", "100", "1000"]); ax.set_ylim(0, 1.04); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"])
ax.set_xlabel(r"$N_{\mathrm{b}}$"); ax.set_ylabel(r"$R$")
save(fig, "fig_information_fraction")

with open(PF+"fig_information.csv", "w", newline="") as fh:
    fh.write(f"# HEAD {HEAD}; made by job48c_plot.py from job48c_run.py; {NPSR} pulsars, 15 yr weekly, 100 ns, equal strain, 3-20 nHz, {z['B8_R'].shape[0]} realisations; information in pc^-2; per realisation the median over pulsars, then the median and 16th/84th percentile over realisations; R = marginal / conditional for each pulsar, then the same medians; marginal: each binary's phase and amplitude unknown, other pulsars' distances fixed; zero past the point where the factorisation fails; knee = N_b at which the median R crosses 0.5 (linear in log N_b), 16-84% from a bootstrap over realisations; the figure's Conditional line is the 8-bin arm\n")
    w = csv.writer(fh); w.writerow(["arm", "label", "n_binaries"]+[f"{a}_{b}" for a in ("conditional_info", "marginal_info", "R") for b in ("median", "p16", "p84")]+["knee", "knee_p16", "knee_p84"])
    for k, lab in ARMS:
        for i, N in enumerate(g): w.writerow([k, lab.replace("Marginal, ", ""), int(N)]+[f"{S[k][a][b][i]:.6g}" for a in ("cond", "marg", "R") for b in range(3)]+[f"{v:.1f}" for v in S[k]["knee"]])
print("wrote paper_v2/fig_information_fisher.png/.pdf, fig_information_fraction.png/.pdf, fig_information.csv; copies in", COPY)
