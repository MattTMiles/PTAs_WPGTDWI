"""JOB 57 housekeeping, task 1: regenerate the Job 46 Part A Fisher figures from the June npz.
Plotting code copied from PAPER_figures/job46_partA_figure.py (output names changed, CSVs added).
Reads CW_transition/prong2_results.npz (25 June, commit f0e7827); no sweep is rerun."""
import os
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import csv, hashlib, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
NPZ = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/CW_transition/prong2_results.npz")
d = np.load(NPZ, allow_pickle=True)
print("npz sha1", hashlib.sha1(open(NPZ, "rb").read()).hexdigest(), "; matplotlib", matplotlib.__version__)
n = d["ps_n"]; Nstar = float(d["N_star"]); knee = float(d["knee_N"]); npsr = int(d["ps_n_psr"]); nsky = int(d["ps_n_seeds"])
assert np.array_equal(d["ps_n"], d["tot_n"])
BLUE, RED = "#1f5fa8", "#c8102e"
OUT = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/")
for f in ("job57_fisher_fixed_per_source_strain", "job57_fisher_fixed_total_power", "job57_fisher_surviving_fraction"):
    for e in (".png", ".csv"): assert not os.path.exists(OUT+f+e), f"refusing to overwrite {f+e}"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "legend.frameon": False})
XL = f"number of CW sources on the sky, N  (array fixed at N_psr = {npsr})"
def verticals(a):
    a.axvline(Nstar, color="gray", ls=":", lw=1.3, label="one source per frequency bin, N = TΔf")
    a.axvline(knee, color=RED, ls=":", lw=1.3, label=f"N_knee = {knee/(npsr*Nstar):.2f} N_psr TΔf")
def info_plot(pfx, fname):
    fig, a = plt.subplots(figsize=(6.4, 5.2))
    c, cl, ch = d[pfx+"_cond"], d[pfx+"_cond_lo"], d[pfx+"_cond_hi"]
    m, ml, mh = d[pfx+"_marg"], d[pfx+"_marg_lo"], d[pfx+"_marg_hi"]
    a.fill_between(n, cl, ch, color=BLUE, alpha=0.2, lw=0)
    a.plot(n, c, "o-", color=BLUE, lw=2, ms=4.5, label="conditional information")
    a.fill_between(n, ml, mh, color=RED, alpha=0.2, lw=0)
    a.plot(n, m, "s--", color=RED, lw=2, ms=4.5, label="marginal information")
    verticals(a)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(XL)
    a.set_ylabel("distance information per pulsar, $I_{LL} = 1/\\sigma_L^2$  [kpc$^{-2}$]")
    sec = a.secondary_yaxis("right", functions=(lambda I: 1e3/np.sqrt(I), lambda s: (1e3/s)**2))
    sec.set_ylabel("distance precision $\\sigma_L$  [pc]")
    a.grid(alpha=0.25, which="both")
    a.legend(fontsize=8.5, loc="lower right" if pfx == "ps" else "lower left")
    fig.savefig(OUT+fname+".png", dpi=200, bbox_inches="tight"); plt.close(fig)
    with open(OUT+fname+".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([f"# source: CW_transition/prong2_results.npz keys {pfx}_n, {pfx}_cond(_lo/_hi), {pfx}_marg(_lo/_hi); bands 16-84% over {nsky} skies; "
                    f"vertical lines N_star = {Nstar!r}, knee_N = {knee!r}; N_psr = {npsr}"])
        w.writerow(["N_sources", "cond_info_kpc-2", "cond_lo16", "cond_hi84", "marg_info_kpc-2", "marg_lo16", "marg_hi84"])
        for r in zip(n, c, cl, ch, m, ml, mh): w.writerow([int(r[0])] + [repr(float(x)) for x in r[1:]])
    print("saved", fname)
info_plot("ps", "job57_fisher_fixed_per_source_strain")
info_plot("tot", "job57_fisher_fixed_total_power")
fig, a = plt.subplots(figsize=(6.4, 5.2))
r_ps = d["ps_marg"]/d["ps_cond"]; r_tot = d["tot_marg"]/d["tot_cond"]
a.plot(n, r_ps, "o-", color=BLUE, lw=2, ms=5, label="fixed per-source strain")
a.plot(n, r_tot, "s--", color="#7a3fa0", lw=1.6, ms=6, mfc="none", label="fixed total power")
a.axhline(0.5, color="k", lw=0.8, alpha=0.5)
verticals(a)
a.set_xscale("log"); a.set_ylim(0, 1.05); a.set_xlabel(XL)
a.set_ylabel("surviving fraction of distance information,  $I_{\\rm marg}/I_{\\rm cond}$")
a.grid(alpha=0.25, which="both"); a.legend(fontsize=9, loc="lower left")
a.text(0.03, 0.55, "the two normalisations coincide:\nthe surviving fraction depends only on\nhow many sources share the band,\nnot on their loudness", transform=a.transAxes, fontsize=8.5, va="bottom")
fig.savefig(OUT+"job57_fisher_surviving_fraction.png", dpi=200, bbox_inches="tight"); plt.close(fig)
with open(OUT+"job57_fisher_surviving_fraction.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow([f"# source: CW_transition/prong2_results.npz ps_marg/ps_cond and tot_marg/tot_cond; vertical lines N_star = {Nstar!r}, knee_N = {knee!r}; horizontal line 0.5"])
    w.writerow(["N_sources", "surviving_fraction_fixed_per_source_strain", "surviving_fraction_fixed_total_power"])
    for r in zip(n, r_ps, r_tot): w.writerow([int(r[0]), repr(float(r[1])), repr(float(r[2]))])
print("saved surviving")
print(f"N grid {n.tolist()}\nN_star {Nstar:.4f} knee_N {knee:.2f} knee/(N_psr N_star) {knee/(npsr*Nstar):.3f} n_skies {nsky}")
print("max |ps ratio - tot ratio| =", float(np.max(np.abs(r_ps-r_tot))))
for i in range(len(n)): print(f"  N={int(n[i]):5d} ps cond {d['ps_cond'][i]:.4e} marg {d['ps_marg'][i]:.4e} ratio {r_ps[i]:.3f} | tot cond {d['tot_cond'][i]:.4e} marg {d['tot_marg'][i]:.4e} ratio {r_tot[i]:.3f}")
# ---- comparison with the Job 46 originals: same arrays by construction; pixel comparison as a cross-check ----
from matplotlib.image import imread
for new, old in (("job57_fisher_fixed_per_source_strain", "job46_info_fixed_per_source_strain"), ("job57_fisher_fixed_total_power", "job46_info_fixed_total_power"),
                 ("job57_fisher_surviving_fraction", "job46_info_surviving_fraction")):
    A, B = imread(OUT+new+".png"), imread(OUT+old+".png")
    if A.shape != B.shape: print(f"{new} vs {old}: shapes differ {A.shape} {B.shape}")
    else: print(f"{new} vs {old}: shape {A.shape}, pixels differing {int((np.abs(A-B).max(axis=-1) > 0).sum())} of {A.shape[0]*A.shape[1]}, max abs diff {float(np.abs(A-B).max()):.4f}")
