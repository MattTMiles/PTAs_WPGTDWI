# ================= JOB 61 Part 8 -- knees, fit, figure and CSV from job61_data/fisher/*.npz =================
#   python job61_fisher_fig.py        (any python with numpy + matplotlib)
# Knee (Job 48 definition): the number of binaries at which the surviving fraction
#   median over skies of [median over pulsars of I(others unknown)]  /  median over skies of [median over pulsars of I(others at truth)]
# falls through 0.5, interpolated in log N.  Past a Cholesky breakdown of F_ss the information is set to 0 (as job48b_plot.py).
import os, sys, csv, json, subprocess, shutil
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
BASE = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/"); D = BASE+"job61_data/fisher/"; PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = PF+"paper/"
os.makedirs(OUT, exist_ok=True); HEAD = subprocess.check_output(["git", "-C", BASE, "rev-parse", "--short", "HEAD"]).decode().strip()
rng = np.random.default_rng(6108); SIZES = [30, 58, 116, 232, 464]; RES = {}


def cross(x, y, lv=0.5):
    for i in range(len(x)-1):
        if y[i] >= lv > y[i+1]:
            t = (y[i]-lv)/max(y[i]-y[i+1], 1e-12); return float(np.exp(np.log(x[i])+t*np.log(x[i+1]/x[i])))
    return np.nan


def load(arm):
    fn = D+arm+".npz"
    if not os.path.exists(fn): return None
    z = np.load(fn); g = z["grid"]; C = z["cond"]; S = dict(grid=g, C=C, n_psr=int(z["n_psr"]), nsky=len(C), n_ok=z["n_ok"], wall=float(z["wall"]), nmax=int(z["nmax"]))
    for k in ("marg", "full"):
        M = z[k].copy(); M[~np.isfinite(M)] = 0.0; S[k] = M
    return S


def knees(S, est):
    g = S["grid"]; C = S["C"]; M = S[est]; r = np.median(M, 0)/np.median(C, 0); k = cross(g, r); bs = []
    for _ in range(1000):
        ii = rng.integers(0, len(C), len(C)); bs.append(cross(g, np.median(M[ii], 0)/np.median(C[ii], 0)))
    med = np.median(M, 0); ip = int(np.argmax(med))
    return dict(knee=k, lo=float(np.nanpercentile(bs, 16)), hi=float(np.nanpercentile(bs, 84)), bs=np.array(bs), ratio=r, peak_N=int(g[ip]), peak_ratio=float(r[ip]), peak_info=float(med[ip]))


lines = []; P = lambda s="": (print(s), lines.append(s))
P(f"JOB 61 Part 8 -- Fisher curve across array sizes.  HEAD {HEAD}")
P("Estimators: 'fixed' = each binary's phase and log-amplitude unknown, other pulsars' distances held fixed (the existing figures);")
P("            'full'  = other pulsars' distances unknown too.  'truth' = every other binary held at truth.")
P("\narm | pulsars | skies | N_max | knee fixed [16-84%] | knee/N_psr | knee full [16-84%] | knee/N_psr | turnover (peak of fixed information): N, surviving fraction there | Cholesky complete in")
rowsK = []
for n in SIZES+["ipta"]:
    arm = f"n{n}" if n != "ipta" else "ipta"; S = load(arm)
    if S is None: P(f"{arm}: not run"); continue
    S["fixed"] = knees(S, "marg"); S["fullk"] = knees(S, "full"); RES[arm] = S; a, b = S["fixed"], S["fullk"]; np_ = S["n_psr"]
    P(f"{arm} | {np_} | {S['nsky']} | {S['nmax']} | {a['knee']:.1f} [{a['lo']:.1f}, {a['hi']:.1f}] | {a['knee']/np_:.3f} | {b['knee']:.1f} [{b['lo']:.1f}, {b['hi']:.1f}] | {b['knee']/np_:.3f} | {a['peak_N']}, {a['peak_ratio']:.3f} | {int((S['n_ok'] >= S['nmax']).sum())}/{S['nsky']} skies  ({S['wall']:.0f} s wall)")
    rowsK.append([arm, np_, S["nsky"], f"{a['knee']:.2f}", f"{a['lo']:.2f}", f"{a['hi']:.2f}", f"{a['knee']/np_:.4f}", f"{b['knee']:.2f}", f"{b['lo']:.2f}", f"{b['hi']:.2f}", f"{b['knee']/np_:.4f}", a["peak_N"], f"{a['peak_ratio']:.4f}", 0.5])
have = [n for n in SIZES if f"n{n}" in RES]
FIT = {}
if len(have) >= 3:
    x = np.log(np.array(have, float))
    for est in ("fixed", "fullk"):
        y = np.log([RES[f"n{n}"][est]["knee"] for n in have]); b, la = np.polyfit(x, y, 1); bsf = []
        for k in range(1000):
            yy = np.log([RES[f"n{n}"][est]["bs"][k] for n in have])
            if np.all(np.isfinite(yy)): bsf.append(np.polyfit(x, yy, 1))
        bsf = np.array(bsf); FIT[est] = dict(a=float(np.exp(la)), b=float(b), b_lo=float(np.percentile(bsf[:, 0], 16)), b_hi=float(np.percentile(bsf[:, 0], 84)), a_lo=float(np.exp(np.percentile(bsf[:, 1], 16))), a_hi=float(np.exp(np.percentile(bsf[:, 1], 84))))
        f = FIT[est]; P(f"\nfit knee = a * N_psr^b over {have} ({'distances fixed' if est == 'fixed' else 'full estimator'}): a = {f['a']:.3f} [{f['a_lo']:.3f}, {f['a_hi']:.3f}], b = {f['b']:.3f} [{f['b_lo']:.3f}, {f['b_hi']:.3f}]")
        P("   " + "; ".join(f"N_psr {n}: knee {RES[f'n{n}'][est]['knee']:.1f}, fit {f['a']*n**f['b']:.1f}, earlier law 0.410 N^1.017 x 8.047 bins = {0.410*n**1.017*8.047:.1f}" for n in have))
    P(f"   earlier campaign law: knee / (T df) = 0.410 N_psr^1.017, with T df = 8.047 bins -> knee = {0.410*8.047:.3f} N_psr^1.017")
    if 116 in have and 464 in have:
        for est in ("fixed", "fullk"): P(f"   464-pulsar knee / (4 x 116-pulsar knee), {est}: {RES['n464'][est]['knee']/(4*RES['n116'][est]['knee']):.3f}")
    # collapse: surviving fraction against binaries per pulsar, largest difference between array sizes against the sky band
    xs = np.geomspace(0.05, 7.5, 60); worst = (0, 0, 0); tab = {}
    for n in have:
        S = RES[f"n{n}"]; g = S["grid"]/n; per = S["marg"]/S["C"]; tab[n] = (np.interp(np.log(xs), np.log(g), S["fixed"]["ratio"]), np.interp(np.log(xs), np.log(g), np.percentile(per, 16, 0)), np.interp(np.log(xs), np.log(g), np.percentile(per, 84, 0)))
    ref = tab[max(have)]; nin = {}
    for n in have:
        m = xs >= 1.0/n*1.0; dd = np.abs(tab[n][0]-ref[0])[m]; inside = ((tab[n][0] >= np.minimum(ref[1], tab[n][1])-1e-9) & (tab[n][0] <= np.maximum(ref[2], tab[n][2])+1e-9) & (ref[0] >= tab[n][1]-1e-9) & (ref[0] <= tab[n][2]+1e-9))[m]
        nin[n] = (float(dd.max()), float(xs[m][np.argmax(dd)]), float(inside.mean()))
    P(f"\ncollapse on binaries per pulsar (surviving fraction, distances fixed), against the {max(have)}-pulsar curve:")
    for n in have: P(f"   N_psr {n}: largest difference {nin[n][0]:.3f} at {nin[n][1]:.2f} binaries per pulsar; fraction of the axis where each median lies inside the other's 16-84% sky band: {nin[n][2]:.2f}")
# ---- figure -------------------------------------------------------------------------------------------------
BLUE = "#1f5fa8"; plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "legend.frameon": False})
cmap = plt.get_cmap("Reds"); shade = dict(zip(SIZES, (0.35, 0.5, 0.65, 0.8, 0.97)))
fig, ax = plt.subplots(1, 2, figsize=(12.6, 5.2)); fl = 1e-30
big = RES.get(f"n{max(have)}") if have else None
for pi, a in enumerate(ax):
    for n in have:
        S = RES[f"n{n}"]; g = S["grid"]; x = g if pi == 0 else g/n; col = cmap(shade[n])
        if pi == 0 and n == max(have):
            a.fill_between(x, np.percentile(S["C"], 16, 0), np.percentile(S["C"], 84, 0), color=BLUE, alpha=0.2, lw=0); a.plot(x, np.median(S["C"], 0), "-", color=BLUE, lw=2, label="every other binary held at truth")
        if pi == 1: a.plot(x, np.median(S["C"], 0), "-", color=BLUE, lw=1.0, alpha=0.3+0.14*have.index(n), label="held at truth (one line per array size)" if n == max(have) else None)
        M = S["marg"]; a.fill_between(x, np.maximum(np.percentile(M, 16, 0), fl), np.maximum(np.percentile(M, 84, 0), fl), color=col, alpha=0.15, lw=0)
        a.plot(x, np.maximum(np.median(M, 0), fl), "--", color=col, lw=2, label=f"others unknown, N$_{{psr}}$ = {n}")
        a.plot(x, np.maximum(np.median(S["full"], 0), fl), ":", color=col, lw=1.1, label="same, other distances unknown too" if n == max(have) else None)
        kx = S["fixed"]["knee"]/(1 if pi == 0 else n); a.axvline(kx, color=col, lw=0.8, ls="-", alpha=0.6)
    a.set_xscale("log"); a.set_yscale("log"); a.grid(alpha=0.25, which="both")
    if big is not None:
        c0 = np.median(big["C"], 0); a.set_ylim(c0[0]*0.3, c0[-1]*2.5)
    a.set_xlabel("number of CW sources on the sky, N" if pi == 0 else "CW sources per pulsar, N / N$_{psr}$")
    a.set_ylabel("distance information per pulsar, $I_{LL} = 1/\\sigma_L^2$  [kpc$^{-2}$]")
    sec = a.secondary_yaxis("right", functions=(lambda I: 1e3/np.sqrt(I), lambda s: (1e3/s)**2)); sec.set_ylabel("distance precision $\\sigma_L$  [pc]")
ax[0].legend(fontsize=8, loc="upper left"); fig.tight_layout(); fig.savefig(OUT+"fisher_array_size.png", dpi=200, bbox_inches="tight"); plt.close(fig)
fig, a = plt.subplots(figsize=(6.4, 5.2))
for n in have:
    S = RES[f"n{n}"]; x = S["grid"]/n; col = cmap(shade[n]); per = S["marg"]/S["C"]
    a.fill_between(x, np.percentile(per, 16, 0), np.percentile(per, 84, 0), color=col, alpha=0.15, lw=0); a.plot(x, S["fixed"]["ratio"], "-", color=col, lw=1.8, label=f"N$_{{psr}}$ = {n}"); a.plot(x, S["fullk"]["ratio"], ":", color=col, lw=1.1)
if "ipta" in RES:
    S = RES["ipta"]; a.plot(S["grid"]/S["n_psr"]*(8.047/44.0), S["fixed"]["ratio"], "-", color="k", lw=1.2, label="paper's array, 45 yr (x-axis x 8.05/44 bins)")
a.axhline(0.5, color="k", lw=0.8, alpha=0.5); a.set_xscale("log"); a.set_ylim(0, 1.05); a.set_xlim(0.03, 12)
a.set_xlabel("CW sources per pulsar, N / N$_{psr}$"); a.set_ylabel("surviving fraction of distance information"); a.grid(alpha=0.25, which="both"); a.legend(fontsize=8.5, loc="lower left")
fig.savefig(OUT+"fisher_array_size_fraction.png", dpi=200, bbox_inches="tight"); plt.close(fig)
# ---- CSVs ----------------------------------------------------------------------------------------------------
with open(OUT+"fisher_array_size.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; job61_fisher.py + job61_fisher_fig.py; UNITS: information per pulsar in kpc^-2 (NOT pc^-2; 1 kpc^-2 = 1e-6 pc^-2; sigma_L [pc] = 1e3/sqrt(I)); surviving fractions dimensionless; information = median over pulsars, then median and 16-84% over skies; arms n30..n464: isotropic synthetic pulsars at 1 kpc, 15 yr weekly, 100 ns, binaries log-uniform 3-20 nHz, equal strain; arm ipta: the 135 pulsars of ipta_array.csv, 45 yr, 100 ns per 14 d, binaries log-uniform 2-33 nHz"])
    w.writerow(["arm", "n_pulsars", "n_skies", "N_binaries", "N_per_pulsar", "info_others_at_truth_median_kpc^-2", "info_others_at_truth_p16_kpc^-2", "info_others_at_truth_p84_kpc^-2", "info_others_unknown_distances_fixed_median_kpc^-2", "info_distances_fixed_p16_kpc^-2", "info_distances_fixed_p84_kpc^-2", "info_others_unknown_full_median_kpc^-2", "info_full_p16_kpc^-2", "info_full_p84_kpc^-2", "surviving_fraction_distances_fixed", "surviving_fraction_full"])
    for arm, S in RES.items():
        for j, N in enumerate(S["grid"]):
            c = S["C"][:, j]; m = S["marg"][:, j]; f = S["full"][:, j]
            w.writerow([arm, S["n_psr"], S["nsky"], int(N), f"{N/S['n_psr']:.5f}"] + [f"{v:.5e}" for v in (np.median(c), np.percentile(c, 16), np.percentile(c, 84), np.median(m), np.percentile(m, 16), np.percentile(m, 84), np.median(f), np.percentile(f, 16), np.percentile(f, 84))] + [f"{S['fixed']['ratio'][j]:.6f}", f"{S['fullk']['ratio'][j]:.6f}"])
with open(OUT+"fisher_array_size_knees.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; job61_fisher_fig.py; UNITS: knees and N in number of binaries, fractions dimensionless, no information column in this file; knee = surviving fraction falls through 0.5 (Job 48 definition); intervals: bootstrap over skies, 16-84%"])
    w.writerow(["arm", "n_pulsars", "n_skies", "knee_distances_fixed", "lo16", "hi84", "knee_per_pulsar", "knee_full", "lo16", "hi84", "knee_full_per_pulsar", "N_at_peak_information_fixed", "surviving_fraction_at_peak", "surviving_fraction_at_knee_by_definition"]); w.writerows(rowsK)
json.dump(dict(head=HEAD, knees={k: {e: {q: v[e][q] for q in ("knee", "lo", "hi", "peak_N", "peak_ratio")} for e in ("fixed", "fullk")} | dict(n_psr=v["n_psr"], nsky=v["nsky"], wall=v["wall"]) for k, v in RES.items()}, fit=FIT), open(BASE+"job61_data/fisher.json", "w"), indent=1)
for f in ("job57_fisher_fixed_per_source_strain", "job57_fisher_fixed_total_power", "job57_fisher_surviving_fraction"):
    shutil.copyfile(PF+f+".png", OUT+f.replace("job57_", "")+".png")
    L = open(PF+f+".csv").read().split("\n")          # copy of the Job 57 CSV with the unit stated on every column (values unchanged)
    info = "surviving" not in f
    L[0] = '"# UNITS: ' + ("information in kpc^-2 (NOT pc^-2; 1 kpc^-2 = 1e-6 pc^-2; sigma_L [pc] = 1e3/sqrt(I))" if info else "surviving fractions, dimensionless") + f'; copied by job61_fisher_fig.py (HEAD {HEAD}) from PAPER_figures/{f}.csv, values unchanged; ' + L[0].lstrip('"').lstrip("# ")
    if info: L[1] = "N_sources,cond_info_median_kpc^-2,cond_info_p16_kpc^-2,cond_info_p84_kpc^-2,marg_info_median_kpc^-2,marg_info_p16_kpc^-2,marg_info_p84_kpc^-2"
    open(OUT+f.replace("job57_", "")+".csv", "w").write("\n".join(L))
P("\nwrote PAPER_figures/paper/fisher_array_size.png, fisher_array_size_fraction.png, fisher_array_size.csv, fisher_array_size_knees.csv; copied the three existing Fisher figures and CSVs")
open(BASE+"job61_logs/fisher_fig.log", "w").write("\n".join(lines)+"\n")
