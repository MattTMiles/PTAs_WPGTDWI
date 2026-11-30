# ================= JOB 66 item e -- Job 63's stacked share histograms on the new skies (gsmf_phi0_log10 = -2.18) =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job66_hist.py     (CPU; reads job66_data/parts_ng_<T>_clean/joint_XXX.pkl: info j63_h, j63_c from job63_common.Stack63)
# job63_tables.py with the new directories.  Shares do not depend on the template: nearest bin of width 1/span, share of the bin's total
# gravitational-wave power (all Earth terms + all pulsar terms + both halves of the faint background), as fig2_dotplot_<T>yr.json.
import os, sys, csv, json, glob, pickle, subprocess
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/"); HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
SEL = json.load(open("job66_data/figsel_ng"+__import__("os").environ.get("JOB66_SFX", "")+".json")); IP = int(SEL["index"]); JS = int(SEL["sky"]); NAME = SEL["pulsar"]; SPANS = (15, 20, 30, 45); NBH = 60; ed = np.geomspace(1e-5, 1, NBH+1); rows = []; crow = []; MD = []
VL = ("all binaries (Earth-term frequency <= 100 nHz)", "Earth-term frequency <= 33 nHz"); TL = ("earth", "pulsar")
fig, ax = plt.subplots(1, 4, figsize=(18, 4.2)); ncase = {}
for kT, T in enumerate(SPANS):
    fs = sorted(glob.glob(f"job66_data/parts_ng_{T}_clean/joint_*.pkl")); Hh = []; Cc = []; key = []
    for f in fs:
        rec, inf = pickle.load(open(f, "rb")); Hh.append(inf[0]["j63_h"]); Cc.append(inf[0]["j63_c"]); key += [(r["sky"], r["psr"]) for r in rec]
    Hh = np.concatenate(Hh).astype(float); Cc = np.concatenate(Cc).astype(float); assert len(key) == len(Hh); ncase[T] = len(Hh); kf = key.index((JS, IP))
    for v in range(2):
        for t in range(2):
            x = Hh[:, v, t, :]; mean = x.mean(0); p16 = np.percentile(x, 16, 0); p84 = np.percentile(x, 84, 0)
            for q in range(NBH): rows.append([T, VL[v], TL[t], f"{ed[q]:.6g}", f"{ed[q+1]:.6g}", f"{mean[q]:.5g}", f"{p16[q]:.4g}", f"{p84[q]:.4g}"])
            ax[kT].step(ed[1:], np.maximum(mean, 1e-4), where="pre", color=("C0", "C3")[t], ls=("-" if v == 1 else ":"), lw=(1.5 if v == 1 else 0.8), label=f"{TL[t]} terms ({'≤ 33 nHz' if v == 1 else 'all'})")
        for ti, th in enumerate(("1%", "10%", "50%")):
            cf = Cc[kf, v, :, ti]; cm = Cc[:, v, :, ti].mean(0); g = lambda x: f"{x:.1f}" if x >= 10 else f"{x:.2f}"
            crow.append([T, VL[v], th, f"{cf[0]:.0f}", f"{cm[0]:.4g}", f"{cf[1]:.0f}", f"{cm[1]:.4g}", f"{cm[0]/max(cm[1], 1e-9):.3f}"])
            MD.append([f"{T} yr", ("all binaries", "at or below 33 nHz")[v], f"more than {th}", f"{cf[0]:.0f}", g(cm[0]), f"{cf[1]:.0f}", g(cm[1]), f"{cm[0]/max(cm[1], 1e-9):.2f}"])
    ax[kT].set_xscale("log"); ax[kT].set_yscale("log"); ax[kT].set_title(f"{T} yr"); ax[kT].set_xlabel("share of its frequency bin"); ax[kT].set_ylabel("binaries per pulsar per bin of share"); ax[kT].legend(fontsize=7, frameon=False)
plt.tight_layout(); plt.savefig(PF+"fig2_stacked_histograms.png", dpi=140)
CFG = "Job 66, new skies (holodeck, gsmf_phi0_log10 = -2.18, amplitude 2.43e-15 at 1/yr; skies 100-299), 135 pulsars of ipta_array.csv, 100 ns, antenna patterns on; share = nearest-bin share of the bin's total (all Earth terms + all pulsar terms + both halves of the faint background), bins of width 1/span"
with open(PF+"fig2_stacked_histograms.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job66_hist.py (hook job63_common.Stack63, run JOB61_VAR=ng JOB61_KIND=clean job66_run.py); {CFG}; 60 logarithmic bins of share from 1e-5 to 1; mean and 16-84% over the {ncase[45]} (pulsar, sky) cases per span"])
    w.writerow(["span_yr", "version", "term", "share_lo", "share_hi", "mean_binaries_per_pulsar_in_bin", "p16_over_pulsars", "p84_over_pulsars"]); w.writerows(rows)
with open(PF+"fig2_share_counts.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job66_hist.py; {CFG}; number of binaries holding more than the threshold share of their bin, for the figure pulsar {NAME} on the figure sky {JS} and the mean over all (pulsar, sky) cases"])
    w.writerow(["span_yr", "version", "share_threshold", "as_earth_terms_figure_pulsar", "as_earth_terms_array_mean", "as_pulsar_terms_figure_pulsar", "as_pulsar_terms_array_mean", "array_mean_earth_over_pulsar"]); w.writerows(crow)
hdr = ["Span", "Binaries", "Holding", f"As Earth terms: {NAME}, sky {JS}", "array mean", f"As pulsar terms: {NAME}, sky {JS}", "array mean", "Array mean, Earth ÷ pulsar"]
os.makedirs("job66_data/an_ng"+__import__("os").environ.get("JOB66_SFX", ""), exist_ok=True); open("job66_data/an_ng"+__import__("os").environ.get("JOB66_SFX", "")+"/T_hist.md", "w").write("| "+" | ".join(hdr)+" |\n|"+"---|"*len(hdr)+"\n"+"\n".join("| "+" | ".join(r)+" |" for r in MD)+"\n")
print(open("job66_data/an_ng"+__import__("os").environ.get("JOB66_SFX", "")+"/T_hist.md").read()); print(f"wrote paper_v2/fig2_stacked_histograms.csv ({len(rows)} rows), .png, fig2_share_counts.csv")
