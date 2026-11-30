# ================= JOB 63 Part 3 and report tables =================
#   python job63_tables.py      reads job63_data/parts_<SPAN>/sky_XXX.pkl and job63_data/fig.json
import os, sys, csv, json, glob, pickle, subprocess
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/"); HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
FIG = json.load(open("job63_data/fig.json")); IP = FIG["index"]; JS = FIG["sky"]; SPANS = (15, 20, 30, 45); NBH = 60; ed = np.geomspace(1e-5, 1, NBH+1); OUT = {}; rows = []; MD = {}
VL = ("all binaries (Earth-term frequency <= 100 nHz)", "Earth-term frequency <= 33 nHz"); TL = ("earth", "pulsar"); f3 = lambda a: f"{a[0]:.3f} [{a[1]:.3f}, {a[2]:.3f}]"
fig, ax = plt.subplots(1, 4, figsize=(18, 4.2)); orow = []
for kT, T in enumerate(SPANS):
    fs = sorted(glob.glob(f"job63_data/parts_{T}/sky_*.pkl"))
    if not fs: print(f"{T} yr: not run"); continue
    rec = []; Hh = []; Cc = []; sky_of = []
    for f in fs:
        r, i = pickle.load(open(f, "rb")); rec += r; Hh.append(i["h"]); Cc.append(i["c"]); sky_of += [i["sky"]]*len(i["h"])
    Hh = np.concatenate(Hh).astype(float); Cc = np.concatenate(Cc).astype(float); sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool); nsky = len(fs)
    ref = ~np.array([r["w|ref|12|t1"] for r in rec]); c1 = ~np.array([r["w|q1|12|t1"] for r in rec]); c2 = ~np.array([r["w|q1on|12|t1"] for r in rec]); o = {}
    for nm, cl in (("clean (time delay on)", c2), ("clean (tally step 1, time delay off)", c1)):
        a = frac(cl & ~ref, one, sky); b = frac(cl & ref, one, sky); c = frac(~cl & ~ref, one, sky); d = frac(~cl & ref, one, sky); o[nm] = dict(cw=list(a[:3]), rr=list(b[:3]), ww=list(c[:3]), wr=list(d[:3]), clean=float(cl.mean()))
        orow.append([f"{T} yr", nm, f"{cl.mean():.3f}", f"{ref.mean():.3f}", f3(a), f"{b[0]:.3f}", f"{c[0]:.3f}", f"{d[0]:.3f}"])
        print(f"{T} yr ({nsky} skies) {nm}: clean right {cl.mean():.3f}; realistic right {ref.mean():.3f}; clean right & realistic wrong {f3(a)}; both right {b[0]:.3f}; both wrong {c[0]:.3f}; clean wrong & realistic right {d[0]:.3f}")
    OUT[f"outcome|{T}"] = o
    for v in range(2):
        for t in range(2):
            x = Hh[:, v, t, :]; mean = x.mean(0); p16 = np.percentile(x, 16, 0); p84 = np.percentile(x, 84, 0)
            for q in range(NBH): rows.append([T, VL[v], TL[t], f"{ed[q]:.6g}", f"{ed[q+1]:.6g}", f"{mean[q]:.5g}", f"{p16[q]:.4g}", f"{p84[q]:.4g}"])
            if v == 1: ax[kT].step(ed[1:], np.maximum(mean, 1e-4), where="pre", color=("C0", "C3")[t], label=f"{TL[t]} terms (≤ 33 nHz)")
            else: ax[kT].step(ed[1:], np.maximum(mean, 1e-4), where="pre", color=("C0", "C3")[t], ls=":", lw=0.8, label=f"{TL[t]} terms (all)")
    ax[kT].set_xscale("log"); ax[kT].set_yscale("log"); ax[kT].set_title(f"{T} yr"); ax[kT].set_xlabel("share of its frequency bin"); ax[kT].set_ylabel("binaries per pulsar per bin of share"); ax[kT].legend(fontsize=7, frameon=False)
    # table: figure pulsar (its sky) beside the array mean
    kf = [q for q, (r, s) in enumerate(zip(rec, sky_of)) if r["psr"] == IP and r["sky"] == JS]; mr = []
    assert len(kf) == 1 and sky_of[kf[0]] == JS
    for v in range(2):
        for ti, th in enumerate(("1%", "10%", "50%")):
            cf = Cc[kf[0], v, :, ti]; cm = Cc[:, v, :, ti].mean(0); OUT[f"count|{T}|{v}|{th}"] = dict(fig=cf.tolist(), mean=cm.tolist())
            mr.append([("all binaries", "at or below 33 nHz")[v], f"more than {th}", f"{cf[0]:.0f}", f"{cm[0]:.1f}" if cm[0] >= 10 else f"{cm[0]:.2f}", f"{cf[1]:.0f}", f"{cm[1]:.1f}" if cm[1] >= 10 else f"{cm[1]:.2f}", f"{cm[0]/max(cm[1], 1e-9):.2f}"])
    hdr = ["Binaries", "Holding", f"As Earth terms: {FIG['pulsar']}", "array mean", f"As pulsar terms: {FIG['pulsar']}", "array mean", "Array mean, Earth ÷ pulsar"]
    MD[f"T{T}"] = "| "+" | ".join(hdr)+" |\n|"+"---|"*len(hdr)+"\n"+"\n".join("| "+" | ".join(r)+" |" for r in mr)+"\n"
    rr = [r for r in rec if r["psr"] == IP and r["sky"] == JS][0]; OUT[f"figpsr|{T}"] = dict(real=bool(not rr["w|ref|12|t1"]), clean=bool(not rr["w|q1on|12|t1"]), clean1=bool(not rr["w|q1|12|t1"]), po_real=float(rr["po|ref|12|t1"]), po_clean=float(rr["po|q1on|12|t1"]), Kco=float(rr["Kco|12"]), share_med=float(np.median(rr["d_bun@12"])))
    pa = np.array([(r["psr"] == IP) for r in rec]); OUT[f"figpsr_all|{T}"] = dict(clean=float(c2[pa].mean()), clean1=float(c1[pa].mean()), real=float(ref[pa].mean()), cw=float((c2 & ~ref)[pa].mean()))
    print(f"   {FIG['pulsar']} over the {nsky} skies: clean right {c2[pa].mean():.3f} (step 1: {c1[pa].mean():.3f}), realistic right {ref[pa].mean():.3f}, clean right & realistic wrong {(c2 & ~ref)[pa].mean():.3f}")
plt.tight_layout(); plt.savefig(PF+"fig2_stacked_histograms.png", dpi=140)
with open(PF+"fig2_stacked_histograms.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job63_tables.py (hook job63_common.Stack63, run job63_run.py); Job 61 configuration: standard holodeck skies 100-299, 135 pulsars of ipta_array.csv, 100 ns, antenna patterns on; share = nearest-bin share of the bin's total (all Earth terms + all pulsar terms + both halves of the faint background), bins of width 1/span, as fig2_dotplot.json; 60 logarithmic bins of share from 1e-5 to 1; mean and 16-84% over the 27000 (pulsar, sky) cases per span"])
    w.writerow(["span_yr", "version", "term", "share_lo", "share_hi", "mean_binaries_per_pulsar_in_bin", "p16_over_pulsars", "p84_over_pulsars"]); w.writerows(rows)
print(f"wrote paper/fig2_stacked_histograms.csv ({len(rows)} rows) and .png")
hdr = ["Span", "Clean sky", "Clean right", "Realistic right", "Clean right, realistic wrong [95%]", "Both right", "Both wrong", "Clean wrong, realistic right"]
MD["outcome"] = "| "+" | ".join(hdr)+" |\n|"+"---|"*len(hdr)+"\n"+"\n".join("| "+" | ".join(r)+" |" for r in orow)+"\n"
json.dump(OUT, open("job63_data/job63.json", "w"), indent=1)
for k, v in MD.items(): open(f"job63_data/T_{k}.md", "w").write(v)
