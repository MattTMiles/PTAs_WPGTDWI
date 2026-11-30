# ================= JOB 61 Part 6.2 -- Earth term against pulsar term for one pulsar (format of PAPER_figures/dotplot_standard.json) =================
#   /home/mattm/venvs/wheelgpu/bin/python job61_dot.py
# Rule, fixed before looking: sky 100, 45 yr; the pulsar whose median share of its bins held by a known pulsar term (twelve loudest known)
# is closest to the median of that quantity over the 135 pulsars.  Antenna patterns on (same draw as the fit).
import os, sys, json, pickle, subprocess
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M
C = GP.C; os.chdir(C.J.BASE); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/"); J = 100
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
rec, info = pickle.load(open(f"job61_data/parts_main_45/joint_{J:03d}.pkl", "rb")); d = info[0]
med = np.array([np.median(r["d_bun@12"]) for r in rec]); target = float(np.median(med)); k = int(np.argmin(np.abs(med-target))); ip = rec[k]["psr"]
print(f"rule: array median of the per-pulsar median share {target:.4f}; chosen pulsar {rec[k]['name']} (index {ip}), its median share {med[k]:.4f}")
GP.preload(); C.J.load(verbose=False); arr = B.load_array("flat"); kw = GP.base_kw(45); kw.update(array={q: arr[q] for q in ("ra", "dec", "dist_pc", "sig_pc", "nfac")})
dot = M.Dot(ip); GP.collect_gpu([J], hook=M.Pat61(dot), arms=GP.ORA, **kw); F = dot.full; hd = C.holodeck_load(J-C.HOLO_J0)
idx = F["idx"]; det = set(int(x) for x in d["top12"][:d["n3"]]); tw = set(int(x) for x in d["top12"]) - det
mark = np.array(["detectable" if int(i) in det else "twelve_only" if int(i) in tw else "" for i in idx]); nb = len(F["fb"]); l = lambda x: [float(v) for v in x]
out = dict(meta=dict(made_by=f"job61_dot.py, HEAD {HEAD}", population="holodeck, standard (upper-limit cut)", sky=J, span_yr=45, pulsar=rec[k]["name"], pulsar_index=int(ip), true_distance_pc=F["L_pc"], sigma_d_pc=F["pri"],
                     rule=f"sky 100; the pulsar whose median share of its bins held by a known pulsar term, twelve loudest known ({med[k]:.3f}), is closest to the median over the 135 pulsars ({target:.3f})",
                     antenna_patterns="on: every binary's power in this pulsar is scaled by its response for the sky's inclination and polarisation draw",
                     detectable_set_size=int(d["n3"]), units="frequencies in nHz; power in the machine's units (strain^2 x frequency x span, per 45-yr bin); share = power / total power of the bin it lands in (all Earth terms + all pulsar terms + both halves of the faint background); nearest bin, no leakage"),
           bins=dict(frequency_nHz=l(F["fb"]*1e9), earth_terms=l(F["tE"]), pulsar_terms=l(F["tP"]), sea_earth_plus_pulsar=l(F["sea"]), timing_noise=l(F["Nb"]), total_gw=l(F["tE"]+F["tP"]+F["sea"])),
           sources=dict(f_earth_nHz=l(F["fE"]*1e9), f_pulsar_nHz=l(F["fP"]*1e9), power_earth=l(F["PE"]), power_pulsar=l(F["PP"]), share_earth=l(F["sE"]), share_pulsar=l(F["sP"]),
                        chirp_mass_redshifted_msun=l(hd["mc"][idx]*(1+hd["z"][idx])), redshift=l(hd["z"][idx]), marked=[bool(m) for m in mark], marked_as=[str(m) for m in mark]))
mk = lambda sel: [dict(f_earth_nHz=float(F["fE"][q]*1e9), f_pulsar_nHz=float(F["fP"][q]*1e9), power_earth=float(F["PE"][q]), power_pulsar=float(F["PP"][q]), share_earth=float(F["sE"][q]), share_pulsar=float(F["sP"][q])) for q in np.where(mark == sel)[0]]
out["marked_detectable"] = mk("detectable"); out["marked_rest_of_twelve"] = mk("twelve_only"); json.dump(out, open(PF+"fig2_dotplot.json", "w"))
fig, ax = plt.subplots(figsize=(8, 5)); fb = F["fb"]*1e9
ax.plot(fb, F["tE"]+F["tP"]+F["sea"], color="0.6", lw=1, label="all gravitational-wave power in the bin"); ax.plot(fb, F["Nb"], color="0.3", ls=":", lw=1, label="timing noise")
ax.scatter(F["fE"]*1e9, F["PE"], s=3, color="C0", alpha=0.3, label="Earth terms"); ax.scatter(F["fP"]*1e9, F["PP"], s=3, color="C3", alpha=0.3, label="pulsar terms")
for sel, mkr, nm in (("detectable", "o", "detectable set"), ("twelve_only", "s", "rest of the twelve loudest")):
    q = np.where(mark == sel)[0]
    ax.scatter(F["fE"][q]*1e9, F["PE"][q], s=45, marker=mkr, facecolor="none", edgecolor="C0", lw=1.5, label=nm+": Earth term"); ax.scatter(F["fP"][q]*1e9, F["PP"][q], s=45, marker=mkr, facecolor="none", edgecolor="C3", lw=1.5, label=nm+": pulsar term")
    for i in q: ax.annotate("", xy=(F["fP"][i]*1e9, F["PP"][i]), xytext=(F["fE"][i]*1e9, F["PE"][i]), arrowprops=dict(arrowstyle="->", color="k", lw=0.6))
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.6, 100); top = float((F["tE"]+F["tP"]+F["sea"]).max()); ax.set_ylim(top*1e-7, top*5)
ax.set_xlabel("frequency [nHz]"); ax.set_ylabel("power per 45-yr bin [machine units]"); ax.set_title(f"{rec[k]['name']}, sky {J}", fontsize=10); ax.legend(fontsize=6.5, frameon=False, ncol=2)
plt.tight_layout(); plt.savefig(PF+"fig2_dotplot.png", dpi=160)
sp = np.array([F["sP"][q] for q in np.where(mark != "")[0]]); se = np.array([F["sE"][q] for q in np.where(mark != "")[0]])
json.dump(dict(pulsar=rec[k]["name"], index=int(ip), target=target, its=float(med[k]), n3=int(d["n3"]), sE_med=float(np.median(se)), sP_med=float(np.median(sp)), sigma_d=F["pri"]), open("job61_data/dot.json", "w"))
print(f"wrote paper/fig2_dotplot.json and .png; marked {int((mark == 'detectable').sum())} detectable + {int((mark == 'twelve_only').sum())} rest of twelve; nearest-bin shares of the marked: Earth median {np.median(se):.3f}, pulsar median {np.median(sp):.3f}")
