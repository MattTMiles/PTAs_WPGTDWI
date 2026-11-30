# ================= JOB 63 Parts 1 and 2 -- the figure pulsar: likelihood surfaces and dot plots at 15, 20, 30, 45 yr =================
#   /home/mattm/venvs/wheelgpu/bin/python job63_fig.py
# Pulsar rule (fixed before looking): closest to the array's median in log distance and log sigma_d (smallest sum of squared differences).
# Sky rule: first sky from 100 on which, at 20 yr with twelve known, the clean sky gives the right distance and the realistic sky the wrong one.
import os, sys, json, pickle, subprocess, csv
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M, job63_common as J, job63_run as R63
C = GP.C; os.chdir(C.J.BASE); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/"); SPANS = (15, 20, 30, 45); TOOTH = 9.7156e-9/1e-8
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
arr = B.load_array("flat"); D = arr["dist_pc"]; S = np.maximum(arr["sig_pc"], 0.05)
cost = (np.log(D)-np.median(np.log(D)))**2+(np.log(S)-np.median(np.log(S)))**2; IP = int(np.argmin(cost)); NAME = arr["psr"][IP]
print(f"figure pulsar: {NAME} (index {IP}), distance {D[IP]:.0f} pc, sigma_d {S[IP]:.1f} pc, K {6*S[IP]/TOOTH:.0f}; array medians {np.exp(np.median(np.log(D))):.0f} pc, {np.exp(np.median(np.log(S))):.1f} pc")
skipped = []; JS = None
for j in range(100, 300):
    rec = pickle.load(open(f"job63_data/parts_20/sky_{j:03d}.pkl", "rb"))[0]; r = [x for x in rec if x["psr"] == IP][0]
    o = dict(clean=not r["w|q1|12|t1"], clean_on=not r["w|q1on|12|t1"], real=not r["w|ref|12|t1"])
    if o["clean"] and o["clean_on"] and not o["real"]: JS = j; break
    skipped.append((j, o))
print(f"sky chosen: {JS}; skipped {len(skipped)}: {skipped}")
GP.preload(); C.J.load(verbose=False); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; l = lambda x: [float(v) for v in np.asarray(x)]
hd = C.holodeck_load(JS-C.HOLO_J0); FIG1 = dict(meta=dict(made_by=f"job63_fig.py (hook job63_common.Surf), HEAD {HEAD}", pulsar=NAME, pulsar_index=IP, sky=JS, skies_skipped=len(skipped),
    pulsar_rule="closest to the array's median in log distance and log sigma_d", sky_rule="first sky from 100 on which, at 20 yr, twelve known, both clean skies give the right distance and the realistic sky the wrong one",
    configuration="Job 61: standard holodeck sky, 135 real pulsars, 100 ns per 14 d, antenna patterns on, twelve loudest binaries known, timing x1",
    cases="realistic = the full sky (reference fit); clean = known binaries + timing noise only, pulsar-term time delay ON (same templates as realistic); clean_tally_step1 = known binaries + timing noise only with the time delay OFF (step 1 of the running tally)",
    units="offset_pc = trial distance minus true distance [pc]; S = log-posterior of the fit (log-likelihood + Gaussian prior), lnL = log-likelihood without the prior, natural-log units, each relative to its own maximum over the prior range (+-3 sigma_d); whole_range: block maximum; window: +-15 pc about the truth at full resolution; right = tallest peak of S within 0.25 pc of the truth"), spans={})
SUM = {}
for T in SPANS:
    st = R63.stat_of(T, JS); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, JS), 0)); n3 = int((snr >= 3).sum()); kw = GP.base_kw(T); kw.update(array=akw)
    surf = J.Surf({st["sky"]: (st["cand"], snr)}, IP); dot = M.Dot(IP); GP.collect_gpu([JS], hook=M.Pat61(J.Multi(surf, dot)), arms=GP.ORA, **kw); o = surf.out; F = dot.full
    rec = [x for x in pickle.load(open(f"job63_data/parts_{T}/sky_{JS:03d}.pkl", "rb"))[0] if x["psr"] == IP][0] if os.path.exists(f"job63_data/parts_{T}/sky_{JS:03d}.pkl") else None
    sp = dict(span_yr=T, true_distance_pc=o["L_pc"], prior_width_pc=o["sd"], n_detectable=n3, cases={}); NAMES = {"ref": "realistic", "q1on": "clean", "q1": "clean_tally_step1"}
    for var, nm in NAMES.items():
        c = o["cases"][var]; off = c["off"]; Mg = len(off); blk = int(np.ceil(Mg/4000)); nbk = Mg//blk; win = np.abs(off) <= 15.0; nwf = int(np.floor(0.25/c["dL"]+1e-9))
        bm = lambda y: (y[:nbk*blk].reshape(nbk, blk).max(1)-y.max()); right = bool(abs(c["i0"]-c["it"]) <= nwf); pr = -(off+c["Lts"])**2/(2*o["sd"]**2)
        sp["cases"][nm] = dict(grid_step_pc=c["dL"], n_grid=Mg, block_size_whole_range=blk, truth_offset_from_prior_centre_pc=c["Lts"], tallest_peak_offset_pc=float(off[c["i0"]]), tallest_likelihood_peak_offset_pc=float(off[c["i0L"]]), right=right,
                               log_posterior_at_truth_minus_max=float(c["S"][c["it"]]-c["S"].max()),
                               whole_range=dict(offset_pc=l(off[:nbk*blk].reshape(nbk, blk).mean(1)), S=l(bm(c["S"])), lnL=l(bm(c["lnL"])), prior=l(pr[:nbk*blk].reshape(nbk, blk).max(1))),
                               window=dict(offset_pc=l(off[win]), S=l(c["S"][win]-c["S"].max()), lnL=l(c["lnL"][win]-c["lnL"].max()), prior=l(pr[win])))
        if rec is not None and var in ("ref", "q1", "q1on"): assert right == (not rec[f"w|{var}|12|t1"]), (T, var, right)
    sp["known_binaries"] = [dict(rank=k+1, in_detectable_set=bool(k < n3), f_earth_nHz=float(o["fE"][k]*1e9), f_pulsar_nHz=float(o["fP"][k]*1e9), angle_deg=float(np.degrees(o["mu"][k])), peak_spacing_pc=float(2*np.pi/o["kap_on"][k]), peak_spacing_no_delay_pc=float(2*np.pi/o["kap_off"][k]),
                                 power_kept=float(o["pf"][k]), antenna_gain=float(o["g"][k]), share_earth_nearest_bin=float(o["sE"][k]), share_pulsar_nearest_bin=float(o["sP"][k]), share_pulsar_in_fit=float(o["fit_share_P"][k]), share_earth_in_fit=float(o["fit_share_E"][k])) for k in range(12)]
    FIG1["spans"][f"{T}yr"] = sp; SUM[T] = dict(n3=n3, **{nm: dict(right=sp["cases"][nm]["right"], peak=sp["cases"][nm]["tallest_peak_offset_pc"], n_grid=sp["cases"][nm]["n_grid"]) for nm in NAMES.values()}, share_P_med=float(np.median(o["sP"])), share_E_med=float(np.median(o["sE"])), fitP_med=float(np.median(o["fit_share_P"])))
    print(f"{T} yr: " + "; ".join(f"{nm}: {'right' if SUM[T][nm]['right'] else 'WRONG'} (peak at {SUM[T][nm]['peak']:+.2f} pc)" for nm in NAMES.values()) + f"; detectable {n3}; checked against the 200-sky run: {'yes' if rec is not None else 'not yet'}")
    # ---- Part 2: dot plot ----
    idx = F["idx"]; top = st["cand"][np.argsort(snr)[::-1][:12]]; det = set(int(x) for x in top[:n3]); tw = set(int(x) for x in top)-det
    mark = np.array(["detectable" if int(i) in det else "twelve_only" if int(i) in tw else "" for i in idx])
    out = dict(meta=dict(made_by=f"job63_fig.py (hook job61_common.Dot), HEAD {HEAD}", population="holodeck, standard (upper-limit cut)", sky=JS, span_yr=T, pulsar=NAME, pulsar_index=IP, true_distance_pc=F["L_pc"], sigma_d_pc=F["pri"],
                         rule="the figure pulsar of Job 63 (closest to the array's median in log distance and log sigma_d), same sky as fig1_likelihood_surfaces.json", antenna_patterns="on", detectable_set_size=n3,
                         units=f"frequencies in nHz; power in the machine's units (strain^2 x frequency x span, per {T}-yr bin); share = power / total power of the bin it lands in (all Earth terms + all pulsar terms + both halves of the faint background); nearest bin of width 1/({T} yr), no leakage"),
               bins=dict(frequency_nHz=l(F["fb"]*1e9), earth_terms=l(F["tE"]), pulsar_terms=l(F["tP"]), sea_earth_plus_pulsar=l(F["sea"]), timing_noise=l(F["Nb"]), total_gw=l(F["tE"]+F["tP"]+F["sea"])),
               sources=dict(f_earth_nHz=l(F["fE"]*1e9), f_pulsar_nHz=l(F["fP"]*1e9), power_earth=l(F["PE"]), power_pulsar=l(F["PP"]), share_earth=l(F["sE"]), share_pulsar=l(F["sP"]), chirp_mass_redshifted_msun=l(hd["mc"][idx]*(1+hd["z"][idx])), redshift=l(hd["z"][idx]), marked=[bool(m) for m in mark], marked_as=[str(m) for m in mark]))
    mk = lambda sel: [dict(f_earth_nHz=float(F["fE"][q]*1e9), f_pulsar_nHz=float(F["fP"][q]*1e9), power_earth=float(F["PE"][q]), power_pulsar=float(F["PP"][q]), share_earth=float(F["sE"][q]), share_pulsar=float(F["sP"][q])) for q in np.where(mark == sel)[0]]
    out["marked_detectable"] = mk("detectable"); out["marked_rest_of_twelve"] = mk("twelve_only"); json.dump(out, open(PF+f"fig2_dotplot_{T}yr.json", "w"))
json.dump(FIG1, open(PF+"fig1_likelihood_surfaces.json", "w")); json.dump(dict(pulsar=NAME, index=IP, dist=float(D[IP]), sd=float(S[IP]), K=float(6*S[IP]/TOOTH), sky=JS, skipped=[(j, o) for j, o in skipped], summary=SUM), open("job63_data/fig.json", "w"), indent=1)
fig, ax = plt.subplots(2, 4, figsize=(18, 7))
for k, T in enumerate(SPANS):
    sp = FIG1["spans"][f"{T}yr"]
    for nm, col in (("clean", "C0"), ("realistic", "C3")):
        c = sp["cases"][nm]; ax[0, k].plot(c["whole_range"]["offset_pc"], c["whole_range"]["S"], color=col, lw=0.6, label=f"{nm}: {'right' if c['right'] else 'wrong'}, peak {c['tallest_peak_offset_pc']:+.1f} pc"); ax[1, k].plot(c["window"]["offset_pc"], c["window"]["lnL"], color=col, lw=0.8, label=nm)
    ax[0, k].axvline(0, color="k", lw=0.5, ls=":"); ax[1, k].axvline(0, color="k", lw=0.5, ls=":"); ax[0, k].set_title(f"{NAME}, sky {JS}, {T} yr", fontsize=9); ax[0, k].legend(fontsize=7, frameon=False); ax[0, k].set_ylim(-60, 2)
    ax[0, k].set_xlabel("trial distance − true distance [pc]"); ax[1, k].set_xlabel("trial distance − true distance [pc]"); ax[0, k].set_ylabel("log-posterior (block maximum)"); ax[1, k].set_ylabel("log-likelihood, ±15 pc")
plt.tight_layout(); plt.savefig(PF+"fig1_likelihood_surfaces.png", dpi=140); print("wrote fig1_likelihood_surfaces.json/.png and fig2_dotplot_{15,20,30,45}yr.json")
