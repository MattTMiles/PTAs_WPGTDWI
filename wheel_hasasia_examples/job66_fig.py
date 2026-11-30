# ================= JOB 66 Part 6.1 and Part 0 check 3 -- the figure pulsar's likelihood surfaces with the full pulsar-term template =================
#   /home/mattm/venvs/wheelgpu/bin/python job66_fig.py
# Pulsar and sky as Job 63 (J1629-6902, sky 100; job63_data/fig.json).  Same file format as PAPER_figures/paper/fig1_likelihood_surfaces.json.
#   realistic          the full sky, full template (job66_common.Direct66)
#   clean              known binaries + timing noise only, time delay on, full template
#   clean_tally_step1  known binaries + timing noise only, time delay off (Job 61's code; the new template changes nothing there)
# Check 3: the realistic case with Job 61's template (job54_common.stat_fft) beside the new one -> paper_v2/check3_old_vs_new_template.png/.json
import os, sys, json, pickle, subprocess
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
POP = os.environ.get("JOB66_POP", "ng")                 # ng: the new skies (job66_data/holo_ng15); main: the old skies (and the Part 0 check 3 files)
if POP == "ng": os.environ["JOB57_HOLO_DIR"] = WD+"/"+__import__("os").environ.get("JOB66_NG_DIR", "job66_data/holo_ng15")
import gpuport_common as GP, job54_common as H, job58b_common as B58, job61_common as M, job63_common as J, job66_common as M66
from job64_run import stat_of as stat_old
def stat_of(T, j): return stat_old(T, j) if POP == "main" else pickle.load(open(f"job66_data/parts_ng_{T}/stat_{j:03d}.pkl", "rb"))[1][0]
C = GP.C; os.chdir(C.J.BASE); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/"); os.makedirs(PF, exist_ok=True); SPANS = (15, 20, 30, 45)
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
F63 = json.load(open("job63_data/fig.json")); IP = int(F63["index"]); NAME = F63["pulsar"]; JS = int(F63["sky"]); JS0 = JS
FSEL = "job66_data/figsel.json" if POP == "main" else "job66_data/figsel_ng"+__import__("os").environ.get("JOB66_SFX", "")+".json"; SEL = json.load(open(FSEL)) if os.path.exists(FSEL) else None        # job66_figsel.py: the sky rule of 28 Nov
if SEL: JS = int(SEL["sky"])
if POP == "ng": assert SEL is not None; JS0 = -1                # new skies: never rewrite the check 3 files
arr = B58.load_array("flat"); assert arr["psr"][IP] == NAME


class Surf66:
    def __init__(self, rank, psr, n=12): self.rank = rank; self.want = psr; self.n = n; self._cache = {}; self.out = None
    def sky(self, loc): return {}
    def psr(self, loc):
        if loc["i"] != self.want: return {}
        i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i]); n = self.n
        B = GP.build_gpu(loc, self.rank[loc["j"]], {"on", "off"}, self._cache); ST = B["ST"]; B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, B["nC"])
        out = dict(sd=sd, L_pc=float(loc["Lpc"]), Lt=float(Lt), Ts=float(loc["Ts"]), cases={})
        dr = M66.Direct66(B, loc, ST["on"], sd, Lt); dr.keepS = {}; arms = [("ref", n, "t1"), ("q1on", n, "t1")]; dr.run(arms, lambda x: x); Lg = dr.L0+dr.dL*np.arange(dr.M)
        for a in arms:
            S = dr.keepS[a]; lnL = S+Lg**2/(2*sd**2); out["cases"][a[0]] = dict(off=Lg-dr.Lts, lnL=lnL, S=S, dL=float(dr.dL), i0=int(np.argmax(S)), it=dr.it, Lts=float(dr.Lts), i0L=int(np.argmax(lnL)))
        for var, nm in (("q1", "q1"), ("ref", "ref_old")):                      # Job 63's code: delay off; and the realistic sky with Job 61's template
            kst = H.VAR[var][0]; Gd = GP.grid_gpu(ST[kst]["kap"], sd); it = int(np.clip(np.rint((Lt-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); Lts = Gd["L0"]+Gd["dL"]*it
            G = H.phasors(B, Gd, Lts); d, Pun, PEu, PPu = H.setup(B, G, var, n, "t1"); lnL = H.stat_fft(B, Gd, G, var, n, d, Pun); Lo = Gd["L0"]+Gd["dL"]*np.arange(Gd["M"]); S = lnL-Lo**2/(2*sd**2)
            out["cases"][nm] = dict(off=Lo-Lts, lnL=lnL, S=S, dL=float(Gd["dL"]), i0=int(np.argmax(S)), it=it, Lts=float(Lts), i0L=int(np.argmax(lnL)))
            if nm == "ref_old":
                D = ST["on"]; cp2 = D["cP"][:n]**2; own = np.maximum(cp2.sum(1), 1e-300); ce2 = B["cE"][:n]**2; ownE = np.maximum(ce2.sum(1), 1e-300)
                out["fit_share_P"] = own/(own+(cp2/own[:, None]) @ Pun); out["fit_share_E"] = ownE/(ownE+(ce2/ownE[:, None]) @ Pun)
        o = B["order"][:n]; src = loc["cand"][o]; sE, sP = J.shares(loc); tc = loc["tc_all"][src]; g = (1-np.cos(np.asarray(loc["mu"])[o]))/loc["C"]; fr = lambda Dd: C.f_ret(B["fE"][:n], tc, np.maximum(Dd, 0.0)*g)
        out.update(fE=B["fE"][:n], fP=ST["on"]["fP"][:n], kap_on=ST["on"]["kap"][:n], kap_off=ST["off"]["kap"][:n], mu=np.asarray(loc["mu"])[o], pf=ST["on"]["pf"][:n], sE=sE[src], sP=sP[src], src=src, g=loc.get("g_cand", np.ones(len(loc["cand"])))[o],
                   fP_near=fr(loc["Lpc"]-3*sd-dr.Lts), fP_far=fr(loc["Lpc"]+3*sd-dr.Lts))
        self.out = out; GP.cupy().get_default_memory_pool().free_all_blocks(); return {}


GP.preload(); C.J.load(verbose=False); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; l = lambda x: [float(v) for v in np.asarray(x)]
FIG1 = dict(meta=dict(made_by=f"job66_fig.py (hook Surf66, fit job66_common.Direct66), HEAD {HEAD}", pulsar=NAME, pulsar_index=IP, sky=JS, pulsar_rule="as Job 63: closest to the array's median in log distance and log sigma_d", sky_rule=("as Job 63 (sky 100)" if SEL is None else f"first sky from 100 upward in which, at 20 yr with the twelve loudest known, the clean sky is right and the realistic sky is wrong (full template); skies skipped: {SEL['n_skipped']} {SEL['skipped']}"), outcome_shares=(SEL or {}).get("shares"),
    population=("holodeck, gsmf_phi0_log10 = -2.18 (amplitude 2.43e-15 at 1/yr), job66_data/holo_ng15" if POP == "ng" else "holodeck standard, gsmf_phi0_log10 = -2.0"),
    configuration="Job 66: Job 61's configuration (holodeck sky, 135 real pulsars, 100 ns per 14 d, antenna patterns on, twelve loudest binaries known, timing x1) with the full pulsar-term template: retarded frequency, amplitude and phase of each known pulsar term follow the trial distance",
    cases="realistic = the full sky; clean = known binaries + timing noise only, pulsar-term time delay ON (same templates as realistic); clean_tally_step1 = known binaries + timing noise only with the time delay OFF (step 1 of the running tally; unchanged from Job 63)",
    units="offset_pc = trial distance minus true distance [pc]; S = log-posterior of the fit (log-likelihood + Gaussian prior), lnL = log-likelihood without the prior, natural-log units, each relative to its own maximum over the prior range (+-3 sigma_d); whole_range: block maximum; window: +-15 pc about the truth at full resolution; right = tallest peak of S within 0.25 pc of the truth"), spans={})
SUM = {}; CH3 = {}; NAMES = {"ref": "realistic", "q1on": "clean", "q1": "clean_tally_step1"}
for T in SPANS:
    st = stat_of(T, JS); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, JS), 0)); n3 = int((snr >= 3).sum()); kw = GP.base_kw(T); kw.update(array=akw)
    surf = Surf66({st["sky"]: (st["cand"], snr)}, IP); dot = M.Dot(IP); GP.collect_gpu([JS], hook=M.Pat61(J.Multi(surf, dot)), arms=GP.ORA, **kw); o = surf.out; F = dot.full
    fn = f"job66_data/parts_main_{T}/joint_{JS:03d}.pkl" if POP == "main" else f"job66_data/parts_ng_{T}{'_full' if T == 45 else ''}/joint_{JS:03d}.pkl"; rec = [x for x in pickle.load(open(fn, "rb"))[0] if x["psr"] == IP][0] if os.path.exists(fn) else None
    sp = dict(span_yr=T, true_distance_pc=o["L_pc"], prior_width_pc=o["sd"], n_detectable=n3, cases={})

    def pack(c):
        off = c["off"]; Mg = len(off); blk = int(np.ceil(Mg/4000)); nbk = Mg//blk; win = np.abs(off) <= 15.0; nwf = int(np.floor(0.25/c["dL"]+1e-9))
        bm = lambda y: (y[:nbk*blk].reshape(nbk, blk).max(1)-y.max()); right = bool(abs(c["i0"]-c["it"]) <= nwf); pr = -(off+c["Lts"])**2/(2*o["sd"]**2)
        return dict(grid_step_pc=c["dL"], n_grid=Mg, block_size_whole_range=blk, truth_offset_from_prior_centre_pc=c["Lts"], tallest_peak_offset_pc=float(off[c["i0"]]), tallest_likelihood_peak_offset_pc=float(off[c["i0L"]]), right=right,
                    log_posterior_at_truth_minus_max=float(c["S"][c["it"]]-c["S"].max()),
                    whole_range=dict(offset_pc=l(off[:nbk*blk].reshape(nbk, blk).mean(1)), S=l(bm(c["S"])), lnL=l(bm(c["lnL"])), prior=l(pr[:nbk*blk].reshape(nbk, blk).max(1))),
                    window=dict(offset_pc=l(off[win]), S=l(c["S"][win]-c["S"].max()), lnL=l(c["lnL"][win]-c["lnL"].max()), prior=l(pr[win])))
    for var, nm in NAMES.items(): sp["cases"][nm] = pack(o["cases"][var])
    if rec is not None: assert sp["cases"]["realistic"]["right"] == (not rec["w|ref|12|t1"]), (T, "ref")
    fnc = f"job66_data/parts_{POP}_{T}_clean/joint_{JS:03d}.pkl"
    if os.path.exists(fnc):
        rc = [x for x in pickle.load(open(fnc, "rb"))[0] if x["psr"] == IP][0]; assert sp["cases"]["realistic"]["right"] == (not rc["w|ref|12|t1"]) and sp["cases"]["clean"]["right"] == (not rc["w|q1on|12|t1"]), (T, "clean parts")
    sp["known_binaries"] = [dict(rank=k+1, in_detectable_set=bool(k < n3), f_earth_nHz=float(o["fE"][k]*1e9), f_pulsar_nHz=float(o["fP"][k]*1e9), f_pulsar_nearest_trial_distance_nHz=float(o["fP_near"][k]*1e9), f_pulsar_farthest_trial_distance_nHz=float(o["fP_far"][k]*1e9),
                                 angle_deg=float(np.degrees(o["mu"][k])), peak_spacing_pc=float(2*np.pi/o["kap_on"][k]), peak_spacing_no_delay_pc=float(2*np.pi/o["kap_off"][k]),
                                 power_kept=float(o["pf"][k]), antenna_gain=float(o["g"][k]), share_earth_nearest_bin=float(o["sE"][k]), share_pulsar_nearest_bin=float(o["sP"][k]), share_pulsar_in_fit=float(o["fit_share_P"][k]), share_earth_in_fit=float(o["fit_share_E"][k])) for k in range(12)]
    # ---- dot plot (format of PAPER_figures/paper/fig2_dotplot_<T>yr.json, job63_fig.py) ----
    idx = F["idx"]; top = st["cand"][np.argsort(snr)[::-1][:12]]; det = set(int(x) for x in top[:n3]); tw = set(int(x) for x in top)-det; hd = C.holodeck_load(JS-C.HOLO_J0)
    mark = np.array(["detectable" if int(i) in det else "twelve_only" if int(i) in tw else "" for i in idx])
    dout = dict(meta=dict(made_by=f"job66_fig.py (hook job61_common.Dot), HEAD {HEAD}", population=FIG1["meta"]["population"], sky=JS, span_yr=T, pulsar=NAME, pulsar_index=IP, true_distance_pc=F["L_pc"], sigma_d_pc=F["pri"],
                          rule="pulsar and sky of fig1_likelihood_surfaces.json", antenna_patterns="on", detectable_set_size=n3,
                          units=f"frequencies in nHz; power in the machine's units (strain^2 x frequency x span, per {T}-yr bin); share = power / total power of the bin it lands in (all Earth terms + all pulsar terms + both halves of the faint background); nearest bin of width 1/({T} yr), no leakage"),
                bins=dict(frequency_nHz=l(F["fb"]*1e9), earth_terms=l(F["tE"]), pulsar_terms=l(F["tP"]), sea_earth_plus_pulsar=l(F["sea"]), timing_noise=l(F["Nb"]), total_gw=l(F["tE"]+F["tP"]+F["sea"])),
                sources=dict(f_earth_nHz=l(F["fE"]*1e9), f_pulsar_nHz=l(F["fP"]*1e9), power_earth=l(F["PE"]), power_pulsar=l(F["PP"]), share_earth=l(F["sE"]), share_pulsar=l(F["sP"]), chirp_mass_redshifted_msun=l(hd["mc"][idx]*(1+hd["z"][idx])), redshift=l(hd["z"][idx]), marked=[bool(m) for m in mark], marked_as=[str(m) for m in mark]))
    mk = lambda sel: [dict(f_earth_nHz=float(F["fE"][q]*1e9), f_pulsar_nHz=float(F["fP"][q]*1e9), power_earth=float(F["PE"][q]), power_pulsar=float(F["PP"][q]), share_earth=float(F["sE"][q]), share_pulsar=float(F["sP"][q])) for q in np.where(mark == sel)[0]]
    dout["marked_detectable"] = mk("detectable"); dout["marked_rest_of_twelve"] = mk("twelve_only"); json.dump(dout, open(PF+f"fig2_dotplot_{T}yr.json", "w"))
    FIG1["spans"][f"{T}yr"] = sp; CH3[f"{T}yr"] = dict(new_template=sp["cases"]["realistic"], job61_template=pack(o["cases"]["ref_old"]))
    SUM[T] = dict(n3=n3, checked=rec is not None, **{nm: dict(right=sp["cases"][nm]["right"], peak=sp["cases"][nm]["tallest_peak_offset_pc"], n_grid=sp["cases"][nm]["n_grid"]) for nm in NAMES.values()}, old=dict(right=CH3[f"{T}yr"]["job61_template"]["right"], peak=CH3[f"{T}yr"]["job61_template"]["tallest_peak_offset_pc"]),
                  df_bins=[float((a-b)*o["Ts"]) for a, b in zip(o["fP_near"], o["fP_far"])])
    print(f"{T} yr: " + "; ".join(f"{nm}: {'right' if SUM[T][nm]['right'] else 'WRONG'} (peak at {SUM[T][nm]['peak']:+.2f} pc)" for nm in NAMES.values()) + f"; realistic with Job 61's template: {'right' if SUM[T]['old']['right'] else 'WRONG'} (peak at {SUM[T]['old']['peak']:+.2f} pc); detectable {n3}; checked against the 200-sky run: {'yes' if rec is not None else 'not yet'}; largest frequency change across the range {max(abs(x) for x in SUM[T]['df_bins']):.2f} bins", flush=True)
json.dump(FIG1, open(PF+"fig1_likelihood_surfaces.json", "w"))
if JS == JS0: json.dump(dict(meta=dict(made_by=f"job66_fig.py, HEAD {HEAD}", pulsar=NAME, sky=JS, what="Part 0 check 3: the realistic sky, twelve loudest known, under Job 61's template (phase only) and the full template; format of fig1_likelihood_surfaces.json cases"), spans=CH3), open(PF+"check3_old_vs_new_template.json", "w"))
json.dump(dict(pulsar=NAME, index=IP, sky=JS, summary=SUM), open("job66_data/fig.json" if JS == JS0 else "job66_data/fig_sel.json" if POP == "main" else "job66_data/fig_sel_ng"+__import__("os").environ.get("JOB66_SFX", "")+".json", "w"), indent=1)
fig, ax = plt.subplots(2, 4, figsize=(18, 7))
for k, T in enumerate(SPANS):
    sp = FIG1["spans"][f"{T}yr"]
    for nm, col in (("clean", "C0"), ("realistic", "C3")):
        c = sp["cases"][nm]; ax[0, k].plot(c["whole_range"]["offset_pc"], c["whole_range"]["S"], color=col, lw=0.6, label=f"{nm}: {'right' if c['right'] else 'wrong'}, peak {c['tallest_peak_offset_pc']:+.1f} pc"); ax[1, k].plot(c["window"]["offset_pc"], c["window"]["lnL"], color=col, lw=0.8, label=nm)
    ax[0, k].axvline(0, color="k", lw=0.5, ls=":"); ax[1, k].axvline(0, color="k", lw=0.5, ls=":"); ax[0, k].set_title(f"{NAME}, sky {JS}, {T} yr, full template", fontsize=9); ax[0, k].legend(fontsize=7, frameon=False); ax[0, k].set_ylim(-60, 2)
    ax[0, k].set_xlabel("trial distance − true distance [pc]"); ax[1, k].set_xlabel("trial distance − true distance [pc]"); ax[0, k].set_ylabel("log-posterior (block maximum)"); ax[1, k].set_ylabel("log-likelihood, ±15 pc")
plt.tight_layout(); plt.savefig(PF+"fig1_likelihood_surfaces.png", dpi=140); plt.close()
if JS != JS0: print("wrote paper_v2/fig1_likelihood_surfaces.json/.png (check 3 files left as made for sky 100)"); sys.exit()
fig, ax = plt.subplots(2, 4, figsize=(18, 7))
for k, T in enumerate(SPANS):
    for nm, col, lb in (("job61_template", "0.5", "Job 61 template (phase only)"), ("new_template", "C3", "full template")):
        c = CH3[f"{T}yr"][nm]; ax[0, k].plot(c["whole_range"]["offset_pc"], c["whole_range"]["S"], color=col, lw=0.6, label=f"{lb}: {'right' if c['right'] else 'wrong'}, peak {c['tallest_peak_offset_pc']:+.1f} pc"); ax[1, k].plot(c["whole_range"]["offset_pc"], c["whole_range"]["lnL"], color=col, lw=0.6, label=lb)
    ax[0, k].axvline(0, color="k", lw=0.5, ls=":"); ax[1, k].axvline(0, color="k", lw=0.5, ls=":"); ax[0, k].set_title(f"{NAME}, sky {JS}, {T} yr, realistic sky, twelve known", fontsize=9); ax[0, k].legend(fontsize=7, frameon=False); ax[0, k].set_ylim(-40, 2); ax[1, k].set_ylim(-40, 2)
    ax[0, k].set_xlabel("trial distance − true distance [pc]"); ax[1, k].set_xlabel("trial distance − true distance [pc]"); ax[0, k].set_ylabel("log-posterior (block maximum)"); ax[1, k].set_ylabel("log-likelihood (block maximum)")
plt.tight_layout(); plt.savefig(PF+"check3_old_vs_new_template.png", dpi=140); print("wrote paper_v2/fig1_likelihood_surfaces.json/.png and check3_old_vs_new_template.json/.png")
