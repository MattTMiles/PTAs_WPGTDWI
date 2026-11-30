# JOB 56 Part B1 -- holodeck (Phenom+Uniform at the hand-built values) beside the hand-built natural skies.
# Run in discotech:  MPLBACKEND=Agg python job56_holo_b1.py
# Writes job56_data/holo_b1_stats.npz, job56_data/holo_b1_table.md, talk_data/holodeck_compare.csv,
#        job56_fig_holodeck_vs_handbuilt.png
import os, sys, time, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C
t0 = time.time(); C.J.load(verbose=False); NS = C.NS; os.chdir(C.J.BASE)
print(f"[load] {time.time()-t0:.0f} s", flush=True)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

YR_S = 365.25*86400.0; T45 = 45.0*YR_S; T_OBS = NS["T_OBS"]; MSUN = NS["MSUN"]
E45 = np.arange(1, 143)/T45; FC45 = 0.5*(E45[1:]+E45[:-1])
BAND = np.where((E45[:-1] >= 2e-9) & (E45[1:] <= 3e-8))[0]           # 45-yr bins wholly inside 2-30 nHz
F_LO, F_HI = E45[BAND[0]], E45[BAND[-1]+1]
TAU = 1000.0*3.0856775814913673e16/2.99792458e8                       # 1000 pc light-travel time [s]
NSKY = 40; NTOP = 12
be, bc = NS["bin_edges"], NS["bin_cent"]


def stats(f, h, mcz_msun, bg45):
    """One sky at 45 yr.  Earth terms only.  bg45 = background hc^2 per 45-yr bin."""
    b = np.digitize(f, E45)-1; ok = (b >= 0) & (b < len(FC45)); f, h, mcz, b = f[ok], h[ok], mcz_msun[ok], b[ok]
    P = h**2*f*T45                                                     # hc^2 contribution of one source in a 1/T45 bin
    tot = np.bincount(b, weights=P, minlength=len(FC45))+bg45
    o = np.lexsort((-P, b)); bs = b[o]; Ps = P[o]; first = np.searchsorted(bs, np.arange(len(FC45)))
    n = np.bincount(b, minlength=len(FC45))
    p1 = np.where(n >= 1, Ps[np.minimum(first, len(Ps)-1)], 0.0); p2 = np.where(n >= 2, Ps[np.minimum(first+1, len(Ps)-1)], 0.0)
    fr = P/tot[b]
    n1 = np.bincount(b[fr > 0.01], minlength=len(FC45)); n10 = np.bincount(b[fr > 0.10], minlength=len(FC45))
    inb = np.where((f >= F_LO) & (f < F_HI))[0]
    top = inb[np.argsort((h/f)[inb])[::-1][:NTOP]]                      # 12 loudest in band by timing-residual amplitude h/(2 pi f)
    topP = inb[np.argsort(P[inb])[::-1][:NTOP]]                         # 12 loudest in band by hc^2 contribution
    band_tot = tot[BAND].sum()
    ts = C.TSUN*mcz[top]; tc = (5.0/256.0)*ts**(-5.0/3.0)*(np.pi*f[top])**(-8.0/3.0)
    return dict(hc=np.sqrt(tot), s1=p1/tot, s2=p2/tot, n1=n1, n10=n10,
                top_share_own=fr[top], top_band_frac=P[top].sum()/band_tot, topP_band_frac=P[topP].sum()/band_tot,
                top_mcz=mcz[top], top_f=f[top], top_drift=(1.0+TAU/tc)**(-3.0/8.0), ndisc=len(f))


res = {"handbuilt": [], "holodeck_raw": [], "holodeck_ulcut": []}; extra = {"hand_nrej": [], "holo_nabove": [], "chk_centre": [], "chk_rand": [], "chk_sea": []}
for i in range(NSKY):
    f, h, mc, dl, S, nrej = NS["draw_population"](seed=5100+i)       # = natural sky j = 100+i (job50_common.NAT_SEED0 = 5000)
    s30 = S/(bc*T_OBS)                                                 # sum of h^2 per 30-yr bin
    bg45 = C._rebin_power(be, s30, E45)*FC45*T45
    k = np.clip(np.searchsorted(C._CACHE.setdefault("AS", np.sort(NS["SRC_AMP"])), 0), 0, 0)   # (no-op; keeps cache untouched)
    # redshifted chirp mass from the drawn (Mc, d_L): h = KH Mcz^(5/3) f^(2/3)/d_L
    mcz = (h*dl/(NS["KH"]*f**(2.0/3.0)))**0.6/MSUN
    res["handbuilt"].append(stats(f, h, mcz, bg45)); extra["hand_nrej"].append(nrej)
    for ul, nm in (("raw", "holodeck_raw"), ("cut", "holodeck_ulcut")):
        d = C.holodeck_load(i, ul=ul)
        bg = d["hc_bg"]**2                                             # holodeck's own background hc^2 per 45-yr bin
        res[nm].append(stats(d["f"], d["h"], d["mc"]*(1+d["z"]), bg))
    d = C.holodeck_load(i, ul="raw")
    holo_tot = np.bincount(d["bin_all"], weights=d["hc_ss"]**2, minlength=len(FC45))+d["hc_bg"]**2
    hcen = d["amp_all"]*FC45[d["bin_all"]]**(2.0/3.0)
    mine = np.bincount(d["bin_all"], weights=hcen**2*FC45[d["bin_all"]]*T45, minlength=len(FC45))+d["hc_bg"]**2
    extra["chk_centre"].append(mine/holo_tot); extra["chk_rand"].append(res["holodeck_raw"][-1]["hc"]**2/holo_tot)
    extra["chk_sea"].append((d["sea"]/(bc*T_OBS)).sum()/d["s45"].sum()); extra["holo_nabove"].append(d["n_above"])
    if i % 10 == 0: print(f"[sky {i}] {time.time()-t0:.0f} s", flush=True)

A = lambda nm, key: np.array([r[key] for r in res[nm]])
np.savez_compressed("job56_data/holo_b1_stats.npz", E45=E45, FC45=FC45, BAND=BAND,
                    **{f"{nm}__{k}": A(nm, k) for nm in res for k in res[nm][0]}, **{k: np.array(v) for k, v in extra.items()})

# ------------------------------------------------------------------ tidy CSV + table
rows = []; summ = {}
PERBIN = [("hc", "characteristic_strain_per_45yr_bin"), ("s1", "share_of_bin_power_loudest_binary"),
          ("s2", "share_of_bin_power_second_binary"), ("n1", "number_of_binaries_above_1pct_of_bin_power"),
          ("n10", "number_of_binaries_above_10pct_of_bin_power")]
for nm in res:
    summ[nm] = {}
    for key, q in PERBIN:
        a = A(nm, key)[:, BAND]; p = np.percentile(a, [50, 16, 84], axis=0)
        for m, kb in enumerate(BAND): rows.append((nm, q, f"{FC45[kb]*1e9:.3f}", p[0, m], p[1, m], p[2, m], "16-84 across skies"))
        summ[nm][key] = [float(np.median(p[0])), float(np.median(p[1])), float(np.median(p[2])), float(a.mean())]
    for key, q, lo, hi in (("top_band_frac", "share_of_band_power_12_loudest_by_residual_amplitude", 16, 84),
                           ("topP_band_frac", "share_of_band_power_12_loudest_by_power", 16, 84),
                           ("top_share_own", "share_of_own_bin_power_each_of_12_loudest", 16, 84),
                           ("top_mcz", "redshifted_chirp_mass_Msun_12_loudest", 10, 90),
                           ("top_f", "frequency_nHz_12_loudest", 10, 90),
                           ("top_drift", "fpulsar_over_fearth_1000pc_12_loudest", 10, 90)):
        a = A(nm, key).ravel()*(1e9 if key == "top_f" else 1.0); p = np.percentile(a, [50, lo, hi])
        rows.append((nm, q, "sky", p[0], p[1], p[2], f"{lo}-{hi} " + ("across skies" if a.size == NSKY else "pooled over 12 x 40")))
        summ[nm][key] = [float(x) for x in p]
os.makedirs("talk_data", exist_ok=True)
with open("talk_data/holodeck_compare.csv", "w") as fh:
    fh.write("population,quantity,frequency_nHz,median,p_lo,p_hi,interval\n")
    for r in rows: fh.write(f"{r[0]},{r[1]},{r[2]},{r[3]:.6g},{r[4]:.6g},{r[5]:.6g},{r[6]}\n")

ck = np.array(extra["chk_centre"])[:, BAND]; cr = np.array(extra["chk_rand"])[:, BAND]
s1h, s1o = np.median(A("handbuilt", "s1")[:, BAND], 0), None
ratio = {nm: np.median(A(nm, "s1")[:, BAND], 0)/s1h for nm in ("holodeck_raw", "holodeck_ulcut")}
hcr = {nm: np.median(A(nm, "hc")[:, BAND], 0)/np.median(A("handbuilt", "hc")[:, BAND], 0) for nm in ("holodeck_raw", "holodeck_ulcut")}
summ["checks"] = dict(ratio_centre_min=float(ck.min()), ratio_centre_max=float(ck.max()), ratio_rand_min=float(cr.min()),
                      ratio_rand_max=float(cr.max()), ratio_rand_median_per_bin=[float(x) for x in np.median(cr, 0)],
                      sea_rebin_conservation=[float(np.min(extra["chk_sea"])), float(np.max(extra["chk_sea"]))],
                      hand_nrej=[float(np.median(extra["hand_nrej"])), float(np.mean(extra["hand_nrej"]))],
                      holo_nabove=[float(np.median(extra["holo_nabove"])), float(np.mean(extra["holo_nabove"])), int(np.max(extra["holo_nabove"]))],
                      band_nHz=[float(F_LO*1e9), float(F_HI*1e9)], nbins=int(len(BAND)),
                      ndisc={nm: float(np.median(A(nm, "ndisc"))) for nm in res})
for nm in ratio:
    summ[nm]["s1_ratio_to_hand"] = [float(np.median(ratio[nm])), float(ratio[nm].min()), float(ratio[nm].max())]
    summ[nm]["hc_ratio_to_hand"] = [float(np.median(hcr[nm])), float(hcr[nm].min()), float(hcr[nm].max())]
    lo = FC45[BAND] < 1e-8
    summ[nm]["s1_ratio_to_hand_below10nHz"] = float(np.median(ratio[nm][lo])); summ[nm]["s1_ratio_to_hand_above10nHz"] = float(np.median(ratio[nm][~lo]))
ng = 2.4e-15*(FC45[BAND]*YR_S)**(-2.0/3.0)
for nm in res: summ[nm]["hc_over_ng15_line"] = float(np.median(np.median(A(nm, "hc")[:, BAND], 0)/ng))
# per-frequency table rows at a few bins
sel = [BAND[np.argmin(np.abs(FC45[BAND]-x))] for x in (2.5e-9, 5e-9, 1e-8, 2e-8, 2.9e-8)]
summ["per_bin"] = {f"{FC45[kb]*1e9:.2f}": {nm: {key: [float(x) for x in np.percentile(A(nm, key)[:, kb], [50, 16, 84])] for key, _ in PERBIN} for nm in res} for kb in sel}
json.dump(summ, open("job56_data/holo_b1_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))

# ------------------------------------------------------------------ figure
COL = {"handbuilt": "#2a78d6", "holodeck_raw": "#eb6834", "holodeck_ulcut": "#1baf7a"}
LAB = {"handbuilt": "hand-built natural skies", "holodeck_raw": "holodeck, all sources", "holodeck_ulcut": "holodeck, sources above CW limit removed"}
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6)); x = FC45[BAND]*1e9
for ax, key, yl in zip(axes, ("hc", "s1", "n10"), ("characteristic strain per 45-yr bin", "share of bin power held by loudest binary",
                                                   "binaries per bin above 10% of bin power")):
    for nm in res:
        p = np.percentile(A(nm, key)[:, BAND], [50, 16, 84], axis=0)
        if key == "n10": p = np.vstack([A(nm, key)[:, BAND].mean(0), p[1], p[2]])
        ax.fill_between(x, p[1], p[2], color=COL[nm], alpha=0.18, lw=0); ax.plot(x, p[0], color=COL[nm], lw=2, label=LAB[nm])
    ax.set_xscale("log"); ax.set_xlabel("frequency [nHz]"); ax.set_ylabel(yl); ax.grid(alpha=0.25, lw=0.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
axes[0].set_yscale("log")
axes[0].plot(x, ng, color="#333333", ls="--", lw=1.3, label=r"NANOGrav 15 yr: $2.4\times10^{-15}(f\,{\rm yr})^{-2/3}$")
axes[0].plot(x, 6.4e-15*(FC45[BAND]*YR_S)**(-2.0/3.0), color="#888888", ls=":", lw=1.3, label=r"hand-built target $A=6.4\times10^{-15}$")
axes[0].legend(fontsize=8, frameon=False); axes[1].set_yscale("log")
axes[0].set_title("characteristic strain (median, 16-84% of 40 skies)", fontsize=10)
axes[1].set_title("loudest binary's share of its bin (median, 16-84%)", fontsize=10)
axes[2].set_title("binaries above 10% of bin power (mean line, 16-84% band)", fontsize=10)
fig.suptitle("Unrescaled holodeck (Phenom+Uniform at the hand-built values) vs hand-built population; 45 yr, Earth terms only", fontsize=11)
plt.tight_layout(); plt.savefig("job56_fig_holodeck_vs_handbuilt.png", dpi=150, bbox_inches="tight")
print(f"DONE {time.time()-t0:.0f} s")
