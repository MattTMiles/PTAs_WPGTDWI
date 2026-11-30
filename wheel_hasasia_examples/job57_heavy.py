# ================= JOB 57 addendum: the heavy-binary case (Parts A-D) ===================================
import os, sys, json, pickle, glob
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = {}; TW = 0.25
def ld(tag, kind="joint"):
    f = f"job57_data/run_{kind}_{tag}.pkl"; return pickle.load(open(f, "rb")) if os.path.exists(f) else None
q3 = lambda x: "%.2g (%.2g-%.2g)" % (np.median(x), np.percentile(x, 10), np.percentile(x, 90))
# ---------------- Part A ----------------------------------------------------------------------------------
print("================ Part A: the heavy case beside standard holodeck ================")
for lab, f in (("standard", "job57_data/heavycheck_standard.json"), ("heavy", "job57_data/heavycheck_holo_heavy.json")):
    d = json.load(open(f)); print(f"   {lab:<8s}: fit_A {d['A']:.3e} ({d['A']/2.4e-15:.2f} x 15-yr); h_c / 15-yr line at 2, 4, 6, 10, 20 nHz: " + ", ".join(f"{v:.2f}" for v in d["hc_ratio"].values()) +
        f"; 12 loudest redshifted chirp mass {d['M12'][0]:.2e} ({d['M12'][1]:.1e}-{d['M12'][2]:.1e}) Msun; per bin: loudest share {d['S1']:.2f}, above 1%: {d['N1']:.1f}, above 10%: {d['N10']:.2f}; 12 loudest hold {d['S12']:.2f} of band power")
for lab, tag in (("standard, 200 skies", "main_T45"), ("heavy, 40 skies", "heavy_H45"), ("standard 15 yr", "main_T15"), ("heavy 15 yr", "heavy_H15")):
    s = ld(tag, "stat")
    if s is None: print(f"   {lab}: ranking run not available"); continue
    nd = np.array([d["ndet"] for d in ld(tag)["info"]]) if ld(tag) and "ndet" in ld(tag)["info"][0] else np.array([(d["arr_bg"] >= 3).sum() for d in s["info"]]); no = np.array([(d["arr_opt"] >= 3).sum() for d in s["info"]])
    print(f"   {lab}: detectable per sky, strict (arr_bg >= 3) mean {nd.mean():.2f} (10-90% {np.percentile(nd, 10):.0f}-{np.percentile(nd, 90):.0f}); optimal (arr_bg_opt >= 3) mean {no.mean():.2f} ({np.percentile(no, 10):.0f}-{np.percentile(no, 90):.0f})")
    OUT[f"det|{tag}"] = [float(nd.mean()), float(no.mean())]
# ---------------- Part B ----------------------------------------------------------------------------------
print("\n================ Part B: the six binaries with the largest Earth-term share, per pulsar (2-30 nHz, 45 yr) ================")
SIX = {}
for lab, var in (("standard", "main"), ("heavy", "heavy")):
    rows = []; full = {}
    for f in sorted(glob.glob(f"job57_data/six_{var}/six_*.pkl")):
        d = pickle.load(open(f, "rb")); rows += d["rows"]; full.update(d["full"])
    if not rows: print(f"   {lab}: not available"); continue
    SIX[lab] = (rows, full); cat = lambda k: np.concatenate([r[k] for r in rows])
    sE, sP, fr, pr, sa, sf, mz, mv = (cat(k) for k in ("sE", "sP", "fr", "pr", "s_amp", "s_frq", "mz", "mov"))
    n10 = np.array([(r["sP"] > 0.10).sum() for r in rows]); n10E = np.array([(r["sE"] > 0.10).sum() for r in rows])
    lw = np.log(sE/sa)/np.log(sE/sP); lm = np.log(sE/sf)/np.log(sE/sP); ok = sE/sP > 1.05
    print(f"   {lab} ({len(np.unique([r['sky'] for r in rows]))} skies, {len(rows)} pulsars, {len(sE)} binaries):")
    print(f"      share as an Earth term {q3(sE)}; as a pulsar term {q3(sP)}; pulsar / Earth share {q3(sP/sE)}")
    print(f"      f_pulsar / f_earth {q3(fr)}; pulsar-term / Earth-term power {q3(pr)}; bins moved {q3(mv)}; Earth frequency {q3(cat('fE')*1e9)} nHz; redshifted chirp mass {q3(mz)} Msun")
    print(f"      of the six, above 10% of their bin: as Earth terms {n10E.mean():.2g} (median {np.median(n10E):.0f}); as pulsar terms {n10.mean():.2g} (median {np.median(n10):.0f}, 10-90% {np.percentile(n10, 10):.0f}-{np.percentile(n10, 90):.0f})")
    print(f"      share with only the weakening applied {q3(sa)}; with only the move applied {q3(sf)}; fraction of the log loss from weakening alone {np.median(lw[ok]):.2g}, from the move alone {np.median(lm[ok]):.2g} (binaries that lose more than 5%: {ok.mean():.2g})")
    OUT[f"six|{lab}"] = dict(sE=[float(x) for x in np.percentile(sE, [50, 10, 90])], sP=[float(x) for x in np.percentile(sP, [50, 10, 90])], fr=[float(x) for x in np.percentile(fr, [50, 10, 90])],
                             pr=[float(x) for x in np.percentile(pr, [50, 10, 90])], n10=float(n10.mean()), n10E=float(n10E.mean()), weak=float(np.median(lw[ok])), move=float(np.median(lm[ok])), mz=[float(x) for x in np.percentile(mz, [50, 10, 90])])
# ---------------- Part C ----------------------------------------------------------------------------------
print("\n================ Part C: the run on the heavy skies (census priors; fraction right [95%], of 80) ================")
def smooth7(y): return np.array([y[max(i-3, 0):i+4].mean() for i in range(len(y))])
G = np.arange(0.5, 100.01, 0.5)
def gate(rec, mk, wk, Kk):
    sky = np.array([r["sky"] for r in rec]); tr = sky % 2 == 0; nho = len(np.unique(sky[~tr])); m = np.array([r[mk] for r in rec]); ok = ~np.array([r[wk] for r in rec]); m = np.where(np.isfinite(m), m, -np.inf)
    o = np.argsort(-m[tr]); okt = ok[tr][o]; mt = m[tr][o]; ps = smooth7(np.array([okt[:max(int(round(g/100*len(okt))), 1)].mean() for g in G]))
    if not (ps >= 0.90).any(): return f"no 0.90 catalogue (best {ps.max():.2f})"
    gi = np.where(ps >= 0.90)[0][-1]; thr = mt[max(int(round(G[gi]/100*len(okt))), 1)-1]; sel = (~tr) & (m >= thr); K = np.array([r[Kk] for r in rec])
    return f"{sel.sum()/nho:.2f} per sky at purity {ok[sel].mean():.3f}; K < 3: {np.mean(K[sel] < 3):.2f} of it"
for lab, tags in (("heavy", {45: "heavy_H45", 15: "heavy_H15"}), ("standard (all skies run)", {45: "main_T45", 15: "main_T15"})):
    for T, tag in tags.items():
        R = ld(tag)
        if R is None: print(f"   {lab} {T} yr: not available"); continue
        rec = R["rec"]; sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool); F = lambda k: frac(~np.array([r[k] for r in rec]), one, sky) if k in rec[0] else (np.nan,)*4
        print(f"   {lab}, {T} yr ({len(np.unique(sky))} skies, {len(rec)} pulsars; prior only {np.mean(np.abs([r['Ltrue'] for r in rec]) <= TW):.3f}; median size of the detectable set {np.median([r['ndet'] for r in rec]):.0f}):")
        for n in (12, "det"):
            a = {k: F(f"w|{v}|{n}|{t}") for k, (v, t) in dict(on1=("ref", "t1"), on10=("ref", "t10"), off1=("off", "t1"), off10=("off", "t10")).items()}
            print(f"      N={str(n):>3s}: retardation on, timing x1 {a['on1'][0]:.3f} [{a['on1'][1]:.3f}, {a['on1'][2]:.3f}]; x10 {a['on10'][0]:.3f}; retardation off x1 {a['off1'][0]:.3f} [{a['off1'][1]:.3f}, {a['off1'][2]:.3f}]; x10 {a['off10'][0]:.3f}; off / on {a['off1'][0]/max(a['on1'][0], 1e-9):.2f}")
            print(f"              largest 90%-pure catalogue: {gate(rec, f'm|ref|{n}|t1', f'w|ref|{n}|t1', f'Kco|{n}')}")
            lad = [F(f"w|{v}|{n}|t1")[0]*80 for v in ("q1", "q2", "off", "ref")]; lad2 = [F(f"w|{v}|{n}|t1")[0]*80 for v in ("q1", "q2s", "off", "ref")]
            if np.isfinite(lad[0]): print(f"              tally of 80: quiet {lad[0]:.1f} -> + faint background {lad[1]:.1f} -> + other binaries {lad[2]:.1f} -> + time delay {lad[3]:.1f} -> timing x10 {a['on10'][0]*80:.1f}   (other order: {lad2[0]:.1f} -> + other binaries {lad2[1]:.1f} -> + faint background {lad2[2]:.1f})")
            OUT[f"C|{lab}|{T}|{n}"] = {k: list(v[:3]) for k, v in a.items()}
        bu = np.concatenate([r["d_bun_on"] for r in rec]); print(f"      share of a known pulsar term (N = 12): {q3(bu)}")
# ---------------- Part D ----------------------------------------------------------------------------------
print("\n================ Part D: dot-plot data ================")
for lab in SIX:
    rows, full = SIX[lab]; pm = np.median(np.concatenate([r["sE"] for r in rows])); sky0 = min(k[0] for k in full)
    cand = [r for r in rows if r["sky"] == sky0]; pick = min(cand, key=lambda r: abs(np.median(r["sE"])-pm)); F = full[(sky0, pick["psr"])]
    tot = F["tE"].astype(float)+F["tP"]+F["sea"]; six = set(F["six"].tolist()); o = np.argsort(-np.maximum(F["PE"], F["PP"]))[:3000]; o = np.union1d(o, np.where(np.isin(F["idx"], list(six)))[0])
    J = dict(meta=dict(made_by="job57_six.py + job57_heavy.py (uncommitted, 2026-11-25)", population=f"holodeck, {lab}", sky=int(sky0), pulsar_index=int(pick["psr"]), true_distance_pc=pick["L_pc"],
                       rule=f"first sky ({sky0}); the pulsar whose six-binary median Earth-term share ({np.median(pick['sE']):.3f}) is closest to the population median ({pm:.3f})",
                       units="frequencies in nHz; power in the machine's units (strain^2 x frequency x span, per 45-yr bin); share = power / total power of the bin it lands in (all Earth terms + all pulsar terms + both halves of the sea); bins k/T, T = 45 yr, to 100 nHz"),
             bins=dict(frequency_nHz=[float(x) for x in F["fb"]*1e9], earth_terms=[float(x) for x in F["tE"]], pulsar_terms=[float(x) for x in F["tP"]], sea_earth_plus_pulsar=[float(x) for x in F["sea"]], timing_noise=[float(x) for x in F["Nb"]], total_gw=[float(x) for x in tot]),
             sources=dict(f_earth_nHz=[round(float(x)*1e9, 5) for x in F["fE"][o]], f_pulsar_nHz=[round(float(x)*1e9, 5) for x in F["fP"][o]], power_earth=[float(x) for x in F["PE"][o]], power_pulsar=[float(x) for x in F["PP"][o]],
                          share_earth=[round(float(x), 5) for x in F["sE"][o]], share_pulsar=[round(float(x), 5) for x in F["sP"][o]], chirp_mass_redshifted_msun=[float(x) for x in F["mz"][o]], redshift=[round(float(x), 4) for x in F["z"][o]],
                          marked=[bool(F["idx"][k] in six) for k in o]),
             marked_six=[dict(f_earth_nHz=float(pick["fE"][k]*1e9), f_pulsar_nHz=float(pick["fP"][k]*1e9), power_earth=float(pick["PE"][k]), power_pulsar=float(pick["PP"][k]), share_earth=float(pick["sE"][k]), share_pulsar=float(pick["sP"][k]),
                              chirp_mass_redshifted_msun=float(pick["mz"][k]), redshift=float(pick["z"][k])) for k in range(6)])
    nm = {"standard": "dotplot_standard", "heavy": "dotplot_heavy"}[lab]; json.dump(J, open(PF+nm+".json", "w"))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); S = J["sources"]; fe, fp, se, sp = (np.array(S[k]) for k in ("f_earth_nHz", "f_pulsar_nHz", "share_earth", "share_pulsar")); mk = np.array(S["marked"])
    for a_, x, y, ttl in ((ax[0], fe, se, "Earth terms"), (ax[1], fp, sp, "pulsar terms")):
        a_.scatter(x, y, s=4, color="0.6", lw=0); a_.scatter(x[mk], y[mk], s=45, facecolor="none", edgecolor="#d62728", lw=1.3); a_.set_xscale("log"); a_.set_yscale("log"); a_.set_ylim(1e-4, 1.2); a_.set_xlim(0.7, 100)
        a_.set_xlabel("frequency [nHz]"); a_.set_ylabel("share of its bin"); a_.set_title(f"{ttl} ({lab}; sky {sky0}, pulsar {pick['psr']})", fontsize=9)
    for k in np.where(mk)[0]: ax[1].annotate("", xy=(fp[k], sp[k]), xytext=(fe[k], se[k]), arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.7, alpha=0.6))
    hb = np.geomspace(1e-4, 1, 33); ax[2].hist(se, bins=hb, histtype="step", color="#1f77b4", label="Earth terms"); ax[2].hist(sp, bins=hb, histtype="step", color="#d62728", label="pulsar terms"); ax[2].set_xscale("log"); ax[2].set_yscale("log")
    ax[2].set_xlabel("share of its bin"); ax[2].set_ylabel("binaries"); ax[2].legend(frameon=False, fontsize=8)
    plt.tight_layout(); plt.savefig(PF+nm+".png", dpi=150); plt.close()
    print(f"   {lab}: sky {sky0}, pulsar {pick['psr']} (six-binary median Earth share {np.median(pick['sE']):.3f}; population median {pm:.3f}); wrote PAPER_figures/{nm}.json ({os.path.getsize(PF+nm+'.json')/1e3:.0f} kB) and .png; marked six: Earth share {np.round(pick['sE'], 2).tolist()} -> pulsar share {np.round(pick['sP'], 2).tolist()}")
json.dump(OUT, open("job57_data/heavy.json", "w"), indent=1)
