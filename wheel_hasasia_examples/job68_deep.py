# ================= JOB 68 -- deep dot-plot files: every binary above 0.1% of its bin, four spans =================
#   $PY_GPU job68_deep.py fig                      figure pulsar and sky (J1629-6902, sky 100) at 20, 45, 100, 200 yr
#                                                  -> PAPER_figures/paper_v2/fig2_dotplot_deep_<T>yr.json   (format of fig2_dotplot_45yr.json)
#   $PY_GPU job68_deep.py counts NW SKY0 SKY1      every pulsar of skies SKY0..SKY1-1, the counts only -> job68_data/counts_<T>/sky_XXX.npz
#   python  job68_deep.py table                    -> PAPER_figures/paper_v2/fig2_dotplot_deep_counts.csv  (mean over pulsars and skies)
# Shares as job61_common.Dot (the hook behind fig2_dotplot_<T>yr.json): power of the term / total power of the bin it lands in (all Earth terms
# + all pulsar terms + both halves of the faint background), nearest bin of width 1/span, no leakage, antenna patterns on.  The binaries and
# their Earth- and pulsar-term frequencies are the same at every span; only the bin width changes.  Kept: every binary whose Earth term or
# pulsar term holds more than 0.1% of its bin, the term's frequency being between 1 and 34 nHz (Dot keeps the 3,000 strongest instead).
import os, sys, json, pickle, time, csv, glob, subprocess
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD); os.environ["JOB57_HOLO_DIR"] = WD+"/"+__import__("os").environ.get("JOB66_NG_DIR", "job66_data/holo_ng15")
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/")
SPANS = (20, 45, 100, 200); FLO, FHI = 1e-9, 34e-9; SMIN = 1e-3; THR = (0.003, 0.01, 0.1, 0.5)
POPN = "holodeck, gsmf_phi0_log10 = -2.18 (amplitude 2.43e-15 at 1/yr), job66_data/holo_ng15"


def shares(loc):
    """job61_common.Dot.psr up to the shares, for every binary of the sky"""
    f2, P0, sc, Ts, rt = loc["f2"], loc["P0"], loc["sc"], loc["Ts"], loc["rt"]; fP, pf = loc["fP_all"], loc["pf_all"]; nb = int(1.0e-7*Ts)+1; fb = np.arange(1, nb+1)/Ts
    bE = np.clip(np.rint(f2*Ts).astype(int)-1, 0, nb-1); bP = np.clip(np.rint(fP*Ts).astype(int)-1, 0, nb-1); PE = P0*sc; PP = P0*pf*sc
    tE = np.bincount(bE, weights=PE, minlength=nb); tP = np.bincount(bP, weights=PP, minlength=nb)
    sea = 2.0*np.atleast_1d(loc["bsea"](fb))*rt; tot = tE+tP+sea
    Nb = (loc["Pc"]*sc*2.0/np.maximum(loc["rho_off"], 1e-300)**2/loc["fc"]**3)[0]*fb**3
    inE = (f2 >= FLO) & (f2 <= FHI); inP = (fP >= FLO) & (fP <= FHI)
    return dict(fb=fb, tE=tE, tP=tP, sea=sea, Nb=Nb, f2=f2, fP=fP, PE=PE, PP=PP, sE=PE/tot[bE], sP=PP/tot[bP], inE=inE, inP=inP)


class Deep:
    """one pulsar of one sky: every bin to 100 nHz, and every binary above SMIN of its bin (Earth or pulsar term, 1-34 nHz)"""
    def __init__(self, psr): self.want = psr; self.full = None
    def sky(self, loc): return {}
    def psr(self, loc):
        if loc["i"] != self.want: return {}
        s = shares(loc); keep = np.where((s["inE"] & (s["sE"] > SMIN)) | (s["inP"] & (s["sP"] > SMIN)))[0]
        self.full = dict(fb=s["fb"], tE=s["tE"], tP=s["tP"], sea=s["sea"], Nb=s["Nb"], idx=keep, fE=s["f2"][keep], fP=s["fP"][keep], PE=s["PE"][keep], PP=s["PP"][keep], sE=s["sE"][keep], sP=s["sP"][keep],
                         inE=s["inE"][keep], inP=s["inP"][keep], pri=float(loc["pri"][loc["i"]]), L_pc=float(loc["Lpc"]), Ts=float(loc["Ts"]), n_binaries=len(s["f2"]))
        return {}


class Count:
    """every pulsar: number of Earth terms and pulsar terms (1-34 nHz) above each threshold of THR"""
    def sky(self, loc): return {}
    def psr(self, loc):
        s = shares(loc); return {"c68E": np.array([int((s["inE"] & (s["sE"] > t)).sum()) for t in THR]), "c68P": np.array([int((s["inP"] & (s["sP"] > t)).sum()) for t in THR])}


def stat_of(GP, B58, kw, T, j):
    """the ranking part of sky j, made (if missing) exactly as job66_run.work makes it"""
    os.makedirs(f"job66_data/parts_ng_{T}", exist_ok=True); sfn = f"job66_data/parts_ng_{T}/stat_{j:03d}.pkl"
    if not os.path.exists(sfn):
        r_ = GP.collect_gpu([j], hook=B58.Stat58(store=False), arms=GP.FUL, **kw); pickle.dump(r_, open(sfn+".tmp", "wb")); os.replace(sfn+".tmp", sfn)
    return pickle.load(open(sfn, "rb"))[1][0]


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "table":
        os.chdir(WD); HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip(); rows = []
        for T in SPANS:
            fs = sorted(glob.glob(f"job68_data/counts_{T}/sky_*.npz"))
            if not fs: print(f"{T} yr: not run"); continue
            E = np.concatenate([np.load(f)["E"] for f in fs]); P = np.concatenate([np.load(f)["P"] for f in fs])
            for term, X in (("Earth term", E), ("pulsar term", P)):
                rows.append([T, term, len(fs), len(X)//len(fs)]+[f"{X[:, k].mean():.2f}" for k in range(len(THR))]+[f"{np.median(X[:, k]):.0f}" for k in range(len(THR))])
            print(f"{T:3d} yr, {len(fs)} skies x {len(P)//len(fs)} pulsars: pulsar terms above 0.3% / 1% / 10% / 50%, mean per pulsar: " + " / ".join(f"{P[:, k].mean():.1f}" for k in range(len(THR))) + "; Earth terms: " + " / ".join(f"{E[:, k].mean():.1f}" for k in range(len(THR))))
        with open(PF+"fig2_dotplot_deep_counts.csv", "w", newline="") as fh:
            fh.write(f"# HEAD {HEAD}; made by job68_deep.py table; {POPN}; 135 pulsars of ipta_array.csv, antenna patterns on; number of binaries per pulsar whose term holds more than the given share of its bin (nearest bin of width 1/span, no leakage; term frequency 1-34 nHz); mean and median over pulsars and skies\n")
            w = csv.writer(fh); w.writerow(["span_yr", "term", "n_skies", "n_pulsars"]+[f"mean_above_{t:g}" for t in THR]+[f"median_above_{t:g}" for t in THR]); w.writerows(rows)
        print("wrote paper_v2/fig2_dotplot_deep_counts.csv"); sys.exit()
    import gpuport_common as GP, job58b_common as B58, job61_common as M
    C = GP.C; os.chdir(C.J.BASE); HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
    arr = B58.load_array("flat"); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; l = lambda x: [float(v) for v in np.asarray(x)]
    if mode == "fig":
        F63 = json.load(open("job63_data/fig.json")); IP = int(F63["index"]); NAME = F63["pulsar"]; JS = int(json.load(open("job66_data/figsel_ng"+__import__("os").environ.get("JOB66_SFX", "")+".json"))["sky"]); assert arr["psr"][IP] == NAME
        GP.preload(); C.J.load(verbose=False); hd = C.holodeck_load(JS-C.HOLO_J0); prev = None
        for T in SPANS:
            kw = GP.base_kw(T); kw.update(array=akw); st = stat_of(GP, B58, kw, T, JS); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, JS), 0)); n3 = int((snr >= 3).sum())
            dot = Deep(IP); GP.collect_gpu([JS], hook=M.Pat61(dot), arms=GP.ORA, **kw); F = dot.full; idx = F["idx"]
            top = st["cand"][np.argsort(snr)[::-1][:12]]; det = set(int(x) for x in top[:n3]); tw = set(int(x) for x in top)-det
            mark = np.array(["detectable" if int(i) in det else "twelve_only" if int(i) in tw else "" for i in idx])
            cP = [int((F["inP"] & (F["sP"] > t)).sum()) for t in THR]; cE = [int((F["inE"] & (F["sE"] > t)).sum()) for t in THR]
            out = dict(meta=dict(made_by=f"job68_deep.py fig (hook Deep = job61_common.Dot with a different selection), HEAD {HEAD}", population=POPN, sky=JS, span_yr=T, pulsar=NAME, pulsar_index=IP, true_distance_pc=F["L_pc"], sigma_d_pc=F["pri"],
                                 rule="pulsar and sky of fig1_likelihood_surfaces.json", antenna_patterns="on", detectable_set_size=n3, n_binaries_on_sky=int(F["n_binaries"]), n_binaries_kept=int(len(idx)),
                                 selection="every binary whose Earth term or pulsar term holds more than 0.1% of its bin, the term's frequency between 1 and 34 nHz",
                                 thresholds=list(THR), n_pulsar_terms_above_thresholds=cP, n_earth_terms_above_thresholds=cE,
                                 units=f"frequencies in nHz; power in the machine's units (strain^2 x frequency x span, per {T}-yr bin); share = power / total power of the bin it lands in (all Earth terms + all pulsar terms + both halves of the faint background); nearest bin of width 1/({T} yr), no leakage"),
                       bins=dict(frequency_nHz=l(F["fb"]*1e9), earth_terms=l(F["tE"]), pulsar_terms=l(F["tP"]), sea_earth_plus_pulsar=l(F["sea"]), timing_noise=l(F["Nb"]), total_gw=l(F["tE"]+F["tP"]+F["sea"])),
                       sources=dict(f_earth_nHz=l(F["fE"]*1e9), f_pulsar_nHz=l(F["fP"]*1e9), power_earth=l(F["PE"]), power_pulsar=l(F["PP"]), share_earth=l(F["sE"]), share_pulsar=l(F["sP"]), chirp_mass_redshifted_msun=l(hd["mc"][idx]*(1+hd["z"][idx])), redshift=l(hd["z"][idx]), marked=[bool(m) for m in mark], marked_as=[str(m) for m in mark]))
            mk = lambda sel: [dict(f_earth_nHz=float(F["fE"][q]*1e9), f_pulsar_nHz=float(F["fP"][q]*1e9), power_earth=float(F["PE"][q]), power_pulsar=float(F["PP"][q]), share_earth=float(F["sE"][q]), share_pulsar=float(F["sP"][q])) for q in np.where(mark == sel)[0]]
            out["marked_detectable"] = mk("detectable"); out["marked_rest_of_twelve"] = mk("twelve_only"); json.dump(out, open(PF+f"fig2_dotplot_deep_{T}yr.json", "w"))
            print(f"{T:3d} yr: {len(idx)} binaries kept of {F['n_binaries']}; pulsar terms above 0.3% / 1% / 10% / 50%: " + " / ".join(str(c) for c in cP) + "; Earth terms: " + " / ".join(str(c) for c in cE) + f"; detectable {n3}; marked in file {int((mark != '').sum())} of 12", flush=True)
    elif mode == "counts":
        import multiprocessing as mp
        nw = int(sys.argv[2]); SK = list(range(int(sys.argv[3]), int(sys.argv[4]))); GP.preload(); C.J.load(verbose=False)
        def work(a):
            T, j = a; fn = f"job68_data/counts_{T}/sky_{j:03d}.npz"
            if os.path.exists(fn): return a
            t0 = time.time(); kw = GP.base_kw(T); kw.update(array=akw); res = GP.collect_gpu([j], hook=M.Pat61(Count()), arms=GP.ORA, **kw)
            np.savez(fn+".tmp.npz", E=np.array([r["c68E"] for r in res[0]]), P=np.array([r["c68P"] for r in res[0]]), psr=np.array([r["psr"] for r in res[0]]), thr=np.array(THR)); os.replace(fn+".tmp.npz", fn)
            print(f"  [{T} yr sky {j}] {time.time()-t0:.0f} s", flush=True); return a
        for T in SPANS: os.makedirs(f"job68_data/counts_{T}", exist_ok=True)
        todo = [(T, j) for T in SPANS for j in SK]; t0 = time.time()
        if nw <= 1: [work(a) for a in todo]
        else:
            with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(work, todo))
        print(f"DONE counts {SK[0]}-{SK[-1]} in {time.time()-t0:.0f} s")
