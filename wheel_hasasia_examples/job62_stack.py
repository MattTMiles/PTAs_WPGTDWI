# ================= JOB 62 -- Earth-term against pulsar-term share, stacked over the paper run (no fits) =================
#   /home/mattm/venvs/wheelgpu/bin/python job62_stack.py run NWORKERS SKY0 SKY1      one pass of the collector per sky, hook Stack (GPU collector, no fit)
#   python job62_stack.py tables                                                    CSVs in PAPER_figures/paper/, tables for JOB62.md
# Configuration exactly as Job 61 (job61_run.py), 45 yr: holodeck standard skies, the 135 real pulsars, 100 ns, antenna patterns on
# (job61_common.Pat61, the same draw as the fit).  Share exactly as PAPER_figures/paper/fig2_dotplot.json (job61_common.Dot):
#   nearest 45-yr bin k/T (bins to 100 nHz), share = the term's power / (all Earth terms + all pulsar terms + both halves of the faint
#   background landing in that bin); no leakage, no timing noise in the total.
# Versions: "all" binaries with Earth-term frequency <= 100 nHz; "le33" Earth-term frequency <= 33 nHz; "twelve" loudest of the sky by
# Job 61's ranking (job61_data/parts_main_45 info top12); "detectable" = the first n3 of those.
import os, sys, time, pickle, csv, json, glob, subprocess
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD); os.chdir(WD)
# Job 66 (new skies): JOB62_POP=ng  ->  skies job66_data/holo_ng15, ranking from job66_data/parts_ng_45, parts job66_data/stack62_ng, CSVs in PAPER_figures/paper_v2/ (nothing of Job 62 is touched)
NG = os.environ.get("JOB62_POP") == "ng"
if NG: os.environ["JOB57_HOLO_DIR"] = WD+"/"+__import__("os").environ.get("JOB66_NG_DIR", "job66_data/holo_ng15")
PD = "job66_data/stack62_ng" if NG else "job62_data/parts"; PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/")+(__import__("os").environ.get("HSYMT_PAPER", "paper_v2")+"/" if NG else "paper/"); TOPD = "job66_data/parts_ng_45" if NG else "job61_data/parts_main_45"; OD62 = "job66_data/an_ng"+__import__("os").environ.get("JOB66_SFX", "")+"/" if NG else "job62_data/"
NB2 = 40; NBC = 20; THR = np.geomspace(1e-3, 1.0, 60)
# fine histograms for the conditional quantiles: (name, transform, lo, hi, bins)
QS = (("sP", np.log10, -10.0, 0.0, 1000), ("fr", lambda x: x, 0.0, 1.05, 1050), ("pr", np.log10, -4.0, 0.2, 840), ("fE", np.log10, -0.3, 2.0, 920), ("mz", np.log10, 6.0, 11.5, 1100))
i2 = lambda s: np.clip(np.floor((np.log10(np.maximum(s, 1e-300))+4.0)*NB2/4.0).astype(int)+1, 0, NB2)          # 0 = below 1e-4, 1..40
ic = lambda s: np.clip(np.floor((np.log10(np.maximum(s, 1e-300))+4.0)*NBC/4.0).astype(int), -1, NBC-1)          # -1 = below 1e-4
def fidx(x, tr, lo, hi, n): return np.clip(np.floor((tr(np.maximum(x, 1e-300))-lo)/(hi-lo)*n).astype(int), 0, n-1)
def above(s): ss = np.sort(s); return (len(ss)-np.searchsorted(ss, THR, side="right")).astype(np.int32)


class Stack:
    def __init__(self): self.key = None
    def _new(self, j, C):
        self.key = j; d = pickle.load(open(f"{TOPD}/joint_{j:03d}.pkl", "rb"))[1][0]; self.top12 = np.asarray(d["top12"]); self.n3 = int(d["n3"])
        hd = C.holodeck_load(j-C.HOLO_J0); self.mz = hd["mc"]*(1+hd["z"])
        self.H2 = {v: np.zeros((NB2+1, NB2+1), np.int64) for v in ("all", "le33")}; self.HC = {(v, q[0]): np.zeros((NBC, q[4]), np.int64) for v in ("all", "le33") for q in QS}
        self.cnt = []; self.tw = []; self.raw = []; self.npsr = 0
    def psr(self, loc):
        import gpuport_common as GP
        if self.key != loc["j"]: self._new(loc["j"], GP.C)
        f2, P0, sc, Ts, rt = loc["f2"], loc["P0"], loc["sc"], loc["Ts"], loc["rt"]; fP, pf = loc["fP_all"], loc["pf_all"]; nb = int(1.0e-7*Ts)+1; fb = np.arange(1, nb+1)/Ts
        bE = np.clip(np.rint(f2*Ts).astype(int)-1, 0, nb-1); bP = np.clip(np.rint(fP*Ts).astype(int)-1, 0, nb-1); PE = P0*sc; PP = P0*pf*sc
        tot = np.bincount(bE, weights=PE, minlength=nb)+np.bincount(bP, weights=PP, minlength=nb)+2.0*np.atleast_1d(loc["bsea"](fb))*rt
        sE = PE/tot[bE]; sP = PP/tot[bP]; fr = fP/f2; vals = dict(sP=sP, fr=fr, pr=pf, fE=f2*1e9, mz=self.mz)
        sel = {"all": f2 <= 1e-7, "le33": f2 <= 33e-9}; c = np.zeros((4, 2, len(THR)), np.int32)
        for k, (v, m) in enumerate(sel.items()):
            self.H2[v] += np.bincount(i2(sE[m])*(NB2+1)+i2(sP[m]), minlength=(NB2+1)**2).reshape(NB2+1, NB2+1)
            b = ic(sE[m]); ok = b >= 0
            for (qn, tr, lo, hi, n) in QS: self.HC[(v, qn)] += np.bincount(b[ok]*n+fidx(vals[qn][m][ok], tr, lo, hi, n), minlength=NBC*n).reshape(NBC, n)
            c[k, 0] = above(sE[m]); c[k, 1] = above(sP[m])
        t = self.top12; c[2, 0] = above(sE[t]); c[2, 1] = above(sP[t]); c[3, 0] = above(sE[t[:self.n3]]); c[3, 1] = above(sP[t[:self.n3]])
        self.cnt.append(c); self.tw.append(np.stack([sE[t], sP[t], fr[t], pf[t], f2[t]*1e9, self.mz[t]]).astype(np.float32))
        m = sel["all"] & (sE >= 0.03); self.raw.append(np.stack([np.full(m.sum(), loc["i"]), sE[m], sP[m], f2[m]*1e9]).astype(np.float32)); self.npsr += 1
        return {}
    def sky(self, loc):
        return dict(j62=dict(H2=self.H2, HC=self.HC, cnt=np.array(self.cnt), tw=np.array(self.tw), raw=np.concatenate(self.raw, 1), n3=self.n3, npsr=self.npsr))


_WORK = None
def _call(j): return _WORK(j)

if __name__ == "__main__" and sys.argv[1] == "run":
    import multiprocessing as mp
    import gpuport_common as GP, job58b_common as B, job61_common as M
    C = GP.C; os.makedirs(PD, exist_ok=True); os.makedirs("job62_logs", exist_ok=True); nw = int(sys.argv[2]); SK = range(int(sys.argv[3]), int(sys.argv[4]))
    arr = B.load_array("flat"); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}
    def work(j):
        fn = f"{PD}/stack_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); kw = GP.base_kw(45); kw.update(array=akw); res = GP.collect_gpu([j], hook=M.Pat61(Stack()), arms=GP.ORA, **kw)
        pickle.dump(res[1][0]["j62"], open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn); print(f"  [sky {j}] {time.time()-t0:.0f} s", flush=True); return j
    _WORK = work; GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True); t1 = time.time()
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open("job66_logs/DONE_stack62_ng" if NG else "job62_logs/DONE", "w").write(time.ctime())

if __name__ == "__main__" and sys.argv[1] == "tables":
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
    CFG = ("Job 66, new skies (gsmf_phi0_log10 = -2.18, amplitude 2.43e-15 at 1/yr), 45 yr: " if NG else "")+"Job 61 configuration, 45 yr: standard holodeck skies 100-299, 135 pulsars of ipta_array.csv, 100 ns, antenna patterns on; share = nearest-bin share of the bin's total (all Earth terms + all pulsar terms + both halves of the faint background), as fig2_dotplot.json"
    fs = sorted(glob.glob(f"{PD}/stack_*.pkl")); D = [pickle.load(open(f, "rb")) for f in fs]; nsky = len(D); NP = sum(d["npsr"] for d in D); print(f"skies {nsky}, (pulsar, sky) cases {NP}")
    VL = {"all": "all binaries (Earth-term frequency <= 100 nHz)", "le33": "Earth-term frequency <= 33 nHz", "twelve": "twelve loudest", "detectable": "detectable set (subset of the twelve)"}
    def W(name, header, rows, note):
        with open(PF+name, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job62_stack.py; {CFG}; {note}"]); w.writerow(header); w.writerows(rows)
        print(f"   wrote paper/{name} ({len(rows)} rows)")
    e2 = np.concatenate([[0.0], np.geomspace(1e-4, 1, NB2+1)]); ec = np.geomspace(1e-4, 1, NBC+1)
    tw = np.concatenate([d["tw"] for d in D], 0)                                   # (cases, 6, 12): sE, sP, fr, pr, fE, mz
    isdet = np.concatenate([np.tile(np.arange(12) < d["n3"], (d["npsr"], 1)) for d in D], 0)
    TW = {"twelve": tw.transpose(1, 0, 2).reshape(6, -1), "detectable": tw.transpose(1, 0, 2)[:, isdet]}
    # ---- 1. two-dimensional histogram ----
    rows = []; H2 = {v: sum(d["H2"][v] for d in D) for v in ("all", "le33")}
    for v in ("twelve", "detectable"): H2[v] = np.bincount(i2(TW[v][0])*(NB2+1)+i2(TW[v][1]), minlength=(NB2+1)**2).reshape(NB2+1, NB2+1)
    for v in VL:
        for a in range(NB2+1):
            for b in range(NB2+1):
                if H2[v][a, b]: rows.append([v, f"{e2[a]:.6g}", f"{e2[a+1]:.6g}", f"{e2[b]:.6g}", f"{e2[b+1]:.6g}", int(H2[v][a, b]), f"{H2[v][a, b]/NP:.6g}"])
    W("fig2_stacked_pairs.csv", ["version", "share_earth_lo", "share_earth_hi", "share_pulsar_lo", "share_pulsar_hi", "n_pairs", "pairs_per_pulsar_per_sky"], rows,
      f"two-dimensional histogram, 40 logarithmic bins from 1e-4 to 1 on each axis plus one bin 0 to 1e-4; empty cells omitted; {NP} (pulsar, sky) cases; versions: " + "; ".join(f"{k} = {x}" for k, x in VL.items()))
    # ---- 2. conditional ----
    def hq(h, q, tr_inv, lo, hi):
        cs = np.cumsum(h); n = cs[-1]
        if n == 0: return np.nan
        k = int(np.searchsorted(cs, q*n)); return tr_inv(lo+(k+0.5)*(hi-lo)/len(h))
    INV = {"sP": lambda x: 10**x, "fr": lambda x: x, "pr": lambda x: 10**x, "fE": lambda x: 10**x, "mz": lambda x: 10**x}; QD = {q[0]: q for q in QS}
    rows = []; COND = {}
    for v in VL:
        for b in range(NBC):
            if v in ("all", "le33"):
                HC = {q[0]: sum(d["HC"][(v, q[0])][b] for d in D) for q in QS}; n = int(HC["sP"].sum())
                g = lambda qn, qq: hq(HC[qn], qq, INV[qn], QD[qn][2], QD[qn][3])
            else:
                X = TW[v]; m = ic(X[0]) == b; n = int(m.sum()); col = dict(sP=1, fr=2, pr=3, fE=4, mz=5)
                g = lambda qn, qq: float(np.quantile(X[col[qn]][m], qq)) if n else np.nan
            r = [g("sP", q) for q in (0.1, 0.25, 0.5, 0.75, 0.9)]+[g("fr", 0.5), g("pr", 0.5), g("fE", 0.5), g("mz", 0.5)]; COND[(v, b)] = (n, r)
            rows.append([v, f"{ec[b]:.6g}", f"{ec[b+1]:.6g}", n, f"{n/NP:.6g}"]+[f"{x:.5g}" for x in r])
    W("fig2_stacked_conditional.csv", ["version", "share_earth_lo", "share_earth_hi", "n_pairs", "pairs_per_pulsar_per_sky", "share_pulsar_p10", "p25", "p50", "p75", "p90", "median_f_pulsar_over_f_earth", "median_power_pulsar_over_power_earth", "median_f_earth_nHz", "median_redshifted_chirp_mass_msun"], rows,
      "20 logarithmic bins of Earth-term share from 1e-4 to 1; versions all and le33: quantiles read from fine histograms (resolution: share 0.01 dex, frequency ratio 0.001, power ratio 0.005 dex, frequency 0.0025 dex, mass 0.005 dex); twelve and detectable: exact")
    # ---- 3. counts ----
    cnt = np.concatenate([d["cnt"] for d in D], 0).astype(float); rows = []; CN = {}
    for k, v in enumerate(VL):
        for t_, term in enumerate(("earth", "pulsar")):
            x = cnt[:, k, t_, :]; mean = x.mean(0); p16 = np.percentile(x, 16, 0); p84 = np.percentile(x, 84, 0); CN[(v, term)] = mean
            for q in range(len(THR)): rows.append([v, term, f"{THR[q]:.6g}", f"{mean[q]:.5g}", f"{p16[q]:.4g}", f"{p84[q]:.4g}"])
    W("fig2_stacked_counts.csv", ["version", "term", "share_threshold", "mean_binaries_per_pulsar_above", "p16_over_pulsars", "p84_over_pulsars"], rows, f"number of binaries per pulsar holding more than the threshold share of their bin; 60 logarithmic thresholds from 1e-3 to 1; mean and 16-84% over the {NP} (pulsar, sky) cases")
    # ---- 4. table ----
    raw = np.concatenate([d["raw"] for d in D], 1); BANDS = ((0.5, 1.01, "above 0.5"), (0.2, 0.5, "0.2–0.5"), (0.1, 0.2, "0.1–0.2"), (0.03, 0.1, "0.03–0.1")); OUT = {}; md = []
    exact = lambda arr_, thr: float((arr_ > thr).sum()/NP)
    SRC = {"all": (raw[1], raw[2], np.ones(raw.shape[1], bool)), "le33": (raw[1], raw[2], raw[3] <= 33.0), "twelve": (TW["twelve"][0], TW["twelve"][1], np.ones(TW["twelve"].shape[1], bool)), "detectable": (TW["detectable"][0], TW["detectable"][1], np.ones(TW["detectable"].shape[1], bool))}
    ith = lambda t: int(np.argmin(np.abs(THR-t)))
    for v, (sE, sP, m) in SRC.items():
        nE = {t: exact(sE[m], t) for t in (0.1, 0.5)}; nP = {t: float(np.interp(np.log(t), np.log(THR), CN[(v, "pulsar")])) for t in (0.1, 0.5)}; OUT[v] = dict(nE=nE, nP=nP, bands={})
        for lo, hi, lab in BANDS:
            k = m & (sE >= lo) & (sE < hi); n = int(k.sum()); mp_ = float(np.median(sP[k])) if n else np.nan; mr = float(np.median(sP[k]/sE[k])) if n else np.nan; OUT[v]["bands"][lab] = dict(n=n, per=n/NP, sP=mp_, ratio=mr)
            md.append([VL[v], lab, f"{n/NP:.3f}", f"{mp_:.3f}", f"{mr:.2f}", f"{nE[0.1]:.2f}", f"{nP[0.1]:.2f}", f"{nE[0.5]:.3f}", f"{nP[0.5]:.3f}"])
            print(f"   {v:<11s} Earth share {lab:<9s}: {n/NP:7.3f} per pulsar; median pulsar-term share {mp_:.3f}; median ratio {mr:.2f} | per pulsar above 0.1: E {nE[0.1]:.2f} P {nP[0.1]:.2f}; above 0.5: E {nE[0.5]:.3f} P {nP[0.5]:.3f}")
    hdr = ["Version", "Share as an Earth term", "Pairs per pulsar", "Median share as a pulsar term", "Median ratio (pulsar ÷ Earth share)", "Per pulsar above 0.1: Earth terms", "pulsar terms", "Per pulsar above 0.5: Earth terms", "pulsar terms"]
    open(OD62+("T_job62.md" if NG else "T_table.md"), "w").write("| "+" | ".join(hdr)+" |\n|"+"---|"*len(hdr)+"\n"+"\n".join("| "+" | ".join(r)+" |" for r in md)+"\n")
    # ---- definition against Job 61 Part 4.1 (twelve loudest; same pairs, same order) ----
    rec = []
    for f in sorted(glob.glob(TOPD+"/joint_*.pkl")): rec += pickle.load(open(f, "rb"))[0]
    a41P = np.concatenate([r["d_bun@12"] for r in rec]).astype(float); a41E = np.concatenate([r["d_bunE@12"] for r in rec]).astype(float); hereE = tw[:, 0, :].ravel().astype(float); hereP = tw[:, 1, :].ravel().astype(float)
    cmp_ = {}
    for nm, a, h in (("pulsar", a41P, hereP), ("earth", a41E, hereE)):
        ok = (a > 1e-6) & (h > 1e-6); rr = np.log10(h[ok]/a[ok]); cmp_[nm] = dict(med41=float(np.median(a)), med_here=float(np.median(h)), med_ratio=float(10**np.median(rr)), p16=float(10**np.percentile(rr, 16)), p84=float(10**np.percentile(rr, 84)), corr_log=float(np.corrcoef(np.log10(a[ok]), np.log10(h[ok]))[0, 1]), within2=float(np.mean(np.abs(rr) < np.log10(2))))
        print(f"   definition check, twelve loudest, {nm} term: median share Part 4.1 {cmp_[nm]['med41']:.3f}, here {cmp_[nm]['med_here']:.3f}; pair by pair here / Part 4.1: median {cmp_[nm]['med_ratio']:.2f} (16-84%: {cmp_[nm]['p16']:.2f}-{cmp_[nm]['p84']:.2f}); within a factor 2: {cmp_[nm]['within2']:.2f}; correlation of logs {cmp_[nm]['corr_log']:.3f}")
    OUT["definition"] = cmp_; OUT["n_cases"] = NP; json.dump(OUT, open(OD62+"job62.json", "w"), indent=1)
    # ---- quick look ----
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4)); ed = np.geomspace(1e-4, 1, NB2+1)
    pc = ax[0].pcolormesh(ed, ed, np.log10(np.maximum(H2["all"][1:, 1:].T/NP, 1e-6)), cmap="Greys"); plt.colorbar(pc, ax=ax[0], label="log10 pairs per pulsar per sky"); ax[0].plot([1e-4, 1], [1e-4, 1], "r:", lw=1)
    xc = np.sqrt(ec[:-1]*ec[1:])
    for v, col in (("all", "k"), ("twelve", "C0"), ("detectable", "C1")):
        q = np.array([COND[(v, b)][1][:5] if COND[(v, b)][0] >= 20 else [np.nan]*5 for b in range(NBC)]); ax[0].plot(xc, q[:, 2], "-", color=col if v != "all" else "r", lw=1.5, label=f"median, {v}")
        ax[1].fill_between(xc, q[:, 0], q[:, 4], color=col, alpha=0.12, lw=0); ax[1].plot(xc, q[:, 2], "-", color=col, label=v)
    ax[1].plot([1e-4, 1], [1e-4, 1], "r:", lw=1)
    for a_ in ax[:2]: a_.set_xscale("log"); a_.set_yscale("log"); a_.set_xlabel("share of its bin as an Earth term"); a_.set_ylabel("share of its bin as a pulsar term"); a_.legend(fontsize=7, frameon=False)
    ax[1].set_ylim(1e-5, 1)
    for v, col in (("all", "k"), ("le33", "0.5"), ("twelve", "C0")):
        ax[2].plot(THR, CN[(v, "earth")], "-", color=col, label=f"{v}: Earth terms"); ax[2].plot(THR, CN[(v, "pulsar")], "--", color=col, label=f"{v}: pulsar terms")
    ax[2].set_xscale("log"); ax[2].set_yscale("log"); ax[2].set_xlabel("share threshold"); ax[2].set_ylabel("binaries per pulsar above the threshold"); ax[2].legend(fontsize=7, frameon=False)
    plt.tight_layout(); plt.savefig(PF+"fig2_stacked.png", dpi=160); print("   wrote paper/fig2_stacked.png")
