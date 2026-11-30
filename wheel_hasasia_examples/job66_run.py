# ================= JOB 66 -- the paper run with the full pulsar-term template (GPU).  job61_run.py with job66_common.Joint66 =================
#   Changes from job61_run.py: the fit hook; parts in job66_data/; ranking files read from Job 61's (they do not depend on the fit);
#   arm A (unknown Earth terms removed) also at the other spans; windows 0.1, 0.5, 1, 2 pc for ref and A with the detectable set and the twelve loudest.
#   /home/mattm/venvs/wheelgpu/bin/python job66_run.py NWORKERS SPEC [SPEC ...]      SPEC = SPAN:SKY0:SKY1[:NPSR[:PAT]]   (one load, several configurations)
#   env JOB61_VAR  = main | s07 | s14 | raw | heavy     population (Job 57 variants; main = standard holodeck, upper-limit cut, faint background fixed)
#       NPSR = n (0 = the real 135)                     array resampled with replacement to n rows (job58b_common.resample)
#       PAT  = 1 | 0                                    antenna patterns on (default) / off, in the fit, the choice of known binaries and the count
#       JOB61_KIND = full | span | small                arms (default: full for main 45 yr with 135 pulsars and patterns, span for main at other spans, small otherwise)
#       JOB61_KIND = clean                              twelve loudest only: ref (realistic sky) and q1on (clean sky: known binaries + timing noise only, delay on); use JOB61_PDSFX=_clean
#                                                       (clean also stores Job 63's share histograms per pulsar: info j63_h, j63_c)
#       JOB66_ALL  = a,b | none                         "every candidate" only for skies a <= j < b / not at all (unset: every sky, as the 45- and 20-yr main runs)
#       JOB66_HSCALE = s                                strain of every binary and of the faint background times s (tag main_h<s>; own ranking files); JOB61_VAR=a24: job66_data/holo_a24 (regenerated at lower number density)
#       JOB61_VAR=ng: job66_data/holo_ng15 (job66_holo_gen.py: gsmf_phi0_log10 set by the NANOGrav 15-yr amplitude, new seeds).  JOB66_DIAGALL=1: the diagnostics for every N, not only twelve and the detectable set
#   Parts: job61_data/parts_<tag>_<SPAN>/{stat,joint}_XXX.pkl,  tag = VAR [+ _n<NPSR>] [+ _nopat]
#   Known sets, all ranked by the common-background array SNR (job61_common.com_snr2):
#     det (SNR >= 3), det5 (SNR >= 5), the N loudest for N = 1, 3, 7, 12, 30, 100, and every candidate ("all").
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")
VARN = os.environ.get("JOB61_VAR", "main")
_V = {"main": {}, "s07": dict(dir="job57_data/holo_s07"), "s14": dict(dir="job57_data/holo_s14"), "raw": dict(ul="raw"), "heavy": dict(dir=__import__("os").environ.get("JOB66_HEAVY_DIR", "job57_data/holo_heavy")), "a24": dict(dir="job66_data/holo_a24"), "ng": dict(dir=__import__("os").environ.get("JOB66_NG_DIR", "job66_data/holo_ng15")), "ngraw": dict(dir=__import__("os").environ.get("JOB66_NG_DIR", "job66_data/holo_ng15"), ul="raw"), "ngheavy": dict(dir="job66_data/holo_ng15_heavy")}[VARN]
if "dir" in _V: os.environ["JOB57_HOLO_DIR"] = os.path.join(WD, _V["dir"])
if "ul" in _V: os.environ["JOB56_HOLO_UL"] = _V["ul"]
import multiprocessing as mp
import numpy as np
from scipy.special import erf
sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M, job66_common as M66
import job63_common                      # registers H.VAR["q1on"] (clean sky, time delay on)
C = GP.C; os.chdir(C.J.BASE)
HS = float(os.environ.get("JOB66_HSCALE", "1"))        # every binary's strain and the faint background's strain times HS (powers times HS^2); upper-limit cut on the scaled strain
if HS != 1.0:
    _load0 = C.holodeck_load
    def _load_scaled(r, ul=None):
        h95 = C.NS["h95_of_f"]; C.NS["h95_of_f"] = lambda f: h95(f)/HS          # the upper-limit cut is applied to the scaled strain
        try: d = dict(_load0(r, ul))
        finally: C.NS["h95_of_f"] = h95
        for k in ("h", "amp_all", "hc_bg", "hc_ss"): d[k] = d[k]*HS
        for k in ("sea", "s45"): d[k] = d[k]*HS**2
        return d
    C.holodeck_load = _load_scaled
NL = (1, 3, 7, 12, 30, 100, "all"); TALLY = ("A", "q1", "q2", "q2s", "off"); SIGS = GP.SIGS; TW = 0.25
_WORK = None
def _call(j): return _WORK(j)


def run(nw, TT, SK, NPSR, PAT):
    global _WORK
    plain = VARN == "main" and not NPSR and PAT
    KIND = os.environ.get("JOB61_KIND", ("full" if TT == 45 else "span") if plain else "small")
    TAG = VARN+(f"_h{HS:g}" if HS != 1.0 else "")+(f"_n{NPSR}" if NPSR else "")+("" if PAT else "_nopat")+f"_{TT}"; PD = f"job66_data/parts_{TAG}"+os.environ.get("JOB61_PDSFX", ""); os.makedirs(PD, exist_ok=True); os.makedirs(f"job66_data/parts_{TAG}", exist_ok=True); os.makedirs("job66_logs", exist_ok=True)
    ARR0 = B.load_array("flat"); arr_for = lambda j: B.resample(ARR0, NPSR, j) if NPSR else ARR0
    ALL = os.environ.get("JOB66_ALL"); ALL = ALL if ALL in (None, "none") else tuple(int(x) for x in ALL.split(","))
    tl = ("t1", "t10", "tinf") if KIND == "full" else ("t1",)
    TOK = {"det": [("ref", t) for t in tl]+([(v, "t1") for v in TALLY] if KIND == "full" else [("off", "t1"), ("A", "t1")] if KIND == "span" else []), "det5": [("ref", t) for t in tl]}

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); arr = arr_for(j); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; kw = GP.base_kw(TT); kw.update(array=akw)
        s58 = f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl"; s61 = f"job61_data/parts_{TAG}/stat_{j:03d}.pkl"; sfn = s58 if (VARN == "main" and HS == 1.0 and not NPSR and os.path.exists(s58)) else s61 if os.path.exists(s61) else f"job66_data/parts_{TAG}/stat_{j:03d}.pkl"
        if not os.path.exists(sfn):
            r_ = GP.collect_gpu([j], hook=B.Stat58(store=False), arms=GP.FUL, **kw); pickle.dump(r_, open(sfn+".tmp", "wb")); os.replace(sfn+".tmp", sfn)
        st = pickle.load(open(sfn, "rb"))[1][0]
        c2 = M.com_snr2(st, arr, j, pat=PAT); snr = np.sqrt(np.maximum(c2, 0)); n3 = int((snr >= 3).sum()); n5 = int((snr >= 5).sum()); rep = {"det": n3, "det5": n5}; t1 = time.time()
        if KIND == "clean": sets = [12]
        elif KIND == "small": sets = [n for n in (n3, n5, 12) if n]
        else: sets = [n for n in (n3, n5) if n]+[n for n in NL if n != "all" or ALL is None or (ALL != "none" and ALL[0] <= j < ALL[1])]
        arms = [("ref", n, t) for n in sets for t in tl]
        if KIND == "full": arms += [(v, n, "t1") for n in (n3, 12) if n for v in TALLY]
        if KIND == "clean": arms = [("ref", 12, "t1"), ("q1on", 12, "t1")]
        if KIND == "span": arms += [(v, n, "t1") for n in (n3, 12) if n for v in ("off", "A")]
        arms = list(dict.fromkeys(arms)); sig_arms = list(dict.fromkeys(("ref", n, "t1") for n in (n3, 12) if n)) if KIND == "full" else []
        extra = [(v, n, "t1") for n in (n3, 12) if n for v in ("ref", "A")] if KIND != "clean" else []
        jh = M66.Joint66({st["sky"]: (st["cand"], snr)}, arms, diag_ns=((12, "@12"),)+(((n3, "@det"),) if n3 else ())+(tuple((n, f"@{n}") for n in NL if n not in (12, "all")) if os.environ.get("JOB66_DIAGALL") else ()), sig_arms=sig_arms, sigs=SIGS if sig_arms else (), extra=extra)
        hk = M.Pat61(job63_common.Multi(jh, job63_common.Stack63()) if KIND == "clean" else jh, pat=PAT)
        res = GP.collect_gpu([j], hook=hk, arms=GP.ORA, **kw)
        pa = lambda s: float(1.0-erf(TW/(np.sqrt(2)*s))/erf(3/np.sqrt(2)))
        for r in res[0]:
            r["name"] = arr["psr"][r["psr"]]; r["row"] = int(arr["row"][r["psr"]]) if "row" in arr else r["psr"]; r["n3"] = n3; r["n5"] = n5
            for tok, n in rep.items():
                if n == 0:                         # empty known set: the prior decides
                    for (v, t) in TOK[tok]: r[f"w|{v}|{tok}|{t}"] = bool(abs(r["Ltrue"]) > TW); r[f"po|{v}|{tok}|{t}"] = pa(r["pri"])
                    if tok == "det" and KIND == "full":
                        for s in SIGS: r[f"w|ref|det|t1|s{s:g}"] = bool(abs(r["Ltrue"]/r["pri"]*s) > TW); r[f"po|ref|det|t1|s{s:g}"] = pa(s)
                    continue
                for k in list(r.keys()):
                    p = k.split("|")
                    if len(p) >= 4 and p[0] in ("w", "po", "ww", "pw", "Lh") and p[2] == str(n): r["|".join(p[:2]+[tok]+p[3:])] = r[k]
                    if len(p) == 2 and p[0] == "Kco" and p[1] == str(n): r[f"Kco|{tok}"] = r[k]
        for d in res[1]:
            d.update(n3=n3, n5=n5, com_snr=np.sort(snr)[::-1][:120].astype(np.float32), n_ind=int((st["arr_bg"] >= 3).sum()), n_noise=int((st["arr_noise"] >= 3).sum()),
                     top12=st["cand"][np.argsort(snr)[::-1][:12]].copy(), top12_old=st["cand"][np.argsort(st["arr_opt"])[::-1][:12]].copy())
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TAG} sky {j}] stat+count {t1-t0:.1f} s  fit {time.time()-t1:.0f} s  detectable {n3} (at 5: {n5})  records {len(res[0])}", flush=True)
        return j

    t1 = time.time(); print(f"[start] {TAG}  kind {KIND}  skies {SK[0]}-{SK[-1]}  workers {nw}  patterns {'on' if PAT else 'off'}", flush=True)
    _WORK = work
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {TAG} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job66_logs/DONE_{TAG}_{SK[0]}_{SK[-1]}"+os.environ.get("JOB61_PDSFX", ""), "w").write(time.ctime())


if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s  population {VARN}", flush=True)
    for spec in sys.argv[2:]:
        p = spec.split(":"); run(nw, int(p[0]), range(int(p[1]), int(p[2])), int(p[3]) if len(p) > 3 else 0, (p[4] == "1") if len(p) > 4 else True)
