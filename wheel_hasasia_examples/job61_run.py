# ================= JOB 61 -- the paper run (GPU).  One configuration; see job61_common.py =================
#   /home/mattm/venvs/wheelgpu/bin/python job61_run.py NWORKERS SPEC [SPEC ...]      SPEC = SPAN:SKY0:SKY1[:NPSR[:PAT]]   (one load, several configurations)
#   env JOB61_VAR  = main | s07 | s14 | raw | heavy     population (Job 57 variants; main = standard holodeck, upper-limit cut, faint background fixed)
#       NPSR = n (0 = the real 135)                     array resampled with replacement to n rows (job58b_common.resample)
#       PAT  = 1 | 0                                    antenna patterns on (default) / off, in the fit, the choice of known binaries and the count
#       JOB61_KIND = full | span | small                arms (default: full for main 45 yr with 135 pulsars and patterns, span for main at other spans, small otherwise)
#   Parts: job61_data/parts_<tag>_<SPAN>/{stat,joint}_XXX.pkl,  tag = VAR [+ _n<NPSR>] [+ _nopat]
#   Known sets, all ranked by the common-background array SNR (job61_common.com_snr2):
#     det (SNR >= 3), det5 (SNR >= 5), the N loudest for N = 1, 3, 7, 12, 30, 100, and every candidate ("all").
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")
VARN = os.environ.get("JOB61_VAR", "main")
_V = {"main": {}, "s07": dict(dir="job57_data/holo_s07"), "s14": dict(dir="job57_data/holo_s14"), "raw": dict(ul="raw"), "heavy": dict(dir="job57_data/holo_heavy")}[VARN]
if "dir" in _V: os.environ["JOB57_HOLO_DIR"] = os.path.join(WD, _V["dir"])
if "ul" in _V: os.environ["JOB56_HOLO_UL"] = _V["ul"]
import multiprocessing as mp
import numpy as np
from scipy.special import erf
sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M
C = GP.C; os.chdir(C.J.BASE)
NL = (1, 3, 7, 12, 30, 100, "all"); TALLY = ("A", "q1", "q2", "q2s", "off"); SIGS = GP.SIGS; TW = 0.25
_WORK = None
def _call(j): return _WORK(j)


def run(nw, TT, SK, NPSR, PAT):
    global _WORK
    plain = VARN == "main" and not NPSR and PAT
    KIND = os.environ.get("JOB61_KIND", ("full" if TT == 45 else "span") if plain else "small")
    TAG = VARN+(f"_n{NPSR}" if NPSR else "")+("" if PAT else "_nopat")+f"_{TT}"; PD = f"job61_data/parts_{TAG}"+os.environ.get("JOB61_PDSFX", ""); os.makedirs(PD, exist_ok=True); os.makedirs("job61_logs", exist_ok=True)
    ARR0 = B.load_array("flat"); arr_for = lambda j: B.resample(ARR0, NPSR, j) if NPSR else ARR0
    tl = ("t1", "t10", "tinf") if KIND == "full" else ("t1",)
    TOK = {"det": [("ref", t) for t in tl]+([(v, "t1") for v in TALLY] if KIND == "full" else [("off", "t1")] if KIND == "span" else []), "det5": [("ref", t) for t in tl]}

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); arr = arr_for(j); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; kw = GP.base_kw(TT); kw.update(array=akw)
        s58 = f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl"; sfn = s58 if (VARN == "main" and not NPSR and os.path.exists(s58)) else f"{PD}/stat_{j:03d}.pkl"
        if not os.path.exists(sfn):
            r_ = GP.collect_gpu([j], hook=B.Stat58(store=False), arms=GP.FUL, **kw); pickle.dump(r_, open(sfn+".tmp", "wb")); os.replace(sfn+".tmp", sfn)
        st = pickle.load(open(sfn, "rb"))[1][0]
        c2 = M.com_snr2(st, arr, j, pat=PAT); snr = np.sqrt(np.maximum(c2, 0)); n3 = int((snr >= 3).sum()); n5 = int((snr >= 5).sum()); rep = {"det": n3, "det5": n5}; t1 = time.time()
        if KIND == "small": sets = [n for n in (n3, n5, 12) if n]
        else: sets = [n for n in (n3, n5) if n]+list(NL)
        arms = [("ref", n, t) for n in sets for t in tl]
        if KIND == "full": arms += [(v, n, "t1") for n in (n3, 12) if n for v in TALLY]
        if KIND == "span": arms += [("off", n, "t1") for n in (n3, 12) if n]
        arms = list(dict.fromkeys(arms)); sig_arms = list(dict.fromkeys(("ref", n, "t1") for n in (n3, 12) if n)) if KIND == "full" else []
        hk = M.Pat61(M.Joint61({st["sky"]: (st["cand"], snr)}, arms, diag_ns=((12, "@12"),)+(((n3, "@det"),) if n3 else ()), sig_arms=sig_arms, sigs=SIGS if sig_arms else ()), pat=PAT)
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
                    if len(p) >= 4 and p[0] in ("w", "po") and p[2] == str(n): r["|".join(p[:2]+[tok]+p[3:])] = r[k]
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
    print(f"DONE {TAG} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job61_logs/DONE_{TAG}_{SK[0]}_{SK[-1]}", "w").write(time.ctime())


if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s  population {VARN}", flush=True)
    for spec in sys.argv[2:]:
        p = spec.split(":"); run(nw, int(p[0]), range(int(p[1]), int(p[2])), int(p[3]) if len(p) > 3 else 0, (p[4] == "1") if len(p) > 4 else True)
