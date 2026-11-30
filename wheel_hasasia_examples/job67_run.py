# ================= JOB 67 -- runner.  job66_run.py's sky set-up with job67_common.Joint67 as the fit =================
#   /home/mattm/venvs/wheelgpu/bin/python job67_run.py NWORKERS SPAN:SKY0:SKY1 [...]        parts: job67_data/parts_<SPAN>/joint_XXX.pkl
#   Known sets: the detectable set (common-background SNR >= 3) and the twelve loudest; arm "ref", timing x1, antenna patterns on, 135 pulsars at 100 ns.
#   env JOB67_FITS = comma list of fits (default all: bin,neg,wt,time,timeb,tm);  JOB67_SFX = suffix of the parts directory
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")
import multiprocessing as mp
import numpy as np
from scipy.special import erf
sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M, job67_common as M67
C = GP.C; os.chdir(C.J.BASE); TW = 0.25
FITS = tuple(os.environ.get("JOB67_FITS", ",".join(M67.FITS)).split(",")); SFX = os.environ.get("JOB67_SFX", "")
#   Job 67b: JOB67_FITS may name sm1,sm1tm,sm2,sm3 (sm2, sm3 need job67_data/pop_spec.pkl from job67_spec.py);  JOB67_COMMON=1: Earth-term phases shared by all pulsars
#   JOB67_NPSR=n: stop after the first n pulsars of the sky and print their records, nothing saved (tests);  JOB67_CPU=1: NumPy in place of CuPy (tests; far too slow for a run)
COMMON = bool(os.environ.get("JOB67_COMMON")); NPSR = int(os.environ.get("JOB67_NPSR", "0")); CPU = bool(os.environ.get("JOB67_CPU"))
if CPU:
    class _NP:
        def __getattr__(self, k): return getattr(np, k)
        asnumpy = staticmethod(np.asarray)
        def get_default_memory_pool(self):
            class P: free_all_blocks = staticmethod(lambda: None)
            return P()
    GP._CP = _NP(); GP._POOL_SET = True; GP.preload = lambda: GP._CP
_WORK = None
class _First:
    def __init__(self, inner, n): self.inner = inner; self.n = n
    def sky(self, loc): return self.inner.sky(loc)
    def psr(self, loc):
        if loc["i"] >= self.n: print("stopped after", self.n, "pulsars", flush=True); os._exit(0)
        o = self.inner.psr(loc); print({k: (np.round(v, 4) if isinstance(v, (float, np.ndarray)) else v) for k, v in o.items() if k[:2] in ("w|", "po", "ch", "dg")}, flush=True); return o
def _call(j): return _WORK(j)


def run(nw, TT, SK):
    global _WORK
    PD = f"job67_data/parts_{TT}{SFX}"; os.makedirs(PD, exist_ok=True); os.makedirs("job67_logs", exist_ok=True); ARR = B.load_array("flat")
    POP = pickle.load(open("job67_data/pop_spec.pkl", "rb")) if {"sm2", "sm3"} & set(FITS) else None; pop = {l: POP[(TT, l)] for l in ("det", "12")} if POP else None

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); akw = {k: ARR[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; kw = GP.base_kw(TT); kw.update(array=akw)
        s58 = f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl"; s61 = f"job61_data/parts_main_{TT}/stat_{j:03d}.pkl"; sfn = s58 if os.path.exists(s58) else s61
        st = pickle.load(open(sfn, "rb"))[1][0]
        snr = np.sqrt(np.maximum(M.com_snr2(st, ARR, j, pat=True), 0)); n3 = int((snr >= 3).sum())
        hk = M.Pat61(M67.Joint67({st["sky"]: (st["cand"], snr)}, [n for n in (n3, 12) if n], C.NS["YR_S"], fits=FITS, common=COMMON, pop=pop), pat=True)
        if NPSR: hk = _First(hk, NPSR)
        res = (C.collect50 if CPU else GP.collect_gpu)([j], hook=hk, arms=GP.ORA, **kw)
        pa = lambda s: float(1.0-erf(TW/(np.sqrt(2)*s))/erf(3/np.sqrt(2)))
        for r in res[0]:
            r["name"] = ARR["psr"][r["psr"]]; r["n3"] = n3
            for ft in ("d66",)+FITS:
                if n3 == 0: r[f"w|{ft}|det"] = bool(abs(r["Ltrue"]) > TW); r[f"po|{ft}|det"] = pa(r["pri"]); r[f"Lh|{ft}|det"] = float("nan")
                else:
                    for q in ("w", "po", "Lh"): r[f"{q}|{ft}|det"] = r[f"{q}|{ft}|{min(n3, r['nC'])}"]
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TT} yr sky {j}] {time.time()-t0:.0f} s  detectable {n3}  records {len(res[0])}", flush=True)
        return j

    t1 = time.time(); print(f"[start] {TT} yr  skies {SK[0]}-{SK[-1]}  workers {nw}  fits {FITS}", flush=True)
    _WORK = work
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {TT} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job67_logs/DONE_{TT}_{SK[0]}_{SK[-1]}{SFX}", "w").write(time.ctime())


if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    for spec in sys.argv[2:]:
        p = spec.split(":"); run(nw, int(p[0]), range(int(p[1]), int(p[2])))
