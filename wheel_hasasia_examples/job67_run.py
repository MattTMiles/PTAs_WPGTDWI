# ================= JOB 67 -- runner.  job66_run.py's sky set-up with job67_common.Joint67 as the fit =================
#   /home/mattm/venvs/wheelgpu/bin/python job67_run.py NWORKERS SPAN:SKY0:SKY1 [...]        parts: job67_data/parts_<SPAN>/joint_XXX.pkl
#   Known sets: the detectable set (common-background SNR >= 3) and the twelve loudest; arm "ref", timing x1, antenna patterns on, 135 pulsars at 100 ns.
#   env JOB67_FITS = comma list of fits (default all: bin,neg,wt,time,timeb,tm);  JOB67_SFX = suffix of the parts directory
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
WD = "/home/mattm/projects/HSYMT/wheel_hasasia_examples"
import multiprocessing as mp
import numpy as np
from scipy.special import erf
sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M, job67_common as M67
C = GP.C; os.chdir(C.J.BASE); TW = 0.25
FITS = tuple(os.environ.get("JOB67_FITS", ",".join(M67.FITS)).split(",")); SFX = os.environ.get("JOB67_SFX", "")
_WORK = None
def _call(j): return _WORK(j)


def run(nw, TT, SK):
    global _WORK
    PD = f"job67_data/parts_{TT}{SFX}"; os.makedirs(PD, exist_ok=True); os.makedirs("job67_logs", exist_ok=True); ARR = B.load_array("flat")

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); akw = {k: ARR[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; kw = GP.base_kw(TT); kw.update(array=akw)
        s58 = f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl"; s61 = f"job61_data/parts_main_{TT}/stat_{j:03d}.pkl"; sfn = s58 if os.path.exists(s58) else s61
        st = pickle.load(open(sfn, "rb"))[1][0]
        snr = np.sqrt(np.maximum(M.com_snr2(st, ARR, j, pat=True), 0)); n3 = int((snr >= 3).sum())
        hk = M.Pat61(M67.Joint67({st["sky"]: (st["cand"], snr)}, [n for n in (n3, 12) if n], C.NS["YR_S"], fits=FITS), pat=True)
        res = GP.collect_gpu([j], hook=hk, arms=GP.ORA, **kw)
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
