# ================= JOB 59 -- runs (GPU).  100 ns for every pulsar, real array of 135 =================
#   /home/mattm/venvs/wheelgpu/bin/python job59_run.py NWORKERS SPAN SKY0 SKY1 [pat]
#   SPAN 45 | 20 | 15.  Ranking files are Job 58b's (job58b_data/parts_flat_B<SPAN>/stat_XXX.pkl); nothing there is rewritten.
#   Known sets fitted in one pass of the collector:
#     12, all   by the Job 58b ranking (Part 2)
#     com       the binaries with common-background array SNR >= 3 (Part 1; job59_common.com_snr2)
#   "pat": antenna patterns in the fit (Part 3), twelve known only.  Parts in job59_data/parts_<std|pat>_<SPAN>/.
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
from scipy.special import erf
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP, job58b_common as B, job59_common as J9
C = GP.C; os.chdir(C.J.BASE)
TALLY = ("q1", "q2", "q2s", "off")
if __name__ == "__main__":
    nw = int(sys.argv[1]); TT = int(sys.argv[2]); SK = range(int(sys.argv[3]), int(sys.argv[4])); PAT = len(sys.argv) > 5 and sys.argv[5] == "pat"
    TAG = f"{'pat' if PAT else 'std'}_{TT}"; PD = f"job59_data/parts_{TAG}"; os.makedirs(PD, exist_ok=True); os.makedirs("job59_logs", exist_ok=True)
    ARR = B.load_array("flat"); akw = {k: ARR[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); st = pickle.load(open(f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl", "rb"))[1][0]
        c2 = J9.com_snr2(st, ARR, j); n3 = int((c2 >= 9).sum()); n5 = int((c2 >= 25).sum()); t1 = time.time()
        tl = ("t1", "t10") if TT == 45 else ("t1",)
        if PAT: armsA = [("ref", 12, "t1")]; armsB = []
        else:
            armsA = [("ref", n, t) for n in (12, "all") for t in tl]
            armsB = [("ref", n3, t) for t in tl] + ([(v, n3, "t1") for v in TALLY] + [("ref", n3, "tinf")] if TT == 45 else [])
        hk = J9.Both(J9.Joint59({st["sky"]: (st["cand"], st["arr_opt"])}, armsA, diag_ns=((12, ""),)),
                     J9.Joint59({st["sky"]: (st["cand"], np.sqrt(np.maximum(c2, 0)))}, armsB) if (n3 > 0 and armsB) else None)
        kw = GP.base_kw(TT); kw.update(array=akw)
        res = GP.collect_gpu([j], hook=J9.Pat(hk) if PAT else hk, arms=GP.ORA, **kw)
        for r in res[0]:
            r["name"] = ARR["psr"][r["psr"]]; r["n3"] = n3; r["n5"] = n5
            if n3 == 0 and not PAT:        # empty known set: the prior decides (peak at the prior centre)
                s = r["pri"]; po = 1.0-erf(0.25/(np.sqrt(2)*s))/erf(3/np.sqrt(2))
                for (v, t) in [("ref", t) for t in tl] + ([(v, "t1") for v in TALLY] + [("ref", "tinf")] if TT == 45 else []):
                    r[f"w|{v}|com|{t}"] = bool(abs(r["Ltrue"]) > 0.25); r[f"m|{v}|com|{t}"] = float("nan"); r[f"po|{v}|com|{t}"] = float(po)
        for d in res[1]: d.update(n3=n3, n5=n5, com_snr=np.sqrt(np.sort(np.maximum(c2, 0))[::-1][:40]).astype(np.float32), n_ind=int((st["arr_bg"] >= 3).sum()), n_opt=int((st["arr_opt"] >= 3).sum()))
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TAG} sky {j}] count {t1-t0:.1f} s  fit {time.time()-t1:.0f} s  known(common) {n3}  records {len(res[0])}", flush=True)
        return j

    GP.preload(); t0 = time.time(); C.J.load(verbose=False)
    print(f"[load] {time.time()-t0:.0f} s  {TAG}  skies {SK[0]}-{SK[-1]}  workers {nw}", flush=True); t1 = time.time()
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(work, list(SK)))
    print(f"DONE {TAG} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job59_logs/DONE_{TAG}_{SK[0]}_{SK[-1]}", "w").write(time.ctime())
