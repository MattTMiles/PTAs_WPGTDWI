# ================= JOB 58b -- headline on the real array, holodeck skies, GPU =================
#   /home/mattm/venvs/wheelgpu/bin/python job58b_run.py NWORKERS CONFIG SKY0 SKY1
#   CONFIG: B45 | B15 | C45 (Part C).  env JOB58B_NOISE=own|flat (default own); JOB58B_NPSR=n resamples the array to n rows (Part C)
# Ranking (Stat58) and joint fit (gpuport JointGPU) both through the GPU collector; parts in job58b_data/parts_<tag>/.
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP, job58b_common as B
C = GP.C; os.chdir(C.J.BASE)
NOISE = os.environ.get("JOB58B_NOISE", "own"); NPSR = int(os.environ.get("JOB58B_NPSR", "0"))
NL = (1, 3, 7, 12, 30, 100, "all", "det", "detopt"); KEY = (12, "det", "detopt", "all")
def arms_cfg(kind):
    if kind == "b45":
        return ([("ref", n, "t1") for n in NL] + [("ref", n, t) for n in KEY for t in ("t10", "tinf")] + [(v, n, "t1") for n in (12, "det") for v in ("q1", "q2", "q2s", "off", "A")]), [], ()
    if kind == "b15":
        return [("ref", n, "t1") for n in NL] + [(v, 12, "t1") for v in ("off", "A")], [], ()
    if kind == "c45":
        return [("ref", n, "t1") for n in (12, "det", "detopt")], [], ()
GP.arms_cfg = arms_cfg
CFG = {"B45": (45, "b45"), "B15": (15, "b15"), "B20": (20, "b15"), "C45": (45, "c45")}
if __name__ == "__main__":
    nw = int(sys.argv[1]); cfg = sys.argv[2]; SK = range(int(sys.argv[3]), int(sys.argv[4])); TT, KIND = CFG[cfg]
    TAG = f"{NOISE}_{cfg}" + (f"_n{NPSR}" if NPSR else ""); PD = f"job58b_data/parts_{TAG}"; os.makedirs(PD, exist_ok=True)
    ARR0 = B.load_array(NOISE)
    arr_for = lambda j: B.resample(ARR0, NPSR, j) if NPSR else ARR0

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); arr = arr_for(j); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}
        if not os.path.exists(f"{PD}/stat_{j:03d}.pkl"):
            kw = GP.base_kw(TT); kw.update(array=akw)
            r_ = GP.collect_gpu([j], hook=B.Stat58(store=False), arms=GP.FUL, **kw)
            pickle.dump(r_, open(f"{PD}/stat_{j:03d}.pkl.tmp", "wb")); os.replace(f"{PD}/stat_{j:03d}.pkl.tmp", f"{PD}/stat_{j:03d}.pkl")
        t1 = time.time()
        res = GP.run_joint(j, KIND, TT, GP.JointGPU, PD=PD, collect=GP.collect_gpu, array=akw)
        for r in res[0]:
            r["name"] = arr["psr"][r["psr"]]; r["row"] = int(arr["row"][r["psr"]]) if "row" in arr else r["psr"]; r["s14_us"] = float(arr["s14_us"][r["psr"]])
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TAG} sky {j}] stat {t1-t0:.0f} s  joint {time.time()-t1:.0f} s  records {len(res[0])}", flush=True)
        return j

    GP.preload(); t0 = time.time(); C.J.load(verbose=False)
    print(f"[load] {time.time()-t0:.0f} s  {TAG}  skies {SK[0]}-{SK[-1]}  workers {nw}  pulsars {NPSR or len(ARR0['psr'])}  sum nfac^2 {np.sum(ARR0['nfac']**2):.1f}", flush=True)
    t1 = time.time()
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(work, list(SK)))
    for n in ("stat", "joint"):
        rec = []; info = []
        for j in SK:
            r_, i_ = pickle.load(open(f"{PD}/{n}_{j:03d}.pkl", "rb")); rec += r_; info += i_
        pickle.dump(dict(rec=rec, info=info), open(f"job58b_data/run_{n}_{TAG}.pkl", "wb"))
    print(f"DONE {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job58b_logs/DONE_{TAG}", "w").write(time.ctime())
