# ================= JOB 63 -- runs over the 200 skies (GPU): outcome of the twelve-known fit in clean and realistic skies, and the share histograms =================
#   /home/mattm/venvs/wheelgpu/bin/python job63_run.py NWORKERS SPAN [SPAN ...]        skies 100-299; parts job63_data/parts_<SPAN>/sky_XXX.pkl
# Arms, twelve loudest known, timing x1: ref (realistic), q1 (clean, tally step 1: time delay off), q1on (clean, time delay on).
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M, job63_common as J
C = GP.C; os.chdir(C.J.BASE); ARMS = [("ref", 12, "t1"), ("q1", 12, "t1"), ("q1on", 12, "t1")]
def stat_of(TT, j):
    for f in (f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl", f"job61_data/parts_main_{TT}/stat_{j:03d}.pkl"):
        if os.path.exists(f): return pickle.load(open(f, "rb"))[1][0]
    raise FileNotFoundError(f"ranking file for {TT} yr sky {j}")
_WORK = None
def _call(j): return _WORK(j)
def run(nw, TT, SK):
    global _WORK
    PD = f"job63_data/parts_{TT}"; os.makedirs(PD, exist_ok=True); os.makedirs("job63_logs", exist_ok=True); arr = B.load_array("flat"); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}
    def work(j):
        fn = f"{PD}/sky_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); st = stat_of(TT, j); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, j), 0)); kw = GP.base_kw(TT); kw.update(array=akw)
        hk = M.Pat61(J.Multi(M.Joint61({st["sky"]: (st["cand"], snr)}, ARMS, diag_ns=((12, "@12"),)), J.Stack63()))
        rec, info = GP.collect_gpu([j], hook=hk, arms=GP.ORA, **kw)
        keep = ("sky", "psr", "pri", "Ltrue", "L_pc", "Lt_grid", "j_dL", "Kco|12", "d_bun@12", "d_bunE@12", "d_kap@12")
        out = [dict({k: r[k] for k in keep if k in r}, name=arr["psr"][r["psr"]], **{k: v for k, v in r.items() if k[:2] in ("w|", "po")}) for r in rec]
        pickle.dump((out, dict(sky=j, h=info[0]["j63_h"], c=info[0]["j63_c"], n3=int((snr >= 3).sum()), top12=st["cand"][np.argsort(snr)[::-1][:12]].copy())), open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TT} yr sky {j}] {time.time()-t0:.0f} s", flush=True); return j
    _WORK = work; t1 = time.time(); print(f"[start] {TT} yr, skies {SK[0]}-{SK[-1]}, workers {nw}", flush=True)
    with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {TT} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job63_logs/DONE_{TT}", "w").write(time.ctime())
if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    s0, s1 = (int(x) for x in os.environ.get("JOB63_SKIES", "100,300").split(","))
    for T in sys.argv[2:]: run(nw, int(T), range(s0, s1))
