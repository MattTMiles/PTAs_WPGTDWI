# ================= JOB 56 Part B2 -- corrected reference on holodeck skies =================
# Pattern of job55_run.py: ranking run (H52.Stat52, cand_bg=300), then joint run (job54_common.Joint54, randph=True).
#   JOB56_HOLO_UL=cut|raw python job56_holo_run.py NWORKERS T      (T = 45 or 15)
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C, job52_common as H52, job54_common as H
os.chdir(C.J.BASE)
ORA = [("on", "all", "oracle"), ("off", "all", "oracle")]; FUL = [("on", "all", "full"), ("off", "all", "full")]
BASE = dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", sky="holodeck", cand_bg=300)
SK = range(100, 140)                                    # sky j <-> realisation j-100
ARMS = [(v, 12, "t1") for v in ("q1", "q2", "off", "ref")] + [("ref", n, "t1") for n in (7, 13, 30)] + [("A", 12, "t1")]
TT = int(sys.argv[2]) if len(sys.argv) > 2 else 45
TAG = f"{C.HOLO_UL}_T{TT}"; PD = f"job56_data/holo_parts_{TAG}"; os.makedirs(PD, exist_ok=True)
if TT != 45: BASE.update(T=TT, noskip=True)


def work(task):
    name, j = task; kw = dict(BASE)
    fn = f"{PD}/{name}_{j:03d}.pkl"
    if not os.path.exists(fn):
        t0 = time.time()
        if name == "stat": kw.update(arms=FUL, hook=H52.Stat52(store=False))
        else:
            src = pickle.load(open(f"{PD}/stat_{j:03d}.pkl", "rb"))[1]
            kw.update(arms=ORA, hook=H.Joint54({d["sky"]: (d["cand"], d["arr_opt"]) for d in src}, ARMS, diag=True, randph=True))
        res = C.collect50([j], **kw)
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{name} sky {j}] {time.time()-t0:.0f} s  records {len(res[0])} info {len(res[1])}", flush=True)
    return name


if __name__ == "__main__":
    nw = int(sys.argv[1]); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s  {TAG}", flush=True)
    for n in ("stat", "joint"):
        with mp.get_context("fork").Pool(nw) as pool:
            for k, name in enumerate(pool.imap_unordered(work, [(n, j) for j in SK])):
                if k % 10 == 0: print(f"[progress] {n} {k+1}/{len(SK)}, {time.time()-t0:.0f} s", flush=True)
        rec = []; info = []
        for j in SK:
            r_, i_ = pickle.load(open(f"{PD}/{n}_{j:03d}.pkl", "rb")); rec += r_; info += i_
        rec.sort(key=lambda r: (r["sky"], r["psr"])); info.sort(key=lambda d: d["sky"])
        pickle.dump(dict(rec=rec, info=info), open(f"job56_data/holo_run_{n}_{TAG}.pkl", "wb")); print(f"[{n}] records {len(rec)} skies {len(info)}", flush=True)
    print(f"TOTAL {time.time()-t0:.0f} s", flush=True)
