# ================= JOB 55 -- corrected machine, natural skies, enlarged candidate pool ================
# Corrected machine: job54_common.Joint54(randph=True) (every candidate's pulsar term carries its own random phase).
# Enlarged pool: job50_common.collect50(cand_bg=300) (+ the 300 in-band sources loudest against timing noise + background).
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C, job52_common as H52, job54_common as H
os.chdir(C.J.BASE); os.makedirs("job55_data/parts", exist_ok=True)
ORA = [("on", "all", "oracle"), ("off", "all", "oracle")]; FUL = [("on", "all", "full"), ("off", "all", "full")]
BASE = dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", sky="natural")
SK = range(100, 300)
NL = (1, 2, 3, 5, 7, 12, 13, 20, 30, 60, 100, 300, "all")
CURVE = [(v, n, "t1") for v in ("ref", "A") for n in NL] + [("ref", n, t) for n in (12, 30, "all") for t in ("t10", "tinf")]
LAD30 = [(v, 30, "t1") for v in ("q1", "q2", "q2s", "off")]
RUNS = {"statbg": (dict(BASE, arms=FUL, cand_bg=300), ("stat",), None),
        "mainbg": (dict(BASE, arms=ORA, cand_bg=300), ("joint", list(dict.fromkeys(CURVE+LAD30))), "job55_data/parts/statbg"),
        "old13": (dict(BASE, arms=ORA), ("joint", [(v, 13, "t1") for v in ("ref", "A")]), "job53_data/parts/stat_nat")}


def work(task):
    name, j = task; kw, hk, rk = RUNS[name]; kw = dict(kw)
    fn = f"job55_data/parts/{name}_{j:03d}.pkl"
    if not os.path.exists(fn):
        t0 = time.time()
        if hk[0] == "stat": kw["hook"] = H52.Stat52(store=False)
        else:
            src = pickle.load(open(f"{rk}_{j:03d}.pkl", "rb"))[1]
            kw["hook"] = H.Joint54({d["sky"]: (d["cand"], d["arr_opt"]) for d in src}, hk[1], diag=True, randph=True)
        res = C.collect50([j], **kw)
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{name} sky {j}] {time.time()-t0:.0f} s", flush=True)
    return name


if __name__ == "__main__":
    nw = int(sys.argv[1]); names = sys.argv[2:]
    t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    for n in names:                                   # one run at a time (a joint run needs its ranking run finished)
        with mp.get_context("fork").Pool(nw) as pool:
            for k, name in enumerate(pool.imap_unordered(work, [(n, j) for j in SK])):
                if k % 20 == 0: print(f"[progress] {n} {k+1}/{len(SK)}, {time.time()-t0:.0f} s", flush=True)
        rec = []; info = []
        for j in SK:
            r_, i_ = pickle.load(open(f"job55_data/parts/{n}_{j:03d}.pkl", "rb")); rec += r_; info += i_
        rec.sort(key=lambda r: (r["sky"], r["psr"])); info.sort(key=lambda d: d["sky"])
        pickle.dump(dict(rec=rec, info=info), open(f"job55_data/run_{n}.pkl", "wb")); print(f"[{n}] records {len(rec)} skies {len(info)}", flush=True)
    print(f"TOTAL {time.time()-t0:.0f} s"); open("job55_logs/RUN_DONE", "w").write(time.ctime())
