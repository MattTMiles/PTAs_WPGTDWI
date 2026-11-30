# ================= JOB 64 Part 2 -- the Job 61 headline fits with each pulsar's prior width replaced by sigma_eff (GPU) =================
#   /home/mattm/venvs/wheelgpu/bin/python job64_part2.py NWORKERS SPAN [SPAN ...]     skies 100-299; parts job64_data/parts2_<SPAN>/sky_XXX.pkl
# sigma_eff = (sigma_d^-2 + sum_k sigma_L,f,k^-2)^-1/2 from Part 1 (job64_data/parts_<SPAN>), separately for the detectable set and the twelve loudest.
# As in Job 61's prior-width slices (job61_common.Joint61), the truth keeps its place in units of the width: L_true -> L_true * sigma_eff / sigma_d,
# i.e. the truth is a fair draw from the narrower prior.  Everything else is job61_run.py (main, patterns on, arm ref, timing x1).
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
from scipy.special import erf
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M
from job64_run import stat_of
C = GP.C; os.chdir(C.J.BASE); TW = 0.25
pa = lambda s: float(1.0-erf(TW/(np.sqrt(2)*s))/erf(3/np.sqrt(2)))


class Narrow:
    """one Joint61 per known set, each given its own prior width"""
    def __init__(self, rank, sets, seff):
        self.sets = [(tag, n) for tag, n in sets if n >= 1]; self.seff = seff; self.inner = {tag: M.Joint61(rank, [("ref", n, "t1")]) for tag, n in self.sets}
        cache = {}
        for h in self.inner.values(): h._cache = cache
    def sky(self, loc):
        for h in self.inner.values(): h.sky(loc)
        return {}
    def psr(self, loc):
        i = loc["i"]; sd = float(loc["pri"][i]); out = {}
        for tag, n in self.sets:
            se = max(float(self.seff[tag][i]), 0.05); l2 = dict(loc); pri = np.array(loc["pri"], float); pri[i] = se; l2["pri"] = pri; l2["Lt"] = loc["Lt"]*se/sd
            r = self.inner[tag].psr(l2); out[f"w|{tag}"] = r[f"w|ref|{n}|t1"]; out[f"po|{tag}"] = r[f"po|ref|{n}|t1"]; out[f"seff|{tag}"] = se
        return out


_WORK = None
def _call(j): return _WORK(j)


def run(nw, TT, SK):
    global _WORK
    PD = f"job64_data/parts2_{TT}"; os.makedirs(PD, exist_ok=True); arr = B.load_array("flat"); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}

    def work(j):
        fn = f"{PD}/sky_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); st = stat_of(TT, j); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, j), 0)); n3 = int((snr >= 3).sum()); kw = GP.base_kw(TT); kw.update(array=akw)
        p1, i1 = pickle.load(open(f"job64_data/parts_{TT}/sky_{j:03d}.pkl", "rb")); assert i1["n3"] == n3 and [r["psr"] for r in p1] == list(range(len(p1)))
        def se_(r, tag, rmin):          # rmin = 0: every known binary (the brief); rmin = 3: only pulsar terms with rho >= 3 in this pulsar
            if f"c_sLf|{tag}" not in r: return r["pri"]
            return (r["pri"]**-2+np.sum((r[f"c_rho|{tag}"] >= rmin)/r[f"c_sLf|{tag}"]**2))**-0.5
        seff = {tag+sfx: np.array([se_(r, tag, rmin) for r in p1]) for tag in ("det", "12") for sfx, rmin in (("", 0.0), ("_r3", 3.0))}
        hk = M.Pat61(Narrow({st["sky"]: (st["cand"], snr)}, (("det", n3), ("12", 12), ("det_r3", n3), ("12_r3", 12)), seff))
        rec, info = GP.collect_gpu([j], hook=hk, arms=GP.ORA, **kw); out = []
        for r in rec:
            o = dict(sky=r["sky"], psr=r["psr"], pri=r["pri"], Ltrue=r["Ltrue"], **{k: v for k, v in r.items() if k.split("|")[0] in ("w", "po", "seff") and len(k.split("|")) == 2})
            if n3 == 0:                                                                                                    # empty known set: the prior decides (job61_run.py)
                for t_ in ("det", "det_r3"): o["w|"+t_] = bool(abs(r["Ltrue"]) > TW); o["po|"+t_] = pa(r["pri"]); o["seff|"+t_] = r["pri"]
            out.append(o)
        pickle.dump(out, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TT} yr sky {j}] {time.time()-t0:.0f} s  detectable {n3}", flush=True); return j

    _WORK = work; t1 = time.time(); print(f"[start] part 2, {TT} yr, skies {SK[0]}-{SK[-1]}, workers {nw}", flush=True)
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE2 {TT} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job64_logs/DONE2_{TT}_{SK[0]}_{SK[-1]}", "w").write(time.ctime())


if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    s0, s1 = (int(x) for x in os.environ.get("JOB64_SKIES", "100,300").split(","))
    for T in sys.argv[2:]: run(nw, int(T), range(s0, s1))
