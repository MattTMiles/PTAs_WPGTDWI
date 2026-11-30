# ================= JOB 65 -- the Job 61 fits with "right" and "certified" under several windows (GPU) =================
#   /home/mattm/venvs/wheelgpu/bin/python job65_run.py NWORKERS SPAN [SPAN ...]     skies 100-299 (env JOB65_SKIES=a,b); parts job65_data/parts_<SPAN>/sky_XXX.pkl
# Configuration of job61_run.py (main, patterns on, timing x1).  Known sets: detectable (common-background SNR >= 3) and the twelve loudest.
# Arms: 45 yr: ref, q1, q2, off (the first four tally steps read q1, q2, off, ref);  other spans: ref.
# Windows, all in one pass over the same posterior:
#   fixed     0.1, 0.25, 0.5, 1, 2 pc on Job 61's grid (job59_common.Group59's rule: grid points within floor(w / step) of the tallest peak)
#   phase     w = dphi_max / kappa_max, dphi_max = pi/2 and pi/4, kappa_max = the largest kappa among the pulsar's known binaries in the
#             arm's state (retarded for ref; Earth frequency for q1, q2, off) = (dphi_max / 2 pi) x the shortest peak spacing 2 pi / kappa.
#             If the pi/4 window is under two steps of Job 61's grid, both phase windows are evaluated on a refined grid (step = pi/4 window / 4;
#             truth moved to the nearest point of that grid, same random draws).
# Stored per arm "var|n|t1":  di (peak minus truth, grid steps), dL (step, pc), po[5] (probability outside each fixed window), nw[5] (window in steps),
#   pw[2] (phase windows, pc), dip, dLp, nwp[2], pp[2] (the same for the phase windows), fine (refined grid used), cap (grid capped).
# Per known set n: sp|n (peak spacing 2 pi / kappa of each known binary, retarded, pc), rho|n (matched-filter SNR of its pulsar term against the fit's noise, as Job 64).
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import gpuport_common as GP, job54_common as H, job58b_common as B58, job61_common as M
from job64_run import stat_of
C = GP.C; os.chdir(C.J.BASE)
FIX = (0.1, 0.25, 0.5, 1.0, 2.0); DPHI = (np.pi/2, np.pi/4); VARS = {45: ("ref", "q1", "q2", "off")}
steps = lambda w, dL: int(np.floor(w/dL+1e-9))


def grid_dl(dL, sd):
    """gpuport_common.grid_gpu with the step given"""
    N = int(2**np.ceil(np.log2(max(12.0*sd/dL, 2**15)))); capped = False
    if N > H.NCAP:
        N = H.NCAP
        if N*dL < 6.0*sd*1.001: dL = 6.0*sd*1.001/N; capped = True
    return dict(dL=dL, N=N, dk=2*np.pi/(N*dL), M=min(int(np.floor(6*sd/dL))+1, N), L0=-3.0*sd, capped=capped)


class Group65(GP._Group):
    def solve(self, n, d, Pun, nws):
        cp = self.cp; N = self.N; M = self.M; ck = self.ck[:n]; q = self.q[:n]
        W = 2.0*(ck @ (cp.conj(d)/Pun))*self.ph0[:n]
        cw = ck/cp.sqrt(Pun)[None, :]; Gp = (cw @ cp.conj(cw).T)*self.ph[:n, :n]
        buf = cp.zeros(2*N); GP._scatter()(q, W, 1.0, buf); GP._scatter()(self.dq[:n, :n], Gp, -1.0, buf)
        S = cp.fft.ifft(buf.view(cp.complex128), norm="forward").real[:M]+self.pr
        i0 = cp.argmax(S); dist = cp.abs(self.idx-i0); e = cp.exp(S-S.max()); tot = e.sum()
        return cp.stack([i0.astype(cp.float64)]+[cp.where(dist > w, e, 0.0).sum()/tot for w in nws])

    def run(self, B, G, arms, nn, NWS):
        cp = self.cp; SU = [H.setup(B, G, var, nn(n_), tl)[:2] for (var, n_, tl) in arms]
        dG = cp.asarray(np.array([s_[0] for s_ in SU])); PG = cp.asarray(np.array([s_[1] for s_ in SU]))
        return [cp.asnumpy(self.solve(nn(a[1]), dG[k], PG[k], NWS[k])) for k, a in enumerate(arms)]


class Joint65:
    def __init__(self, rank, arms, diag_ns=()): self.rank = rank; self.arms = list(arms); self.diag_ns = tuple(diag_ns); self._cache = {}

    def sky(self, loc):
        self._cache.clear(); GP.cupy().get_default_memory_pool().free_all_blocks(); return {}

    def psr(self, loc):
        VAR = H.VAR; i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i]); f32 = np.float32
        need = {VAR[v][k] for (v, _, _) in self.arms for k in (0, 1)} | {"on"}
        B = GP.build_gpu(loc, self.rank[loc["j"]], need, self._cache); nC = B["nC"]; ST = B["ST"]; out = {"nC": int(nC)}
        B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, nC)
        nn = lambda n_: min(n_, nC); ckG = {}
        for kst in sorted({VAR[a[0]][0] for a in self.arms}, reverse=True):
            mine = [a for a in self.arms if VAR[a[0]][0] == kst]; D = ST[kst]; assert all(VAR[a[0]][1] == kst for a in mine)
            Gd = GP.grid_gpu(D["kap"], sd); dL = Gd["dL"]; it = int(np.clip(np.rint((Lt-Gd["L0"])/dL), 0, Gd["M"]-1)); Lts = Gd["L0"]+dL*it
            G = H.phasors(dict(B, ST={kst: D}), Gd, Lts)
            grp = Group65(B, Gd, G, kst, sd, max(nn(a[1]) for a in mine), ckG); NWS = []; PW = []; fine_n = {}
            for a in mine:
                wp = np.array(DPHI)/float(D["kap"][:nn(a[1])].max()); fine = bool(wp[1] < 2*dL); PW.append(wp)
                if fine: fine_n.setdefault(nn(a[1]), []).append(a)
                NWS.append([steps(w, dL) for w in FIX]+([] if fine else [steps(w, dL) for w in wp]))
            for a, wp, nws, r in zip(mine, PW, NWS, grp.run(B, G, mine, nn, NWS)):
                name = "|".join(str(x) for x in a); di = int(r[0])-it
                out["di|"+name] = di; out["dL|"+name] = float(dL); out["po|"+name] = r[1:6].astype(np.float64); out["nw|"+name] = np.array(nws[:5]); out["pw|"+name] = wp
                out["cap|"+name] = bool(Gd["capped"]); out["fine|"+name] = len(nws) == 5
                if len(nws) > 5: out["dip|"+name] = di; out["dLp|"+name] = float(dL); out["nwp|"+name] = np.array(nws[5:]); out["pp|"+name] = r[6:8].astype(np.float64)
            del grp
            for n, al in fine_n.items():
                wp = np.array(DPHI)/float(D["kap"][:n].max()); G2d = grid_dl(wp[1]/4.0, sd); d2 = G2d["dL"]
                it2 = int(np.clip(np.rint((Lt-G2d["L0"])/d2), 0, G2d["M"]-1)); G2 = H.phasors(dict(B, ST={kst: D}), G2d, G2d["L0"]+d2*it2)
                grp = Group65(B, G2d, G2, kst, sd, n, ckG); nws = [steps(w, d2) for w in wp]
                for a, r in zip(al, grp.run(B, G2, al, nn, [nws]*len(al))):
                    name = "|".join(str(x) for x in a)
                    out["dip|"+name] = int(r[0])-it2; out["dLp|"+name] = float(d2); out["nwp|"+name] = np.array(nws); out["pp|"+name] = r[1:3].astype(np.float64); out["cap|"+name] = bool(G2d["capped"])
                del grp, G2
        D = ST["on"]
        for n_ in self.diag_ns:
            n = nn(n_)
            if n < 1: continue
            Pun = (B["cumPE"][-1]-B["cumPE"][n]+B["PEn"])+(D["cumPP"][-1]-D["cumPP"][n]+D["PPn"])+B["seab"]+B["Nb"]
            out[f"sp|{n_}"] = (2*np.pi/D["kap"][:n]).astype(np.float64); out[f"rho|{n_}"] = np.sqrt(2.0*(D["cP"][:n]**2/Pun[None, :]).sum(1)).astype(f32)
        GP.cupy().get_default_memory_pool().free_all_blocks()
        return out


_WORK = None
def _call(j): return _WORK(j)


def run(nw, TT, SK):
    global _WORK
    PD = f"job65_data/parts_{TT}"; os.makedirs(PD, exist_ok=True); os.makedirs("job65_logs", exist_ok=True); arr = B58.load_array("flat"); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}

    def work(j):
        fn = f"{PD}/sky_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); st = stat_of(TT, j); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, j), 0)); n3 = int((snr >= 3).sum()); kw = GP.base_kw(TT); kw.update(array=akw)
        sets = [n for n in dict.fromkeys((n3, 12)) if n]; arms = [(v, n, "t1") for v in VARS.get(TT, ("ref",)) for n in sets]
        hk = M.Pat61(Joint65({st["sky"]: (st["cand"], snr)}, arms, diag_ns=sets))
        rec, info = GP.collect_gpu([j], hook=hk, arms=GP.ORA, **kw)
        out = [dict(sky=r["sky"], psr=r["psr"], pri=r["pri"], Ltrue=r["Ltrue"], n3=n3, name=arr["psr"][r["psr"]], **{k: v for k, v in r.items() if k.split("|")[0] in ("di", "dL", "po", "nw", "pw", "cap", "fine", "dip", "dLp", "nwp", "pp", "sp", "rho")}) for r in rec]
        pickle.dump(out, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TT} yr sky {j}] {time.time()-t0:.0f} s  detectable {n3}", flush=True); return j

    _WORK = work; t1 = time.time(); print(f"[start] {TT} yr, skies {SK[0]}-{SK[-1]}, workers {nw}", flush=True)
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {TT} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job65_logs/DONE_{TT}_{SK[0]}_{SK[-1]}", "w").write(time.ctime())


if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    s0, s1 = (int(x) for x in os.environ.get("JOB65_SKIES", "100,300").split(","))
    for T in sys.argv[2:]: run(nw, int(T), range(s0, s1))
