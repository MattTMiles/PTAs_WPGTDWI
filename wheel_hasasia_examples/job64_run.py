# ================= JOB 64 -- distance information in the frequency drift of the known binaries' pulsar terms (GPU for the noise sums) =================
#   /home/mattm/venvs/wheelgpu/bin/python job64_run.py NWORKERS SPAN [SPAN ...]     skies 100-299 (env JOB64_SKIES=a,b); parts job64_data/parts_<SPAN>/sky_XXX.pkl
# Configuration of Job 61 (job61_run.py, main): holodeck skies, the real 135 pulsars, 100 ns, antenna patterns, known sets ranked by the
# common-background SNR.  Nothing is fitted: for every (known binary, pulsar) the hook stores
#   rho     matched-filter SNR of the pulsar term against the fit's noise:  rho^2 = 2 sum_bins cP^2 / Pun   (the fit's likelihood is
#           exp(-|d - m|^2 / Pun) per bin, job54_common.setup / stat_fft; for white noise this is the usual A^2 N / (2 sigma^2))
#   dfb     [f_P(L_cat + 3 sigma_d) - f_P(L_cat - 3 sigma_d)] * T, full chirp formula job50_common.f_ret
#   dfdL    d f_P / dL at L_cat (analytic derivative of f_ret) [Hz / pc]
#   sLf     sigma_f / |dfdL|,  sigma_f = sqrt(6) / (2 pi T rho)  [pc]
import os, sys, time, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import gpuport_common as GP, job58b_common as B, job61_common as M
C = GP.C; os.chdir(C.J.BASE)


def stat_of(TT, j):
    for f in (f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl", f"job61_data/parts_main_{TT}/stat_{j:03d}.pkl"):
        if os.path.exists(f): return pickle.load(open(f, "rb"))[1][0]
    raise FileNotFoundError(f"ranking file for {TT} yr sky {j}")


class Chirp64:
    def __init__(self, rank, sets): self.rank = rank; self.sets = sets; self._cache = {}
    def sky(self, loc):
        self._cache.clear(); GP.cupy().get_default_memory_pool().free_all_blocks(); return {}
    def psr(self, loc):
        i = loc["i"]; sd = float(loc["pri"][i]); Lpc = float(loc["Lpc"]); Cc = loc["C"]; Ts = loc["Ts"]; cand = loc["cand"]
        Bd = GP.build_gpu(loc, self.rank[loc["j"]], {"on"}, self._cache); D = Bd["ST"]["on"]; order = Bd["order"]; out = {}
        for tag, n_ in self.sets:
            n = min(int(n_), Bd["nC"])
            if n < 1: continue
            Pun = (Bd["cumPE"][-1]-Bd["cumPE"][n]+Bd["PEn"])+(D["cumPP"][-1]-D["cumPP"][n]+D["PPn"])+Bd["seab"]+Bd["Nb"]     # job54_common.setup, "ref", t1
            rho = np.sqrt(2.0*(D["cP"][:n]**2/Pun[None, :]).sum(1)); c = cand[order[:n]]
            fE = loc["f2"][c]; tc = np.maximum(loc["tc_all"][c], 1e-9); g = (1.0-np.cos(loc["mu_all"][c]))/Cc
            fr = lambda L: C.f_ret(fE, tc, np.maximum(L, 0.0)*g)
            dfb = (fr(Lpc+3*sd)-fr(Lpc-3*sd))*Ts; fP = fr(Lpc)
            dfdL = -0.375*fE*(1.0+Lpc*g/tc)**(-11.0/8.0)*g/tc
            sLf = np.sqrt(6.0)/(2*np.pi*Ts*np.maximum(rho, 1e-300))/np.maximum(np.abs(dfdL), 1e-300)
            assert np.allclose(fP, D["fP"][:n], rtol=1e-12)
            for k, v in (("rho", rho), ("dfb", dfb), ("dfdL", dfdL), ("sLf", sLf), ("fE", fE), ("fP", fP), ("tc", tc), ("src", c)): out[f"c_{k}|{tag}"] = np.asarray(v, np.float64 if k != "src" else np.int64)
        if GP.FREE == "psr": GP.cupy().get_default_memory_pool().free_all_blocks()
        return out


_WORK = None
def _call(j): return _WORK(j)


def run(nw, TT, SK):
    global _WORK
    PD = f"job64_data/parts_{TT}"; os.makedirs(PD, exist_ok=True); os.makedirs("job64_logs", exist_ok=True); arr = B.load_array("flat"); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}

    def work(j):
        fn = f"{PD}/sky_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); st = stat_of(TT, j); snr = np.sqrt(np.maximum(M.com_snr2(st, arr, j), 0)); n3 = int((snr >= 3).sum()); kw = GP.base_kw(TT); kw.update(array=akw)
        hk = M.Pat61(Chirp64({st["sky"]: (st["cand"], snr)}, (("det", n3), ("12", 12))))
        rec, info = GP.collect_gpu([j], hook=hk, arms=GP.ORA, **kw)
        out = [dict({k: r[k] for k in ("sky", "psr", "pri", "Ltrue", "L_pc")}, name=arr["psr"][r["psr"]], **{k: v for k, v in r.items() if k[:2] == "c_"}) for r in rec]
        pickle.dump((out, dict(sky=j, n3=n3)), open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
        print(f"  [{TT} yr sky {j}] {time.time()-t0:.0f} s  detectable {n3}", flush=True); return j

    _WORK = work; t1 = time.time(); print(f"[start] {TT} yr, skies {SK[0]}-{SK[-1]}, workers {nw}", flush=True)
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {TT} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True); open(f"job64_logs/DONE_{TT}_{SK[0]}_{SK[-1]}", "w").write(time.ctime())


if __name__ == "__main__":
    nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    s0, s1 = (int(x) for x in os.environ.get("JOB64_SKIES", "100,300").split(","))
    for T in sys.argv[2:]: run(nw, int(T), range(s0, s1))
