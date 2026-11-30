# ================= JOB 67b -- power per frequency bin of everything a known set leaves unmodelled, sky by sky =================
#   /home/mattm/venvs/wheelgpu/bin/python job67_spec.py NWORKERS SPAN:SKY0:SKY1 [...]     parts: job67_data/spec_<SPAN>/spec_XXX.pkl
#   /home/mattm/venvs/wheelgpu/bin/python job67_spec.py pop                               -> job67_data/pop_spec.pkl (mean over skies and pulsars)
# No fit is run.  For each pulsar and known set (detectable, twelve loudest) the residual variance [s^2] of every binary term that is not in
# the template (Earth and pulsar terms of the binaries outside the candidate list and of the unknown candidates) is summed into bins
# k = round(f T), k = 0 .. KB (k = 0: below 0.5/T; anything above KB + 0.5 goes into the top bin).  The faint background is kept separately.
import os, sys, time, glob, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")
import multiprocessing as mp
import numpy as np
sys.path.insert(0, WD)
XB = 12                                            # bins kept above the fit's top bin


class _NP:
    """NumPy standing in for CuPy (env JOB67_CPU=1): this collector's own work is NumPy; the GPU is then not touched at all"""
    def __getattr__(self, k): return getattr(np, k)
    asnumpy = staticmethod(np.asarray)
    def get_default_memory_pool(self):
        class P:
            free_all_blocks = staticmethod(lambda: None); set_limit = staticmethod(lambda **k: None)
        return P()


def gp():
    import gpuport_common as GP
    if os.environ.get("JOB67_CPU"): GP._CP = _NP(); GP._POOL_SET = True; GP.preload = lambda: GP._CP
    return GP


def binpow(f, P, Ts, KB):
    """residual variance [s^2] per bin k = round(f T) of terms with paper-run power P = amplitude^2"""
    k = np.minimum(np.floor(f*Ts+0.5).astype(int), KB); return np.bincount(k, weights=P/(2.0*(2*np.pi*f)**2*f*Ts), minlength=KB+1)


class Spec67:
    def __init__(self, rank, n3): self.rank = rank; self.n3 = n3
    def sky(self, loc): return {}
    def psr(self, loc):
        j = loc["j"]; f2, P0, cand, fc, Pc = loc["f2"], loc["P0"], loc["cand"], loc["fc"], loc["Pc"]; sc, Ts, rt = loc["sc"], float(loc["Ts"]), loc["rt"]
        ns = len(f2); nC = len(cand); reg = np.zeros(ns, bool); reg[cand] = True; non = ~reg; order = np.argsort(self.rank[j][1])[::-1]
        nb = int(3.3e-8*Ts)+1; KB = nb+XB; fb = np.arange(1, nb+1)/Ts; bp = lambda f, P: binpow(f, P, Ts, KB)
        Rn = bp(f2[non], P0[non]*sc*rt)+bp(loc["fP_all"][non], P0[non]*loc["pf_all"][non]*sc*rt)
        fE = fc[order]; PE = (Pc*sc)[order]; fP = loc["fPc"][order]; PP = (Pc*loc["pfc"]*sc)[order]; out = {}
        for lab, n in (("det", min(self.n3, nC)), ("12", min(12, nC))): out["R|"+lab] = Rn+bp(fE[n:], PE[n:])+bp(fP[n:], PP[n:])
        out["seaR"] = 2.0*np.atleast_1d(loc["bsea"](fb))*rt/(2.0*(2*np.pi*fb)**2*fb*Ts)
        out["fmaxT"] = float(max(f2.max(), fc.max())*Ts); out["fminT"] = float(min(loc["fP_all"].min(), loc["fPc"].min())*Ts)
        return out


def run(nw, TT, SK):
    GP = gp(); import job58b_common as B, job61_common as M
    C = GP.C; PD = f"job67_data/spec_{TT}"; os.makedirs(PD, exist_ok=True); ARR = B.load_array("flat")

    def work(j):
        fn = f"{PD}/spec_{j:03d}.pkl"
        if os.path.exists(fn): return j
        t0 = time.time(); akw = {k: ARR[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; kw = GP.base_kw(TT); kw.update(array=akw)
        s58 = f"job58b_data/parts_flat_B{TT}/stat_{j:03d}.pkl"; s61 = f"job61_data/parts_main_{TT}/stat_{j:03d}.pkl"; sfn = s58 if os.path.exists(s58) else s61
        st = pickle.load(open(sfn, "rb"))[1][0]
        snr = np.sqrt(np.maximum(M.com_snr2(st, ARR, j, pat=True), 0)); n3 = int((snr >= 3).sum())
        res = (C.collect50 if os.environ.get("JOB67_CPU") else GP.collect_gpu)([j], hook=M.Pat61(Spec67({st["sky"]: (st["cand"], snr)}, n3), pat=True), arms=GP.ORA, **kw)[0]
        o = {k: np.mean([r[k] for r in res], 0) for k in ("R|det", "R|12", "seaR")}; o.update(n3=n3, sky=j, fmaxT=max(r["fmaxT"] for r in res), fminT=min(r["fminT"] for r in res))
        pickle.dump(o, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn); print(f"  [{TT} yr sky {j}] {time.time()-t0:.1f} s  detectable {n3}", flush=True); return j

    global _WORK
    _WORK = work; t1 = time.time()
    if nw <= 1: [work(j) for j in SK]
    else:
        with mp.get_context("fork").Pool(nw) as pool: list(pool.imap_unordered(_call, list(SK)))
    print(f"DONE {TT} {len(SK)} skies in {time.time()-t1:.0f} s", flush=True)


_WORK = None
def _call(j): return _WORK(j)


def pop():
    """mean spectrum over skies and pulsars; power law f^(-13/3) in residual power: amplitude = least squares in the log over the fit's bins against
    the mean total (binaries + faint background); low cut-off f_lo chosen so that the power law holds the mean power found below 0.5/T"""
    os.chdir(WD); P = {}
    for TT in (20, 45):
        fl = sorted(glob.glob(f"job67_data/spec_{TT}/spec_*.pkl")); S = [pickle.load(open(f, "rb")) for f in fl]; sea = np.mean([s["seaR"] for s in S], 0); nb = len(sea); k = np.arange(1, nb+1)
        for lab in ("det", "12"):
            R = np.mean([s["R|"+lab] for s in S], 0); tot = R[1:nb+1]+sea; g = 13.0/3.0
            # power of A f^-g (f in units of 1/T) integrated over bin k
            pl = lambda lo, hi: (lo**(1-g)-hi**(1-g))/(g-1)
            A = float(np.exp(np.mean(np.log(tot)-np.log(pl(k-0.5, k+0.5))))); x = R[0]/A*(g-1)+0.5**(1-g); flo = float(x**(1.0/(1-g))) if R[0] > 0 else 0.5
            P[(TT, lab)] = dict(R=R, sea=sea, A=A, flo=flo, nsky=len(S)); print(TT, lab, len(S), "skies  A", A, " f_lo T", flo, " R0/R1", R[0]/R[1], " top-bin share", R[-1]/R.sum())
        print(TT, "fmax T", max(s["fmaxT"] for s in S), " fmin T", min(s["fminT"] for s in S), " n_bin", nb)
    pickle.dump(P, open("job67_data/pop_spec.pkl", "wb"))


if __name__ == "__main__":
    if sys.argv[1] == "pop": pop()
    else:
        GP = gp(); C = GP.C; os.chdir(C.J.BASE); nw = int(sys.argv[1]); GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
        for spec in sys.argv[2:]:
            p = spec.split(":"); run(nw, int(p[0]), range(int(p[1]), int(p[2])))
