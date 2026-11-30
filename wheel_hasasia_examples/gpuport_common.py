# ================= GPU port of the joint fit (job54_common.Joint54) -- default off =================
# Nothing here is imported by the production scripts.  JointGPU has Joint54's constructor and output keys.
import os, sys, time, pickle
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C, job52_common as H52, job54_common as H
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")
ORA = [("on", "all", "oracle"), ("off", "all", "oracle")]; FUL = [("on", "all", "full"), ("off", "all", "full")]
NL = (1, 3, 7, 12, 30, 100, 300, "all", "det", "detopt"); KEY = (12, "det", "detopt", "all"); SIGS = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0); TW = 0.25


def base_kw(T, sky="holodeck"):           # job57_run.BASE, variant "main"
    return dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", cand_bg=300, noskip=True, sea_scale="fixed", sky=sky, T=T)


def arms_cfg(kind):                        # copy of job57_run.arms_cfg (job57_run cannot be imported: it reads sys.argv)
    if kind == "full":
        a = [(v, n, "t1") for v in ("ref", "A") for n in NL] + [("ref", n, t) for n in NL for t in ("t10", "tinf")]
        a += [(v, n, "t1") for n in (12, "det") for v in ("q1", "q2", "q2s", "off", "fo", "ao", "ot")] + [(v, "all", "t1") for v in ("off", "fo", "ao", "ot")]
        return a, [("ref", n, "t1") for n in (12, "det", "all")] + [("A", 12, "t1")], SIGS
    if kind == "span":
        a = [(v, n, "t1") for v in ("ref", "A") for n in NL] + [("ref", n, t) for n in KEY for t in ("t10", "tinf")] + [("off", n, "t1") for n in (12, "det")]
        return a, [], ()
    if kind == "heavy":
        return [(v, n, t) for v in ("ref", "off") for n in (12, "det") for t in ("t1", "t10")] + [(v, n, "t1") for n in (12, "det") for v in ("q1", "q2", "q2s", "fo", "ao", "ot", "A")], [], ()
    if kind == "small":
        return [(v, n, "t1") for v in ("ref", "A") for n in (12, "det", "detopt")] + [("off", 12, "t1")], [], ()


def run_joint(j, kind, T, HookCls, PD="job57_data/parts_main_T45", wrap_hook=None, collect=None, **kw_over):
    """The joint branch of job57_run.work for one sky, with any hook class (Joint54 or JointGPU).  Returns (records, info)."""
    kw = base_kw(T); kw.update(kw_over)
    src = pickle.load(open(os.path.join(WD, f"{PD}/stat_{j:03d}.pkl"), "rb"))[1][0]
    nd = int((src["arr_bg"] >= 3).sum()); no = int((src["arr_opt"] >= 3).sum()); rep = {"det": nd, "detopt": no}
    arms, sig_arms, sigs = arms_cfg(kind)
    sub = lambda al: list(dict.fromkeys((v, rep.get(n, n), t) for (v, n, t) in al if rep.get(n, n) != 0))
    hk = HookCls({src["sky"]: (src["cand"], src["arr_opt"])}, sub(arms), diag=True, sig_arms=sub(sig_arms), sigs=sigs, randph=True)
    hk.diag_ns = ((12, ""),) + (((nd, "@det"),) if nd >= 1 else ())
    if wrap_hook is not None: hk = wrap_hook(hk)
    res = (collect or C.collect50)([j], hook=hk, arms=ORA, **kw)
    for r in res[0]:
        r["ndet"] = nd; r["ndopt"] = no
        for tok, n in rep.items():
            if n == 0:
                for (v, n_, t) in arms:
                    if n_ == tok: r[f"w|{v}|{tok}|{t}"] = bool(abs(r["Ltrue"]) > TW); r[f"m|{v}|{tok}|{t}"] = float("nan")
                for (v, n_, t) in sig_arms:
                    if n_ == tok:
                        for s in sigs: r[f"w|{v}|{tok}|{t}|s{s:g}"] = bool(abs(r["Ltrue"]/r["pri"]*s) > TW); r[f"m|{v}|{tok}|{t}|s{s:g}"] = float("nan")
                continue
            for k in list(r.keys()):
                p = k.split("|")
                if len(p) >= 3 and p[0] in ("w", "m", "Lh") and p[2] == str(n): r["|".join(p[:2]+[tok]+p[3:])] = r[k]
                if len(p) >= 2 and p[0] in ("Kfin", "Kco") and p[1] == str(n): r["|".join([p[0], tok]+p[2:])] = r[k]
    for d in res[1]: d["ndet"] = nd; d["ndopt"] = no
    return res


def nat_arms(): return H.arms_main()+[("A", 12, "t1"), ("kn", 12, "t1"), ("ref", "all", "tinf")]


def run_nat(j, HookCls, wrap_hook=None, collect=None, randph=False):
    """job54_test.py: natural sky j, run "main" of job54_run (kwargs copied), arms_main + three extra arms, diag=True."""
    kw = dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", sky="natural", arms=ORA)
    src = pickle.load(open(os.path.join(WD, f"job53_data/parts/stat_nat_{j:03d}.pkl"), "rb"))[1]
    hk = HookCls({d["sky"]: (d["cand"], d["arr_opt"]) for d in src}, nat_arms(), diag=True, randph=randph)
    if wrap_hook is not None: hk = wrap_hook(hk)
    return (collect or C.collect50)([j], hook=hk, **kw)


# =====================================================================================================
# GPU path.  CuPy is imported lazily (never in a parent process before fork; each worker opens its own
# context).  Random draws stay on the CPU, in Joint54's order.  Everything is float64 / complex128.
# What runs on the GPU: (1) the sinc leakage sums over the non-candidate sources in build(),
# (2) per arm: the weights W, the Gram matrix, the scatter into the FFT buffer, the FFT, the prior,
# the arg-max and the runner-up.  Everything else is job54_common's NumPy code, called unchanged.
# =====================================================================================================
_CP = None
_KER = {}
NVIDIA_DIR = os.environ.get("GPUPORT_NVIDIA", "/home/mattm/miniforge3/envs/discotech/lib/python3.12/site-packages/nvidia")
POOL_GB = float(os.environ.get("GPUPORT_POOL_GB", "6"))
FREE = os.environ.get("GPUPORT_FREE", "psr")     # "psr": free the pool's unused blocks after every pulsar; "sky": after every sky


def preload():
    """Bind CuPy to the CUDA 12 libraries.  Call BEFORE job49_common.load() (no GPU context is opened here, so it is safe
    in a parent process before a fork).  The base env holds CUDA 12 and CUDA 13 wheels side by side; once anything has
    loaded the CUDA 13 compiler, CuPy (cuda12x) picks it up and crashes."""
    global _CP
    if _CP is None:
        import ctypes
        for d, l in (("cuda_runtime", "libcudart.so.12"), ("nvjitlink", "libnvJitLink.so.12"), ("cuda_nvrtc", "libnvrtc.so.12"),
                     ("cublas", "libcublasLt.so.12"), ("cublas", "libcublas.so.12"), ("cufft", "libcufft.so.11")):
            ctypes.CDLL(os.path.join(NVIDIA_DIR, d, "lib", l), mode=ctypes.RTLD_GLOBAL)
        import cupy as cp
        from cupy_backends.cuda.libs import nvrtc
        assert nvrtc.getVersion()[0] == 12, nvrtc.getVersion()
        import cupy.cuda.cufft, cupy_backends.cuda.libs.cublas      # noqa: bind now
        import cupy._environment as _env                              # headers: CUDA 12 too (pathfinder would give the CUDA 13 ones)
        _env._cuda_path = os.path.join(NVIDIA_DIR, "cuda_runtime")
        import cuda.pathfinder as _pf                                  # in this process only: header lookups go to CUDA 12
        _orig = _pf.find_nvidia_header_directory
        def _hdr(libname, *a_, **k_):
            r = _orig(libname, *a_, **k_)
            return os.path.join(NVIDIA_DIR, "cuda_runtime", "include") if (r and "cu13" in str(r)) else r
        _pf.find_nvidia_header_directory = _hdr
        _CP = cp
    return _CP


_POOL_SET = False
def cupy():
    global _POOL_SET
    cp = preload()
    if not _POOL_SET:
        cp.get_default_memory_pool().set_limit(size=int(POOL_GB*1024**3)); _POOL_SET = True     # bounded pool, nothing preallocated
    return cp


def build_gpu(loc, rank, need, cache):
    """job54_common.build with the two (n_sources x n_bins) sinc sums per state done on the GPU.  Same keys, NumPy values."""
    cp = cupy()
    j, i, seed0 = loc["j"], loc["i"], loc["seed0"]
    f2, P0, cand, fc, Pc = loc["f2"], loc["P0"], loc["cand"], loc["fc"], loc["Pc"]
    sc, Ts, rt = loc["sc"], loc["Ts"], loc["rt"]; rho_off = loc["rho_off"]; bsea = loc["bsea"]
    nC = len(cand); ns = len(f2); nb = int(3.3e-8*Ts)+1; fb = np.arange(1, nb+1)/Ts
    Nb = (Pc*sc*2.0/np.maximum(rho_off, 1e-300)**2/fc**3)[0]*fb**3
    seab = 2.0*np.atleast_1d(bsea(fb))*rt
    reg = np.zeros(ns, bool); reg[cand] = True; non = ~reg
    rg = np.random.default_rng([51, seed0, j, i])
    thE = rg.uniform(0, 2*np.pi, int(non.sum())); thP = rg.uniform(0, 2*np.pi, int(non.sum()))
    thC = rg.uniform(0, 2*np.pi, int(reg.sum())); g = rg.normal(0, 1, (4, nb))
    rk_cand, rk = rank; assert np.array_equal(rk_cand, cand)
    order = np.argsort(rk)[::-1]
    aE = np.sqrt(P0[non]*sc*rt)
    key = (j, float(Ts), nb, ns, nC)
    if cache.get("key") != key:                      # Earth-term leakage matrix: the same for every pulsar of a sky
        cache.clear(); fbg = cp.asarray(fb); sE = cp.sinc((cp.asarray(f2[non])[:, None]-fbg[None, :])*Ts)
        cache.update(key=key, fbg=fbg, sE=sE, sE2=sE*sE)
    fbg, sE, sE2 = cache["fbg"], cache["sE"], cache["sE2"]
    aEg = cp.asarray(aE); zE = aEg*cp.exp(1j*cp.asarray(thE))
    B = dict(nC=nC, nb=nb, fb=fb, Nb=Nb, seab=seab, order=order, non=non, thE=thE, thP=thP, aE=aE,
             PEn=cp.asnumpy((aEg*aEg) @ sE2), dEn=cp.asnumpy((zE.real @ sE)+1j*(zE.imag @ sE)), Ts=Ts, sc=sc, rt=rt)
    cE = (np.sqrt(Pc*sc)[:, None]*np.sinc((fc[:, None]-fb[None, :])*Ts))[order]
    eE = np.exp(1j*thC[order])[:, None]*cE
    B.update(cE=cE, eE=eE, cumE=np.vstack([np.zeros(nb), np.cumsum(eE, 0)]), cumPE=np.vstack([np.zeros(nb), np.cumsum(cE**2, 0)]),
             d_sea=(g[0]+1j*g[1])*np.sqrt(seab/2), d_tim1=(g[2]+1j*g[3])*np.sqrt(Nb/2), fE=fc[order], thC=thC[order])
    ST = {}; eP_g = None
    on = (loc["fP_all"], loc["pf_all"], loc["fPc"], loc["pfc"], loc["kap"]["on"]); off = (f2, np.ones(ns), fc, np.ones(nC), loc["kap"]["off"])
    for st in sorted(need):
        fP_all, pf_all, fPc, pfc, kap = {"on": on, "off": off, "fo": (on[0], off[1], on[2], off[3], on[4]), "ao": (off[0], on[1], off[2], on[3], off[4])}[st]
        D = dict(cP=(np.sqrt(Pc*pfc*sc)[:, None]*np.sinc((fPc[:, None]-fb[None, :])*Ts))[order], kap=kap[order], fP=fPc[order], pf=pfc[order],
                 far=((fc-fPc)*Ts > 1.0)[order])
        D["cumPP"] = np.vstack([np.zeros(nb), np.cumsum(D["cP"]**2, 0)])
        if st in ("on", "off"):
            aP = np.sqrt(P0[non]*pf_all[non]*sc*rt); far = (f2[non]-fP_all[non])*Ts > 1.0
            if st == "off": sP, sP2 = sE, sE2        # fP_all is f2 itself: the same matrix, element for element
            else:
                sP = cp.sinc((cp.asarray(fP_all[non])[:, None]-fbg[None, :])*Ts); sP2 = sP*sP
            aPg = cp.asarray(aP); a2 = aPg*aPg
            if eP_g is None: eP_g = cp.exp(1j*cp.asarray(thP))
            zP = aPg*eP_g
            D.update(PPn=cp.asnumpy(a2 @ sP2), dPn=cp.asnumpy((zP.real @ sP)+1j*(zP.imag @ sP)),
                     PPn_far=cp.asnumpy((a2*cp.asarray(far)) @ sP2), aP=aP, fPn=fP_all[non],
                     cumPPfar=np.vstack([np.zeros(nb), np.cumsum(D["cP"]**2*D["far"][:, None], 0)]))
            del sP, sP2
        ST[st] = D
    B["ST"] = ST
    return B


def grid_gpu(kap, sd):
    """job54_common.grid without the host copy of the distance grid (Lg[i] = L0 + dL*i is formed on the GPU)."""
    kmax = float(kap.max()); dL = min(0.05, (2*np.pi/max(kmax, 1e-30))/6.0)
    N = int(2**np.ceil(np.log2(max(12.0*sd/dL, 2**15)))); capped = False
    if N > H.NCAP:
        N = H.NCAP
        if N*dL < 6.0*sd*1.001: dL = 6.0*sd*1.001/N; capped = True
    dk = 2*np.pi/(N*dL); M = min(int(np.floor(6*sd/dL))+1, N); L0 = -3.0*sd
    return dict(dL=dL, N=N, dk=dk, M=M, L0=L0, capped=capped)


def _scatter():
    """buf[idx] += sgn*w (complex, duplicate indices summed): np.bincount with weights, as float64 atomic adds.
    (cupy.bincount does the same adds but reads back from the card twice per call to check its input.)"""
    if "scat" not in _KER:
        _KER["scat"] = cupy().ElementwiseKernel("int64 idx, complex128 w, float64 sgn", "raw float64 buf",
                                                "atomicAdd(&buf[2*idx], sgn*w.real()); atomicAdd(&buf[2*idx+1], sgn*w.imag());", "gpuport_scatter")
    return _KER["scat"]


class _Group:
    """All arms of one pulsar that share a grid and a known-source state: shared GPU arrays, one solve() per arm."""
    def __init__(self, B, Gd, G, kst, sd, nmax, ckG):
        cp = self.cp = cupy(); N = self.N = Gd["N"]; self.M = Gd["M"]; dk = Gd["dk"]; L0 = Gd["L0"]; self.dL = Gd["dL"]; self.L0 = L0
        if kst not in ckG:                                               # template amplitudes: one upload per pulsar and state
            ck = B["ST"][kst]["cP"]
            if B.get("phi") is not None: ck = ck*np.exp(1j*B["phi"])[:, None]
            ckG[kst] = cp.asarray(ck)
        self.ck = ckG[kst][:nmax]; qo = G[kst]["q"][:nmax]; self.q = cp.asarray(qo)
        self.ph0 = cp.asarray(np.exp(1j*qo*dk*L0))                       # as stat_fft, on the host (n values)
        dq = self.q[:, None]-self.q[None, :]; a = dq*(dk*L0)
        self.ph = cp.cos(a)+1j*cp.sin(a); self.dq = dq % N
        self.idx = cp.arange(self.M); Lg = L0+self.dL*self.idx; self.pr = -(Lg*Lg)/(2*sd**2); del Lg, a, dq
        self.nw = int(np.ceil(H.TW/self.dL))

    def solve(self, n, d, Pun):
        """GPU vector (i0, S[i0], runner-up outside +-TW) of S(L) = stat_fft(...) + prior, for the n highest-ranked sources known"""
        cp = self.cp; N = self.N; M = self.M
        dg = d; Pg = Pun; ck = self.ck[:n]; q = self.q[:n]                # d, Pun: GPU rows (uploaded once per group by run())
        W = 2.0*(ck @ (cp.conj(dg)/Pg))*self.ph0[:n]
        cw = ck/cp.sqrt(Pg)[None, :]; Gp = (cw @ cp.conj(cw).T)*self.ph[:n, :n]
        buf = cp.zeros(2*N)                                               # the FFT buffer as (re, im) pairs
        _scatter()(q, W, 1.0, buf); _scatter()(self.dq[:n, :n], Gp, -1.0, buf)
        S = cp.fft.ifft(buf.view(cp.complex128), norm="forward").real[:M]+self.pr
        # arg-max (first maximum, as np.argmax), its value, and the largest value further than nw grid points from it
        # (the same set as S[:lo] and S[hi:] in Joint54; -inf if that set is empty).  Left on the GPU: fetch() reads a
        # whole group at once, because every read-back waits for the other jobs on the shared card.
        i0 = cp.argmax(S)
        return cp.stack([i0.astype(cp.float64), S.max(), cp.where(cp.abs(self.idx-i0) > self.nw, S, -cp.inf).max()])

    def run(self, B, G, arms, nn):
        """[(i0, S[i0], runner-up)] for every arm of the group: job54_common.setup per arm on the host, one upload of all
        data vectors and variances, one solve() per arm on the GPU, one read-back"""
        cp = self.cp; SU = [H.setup(B, G, var, nn(n_), tl)[:2] for (var, n_, tl) in arms]
        dG = cp.asarray(np.array([s_[0] for s_ in SU])); PG = cp.asarray(np.array([s_[1] for s_ in SU]))
        R = cp.asnumpy(cp.stack([self.solve(nn(a[1]), dG[k], PG[k]) for k, a in enumerate(arms)]))
        return [(int(r[0]), float(r[1]), float(r[2])) for r in R]


class JointGPU:
    """Drop-in for job54_common.Joint54 (same constructor, same output keys, same random draws)."""
    def __init__(self, rank, arms, diag=False, sig_arms=(), sigs=(), randph=False):
        self.rank = rank; self.arms = list(arms); self.diag = diag; self.sig_arms = list(sig_arms); self.sigs = tuple(sigs); self.randph = randph
        self._cache = {}; self.t = {}

    def _tick(self, k, t0):
        t1 = time.perf_counter(); self.t[k] = self.t.get(k, 0.0)+t1-t0; return t1

    def sky(self, loc):
        self._cache.clear(); cupy().get_default_memory_pool().free_all_blocks()
        return {}

    def psr(self, loc):
        VAR = H.VAR; setup = H.setup; phasors = H.phasors; t0 = time.perf_counter()
        i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i])
        need = {VAR[v][k] for (v, _, _) in self.arms+self.sig_arms for k in (0, 1)} | ({"on", "off"} if self.diag else set())
        B = build_gpu(loc, self.rank[loc["j"]], need, self._cache); nC = B["nC"]; ST = B["ST"]; out = {"nC": int(nC)}
        if self.randph: B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, nC)
        t0 = self._tick("build", t0)
        nn = lambda n_: nC if n_ == "all" else min(n_, nC); ckG = {}
        for sg in self.sigs:           # prior-width slice: every pulsar given the same prior width
            sds = float(sg); Lts = Lt/sd*sds; tag = f"|s{sg:g}"
            for kst in sorted({VAR[a[0]][0] for a in self.sig_arms}, reverse=True):
                mine = [a for a in self.sig_arms if VAR[a[0]][0] == kst]; sts = {VAR[a[0]][k] for a in mine for k in (0, 1)}
                Gd = grid_gpu(ST[kst]["kap"], sds); G = phasors(dict(B, ST={st: ST[st] for st in sts}), Gd, Lts)     # only the states these arms read
                t0 = self._tick("phasors", t0)
                grp = _Group(B, Gd, G, kst, sds, max(nn(a[1]) for a in mine), ckG)
                for (var, n_, tl), (i0, s0, sec) in zip(mine, grp.run(B, G, mine, nn)):
                    name = f"{var}|{n_}|{tl}{tag}"; Lh = Gd["L0"]+Gd["dL"]*i0
                    out["w|"+name] = bool(abs(Lh-Lts) > H.TW); out["m|"+name] = float(s0-sec)
                del grp; t0 = self._tick("gpu fit", t0)
                if kst == "on":
                    for n_ in sorted({a[1] for a in self.sig_arms}, key=str):
                        n = nn(n_); out[f"Kco|{n_}{tag}"] = float(6*sds*G["on"]["kq"][:n].min()/(2*np.pi))
        keep = {}
        for kst in sorted({VAR[a[0]][0] for a in self.arms} | ({"on", "off"} if self.diag else set()), reverse=True):
            mine = [a for a in self.arms if VAR[a[0]][0] == kst]; sts = {VAR[a[0]][k] for a in mine for k in (0, 1)} | {kst}
            Gd = grid_gpu(ST[kst]["kap"], sd); G = phasors(dict(B, ST={st: ST[st] for st in sts}), Gd, Lt); keep[kst] = (Gd, G)
            if kst == "on": out["j_dL"] = float(Gd["dL"]); out["j_cap"] = bool(Gd["capped"])
            t0 = self._tick("phasors", t0)
            if mine:
                grp = _Group(B, Gd, G, kst, sd, max(nn(a[1]) for a in mine), ckG)
                for (var, n_, tl), (i0, s0, sec) in zip(mine, grp.run(B, G, mine, nn)):
                    name = f"{var}|{n_}|{tl}"; Lh = Gd["L0"]+Gd["dL"]*i0
                    out["w|"+name] = bool(abs(Lh-Lt) > H.TW); out["m|"+name] = float(s0-sec); out["Lh|"+name] = float(Lh)
                del grp
            t0 = self._tick("gpu fit", t0)
            if kst == "on":
                for n_ in sorted({a[1] for a in self.arms}, key=str):
                    n = nn(n_)
                    out[f"Kfin|{n_}"] = float(6*sd*G["on"]["kq"][:n].max()/(2*np.pi)); out[f"Kco|{n_}"] = float(6*sd*G["on"]["kq"][:n].min()/(2*np.pi))
        if self.diag:                  # job54_common lines 161-180, unchanged (NumPy)
            nb = B["nb"]; f32 = np.float32
            for n_d, sfx in getattr(self, "diag_ns", ((12, ""),)):
                n = min(int(n_d), nC)
                if n < 1: continue
                for st, var in (("on", "ref"), ("off", "off")):
                    Gd, G = keep[st]; D = ST[st]; d, Pun, PEu, PPu = setup(B, G, var, n, "t1")
                    cp2 = D["cP"][:n]**2; own = cp2.sum(1); w_ = cp2/own[:, None]; unm = w_ @ Pun
                    eP = G[st]["eP"][:n]; r = d[None, :]-(eP.sum(0)[None, :]-eP)
                    out[f"d_dphi_{st}{sfx}"] = np.angle((r*np.conj(eP)).sum(1)).astype(f32)
                    out[f"d_inf_{st}{sfx}"] = (cp2/Pun[None, :]).sum(1).astype(f32)
                    out[f"d_own_{st}{sfx}"] = own.astype(f32); out[f"d_unm_{st}{sfx}"] = unm.astype(f32); out[f"d_bun_{st}{sfx}"] = (own/(own+unm)).astype(f32)
                    PPfar = D["cumPPfar"][-1]-D["cumPPfar"][n]+D["PPn_far"]
                    out[f"d_cmp_{st}{sfx}"] = np.stack([w_ @ PEu, w_ @ PPfar, w_ @ (PPu-PPfar), w_ @ B["seab"], w_ @ B["Nb"]], 1).astype(f32)
                    out[f"d_kap_{st}{sfx}"] = D["kap"][:n].astype(np.float64); out[f"d_fP_{st}{sfx}"] = D["fP"][:n].astype(np.float64)
                out["d_mov"+sfx] = ((B["fE"][:n]-ST["on"]["fP"][:n])*B["Ts"]).astype(f32); out["d_pf"+sfx] = ST["on"]["pf"][:n].astype(f32)
            for st in ("on", "off"):
                D = ST[st]
                out[f"b_PP_{st}"] = (D["cumPP"][-1]+D["PPn"]).astype(f32)
                out[f"b_cnt_{st}"] = np.bincount(np.clip(np.rint(D["fP"]*B["Ts"]).astype(int)-1, 0, nb-1), minlength=nb).astype(np.int16)
            out["b_PE"] = (B["cumPE"][-1]+B["PEn"]).astype(f32); out["b_sea"] = B["seab"].astype(f32)
        self._tick("diag", t0)
        pool = cupy().get_default_memory_pool(); self.peak_pool = max(getattr(self, "peak_pool", 0), pool.total_bytes())
        if os.environ.get("GPUPORT_MEMLOG") and i % 16 == 0: self.peak_smi = max(getattr(self, "peak_smi", 0), smi_mem())
        if FREE == "psr": pool.free_all_blocks()                # shared card: hand the blocks back between pulsars (the sky cache stays)
        return out


def smi_mem(pid=None):
    """MiB of GPU memory nvidia-smi books to this process (context + pool + FFT plans)"""
    import subprocess
    try:
        o = subprocess.run(["nvidia-smi", "--query-compute-apps=pid,used_memory", "--format=csv,noheader,nounits"], capture_output=True, text=True).stdout
        return max([int(l.split(",")[1]) for l in o.splitlines() if int(l.split(",")[0]) == (pid or os.getpid())] or [0])
    except Exception:
        return -1


def compare(new, old, label="", keys=None):
    """Record-by-record comparison of two record lists.  Returns a dict of summaries per key family."""
    assert len(new) == len(old), (len(new), len(old))
    R = {}; flips = []; missing = set()
    for r, o in zip(new, old):
        assert (r["sky"], r["psr"]) == (o["sky"], o["psr"])
        for k in o:
            if keys is not None and not keys(k): continue
            if k not in r: missing.add(k); continue
            fam = k.split("|")[0] if "|" in k else (k if not k.startswith(("d_", "b_")) else k)
            a, b = r[k], o[k]; e = R.setdefault(fam, dict(n=0, ndiff=0, maxabs=0.0, maxrel=0.0, nan_mismatch=0))
            e["n"] += 1
            if isinstance(b, (bool, np.bool_)):
                if bool(a) != bool(b): e["ndiff"] += 1; flips.append((r["sky"], r["psr"], k))
                continue
            a_ = np.asarray(a, dtype=float); b_ = np.asarray(b, dtype=float)
            if a_.shape != b_.shape: e["ndiff"] += 1; e["shape"] = True; continue
            na, nb_ = np.isnan(a_), np.isnan(b_)
            if not np.array_equal(na, nb_): e["nan_mismatch"] += 1; continue
            if a_.size == 0 or na.all(): continue
            with np.errstate(invalid="ignore"): dd = np.where(a_ == b_, 0.0, np.abs(a_-b_))[~na]      # equal infinities count as equal
            sc_ = np.maximum(np.abs(b_[~na]), 1e-300)
            if dd.max() > 0: e["ndiff"] += 1
            e["maxabs"] = max(e["maxabs"], float(dd.max())); e["maxrel"] = max(e["maxrel"], float((dd/sc_).max()))
        for k in r:
            if k not in o and (keys is None or keys(k)): missing.add("+"+k)
    print(f"--- compare {label}: {len(new)} records", flush=True)
    for fam in sorted(R):
        e = R[fam]; print(f"   {fam:14s} values {e['n']:6d}  not bit-equal {e['ndiff']:6d}  max|diff| {e['maxabs']:.2e}  max rel {e['maxrel']:.2e}  nan mismatch {e['nan_mismatch']}", flush=True)
    print(f"   flags that differ: {len(flips)} {flips[:20]}; keys only on one side: {sorted(missing)[:20]}", flush=True)
    return dict(fam=R, flips=flips, missing=sorted(missing))


# =====================================================================================================
# Optional: the collector's own three sinc field sums on the GPU.  collect_gpu is job50_common.collect50
# with three loops replaced, generated from the current source text of collect50 (so it follows any edit
# of job50_common.py; if one of the three loops is edited the import of collect_gpu fails loudly).
# The joint fit does not use these sums; the ranking pass (Stat52) and the collector's own record
# fields (wb|.., i|.., Pn12_on) do.  Two of the sums are float32 in collect50, so the GPU values agree
# with the CPU only to float32 rounding (see GPU_PORT_REPORT.md): NOT bit-identical.
# =====================================================================================================
def _field32(x, g, w):
    """sum_k sinc(x_k - g)^2 w_k with float32 terms and a float64 sum, operation for operation as the NumPy loops"""
    cp = cupy()
    if "f32" not in _KER:
        _KER["f32"] = cp.ReductionKernel("float32 x, float32 g, float32 w", "float64 out",
                                         "term32(x, g, w)", "a + b", "out = a", "0", "gpuport_field32",
                                         preamble="""__device__ double term32(float x, float g, float w) {
                                             float z = x - g; float y = 3.14159274101257324f * (z == 0.0f ? 1.0e-20f : z);
                                             float s = sinf(y) / y; float s2 = s * s; float t = s2 * w; return (double)t; }""")
    x = cp.asarray(x, dtype=cp.float32); g = cp.asarray(g, dtype=cp.float32); w = cp.asarray(w, dtype=cp.float32)
    return cp.asnumpy(_KER["f32"](x[:, None], g[None, :], w[:, None], axis=0))


def _field64(f, ft, Ts, P):
    """sum_k sinc((f_k - ft) Ts)^2 P_k in float64"""
    cp = cupy()
    if "f64" not in _KER:
        _KER["f64"] = cp.ReductionKernel("float64 x, float64 g, float64 w, float64 T", "float64 out",
                                         "term64(x, g, w, T)", "a + b", "out = a", "0", "gpuport_field64",
                                         preamble="""__device__ double term64(double x, double g, double w, double T) {
                                             double z = (x - g) * T; double y = 3.141592653589793 * (z == 0.0 ? 1.0e-20 : z);
                                             double s = sin(y) / y; double s2 = s * s; return s2 * w; }""")
    return cp.asnumpy(_KER["f64"](cp.asarray(f)[:, None], cp.asarray(ft)[None, :], cp.asarray(P)[:, None], float(Ts), axis=0))


_SUBS = [("""            for lo in range(0, len(f2), 4000):
                gEt += (np.sinc((f2[lo:lo+4000, None]-f2[None, tg])*Ts)**2*P0[lo:lo+4000, None]).sum(0)
""", "            gEt += _gp_field64(f2, f2[tg], Ts, P0)\n"),
         ("""        for lo in range(0, len(f2), 6000):
            gE8 += (np.sinc(f32[lo:lo+6000, None]-fg8T[None, :])**2*P32[lo:lo+6000, None]).sum(0, dtype=np.float64)
""", "        gE8 += _gp_field32(f32, fg8T, P32)\n"),
         ("""            for lo in range(0, len(f2), 6000):
                gPg += (np.sinc(fP32[lo:lo+6000, None]-fg8T[None, :])**2*wP[lo:lo+6000, None]).sum(0, dtype=np.float64)
""", "            gPg += _gp_field32(fP32, fg8T, wP)\n")]
_COLLECT = {}


def collect_gpu(*a, **k):
    if "f" not in _COLLECT:
        import inspect
        src = inspect.getsource(C.collect50)
        for old, new in _SUBS:
            assert src.count(old) == 1, "job50_common.collect50 changed: the GPU copy of the collector must be re-derived"
            src = src.replace(old, new)
        src = src.replace("def collect50(", "def collect_gpu(", 1)
        ns = dict(vars(C)); ns.update(_gp_field32=_field32, _gp_field64=_field64)
        exec(compile(src, "<gpuport collect_gpu from job50_common.collect50>", "exec"), ns)
        _COLLECT["f"] = ns["collect_gpu"]
    return _COLLECT["f"](*a, **k)
