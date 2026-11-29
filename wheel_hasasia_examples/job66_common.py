# ================= JOB 66 -- the paper run with the full pulsar-term template =================
# Nothing here changes Jobs 43-65.  Joint66 = job61_common.Joint61 with one change: for every arm whose known pulsar terms have the
# time delay on (H.VAR state "on": ref, A, and any timing level), the template of known binary k at trial offset L is
#     m_k(L) = sqrt(P_k) x^(-7/16) * sinc((f_P - f_bin) T) * exp(i theta),      x = 1 + tau / t_c,   tau = D (1 - cos mu) / c,
#     D = max(L_cat + L - L_true, 0)            the trial distance (catalogue distance = the true distance, as in job50_common.py:303-306)
#     f_P = f_E x^(-3/8)                        job50_common.f_ret
#     amplitude^2 = P_k (f_P / f_E)^(7/3)       job50_common.py:307 (pf_all)
#     theta = theta_true + psi(D) - psi(L_cat), psi(D) = 2 pi f_E t_c (8/5) (x^(5/8) - 1)    the integral of 2 pi f over the delay; d psi / dD = kappa(D)
# and S(L) = sum_bins [2 Re(conj(m) d) - |m|^2] / Pun + prior is summed directly (no FFT: the phase is no longer linear in L).
# The data are job54_common.setup's, with the known pulsar terms at the true distance (phase kappa L_true + phi, as before), so the template at
# the true distance equals them exactly.  Grid: step = min(0.05 pc, finest spacing / 6), finest spacing = 2 pi / (largest kappa of any candidate
# at the nearest trial distance); range +-3 sigma_d; truth moved to the nearest grid point.
# Arms with the delay off (q1, q2, q2s, off) run Job 61's code unchanged.  The diagnostics (d_*) are Job 61's, on Job 61's grid.
# MODE (env JOB66_MODE): "full" (default) | "linear" = the new summation with frequency and amplitude frozen and phase kappa L on Job 61's grid (check 1).
import os
import numpy as np
import gpuport_common as GP, job54_common as H, job59_common as J9, job61_common as M61
MODE = os.environ.get("JOB66_MODE", "full"); WINS = (0.1, 0.5, 1.0, 2.0); MMAX = 2**22
psi_np = lambda fE, tc, tau: 2*np.pi*fE*tc*1.6*np.expm1(0.625*np.log1p(tau/tc))


class Direct66:
    def __init__(self, B, loc, D, sd, Lt, lin=None, cache=None):
        cp = self.cp = GP.cupy(); order = B["order"]; cand = loc["cand"]; self.B = dict(B, ST={"on": D}); self.sd = sd; self.nb = B["nb"]
        self.fE = np.asarray(B["fE"], float); self.tc = np.maximum(loc["tc_all"][cand][order], 1e-9); self.g = ((1.0-np.cos(loc["mu"]))/loc["C"])[order]
        self.sqP = np.sqrt(loc["Pc"]*loc["sc"])[order]; self.Lpc = float(loc["Lpc"]); self.Ts = float(loc["Ts"]); kapL = np.asarray(D["kap"], float); phi = B["phi"]; self.lin = lin
        if lin is None:
            Dmin = max(self.Lpc-3.0*sd-Lt, 0.0); kmax = float((2*np.pi*self.fE*(1.0+Dmin*self.g/self.tc)**-0.375*self.g).max())
            dL = min(0.05, (2*np.pi/max(kmax, 1e-30))/6.0); self.capped = False
            if int(np.floor(6*sd/dL))+1 > MMAX: dL = 6.0*sd/(MMAX-1); self.capped = True
            self.dL = dL; self.M = int(np.floor(6*sd/dL))+1; self.L0 = -3.0*sd
            self.it = int(np.clip(np.rint((Lt-self.L0)/dL), 0, self.M-1)); self.Lts = self.L0+dL*self.it
            ph = np.exp(1j*(kapL*self.Lts+phi)); eP = ph[:, None]*D["cP"]; self.G = {"on": dict(eP=eP, cumeP=np.vstack([np.zeros(self.nb), np.cumsum(eP, 0)]))}
            self.c0 = kapL*self.Lts+phi-psi_np(self.fE, self.tc, self.Lpc*self.g); self.neg = bool(self.Lpc+self.L0-self.Lts < 0)
        else:
            Gd, G = lin; self.dL = Gd["dL"]; self.M = Gd["M"]; self.L0 = Gd["L0"]; self.capped = bool(Gd["capped"]); self.neg = False
            self.it = int(np.clip(np.rint((Lt-self.L0)/self.dL), 0, self.M-1)); self.Lts = self.L0+self.dL*self.it; self.G = G; self.kq = G["on"]["kq"]; self.cP = D["cP"]; self.phi = phi
        self.nwf = int(np.floor(H.TW/self.dL+1e-9)); self.nwx = [int(np.floor(w/self.dL+1e-9)) for w in WINS]; self.keepS = None      # keepS = {}: run() also stores S(L) per arm (job66_fig.py)

    def run(self, arms, nn, extra=()):
        """[(i0, smax, nan, po, po_extra[4])] per arm (var, n_, tl); all arms must have known state "on" """
        cp = self.cp; M = self.M; nb = self.nb; byn = {}
        for a in arms: byn.setdefault(nn(a[1]), []).append(a)
        idx = cp.arange(M); Lg = self.L0+self.dL*idx; pr = -(Lg*Lg)/(2*self.sd**2); fb = cp.asarray(self.B["fb"]); res = {}
        m = cp.zeros((M, nb), cp.complex128); K = max(1, int(2.0e7/(M*nb))); k = 0
        if self.lin is None:
            Dg = cp.maximum(self.Lpc+Lg-self.Lts, 0.0); gG, tcG, fEG, sqG, c0G = (cp.asarray(x) for x in (self.g, self.tc, self.fE, self.sqP, self.c0))
        else:
            ckG = cp.asarray(self.cP*np.exp(1j*self.phi)[:, None]); kqG = cp.asarray(self.kq)
        for n in sorted(byn):
            while k < n:
                k1 = min(k+K, n); s = slice(k, k1)
                if self.lin is None:
                    u = cp.log1p(Dg[None, :]*(gG[s]/tcG[s])[:, None]); fP = fEG[s, None]*cp.exp(-0.375*u)
                    z = (sqG[s, None]*cp.exp(-0.4375*u))*cp.exp(1j*(c0G[s, None]+(2*np.pi*1.6)*(fEG[s]*tcG[s])[:, None]*cp.expm1(0.625*u)))
                    m += (z[:, :, None]*cp.sinc((fP[:, :, None]-fb[None, None, :])*self.Ts)).sum(0); del u, fP, z
                else:
                    m += cp.exp(1j*kqG[s, None]*Lg[None, :]).T @ ckG[s]
                k = k1
            m2 = m.real**2+m.imag**2
            for a in byn[n]:
                d, Pun = H.setup(self.B, self.G, a[0], n, a[2])[:2]; dw = cp.asarray(d/Pun); iw = cp.asarray(1.0/Pun)
                S = 2.0*(m.real @ dw.real+m.imag @ dw.imag)-m2 @ iw+pr
                if self.keepS is not None: self.keepS[a] = cp.asnumpy(S)
                i0 = cp.argmax(S); smax = S.max(); dist = cp.abs(idx-i0); e = cp.exp(S-smax); tot = e.sum()
                res[a] = cp.stack([i0.astype(cp.float64), smax, cp.where(dist > self.nwf, e, 0.0).sum()/tot]+([cp.where(dist > w, e, 0.0).sum()/tot for w in self.nwx] if a in extra else []))
            del m2
        R = {a: cp.asnumpy(v) for a, v in res.items()}
        return [(int(R[a][0]), float(R[a][1]), np.nan, float(R[a][2]), R[a][3:]) for a in arms]


class Joint66(M61.Joint61):
    """Joint61 with Direct66 for the arms whose known pulsar terms have the delay on.  extra: arms that also get the windows WINS."""
    def __init__(self, rank, arms, diag_ns=(), sig_arms=(), sigs=(), extra=()):
        super().__init__(rank, arms, diag_ns=diag_ns, sig_arms=sig_arms, sigs=sigs); self.extra = set(extra)

    def psr(self, loc):
        VAR = H.VAR; i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i]); f32 = np.float32
        need = {VAR[v][k] for (v, _, _) in self.arms+self.sig_arms for k in (0, 1)} | {"on"}
        B = GP.build_gpu(loc, self.rank[loc["j"]], need, self._cache); nC = B["nC"]; ST = B["ST"]; out = {"nC": int(nC)}
        B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, nC)
        nn = lambda n_: nC if n_ == "all" else min(n_, nC); ckG = {}; keep = {}
        assert all(VAR[a[0]][0] == "on" and VAR[a[0]][1] == "on" for a in self.sig_arms)
        for sg in self.sigs:                       # every pulsar given the same prior width; the truth keeps its place in units of the width
            sds = float(sg); tag = f"|s{sg:g}"; Lt_s = Lt/sd*sds
            lin = None
            if MODE == "linear":
                Gd = GP.grid_gpu(ST["on"]["kap"], sds); it = int(np.clip(np.rint((Lt_s-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); lin = (Gd, H.phasors(dict(B, ST={"on": ST["on"]}), Gd, Gd["L0"]+Gd["dL"]*it))
            dr = Direct66(B, loc, ST["on"], sds, Lt_s, lin=lin)
            for (var, n_, tl), (i0, s0, sec, po, px) in zip(self.sig_arms, dr.run(self.sig_arms, nn)):
                name = f"{var}|{n_}|{tl}{tag}"; out["w|"+name] = bool(abs(i0-dr.it) > dr.nwf); out["po|"+name] = float(po)
            del dr
        for kst in sorted({VAR[a[0]][0] for a in self.arms} | {"on"}, reverse=True):
            mine = [a for a in self.arms if VAR[a[0]][0] == kst]; sts = {VAR[a[0]][k] for a in mine for k in (0, 1)} | {kst}
            Gd = GP.grid_gpu(ST[kst]["kap"], sd); it = int(np.clip(np.rint((Lt-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); Lts = Gd["L0"]+Gd["dL"]*it
            G = H.phasors(dict(B, ST={st: ST[st] for st in sts}), Gd, Lts); keep[kst] = (Gd, G)
            if kst == "on":
                out["j_dL"] = float(Gd["dL"]); out["j_cap"] = bool(Gd["capped"]); out["Lt_grid"] = float(Lts)
                if mine:
                    assert all(VAR[a[0]][1] == "on" for a in mine)
                    dr = Direct66(B, loc, ST["on"], sd, Lt, lin=(Gd, G) if MODE == "linear" else None)
                    out["j66_dL"] = float(dr.dL); out["j66_M"] = int(dr.M); out["j66_neg"] = bool(dr.neg); out["j66_cap"] = bool(dr.capped)
                    for (var, n_, tl), (i0, s0, sec, po, px) in zip(mine, dr.run(mine, nn, extra=self.extra)):
                        name = f"{var}|{n_}|{tl}"; out["w|"+name] = bool(abs(i0-dr.it) > dr.nwf); out["po|"+name] = float(po); out["Lh|"+name] = float((i0-dr.it)*dr.dL)
                        if len(px): out["pw|"+name] = px.astype(np.float64); out["ww|"+name] = np.array([abs(i0-dr.it) > w for w in dr.nwx])
                    del dr
            elif mine:
                grp = J9.Group59(B, Gd, G, kst, sd, max(nn(a[1]) for a in mine), ckG)
                for (var, n_, tl), (i0, s0, sec, po) in zip(mine, grp.run(B, G, mine, nn)):
                    name = f"{var}|{n_}|{tl}"; out["w|"+name] = bool(abs(i0-it) > grp.nwf); out["po|"+name] = float(po)
                del grp
            if kst == "on":
                for n_ in sorted({a[1] for a in self.arms}, key=str):
                    out[f"Kco|{n_}"] = float(6*sd*G["on"]["kq"][:nn(n_)].min()/(2*np.pi)) if nn(n_) else np.nan
        Gd, G = keep["on"]; D = ST["on"]
        for n_d, sfx in self.diag_ns:               # Job 61's diagnostics, unchanged
            n = min(int(n_d), nC)
            if n < 1: continue
            d, Pun, PEu, PPu = H.setup(B, G, "ref", n, "t1")
            cp2 = D["cP"][:n]**2; own = np.maximum(cp2.sum(1), 1e-300); w_ = cp2/own[:, None]; unm = w_ @ Pun
            eP = G["on"]["eP"][:n]; r = d[None, :]-(eP.sum(0)[None, :]-eP)
            out["d_dphi"+sfx] = np.angle((r*np.conj(eP)).sum(1)).astype(f32); out["d_bun"+sfx] = (own/(own+unm)).astype(f32)
            ce2 = B["cE"][:n]**2; ownE = np.maximum(ce2.sum(1), 1e-300); out["d_bunE"+sfx] = (ownE/(ownE+(ce2/ownE[:, None]) @ Pun)).astype(f32)
            PPfar = D["cumPPfar"][-1]-D["cumPPfar"][n]+D["PPn_far"]
            out["d_cmp"+sfx] = np.stack([w_ @ PEu, w_ @ PPfar, w_ @ (PPu-PPfar), w_ @ B["seab"], w_ @ B["Nb"]], 1).astype(f32)
            out["d_kap"+sfx] = D["kap"][:n].astype(np.float64)
            out["d_mov"+sfx] = ((B["fE"][:n]-D["fP"][:n])*B["Ts"]).astype(f32); out["d_pf"+sfx] = D["pf"][:n].astype(f32)
            if "g_cand" in loc: out["d_g"+sfx] = loc["g_cand"][B["order"]][:n].astype(f32)
        GP.cupy().get_default_memory_pool().free_all_blocks()
        return out
