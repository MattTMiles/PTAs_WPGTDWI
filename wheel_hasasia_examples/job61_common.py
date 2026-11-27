# ================= JOB 61 -- the paper run: one configuration for every sky-based number =================
# Nothing here changes Jobs 43-59.  Built on gpuport_common / job54_common / job59_common.
#   draw_pat     ONE draw per sky of every binary's inclination (cos i uniform in -1..1) and polarisation angle (uniform in 0..pi),
#                rng [59, 3, seed0, sky].  Used by the fit (Pat61), by the choice of known binaries and by the detectable count (com_snr2).
#   com_snr2     Job 59 Part 1 (job58b_partC.detect, common treatment) with the inclination in the signal:
#                SNR^2 = a^T C^-1 a + b^T C^-1 b,  a_i = F+ (1+c^2)/2,  b_i = Fx c  (per pulsar i), scaled so that the mean over sky,
#                inclination and polarisation of a_i^2 + b_i^2 gives the machine's 0.2 * 2 Psig;
#                C = diag(timing noise + other pulsar terms) + (other Earth terms) x Hellings-Downs.  pat=False: Job 59's formula.
#   Pat61        job59_common.Pat generalised (any inner hook; pat=False passes through).  Power of binary k in pulsar i, Earth term and
#                pulsar term alike, times g = (a_i^2 + b_i^2) / (2/15).  Timing noise unchanged.
#   Joint61      job59_common.Joint59 (fit + posterior probability outside +-0.25 pc of the tallest peak, truth on the grid) with
#                * prior-width slices (every pulsar given the same width), with the probability
#                * diagnostics per known set: share of its bins held by each known binary as a pulsar term and as an Earth term,
#                  phase error, what the pulsar term competes with, bins moved, power kept, tooth constants
#   Dot          arrays for the Earth-term / pulsar-term dot plot of one pulsar (job57_six.Six "full", with patterns)
import numpy as np
import gpuport_common as GP, job54_common as H, job59_common as J9
G_MEAN = 2.0/15.0


def draw_pat(seed0, j, ns):
    r = np.random.default_rng([59, 3, seed0, j]); ci = r.uniform(-1, 1, ns); psi = r.uniform(0, np.pi, ns); return ci, psi


def amp_ab(sh, ph, ci, psi):
    """a = F+ (1+c^2)/2, b = Fx c, shape (source, pulsar)"""
    Fp, Fx = J9.patterns(sh, ph, psi); return Fp*((1+ci**2)/2)[:, None], Fx*ci[:, None]


def com_snr2(st, arr, j, seed0=8000, pat=True, return_g=False):
    if not pat: return J9.com_snr2(st, arr, j)
    nf = np.asarray(arr["nfac"], float); ph = J9.phat_of(arr); n = len(nf); cand = st["cand"]; ns = st["nsrc"]
    ci, psi = draw_pat(seed0, j, ns); a, b = amp_ab(J9.shat_of(j, ns, seed0)[cand], ph, ci[cand], psi[cand])
    Psig, Nt = st["Psig"], st["Nt"]; PE = np.maximum(st["oth_bg_mean"]-st["oth_opt_mean"], 0); PP = st["oth_opt_mean"]
    rho = J9.hd(np.clip(ph @ ph.T, -1, 1)); np.fill_diagonal(rho, 1.0); s2 = 0.2*2*Psig/G_MEAN; com = np.empty(len(cand))
    for c in range(len(cand)):
        Cm = PE[c]*rho; Cm[np.diag_indices(n)] += Nt[c]/nf**2+PP[c]
        sol = np.linalg.solve(Cm, np.stack([a[c], b[c]], 1)); com[c] = s2[c]*(a[c] @ sol[:, 0]+b[c] @ sol[:, 1])
    return (com, (a**2+b**2)/G_MEAN) if return_g else com


class Pat61:
    def __init__(self, inner, pat=True): self.inner = inner; self.pat = pat; self.key = None
    def sky(self, loc): return self.inner.sky(loc)
    def psr(self, loc):
        if not self.pat: return self.inner.psr(loc)
        j = loc["j"]
        if self.key != j: self.ci, self.psi = draw_pat(loc["seed0"], j, len(loc["f2"])); self.key = j
        a, b = amp_ab(loc["shat"], loc["phat"][loc["i"]][None, :], self.ci, self.psi)
        g = np.maximum((a[:, 0]**2+b[:, 0]**2)/G_MEAN, 1e-12); cand = loc["cand"]; l2 = dict(loc)
        l2["P0"] = loc["P0"]*g; l2["Pc"] = loc["Pc"]*g[cand]; l2["rho_off"] = loc["rho_off"]*np.sqrt(g[cand]); l2["g_cand"] = g[cand]
        return self.inner.psr(l2)


class Joint61:
    def __init__(self, rank, arms, diag_ns=(), sig_arms=(), sigs=()):
        self.rank = rank; self.arms = list(arms); self.diag_ns = tuple(diag_ns); self.sig_arms = list(sig_arms); self.sigs = tuple(sigs); self._cache = {}

    def sky(self, loc):
        self._cache.clear(); GP.cupy().get_default_memory_pool().free_all_blocks(); return {}

    def psr(self, loc):
        VAR = H.VAR; i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i]); f32 = np.float32
        need = {VAR[v][k] for (v, _, _) in self.arms+self.sig_arms for k in (0, 1)} | {"on"}
        B = GP.build_gpu(loc, self.rank[loc["j"]], need, self._cache); nC = B["nC"]; ST = B["ST"]; out = {"nC": int(nC)}
        B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, nC)
        nn = lambda n_: nC if n_ == "all" else min(n_, nC); ckG = {}; keep = {}
        for sg in self.sigs:                       # every pulsar given the same prior width; the truth keeps its place in units of the width
            sds = float(sg); tag = f"|s{sg:g}"
            for kst in sorted({VAR[a[0]][0] for a in self.sig_arms}, reverse=True):
                mine = [a for a in self.sig_arms if VAR[a[0]][0] == kst]; sts = {VAR[a[0]][k] for a in mine for k in (0, 1)} | {kst}
                Gd = GP.grid_gpu(ST[kst]["kap"], sds); it = int(np.clip(np.rint((Lt/sd*sds-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); Lts = Gd["L0"]+Gd["dL"]*it
                G = H.phasors(dict(B, ST={st: ST[st] for st in sts}), Gd, Lts)
                grp = J9.Group59(B, Gd, G, kst, sds, max(nn(a[1]) for a in mine), ckG)
                for (var, n_, tl), (i0, s0, sec, po) in zip(mine, grp.run(B, G, mine, nn)):
                    name = f"{var}|{n_}|{tl}{tag}"; out["w|"+name] = bool(abs(i0-it) > grp.nwf); out["po|"+name] = float(po)
                del grp
        for kst in sorted({VAR[a[0]][0] for a in self.arms} | {"on"}, reverse=True):
            mine = [a for a in self.arms if VAR[a[0]][0] == kst]; sts = {VAR[a[0]][k] for a in mine for k in (0, 1)} | {kst}
            Gd = GP.grid_gpu(ST[kst]["kap"], sd); it = int(np.clip(np.rint((Lt-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); Lts = Gd["L0"]+Gd["dL"]*it
            G = H.phasors(dict(B, ST={st: ST[st] for st in sts}), Gd, Lts); keep[kst] = (Gd, G)
            if kst == "on": out["j_dL"] = float(Gd["dL"]); out["j_cap"] = bool(Gd["capped"]); out["Lt_grid"] = float(Lts)
            if mine:
                grp = J9.Group59(B, Gd, G, kst, sd, max(nn(a[1]) for a in mine), ckG)
                for (var, n_, tl), (i0, s0, sec, po) in zip(mine, grp.run(B, G, mine, nn)):
                    name = f"{var}|{n_}|{tl}"
                    out["w|"+name] = bool(abs(i0-it) > grp.nwf); out["po|"+name] = float(po)
                del grp
            if kst == "on":
                for n_ in sorted({a[1] for a in self.arms}, key=str):
                    out[f"Kco|{n_}"] = float(6*sd*G["on"]["kq"][:nn(n_)].min()/(2*np.pi)) if nn(n_) else np.nan
        Gd, G = keep["on"]; D = ST["on"]
        for n_d, sfx in self.diag_ns:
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
        if GP.FREE == "psr": GP.cupy().get_default_memory_pool().free_all_blocks()
        return out


class Dot:
    """one pulsar of one sky: every bin to 100 nHz and the strongest sources (nearest bin, no leakage; as job57_six.Six)"""
    def __init__(self, psr): self.want = psr; self.full = None
    def sky(self, loc): return {}
    def psr(self, loc):
        if loc["i"] != self.want: return {}
        f2, P0, sc, Ts, rt = loc["f2"], loc["P0"], loc["sc"], loc["Ts"], loc["rt"]; fP, pf = loc["fP_all"], loc["pf_all"]; nb = int(1.0e-7*Ts)+1; fb = np.arange(1, nb+1)/Ts
        bE = np.clip(np.rint(f2*Ts).astype(int)-1, 0, nb-1); bP = np.clip(np.rint(fP*Ts).astype(int)-1, 0, nb-1); PE = P0*sc; PP = P0*pf*sc
        tE = np.bincount(bE, weights=PE, minlength=nb); tP = np.bincount(bP, weights=PP, minlength=nb)
        sea = 2.0*np.atleast_1d(loc["bsea"](fb))*rt; tot = tE+tP+sea
        Nb = (loc["Pc"]*sc*2.0/np.maximum(loc["rho_off"], 1e-300)**2/loc["fc"]**3)[0]*fb**3
        keep = np.union1d(np.argsort(-np.maximum(PE, PP)*(f2 <= 1e-7))[:3000], loc["cand"])
        self.full = dict(fb=fb, tE=tE, tP=tP, sea=sea, Nb=Nb, idx=keep, fE=f2[keep], fP=fP[keep], PE=PE[keep], PP=PP[keep], sE=(PE/tot[bE])[keep], sP=(PP/tot[bP])[keep],
                         cand=loc["cand"].copy(), g=loc.get("g_cand"), pri=float(loc["pri"][loc["i"]]), L_pc=float(loc["Lpc"]), Ts=float(Ts))
        return {}
