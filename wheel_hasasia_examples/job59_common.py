# ================= JOB 59 -- common-background known set, posterior-probability certification, antenna patterns =================
# Nothing here changes Jobs 43-58: new hook classes built on gpuport_common / job54_common.
#   Joint59    the joint fit of gpuport_common.JointGPU (same bins, same draws, same statistic) that also returns, per arm,
#              po = posterior probability that the distance lies MORE than 0.25 pc from the tallest peak (e^S normalised over
#              the prior range, +-3 sigma_d).  As fixed in Job 58a: the true distance is moved to the nearest grid point
#              (shift <= half a grid step <= 0.025 pc) so the discrete posterior is exact, and "right" and the probability use
#              the same window, the grid points within floor(0.25 pc / step) of the peak.
#   com_snr2   Job 58b Part C `detect`, common treatment, on the full array: SNR^2 of every candidate with the other binaries'
#              Earth terms as ONE wave field (Hellings-Downs correlated between pulsars), real antenna patterns.
#   Both       two hooks in one pass of the collector (second one's arm keys renamed to known set "com").
#   Pat        Part 3: every binary's Earth term and pulsar term scaled, pulsar by pulsar, by the real antenna response
#              for a random inclination and polarisation angle; mean over sky, inclination and polarisation = 1.
import numpy as np
import gpuport_common as GP, job54_common as H
SEED0 = 8000


def phat_of(arr):
    return np.stack([np.cos(arr["dec"])*np.cos(arr["ra"]), np.cos(arr["dec"])*np.sin(arr["ra"]), np.sin(arr["dec"])], 1)


def shat_of(j, ns, seed0=SEED0):          # job50_common.collect50, array branch: one position per source per sky
    rs = np.random.default_rng([58, 1, seed0, j]); cz = rs.uniform(-1, 1, ns); az = rs.uniform(0, 2*np.pi, ns)
    return np.stack([np.sqrt(1-cz**2)*np.cos(az), np.sqrt(1-cz**2)*np.sin(az), cz], 1)


def hd(c):
    x = np.clip((1-c)/2, 1e-12, 1.0); r = 1.5*x*np.log(x)-x/4+0.5; return np.where(c > 1-1e-12, 1.0, r)


def patterns(sh, ph, psi):
    """F+, Fx (source, pulsar) for sources at sh, pulsars at ph, polarisation angle psi (job58b_partC.detect, same axes)"""
    zax = np.array([0, 0, 1.0]); e1 = np.cross(sh, zax); e1 /= np.maximum(np.linalg.norm(e1, axis=1), 1e-12)[:, None]; e2 = np.cross(sh, e1)
    m = np.cos(psi)[:, None]*e1+np.sin(psi)[:, None]*e2; q = -np.sin(psi)[:, None]*e1+np.cos(psi)[:, None]*e2
    pm = m @ ph.T; pq = q @ ph.T; den = np.maximum(1-sh @ ph.T, 1e-6)
    return 0.5*(pm**2-pq**2)/den, pm*pq/den


def com_snr2(st, arr, j, common=True):
    """SNR^2 per candidate (order of st['cand']); common=False: the same with the background independent in every pulsar"""
    nf = np.asarray(arr["nfac"], float); ph = phat_of(arr); n = len(nf); sh = shat_of(j, st["nsrc"])[st["cand"]]
    Psig, Nt = st["Psig"], st["Nt"]; PE = np.maximum(st["oth_bg_mean"]-st["oth_opt_mean"], 0); PP = st["oth_opt_mean"]
    rho = hd(np.clip(ph @ ph.T, -1, 1)); np.fill_diagonal(rho, 1.0)
    psi = np.random.default_rng([58, 4, j]).uniform(0, np.pi, len(sh)); Fp, Fx = patterns(sh, ph, psi); s2 = 0.2*2*Psig*3.0
    if not common: return s2*((Fp**2+Fx**2)/(Nt[:, None]/nf[None, :]**2+PP[:, None]+PE[:, None])).sum(1)
    com = np.empty(len(sh))
    for c in range(len(sh)):
        Cm = PE[c]*rho; Cm[np.diag_indices(n)] += Nt[c]/nf**2+PP[c]
        sol = np.linalg.solve(Cm, np.stack([Fp[c], Fx[c]], 1)); com[c] = s2[c]*(Fp[c] @ sol[:, 0]+Fx[c] @ sol[:, 1])
    return com


class Group59(GP._Group):
    def __init__(self, *a):
        super().__init__(*a); self.nwf = int(np.floor(H.TW/self.dL+1e-9))

    def solve(self, n, d, Pun):
        cp = self.cp; N = self.N; M = self.M; ck = self.ck[:n]; q = self.q[:n]
        W = 2.0*(ck @ (cp.conj(d)/Pun))*self.ph0[:n]
        cw = ck/cp.sqrt(Pun)[None, :]; Gp = (cw @ cp.conj(cw).T)*self.ph[:n, :n]
        buf = cp.zeros(2*N); GP._scatter()(q, W, 1.0, buf); GP._scatter()(self.dq[:n, :n], Gp, -1.0, buf)
        S = cp.fft.ifft(buf.view(cp.complex128), norm="forward").real[:M]+self.pr
        i0 = cp.argmax(S); smax = S.max(); dist = cp.abs(self.idx-i0); e = cp.exp(S-smax)
        return cp.stack([i0.astype(cp.float64), smax, cp.where(dist > self.nw, S, -cp.inf).max(), cp.where(dist > self.nwf, e, 0.0).sum()/e.sum()])

    def run(self, B, G, arms, nn):
        cp = self.cp; SU = [H.setup(B, G, var, nn(n_), tl)[:2] for (var, n_, tl) in arms]
        dG = cp.asarray(np.array([s_[0] for s_ in SU])); PG = cp.asarray(np.array([s_[1] for s_ in SU]))
        R = cp.asnumpy(cp.stack([self.solve(nn(a[1]), dG[k], PG[k]) for k, a in enumerate(arms)]))
        return [(int(r[0]), float(r[1]), float(r[2]), float(r[3])) for r in R]


class Joint59:
    def __init__(self, rank, arms, diag_ns=()):
        self.rank = rank; self.arms = list(arms); self.diag_ns = tuple(diag_ns); self._cache = {}

    def sky(self, loc):
        self._cache.clear(); GP.cupy().get_default_memory_pool().free_all_blocks(); return {}

    def psr(self, loc):
        VAR = H.VAR; i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i])
        need = {VAR[v][k] for (v, _, _) in self.arms for k in (0, 1)} | ({"on"} if self.diag_ns else set())
        B = GP.build_gpu(loc, self.rank[loc["j"]], need, self._cache); nC = B["nC"]; ST = B["ST"]; out = {"nC": int(nC)}
        B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, nC)
        nn = lambda n_: nC if n_ == "all" else min(n_, nC); ckG = {}; keep = {}
        for kst in sorted({VAR[a[0]][0] for a in self.arms} | ({"on"} if self.diag_ns else set()), reverse=True):
            mine = [a for a in self.arms if VAR[a[0]][0] == kst]; sts = {VAR[a[0]][k] for a in mine for k in (0, 1)} | {kst}
            Gd = GP.grid_gpu(ST[kst]["kap"], sd); it = int(np.clip(np.rint((Lt-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); Lts = Gd["L0"]+Gd["dL"]*it
            G = H.phasors(dict(B, ST={st: ST[st] for st in sts}), Gd, Lts); keep[kst] = (Gd, G)
            if kst == "on": out["j_dL"] = float(Gd["dL"]); out["j_cap"] = bool(Gd["capped"]); out["Lt_grid"] = float(Lts)
            if mine:
                grp = Group59(B, Gd, G, kst, sd, max(nn(a[1]) for a in mine), ckG)
                for (var, n_, tl), (i0, s0, sec, po) in zip(mine, grp.run(B, G, mine, nn)):
                    name = f"{var}|{n_}|{tl}"
                    out["w|"+name] = bool(abs(i0-it) > grp.nwf); out["m|"+name] = float(s0-sec); out["po|"+name] = float(po); out["Lh|"+name] = float(Gd["L0"]+Gd["dL"]*i0)
                del grp
            if kst == "on":
                for n_ in sorted({a[1] for a in self.arms}, key=str):
                    out[f"Kco|{n_}"] = float(6*sd*G["on"]["kq"][:nn(n_)].min()/(2*np.pi)) if nn(n_) else np.nan
        for n_d, sfx in self.diag_ns:        # share of its bins held by each known pulsar term (job54_common d_bun_on)
            n = min(int(n_d), nC)
            if n < 1: continue
            Gd, G = keep["on"]; d, Pun, _, _ = H.setup(B, G, "ref", n, "t1"); cp2 = ST["on"]["cP"][:n]**2; own = cp2.sum(1); unm = (cp2/np.maximum(own, 1e-300)[:, None]) @ Pun
            out["d_bun_on"+sfx] = (own/(own+unm)).astype(np.float32)
        if GP.FREE == "psr": GP.cupy().get_default_memory_pool().free_all_blocks()
        return out


class Both:
    def __init__(self, a, b=None): self.a = a; self.b = b
    def sky(self, loc):
        self.a.sky(loc)
        if self.b is not None: self.b.sky(loc)
        return {}
    def psr(self, loc):
        out = self.a.psr(loc)
        if self.b is not None:
            for k, v in self.b.psr(loc).items():
                p = k.split("|")
                if p[0] in ("w", "m", "po", "Lh"): p[2] = "com"; out["|".join(p)] = v
                elif p[0] == "Kco": out["Kco|com"] = v
        return out


G_MEAN = 2.0/15.0       # mean over sky, inclination, polarisation of (F+ (1+c^2)/2)^2 + (Fx c)^2


class Pat:
    """Part 3.  Inclination cos i uniform in (-1, 1) and polarisation angle uniform in (0, pi) for every source of a sky,
    rng [59, 3, seed0, sky].  Power of source k in pulsar i (Earth term and pulsar term alike) is multiplied by
    g = [(F+ (1+c^2)/2)^2 + (Fx c)^2] / (2/15).  The timing noise is left as it was (rho_off is rescaled with Pc so that
    job54_common.build's Nb = Pc sc 2 / rho_off^2 does not change)."""
    def __init__(self, inner): self.inner = inner; self.key = None
    def sky(self, loc): return self.inner.sky(loc)
    def gains(self, loc):
        j = loc["j"]
        if self.key != j:
            ns = len(loc["f2"]); r = np.random.default_rng([59, 3, loc["seed0"], j]); self.ci = r.uniform(-1, 1, ns); self.psi = r.uniform(0, np.pi, ns); self.key = j
        Fp, Fx = patterns(loc["shat"], loc["phat"][loc["i"]][None, :], self.psi)
        return np.maximum(((Fp[:, 0]*(1+self.ci**2)/2)**2+(Fx[:, 0]*self.ci)**2)/G_MEAN, 1e-12)
    def psr(self, loc):
        g = self.gains(loc); cand = loc["cand"]; l2 = dict(loc)
        l2["P0"] = loc["P0"]*g; l2["Pc"] = loc["Pc"]*g[cand]; l2["rho_off"] = loc["rho_off"]*np.sqrt(g[cand])
        out = self.inner.psr(l2); out["g12"] = g[cand][np.argsort(self.inner.a.rank[loc["j"]][1])[::-1][:12]].astype(np.float32)
        return out
