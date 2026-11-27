# ================= JOB 63 -- data for the Letter's first two figures (no new results) =================
# Configuration exactly as Job 61 (job61_common / job61_run): standard holodeck skies, the 135 real pulsars, 100 ns, antenna patterns on,
# twelve loudest binaries (common-background ranking with patterns) known.
#   H.VAR["q1on"]  clean sky with the pulsar term's time delay ON: known binaries + timing noise only, templates as in the reference fit.
#                  (the running tally's step 1, "q1", has the time delay off; both are run.)  Added to the table at import; no earlier arm changes.
#   Multi          several hooks in one pass of the collector.
#   Stack63        per pulsar: number of binaries per bin of share (60 logarithmic bins, 1e-5 to 1), as Earth terms and as pulsar terms, for all
#                  binaries (Earth-term frequency <= 100 nHz) and for Earth-term frequency <= 33 nHz; and the number above 1%, 10%, 50%.
#                  Share exactly as fig2_dotplot.json / Job 62: nearest bin k/T of the span, share of the bin's total gravitational-wave power.
#   Surf           one pulsar: the fit's S(L) and the log-likelihood without the prior, for the realistic and the clean skies (job54_common.stat_fft).
import numpy as np
import gpuport_common as GP, job54_common as H, job61_common as M
H.VAR.setdefault("q1on", ("on", "on", False, 0.0, 0.0))
NBH = 60; TH3 = (0.01, 0.1, 0.5)
hidx = lambda s: np.floor((np.log10(np.maximum(s, 1e-300))+5.0)*NBH/5.0).astype(int)


def shares(loc):
    f2, P0, sc, Ts, rt = loc["f2"], loc["P0"], loc["sc"], loc["Ts"], loc["rt"]; fP, pf = loc["fP_all"], loc["pf_all"]; nb = int(1.0e-7*Ts)+1; fb = np.arange(1, nb+1)/Ts
    bE = np.clip(np.rint(f2*Ts).astype(int)-1, 0, nb-1); bP = np.clip(np.rint(fP*Ts).astype(int)-1, 0, nb-1); PE = P0*sc; PP = P0*pf*sc
    tot = np.bincount(bE, weights=PE, minlength=nb)+np.bincount(bP, weights=PP, minlength=nb)+2.0*np.atleast_1d(loc["bsea"](fb))*rt
    return PE/tot[bE], PP/tot[bP]


class Multi:
    def __init__(self, *hooks): self.hooks = hooks
    def sky(self, loc):
        out = {}
        for h in self.hooks: out.update(h.sky(loc))
        return out
    def psr(self, loc):
        out = {}
        for h in self.hooks: out.update(h.psr(loc))
        return out


class Stack63:
    def __init__(self): self.h = []; self.c = []
    def psr(self, loc):
        sE, sP = shares(loc); f2 = loc["f2"]; h = np.zeros((2, 2, NBH), np.int32); c = np.zeros((2, 2, 3), np.int32)
        for k, m in enumerate((f2 <= 1e-7, f2 <= 33e-9)):
            for t, s in enumerate((sE[m], sP[m])):
                b = hidx(s); b = np.where(s >= 1.0, NBH-1, b); ok = (b >= 0) & (b < NBH); h[k, t] = np.bincount(b[ok], minlength=NBH); c[k, t] = [(s > x).sum() for x in TH3]
        self.h.append(h); self.c.append(c); return {}
    def sky(self, loc):
        out = dict(j63_h=np.array(self.h), j63_c=np.array(self.c)); self.h = []; self.c = []; return out


class Surf:
    def __init__(self, rank, psr, n=12): self.rank = rank; self.want = psr; self.n = n; self._cache = {}; self.out = None
    def sky(self, loc): return {}
    def psr(self, loc):
        if loc["i"] != self.want: return {}
        i = loc["i"]; Lt = loc["Lt"]; sd = float(loc["pri"][i]); n = self.n
        B = GP.build_gpu(loc, self.rank[loc["j"]], {"on", "off"}, self._cache); ST = B["ST"]; B["phi"] = np.random.default_rng([54, 7, loc["seed0"], loc["j"], i]).uniform(0, 2*np.pi, B["nC"])
        out = dict(sd=sd, L_pc=float(loc["Lpc"]), Lt=float(Lt), Ts=float(loc["Ts"]), cases={})
        for var in ("ref", "q1on", "q1"):
            kst = H.VAR[var][0]; Gd = GP.grid_gpu(ST[kst]["kap"], sd); it = int(np.clip(np.rint((Lt-Gd["L0"])/Gd["dL"]), 0, Gd["M"]-1)); Lts = Gd["L0"]+Gd["dL"]*it
            G = H.phasors(B, Gd, Lts); d, Pun, PEu, PPu = H.setup(B, G, var, n, "t1"); lnL = H.stat_fft(B, Gd, G, var, n, d, Pun); Lg = Gd["L0"]+Gd["dL"]*np.arange(Gd["M"]); S = lnL-Lg**2/(2*sd**2)
            out["cases"][var] = dict(off=Lg-Lts, lnL=lnL, S=S, dL=float(Gd["dL"]), i0=int(np.argmax(S)), it=it, Lts=float(Lts), i0L=int(np.argmax(lnL)))
            if var == "ref":
                D = ST["on"]; cp2 = D["cP"][:n]**2; own = np.maximum(cp2.sum(1), 1e-300); ce2 = B["cE"][:n]**2; ownE = np.maximum(ce2.sum(1), 1e-300)
                out["fit_share_P"] = own/(own+(cp2/own[:, None]) @ Pun); out["fit_share_E"] = ownE/(ownE+(ce2/ownE[:, None]) @ Pun)
        o = B["order"][:n]; src = loc["cand"][o]; sE, sP = shares(loc)
        out.update(fE=B["fE"][:n], fP=ST["on"]["fP"][:n], kap_on=ST["on"]["kap"][:n], kap_off=ST["off"]["kap"][:n], mu=np.asarray(loc["mu"])[o], pf=ST["on"]["pf"][:n], sE=sE[src], sP=sP[src], src=src, g=loc.get("g_cand", np.ones(len(loc["cand"])))[o])
        self.out = out; return {}
