# ================= JOB 67 -- per-bin fit against a fit made from timing residuals =================
# Nothing here changes Jobs 43-66.  Joint67 runs, for one pulsar and the known sets asked for (arm "ref", timing x1):
#   d66    job66_common.Direct66, untouched (the paper run)
#   bin    this file's code with the paper run's kernel: amplitude sqrt(P) sinc((f - f_bin) T), no negative-frequency term.  Must equal d66.
#   neg    bin + the negative-frequency term sqrt(P) e^(-i theta) sinc((f + f_bin) T)
#   wt     bin + the leaked amplitude weighted at the bin's frequency, (f_bin / f)^1.5 (see below)
#   time   REAL RESIDUALS: time series at the 14-day cadence, exact discrete Fourier transform at k/T; the fit's variance per bin = the exact
#          expected power of everything not in the template (random phases)
#   timeb  the same amplitudes and template as "time" but with the paper run's variance per bin (what a per-bin user would assume)
#   tm     "time" after removing a quadratic and annual + semi-annual sinusoids from the residuals by least squares (same projection on the template)
#
# Units.  The paper run's amplitude per bin is d = sqrt(h^2 f T) e^(i theta) for a term of strain h at frequency f; white timing noise of rms sigma
# per epoch has variance N_b = 16 pi^2 sigma^2 T f_b^3 / n_t per bin (job54_common.py:35).  A residual r(t) = A cos(2 pi f (t - t_mid) + theta),
# A = h / (2 pi f), transformed as X_b = (2 / n_t) sum_n r(t_n) exp(-2 pi i f_b (t_n - t_mid)), gives white-noise variance 4 sigma^2 / n_t, so
#     d_b = c_b X_b,   c_b = 2 pi f_b sqrt(f_b T).
# A term at f then lands in bin b with amplitude sqrt(P) (f_b / f)^1.5 [e^(i theta) D(f - f_b) + e^(-i theta) D(f + f_b)],
# D(x) = sin(pi x T) / (n_t sin(pi x T / n_t)) (the sinc of a sampled series).  With the phase defined at mid-span there is NO leakage phase factor.
# Sampling: n_t = round(T / 14 d) epochs, spacing T / n_t (14.0003 d at 45 yr, 13.994 d at 20 yr), so the fit's frequencies k/T are exact Fourier
# frequencies; sigma is scaled by sqrt(n_t / (T / 14 d)) so that the noise per bin is the paper run's exactly.
# Faint background in time: sum over the fit's bins of Re[(d_sea_b / c_b) exp(2 pi i f_b t)], d_sea the paper run's own complex Gaussian draw.
# White noise in time: a white Gaussian series whose transform at the fit's bins is the paper run's own draw (the other Fourier bins are fresh draws).
import os
import numpy as np
import gpuport_common as GP, job54_common as H, job66_common as M66
#   timec  "time" with the full covariance between bins of everything not in the template (real and imaginary parts, 2 n_bin x 2 n_bin), Gaussian
#   tmc    "tm" with the full covariance between bins
FITS = ("bin", "neg", "wt", "time", "timeb", "tm", "timec", "tmc"); MODE_OF = dict(bin="bin", neg="neg", wt="wt", time="time", timeb="time", tm="tm", timec="time", tmc="tm")
COVF = ("timec", "tmc", "sm1", "sm1tm", "sm2", "sm3")
# ---- Job 67b.  Part A: the same residuals, transform and template; only the covariance assumed for the unmodelled binaries changes ----
#   sm1    a stationary Gaussian process whose spectrum is THIS pulsar's own unmodelled residual power per bin (bins k = round(f T), k = 0 .. n_bin + XB;
#          k = 0 is everything below 0.5/T, the top bin takes everything above), flat within each bin; no knowledge of individual binaries
#   sm1tm  sm1 with the timing model removed
#   sm2    the same with the spectrum averaged over 200 skies and all pulsars (job67_spec.py pop)
#   sm3    one power law, residual power ~ f^(-13/3), for binaries and faint background together (amplitude and low cut-off from job67_spec.py pop)
# White noise is exact in all of them; the faint background is exact (it is already a smooth Gaussian component) in sm1, sm1tm, sm2.
# Part B (Joint67(common=True)): every binary's Earth term has one phase shared by all pulsars of the sky (common_earth below).
FITS_A = ("sm1", "sm1tm", "sm2", "sm3"); MODE_OF.update(sm1="time", sm1tm="tm", sm2="time", sm3="time")
COVK = dict(timec="exact", tmc="exact", sm1="own", sm1tm="own", sm2="pop", sm3="pl"); NSUB = 16; XB = 12
NCHK = 24; YR_S = None


class Kern:
    def __init__(self, Ts, nb, yr):
        cp = self.cp = GP.cupy(); self.Ts = float(Ts); self.nb = nb; nt = self.nt = int(round(Ts/(14*86400.0))); dt = self.dt = Ts/nt
        t = self.t = (cp.arange(nt)-(nt-1)/2.0)*dt; fb = self.fb = cp.arange(1, nb+1)/Ts; self.wb = 2*np.pi*fb; self.cb = 2*np.pi*fb*cp.sqrt(fb*Ts)
        self.W = (2.0/nt)*self.cb[None, :]*cp.exp(-1j*t[:, None]*self.wb[None, :])
        self.h = Ts/2; u = t/self.h; self.Om = 2*np.pi/yr
        Mx = self.Mx = cp.stack([cp.ones(nt), u, u*u, cp.cos(self.Om*t), cp.sin(self.Om*t), cp.cos(2*self.Om*t), cp.sin(2*self.Om*t)], 1)
        self.Gm = cp.linalg.solve(Mx.T @ Mx, Mx.T); self.Q = self.Gm @ self.W; self.W2 = self.W-Mx @ self.Q
        E = cp.exp(1j*t[:, None]*self.wb[None, :]); A = self.W2.T @ E; Bm = self.W2.T @ cp.conj(E)
        self.sea_tr = (cp.abs(A)**2+cp.abs(Bm)**2)/(4*self.cb[None, :]**2)          # variance after projection = sea_tr @ (variance per bin before)
        self.noise_tr = (cp.abs(self.W2)**2).sum(0)/(cp.abs(self.W)**2).sum(0)
        self.keep = self.noise_tr > 1e-3; self.keep2 = cp.concatenate([self.keep, self.keep])      # a bin the timing model removes outright (1/yr at 20 yr) is left out of the "tm" fits

    def cf(self, f): return 2*np.pi*f*self.cp.sqrt(f*self.Ts)

    def S(self, x):
        cp = self.cp; y = x*(self.dt/2); s = cp.sin(y); sm = cp.abs(s) < 1e-13
        return cp.where(sm, float(self.nt), cp.sin(self.nt*y)/cp.where(sm, 1.0, s))

    def mu(self, w):
        """sum_n M[n, p] exp(i w t_n), shape w.shape + (7,)"""
        cp = self.cp; a_ = self.nt*self.dt/2; b_ = self.dt/2; s = cp.sin(a_*w); c = cp.cos(a_*w); sb = cp.sin(b_*w); cb = cp.cos(b_*w)
        S0 = s/sb; num1 = a_*c*sb-b_*s*cb; S1 = num1/sb**2; S2 = ((b_*b_-a_*a_)*s*sb*sb-2*b_*cb*num1)/sb**3; Om = self.Om
        Sp, Sm, Sp2, Sm2 = self.S(w+Om), self.S(w-Om), self.S(w+2*Om), self.S(w-2*Om)
        return cp.stack([S0+0j, -1j*S1/self.h, -S2/self.h**2+0j, (Sp+Sm)/2+0j, 0.5j*(Sm-Sp), (Sp2+Sm2)/2+0j, 0.5j*(Sm2-Sp2)], -1)

    def kern(self, f, mode):
        """(a, b): a term of complex amplitude z (paper-run units) at frequency f gives z a_b + conj(z) b_b in bin b.  b is None when absent."""
        cp = self.cp; f = f[..., None]; fb = self.fb
        if mode in ("bin", "neg", "wt"):
            a = cp.sinc((f-fb)*self.Ts)
            if mode == "wt": a = a*(fb/f)**1.5
            return a, (cp.sinc((f+fb)*self.Ts) if mode == "neg" else None)
        w = 2*np.pi*f; wt = (fb/f)**1.5/self.nt; a = wt*self.S(w-self.wb); b = wt*self.S(w+self.wb)
        if mode == "time": return a, b
        mu = self.mu(w[..., 0]); c2 = 2*self.cf(f)
        return a-(mu @ self.Q)/c2, b-(cp.conj(mu) @ self.Q)/c2

    def apply(self, z, f, mode):
        """rows of z a + conj(z) b and of |z|^2 (|a|^2 + |b|^2)"""
        cp = self.cp; a, b = self.kern(f, mode); e = z[..., None]*a; p = cp.abs(a)**2
        if b is not None: e = e+cp.conj(z)[..., None]*b; p = p+cp.abs(b)**2
        return e, (cp.abs(z)**2)[..., None]*p

    def uv(self, f, mode):
        """real representation [Re X, Im X] of a unit term: X(theta) = cos(theta) u + sin(theta) v"""
        cp = self.cp; a, b = self.kern(f, mode); b = 0.0 if b is None else b; s = a+b; d = a-b
        return cp.concatenate([s.real, s.imag], -1), cp.concatenate([-d.imag, d.real], -1)

    def gram(self, amp, f, mode, chunk=20000):
        """covariance of [Re X, Im X] summed over terms with random phases"""
        C = self.cp.zeros((2*self.nb, 2*self.nb))
        for lo in range(0, len(f), chunk):
            u, v = self.uv(f[lo:lo+chunk], mode); w = (amp[lo:lo+chunk]**2/2)[:, None]; C += (u*w).T @ u+(v*w).T @ v
        return C

    def binpow(self, f, amp, KB):
        """residual variance [s^2] per bin k = round(f T) (top bin: everything above) of terms with paper-run amplitude amp"""
        cp = self.cp
        if len(f) == 0: return cp.zeros(KB+1)
        return cp.bincount(cp.minimum(cp.floor(f*self.Ts+0.5).astype(cp.int64), KB), weights=(amp/self.cf(f))**2/2.0, minlength=KB+1)

    def flat_terms(self, R):
        """NSUB sinusoids per bin (frequency, residual amplitude) standing for a spectrum that is flat within each bin, variance R[k] in bin k"""
        cp = self.cp; KB = len(R)-1; f = (cp.arange(KB+1)[:, None]-0.5+((cp.arange(NSUB)+0.5)/NSUB)[None, :])/self.Ts
        var = cp.repeat((R/NSUB)[:, None], NSUB, 1); var[0] = R[0]/(NSUB//2); ok = f > 0
        return f[ok], cp.sqrt(2.0*var[ok])

    def pl_terms(self, A, flo, KB):
        """the same for variance A x^(-13/3) dx, x = f T, between flo and KB + 0.5"""
        cp = self.cp; g = 13.0/3.0; n = int(np.ceil((KB+0.5-flo)*NSUB)); x = flo+(cp.arange(n)+0.5)/NSUB; lo = x-0.5/NSUB; hi = x+0.5/NSUB
        return x/self.Ts, cp.sqrt(2.0*A*(lo**(1-g)-hi**(1-g))/(g-1))

    def gram_ts(self, f, A, Wm, chunk=512):
        """covariance of [Re X, Im X] of sinusoids of residual amplitude A and random phase, through the transform Wm of their time series"""
        cp = self.cp; C = cp.zeros((2*self.nb, 2*self.nb))
        for lo in range(0, len(f), chunk):
            ph = 2*np.pi*f[lo:lo+chunk, None]*self.t[None, :]; a = A[lo:lo+chunk, None]
            for X in ((a*cp.cos(ph)) @ Wm, (a*cp.sin(ph)) @ Wm): u = cp.concatenate([X.real, X.imag], 1); C += 0.5*(u.T @ u)
        return C

    def series(self, f, amp, th):
        """residuals [s], rows x n_t: amp is the paper-run amplitude sqrt(P), th the phase at mid-span"""
        cp = self.cp; return (amp/self.cf(f))[:, None]*cp.cos(2*np.pi*f[:, None]*self.t[None, :]+th[:, None])

    def series_sum(self, f, amp, th, chunk=6000):
        r = self.cp.zeros(self.nt)
        for lo in range(0, len(f), chunk): r += self.series(f[lo:lo+chunk], amp[lo:lo+chunk], th[lo:lo+chunk]).sum(0)
        return r

    def white(self, dtim, sig, rng):
        """white Gaussian series (rms sig) whose transform at the fit's bins is dtim / c_b exactly"""
        nt = self.nt; nr = nt//2+1; R = (rng.normal(0, 1, nr)+1j*rng.normal(0, 1, nr))*np.sqrt(nt*sig**2/2); R[0] = rng.normal(0, 1)*np.sqrt(nt)*sig
        if nt % 2 == 0: R[-1] = rng.normal(0, 1)*np.sqrt(nt)*sig
        k = np.arange(1, self.nb+1); R[k] = (nt/2.0)*np.exp(-1j*2*np.pi*k/self.Ts*(nt-1)*self.dt/2)*dtim/self.cp.asnumpy(self.cb)
        return np.fft.irfft(R, n=nt)


def common_earth(B, loc, cache):
    """Job 67b Part B: one Earth-term phase per binary, shared by every pulsar of the sky (the paper run draws one per pulsar).
    Each pulsar keeps its own antenna response (already in the amplitudes).  Everything build_gpu derived from the phases is rebuilt."""
    cp = GP.cupy(); th = np.random.default_rng([67, 3, loc["seed0"], loc["j"]]).uniform(0, 2*np.pi, len(loc["f2"]))
    thE = th[B["non"]]; thC = th[loc["cand"]][B["order"]]; zE = cp.asarray(B["aE"])*cp.exp(1j*cp.asarray(thE)); sE = cache["sE"]; eE = np.exp(1j*thC)[:, None]*B["cE"]
    B.update(thE=thE, thC=thC, dEn=cp.asnumpy((zE.real @ sE)+1j*(zE.imag @ sE)), eE=eE, cumE=np.vstack([np.zeros(B["nb"]), np.cumsum(eE, 0)]))


class Joint67:
    def __init__(self, rank, ns, yr, fits=FITS, common=False, pop=None):
        self.rank = rank; self.ns = tuple(ns); self.yr = yr; self.fits = tuple(fits); self._cache = {}; self._K = {}; self.common = common; self.pop = pop; self._G = {}

    def sky(self, loc):
        self._cache.clear(); GP.cupy().get_default_memory_pool().free_all_blocks(); return {}

    def psr(self, loc):
        cp = GP.cupy(); i = loc["i"]; j = loc["j"]; Lt = loc["Lt"]; sd = float(loc["pri"][i]); f32 = np.float32
        B = GP.build_gpu(loc, self.rank[j], {"on"}, self._cache); nC = B["nC"]; D = B["ST"]["on"]; nb = B["nb"]; Ts = float(B["Ts"]); out = {"nC": int(nC)}
        B["phi"] = np.random.default_rng([54, 7, loc["seed0"], j, i]).uniform(0, 2*np.pi, nC)
        if self.common: common_earth(B, loc, self._cache)
        nn = sorted({min(n, nC) for n in self.ns if min(n, nC) > 0}); nmax = nn[-1]
        dr = M66.Direct66(B, loc, D, sd, Lt)
        for n, (i0, s0, _, po, _) in zip(nn, dr.run([("ref", n, "t1") for n in nn], lambda n_: n_)):
            out[f"w|d66|{n}"] = bool(abs(i0-dr.it) > dr.nwf); out[f"po|d66|{n}"] = float(po); out[f"Lh|d66|{n}"] = float((i0-dr.it)*dr.dL)
        if (Ts, nb) not in self._K: self._K[(Ts, nb)] = Kern(Ts, nb, self.yr)
        K = self._K[(Ts, nb)]; G = cp.asarray
        # ---- every term of this pulsar: frequency, amplitude sqrt(P), phase (the paper run's own) ----
        thPc = np.asarray(D["kap"], float)*dr.Lts+B["phi"]
        fEn, aEn, tEn = G(loc["f2"][B["non"]]), G(B["aE"]), G(B["thE"]); fPn, aPn, tPn = G(D["fPn"]), G(D["aP"]), G(B["thP"])
        fEc, aEc, tEc = G(B["fE"]), G(dr.sqP), G(B["thC"]); fPc, aPc, tPc = G(D["fP"]), G(dr.sqP*np.sqrt(D["pf"])), G(thPc)
        dsea = G(B["d_sea"]); dtim = G(B["d_tim1"]); seab = G(B["seab"]); Nb = G(B["Nb"])
        modes = list(dict.fromkeys(MODE_OF[f] for f in self.fits)); dm = {}; Pm = {}; Cm = {}; cchk = 0.0
        for md in modes:
            eE, pE = K.apply(aEc*cp.exp(1j*tEc), fEc, md); eP, pP = K.apply(aPc*cp.exp(1j*tPc), fPc, md)
            xE, qE = K.apply(aEn*cp.exp(1j*tEn), fEn, md); xP, qP = K.apply(aPn*cp.exp(1j*tPn), fPn, md)
            vs, vn = (K.sea_tr @ seab, Nb*K.noise_tr) if md == "tm" else (seab, Nb)
            base = eP.sum(0)+xE.sum(0)+xP.sum(0); pb = qE.sum(0)+qP.sum(0)+vs+vn
            dm[md] = {n: (base+eE[n:].sum(0), eE, eP) for n in nn}; Pm[md] = {n: pb+pE[n:].sum(0)+pP[n:].sum(0) for n in nn}
            cfh = [f for f in self.fits if f in COVF and MODE_OF[f] == md]
            if cfh:
                Wm = K.W if md == "time" else K.W2; Wr = cp.concatenate([Wm.real, Wm.imag], 1); s2 = float(B["Nb"][0]/cp.asnumpy(K.cb)[0]**2*K.nt/4.0)
                Cw = s2*(Wr.T @ Wr); Cs = K.gram(cp.sqrt(seab), K.fb, md); kinds = {COVK[f] for f in cfh}; KB = nb+XB
                kp = K.keep if md == "tm" else cp.ones(nb, bool); k2 = cp.where(cp.concatenate([kp, kp]))[0]
                if "exact" in kinds: C0 = Cw+Cs+K.gram(aEn, fEn, md)+K.gram(aPn, fPn, md)
                if "own" in kinds: Rn = K.binpow(fEn, aEn, KB)+K.binpow(fPn, aPn, KB)

                def shared(kd, lab):      # the population covariances are the same for every pulsar
                    key = (Ts, md, kd, lab)
                    if key not in self._G:
                        p = self.pop[lab]; self._G[key] = K.gram_ts(*(K.flat_terms(G(p["R"])) if kd == "pop" else K.pl_terms(p["A"], p["flo"], KB)), Wm)
                    return self._G[key]
                for n in nn:
                    lab = "12" if n == min(12, nC) else "det"
                    for ft in cfh:
                        kd = COVK[ft]
                        if kd == "exact": Cn = C0+K.gram(aEc[n:], fEc[n:], md)+K.gram(aPc[n:], fPc[n:], md)
                        elif kd == "own": Cn = Cw+Cs+K.gram_ts(*K.flat_terms(Rn+K.binpow(fEc[n:], aEc[n:], KB)+K.binpow(fPc[n:], aPc[n:], KB)), Wm)
                        elif kd == "pop": Cn = Cw+Cs+shared(kd, lab)
                        else: Cn = Cw+shared(kd, lab)
                        dg = cp.diagonal(Cn); sc_ = 1.0/cp.sqrt(dg[k2]); Ci = cp.zeros_like(Cn)
                        if kd == "exact": cchk = max(cchk, float(cp.abs((dg[:nb]+dg[nb:])/Pm[md][n]-1)[kp].max()))
                        elif n == nmax and md == "time": out[f"dg_{ft}"] = cp.asnumpy((dg[:nb]+dg[nb:])/Pm[md][n]).astype(np.float32)      # assumed variance per bin / true
                        Ci[k2[:, None], k2[None, :]] = cp.linalg.inv(Cn[k2[:, None], k2[None, :]]*sc_[:, None]*sc_[None, :])*sc_[:, None]*sc_[None, :]; Cm[(ft, n)] = Ci
                if i == 0 and md == "time":      # gram_ts against the closed-form gram, on real terms
                    q = slice(0, 1500); Ca = K.gram(aEn[q], fEn[q], md); out["chk_gts"] = float(cp.abs(K.gram_ts(fEn[q], aEn[q]/K.cf(fEn[q]), Wm)-Ca).max()/cp.abs(Ca).max())
            del xE, qE, xP, qP
        dfit = {}; chk = {}
        if "bin" in modes:        # this file's assembly against job54_common.setup
            for n in nn:
                d0, P0_ = H.setup(dr.B, dr.G, "ref", n, "t1")[:2]; d1 = cp.asnumpy(dm["bin"][n][0]+dsea+dtim); P1 = cp.asnumpy(Pm["bin"][n])
                chk[f"bin{n}"] = max(float(np.abs(d1-d0).max()/np.abs(d0).max()), float(np.abs(P1/P0_-1).max()))
            out["chk_bin"] = max(chk.values()); assert out["chk_bin"] < 1e-8, out["chk_bin"]
        for md in ("bin", "neg", "wt"):
            if md in modes: dfit[md] = {n: dm[md][n][0]+dsea+dtim for n in nn}
        if "time" in modes or "tm" in modes:
            # ---- real residuals: the time series, then the exact transform ----
            sig = float(np.sqrt(B["Nb"][0]/cp.asnumpy(K.cb)[0]**2*K.nt/4.0)); out["sig_ns"] = sig*1e9
            r_sea = (cp.exp(1j*K.t[:, None]*K.wb[None, :]) @ (dsea/K.cb)).real
            r_wn = G(K.white(B["d_tim1"], sig, np.random.default_rng([67, 1, loc["seed0"], j, i])))
            r_un = K.series_sum(fEn, aEn, tEn)+K.series_sum(fPn, aPn, tPn)
            sE = K.series(fEc, aEc, tEc); sP = K.series(fPc, aPc, tPc); r0 = r_un+r_sea+r_wn+sP.sum(0)
            n12 = min(12, nC); s12 = sP[:n12]; res = s12-(s12 @ K.Mx) @ K.Gm
            out["pr_frac"] = cp.asnumpy(1.0-(res**2).sum(1)/(s12**2).sum(1)).astype(f32); out["fPT"] = (D["fP"][:nmax]*Ts).astype(f32)
            if i == 0: out["rms_ns"] = np.array([float(cp.sqrt((x**2).mean()))*1e9 for x in (r_wn, r_sea, r_un, sP.sum(0)+sE.sum(0))])
            for md, Wm in (("time", K.W), ("tm", K.W2)):
                if md not in modes: continue
                x0 = r0 @ Wm; xE = sE @ Wm; dfit[md] = {n: x0+xE[n:].sum(0) for n in nn}
                for n in nn:      # closed form against the transform of the series
                    dc = dm[md][n][0]+(dsea+dtim if md == "time" else (r_sea+r_wn) @ Wm)
                    chk[f"d_{md}"] = max(chk.get(f"d_{md}", 0.0), float(cp.abs(dc-dfit[md][n]).max()/cp.abs(dfit[md][n]).max()))
            del sE, sP, r_un
        # ---- the fit: Direct66's grid and template phases; the template of each kind of fit through that fit's own kernel ----
        M = dr.M; gG, tcG, fEG, sqG, c0G = (G(x[:nmax]) for x in (dr.g, dr.tc, dr.fE, dr.sqP, dr.c0))
        use = [(ft, n) for ft in self.fits for n in nn]; S = {k: cp.empty(M) for k in use}
        dsrc = lambda ft: dfit[MODE_OF[ft]]; psrc = lambda ft: Pm["bin" if ft == "timeb" else MODE_OF[ft]]; ri = lambda x: cp.concatenate([x.real, x.imag], -1)
        kq = lambda ft: K.keep if MODE_OF[ft] == "tm" else 1.0
        wts = {(ft, n): ((Cm[(ft, n)] @ ri(dsrc(ft)[n]), Cm[(ft, n)]) if ft in COVF else (kq(ft)*dsrc(ft)[n]/psrc(ft)[n], kq(ft)/psrc(ft)[n])) for ft, n in use}
        if any(COVK[f] == "exact" for f in self.fits if f in COVF): out["chk_cov"] = cchk
        Mc = max(256, int(3.0e6/(nmax*nb))); rg = np.random.default_rng([67, 2, loc["seed0"], j, i]); pick = np.unique(np.concatenate([[dr.it], rg.integers(0, M, NCHK)]))

        def tpl(idx, md):
            Lg = dr.L0+dr.dL*idx; Dg = cp.maximum(dr.Lpc+Lg-dr.Lts, 0.0); u = cp.log1p(Dg[None, :]*(gG/tcG)[:, None]); fP = fEG[:, None]*cp.exp(-0.375*u)
            z = (sqG[:, None]*cp.exp(-0.4375*u))*cp.exp(1j*(c0G[:, None]+(2*np.pi*1.6)*(fEG*tcG)[:, None]*cp.expm1(0.625*u)))
            return K.apply(z, fP, md)[0], Lg, fP, z
        for lo in range(0, M, Mc):
            idx = cp.arange(lo, min(lo+Mc, M))
            for md in modes:
                con, Lg, _, _ = tpl(idx, md); pr = -(Lg*Lg)/(2*sd**2); m = cp.zeros((len(idx), nb), con.dtype); k0 = 0
                for n in nn:
                    m += con[k0:n].sum(0); k0 = n; m2 = cp.abs(m)**2
                    for ft in self.fits:
                        if MODE_OF[ft] != md: continue
                        dw, iw = wts[(ft, n)]
                        if ft in COVF: mr = ri(m); S[(ft, n)][lo:lo+len(idx)] = mr @ dw-0.5*((mr @ iw)*mr).sum(1)+pr      # Gaussian log-likelihood with C the covariance of [Re, Im]; a diagonal C = Pun/2 gives the line below
                        else: S[(ft, n)][lo:lo+len(idx)] = 2.0*(m.real @ dw.real+m.imag @ dw.imag)-m2 @ iw+pr
                del con, m
        # template: closed form against the transform of a template time series, at the truth and NCHK random grid points
        for md, Wm in (("time", K.W), ("tm", K.W2)):
            if md not in modes: continue
            con, Lg, fP, z = tpl(G(pick), md); mc = con.sum(0)
            ts = ((cp.abs(z)/K.cf(fP))[:, :, None]*cp.cos(2*np.pi*fP[:, :, None]*K.t[None, None, :]+cp.angle(z)[:, :, None])).sum(0)
            mt = ts @ Wm; chk[f"t_{md}"] = float(cp.abs(mt-mc).max()/cp.abs(mt).max())
        for k_, v in chk.items():
            if not k_.startswith("bin"): out["chk_"+k_] = v
        idxa = cp.arange(M)
        for (ft, n), Sv in S.items():
            i0 = int(cp.argmax(Sv)); e = cp.exp(Sv-Sv.max()); po = float(cp.where(cp.abs(idxa-i0) > dr.nwf, e, 0.0).sum()/e.sum())
            out[f"w|{ft}|{n}"] = bool(abs(i0-dr.it) > dr.nwf); out[f"po|{ft}|{n}"] = po; out[f"Lh|{ft}|{n}"] = float((i0-dr.it)*dr.dL)
        if "time" in modes:       # diagnostics: unmodelled variance per bin, exact transform against the paper run, largest known set
            out["Pun_ratio"] = cp.asnumpy(Pm["time"][nmax]/Pm["bin"][nmax]).astype(f32)
            if "tm" in modes: out["Pun_tm_ratio"] = cp.asnumpy(Pm["tm"][nmax]/Pm["bin"][nmax]).astype(f32)
        out["j67_M"] = int(M); out["j67_dL"] = float(dr.dL)
        del dr, S; cp.get_default_memory_pool().free_all_blocks()
        return out
