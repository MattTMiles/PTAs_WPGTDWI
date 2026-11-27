"""JOB 55 Part 3 task 4: measure (b2) = sky likelihood profiled over GW frequency and chirp mass.

For each sky point n, each phased pulsar a:   coh_a = base_a + Re[G_a e^{-i dPhi_a}] - Re[H_a e^{-2 i dPhi_a}]
                                             inc_a = base_a + ln I0(|G_a|)
with dPhi_a(n, f, Mc) analytic (fast in f, Mc) and base, G, H smooth in (f, Mc). The smooth pieces are computed
exactly on a coarse (f, q) grid (q = (Mc/Mc0)^(5/3)) and interpolated bilinearly; dPhi is evaluated exactly on
a fine grid whose step keeps the fastest phased-pulsar phase below STEP_RAD per step (worst-case geometry).
Sky points: stratified random sample (the n_ph=0 99.9% mask + nested squares around the truth), weighted.

usage: job55_loc_profile.py SNR SRC_LIST KMAX2D [TAG] [STEP_RAD]
"""
import os, sys, time
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import numpy as np, jax, jax.numpy as jnp
from scipy import ndimage
import job54_loc_core as C
import job54_loc_sky as S
import job54_loc_fisher as Fm
import job55_loc_sky as J

ARR, SRC = S.ARR, S.SRC
P_HATS = jnp.asarray(ARR["p_hats"]); LSEC = jnp.asarray(ARR["L_pc"]) * C.PC_OVER_C
NT = float(len(ARR["toas"])); DT = float(ARR["toas"][1] - ARR["toas"][0])
ORDER = np.asarray(ARR["order_near"])
KLIST = [0, 3, 6, 10, 20, 40]
NFC, NQC = 17, 33
RSQ = np.radians([3, 1, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001])
OUT = os.path.join(C.HERE, "job55_data", "profile"); os.makedirs(OUT, exist_ok=True)
FB = np.load(os.path.join(C.DATA, "fisher_blocks.npz"), allow_pickle=True)


def Dk(w):
    x = 0.5 * w * DT
    sx = jnp.sin(x)
    small = jnp.abs(sx) < 1e-10
    return jnp.where(small, NT, jnp.sin(NT * x) / jnp.where(small, 1.0, sx)) * jnp.exp(1j * (NT - 1) * x)


def dphi_fr(w0, kq, tau):
    """kq = (256/5) (G Mc/c^3)^(5/3); returns f_p/f and dPhi."""
    x = kq * w0 ** (8.0 / 3.0) * tau
    l1p = jnp.log1p(x)
    ok = x > 1e-200
    ratio = jnp.where(ok, jnp.expm1(0.625 * l1p) / (0.625 * jnp.where(ok, x, 1.0)), 1.0)
    return jnp.exp(-0.375 * l1p), 2.0 * w0 * tau * ratio


def tmpl(nv, we, q, c):
    """Template pieces at sky vector nv [3], angular GW frequency we, chirp scale q. Arrays over pulsars."""
    nz = jnp.clip(nv[2], -1.0, 1.0)
    th = jnp.arccos(nz); ph = jnp.arctan2(nv[1], nv[0])
    st, ct, sp, cp = jnp.sin(th), jnp.cos(th), jnp.sin(ph), jnp.cos(ph)
    eth = jnp.array([ct * cp, ct * sp, -st]); eph = jnp.array([-sp, cp, 0.0])
    cmu = P_HATS @ nv; d1 = P_HATS @ eth; d2 = P_HATS @ eph
    den = jnp.clip(1.0 - cmu, 1e-6, None)
    Fp0 = 0.5 * (d1 * d1 - d2 * d2) / den; Fx0 = d1 * d2 / den
    Fp = Fp0 * jnp.cos(2 * c["psi"]) + Fx0 * jnp.sin(2 * c["psi"])
    Fx = -Fp0 * jnp.sin(2 * c["psi"]) + Fx0 * jnp.cos(2 * c["psi"])
    g = Fx * (-2.0 * c["cinc"]) - 1j * Fp * (1.0 + c["cinc"] ** 2)
    tau = LSEC * (1.0 - cmu)
    fr, dPhi = dphi_fr(0.5 * we, c["kq0"] * q, tau)
    zeta = c["h"] / we
    cE = zeta * g * jnp.exp(1j * c["ph0"])
    cPp = -zeta * fr ** (-1.0 / 3.0) * g * jnp.exp(1j * c["ph0"])
    return cE, cPp, dPhi, we * fr, tau


def ip(c1, w1, c2, w2):
    return 0.5 * jnp.real(c1 * jnp.conj(c2) * Dk(w1 - w2)) + 0.5 * jnp.real(c1 * c2 * Dk(w1 + w2))


def Fsum(cs, ws, w):
    return 0.5 * (cs * Dk(ws + w) + jnp.conj(cs) * Dk(w - ws))


def truth(c):
    cE0, cPp0, dPhi0, wP0, _ = tmpl(c["n0"], c["we0"], 1.0, c)
    cP0 = cPp0 * jnp.exp(-1j * dPhi0)
    return dict(cE0=cE0, cP0=cP0, wP0=wP0, const=ip(cE0, c["we0"], cE0, c["we0"]) + ip(cP0, wP0, cP0, wP0) + 2 * ip(cE0, c["we0"], cP0, wP0))


def smooth(nv, we, q, c, t):
    """Exact smooth pieces per pulsar: base, G, H, lnI0(|G|), tau."""
    cE, cPp, dPhi, wP, tau = tmpl(nv, we, q, c)
    s2 = c["s2"]
    qdd = t["const"] + ip(cE, we, cE, we) - 2 * ip(t["cE0"], c["we0"], cE, we) - 2 * ip(t["cP0"], t["wP0"], cE, we)
    z0 = Fsum(t["cE0"], c["we0"], wP) + Fsum(t["cP0"], t["wP0"], wP) - Fsum(cE, we, wP)
    G = cPp * z0 / s2
    H = cPp ** 2 * Dk(2 * wP) / (4 * s2)
    base = -(qdd + 0.5 * jnp.abs(cPp) ** 2 * NT) / (2 * s2)
    a = jnp.abs(G)
    return base, G, H, jnp.log(jax.scipy.special.i0e(a)) + a, tau, dPhi


def make_c(isrc, snr):
    s = C.src_at(SRC, isrc); sig = np.full(C.N_PSR, C.SIGMA)
    n0, _, _ = C.frame(s["theta"], s["phi"])
    return s, dict(n0=jnp.asarray(n0), we0=2 * np.pi * J.F_GW, h=J.h_for_snr(s, sig, snr), cinc=s["cinc"], psi=s["psi"], ph0=s["phase0"],
                   kq0=(256.0 / 5.0) * (J.MC * C.GMSUN_C3) ** (5.0 / 3.0), s2=C.SIGMA ** 2)


def lin_w(xf, xc):
    """Linear interpolation weights [len(xf), len(xc)]."""
    j = np.clip(np.searchsorted(xc, xf) - 1, 0, len(xc) - 2)
    t = (xf - xc[j]) / (xc[j + 1] - xc[j])
    W = np.zeros((len(xf), len(xc))); W[np.arange(len(xf)), j] = 1 - t; W[np.arange(len(xf)), j + 1] = t
    return W


@jax.jit
def coarse_batch(nvs, fc, qc, c, t):
    """nvs [B,3] -> Q0 [B,NFC,NQC], lnI0/G/H of the 40 nearest [B,40,NFC,NQC], tau [B,40]."""
    FF, QQ = jnp.meshgrid(fc, qc, indexing="ij")
    def one(nv):
        base, G, H, l0, tau, _ = jax.vmap(lambda f, q: smooth(nv, 2 * jnp.pi * f, q, c, t))(FF.ravel(), QQ.ravel())
        Q0 = (base + l0).sum(1).reshape(NFC, NQC)
        sel = lambda X: X[:, ORDER[:40]].T.reshape(40, NFC, NQC)
        return Q0, sel(l0), sel(G), sel(H), tau[0, ORDER[:40]]
    return jax.lax.map(one, nvs, batch_size=4)


def make_fine(ff, qf, fc, qc, kq0, klist, bs):
    Wf = jnp.asarray(lin_w(ff, fc)); Wq = jnp.asarray(lin_w(qf, qc))
    w0 = jnp.pi * jnp.asarray(ff); X = kq0 * (w0 ** (8.0 / 3.0))[:, None] * jnp.asarray(qf)[None, :]
    jq = int(np.argmin(np.abs(qf - 1.0))); jf = len(ff) // 2; kmax = max(klist)

    @jax.jit
    def run(Q0, L0, G, H, tau):
        def one(args):
            Q0, L0, G, H, tau = args
            Qi = Wf @ Q0 @ Wq.T; acc = jnp.zeros_like(Qi); outs = []
            for a in range(kmax + 1):
                if a in klist:
                    v = Qi + acc
                    outs.append(jnp.stack([v.max(), v[:, jq].max(), v[jf, jq]]))
                if a == kmax:
                    break
                x = X * tau[a]; l1p = jnp.log1p(x)
                dPhi = 2.0 * w0[:, None] * tau[a] * jnp.where(x > 1e-200, jnp.expm1(0.625 * l1p) / (0.625 * jnp.where(x > 1e-200, x, 1.0)), 1.0)
                e = jnp.exp(-1j * dPhi)
                acc = acc + jnp.real((Wf @ G[a] @ Wq.T) * e) - jnp.real((Wf @ H[a] @ Wq.T) * e * e)
                Qi = Qi - Wf @ L0[a] @ Wq.T
            return jnp.stack(outs)                     # [len(klist), 3] : max over (f,Mc), max over f, value at truth (f,Mc)
        return jax.lax.map(one, (Q0, L0, G, H, tau), batch_size=bs)
    return run


def sample_sky(isrc, snr, rng, n_mask=3000, n_sq=375):
    """Stratified random sky points (u, v) [rad] and weights [sr]."""
    sig = np.full(C.N_PSR, C.SIGMA)
    s, par, _ = J.make_par(isrc, snr, sig); par["orders"] = jnp.asarray(ORDER[None, :]); kind = J.register(1)
    lt = J.cases55(jnp.zeros(1), jnp.zeros(1), par)[:, 0]
    nu, nv = 720, 360
    uc = (np.arange(nu) + 0.5) * (2 * np.pi / nu) - np.pi; vc = (np.arange(nv) + 0.5) * (np.pi / nv) - np.pi / 2
    U, V = np.meshgrid(uc, vc); W = np.cos(V) * (2 * np.pi / nu) * (np.pi / nv)
    R, _, _ = S.eval_points(kind, U.ravel(), V.ravel(), W.ravel(), par, lt)
    m1 = ndimage.binary_dilation(S.top_set(R[0].astype(float).reshape(nv, nu), W, 0.999), S.S8)
    jv, ju = np.where(m1)
    ub = (uc[ju.min()] - np.pi / nu, uc[ju.max()] + np.pi / nu); vb = (vc[jv.min()] - 0.5 * np.pi / nv, vc[jv.max()] + 0.5 * np.pi / nv)
    n2 = 512; du2, dv2 = (ub[1] - ub[0]) / n2, (vb[1] - vb[0]) / n2
    u2 = ub[0] + (np.arange(n2) + 0.5) * du2; v2 = vb[0] + (np.arange(n2) + 0.5) * dv2
    U, V = np.meshgrid(u2, v2); W = np.cos(V) * du2 * dv2
    R, _, _ = S.eval_points(kind, U.ravel(), V.ravel(), W.ravel(), par, lt)
    m2 = ndimage.binary_dilation(S.top_set(R[0].astype(float).reshape(n2, n2), W, 0.999), S.S8)
    out_sq = m2 & ~((np.abs(U) < RSQ[0]) & (np.abs(V) < RSQ[0]))
    cells = np.flatnonzero(out_sq); wc = W.ravel()[cells]
    pick = rng.choice(cells, n_mask, p=wc / wc.sum())
    us = [U.ravel()[pick] + rng.uniform(-0.5, 0.5, n_mask) * du2]; vs = [V.ravel()[pick] + rng.uniform(-0.5, 0.5, n_mask) * dv2]
    ws = [np.full(n_mask, wc.sum() / n_mask)]
    for k, r in enumerate(RSQ):
        rin = RSQ[k + 1] if k + 1 < len(RSQ) else 0.0
        uu = np.empty(0); vv = np.empty(0)
        while len(uu) < n_sq:
            a = rng.uniform(-r, r, 4 * n_sq); b = rng.uniform(-r, r, 4 * n_sq)
            ok = ~((np.abs(a) < rin) & (np.abs(b) < rin)); uu = np.concatenate([uu, a[ok]]); vv = np.concatenate([vv, b[ok]])
        us.append(uu[:n_sq]); vs.append(vv[:n_sq]); ws.append(np.full(n_sq, ((2 * r) ** 2 - (2 * rin) ** 2) / n_sq))
    return np.concatenate(us), np.concatenate(vs), np.concatenate(ws), float(W[m2].sum())


def area90(l, w):
    o = np.argsort(-l); m = np.cumsum(w[o] * np.exp(l[o] - l.max()))
    j = int(np.searchsorted(m, 0.9 * m[-1])); prev = m[j - 1] if j > 0 else 0.0
    return (w[o][:j].sum() + w[o][j] * (0.9 * m[-1] - prev) / (m[j] - prev)) * C.DEG2, j + 1


def sigmas(isrc, snr):
    """Earth-term-only (n_ph = 0, all pulsar-term phases free) Fisher sigma of ln f and ln Mc."""
    F = Fm.F8(FB["f10_Aperp"][isrc], FB["f10_b"][isrc], FB["f10_c"][isrc], np.full(C.N_PSR, np.inf), snr)
    d = 1 / np.sqrt(np.diag(F)); Sg = np.linalg.inv(F * np.outer(d, d)) * np.outer(d, d)
    return np.sqrt(Sg[2, 2]), np.sqrt(Sg[7, 7])


def grids(c, sf, sm, k, step_rad):
    """Fine (f, q) grid for the k nearest pulsars; worst-case tau = 2 L_k / c."""
    f0 = J.F_GW; fr = 5 * sf * f0; qlo, qhi = np.exp(-5 * sm * 5 / 3), np.exp(5 * sm * 5 / 3)
    taum = 2.0 * float(ARR["L_pc"][ORDER[k - 1]]) * C.PC_OVER_C
    dd = lambda f, q: float(dphi_fr(np.pi * f, c["kq0"] * q, taum)[1])
    sens_f = abs(dd(f0 + fr, qhi) - dd(f0 - fr, qhi)) / (2 * fr); sens_q = abs(dd(f0 + fr, 1.01) - dd(f0 + fr, 1.0)) / 0.01
    nfh = int(np.ceil(fr * sens_f / step_rad)); ff = f0 + np.arange(-nfh, nfh + 1) * (fr / nfh)
    dq = step_rad / sens_q; qf = 1.0 + np.arange(-int(np.floor((1 - qlo) / dq)), int(np.floor((qhi - 1) / dq)) + 1) * dq
    return ff, qf, np.linspace(f0 - fr, f0 + fr, NFC), np.linspace(qlo, qhi, NQC)


def run(isrc, snr, kmax2d, step_rad=1.0, n_mask=3000, n_sq=375, verbose=True):
    t0 = time.time(); rng = np.random.default_rng(7000 + isrc)
    s, c = make_c(isrc, snr); t = truth(c); sf, sm = sigmas(isrc, snr)
    u, v, w, a_mask = sample_sky(isrc, snr, rng, n_mask, n_sq)
    n0, ex, ey = [np.asarray(x) for x in C.frame(s["theta"], s["phi"])]
    nvs = (np.cos(v) * np.cos(u))[:, None] * n0 + (np.cos(v) * np.sin(u))[:, None] * ex + np.sin(v)[:, None] * ey
    k2 = [k for k in KLIST if k <= kmax2d]
    ff, qf, fc, qc = grids(c, sf, sm, kmax2d, step_rad)
    ff1, _, _, _ = grids(c, sf, sm, 40, step_rad)
    fine2 = make_fine(ff, qf, fc, qc, c["kq0"], k2, 2)
    fine1 = make_fine(ff1, np.array([1.0]), fc, qc, c["kq0"], KLIST, 16)
    r2, r1 = [], []
    CHK = 256
    for i0 in range(0, len(u), CHK):
        cb = coarse_batch(jnp.asarray(nvs[i0:i0 + CHK]), jnp.asarray(fc), jnp.asarray(qc), c, t)
        r2.append(np.asarray(fine2(*cb))); r1.append(np.asarray(fine1(*cb)))
    r2 = np.concatenate(r2); r1 = np.concatenate(r1)        # [npts, nk, 3]
    out = dict(isrc=isrc, snr=snr, sigma_lnf=sf, sigma_lnMc=sm, nf=len(ff), nq=len(qf), nf1=len(ff1), a_mask_deg2=a_mask * C.DEG2,
               k2d=np.array(k2), k1d=np.array(KLIST), step_rad=step_rad, n_pts=len(u), u=u, v=v, w=w, r2=r2.astype(np.float32), r1=r1.astype(np.float32))
    out["A_b"] = np.array([area90(r1[:, j, 2], w)[0] for j in range(len(KLIST))])            # f, Mc at truth
    out["N_b"] = np.array([area90(r1[:, j, 2], w)[1] for j in range(len(KLIST))])
    out["A_b2f"] = np.array([area90(r1[:, j, 1], w)[0] for j in range(len(KLIST))])          # profiled over f only (1-D fine grid)
    out["A_b2"] = np.array([area90(r2[:, j, 0], w)[0] for j in range(len(k2))])              # profiled over f and Mc
    out["A_b2f_2dgrid"] = np.array([area90(r2[:, j, 1], w)[0] for j in range(len(k2))])
    out["t_s"] = time.time() - t0
    if verbose:
        print(f"src {isrc} snr {snr:.0f}: sig lnf {sf:.4f} lnMc {sm:.3f}; fine grid {len(ff)} x {len(qf)} (2-D, n_ph<={kmax2d}), {len(ff1)} (1-D); t {out['t_s']:.0f}s", flush=True)
        print("   n_ph   :", KLIST, "\n   A_b    :", " ".join(f"{x:.3g}" for x in out["A_b"]), "\n   A_b2f  :", " ".join(f"{x:.3g}" for x in out["A_b2f"]),
              "\n   A_b2   :", " ".join(f"{x:.3g}" for x in out["A_b2"]), "\n   N_b pts:", out["N_b"], flush=True)
    return out


def selftest(isrc=3, snr=10.0):
    """(1) exact pieces vs brute-force TOA sum at random (n, f, Mc); (2) interpolation error; (3) (b) at truth node vs job54 parts_fn."""
    rng = np.random.default_rng(1); s, c = make_c(isrc, snr); t = truth(c); sf, sm = sigmas(isrc, snr)
    toas = jnp.asarray(ARR["toas"]); Lj = jnp.asarray(ARR["L_pc"])
    d = C._res_arr(toas, P_HATS, Lj, s["theta"], s["phi"], s["psi"], s["cinc"], J.F_GW, c["h"], s["phase0"], J.MC)
    n0, ex, ey = [np.asarray(x) for x in C.frame(s["theta"], s["phi"])]
    e1 = 0.0
    for _ in range(30):
        u, v = rng.normal(0, 0.05, 2); nv = np.cos(v) * np.cos(u) * n0 + np.cos(v) * np.sin(u) * ex + np.sin(v) * ey
        f = J.F_GW * (1 + rng.uniform(-5, 5) * sf); q = np.exp(rng.uniform(-5, 5) * sm * 5 / 3)
        base, G, H, l0, tau, dPhi = smooth(jnp.asarray(nv), 2 * np.pi * f, q, c, t)
        coh = base + jnp.real(G * jnp.exp(-1j * dPhi)) - jnp.real(H * jnp.exp(-2j * dPhi))
        tt = C._res_arr(toas, P_HATS, Lj, float(np.arccos(nv[2])), float(np.arctan2(nv[1], nv[0])), s["psi"], s["cinc"], f, c["h"], s["phase0"], J.MC * q ** 0.6)
        bf = -0.5 * np.asarray(jnp.sum((d - tt) ** 2, 1)) / C.SIGMA ** 2
        e1 = max(e1, float(np.max(np.abs(bf - np.asarray(coh)))))
    # interpolation: fine grid result vs direct evaluation at fine nodes, n_ph = 10
    ff, qf, fc, qc = grids(c, sf, sm, 10, 1.0)
    ff = ff[::max(1, len(ff) // 40)]; qf = qf[::max(1, len(qf) // 30)]
    us = rng.normal(0, 0.05, 4); vs = rng.normal(0, 0.05, 4); us[0] = vs[0] = 0.0
    nvs = (np.cos(vs) * np.cos(us))[:, None] * n0 + (np.cos(vs) * np.sin(us))[:, None] * ex + np.sin(vs)[:, None] * ey
    cb = coarse_batch(jnp.asarray(nvs), jnp.asarray(fc), jnp.asarray(qc), c, t)
    Wf = lin_w(ff, fc); Wq = lin_w(qf, qc); e2 = 0.0; e3 = 0.0
    for i in range(4):
        FF, QQ = np.meshgrid(ff, qf, indexing="ij")
        base, G, H, l0, tau, dPhi = jax.vmap(lambda f, q: smooth(jnp.asarray(nvs[i]), 2 * jnp.pi * f, q, c, t))(jnp.asarray(FF.ravel()), jnp.asarray(QQ.ravel()))
        ph = np.zeros(C.N_PSR, bool); ph[ORDER[:10]] = True
        coh = base + jnp.real(G * jnp.exp(-1j * dPhi)) - jnp.real(H * jnp.exp(-2j * dPhi))
        ex_tot = np.asarray(jnp.where(ph, coh, base + l0).sum(1)).reshape(len(ff), len(qf))
        Q0, L0, Gc, Hc, tauc = [np.asarray(x[i]) for x in cb]
        Qi = Wf @ Q0 @ Wq.T; acc = 0
        w0 = np.pi * ff; X = c["kq0"] * (w0 ** (8 / 3))[:, None] * qf[None, :]
        for a in range(10):
            dP = np.asarray(dphi_fr(jnp.asarray(w0)[:, None], c["kq0"] * jnp.asarray(qf)[None, :], tauc[a])[1]); e = np.exp(-1j * dP)
            acc = acc + np.real((Wf @ Gc[a] @ Wq.T) * e) - np.real((Wf @ Hc[a] @ Wq.T) * e * e); Qi = Qi - Wf @ L0[a] @ Wq.T
        e2 = max(e2, float(np.max(np.abs(Qi + acc - ex_tot))))
    # (b) at the truth node vs job54 parts_fn
    sig = np.full(C.N_PSR, C.SIGMA); _, par, _ = J.make_par(isrc, snr, sig)
    cohj, incj, *_ = C.parts_fn(jnp.asarray(us), jnp.asarray(vs), par)
    for i in range(4):
        base, G, H, l0, tau, dPhi = smooth(jnp.asarray(nvs[i]), c["we0"], 1.0, c, t)
        coh = base + jnp.real(G * jnp.exp(-1j * dPhi)) - jnp.real(H * jnp.exp(-2j * dPhi))
        e3 = max(e3, float(np.max(np.abs(np.asarray(coh) - np.asarray(cohj[i])))), float(np.max(np.abs(np.asarray(base + l0) - np.asarray(incj[i])))))
    print(dict(max_err_exact_vs_bruteforce=e1, max_err_interp_total_nph10=e2, max_err_vs_job54_parts=e3, sigma_lnf=sf, sigma_lnMc=sm), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        selftest(); selftest(3, 20.0); sys.exit()
    snr = float(sys.argv[1]); srcs = [int(x) for x in sys.argv[2].split(",")]; kmax = int(sys.argv[3])
    tag = sys.argv[4] if len(sys.argv) > 4 else ""; step = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    for i in srcs:
        fn = os.path.join(OUT, f"prof_s{i:03d}_snr{snr:.0f}{tag}.npz")
        if not os.path.exists(fn):
            np.savez(fn, **run(i, snr, kmax, step))
