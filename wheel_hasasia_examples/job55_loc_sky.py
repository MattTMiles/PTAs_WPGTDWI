"""JOB 55 Part 3: measure (b) of Job 54 generalised to per-pulsar noise, arbitrary nested orderings,
and an n_ph list that includes 30. Imports job54_loc_core / job54_loc_sky unchanged.

usage: job55_loc_sky.py MODE SNR SRC_LIST N_BUDGET [TAG]
  MODE eq   : equal 100 ns; orderings = nearest-first (+ 5 random nested orderings when SNR == 10)
  MODE uneq : sigma log-uniform 30 ns .. 1 us (seed 5501); orderings = nearest-first, best pulsar-term SNR (per source)
"""
import os, sys, time
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import numpy as np, jax, jax.numpy as jnp
from scipy import ndimage
import job54_loc_core as C
import job54_loc_sky as S

S.CH = 32768                                   # smaller GPU batches (shared GPU)
NPH55 = [0, 1, 2, 3, 4, 6, 10, 20, 30, 40, 80, 116]
NPHJ = jnp.asarray(NPH55)
ARR, SRC = S.ARR, S.SRC
OUT = os.path.join(C.HERE, "job55_data", "sky")
F_GW = 1e-8; MC = 1e9


def sigma_unequal(seed=5501):
    """One fixed draw: log-uniform between 30 ns and 1 us."""
    return np.exp(np.random.default_rng(seed).uniform(np.log(30e-9), np.log(1e-6), C.N_PSR))


def random_orders(n=5):
    return [np.random.default_rng(5500 + j).permutation(C.N_PSR) for j in range(n)]


def cases55(u, v, par):
    """rows: for each ordering in par['orders'], the NPH55 list (nested sets = cumulative sums)."""
    coh, inc, *_ = C.parts_fn(u, v, par)
    d = coh - inc; t0 = inc.sum(1)
    outs = []
    for j in range(par["orders"].shape[0]):
        cs = jnp.concatenate([jnp.zeros((d.shape[0], 1)), jnp.cumsum(d[:, par["orders"][j]], 1)], 1)
        outs.append(t0[None, :] + cs[:, NPHJ].T)
    return jnp.concatenate(outs, 0)


def register(n_ord):
    kind = f"j55_{n_ord}"
    if kind not in S.CHUNK:
        S.CHUNK[kind] = S.make_chunk_fn(cases55); S.KCASE[kind] = n_ord * len(NPH55)
    return kind


def h_for_snr(s, sig, snr, f=F_GW, mc=MC):
    """h giving sum_a |r_a|^2 / sigma_a^2 = snr^2 (Earth + pulsar terms)."""
    r = C._res_arr(jnp.asarray(ARR["toas"]), jnp.asarray(ARR["p_hats"]), jnp.asarray(ARR["L_pc"]),
                   s["theta"], s["phi"], s["psi"], s["cinc"], f, 1.0, s["phase0"], mc)
    return float(snr / np.sqrt(np.sum(np.asarray(jnp.sum(r ** 2, 1)) / sig ** 2)))


def make_par(isrc, snr, sig):
    s = C.src_at(SRC, isrc)
    par = C.sky_par(ARR, s, F_GW, h_for_snr(s, sig, snr), MC)
    par["s2"] = jnp.asarray(sig ** 2)                     # per-pulsar variance; broadcasts over [cells, pulsars]
    out = C.parts_fn(jnp.zeros(1), jnp.zeros(1), par)
    rho2_p = np.asarray(out[2][0])                        # a at truth = pulsar-term SNR^2 per pulsar
    return s, par, rho2_p


def run_pass(isrc, snr, sig, orders, isl_flags, n_budget, verbose=True):
    """Same pipeline as job54_loc_sky.run_pass (whole sky -> 512^2 box -> fine grid -> 64x zoom at truth)."""
    t0 = time.time(); ZR, ZW, HI, BW, NB = S.ZR, S.ZW, S.HI, S.BW, S.NB
    s, par, rho2_p = make_par(isrc, snr, sig)
    par["orders"] = jnp.asarray(np.array(orders)); n_ord = len(orders)
    kind = register(n_ord); K = S.KCASE[kind]; NN = len(NPH55)
    lt = cases55(jnp.zeros(1), jnp.zeros(1), par)[:, 0]
    nu, nv = 720, 360
    uc = (np.arange(nu) + 0.5) * (2 * np.pi / nu) - np.pi; vc = (np.arange(nv) + 0.5) * (np.pi / nv) - np.pi / 2
    U, V = np.meshgrid(uc, vc); W = np.cos(V) * (2 * np.pi / nu) * (np.pi / nv)
    R, _, _ = S.eval_points(kind, U.ravel(), V.ravel(), W.ravel(), par, lt)
    m1 = ndimage.binary_dilation(S.top_set(R[0].astype(float).reshape(nv, nu), W, 0.999), S.S8)
    jv, ju = np.where(m1)
    ub = (uc[ju.min()] - np.pi / nu, uc[ju.max()] + np.pi / nu); vb = (vc[jv.min()] - 0.5 * np.pi / nv, vc[jv.max()] + 0.5 * np.pi / nv)
    n2 = 512
    du2, dv2 = (ub[1] - ub[0]) / n2, (vb[1] - vb[0]) / n2
    u2 = ub[0] + (np.arange(n2) + 0.5) * du2; v2 = vb[0] + (np.arange(n2) + 0.5) * dv2
    U, V = np.meshgrid(u2, v2); W = np.cos(V) * du2 * dv2
    R, _, _ = S.eval_points(kind, U.ravel(), V.ravel(), W.ravel(), par, lt)
    m2 = ndimage.binary_dilation(S.top_set(R[0].astype(float).reshape(n2, n2), W, 0.999), S.S8)
    jv, ju = np.where(m2)
    ulo, uhi = ub[0] + ju.min() * du2, ub[0] + (ju.max() + 1) * du2
    vlo, vhi = vb[0] + jv.min() * dv2, vb[0] + (jv.max() + 1) * dv2
    a_mask = float(W[m2].sum()); a_box = (uhi - ulo) * (vhi - vlo)
    h = max(np.sqrt(a_mask / n_budget), np.sqrt(a_box / 4e7))
    nxL, nxR = int(np.ceil(-ulo / h)), int(np.ceil(uhi / h)); nyL, nyR = int(np.ceil(-vlo / h)), int(np.ceil(vhi / h))
    nx, ny = nxL + nxR + 1, nyL + nyR + 1
    ucf = (np.arange(nx) - nxL) * h; vcf = (np.arange(ny) - nyL) * h
    iu = np.clip(np.floor((ucf - ub[0]) / du2).astype(int), 0, n2 - 1); iv = np.clip(np.floor((vcf - vb[0]) / dv2).astype(int), 0, n2 - 1)
    mf = m2[np.ix_(iv, iu)]
    wy0, wx0 = nyL - ZW, nxL - ZW
    mf[wy0:wy0 + 2 * ZW, wx0:wx0 + 2 * ZW] = True
    idx = np.flatnonzero(mf); del mf
    iy, ix = idx // nx, idx % nx
    wcell = h * h * np.cos(vcf[iy])
    R, ha, hm = S.eval_points(kind, ucf[ix], vcf[iy], wcell, par, lt)
    inwin = (iy >= wy0) & (iy < wy0 + 2 * ZW) & (ix >= wx0) & (ix < wx0 + 2 * ZW)
    _, haw, hmw = S.eval_points(kind, ucf[ix[inwin]], vcf[iy[inwin]], wcell[inwin], par, lt, keep=False)
    nz = 2 * ZW * ZR; hz = h / ZR
    uz = (wx0 - nxL - 0.5) * h + (np.arange(nz) + 0.5) * hz; vz = (wy0 - nyL - 0.5) * h + (np.arange(nz) + 0.5) * hz
    Uz, Vz = np.meshgrid(uz, vz); Wz = hz * hz * np.cos(Vz)
    Rz, haz, hmz = S.eval_points(kind, Uz.ravel(), Vz.ravel(), Wz.ravel(), par, lt)
    Ha = np.clip(ha - haw, 0, None) + haz; Hm = np.clip(hm - hmw, 0, None) + hmz
    n0 = np.asarray(par["n0"]); cmu = ARR["p_hats"] @ n0
    lam_pc = 299792458.0 / F_GW / (C.p2.KPC_M / 1000.0)
    period = lam_pc / (ARR["L_pc"] * np.sqrt(np.clip(1 - cmu ** 2, 1e-12, None)))
    res = {k: np.full(K, np.nan) for k in ("A90", "A50", "n_isl", "A_truth_isl", "truth_in", "zoom_frac", "n_base_members_out", "pmin_over_h")}
    zt = ZW * ZR + ZR // 2
    for k in range(K):
        io, jn = divmod(k, NN)
        A90, thr = S.level(Ha[k], Hm[k], 0.9)
        res["A90"][k] = A90 * C.DEG2; res["A50"][k] = S.level(Ha[k], Hm[k], 0.5)[0] * C.DEG2
        res["zoom_frac"][k] = hmz[k].sum() / Hm[k].sum()
        res["pmin_over_h"][k] = np.inf if NPH55[jn] == 0 else period[orders[io][:NPH55[jn]]].min() / h
        Zm = Rz[k].reshape(nz, nz) > thr
        memb = (R[k] > thr) & ~inwin
        nout = int(memb.sum()); res["n_base_members_out"][k] = nout
        res["truth_in"][k] = float(Zm[zt, zt])
        if not isl_flags[io]:
            continue
        if nout == 0:
            lab, nl = ndimage.label(Zm, S.S8); res["n_isl"][k] = nl
            res["A_truth_isl"][k] = float(Wz[lab == lab[zt, zt]].sum() * C.DEG2) if Zm[zt, zt] else 0.0
        else:
            y0, y1, x0, x1 = min(iy[memb].min(), wy0), max(iy[memb].max(), wy0 + 2 * ZW - 1), min(ix[memb].min(), wx0), max(ix[memb].max(), wx0 + 2 * ZW - 1)
            am = np.zeros((y1 - y0 + 1, x1 - x0 + 1))
            am[iy[memb] - y0, ix[memb] - x0] = wcell[memb]
            am[wy0 - y0:wy0 - y0 + 2 * ZW, wx0 - x0:wx0 - x0 + 2 * ZW] = (Zm * Wz).reshape(2 * ZW, ZR, 2 * ZW, ZR).sum((1, 3))
            lab, nl = ndimage.label(am > 0, S.S8); res["n_isl"][k] = nl
            lt_ = lab[nyL - y0, nxL - x0]
            res["A_truth_isl"][k] = float(am[lab == lt_].sum() * C.DEG2) if lt_ > 0 else 0.0
    out = dict(isrc=isrc, snr=snr, h_deg=np.degrees(h), n_cells=len(idx), a_mask_deg2=a_mask * C.DEG2, sigma_s=sig, orders=np.array(orders),
               nph=np.array(NPH55), rho2_p=rho2_p, max_rel=np.maximum(R.max(1), Rz.reshape(K, -1).max(1)).astype(float),
               t_total_s=time.time() - t0, **res)
    if verbose:
        print(f"src {isrc} snr {snr:.0f}: h {np.degrees(h):.2e} deg, cells {len(idx):.2e}, mask {a_mask*C.DEG2:.0f} deg2, t {out['t_total_s']:.0f}s, maxrel {out['max_rel'].max():.2f}", flush=True)
        for io in range(n_ord):
            print(f"   ord{io} A90:", " ".join(f"{x:.3g}" for x in out["A90"][io * NN:(io + 1) * NN]), flush=True)
    return out


if __name__ == "__main__":
    mode = sys.argv[1]; snr = float(sys.argv[2]); srcs = [int(x) for x in sys.argv[3].split(",")]; budget = float(sys.argv[4])
    tag = sys.argv[5] if len(sys.argv) > 5 else ""
    for i in srcs:
        fn = os.path.join(OUT, f"{mode}_s{i:03d}_snr{snr:.0f}{tag}.npz")
        if os.path.exists(fn):
            continue
        if mode == "eq":
            sig = np.full(C.N_PSR, C.SIGMA)
            orders = [ARR["order_near"]] + (random_orders() if snr == 10 else [])
            flags = [True] + [False] * (len(orders) - 1)
        else:
            sig = sigma_unequal()
            _, _, rho2 = make_par(i, snr, sig)
            orders = [ARR["order_near"], np.argsort(-rho2, kind="stable")]; flags = [True, True]
        np.savez(fn, **run_pass(i, snr, sig, orders, flags, budget))
