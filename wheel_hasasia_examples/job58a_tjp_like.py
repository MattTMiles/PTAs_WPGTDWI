"""JOB 58a Part D step 3 (CHANGE 2): 90% credible sky area from the likelihood, with island counting.

"Measure b" of job54_loc_sky.py / job55_loc_sky.py, generalised so the ARRAY IS AN ARGUMENT:
  arr = dict(p_hats [P,3], toas [nt] (uniform), L_pc [P]),  sig [P] white noise (s),  order [P] phasing order.
Expected (noiseless) log-likelihood on a sky grid about the truth, other source parameters at truth;
unphased pulsars: pulsar-term phase marginalised (ln I0); phased pulsars (the first N_dist of `order`): coherent.
Imports job54_loc_core / job54_loc_sky unchanged (closed-form per-pulsar pieces, histogram level finder).

usage: job58a_tjp_like.py SNR SEEDS N_BUDGET [N_PSR] [L_PC] [ND_LIST]
"""
import os, sys, time
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import numpy as np, jax, jax.numpy as jnp
from scipy import ndimage
import job54_loc_core as C
import job54_loc_sky as S

S.CH = 32768
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "job58a_data")
ND_LIST = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 20, 25, 30, 40, 50, 60, 80, 100]
F_GW = 1e-8
MC_SMALL = 1.0            # Msun: no frequency evolution (x ~ 1e-17)
SRC_TJP = dict(theta=np.pi / 2, phi=0.0, psi=0.0, cinc=1.0, phase0=0.0)   # face-on = circular polarisation


def random_array(n_psr, L_pc, seed, T_yr=15.0, cadence_d=7.0):
    """Isotropic random pulsar directions, all at distance L_pc (scalar or array)."""
    rng = np.random.default_rng(seed)
    z = rng.uniform(-1, 1, n_psr); ph = rng.uniform(0, 2 * np.pi, n_psr); s = np.sqrt(1 - z * z)
    p = np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)
    nt = int(T_yr * C.YR / (cadence_d * 86400.0))
    return dict(p_hats=p, toas=np.linspace(0, T_yr * C.YR, nt), L_pc=np.broadcast_to(np.asarray(L_pc, float), (n_psr,)).copy())


def make_cases(nd_list):
    ndj = jnp.asarray(nd_list)

    def cases(u, v, par):
        coh, inc, *_ = C.parts_fn(u, v, par)
        d = coh - inc; t0 = inc.sum(1)
        cs = jnp.concatenate([jnp.zeros((d.shape[0], 1)), jnp.cumsum(d[:, par["order"]], 1)], 1)
        return t0[None, :] + cs[:, ndj].T
    return cases


def h_for_snr(arr, s, sig, snr, f, mc):
    """h giving sum_a |r_a|^2 / sigma_a^2 = snr^2 (Earth + pulsar terms). Also returns the Earth-only SNR."""
    r = C._res_arr(jnp.asarray(arr["toas"]), jnp.asarray(arr["p_hats"]), jnp.asarray(arr["L_pc"]),
                   s["theta"], s["phi"], s["psi"], s["cinc"], f, 1.0, s["phase0"], mc)
    r0 = C._res_arr(jnp.asarray(arr["toas"]), jnp.asarray(arr["p_hats"]), jnp.zeros(len(arr["L_pc"])),
                    s["theta"], s["phi"], s["psi"], s["cinc"], f, 1.0, s["phase0"], mc)   # L=0: r=0; use Earth term below
    h = float(snr / np.sqrt(np.sum(np.asarray(jnp.sum(r ** 2, 1)) / sig ** 2)))
    return h


def run_pass(arr, s, snr, sig, order, nd_list=ND_LIST, f=F_GW, mc=MC_SMALL, n_budget=2e7, verbose=True, tag=""):
    t0 = time.time(); ZR, ZW = S.ZR, S.ZW
    nd_list = [n for n in nd_list if n <= len(sig)]
    kind = "j58_" + "_".join(map(str, nd_list))
    cases = make_cases(nd_list)
    if kind not in S.CHUNK:
        S.CHUNK[kind] = S.make_chunk_fn(cases); S.KCASE[kind] = len(nd_list)
    K = len(nd_list)
    par = C.sky_par(arr, s, f, h_for_snr(arr, s, sig, snr, f, mc), mc)
    par["s2"] = jnp.asarray(sig ** 2)
    par["order"] = jnp.asarray(np.asarray(order))
    o0 = C.parts_fn(jnp.zeros(1), jnp.zeros(1), par)
    rho2_p = np.asarray(o0[2][0])                               # pulsar-term SNR^2 per pulsar at truth
    lt = cases(jnp.zeros(1), jnp.zeros(1), par)[:, 0]
    nu, nv = 720, 360
    uc = (np.arange(nu) + 0.5) * (2 * np.pi / nu) - np.pi; vc = (np.arange(nv) + 0.5) * (np.pi / nv) - np.pi / 2
    U, V = np.meshgrid(uc, vc); W = np.cos(V) * (2 * np.pi / nu) * (np.pi / nv)
    R, _, _ = S.eval_points(kind, U.ravel(), V.ravel(), W.ravel(), par, lt)
    r0 = R[0].astype(float).reshape(nv, nu)
    A90_coarse0 = float(W[S.top_set(r0, W, 0.9)].sum() * C.DEG2)
    m1 = ndimage.binary_dilation(S.top_set(r0, W, 0.999), S.S8)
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
    h = max(np.sqrt(a_mask / n_budget), np.sqrt(a_box / (2 * n_budget)))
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
    n0 = np.asarray(par["n0"]); cmu = arr["p_hats"] @ n0
    lam_pc = 299792458.0 / f / (C.p2.KPC_M / 1000.0)
    period = lam_pc / (arr["L_pc"] * np.sqrt(np.clip(1 - cmu ** 2, 1e-12, None)))
    res = {k: np.full(K, np.nan) for k in ("A90", "A50", "n_isl", "A_truth_isl", "truth_in", "zoom_frac", "n_base_members_out", "pmin_over_h")}
    zt = ZW * ZR + ZR // 2
    for k in range(K):
        A90, thr = S.level(Ha[k], Hm[k], 0.9)
        res["A90"][k] = A90 * C.DEG2; res["A50"][k] = S.level(Ha[k], Hm[k], 0.5)[0] * C.DEG2
        res["zoom_frac"][k] = hmz[k].sum() / Hm[k].sum()
        res["pmin_over_h"][k] = np.inf if nd_list[k] == 0 else period[np.asarray(order)[:nd_list[k]]].min() / h
        Zm = Rz[k].reshape(nz, nz) > thr
        memb = (R[k] > thr) & ~inwin
        nout = int(memb.sum()); res["n_base_members_out"][k] = nout
        res["truth_in"][k] = float(Zm[zt, zt])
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
    out = dict(snr=snr, h_deg=np.degrees(h), n_cells=len(idx), a_mask_deg2=a_mask * C.DEG2, a_box_deg2=a_box * C.DEG2, sigma_s=sig,
               order=np.asarray(order), nd=np.array(nd_list), rho2_p=rho2_p, A90_coarse0=A90_coarse0,
               max_rel=np.maximum(R.max(1), Rz.reshape(K, -1).max(1)).astype(float), p_hats=arr["p_hats"], L_pc=arr["L_pc"],
               period_min_deg=np.degrees(period.min()), t_total_s=time.time() - t0, **res)
    if verbose:
        print(f"{tag} snr {snr:.0f}: h {np.degrees(h):.2e} deg, cells {len(idx):.2e}, mask {a_mask*C.DEG2:.0f} deg2, box {a_box*C.DEG2:.0f}, "
              f"t {out['t_total_s']:.0f}s, maxrel {out['max_rel'].max():.2f}, sum rho2_p {rho2_p.sum():.1f}", flush=True)
        print("   nd :", " ".join(f"{x}" for x in nd_list), flush=True)
        print("   A90:", " ".join(f"{x:.3g}" for x in out["A90"]), flush=True)
        print("   isl:", " ".join(f"{x:.0f}" for x in out["n_isl"]), flush=True)
        print("   pmin/h:", " ".join(f"{x:.1f}" for x in out["pmin_over_h"]), " zoomfrac:", " ".join(f"{x:.2f}" for x in out["zoom_frac"]), flush=True)
    return out


if __name__ == "__main__":
    snr = float(sys.argv[1]); seeds = [int(x) for x in sys.argv[2].split(",")]; budget = float(sys.argv[3])
    n_psr = int(sys.argv[4]) if len(sys.argv) > 4 else 100
    L_pc = float(sys.argv[5]) if len(sys.argv) > 5 else 300.0
    nd_list = [int(x) for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else ND_LIST     # optional finer N_dist list
    sfx = "_ndfine" if len(sys.argv) > 6 else ""
    for sd in seeds:
        fn = os.path.join(OUT, f"tjp_step3_n{n_psr}_L{L_pc:.0f}_snr{snr:.0f}_seed{sd}_b{budget:.0e}{sfx}.npz")
        if os.path.exists(fn):
            continue
        arr = random_array(n_psr, L_pc, 58000 + sd)
        sig = np.full(n_psr, C.SIGMA)
        order = np.arange(n_psr)                      # random array -> first N_dist = a random subset
        np.savez(fn, **run_pass(arr, SRC_TJP, snr, sig, order, nd_list=nd_list, n_budget=budget, tag=f"seed {sd}"))
