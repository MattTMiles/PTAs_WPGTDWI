"""JOB 58a Part D step 2 (CHANGE 1): ONE matched-filter map for ONE array.

N_psr pulsars, all with Earth terms and equal noise; the first N_dist of `cand` (candidate known-distance pulsars)
also contribute their pulsar term coherently. No separate normalisation of a "coherent" and an "incoherent" map:
   M_N(n) = sum_{all i} Re[conj(G_i(n)) G_i(n0)]  +  sum_{i < N} { Re[conj(A_i(n)) d_i] - Re[conj(G_i(n)) G_i(n0)] }
   A_i = G_i (1 - P_i(n)),  d_i = G_i(n0) (1 - P_i(n0)),  P = exp(2 pi i nu_i (1 - n.p_i))        (mode 'full')
   (mode 'pterm': known pulsars add Re[conj(G P)(n) (G P)(n0)] instead; no Earth-pulsar cross terms)
For pulsars with unknown distance the data's pulsar term has an unknown phase; the map is its expectation (it drops).
Area by the paper's rule on the noiseless map: f_sky above (1 - 1/SNR) p_max, area = 4 pi f_sky / SNR.

Grid: lon/lat (u, v) about the source, step h, cell h^2 cos v; a zoom window (ZR x finer) replaces the cells around
the source. The Earth-term sum of the non-candidate pulsars is smooth: evaluated on a 0.25 deg node grid and
interpolated bilinearly. Histograms of M/M(n0) give the area at any threshold; islands (8-connected, base grid only)
come from a second pass that returns bit-packed masks.
Arrays are arguments: run_map(p_all [P,3], cand_idx [Nc], nu_cand [Nc], ...).

usage: job58a_tjp_step2.py CASE     CASE in n100_nu309 | n4800_nu309 | lownu
"""
import os, sys, time
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
from jax.scipy.ndimage import map_coordinates
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "job58a_data")
DEG2 = (180 / np.pi) ** 2
ND_LIST = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 20, 25, 30, 40, 50, 60, 80, 100]
ISL_ND = [0, 1, 2, 4, 8, 16, 30, 50, 100]
SNRS = (10.0, 20.0)
VLO, BW, NB = 0.5, 2.5e-4, 3200           # histogram of M / M(n0) on [0.5, 1.3]
CH = 1 << 17
ZW, ZR = 8, 32
DC = np.radians(0.25)                     # coarse node grid for the smooth Earth-term sum
LAM_PC = 299792458.0 / 1e-8 / 3.0856775814913673e16


def frame(theta0, phi0):
    n0 = np.array([np.sin(theta0) * np.cos(phi0), np.sin(theta0) * np.sin(phi0), np.cos(theta0)])
    ex = np.array([-np.sin(phi0), np.cos(phi0), 0.0])
    ey = -np.array([np.cos(theta0) * np.cos(phi0), np.cos(theta0) * np.sin(phi0), -np.sin(theta0)])
    return n0, ex, ey


def uv2n(u, v, fr):
    return (jnp.cos(v) * jnp.cos(u))[:, None] * fr[0] + (jnp.cos(v) * jnp.sin(u))[:, None] * fr[1] + jnp.sin(v)[:, None] * fr[2]


def geom(P, n):
    """G [C,P] = (-p.e_theta + i p.e_phi)^2 / (n.p - 1) (Tsai, Jow & Pen Eq. 3, L polarisation), cos_mu [C,P]."""
    nz = jnp.clip(n[:, 2], -1.0, 1.0)
    th = jnp.arccos(nz); ph = jnp.arctan2(n[:, 1], n[:, 0])
    st, ct, sp, cp = jnp.sin(th), jnp.cos(th), jnp.sin(ph), jnp.cos(ph)
    eth = jnp.stack([ct * cp, ct * sp, -st], 1); eph = jnp.stack([-sp, cp, jnp.zeros_like(sp)], 1)
    cmu = n @ P.T; a = -(eth @ P.T); b = eph @ P.T
    den = cmu - 1.0
    ok = jnp.abs(den) > 1e-12
    return jnp.where(ok, (a + 1j * b) ** 2 / jnp.where(ok, den, 1.0), 0.0), cmu


@jax.jit
def earth_sum(u, v, P, fr):
    """sum_i Re[conj(G_i(n)) G_i(n0)]."""
    G, _ = geom(P, uv2n(u, v, fr)); G0, _ = geom(P, fr[0][None, :])
    return jnp.real(jnp.conj(G) @ G0[0])


def cases(u, v, par, pterm_only):
    """M_N(n) / M_N(n0) for N in ND [K] at cells (u, v): returns [C,K]."""
    fr = par["fr"]; Pc = par["Pc"]; nu = par["nu"]
    def tot(uu, vv):
        G, c = geom(Pc, uv2n(uu, vv, fr))
        return G, jnp.exp(2j * jnp.pi * nu[None, :] * (1.0 - c))
    G0, P0 = tot(jnp.zeros(1), jnp.zeros(1)); G0, P0 = G0[0], P0[0]
    G, Pn = tot(u, v)
    E = jnp.real(jnp.conj(G) * G0)
    if pterm_only:
        d = jnp.real(jnp.conj(G * Pn) * (G0 * P0))
        d0 = jnp.abs(G0) ** 2
    else:
        d = jnp.real(jnp.conj(G * (1 - Pn)) * (G0 * (1 - P0))) - E
        d0 = jnp.abs(G0) ** 2 * (jnp.abs(1 - P0) ** 2 - 1)
    rest = map_coordinates(par["coarse"], [(v + jnp.pi / 2) / DC, (u + jnp.pi) / DC], order=1, mode="nearest")
    cs = jnp.concatenate([jnp.zeros((d.shape[0], 1)), jnp.cumsum(d, 1)], 1)[:, par["nd"]]
    M0 = par["rest0"] + jnp.sum(jnp.abs(G0) ** 2) + jnp.concatenate([jnp.zeros(1), jnp.cumsum(d0)])[par["nd"]]
    return ((rest + E.sum(1))[:, None] + cs) / M0[None, :]


def make_fns(pterm_only):
    def grid_uv(i0, g):
        idx = i0 + jnp.arange(CH)
        ok = idx < g["n"]
        iy = idx // g["nx"]; ix = idx % g["nx"]
        u = g["u0"] + ix * g["h"]; v = g["v0"] + iy * g["h"]
        w = jnp.where(ok, g["h"] ** 2 * jnp.cos(v), 0.0)
        if_win = (jnp.abs(u - g["uc"]) < g["win"]) & (jnp.abs(v - g["vc"]) < g["win"])
        w = jnp.where(g["skipwin"] & if_win, 0.0, w)
        return jnp.where(ok, u, 0.0), jnp.where(ok, v, 0.0), w

    @jax.jit
    def hist_chunk(i0, g, par):
        u, v, w = grid_uv(i0, g)
        M = cases(u, v, par, pterm_only)
        b = jnp.clip(jnp.floor((M - VLO) / BW), 0, NB - 1).astype(jnp.int32)
        ha = jax.vmap(lambda bb: jax.ops.segment_sum(w, bb, NB), in_axes=1)(b)
        mx = jnp.max(jnp.where(w[:, None] > 0, M, -jnp.inf), 0)
        return ha, mx

    @jax.jit
    def mask_chunk(i0, g, par, thr):
        """thr [K, S] thresholds on M/M0 -> packed bits [K*S, CH/8]."""
        u, v, w = grid_uv(i0, g)
        M = cases(u, v, par, pterm_only)
        m = (M[:, :, None] > thr[None, :, :]) & (w[:, None, None] > 0)
        return jnp.packbits(m.reshape(CH, -1).T, axis=1)
    return hist_chunk, mask_chunk


FNS = {}


def run_map(p_all, cand_idx, nu_cand, src=(np.pi / 2, 0.0), h=None, nd_list=ND_LIST, isl_nd=(), pterm_only=False, verbose=True, tag=""):
    """p_all [P,3] all pulsars; cand_idx: indices of the candidate known-distance pulsars in phasing order;
    nu_cand: their distances in GW wavelengths. Returns area above threshold [K,S] (deg^2) and islands."""
    t0 = time.time()
    if pterm_only not in FNS:
        FNS[pterm_only] = make_fns(pterm_only)
    hist_chunk, mask_chunk = FNS[pterm_only]
    nd_list = [n for n in nd_list if n <= len(cand_idx)]
    fr = [jnp.asarray(x) for x in frame(*src)]
    rest_idx = np.setdiff1d(np.arange(len(p_all)), cand_idx)
    ncu, ncv = int(round(2 * np.pi / DC)) + 1, int(round(np.pi / DC)) + 1
    if len(rest_idx):
        Uc, Vc = np.meshgrid(-np.pi + np.arange(ncu) * DC, -np.pi / 2 + np.arange(ncv) * DC)
        uu, vv = Uc.ravel(), Vc.ravel(); Pr = jnp.asarray(p_all[rest_idx]); cc = max(1024, int(2e7 / len(rest_idx)))
        coarse = np.concatenate([np.asarray(earth_sum(jnp.asarray(uu[i:i + cc]), jnp.asarray(vv[i:i + cc]), Pr, fr))
                                 for i in range(0, len(uu), cc)]).reshape(ncv, ncu)
        rest0 = float(earth_sum(jnp.zeros(1), jnp.zeros(1), Pr, fr)[0])
    else:
        coarse = np.zeros((ncv, ncu)); rest0 = 0.0
    par = dict(fr=fr, Pc=jnp.asarray(p_all[cand_idx]), nu=jnp.asarray(np.asarray(nu_cand, float)), coarse=jnp.asarray(coarse),
               rest0=rest0, nd=jnp.asarray(nd_list))
    if h is None:
        h = min(np.radians(0.1), 1.0 / (8.0 * np.max(nu_cand)))
    nxh, nyh = int(np.floor(np.pi / h - 0.5)), int(np.floor(np.pi / 2 / h - 0.5))
    nx, ny = 2 * nxh + 1, 2 * nyh + 1
    K = len(nd_list)
    base = dict(n=nx * ny, nx=nx, u0=-nxh * h, v0=-nyh * h, h=h, uc=0.0, vc=0.0, win=(ZW + 0.5) * h, skipwin=True)
    nz = (2 * ZW + 1) * ZR; hz = h / ZR
    zoom = dict(n=nz * nz, nx=nz, u0=-(ZW + 0.5) * h + 0.5 * hz, v0=-(ZW + 0.5) * h + 0.5 * hz, h=hz, uc=0.0, vc=0.0, win=0.0, skipwin=False)
    Ha = np.zeros((K, NB)); mx = np.full(K, -np.inf)
    for g in (base, zoom):
        for i0 in range(0, g["n"], CH):
            a, m = hist_chunk(i0, g, par)
            Ha += np.asarray(a); mx = np.maximum(mx, np.asarray(m))
    sky_check = Ha[0].sum() / (4 * np.pi)
    edges = VLO + BW * np.arange(NB + 1)
    A = np.zeros((K, len(SNRS))); thr = np.zeros((K, len(SNRS)))
    for k in range(K):
        for s, snr in enumerate(SNRS):
            t = (1 - 1 / snr) * mx[k]; thr[k, s] = t
            j = int(np.floor((t - VLO) / BW))
            A[k, s] = (Ha[k, j + 1:].sum() + Ha[k, j] * (edges[j + 1] - t) / BW) * DEG2
    out = dict(nd=np.array(nd_list), snrs=np.array(SNRS), A_above_deg2=A, pmax_over_truth=mx, h_deg=np.degrees(h), sky_check=sky_check,
               n_cells=nx * ny, t_hist=time.time() - t0)
    if len(isl_nd):
        ksel = [nd_list.index(n) for n in isl_nd if n in nd_list]
        par_i = dict(par); par_i["nd"] = jnp.asarray([nd_list[k] for k in ksel])
        g = dict(base); g["skipwin"] = False
        thr_i = jnp.asarray(thr[ksel])
        nrow = len(ksel) * len(SNRS)
        bits = np.zeros((nrow, (nx * ny + CH) // 8 + 1), np.uint8)
        for i0 in range(0, g["n"], CH):
            bits[:, i0 // 8:i0 // 8 + CH // 8] = np.asarray(mask_chunk(i0, g, par_i, thr_i))
        ni = np.zeros((len(ksel), len(SNRS)))
        for r in range(nrow):
            m = np.unpackbits(bits[r])[:nx * ny].reshape(ny, nx).astype(bool)
            if not m.any():
                ni[r // len(SNRS), r % len(SNRS)] = 1          # only the (sub-cell) central peak, seen in the zoom
                continue
            iy, ix = np.where(m.any(1))[0], np.where(m.any(0))[0]
            ni[r // len(SNRS), r % len(SNRS)] = ndimage.label(m[iy[0]:iy[-1] + 1, ix[0]:ix[-1] + 1], np.ones((3, 3)))[1]
        out.update(isl_nd=np.array([nd_list[k] for k in ksel]), n_isl=ni)
    out["t_total"] = time.time() - t0
    if verbose:
        print(f"{tag}: h {np.degrees(h):.3g} deg cells {nx*ny:.2e} sky {sky_check:.4f} t {out['t_total']:.0f}s (hist {out['t_hist']:.0f}s)", flush=True)
        for s, snr in enumerate(SNRS):
            print(f"   SNR {snr:.0f} area=A_above/SNR [deg2]:", " ".join(f"{x:.3g}" for x in A[:, s] / snr), flush=True)
        if len(isl_nd):
            print("   islands (SNR10):", " ".join(f"{n}:{x:.0f}" for n, x in zip(out["isl_nd"], out["n_isl"][:, 0])),
                  "| (SNR20):", " ".join(f"{n}:{x:.0f}" for n, x in zip(out["isl_nd"], out["n_isl"][:, 1])), flush=True)
    return out


def iso_array(n, seed):
    """Same draw as job58a_tjp_like.random_array (so step 2 and step 3 use the same 100-pulsar arrays)."""
    rng = np.random.default_rng(seed)
    z = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)


def run_case(name, n_psr, nu, seeds, n_isl_seeds, pterm_only=False, h=None):
    fn = os.path.join(OUT, f"tjp_step2_{name}.npz")
    res = []
    for j, sd in enumerate(seeds):
        if n_psr == 4800:
            p_all = np.load(os.path.join(OUT, "tjp_earth4800_nside20.npy"))
            cand = np.random.default_rng(58200 + sd).permutation(4800)[:100]
        else:
            p_all = iso_array(n_psr, 58000 + sd); cand = np.arange(n_psr)
        res.append(run_map(p_all, cand, np.full(len(cand), nu), isl_nd=ISL_ND if j < n_isl_seeds else (), pterm_only=pterm_only, h=h,
                           tag=f"{name} seed {sd}"))
    out = dict(nd=res[0]["nd"], snrs=res[0]["snrs"], seeds=np.array(seeds), nu=nu, n_psr=n_psr,
               A_above_deg2=np.array([r["A_above_deg2"] for r in res]), pmax_over_truth=np.array([r["pmax_over_truth"] for r in res]),
               h_deg=res[0]["h_deg"], isl_nd=res[0].get("isl_nd", np.array([])),
               n_isl=np.array([r["n_isl"] for r in res if "n_isl" in r]))
    np.savez(fn, **out)


if __name__ == "__main__":
    case = sys.argv[1]
    NU300 = 300.0 / LAM_PC                                   # 300 pc at 10 nHz = 308.8 wavelengths
    if case == "test":
        run_map(iso_array(100, 58000), np.arange(100), np.full(100, 8.0), isl_nd=ISL_ND, tag="test nu8")
    if case == "n100_nu309":
        run_case("n100_nu309", 100, NU300, list(range(20)), 3)
    if case == "n4800_nu309":
        run_case("n4800_nu309", 4800, NU300, list(range(6)), 2)
    if case == "n100_nu309_pterm":
        run_case("n100_nu309_pterm", 100, NU300, list(range(6)), 0, pterm_only=True)
    if case == "lownu":
        for nu in (2.0, 4.0, 8.0):
            run_case(f"n100_nu{nu:.0f}", 100, nu, list(range(20)), 20)
            run_case(f"n4800_nu{nu:.0f}", 4800, nu, list(range(10)), 10)
