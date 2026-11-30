"""JOB 58b Part E steps 2-3: Fisher sky area of one CW source against a common factor on the pulsar-distance
uncertainties of the real array (PAPER_figures/ipta_array.csv, 135 pulsars), without and with an unmodelled GW sky.

Model, parameters, marginalisation and area definition are those of job58a_taylor_fisher.py (res_parts, sky_fisher, area_sr
are imported unchanged).  New here:
  * the array is the real one: positions, distances dist_pc, sigma_L,a = factor * sigma_d,a, white noise s14_us per 14-d epoch;
  * Earth-term and pulsar-term Jacobians are kept apart so each can be whitened with the noise at its own frequency:
        sigma_E,a^2 = s14_a^2 + S_gw(f)/(2 dt),   sigma_P,a^2 = s14_a^2 + S_gw(f_P,a)/(2 dt),
        S_gw(f) = hc(f)^2 / (12 pi^2 f^3)   (one-sided timing-residual power, Earth + pulsar terms of the unmodelled sky),
    i.e. the unmodelled sky is treated as extra noise, independent between pulsars (its Earth-term half is in truth common);
  * each pulsar's [nt x 10] whitened Jacobian is replaced by its 10 x 10 QR triangle (exact for every Fisher product).
usage (env sculpt, CPU): JAX_PLATFORMS=cpu python job58b_taylor_fisher.py F_NHZ   -> job58b_data/taylor_fisher_f{F}.npz
"""
import os, sys, time, json
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false"); os.environ.setdefault("JAX_PLATFORMS", "cpu")
import numpy as np, jax, jax.numpy as jnp
import job58a_taylor_fisher as T
C = T.C; p2 = T.p2
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "job58b_data")
YR = C.YR; DEG2 = C.DEG2; CAD = 14 * 86400.0
A_PL = 3.07e-15
FACT = 10.0 ** np.arange(4.0, -7.01, -0.25)          # common factor on sigma_d
NSRC = 12


def load_array():
    import csv
    R = list(csv.DictReader(open((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv"))))
    fl = lambda r, k: float(r[k]) if r[k] not in ("", None) else np.nan
    tres = np.array([fl(r, "white_rms_us") for r in R]); nt = np.array([fl(r, "n_toa") for r in R]); ts = np.array([fl(r, "tspan_yr") for r in R])
    s14 = tres / np.sqrt(nt * 14.0 / (ts * 365.25)); s14 = np.where(np.isfinite(s14), s14, np.nanmedian(s14))   # = job58b_common.load_array("own")
    ra = np.radians([float(r["ra_deg"]) for r in R]); dec = np.radians([float(r["dec_deg"]) for r in R])
    p = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], 1)
    return dict(psr=[r["psr"] for r in R], p_hats=p, L_pc=np.array([float(r["dist_pc"]) for r in R]),
                sig_pc=np.array([float(r["sigma_d_pc"]) for r in R]), sig_s=s14 * 1e-6)


def sources(n=NSRC, seed=5802):
    rng = np.random.default_rng(seed)
    return [dict(theta=float(np.arccos(rng.uniform(-1, 1))), phi=float(rng.uniform(0, 2 * np.pi)), psi=float(rng.uniform(0, np.pi)),
                 cinc=float(rng.uniform(-1, 1)), phase0=float(rng.uniform(0, 2 * np.pi))) for _ in range(n)]


_SKY = None
def hc2_sky(f, kind="pl"):
    """Unmodelled-sky characteristic strain squared. 'pl': 3.07e-15 (f yr)^(-2/3). 'avg': direct holodeck average
    (job58b_taylor_holo.py), smoothed over +-20% in f, as a ratio to the power law."""
    pl = (A_PL * (np.asarray(f) * YR) ** (-2.0 / 3.0)) ** 2
    if kind == "pl":
        return pl
    global _SKY
    if _SKY is None:
        d = json.load(open(os.path.join(OUT, "taylor_holo_sky.json"))); fb = np.array(d["f"]); r = np.array(d["hc2_mean"]) / np.array(d["pl2"])
        rs = np.array([np.mean(r[(fb > x / 1.2) & (fb < x * 1.2)]) for x in fb]); _SKY = (np.log(fb), rs)
    return pl * np.interp(np.log(f), *_SKY)


def sig_gw(f, kind="pl"):
    """Equivalent white rms per 14-d epoch [s] of the unmodelled sky at frequency f."""
    return np.sqrt(hc2_sky(f, kind) / (12 * np.pi ** 2 * np.asarray(f) ** 3) / (2 * CAD))


@jax.jit
def jac_parts(g, h, toas, p_hats, L_pc):
    def one(p_hat, L):
        fe = lambda gg, LL, dp: T.res_parts(gg, LL, dp, toas, p_hat, h)[0]
        fp = lambda gg, LL, dp: T.res_parts(gg, LL, dp, toas, p_hat, h)[1]
        e, p, fr = T.res_parts(g, L, 0.0, toas, p_hat, h)
        return jax.jacfwd(fe, 0)(g, L, 0.0), jax.jacfwd(fp, 0)(g, L, 0.0), jax.jacfwd(fp, 1)(g, L, 0.0), jax.jacfwd(fp, 2)(g, L, 0.0), e, p, fr
    return jax.vmap(one)(p_hats, L_pc)


def raw(arr, src, f, mc, toas):
    """Unit-amplitude Jacobians (Earth and pulsar parts), residuals, f_P/f, cos xi."""
    g = T.g_of(src, f, mc)
    o = [np.asarray(x) for x in jac_parts(g, 1.0, jnp.asarray(toas), jnp.asarray(arr["p_hats"]), jnp.asarray(arr["L_pc"]))]
    n0 = C.frame(src["theta"], src["phi"])[0]
    return dict(Jge=o[0], Jgp=o[1], jL=o[2], jp=o[3], e=o[4], p=o[5], fr=o[6], cmu=arr["p_hats"] @ n0)


def reduce(Rw, sE, sP, snr=None):
    """Whiten (Earth part by sE[a], pulsar part by sP[a]), scale the amplitude to array SNR = snr (or keep h_scale = snr given
    as ('h', value)), and compress each pulsar to its 10 x 10 QR triangle. Returns an S dict for T.sky_fisher + SNR pieces."""
    rw = Rw["e"] / sE[:, None] + Rw["p"] / sP[:, None]
    snr1 = np.sqrt(np.sum(rw ** 2))                                   # array SNR at h = 1
    h = snr[1] if isinstance(snr, tuple) else snr / snr1
    M = np.concatenate([Rw["Jge"] / sE[:, None, None] + Rw["Jgp"] / sP[:, None, None], (Rw["jL"] / sP[:, None])[:, :, None],
                        (Rw["jp"] / sP[:, None])[:, :, None]], 2) * h
    R = np.linalg.qr(M, mode="r")
    return dict(Jg=R[:, :, :8], jL=R[:, :, 8], jp=R[:, :, 9], h=h, snr=h * snr1, snr2_e=h * h * np.sum((Rw["e"] / sE[:, None]) ** 2, 1),
                snr2_p=h * h * np.sum((Rw["p"] / sP[:, None]) ** 2, 1), snr2_tot=h * h * np.sum(rw ** 2, 1))


def curve(S, sig_pc, theta, mode, fact=FACT):
    """Taylor area [deg^2] at each common factor, then no-prior plateau and known-distance floor (last two entries)."""
    a = [T.area_sr(T.sky_fisher(S, k * sig_pc, mode), theta) for k in fact]
    a += [T.area_sr(T.sky_fisher(S, np.inf, mode), theta), T.area_sr(T.sky_fisher(S, 0.0, mode), theta)]
    return np.array(a) * DEG2


def validate():
    """58a anchor through the reduced path: 20-pulsar 50-deg ring, expect plateau 362, floor 4.78e-5 deg^2."""
    P = T.ring(20, 50.0); arr = dict(p_hats=P, L_pc=np.full(20, 1000.0))
    Rw = raw(arr, T.SRC, T.F_GW, T.MC, T.TOAS); s = np.full(20, T.SIGMA); S = reduce(Rw, s, s, 10.0)
    a = [T.area_sr(T.sky_fisher(S, x, "linked")) * DEG2 for x in (np.inf, 100 * T.LAM_PC, 0.0)]
    print(f"validation (58a anchor: 362, 4.19, 4.78e-5): {a[0]:.4g} {a[1]:.4g} {a[2]:.4g}", flush=True)
    return a


if __name__ == "__main__":
    t0 = time.time(); fn = float(sys.argv[1]); f = fn * 1e-9
    skykind = sys.argv[2] if len(sys.argv) > 2 else "pl"
    val = validate()
    arr = load_array(); src = sources(); nP = len(arr["L_pc"])
    out = dict(fact=FACT, f=f, val=np.array(val), sig_pc=arr["sig_pc"], sig_s=arr["sig_s"], src=np.array([[s[k] for k in ("theta", "phi", "psi", "cinc", "phase0")] for s in src]))
    for span in (45, 15):
        toas = np.arange(0.0, span * YR, CAD)
        for mc in (3e9, 1e9):
            key = f"T{span}_mc{mc:.0e}"
            A = np.zeros((len(src), 3, 2, len(FACT) + 2)); info = np.zeros((len(src), 8)); per = np.zeros((len(src), 5, nP))
            for i, s in enumerate(src):
                Rw = raw(arr, s, f, mc, toas); s0 = arr["sig_s"]
                sE = np.sqrt(s0 ** 2 + sig_gw(f, skykind) ** 2) * np.ones(nP); sP = np.sqrt(s0 ** 2 + sig_gw(f * Rw["fr"], skykind) ** 2)
                S0 = reduce(Rw, s0, s0, 10.0)                      # no sky, SNR 10
                S1 = reduce(Rw, sE, sP, ("h", S0["h"]))            # sky in, same source amplitude (SNR drops)
                S2 = reduce(Rw, sE, sP, 10.0)                      # sky in, amplitude raised back to SNR 10
                for j, S in enumerate((S0, S1, S2)):
                    for m, mode in enumerate(("linked", "decoupled")):
                        A[i, j, m] = curve(S, arr["sig_pc"], s["theta"], mode)
                dphidL = 2 * np.pi * f * Rw["fr"] * C.PC_OVER_C * (1 - Rw["cmu"])           # rad per pc
                info[i] = [S0["h"], S1["snr"], np.sqrt(S0["snr2_e"].sum()), np.sqrt(S0["snr2_p"].sum()), np.sqrt(S2["snr2_e"].sum()),
                           np.sqrt(S2["snr2_p"].sum()), S0["snr2_p"].sum() ** 2 / np.sum(S0["snr2_p"] ** 2), np.median(Rw["fr"])]
                per[i] = [dphidL, Rw["fr"], S0["snr2_p"], S2["snr2_p"], Rw["cmu"]]
                print(f"{key} src {i}: h {S0['h']:.3e} snr_sky {S1['snr']:.2f} A(lnk nosky) inf {A[i,0,0,-2]:.3g} f=1 {A[i,0,0,16]:.3g} 1e-2 {A[i,0,0,24]:.3g} "
                      f"1e-4 {A[i,0,0,32]:.3g} known {A[i,0,0,-1]:.3g} | sky10 f=1 {A[i,2,0,16]:.3g} 1e-2 {A[i,2,0,24]:.3g} known {A[i,2,0,-1]:.3g} | dec nosky f=1e-4 {A[i,0,1,32]:.3g} "
                      f"t {time.time()-t0:.0f}s", flush=True)
            out[key + "_A"] = A; out[key + "_info"] = info; out[key + "_per"] = per
    np.savez(os.path.join(OUT, f"taylor_fisher_f{fn:g}{'' if skykind == 'pl' else '_' + skykind}.npz"), **out)
    print("done", time.time() - t0, "s")
