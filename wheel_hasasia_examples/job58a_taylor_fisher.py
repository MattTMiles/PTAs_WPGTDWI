"""JOB 58a Part E: Taylor (arXiv:2603.10120) anchor case. Fisher sky area against pulsar-distance precision.

Model: job54_loc_core evolving CW residual (Earth term monochromatic over the baseline, pulsar term at the fully
evolved retarded frequency), plus an optional free pulsar-term phase per pulsar ("phase-decoupled").
Global parameters g = [theta, phi, ln f, ln h, Phi0, cos(iota), psi, ln Mc]; per pulsar: L_a [pc] with a Gaussian
prior sigma_L (and, decoupled only, a free phase offset dphi_a).
Marginalisation (Taylor Eq. 26) is done by least-squares projection (QR), never by explicit inversion:
  priors enter as extra pseudo-observation rows; nuisance columns are projected out of the sky columns.
Area (Taylor Eq. 27): DeltaOmega = 2 pi sin(theta) sqrt(det C_sky) = 2 pi sin(theta) / sqrt(det F~_sky).
The array is an argument everywhere: p_hats [P,3], L_pc [P], sigma [P], toas [nt].

usage (sculpt env, CPU):  JAX_PLATFORMS=cpu python job58a_taylor_fisher.py
"""
import os, sys, time, csv
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import numpy as np, jax, jax.numpy as jnp
import job54_loc_core as C
p2 = C.p2

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "job58a_data")
FIG = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures")
DEG2 = C.DEG2
F_GW = 1e-8
MC = 10 ** 9.5
LAM_PC = p2.C_LIGHT / F_GW / (p2.KPC_M / 1000.0)          # 0.9716 pc
SRC = dict(theta=np.pi / 2, phi=0.0, psi=0.0, cinc=1.0, phase0=0.0)
TOAS = np.linspace(0.0, 10 * C.YR, 100)                   # 100 observations over 10 yr
SIGMA = 1e-7


def ring(n, xi_deg, src=SRC, offset=0.0, jitter_seed=None):
    """n pulsars on a ring of angular radius xi about the source direction, evenly spaced in azimuth
    (offset in units of the spacing), or random azimuths if jitter_seed is given."""
    n0, ex, ey = C.frame(src["theta"], src["phi"])
    az = 2 * np.pi * (np.arange(n) + offset) / n
    if jitter_seed is not None:
        az = np.random.default_rng(jitter_seed).uniform(0, 2 * np.pi, n)
    xi = np.radians(xi_deg)
    return np.cos(xi) * n0[None, :] + np.sin(xi) * (np.cos(az)[:, None] * ex + np.sin(az)[:, None] * ey)


def res_parts(g, L, dph, toas, p_hat, h):
    """(Earth term, pulsar term) residuals [s] for one pulsar; total = earth + pulsar."""
    theta, phi, f, hh, ph0, ci, psi, mc = g[0], g[1], jnp.exp(g[2]), h * jnp.exp(g[3]), g[4], g[5], g[6], jnp.exp(g[7])
    Fp, Fx, cos_mu = p2.antenna(theta, phi, psi, p_hat)
    tau = L * C.PC_OVER_C * (1.0 - cos_mu)
    fr, dPhi = C.evol(f, mc * C.GMSUN_C3, tau)
    zeta = hh / (2.0 * jnp.pi * f)
    wp, wx = 1.0 + ci ** 2, -2.0 * ci
    Pe = 2.0 * jnp.pi * f * toas + ph0
    Pp = 2.0 * jnp.pi * f * fr * toas + ph0 - dPhi + dph
    e = zeta * (Fp * wp * jnp.sin(Pe) + Fx * wx * jnp.cos(Pe))
    p = -zeta * fr ** (-1.0 / 3.0) * (Fp * wp * jnp.sin(Pp) + Fx * wx * jnp.cos(Pp))
    return e, p, fr


def res_tot(g, L, dph, toas, p_hat, h):
    e, p, _ = res_parts(g, L, dph, toas, p_hat, h)
    return e + p


@jax.jit
def jacobians(g, h, toas, p_hats, L_pc):
    def one(p_hat, L):
        Jg = jax.jacfwd(res_tot, 0)(g, L, 0.0, toas, p_hat, h)
        jL = jax.jacfwd(res_tot, 1)(g, L, 0.0, toas, p_hat, h)
        jp = jax.jacfwd(res_tot, 2)(g, L, 0.0, toas, p_hat, h)
        e, p, fr = res_parts(g, L, 0.0, toas, p_hat, h)
        Je = jax.jacfwd(lambda gg: res_parts(gg, L, 0.0, toas, p_hat, h)[0])(g)      # Earth term only (validation)
        return Jg, jL, jp, e, p, fr, Je
    return jax.vmap(one)(p_hats, L_pc)


def g_of(src, f=F_GW, mc=MC):
    return jnp.array([src["theta"], src["phi"], np.log(f), 0.0, src["phase0"], src["cinc"], src["psi"], np.log(mc)])


def setup(p_hats, L_pc, sigma, snr=10.0, snr_kind="total", src=SRC, f=F_GW, mc=MC, toas=TOAS):
    """Jacobians at the amplitude giving array SNR = snr. snr_kind: 'total' (Earth + pulsar terms) or 'earth'."""
    g = g_of(src, f, mc); P = jnp.asarray(p_hats); L = jnp.asarray(np.asarray(L_pc, float)); t = jnp.asarray(toas)
    _, _, _, e, p, fr, _ = jacobians(g, 1.0, t, P, L)
    e, p = np.asarray(e), np.asarray(p)
    s2 = np.asarray(sigma, float) ** 2
    rho2 = np.sum((e + p) ** 2, 1) / s2 if snr_kind == "total" else np.sum(e ** 2, 1) / s2
    h = snr / np.sqrt(rho2.sum())
    Jg, jL, jp, e, p, fr, Je = [np.asarray(x) for x in jacobians(g, h, t, P, L)]
    sg = np.asarray(sigma, float)
    return dict(Je=Je / sg[:, None, None], Jg=Jg / sg[:, None, None], jL=jL / sg[:, None], jp=jp / sg[:, None], h=h, fr=fr,
                snr2_tot=np.sum((e + p) ** 2, 1) / s2, snr2_e=np.sum(e ** 2, 1) / s2, snr2_p=np.sum(p ** 2, 1) / s2,
                p_hats=np.asarray(p_hats), L_pc=np.asarray(L_pc, float), src=src, f=f)


def _project(N, X, rcond=1e-11):
    """Residual of the columns of X after least-squares projection onto the columns of N (column-scaled)."""
    sc = np.linalg.norm(N, axis=0); sc[sc == 0] = 1.0
    coef = np.linalg.lstsq(N / sc, X, rcond=rcond)[0]
    return X - (N / sc) @ coef


def sky_fisher(S, sigL_pc, mode="linked", global_fixed=False):
    """2x2 marginal sky Fisher. mode 'linked': pulsar-term phase tied to L_a (prior sigma_L);
    'decoupled': an extra free phase per pulsar. sigL_pc scalar or [P]; np.inf = no prior; 0 = distance known.
    global_fixed: do not marginalise the six non-sky source parameters (conditional on them)."""
    Pn = len(S["jL"]); sig = np.broadcast_to(np.asarray(sigL_pc, float), (Pn,))
    rows = []
    for a in range(Pn):
        Jg = S["Jg"][a]; cols = []
        prior = []
        if sig[a] > 0:
            cols.append(S["jL"][a]); prior.append(1.0 / sig[a] if np.isfinite(sig[a]) else 0.0)
        if mode == "decoupled":
            cols.append(S["jp"][a]); prior.append(0.0)
        if not cols:
            rows.append(Jg); continue
        N = np.stack(cols, 1); m = N.shape[1]
        Naug = np.vstack([N, np.diag(prior)])
        Jaug = np.vstack([Jg, np.zeros((m, Jg.shape[1]))])
        rows.append(_project(Naug, Jaug))
    J = np.vstack(rows)
    Js = J[:, :2] if global_fixed else _project(J[:, 2:], J[:, :2])
    return Js.T @ Js


def earth_only_area(S, global_fixed=True):
    """Validation: sky area from the Earth terms alone (no pulsar term in the model)."""
    J = np.vstack(list(S["Je"]))
    Js = J[:, :2] if global_fixed else _project(J[:, 2:], J[:, :2])
    return area_sr(Js.T @ Js)


def area_sr(F, theta=np.pi / 2):
    d = F[0, 0] * F[1, 1] - F[0, 1] ** 2
    return 2 * np.pi * np.sin(theta) / np.sqrt(d) if d > 0 else np.inf


def eq53(S, which="snr2_tot"):
    """Taylor Eq. 53 (antenna-response limit): {sum_a SNR_a^2/(4 pi) (5c^2 - 2c + 1)/s^2}^-1 [sr]."""
    n0 = C.frame(S["src"]["theta"], S["src"]["phi"])[0]; c = S["p_hats"] @ n0
    return 1.0 / np.sum(S[which] / (4 * np.pi) * (5 * c * c - 2 * c + 1) / (1 - c * c))


def eq64(S):
    """Taylor Eq. 64 (distances known, non-evolving): {sum_a SNR_a^2/(4 pi) (wL)^2 s^2 / sin^2[wL(1-c)]}^-1 [sr],
    w = pi f_GW (orbital angular frequency), L in seconds, SNR_a = total per-pulsar SNR."""
    n0 = C.frame(S["src"]["theta"], S["src"]["phi"])[0]; c = S["p_hats"] @ n0
    wL = np.pi * S["f"] * S["L_pc"] * C.PC_OVER_C
    return 1.0 / np.sum(S["snr2_tot"] / (4 * np.pi) * wL ** 2 * (1 - c * c) / np.sin(wL * (1 - c)) ** 2)


def floor_pterm(S):
    """Same physics as Eq. 64 written with the pulsar-term SNR and the retarded frequency (valid with evolution):
    {sum_a SNR_p,a^2 (pi f_p,a L_a)^2 sin^2 xi / pi}^-1 [sr]."""
    n0 = C.frame(S["src"]["theta"], S["src"]["phi"])[0]; c = S["p_hats"] @ n0
    wL = np.pi * S["f"] * S["fr"] * S["L_pc"] * C.PC_OVER_C
    return np.pi / np.sum(S["snr2_p"] * wL ** 2 * (1 - c * c))


SIGL_LAM = np.logspace(4, -3, 71)
CONFIGS = [("ring20_50deg", 20, 50.0), ("ring20_10deg", 20, 10.0), ("ring10_50deg", 10, 50.0), ("ring10_80deg", 10, 80.0)]


def transitions(sl, A, top_area=None):
    """sigma_L (in lambda) where the area has fallen to half the wide-prior plateau, and where it is twice the floor;
    log-log slope midway (geometric mean of the two)."""
    la, ls = np.log10(A), np.log10(sl)
    top, bot = (la[0] if top_area is None else np.log10(top_area)), la[-1]
    def cross(level):
        j = np.where(la <= level)[0]
        if len(j) == 0 or j[0] == 0:
            return np.nan
        j = j[0]
        return 10 ** (ls[j - 1] + (level - la[j - 1]) * (ls[j] - ls[j - 1]) / (la[j] - la[j - 1]))
    s_start, s_sat = cross(top - np.log10(2)), cross(bot + np.log10(2))
    mid = np.sqrt(s_start * s_sat)
    j = np.argmin(np.abs(ls - np.log10(mid)))
    slope = (la[j - 2] - la[j + 2]) / (ls[j - 2] - ls[j + 2])
    return s_start, s_sat, slope


if __name__ == "__main__":
    t0 = time.time()
    rows = []; summ = []
    for snr_kind in ("total", "earth"):
        for name, n, xi in CONFIGS:
            for geom, kw in (("even", {}), ("randaz", dict(jitter_seed=58))):
                if geom == "randaz" and snr_kind == "earth":
                    continue
                P = ring(n, xi, **kw)
                S = setup(P, np.full(n, 1000.0), np.full(n, SIGMA), 10.0, snr_kind)
                e53t, e53e, e64, fl = eq53(S, "snr2_tot"), eq53(S, "snr2_e"), eq64(S), floor_pterm(S)
                res = {}
                for mode in ("linked", "decoupled"):
                    A = np.array([area_sr(sky_fisher(S, s * LAM_PC, mode)) for s in SIGL_LAM]) * DEG2
                    Ac = np.array([area_sr(sky_fisher(S, s * LAM_PC, mode, global_fixed=True)) for s in SIGL_LAM]) * DEG2
                    res[mode] = A
                    for s, a, ac in zip(SIGL_LAM, A, Ac):
                        rows.append([name, geom, snr_kind, mode, s, s * LAM_PC, a, a * np.log(10), ac])
                A_known = area_sr(sky_fisher(S, 0.0, "linked")) * DEG2
                A_known_c = area_sr(sky_fisher(S, 0.0, "linked", global_fixed=True)) * DEG2
                A_free_dec = area_sr(sky_fisher(S, np.inf, "decoupled")) * DEG2
                A_free_dec_c = area_sr(sky_fisher(S, np.inf, "decoupled", global_fixed=True)) * DEG2
                A_free_link = area_sr(sky_fisher(S, np.inf, "linked")) * DEG2
                s_start, s_sat, slope = transitions(SIGL_LAM, res["linked"], A_free_link)
                d = dict(name=name, geom=geom, snr_kind=snr_kind, n=n, xi=xi, h=S["h"], snr_tot=np.sqrt(S["snr2_tot"].sum()),
                         snr_e=np.sqrt(S["snr2_e"].sum()), snr_p=np.sqrt(S["snr2_p"].sum()), fp_over_f=S["fr"][0],
                         A_1e3lam_linked=res["linked"][10], A_1e3lam_dec=res["decoupled"][10], A_1e2lam_linked=res["linked"][20], A_earthonly_cond=earth_only_area(S) * DEG2, A_earthonly_marg=earth_only_area(S, False) * DEG2, A_tight_linked=res["linked"][-1],
                         A_tight_dec=res["decoupled"][-1], A_known=A_known, A_known_cond=A_known_c, A_free_dec=A_free_dec,
                         A_free_dec_cond=A_free_dec_c, A_free_link=A_free_link, eq53_tot=e53t * DEG2, eq53_earth=e53e * DEG2,
                         eq64=e64 * DEG2, floor_pterm=fl * DEG2, s_start=s_start, s_sat=s_sat, slope=slope,
                         lam_over_1mcos=1 / (1 - np.cos(np.radians(xi))))
                summ.append(d)
                print(" ".join(f"{k}={v:.4g}" if isinstance(v, (float, np.floating)) else f"{k}={v}" for k, v in d.items()), flush=True)
    with open(os.path.join(OUT, "taylor_area_vs_sigmaL.csv"), "w", newline="") as fcsv:
        w = csv.writer(fcsv)
        w.writerow(["config", "azimuths", "snr10_definition", "mode", "sigmaL_over_lambda", "sigmaL_pc", "area_taylor_deg2",
                    "area_90pct_deg2", "area_taylor_conditional_deg2"])
        w.writerows(rows)
    with open(os.path.join(OUT, "taylor_summary.csv"), "w", newline="") as fcsv:
        w = csv.DictWriter(fcsv, fieldnames=list(summ[0].keys())); w.writeheader(); w.writerows(summ)
    # ring-radius sweep (their Fig. 5 set-up): 20 pulsars, sigma_L/lambda in {0.1, 1, 10, 100, 1000}
    xis = np.arange(5.0, 176.0, 2.5); sw = []
    for xi in xis:
        S = setup(ring(20, xi), np.full(20, 1000.0), np.full(20, SIGMA), 10.0, "total")
        sw.append([xi] + [area_sr(sky_fisher(S, s * LAM_PC, "linked")) * DEG2 for s in (1e3, 1e2, 1e1, 1.0, 0.1)]
                  + [eq53(S) * DEG2, eq64(S) * DEG2, floor_pterm(S) * DEG2])
    sw = np.array(sw)
    np.savetxt(os.path.join(OUT, "taylor_area_vs_radius.csv"), sw, delimiter=",", comments="",
               header="ring_radius_deg,area_sigL1e3lam_deg2,area_sigL1e2lam_deg2,area_sigL10lam_deg2,area_sigL1lam_deg2,area_sigL0p1lam_deg2,eq53_deg2,eq64_deg2,floor_pterm_deg2")
    print("done", time.time() - t0, "s")
