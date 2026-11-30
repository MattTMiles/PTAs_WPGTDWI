"""JOB 48c -- the Job 48b calculation with 135 pulsars; the surviving fraction R taken pulsar by pulsar.
Everything else as job48b_run.py (15 yr weekly, 100 ns, equal strain, 3-20 nHz, 200 realisations, five arms, same seeds, same
fisher_nested_fast), except that the number of binaries drawn and the grid scale with the array as in job61_fisher.config
(N_max = 1000 x 135/116 = 1164), so the eight-bin arm is job61_fisher's n135 arm, binary for binary.  Per realisation and grid point, over the 135 pulsars:
    cond = median of the conditional information            (every binary held at truth)
    marg = median of the marginal information               (each binary's phase and amplitude unknown, other pulsars' distances fixed)
    R    = median of  marg_i / cond_i                       (the ratio is taken for each pulsar, then the median)
Past the point where the Cholesky factorisation fails, marg and R are zero.
    python job48c_run.py [NSKY]      ->  job48_data/job48c_results.npz"""
import sys, time, json
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/CW_transition"))
import jax, jax.numpy as jnp
import prong2_transition as P
import fisher_nested_fast as FN

OUT = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/")
NPSR = 135
T = 15*P.YR; SIG = 1e-7; NMAX = int(round(1000*NPSR/116)); NSKY = int(sys.argv[1]) if len(sys.argv) > 1 else 200
FB = 1.0/T
FIG1 = [1, 2, 3, 4, 6, 10, 16, 25, 40, 63, 100, 158, 251, 398, 631, 1000]
GRID116 = np.unique(np.concatenate([np.arange(1, 31), np.round(np.geomspace(30, 1000, 92)).astype(int), FIG1]))           # job48b_run.GRID
GRID = np.unique(np.clip(np.round(GRID116*NPSR/116.0), 1, NMAX).astype(int))                                               # as job61_fisher.config: binaries and grid scale with n/116
ARMS = [("B8", "8 frequency bins", ("log", 3e-9, 2e-8), T*(2e-8-3e-9)),
        ("B4", "4 frequency bins", ("lin", 2*FB, 6*FB), 4.0),
        ("B2", "2 frequency bins", ("lin", 3*FB, 5*FB), 2.0),
        ("B1", "1 frequency bin", ("lin", 3*FB, 4*FB), 1.0),
        ("SF", "single frequency", ("single", 3.5*FB), 1.0)]

def nested_draw(s):                              # job48b_run.nested_draw, unchanged
    rng = np.random.default_rng([4802, s])
    th = np.arccos(rng.uniform(-1, 1, NMAX)); ph = rng.uniform(0, 2*np.pi, NMAX)
    ps = rng.uniform(0, np.pi, NMAX); ci = rng.uniform(-1, 1, NMAX)
    u = rng.uniform(0, 1, NMAX); ph0 = rng.uniform(0, 2*np.pi, NMAX)
    return th, ph, ps, ci, u, ph0

def arm_srcs(base, fspec):                       # job48b_run.arm_srcs, unchanged
    th, ph, ps, ci, u, ph0 = base
    if fspec[0] == "log":
        l10f = np.log10(fspec[1]) + (np.log10(fspec[2]) - np.log10(fspec[1]))*u
    elif fspec[0] == "lin":
        l10f = np.log10(fspec[1] + u*(fspec[2] - fspec[1]))
    else:
        l10f = np.full(NMAX, np.log10(fspec[1]))
    return np.stack([th, ph, ps, ci, l10f, np.full(NMAX, -14.3), ph0], 1)

if __name__ == "__main__":
    t_all = time.time()
    nf = FN.NestedFisher(P.build_array(NPSR), T, 7.0, SIG, NMAX, GRID); g = np.asarray(nf.grid)
    print(f"{NPSR} pulsars; grid: {len(g)} N values; {NSKY} realisations", flush=True)
    t0 = time.time(); nf.run(arm_srcs(nested_draw(0), ARMS[0][2])); print(f"compile + first call: {time.time()-t0:.1f} s", flush=True)
    RES = {}
    for key, lab, fspec, B in ARMS:
        C = np.zeros((NSKY, len(g))); M = np.zeros((NSKY, len(g))); R = np.zeros((NSKY, len(g))); nok = np.zeros(NSKY, int); t0 = time.time()
        for s in range(NSKY):
            r = nf.run(arm_srcs(nested_draw(s), fspec))
            cg = r["cond"][:, g-1].T                                  # (grid, pulsar)
            mg = np.where(np.isfinite(r["marg"]), r["marg"], 0.0)     # zero past the Cholesky breakdown
            C[s] = np.median(cg, 1); M[s] = np.median(mg, 1); R[s] = np.median(mg/cg, 1); nok[s] = r["n_chol_ok"]
        RES[key] = dict(cond=C, marg=M, R=R, nok=nok)
        print(f"  arm {key} ({lab}): {NSKY} realisations in {time.time()-t0:.1f} s; factorisation complete in {int(np.sum(nok == NMAX))}/{NSKY};"
              f" first failure at N = {nok.min()} (median {int(np.median(nok))})", flush=True)
    np.savez(OUT + "job48_data/job48c_results.npz", grid=g, n_psr=NPSR, arms=np.array([a[0] for a in ARMS]), labels=np.array([a[1] for a in ARMS]),
             **{f"{k}_{f}": v[f] for k, v in RES.items() for f in ("cond", "marg", "R", "nok")})
    print(f"wall {time.time()-t_all:.1f} s; wrote job48_data/job48c_results.npz")
