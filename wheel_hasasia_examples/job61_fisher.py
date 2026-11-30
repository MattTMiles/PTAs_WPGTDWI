# ================= JOB 61 Part 8 -- the Fisher curve across array sizes (CPU only) =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job61_fisher.py check        compare with CW_transition/fisher_nested_fast.py (one sky, 116 pulsars)
#   /home/mattm/miniforge3/envs/sculpt/bin/python job61_fisher.py run ARM [NSKY] [NPROC]
#   ARM: n30 | n58 | n116 | n232 | n464 (Job 48b set-up) | ipta (the paper's 135 pulsars, 45 yr)
# Method = CW_transition/fisher_nested_fast.py (Job 48b): closed-form Dirichlet-kernel Fisher matrix of the prong2 model, sources
# nested (source 1..N is a prefix of 1..N_max), one Cholesky factor of F_ss per sky.  Rewritten in numpy/BLAS for the CPU; the
# prefix sums are matrix products with the lower triangle of the kernel instead of (pulsar, N, N) tensors.
# Two estimators per pulsar i, at each N of the grid:
#   fixed : I_i = cond_i - b_i^T F_ss^-1 b_i          each binary's phase and log-amplitude unknown, other pulsars' distances held fixed
#   full  : I_i = 1 / [S^-1]_ii,  S = diag(cond) - B^T F_ss^-1 B      other pulsars' distances unknown too (job48_compute.estimators)
#   cond_i = information with every binary held at truth.
import os, sys, time
NTH = os.environ.get("JOB61_THREADS", "3")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = NTH
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import csv
import numpy as np
from scipy.linalg import lapack, solve_triangular
BASE = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/"); OUTD = BASE+"job61_data/fisher/"
C_LIGHT = 299792458.0; KPC_M = 3.0856775814913673e19; KPC_OVER_C = KPC_M/C_LIGHT; YR = 365.25*86400.0; LN10 = float(np.log(10.0))
FIG1 = [1, 2, 3, 4, 6, 10, 16, 25, 40, 63, 100, 158, 251, 398, 631, 1000]
GRID116 = np.unique(np.concatenate([np.arange(1, 31), np.round(np.geomspace(30, 1000, 92)).astype(int), FIG1]))   # job48b_run.py


def build_array(n_psr, seed=777):          # prong2_transition.build_array
    r = np.random.default_rng(seed); d = []
    for _ in range(n_psr):
        ct = r.uniform(-1, 1); ph = r.uniform(0, 2*np.pi); st = np.sqrt(1-ct**2); d.append([st*np.cos(ph), st*np.sin(ph), ct])
    return np.array(d)


def ipta_array():
    R = list(csv.DictReader(open((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv"))))
    ra = np.radians([float(r["ra_deg"]) for r in R]); dec = np.radians([float(r["dec_deg"]) for r in R])
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], 1), np.array([float(r["dist_pc"]) for r in R])/1e3


def config(arm):
    if arm == "ipta":
        ph, L = ipta_array(); T = 45*YR
        nmax = 6000; g = np.unique(np.concatenate([np.round(np.geomspace(1, 300, 14)), np.round(np.geomspace(300, nmax, 70))]).astype(int))
        return dict(ph=ph, L=L, T=T, cad=14.0, nmax=nmax, grid=g, fspec=("log", 2e-9, 33e-9), seed=4861)
    n = int(arm[1:]); nmax = int(round(1000*n/116))
    g = GRID116 if n == 116 else np.unique(np.clip(np.round(GRID116*n/116.0), 1, nmax).astype(int))
    return dict(ph=build_array(n), L=np.ones(n), T=15*YR, cad=7.0, nmax=nmax, grid=g, fspec=("log", 3e-9, 2e-8), seed=4802)


def draw(cfg, s):                         # job48b_run.nested_draw + arm_srcs (identical variates for the 116-pulsar arm)
    N = cfg["nmax"]; rng = np.random.default_rng([cfg["seed"], s])
    th = np.arccos(rng.uniform(-1, 1, N)); ph = rng.uniform(0, 2*np.pi, N); ps = rng.uniform(0, np.pi, N); ci = rng.uniform(-1, 1, N)
    u = rng.uniform(0, 1, N); ph0 = rng.uniform(0, 2*np.pi, N); f = cfg["fspec"]
    l10f = np.log10(f[1])+(np.log10(f[2])-np.log10(f[1]))*u
    return np.stack([th, ph, ps, ci, l10f, np.full(N, -14.3), ph0], 1)


def amplitudes(srcs, p_hats, L_arr):
    th, ph, ps, ci, l10f, l10h, ph0 = srcs.T
    n = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)], 1)
    et = np.stack([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)], 1); ep = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], 1)
    cmu = p_hats @ n.T; dt = p_hats @ et.T; dp = p_hats @ ep.T; den = np.clip(1.0-cmu, 1e-6, None)
    Fp0 = 0.5*(dt*dt-dp*dp)/den; Fx0 = dt*dp/den; c2, s2 = np.cos(2*ps)[None, :], np.sin(2*ps)[None, :]
    Fp = Fp0*c2+Fx0*s2; Fx = -Fp0*s2+Fx0*c2
    om = 2*np.pi*10.0**l10f; zeta = 10.0**l10h/om
    w = (-2.0*ci[None, :]*Fx)-1j*((1.0+ci[None, :]**2)*Fp)
    tau = L_arr[:, None]*KPC_OVER_C*(1.0-cmu); E = np.exp(1j*ph0)[None, :]; Pp = np.exp(-1j*om[None, :]*tau)
    return zeta[None, :]*w*E*(1.0-Pp), zeta[None, :]*(1j*w)*E*Pp*(om[None, :]*KPC_OVER_C*(1.0-cmu)), om


def dirichlet(x, dt, n):
    h = 0.5*x*dt; s = np.sin(h); small = np.abs(s) < 1e-13
    return np.exp(1j*h*(n-1))*np.where(small, float(n), np.sin(n*h)/np.where(small, 1.0, s))


def full_from_S(S):                       # job48_compute.estimators, "full"
    S = 0.5*(S+S.T); lam, W = np.linalg.eigh(S); kp = lam > 1e-10*max(lam.max(), 1e-300)
    v = (W[:, kp]**2/lam[kp]).sum(1); nullw = (W[:, ~kp]**2).sum(1)
    return np.where((nullw > 1e-8) | (v <= 0), 0.0, 1.0/np.where(v > 0, v, 1.0))


def one_sky(cfg, srcs, sigma=1e-7, per_psr=False):
    ph = cfg["ph"]; T = cfg["T"]; n = int(T/(cfg["cad"]*86400.0)); dt = T/(n-1); grid = cfg["grid"]; N = len(srcs); npsr = len(ph); inv = 0.5/sigma**2
    a_r, a_L, om = amplitudes(srcs, ph, cfg["L"])
    Dm = dirichlet(om[:, None]-om[None, :], dt, n); Dp = dirichlet(om[:, None]+om[None, :], dt, n)
    Xm = (a_r.T @ np.conj(a_r))*Dm; Xp = (a_r.T @ a_r)*Dp
    F = np.empty((2*N, 2*N)); Fph = inv*np.real(1j*LN10*(Xm+Xp))
    F[0::2, 0::2] = inv*np.real(Xm-Xp); F[0::2, 1::2] = Fph; F[1::2, 0::2] = Fph.T; F[1::2, 1::2] = inv*np.real(LN10**2*(Xm+Xp)); del Xm, Xp, Fph
    aLT = np.ascontiguousarray(a_L.T); arT = np.ascontiguousarray(a_r.T)                       # (N, psr)
    V = np.tril(Dm) @ np.conj(aLT)+np.tril(Dp) @ aLT
    dg = inv*np.real(np.abs(aLT)**2*np.diag(Dm)[:, None]+aLT**2*np.diag(Dp)[:, None])
    cond = np.cumsum(2*inv*np.real(aLT*V)-dg, axis=0); del V                                    # (N, psr): exact at every N
    c, info = lapack.dpotrf(F, lower=1, clean=1, overwrite_a=1); n_ok = N if info == 0 else (int(info)-1)//2; del F
    marg = np.full((len(grid), npsr), np.nan); full = np.full((len(grid), npsr), np.nan)
    Q = np.zeros((N, npsr), complex); prev = 0
    for k, Nk in enumerate(grid):
        Q += Dm[:, prev:Nk] @ np.conj(aLT[prev:Nk])+Dp[:, prev:Nk] @ aLT[prev:Nk]; prev = Nk
        if Nk > n_ok: continue
        Z = arT[:Nk]*Q[:Nk]; b = np.empty((2*Nk, npsr)); b[0::2] = inv*np.real(1j*Z); b[1::2] = inv*np.real(LN10*Z)
        y = solve_triangular(c[:2*Nk, :2*Nk], b, lower=True, check_finite=False, overwrite_b=True)
        G = y.T @ y; S = np.diag(cond[Nk-1])-G
        marg[k] = np.clip(np.diag(S), 0.0, None); full[k] = full_from_S(S)
    out = dict(cond=np.median(cond[grid-1], 1), marg=np.nanmedian(marg, 1) if n_ok >= grid[0] else np.full(len(grid), np.nan), full=np.nanmedian(full, 1) if n_ok >= grid[0] else np.full(len(grid), np.nan), n_ok=n_ok)
    out["marg"][grid > n_ok] = np.nan; out["full"][grid > n_ok] = np.nan
    if per_psr: out.update(cond_all=cond, marg_all=marg, full_all=full)
    return out


_CFG = None
def _work(s):
    t0 = time.time(); r = one_sky(_CFG, draw(_CFG, s)); r["s"] = s; r["t"] = time.time()-t0; return r


if __name__ == "__main__":
    os.makedirs(OUTD, exist_ok=True); mode = sys.argv[1]
    if mode == "check":
        os.environ["JAX_PLATFORMS"] = "cpu"; sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/CW_transition"))
        import fisher_nested_fast as FN, prong2_transition as P
        cfg = config("n116"); assert np.allclose(np.asarray(P.build_array(116)), cfg["ph"]) and P.KPC_OVER_C == KPC_OVER_C
        srcs = draw(cfg, 0); t0 = time.time(); r = one_sky(cfg, srcs, per_psr=True); t1 = time.time()
        nf = FN.NestedFisher(P.build_array(116), 15*P.YR, 7.0, 1e-7, 1000, GRID116); ref = nf.run(srcs)
        ec = np.max(np.abs(r["cond_all"].T-ref["cond"])/ref["cond"]); ok = np.isfinite(ref["marg"]) & (ref["marg"] > 1e-6*ref["cond"][:, GRID116-1].T)
        em = np.max(np.abs(r["marg_all"]-ref["marg"])[ok]/ref["cond"][:, GRID116-1].T[ok])
        print(f"CHECK 116 pulsars, sky 0, N_max 1000, {len(GRID116)} grid points: numpy {t1-t0:.1f} s")
        print(f"   information with binaries at truth: largest relative difference from fisher_nested_fast = {ec:.2e}")
        print(f"   information, distances fixed:       largest difference / (information at truth)      = {em:.2e}   (n_ok {r['n_ok']} vs {ref['n_chol_ok']})")
        print(f"   full estimator <= fixed everywhere: {bool(np.all(r['full_all'][np.isfinite(r['full_all'])] <= r['marg_all'][np.isfinite(r['full_all'])]*(1+1e-9)+1e-30))}")
        sys.exit(0)
    arm = sys.argv[2]; nsky = int(sys.argv[3]) if len(sys.argv) > 3 else 200; nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    _CFG = config(arm); g = _CFG["grid"]; t0 = time.time()
    print(f"[{arm}] pulsars {len(_CFG['ph'])}  N_max {_CFG['nmax']}  grid {len(g)} points  skies {nsky}  processes {nproc} x {NTH} threads", flush=True)
    import multiprocessing as mp
    R = {}
    with mp.get_context("fork").Pool(nproc) as pool:
        for r in pool.imap_unordered(_work, range(nsky)):
            R[r["s"]] = r
            if len(R) in (1, 5, 20, 50, 100, 150) or len(R) == nsky: print(f"   {len(R)} skies, {time.time()-t0:.0f} s wall, last sky {r['t']:.1f} s, n_ok {r['n_ok']}", flush=True)
            if len(R) % 10 == 0 or len(R) == nsky:
                ss = sorted(R); np.savez(OUTD+f"{arm}.tmp.npz", grid=g, skies=np.array(ss), n_psr=len(_CFG["ph"]), nmax=_CFG["nmax"], wall=time.time()-t0,
                                         **{k: np.array([R[s][k] for s in ss]) for k in ("cond", "marg", "full", "n_ok")}); os.replace(OUTD+f"{arm}.tmp.npz", OUTD+f"{arm}.npz")
    print(f"DONE {arm} {nsky} skies in {time.time()-t0:.0f} s", flush=True)
