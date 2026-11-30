# ================= JOB 61b -- the Fisher curve across array sizes, R taken pulsar by pulsar (CPU only) =================
#   python job61b_fisher.py run ARM [NSKY] [NPROC]     ARM: n34 | n68 | n135 | n270 | n540 (idealised, as job61_fisher's n116 arm) | ipta (the paper's 135 pulsars, 45 yr, 2-33 nHz)
#   python job61b_fisher.py tables                     -> PAPER_figures/paper_v2/fisher_array_size.csv, fisher_array_size_knees.csv
# The calculation is job61_fisher.one_sky, unchanged (closed-form Fisher matrix, nested binaries, one Cholesky factor per realisation).
# Idealised arms: n pulsars of prong2's array (seed 777, 1 kpc), 15 yr weekly, 100 ns, equal strain, 3-20 nHz, seed 4802; the number of
# binaries and the grid scale with n/116 (job61_fisher.config), so the n135 arm has the binaries and grid of PAPER_figures/job48c_run.py (its eight-bin arm).
# Per realisation and grid point, over the pulsars:   cond = median information with every binary at truth;
#   fixed: I_i = cond_i - b_i^T F_ss^-1 b_i   (each binary's phase and amplitude unknown, other pulsars' distances fixed)
#   full : I_i = 1/[S^-1]_ii                  (other pulsars' distances unknown too)
#   R = median over pulsars of I_i / cond_i (the ratio for each pulsar, then the median).  Past the Cholesky breakdown I and R are zero.
import os, sys, time
NTH = os.environ.get("JOB61_THREADS", "3")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = NTH          # before numpy is imported
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import csv, subprocess
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); sys.path.insert(0, WD)
import job61_fisher as F1
OUTD = F1.OUTD; PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper_v2/")
ARMS = ("n34", "n68", "n135", "n270", "n540", "ipta"); NREAL = {"ipta": 100}


config = F1.config          # the idealised arms are job61_fisher's own: n pulsars, N_max = 1000 n / 116 binaries, its grid scaled by n / 116


_CFG = None
def _work(s):
    t0 = time.time(); r = F1.one_sky(_CFG, F1.draw(_CFG, s), per_psr=True); g = _CFG["grid"]
    cg = r["cond_all"][g-1]; out = dict(s=s, n_ok=r["n_ok"], cond=np.median(cg, 1))                     # (grid, pulsar)
    for k in ("marg", "full"):
        x = np.where(np.isfinite(r[k+"_all"]), r[k+"_all"], 0.0); out[k] = np.median(x, 1); out["R_"+k] = np.median(x/cg, 1)
    out["t"] = time.time()-t0; return out


def cross(x, y, lv=0.5):
    for i in range(len(x)-1):
        if y[i] >= lv > y[i+1]:
            t = (y[i]-lv)/(y[i]-y[i+1]); return float(np.exp(np.log(x[i])+t*np.log(x[i+1]/x[i])))
    return np.nan


def knee(g, R, rng, nboot=1000):
    """N at which the across-realisation median of R crosses 0.5 (linear in log N); 16-84% from a bootstrap over realisations"""
    k = cross(g, np.median(R, 0)); bs = np.array([cross(g, np.median(R[rng.integers(0, len(R), len(R))], 0)) for _ in range(nboot)])
    return k, float(np.nanpercentile(bs, 16)), float(np.nanpercentile(bs, 84))


if __name__ == "__main__":
    os.makedirs(OUTD, exist_ok=True); mode = sys.argv[1]
    if mode == "run":
        arm = sys.argv[2]; nsky = int(sys.argv[3]) if len(sys.argv) > 3 else NREAL.get(arm, 200); nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 5
        _CFG = config(arm); g = _CFG["grid"]; t0 = time.time()
        print(f"[{arm}] pulsars {len(_CFG['ph'])}  N_max {_CFG['nmax']}  grid {len(g)} points  realisations {nsky}  processes {nproc} x {NTH} threads", flush=True)
        import multiprocessing as mp
        R = {}
        with mp.get_context("fork").Pool(nproc) as pool:
            for r in pool.imap_unordered(_work, range(nsky)):
                R[r["s"]] = r
                if len(R) in (1, 5, 20, 50, 100, 150) or len(R) == nsky: print(f"   {len(R)} realisations, {time.time()-t0:.0f} s wall, last {r['t']:.1f} s, n_ok {r['n_ok']}", flush=True)
                if len(R) % 10 == 0 or len(R) == nsky:
                    ss = sorted(R); np.savez(OUTD+f"b_{arm}.tmp.npz", grid=g, skies=np.array(ss), n_psr=len(_CFG["ph"]), nmax=_CFG["nmax"], wall=time.time()-t0,
                                             **{k: np.array([R[s][k] for s in ss]) for k in ("cond", "marg", "full", "R_marg", "R_full", "n_ok")}); os.replace(OUTD+f"b_{arm}.tmp.npz", OUTD+f"b_{arm}.npz")
        print(f"DONE {arm} {nsky} realisations in {time.time()-t0:.0f} s", flush=True)
    elif mode == "tables":
        HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=WD).decode().strip(); rng = np.random.default_rng(6102); rows = []; krows = []
        q = lambda x: (np.median(x, 0), np.percentile(x, 16, 0), np.percentile(x, 84, 0))
        for arm in ARMS:
            fn = OUTD+f"b_{arm}.npz"
            if not os.path.exists(fn): print(f"{arm}: not run"); continue
            z = np.load(fn); g = z["grid"]; n = int(z["n_psr"]); ns = len(z["skies"]); lab = "paper array (135 real pulsars, 45 yr)" if arm == "ipta" else f"idealised, {n} pulsars"
            c = q(z["cond"]); m = q(z["marg"]); f = q(z["full"]); rm = q(z["R_marg"]); rf = q(z["R_full"])
            for i, N in enumerate(g):
                rows.append([arm, lab, n, ns, int(N), f"{N/n:.6g}"]+[f"{v[i]:.6g}" for v in c+m+rm+f+rf])
            km = knee(g, z["R_marg"], rng); kf = knee(g, z["R_full"], rng)
            krows.append([arm, lab, n, ns, int(z["nmax"]), f"{np.sum(z['n_ok'] == z['nmax'])}"]+[f"{v:.1f}" for v in km]+[f"{km[0]/n:.4f}"]+[f"{v:.1f}" for v in kf]+[f"{kf[0]/n:.4f}"])
            print(f"{arm:5s} {n:4d} pulsars, {ns} realisations: knee fixed {km[0]:8.1f} [{km[1]:.1f}, {km[2]:.1f}]  ({km[0]/n:.3f} per pulsar)   full {kf[0]:8.1f} [{kf[1]:.1f}, {kf[2]:.1f}]  ({kf[0]/n:.3f} per pulsar)")
        note = f"# HEAD {HEAD}; made by job61b_fisher.py tables; information in kpc^-2; per realisation the median over pulsars, then median and 16th/84th percentile over realisations; R = information / conditional information taken for each pulsar, then the median over pulsars; fixed = other pulsars' distances fixed, full = other pulsars' distances unknown too; zero past the Cholesky breakdown"
        with open(PF+"fisher_array_size.csv", "w", newline="") as fh:
            fh.write(note+"\n"); w = csv.writer(fh)
            w.writerow(["arm", "array", "n_pulsars", "n_realisations", "n_binaries", "binaries_per_pulsar"]+[f"{a}_{b}" for a in ("conditional_info", "fixed_info", "R_fixed", "full_info", "R_full") for b in ("median", "p16", "p84")]); w.writerows(rows)
        with open(PF+"fisher_array_size_knees.csv", "w", newline="") as fh:
            fh.write(note+"; knee = number of binaries at which the across-realisation median of R crosses 0.5, linear in log N; 16-84% from 1000 bootstrap resamplings of the realisations\n"); w = csv.writer(fh)
            w.writerow(["arm", "array", "n_pulsars", "n_realisations", "n_binaries_max", "n_realisations_fully_factorised", "knee_fixed", "knee_fixed_p16", "knee_fixed_p84", "knee_fixed_per_pulsar", "knee_full", "knee_full_p16", "knee_full_p84", "knee_full_per_pulsar"]); w.writerows(krows)
        print("wrote paper_v2/fisher_array_size.csv, fisher_array_size_knees.csv")
