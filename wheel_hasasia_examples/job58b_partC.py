# ================= JOB 58b Part C -- does a larger array help?  IPTA rows resampled to 60, 120, 240, 480 pulsars =================
# 40 holodeck skies (100-139), 45 yr, timing x1.  Reads job58b_data/parts_<noise>_C45_n<N>/{stat,joint}_XXX.pkl.
# Detectable binaries, two treatments of the background (signal-to-noise ratio of a candidate's Earth term >= 3):
#   independent: every pulsar has its own realisation of all the other gravitational-wave power (Job 51 definition, Stat58 arr_bg)
#   common:      the Earth-term part of that power is ONE wave field seen by all pulsars, correlated between pulsars by the
#                Hellings-Downs curve; only timing noise and the pulsar-term part are independent.  SNR^2 = sum_A s_A^T C^-1 s_A,
#                C_ij = delta_ij (Nt_i + P_psr) + P_earth rho_ij,  s_A,i = sqrt(0.2 * 2 Psig * 3) F_A,i  (A = +, x; <F+^2 + Fx^2> = 1/3,
#                so the mean over sky of |s_i|^2 is the machine's 0.2 * 2 Psig).  With rho_ij = delta_ij it returns "independent"
#                with real antenna patterns in place of the mean 0.2.
import os, sys, csv, json, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "8"
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac
import job58b_common as B
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = {}; SK = range(100, 140); NS_ = (60, 120, 240, 480); TOOTH = 9.7156e-9/1e-8; SEED0 = 8000
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"


def hd(c):
    x = np.clip((1-c)/2, 1e-12, 1.0); r = 1.5*x*np.log(x)-x/4+0.5; return np.where(c > 1-1e-12, 1.0, r)


def detect(nz, n, j, arr0):
    st = pickle.load(open(f"job58b_data/parts_{nz}_C45_n{n}/stat_{j:03d}.pkl", "rb"))[1][0]
    a = B.resample(arr0, n, j); nf = a["nfac"]
    ph = np.stack([np.cos(a["dec"])*np.cos(a["ra"]), np.cos(a["dec"])*np.sin(a["ra"]), np.sin(a["dec"])], 1)
    rs = np.random.default_rng([58, 1, SEED0, j]); ns = st["nsrc"]; cz = rs.uniform(-1, 1, ns); az = rs.uniform(0, 2*np.pi, ns)
    sh = np.stack([np.sqrt(1-cz**2)*np.cos(az), np.sqrt(1-cz**2)*np.sin(az), cz], 1)[st["cand"]]
    Psig, Nt = st["Psig"], st["Nt"]; PE = np.maximum(st["oth_bg_mean"]-st["oth_opt_mean"], 0); PP = st["oth_opt_mean"]
    rho = hd(np.clip(ph @ ph.T, -1, 1)); np.fill_diagonal(rho, 1.0)
    # antenna patterns: source at sh, principal axes m, n perpendicular to it (polarisation angle random)
    rp = np.random.default_rng([58, 4, j]); psi = rp.uniform(0, np.pi, len(sh))
    zax = np.array([0, 0, 1.0]); e1 = np.cross(sh, zax); e1 /= np.maximum(np.linalg.norm(e1, axis=1), 1e-12)[:, None]; e2 = np.cross(sh, e1)
    m = np.cos(psi)[:, None]*e1+np.sin(psi)[:, None]*e2; q = -np.sin(psi)[:, None]*e1+np.cos(psi)[:, None]*e2
    pm = m @ ph.T; pq = q @ ph.T; den = np.maximum(1-sh @ ph.T, 1e-6)
    Fp = 0.5*(pm**2-pq**2)/den; Fx = pm*pq/den                        # (cand, psr)
    s2 = 0.2*2*Psig*3.0
    ind_pat = s2*((Fp**2+Fx**2)/(Nt[:, None]/nf[None, :]**2+PP[:, None]+PE[:, None])).sum(1)
    com = np.empty(len(sh))
    for c in range(len(sh)):
        Cm = PE[c]*rho; Cm[np.diag_indices(n)] += Nt[c]/nf**2+PP[c]
        sol = np.linalg.solve(Cm, np.stack([Fp[c], Fx[c]], 1)); com[c] = s2[c]*(Fp[c] @ sol[:, 0]+Fx[c] @ sol[:, 1])
    return dict(ind=int((st["arr_bg"] >= 3).sum()), opt=int((st["arr_opt"] >= 3).sum()), noise=int((st["arr_noise"] >= 3).sum()),
                ind_pat=int((ind_pat >= 9).sum()), com=int((com >= 9).sum()), neff=float(np.sum(nf**2)), ncand=len(sh))


rows1 = []; rows2 = []
for nz in ("own", "flat"):
    arr0 = B.load_array(nz); print(f"\n================ noise: {'own' if nz == 'own' else '100 ns for all'} ================")
    for n in NS_:
        if not all(os.path.exists(f"job58b_data/parts_{nz}_C45_n{n}/joint_{j:03d}.pkl") for j in SK): print(f"   N_psr {n}: not run"); continue
        rec = []
        for j in SK: rec += pickle.load(open(f"job58b_data/parts_{nz}_C45_n{n}/joint_{j:03d}.pkl", "rb"))[0]
        sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool); line = f"   N_psr {n:3d}:"
        D = [detect(nz, n, j, arr0) for j in SK]
        med = {k: float(np.median([d[k] for d in D])) for k in D[0]}; mean = {k: float(np.mean([d[k] for d in D])) for k in D[0]}
        K12 = np.array([r.get("Kco|12", np.nan) for r in rec]); K10 = 6*np.array([r["pri"] for r in rec])/TOOTH
        for nk, lab in ((12, "12 known"), ("det", "detectable set (strict)"), ("detopt", "detectable set (optimal)")):
            ok = ~np.array([r[f"w|ref|{nk}|t1"] for r in rec]); a = frac(ok, one, sky)
            Kk = np.array([r.get(f"Kco|{nk}", np.nan) for r in rec]); k3 = float(np.nanmean(Kk[ok] < 3)) if ok.any() else np.nan; k3b = float(np.mean(K10[ok] < 3)) if ok.any() else np.nan
            rows1.append([nz, n, nk, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[0]*n:.2f}", f"{k3:.3f}", f"{k3b:.3f}", f"{np.median([r['ndet'] for r in rec]):.0f}", f"{np.median([r['ndopt'] for r in rec]):.0f}"])
            line += f" {lab} {f3(a)} = {a[0]*n:5.1f} right (K<3 of those: {k3:.2f} known-set, {k3b:.2f} at 10 nHz);"
            OUT[f"{nz}|{n}|{nk}"] = dict(frac=list(a[:3]), right=float(a[0]*n), k3=k3, k3_10=k3b)
        print(line)
        print(f"            detectable binaries per sky, mean (median): independent {mean['ind']:.1f} ({med['ind']:.0f}); independent with real antenna patterns {mean['ind_pat']:.1f} ({med['ind_pat']:.0f}); common Earth-term background {mean['com']:.1f} ({med['com']:.0f}); timing noise only {mean['noise']:.0f}; optimal {mean['opt']:.1f}; equivalent 100-ns pulsars {mean['neff']:.0f}")
        rows2.append([nz, n, f"{mean['neff']:.1f}", f"{mean['ind']:.2f}", f"{med['ind']:.0f}", f"{mean['ind_pat']:.2f}", f"{med['ind_pat']:.0f}", f"{mean['com']:.2f}", f"{med['com']:.0f}", f"{mean['opt']:.2f}", f"{mean['noise']:.1f}"])
        OUT[f"{nz}|{n}|det"]["counts"] = mean
    for k, lab in (("ind", "independent"), ("ind_pat", "independent, real patterns"), ("com", "common")):
        xs = [n for n in NS_ if f"{nz}|{n}|det" in OUT and "counts" in OUT[f"{nz}|{n}|det"]]
        if len(xs) >= 2:
            ys = [max(OUT[f"{nz}|{n}|det"]["counts"][k], 1e-3) for n in xs]; sl = np.polyfit(np.log(xs), np.log(ys), 1)[0]
            print(f"   growth of the detectable count with array size ({lab}): power-law index {sl:.2f} over {xs[0]}-{xs[-1]} pulsars (square root = 0.50)"); OUT[f"{nz}|slope|{k}"] = float(sl)
with open(PF+"job58b_C_array_size.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["noise", "n_pulsars", "known_set", "frac_right", "lo95", "hi95", "pulsars_right", "frac_of_right_with_K_lt_3_known_set", "frac_of_right_with_K_lt_3_at_10nHz", "median_detectable_strict", "median_detectable_optimal"]); w.writerows(rows1)
with open(PF+"job58b_C_detectable_vs_size.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["noise", "n_pulsars", "equivalent_100ns_pulsars", "detectable_independent_mean", "median", "detectable_independent_real_patterns_mean", "median", "detectable_common_background_mean", "median", "detectable_optimal_mean", "above_timing_noise_only_mean"]); w.writerows(rows2)
json.dump(OUT, open("job58b_data/partC.json", "w"), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for nz, ls in (("flat", "-"), ("own", "--")):
    xs = [n for n in NS_ if f"{nz}|{n}|12" in OUT]
    if not xs: continue
    for nk, col in ((12, "C0"), ("det", "C1")):
        F = np.array([OUT[f"{nz}|{n}|{nk}"]["frac"] for n in xs]); ax[0].errorbar(xs, F[:, 0], yerr=[F[:, 0]-F[:, 1], F[:, 2]-F[:, 0]], fmt="o"+ls, color=col, capsize=2, label=f"{'12 known' if nk == 12 else 'detectable set'}, {'100 ns' if nz == 'flat' else 'own noise'}")
    for k, col, lab in (("ind", "C2", "independent"), ("com", "C3", "common")):
        ax[1].plot(xs, [OUT[f"{nz}|{n}|det"]["counts"][k] for n in xs], "o"+ls, color=col, label=f"{lab}, {'100 ns' if nz == 'flat' else 'own noise'}")
ax[0].set_xscale("log"); ax[0].set_xlabel("pulsars in the array"); ax[0].set_ylabel("fraction of pulsars with the right distance"); ax[0].legend(fontsize=7, frameon=False)
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("pulsars in the array"); ax[1].set_ylabel("detectable binaries per sky (mean)"); ax[1].legend(fontsize=7, frameon=False)
plt.tight_layout(); plt.savefig(PF+"job58b_C_array_size.png", dpi=180); print("   wrote PAPER_figures/job58b_C_array_size.png, job58b_C_array_size.csv, job58b_C_detectable_vs_size.csv")
