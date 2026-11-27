"""JOB 58b Part E step 4: where the Fisher area stops being true, on the real array.

90% credible sky area from the expected (noiseless) likelihood, job58a_tjp_like.run_pass UNCHANGED (Job 54 "measure b":
other source parameters at truth; phased pulsars coherent with known distance; unphased pulsars: pulsar-term phase
marginalised, uniform).  Real array (135 pulsars), 14-day cadence, 45 yr, own white noise, f = 10 nHz, redshifted chirp
mass 3e9 Msun, array SNR 10 (Earth + pulsar terms).
A pulsar counts as phased at common factor k when its pulsar-term phase uncertainty
    sigma_phi,a = 2 pi f_P,a (1 - cos xi_a) k sigma_d,a / c  <  1 rad        [i.e. k sigma_d < lambda_P / (2 pi (1 - cos xi))]
Fisher numbers for the same source (all x ln 10 = 90% area of a 2-d Gaussian):
  F_taylor      : job58a sky_fisher, 'linked', Gaussian prior k sigma_d on every distance, six other parameters marginalised
  F_taylor_cond : same, other source parameters fixed at truth (like-for-like with the likelihood's fixed parameters)
  F_same        : the likelihood's own model linearised: phased pulsars exact, unphased pulsars a free pulsar-term phase,
                  other parameters fixed.
usage (env sculpt): JAX_PLATFORMS=cpu python job58b_taylor_like.py SRC_IDS BUDGET [sky]
"""
import os, sys, time
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false"); os.environ.setdefault("JAX_PLATFORMS", "cpu")
import numpy as np
import job58b_taylor_fisher as F
import job58a_tjp_like as L
T = F.T; C = F.C
KFAC = [1.0, 1e-1, 1e-2, 1e-3, 1e-4]
if os.environ.get("J58B_KFAC"): KFAC = [float(x) for x in os.environ["J58B_KFAC"].split(",")]      # optional finer list
SFX = os.environ.get("J58B_SFX", "")
F_GW, MC, SPAN = 1e-8, 3e9, 45


def fisher_same(S, phased, theta):
    rows = [S["Jg"][a][:, :2] if phased[a] else T._project(S["jp"][a][:, None], S["Jg"][a][:, :2]) for a in range(len(phased))]
    J = np.vstack(rows); return T.area_sr(J.T @ J, theta) * C.DEG2


if __name__ == "__main__":
    ids = [int(x) for x in sys.argv[1].split(",")]; budget = float(sys.argv[2]); sky = len(sys.argv) > 3 and sys.argv[3] == "sky"
    A = F.load_array(); src = F.sources(); toas = np.arange(0.0, SPAN * F.YR, F.CAD); nP = len(A["L_pc"])
    arr = dict(p_hats=A["p_hats"], toas=toas, L_pc=A["L_pc"])
    for i in ids:
        t0 = time.time(); s = src[i]
        Rw = F.raw(A, s, F_GW, MC, toas)
        sE = np.sqrt(A["sig_s"] ** 2 + (F.sig_gw(F_GW) ** 2 if sky else 0.0)); sP = np.sqrt(A["sig_s"] ** 2 + (F.sig_gw(F_GW * Rw["fr"]) ** 2 if sky else 0.0))
        sphi1 = 2 * np.pi * F_GW * Rw["fr"] * C.PC_OVER_C * (1 - Rw["cmu"]) * A["sig_pc"]       # rad at factor 1
        order = np.argsort(sphi1); nph = [int(np.sum(sphi1 * k < 1.0)) for k in KFAC]
        nd = sorted(set([0] + nph + [nP]))
        # likelihood: one white noise level per pulsar (run_pass has no per-term noise) -> with the sky use the Earth-term-frequency value
        out = L.run_pass(arr, s, 10.0, sE, order, nd_list=nd, f=F_GW, mc=MC, n_budget=budget, tag=f"src {i}{' sky' if sky else ''}")
        S = F.reduce(Rw, sE, sE if sky else sP, 10.0)      # same noise model as the likelihood
        f_tay = np.array([T.area_sr(T.sky_fisher(S, k * A["sig_pc"], "linked"), s["theta"]) for k in KFAC]) * C.DEG2 * np.log(10)
        f_tayc = np.array([T.area_sr(T.sky_fisher(S, k * A["sig_pc"], "linked", global_fixed=True), s["theta"]) for k in KFAC]) * C.DEG2 * np.log(10)
        rank = np.empty(nP, int); rank[order] = np.arange(nP)
        f_same = np.array([fisher_same(S, rank < n, s["theta"]) for n in nd]) * np.log(10)
        snr2p_ph = np.array([S["snr2_p"][order[:n]].sum() for n in nd])
        print(f"src {i} h_like {out['h_deg']:.3e} deg; nph at k={KFAC}: {nph}; t {time.time()-t0:.0f}s")
        for k, n in zip(KFAC, nph):
            j = nd.index(n)
            print(f"   k {k:g}: n_phased {n:3d} (pulsar-term SNR of phased {np.sqrt(snr2p_ph[j]):.2f})  like A90 {out['A90'][j]:.3g} deg2  islands {out['n_isl'][j]:.0f}  truth-island {out['A_truth_isl'][j]:.3g}  "
                  f"F_taylor {f_tay[KFAC.index(k)]:.3g}  F_taylor_cond {f_tayc[KFAC.index(k)]:.3g}  F_same {f_same[j]:.3g}  like/F_taylor_cond {out['A90'][j]/f_tayc[KFAC.index(k)]:.3g}  "
                  f"like/F_same {out['A90'][j]/f_same[j]:.3g}  pmin/h {out['pmin_over_h'][j]:.1f} zoomfrac {out['zoom_frac'][j]:.2f} truth_in {out['truth_in'][j]:.0f}", flush=True)
        for j, n in enumerate(nd):
            if n in (0, nP): print(f"   n_phased {n}: like A90 {out['A90'][j]:.3g} islands {out['n_isl'][j]:.0f} F_same {f_same[j]:.3g} ratio {out['A90'][j]/f_same[j]:.3g} pmin/h {out['pmin_over_h'][j]:.1f}", flush=True)
        np.savez(os.path.join(F.OUT, f"taylor_like_src{i}{'_sky' if sky else ''}_b{budget:.0e}{SFX}.npz"), kfac=np.array(KFAC), nph=np.array(nph), f_taylor=f_tay,
                 f_taylor_cond=f_tayc, f_same=f_same, snr2p_ph=snr2p_ph, sphi1=sphi1, **out)
