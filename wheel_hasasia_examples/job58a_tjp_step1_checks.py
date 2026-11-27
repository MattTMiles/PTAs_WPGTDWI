"""JOB 58a Part D step 1 checks (no island counting, so fast):
 (a) map resolution: N_side 280 instead of 70, nu = 8 (where the N_side=70 map is pixel-limited)
 (b) open choice: coherent map built with the full response (1 - P) instead of the pulsar term alone, N_side 70
 (c) open choice: p_max = value at the true source direction instead of the maximum pixel
usage: job58a_tjp_step1_checks.py"""
import os, time, numpy as np, healpy as hp
import job58a_tjp_step1 as T

def run(nside_map, nus, n_place, mode, seed=58100, nd_max=24):
    t0 = time.time(); npix = hp.nside2npix(nside_map)
    theta, phi = hp.pix2ang(nside_map, np.arange(npix))
    earth = np.stack(hp.pix2vec(20, np.arange(4800)), 1)
    inc = T.inc_map(earth, theta, phi, chunk=4000); inc_n = inc / inc.max()
    inc_true = T.inc_map(earth, np.array([T.SRC[0]]), np.array([T.SRC[1]]))[0] / inc.max()
    fs = np.zeros((len(nus), 2, 2, n_place, nd_max + 1))        # [nu, snr, pmax rule (pixel/true), place, N]
    for a, nu in enumerate(nus):
        rng = np.random.default_rng(seed + int(nu))
        for p in range(n_place):
            dp = T.iso_dirs(T.ND_MAX, rng)[:nd_max]              # same draws as run_full
            cum = np.cumsum(T.coh_terms(dp, float(nu), theta, phi, mode=mode), 1)
            ctrue = np.cumsum(T.coh_terms(dp, float(nu), np.array([T.SRC[0]]), np.array([T.SRC[1]]), mode=mode), 1)[0]
            for n in range(nd_max + 1):
                summed = inc_n if n == 0 else inc_n + cum[:, n - 1] / cum[:, n - 1].max()
                ptrue = inc_true if n == 0 else inc_true + ctrue[n - 1] / cum[:, n - 1].max()
                for b, snr in enumerate(T.SNRS):
                    fs[a, b, 0, p, n] = T.area_rule(summed, snr)[1]
                    fs[a, b, 1, p, n] = T.area_rule(summed, snr, pmax=max(ptrue, summed.max()))[1]
        print(f"nside {nside_map} mode {mode} nu {nu}: {time.time()-t0:.0f}s", flush=True)
        for b, snr in enumerate(T.SNRS):
            for r, nm in enumerate(("pmax=pixel", "pmax=true ")):
                A = 4 * np.pi * np.median(fs[a, b, r], 0) / snr * T.DEG2
                print(f"   SNR {snr:.0f} {nm} median area deg2, N=0..{nd_max}:", " ".join(f"{x:.3g}" for x in A), flush=True)
    np.savez(os.path.join(T.OUT, f"tjp_step1_check_ns{nside_map}_{mode}.npz"), f_sky=fs, nus=np.array(nus), nd=np.arange(nd_max + 1))

if __name__ == "__main__":
    run(70, (2, 4, 8), 24, "full")
    run(280, (8,), 8, "pterm")
