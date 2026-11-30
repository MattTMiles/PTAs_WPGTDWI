"""JOB 58b Part D steps 4-5 (CHANGE 3, CHANGE 4): 90% credible sky area and islands against N_dist.

Uses job58a_tjp_like.run_pass UNCHANGED (expected log-likelihood on the sky, unphased pulsars: pulsar-term phase
marginalised, phased pulsars coherent).  The only generalisation: instead of one phasing order whose prefixes are the
cases, the `order` argument carries a 0/1 matrix [K, P] (row k = the set of pulsars with known distance in case k), and
job58a_tjp_like.make_cases is replaced by a version that sums (coh - inc) over each row.  One pass then serves several
orderings on the same grid.  (run_pass's own `pmin_over_h` output is meaningless here; the summary recomputes it.)

  c3  CHANGE 3: the 100 isotropic pulsars of Job 58a step 3 (seeds 58000+sd), equal noise, source (pi/2, 0), but each
      pulsar's distance drawn with replacement from the 135 dist_pc of PAPER_figures/ipta_array.csv
      (np.random.default_rng(58400+sd).integers(0, 135, 100)).  Orders: the array order (= random subset, as 58a),
      and nearest first.
  c4  CHANGE 4: the real 135 pulsars: positions, distances, white noise sigma_a proportional to s14_us
      (job58b_common.load_array("own") re-implemented here to avoid its imports).  Source isrc of 8 isotropic draws
      (rng 58500), face-on, psi = 0, phase0 = 0.  Orders: (i) best-timed first (smallest s14_us), (ii) nearest first,
      (iii) the set {sigma_d < lambda / (1 - cos xi)}, a random order, and largest pulsar-term SNR^2 first.
SNR = whole-array timing-residual matched-filter SNR (Earth + pulsar terms), sum_a |r_a|^2 / sigma_a^2 = SNR^2,
as in job58a_tjp_like.h_for_snr.  f = 10 nHz, chirp mass 1 Msun.

usage: job58b_tjp_run.py c3|c4 SNR IDS [BUDGET]
"""
import os, sys, csv, time
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
import numpy as np, jax, jax.numpy as jnp
import job54_loc_core as C
import job58a_tjp_like as L

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "job58b_data")
CSV = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv")
LAM_PC = 299792458.0 / L.F_GW / 3.0856775814913673e16
ND3_RAND = list(L.ND_LIST)
ND3_NEAR = [1, 2, 4, 8, 12, 16, 20, 30, 40, 50]
ND4_I = [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25, 30, 40, 50, 60, 80, 100, 135]
ND4_II = ND4_I[1:]
ND4_R = [1, 2, 4, 8, 16, 30, 50, 80]
ND4_PT = [1, 2, 3, 4, 6, 8, 12, 16, 25, 40]


def make_cases_sets(labels):
    def cases(u, v, par):
        coh, inc, *_ = C.parts_fn(u, v, par)
        d = coh - inc
        return inc.sum(1)[None, :] + par["order"].astype(d.dtype) @ d.T
    return cases


L.make_cases = make_cases_sets


def load_array():
    R = list(csv.DictReader(open(CSV))); fl = lambda r, k: float(r[k]) if r[k] not in ("", None) else np.nan
    tres = np.array([fl(r, "white_rms_us") for r in R]); nt = np.array([fl(r, "n_toa") for r in R]); ts = np.array([fl(r, "tspan_yr") for r in R])
    s14 = tres / np.sqrt(nt * 14.0 / (ts * 365.25)); have = np.isfinite(s14); s14 = np.where(have, s14, np.nanmedian(s14))
    ra = np.radians([float(r["ra_deg"]) for r in R]); dec = np.radians([float(r["dec_deg"]) for r in R])
    p = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], 1)
    return dict(psr=[r["psr"] for r in R], p_hats=p, dist_pc=np.array([float(r["dist_pc"]) for r in R]),
                sig_pc=np.array([float(r["sigma_d_pc"]) for r in R]), s14_us=s14, s14_own=have)


def sources(n=8, seed=58500):
    rng = np.random.default_rng(seed)
    return np.arccos(rng.uniform(-1, 1, n)), rng.uniform(0, 2 * np.pi, n)


def prefix_sets(order, nds, P):
    M = np.zeros((len(nds), P), np.int64)
    for k, n in enumerate(nds):
        M[k, np.asarray(order)[:n]] = 1
    return M


def rho2_pulsar(arr, s, sig):
    par = C.sky_par(arr, s, L.F_GW, 1e-15, L.MC_SMALL); par["s2"] = jnp.asarray(sig ** 2)
    return np.asarray(C.parts_fn(jnp.zeros(1), jnp.zeros(1), par)[2][0])


def toas15():
    nt = int(15.0 * C.YR / (7.0 * 86400.0)); return np.linspace(0, 15.0 * C.YR, nt)


def run_c3(snr, sd, budget):
    a = load_array()
    arr = L.random_array(100, 300.0, 58000 + sd)
    pick = np.random.default_rng(58400 + sd).integers(0, 135, 100)
    arr["L_pc"] = a["dist_pc"][pick].copy()
    sig = np.full(100, C.SIGMA)
    o_rand = np.arange(100); o_near = np.argsort(arr["L_pc"], kind="stable")
    sets = np.concatenate([prefix_sets(o_rand, ND3_RAND, 100), prefix_sets(o_near, ND3_NEAR, 100)])
    lab = ["rand"] * len(ND3_RAND) + ["near"] * len(ND3_NEAR); nd = ND3_RAND + ND3_NEAR
    out = L.run_pass(arr, L.SRC_TJP, snr, sig, sets, nd_list=list(range(len(sets))), n_budget=budget, tag=f"c3 seed {sd}", verbose=False)
    out.update(sets=sets, lab=np.array(lab), ndist=np.array(nd), pick=pick, o_near=o_near, src=np.array([np.pi / 2, 0.0]))
    return out


def run_c4(snr, isrc, budget):
    a = load_array(); P = 135
    th, ph = sources()
    s = dict(theta=float(th[isrc]), phi=float(ph[isrc]), psi=0.0, cinc=1.0, phase0=0.0)
    arr = dict(p_hats=a["p_hats"], toas=toas15(), L_pc=a["dist_pc"].copy())
    sig = C.SIGMA * a["s14_us"] / 0.1
    n0 = C.frame(s["theta"], s["phi"])[0]; cxi = a["p_hats"] @ n0
    qual = a["sig_pc"] < LAM_PC / np.clip(1 - cxi, 1e-12, None)
    rho2 = rho2_pulsar(arr, s, sig)
    o_i = np.argsort(a["s14_us"], kind="stable"); o_ii = np.argsort(a["dist_pc"], kind="stable")
    o_r = np.random.default_rng(58600 + isrc).permutation(P); o_pt = np.argsort(-rho2, kind="stable")
    sets = np.concatenate([prefix_sets(o_i, ND4_I, P), prefix_sets(o_ii, ND4_II, P), qual[None, :].astype(np.int64),
                           prefix_sets(o_r, ND4_R, P), prefix_sets(o_pt, ND4_PT, P)])
    lab = ["i"] * len(ND4_I) + ["ii"] * len(ND4_II) + ["iii"] + ["rand"] * len(ND4_R) + ["pt"] * len(ND4_PT)
    nd = ND4_I + ND4_II + [int(qual.sum())] + ND4_R + ND4_PT
    out = L.run_pass(arr, s, snr, sig, sets, nd_list=list(range(len(sets))), n_budget=budget, tag=f"c4 src {isrc}", verbose=False)
    out.update(sets=sets, lab=np.array(lab), ndist=np.array(nd), qual=qual, cxi=cxi, o_i=o_i, o_ii=o_ii, o_r=o_r, o_pt=o_pt,
               src=np.array([s["theta"], s["phi"]]), s14_us=a["s14_us"], sig_pc=a["sig_pc"])
    return out


if __name__ == "__main__":
    mode = sys.argv[1]; snr = float(sys.argv[2]); ids = [int(x) for x in sys.argv[3].split(",")]
    budget = float(sys.argv[4]) if len(sys.argv) > 4 else 1e7
    for i in ids:
        fn = os.path.join(OUT, f"tjp_{mode}_snr{snr:.0f}_id{i}_b{budget:.0e}.npz")
        if os.path.exists(fn):
            continue
        t0 = time.time()
        out = (run_c3 if mode == "c3" else run_c4)(snr, i, budget)
        np.savez(fn, **out)
        print(f"{mode} snr {snr:.0f} id {i}: h {out['h_deg']:.2e} deg cells {out['n_cells']:.2e} mask {out['a_mask_deg2']:.0f} deg2 "
              f"t {time.time()-t0:.0f}s sum rho2_p {out['rho2_p'].sum():.1f} truth_in {out['truth_in'].min():.0f}", flush=True)
        for l in dict.fromkeys(out["lab"]):
            m = out["lab"] == l
            print(f"   [{l}] nd :", " ".join(str(x) for x in out["ndist"][m]))
            print(f"   [{l}] A90:", " ".join(f"{x:.3g}" for x in out["A90"][m]))
            print(f"   [{l}] isl:", " ".join(f"{x:.0f}" for x in out["n_isl"][m]), flush=True)
