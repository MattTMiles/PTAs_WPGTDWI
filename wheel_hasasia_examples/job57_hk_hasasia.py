"""JOB 57 housekeeping, task 2: hasasia sensitivity curve recomputed with frequency grids that start at 1/T.
Same array / noise / weights as job56_hasasia.py (not edited). Variants separate the two places `freqs` enters:
  cov grid  -> hasasia.sim.sim_pta: the background covariance is a Riemann sum over this grid (sim.py:117-121, sensitivity.py:1036-1041)
  eval grid -> hasasia.sensitivity.Spectrum: the points at which N^-1(f) is evaluated (sensitivity.py:351, 388, 410; get_NcalInv 219-244)
"""
import os, csv, json, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "3")
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import hasasia.sensitivity as hsen, hasasia.sim as hsim
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
OUT = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/")
for f in ("job57_sensitivity_hasasia.csv", "job57_sensitivity_hasasia.png", "job57_sensitivity_hasasia_variants.csv"):
    assert not os.path.exists(OUT+f), f"refusing to overwrite {f}"
YR = 365.25*86400; t0 = time.time()
rg = np.random.default_rng(777); ct = []; ph = []
for _ in range(116):
    c = rg.uniform(-1, 1); p = rg.uniform(0, 2*np.pi); ct.append(c); ph.append(p)
theta = np.arccos(np.array(ct)); phi = np.array(ph)
rows = list(csv.DictReader(open("job45_t2_parallax_census.csv"))); D = np.array([float(r["D_kpc"]) for r in rows])*1000.0
L = D[np.random.default_rng(54).integers(0, len(D), 116)]; order = np.argsort(L, kind="stable"); NP = 116
A = float(np.load("job56_data/fitA_sky100.npy"))
T = 45.0; f1 = 1.0/(T*YR); bar = 3.0; NK = (0, 10, 20, 40, 80, 116)
print(f"hasasia {__import__('hasasia').__version__}; A_gwb = {A:.3e}; 1/T = {f1*1e9:.4f} nHz")
G_OLD = np.geomspace(2e-9, 1e-7, 300)
G_LOG = np.geomspace(f1, 1e-7, 400)
G_LIN = f1*np.arange(1, int(np.floor(1e-7/f1))+1)
G_WIDE = np.concatenate([f1*np.arange(1, 10)/10.0, f1*np.arange(10, 10*int(np.floor(1e-7/f1))+1)/10.0])   # multiples of 0.1/T from 0.1/T to 100 nHz
S = np.load("job56_data/sky100_sources.npz"); f2, h2 = S["f"], S["h"]

def curves(psrs, ev, lab):
    spec = [hsen.Spectrum(p, freqs=ev) for p in psrs]
    sc0 = hsen.DeterSensitivityCurve(spec, pulsar_term=False); Tspan = sc0.Tspan
    tI = np.array([s.toas.max()-s.toas.min() for s in spec])/Tspan; SI = np.array([s.S_I for s in spec])
    seff = lambda w: 1.0/((2.0/5.0)*np.sum(w[:, None]*tI[:, None]/SI, axis=0))
    d0 = np.max(np.abs(seff(np.ones(NP))/sc0.S_eff-1)); assert d0 < 0.01
    cur = {}
    for n in NK:
        w = np.ones(NP); w[order[:n]] = 2.0; cur[n] = bar*np.sqrt(ev*seff(w))/np.sqrt(ev*Tspan)
    print(f"[{lab}] eval grid {len(ev)} pts {ev[0]*1e9:.4f}-{ev[-1]*1e9:.2f} nHz; Tspan {Tspan/YR:.3f} yr; n_toa {len(spec[0].toas)}; own sum vs hasasia {d0:.1e}; min S_I>0: {bool((SI > 0).all())}; {time.time()-t0:.0f} s", flush=True)
    return cur

def counts(ev, cur, n):
    ab = h2 > np.interp(f2, ev, cur[n]); lo = max(2e-9, ev[0])
    return int((ab & (f2 >= lo) & (f2 <= 1.6e-8)).sum()), int((ab & (f2 >= lo) & (f2 <= 1e-7)).sum())

V = {}   # label -> (cov grid description, eval grid, curves)
def run(lab, cov, evs):
    psrs = hsim.sim_pta(timespan=T, cad=365.25/14.0, sigma=1e-7, phi=phi, theta=theta, A_gwb=A, freqs=cov)
    print(f"sim_pta with covariance grid '{lab}' ({len(cov)} pts, {cov[0]*1e9:.4f}-{cov[-1]*1e9:.2f} nHz): {time.time()-t0:.0f} s", flush=True)
    for elab, ev in evs: V[f"cov_{lab}__eval_{elab}"] = (ev, curves(psrs, ev, f"cov {lab} / eval {elab}"))
run("old2nHz_log300", G_OLD, [("old2nHz_log300", G_OLD), ("1overT_log400", G_LOG)])
run("1overT_log400", G_LOG, [("1overT_log400", G_LOG), ("old2nHz_log300", G_OLD)])
run("1overT_linear", G_LIN, [("1overT_linear", G_LIN), ("1overT_log400", G_LOG)])
run("0p1overT_linear", G_WIDE, [("1overT_log400", G_LOG), ("old2nHz_log300", G_OLD), ("1overT_linear", G_LIN)])

# ---- check the reproduction of the delivered Job 56 curve ----
old = list(csv.DictReader(open("talk_data/sensitivity_hasasia.csv")))
OLD = {n: np.array([float(r["strain_at_snr3"]) for r in old if int(r["n_known"]) == n]) for n in NK}; fo = np.array([float(r["frequency_nHz"]) for r in old if int(r["n_known"]) == 0])*1e-9
ev, cur = V["cov_old2nHz_log300__eval_old2nHz_log300"]
print(f"reproduction of talk_data/sensitivity_hasasia.csv: max |ratio-1| = {max(np.max(np.abs(cur[n]/OLD[n]-1)) for n in NK):.1e}")
print("\ncounts of sky-100 binaries above the curve (2-16 nHz | 2-100 nHz) and strain at SNR 3 for n_known = 0 at 0.8, 1, 1.5, 2, 2.3, 2.6, 3, 5, 10, 30 nHz")
FQ = np.array([0.8, 1, 1.5, 2, 2.3, 2.6, 3, 5, 10, 30])*1e-9
for k, (ev, cur) in V.items():
    c0, c1 = counts(ev, cur, 0), counts(ev, cur, 116)
    s = " ".join(f"{np.interp(q, ev, cur[0]):.2e}" if ev[0] <= q*1.0001 else "   --   " for q in FQ)
    print(f"  {k:48s} n=0: {c0[0]:3d} | {c0[1]:3d}   n=116: {c1[0]:3d} | {c1[1]:3d}   {s}")
print("\nall n_known, counts 2-16 | 2-100 nHz:")
for k in ("cov_old2nHz_log300__eval_old2nHz_log300", "cov_1overT_log400__eval_1overT_log400", "cov_1overT_linear__eval_1overT_linear", "cov_0p1overT_linear__eval_1overT_log400"):
    ev, cur = V[k]; print(f"  {k:48s} " + "  ".join(f"n={n}: {counts(ev, cur, n)[0]}|{counts(ev, cur, n)[1]}" for n in NK))
# ratios between variants on the common band
ref_ev, ref = V["cov_0p1overT_linear__eval_1overT_log400"]
print("\nratio to the reference (covariance grid from 0.1/T in steps of 0.1/T, evaluated on the 1/T log grid), n_known = 0, at the frequencies above:")
for k, (ev, cur) in V.items():
    print(f"  {k:48s} " + " ".join(f"{np.interp(q, ev, cur[0])/np.interp(q, ref_ev, ref[0]):6.3f}" if ev[0] <= q*1.0001 else "  --  " for q in FQ))
for k in ("cov_1overT_log400__eval_1overT_log400", "cov_old2nHz_log300__eval_old2nHz_log300"):
    ev, cur = V[k]; r = cur[0]/np.interp(ev, ref_ev, ref[0]); bad = ev[np.abs(r-1) > 0.05]
    print(f"  {k}: differs from the reference by more than 5% at {len(bad)} points" + (f", all below {bad.max()*1e9:.2f} nHz (lowest {bad.min()*1e9:.2f})" if len(bad) else ""))
np.savez("job57_data/hk_hasasia_variants.npz", **{f"{k}__f": v[0] for k, v in V.items()}, **{f"{k}__n{n}": v[1][n] for k, v in V.items() for n in NK})
json.dump({k: {str(n): counts(v[0], v[1], n) for n in NK} for k, v in V.items()}, open("job57_data/hk_hasasia_counts.json", "w"), indent=1)
print(f"saved job57_data/hk_hasasia_variants.npz, hk_hasasia_counts.json; {time.time()-t0:.0f} s")
