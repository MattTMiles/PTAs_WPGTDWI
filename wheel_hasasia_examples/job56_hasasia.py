# JOB 56 Part A: hasasia sensitivity curve against number of pulsars with known distance
import os, csv, json, time
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import hasasia.sensitivity as hsen, hasasia.sim as hsim
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
YR = 365.25*86400; t0 = time.time()
# ---- array: same draws as job54_loc_core.build_all (positions prong2 build_array(116, seed 777); census distances seed 54) ----
rg = np.random.default_rng(777); ct = []; ph = []
for _ in range(116):
    c = rg.uniform(-1, 1); p = rg.uniform(0, 2*np.pi); ct.append(c); ph.append(p)
theta = np.arccos(np.array(ct)); phi = np.array(ph)
rows = list(csv.DictReader(open("job45_t2_parallax_census.csv"))); D = np.array([float(r["D_kpc"]) for r in rows])*1000.0
L = D[np.random.default_rng(54).integers(0, len(D), 116)]; order = np.argsort(L, kind="stable"); NP = 116
P0 = json.load(open("job56_data/part0.json"))
# background amplitude realised on natural sky 100 (fit_A), from the Part 0 script's per-sky values
A = float(np.load("job56_data/fitA_sky100.npy")) if os.path.exists("job56_data/fitA_sky100.npy") else None
assert A is not None
T = 45.0; freqs = np.geomspace(2e-9, 1e-7, 300)
psrs = hsim.sim_pta(timespan=T, cad=365.25/14.0, sigma=1e-7, phi=phi, theta=theta, A_gwb=A, freqs=freqs)
spec = [hsen.Spectrum(p, freqs=freqs) for p in psrs]
sc0 = hsen.DeterSensitivityCurve(spec, pulsar_term=False); sc1 = hsen.DeterSensitivityCurve(spec, pulsar_term=True)
Tspan = sc0.Tspan
# own effective noise: 1/S_eff = (2/5) sum_I w_I (T_I/Tspan)/S_I, w = 2 if the distance is known, 1 otherwise
tI = np.array([s.toas.max()-s.toas.min() for s in spec])/Tspan; SI = np.array([s.S_I for s in spec])
def seff(w): return 1.0/((2.0/5.0)*np.sum(w[:, None]*tI[:, None]/SI, axis=0))
d0 = np.max(np.abs(seff(np.ones(NP))/sc0.S_eff-1)); d1 = np.max(np.abs(seff(2*np.ones(NP))/sc1.S_eff-1))
print(f"hasasia {__import__('hasasia').__version__}; A_gwb (fit_A on natural sky 100) = {A:.3e}; Tspan {Tspan/YR:.2f} yr; n_toa {len(spec[0].toas)}")
print(f"check: own sum with all weights 1 vs hasasia pulsar_term=False: max |ratio-1| = {d0:.1e}; all weights 2 vs pulsar_term=True: {d1:.1e}")
assert d0 < 0.01 and d1 < 0.01
bar = 3.0; NK = (0, 10, 20, 40, 80, 116); CUR = {}
for n in NK:
    w = np.ones(NP); w[order[:n]] = 2.0; hc = np.sqrt(freqs*seff(w)); CUR[n] = bar*hc/np.sqrt(freqs*Tspan)
with open("talk_data/sensitivity_hasasia.csv", "w", newline="") as fh:
    w_ = csv.writer(fh); w_.writerow(["frequency_nHz", "n_known", "strain_at_snr3"])
    for n in NK: w_.writerows([[f"{f*1e9:.5f}", n, f"{h:.5e}"] for f, h in zip(freqs, CUR[n])])
# ---- binaries of natural sky 100 ----
S = np.load("job56_data/sky100_sources.npz"); f2, h2 = S["f"], S["h"]
ab = {n: h2 > np.interp(f2, freqs, CUR[n]) for n in NK}; inr = (f2 >= 2e-9) & (f2 <= 1e-7)
print("\n n_known | binaries above the curve, 2-16 nHz | 2-100 nHz | curve / none-known at 5, 10, 30 nHz")
for n in NK:
    r = CUR[n]/CUR[0]; print(f"  {n:4d} | {int((ab[n] & (f2 >= 2e-9) & (f2 <= 1.6e-8)).sum()):3d} | {int((ab[n] & inr).sum()):3d} | " + " / ".join(f"{np.interp(x, freqs, r):.3f}" for x in (5e-9, 1e-8, 3e-8)))
print("none-known / all-known at 5, 10, 30 nHz: " + " / ".join(f"{np.interp(x, freqs, CUR[0]/CUR[116]):.3f}" for x in (5e-9, 1e-8, 3e-8)))
print("none-known strain at SNR 3 at 5, 10, 30 nHz: " + " / ".join(f"{np.interp(x, freqs, CUR[0]):.2e}" for x in (5e-9, 1e-8, 3e-8)))
keep = np.where((f2 >= 2e-9) & (f2 <= 3.5e-8) & (h2 > 0.1*np.interp(f2, freqs, CUR[0])))[0]; keep = keep[np.argsort(f2[keep])]
with open("talk_data/sources_strain_full.csv", "w", newline="") as fh:
    w_ = csv.writer(fh); w_.writerow(["f_earth_nHz", "strain_amplitude"] + [f"above_n{n}" for n in NK])
    for q in keep: w_.writerow([f"{f2[q]*1e9:.5f}", f"{h2[q]:.5e}"] + [int(ab[n][q]) for n in NK])
print(f"wrote talk_data/sensitivity_hasasia.csv ({len(NK)*len(freqs)} rows), talk_data/sources_strain_full.csv ({len(keep)} rows); {time.time()-t0:.0f} s")
# Job 54 curve for comparison (version B, filter ii, machine timing, nearest-first, SNR 3)
j54 = [r for r in csv.DictReader(open("talk_data/sensitivity_vs_nph.csv")) if r["ordering"] == "nearest_first" and r["filter"] == "ii" and r["noise_version"] == "B_machine_timing" and r["source"] == "Mc_1e9_Msun"]
for n in (0, 116):
    x = np.array([float(r["frequency_nHz"]) for r in j54 if int(r["n_phased"]) == n])*1e-9; y = np.array([float(r["strain_at_snr10"]) for r in j54 if int(r["n_phased"]) == n])*0.3
    print(f"Job 54 (B) n = {n}: strain at SNR 3 at 5, 10, 30 nHz " + " / ".join(f"{np.interp(q, x, y):.2e}" for q in (5e-9, 1e-8, 3e-8)) + " ; hasasia / Job 54: " + " / ".join(f"{np.interp(q, freqs, CUR[n])/np.interp(q, x, y):.2f}" for q in (5e-9, 1e-8, 3e-8)))
