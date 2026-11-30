"""JOB 57 housekeeping, task 2 check: does the reference covariance grid (from 0.1/T) converge?  One pulsar (all 116 share TOAs and noise)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(_v, "3")
import numpy as np, hasasia.sensitivity as hsen, hasasia.sim as hsim
YR = 365.25*86400; T = 45.0; f1 = 1/(T*YR); A = float(np.load((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/job56_data/fitA_sky100.npy")))
rg = np.random.default_rng(777); c = rg.uniform(-1, 1); p = rg.uniform(0, 2*np.pi)
ev = np.geomspace(f1, 1e-7, 400); kmax = int(np.floor(1e-7/f1))
grids = {"0.1/T step 0.1/T": f1*np.arange(1, 10*kmax+1)/10.0, "0.02/T step 0.02/T": f1*np.arange(1, 50*kmax+1)/50.0, "0.5/T step 0.1/T": f1*np.arange(5, 10*kmax+1)/10.0,
         "1/T step 0.1/T": f1*np.arange(10, 10*kmax+1)/10.0, "1/T log400": ev, "2 nHz log300": np.geomspace(2e-9, 1e-7, 300)}
R = {}
for k, g in grids.items():
    ps = hsim.sim_pta(timespan=T, cad=365.25/14.0, sigma=1e-7, phi=np.array([p]), theta=np.array([np.arccos(c)]), A_gwb=A, freqs=g)
    R[k] = np.sqrt(hsen.Spectrum(ps[0], freqs=ev).S_I)
ref = R["0.02/T step 0.02/T"]; FQ = np.array([0.72, 0.8, 1, 1.5, 2, 2.3, 2.6, 3, 5, 10, 30, 60, 90])*1e-9
print("single-pulsar sqrt(S_I) relative to the covariance grid from 0.02/T, at", (FQ*1e9).tolist(), "nHz")
for k in grids: print(f"  {k:20s} " + " ".join(f"{np.interp(q, ev, R[k]/ref):6.3f}" for q in FQ) + f"   max |ratio-1| above 2 nHz: {np.max(np.abs(R[k]/ref-1)[ev >= 2e-9]):.3f}; over the whole grid: {np.max(np.abs(R[k]/ref-1)):.3f}")
