# JOB 67 step 5 -- signals off: fresh white series at the 14-day cadence through the exact transform; variance per bin against the fit's.
#   python job67_noise.py       (CPU, a few seconds).  Writes PAPER_figures/paper_v2/job67_noise_check.csv
import csv, numpy as np
YR = 3.15576e7; PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper_v2/"); ND = 2700; rows = []; rng = np.random.default_rng(6705)
for T in (20, 45):
    Ts = T*YR; nb = int(3.3e-8*Ts)+1; nt = int(round(Ts/(14*86400.0))); dt = Ts/nt; t = (np.arange(nt)-(nt-1)/2.0)*dt; fb = np.arange(1, nb+1)/Ts; cb = 2*np.pi*fb*np.sqrt(fb*Ts)
    sig0 = 100e-9; sig = sig0*np.sqrt(nt/(T*365.25/14.0)); Nb = 16*np.pi**2*sig0**2*Ts*fb**3/(T*365.25/14.0)          # job54_common.py:35 written out
    W = (2.0/nt)*cb[None, :]*np.exp(-1j*t[:, None]*2*np.pi*fb[None, :]); u = t/(Ts/2); Om = 2*np.pi/YR
    Mx = np.stack([np.ones(nt), u, u*u, np.cos(Om*t), np.sin(Om*t), np.cos(2*Om*t), np.sin(2*Om*t)], 1); W2 = W-Mx @ np.linalg.solve(Mx.T @ Mx, Mx.T @ W)
    r = rng.normal(0, sig, (ND, nt)); X = r @ W; X2 = r @ W2; v1 = (np.abs(X)**2).mean(0)/Nb; tr = (np.abs(W2)**2).sum(0)/(np.abs(W)**2).sum(0); kp = tr > 1e-3; v2 = (np.abs(X2)**2).mean(0)/(Nb*tr)
    cc = np.abs(np.corrcoef(np.concatenate([X.real, X.imag], 1).T)); np.fill_diagonal(cc, 0)
    print(f"{T} yr: n_t {nt}, spacing {dt/86400:.4f} d, {nb} bins, {ND} draws (expected scatter of a ratio {1/np.sqrt(ND):.3f})")
    print(f"   no timing model: variance / assumed, per bin: median {np.median(v1):.3f}, range {v1.min():.3f} to {v1.max():.3f}; largest |correlation| between any two bin components {cc.max():.3f}")
    print(f"   timing model:    variance / (assumed x fraction kept), bins kept: median {np.median(v2[kp]):.3f}, range {v2[kp].min():.3f} to {v2[kp].max():.3f}")
    print("   fraction of white-noise variance kept by the timing model, per bin:", np.round(tr, 3))
    for b in range(nb): rows.append([T, b+1, f"{fb[b]*1e9:.4f}", f"{v1[b]:.4f}", f"{tr[b]:.4f}", f"{v2[b]:.4f}" if kp[b] else "", int(kp[b])])
with open(PF+"job67_noise_check.csv", "w", newline="") as f:
    f.write(f"# Job 67 step 5: {ND} white-noise series (100 ns per epoch), exact transform at k/T; ratio of measured variance to the variance the fit assumes\n")
    csv.writer(f).writerows([["span_yr", "bin", "f_nHz", "variance_over_assumed_no_timing_model", "fraction_of_variance_kept_by_timing_model", "variance_over_assumed_with_timing_model", "bin_used_in_timing_model_fit"]]+rows)
