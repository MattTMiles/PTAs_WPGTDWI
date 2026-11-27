# JOB 56 Part 0: is the simulated background the right loudness?  (report only; nothing changed)
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, json
import job50_common as C
C.J.load(verbose=False); NS = C.NS
bc, be, T_OBS, F_YR, fit_A = NS["bin_cent"], NS["bin_edges"], NS["T_OBS"], NS["F_YR"], NS["fit_A"]
print(f"notebook: A_NG15 = {NS['A_NG15']:.2e}, RATE_RESIDUAL = {NS['RATE_RESIDUAL']}, T_OBS = {T_OBS/NS['YR_S']:.0f} yr, F_BEND = {NS['F_BEND']:.1e}; presentation-sky A_GWB = {NS['A_GWB']:.3e}")
HC = []; A = []; NSRC = []
for sd in range(5100, 5120):
    f, h, mc, dl, S, nrej = NS["draw_population"](seed=sd)
    b = np.digitize(f, be)-1; ok = (b >= 0) & (b < len(bc)); d = np.zeros(len(bc)); np.add.at(d, b[ok], (h**2*f*T_OBS)[ok])
    tot = d+S; HC.append(np.sqrt(tot)); A.append(fit_A(tot)); NSRC.append(len(f))
HC = np.array(HC); A = np.array(A)
fs = np.load("data_ng15_freespec/hd/freqs.npy"); grid = np.load("data_ng15_freespec/hd/log10rhogrid.npy"); den = np.load("data_ng15_freespec/hd/density.npy")
print("free spectrum on disk: freqs", fs.shape, "grid", grid.shape, "density", den.shape, "; first freqs nHz", (fs[:6]*1e9).round(2), "; span", 1/fs[0]/NS["YR_S"], "yr")
def fsq(k, q):   # quantile of log10 rho in bin k
    g = grid; p = den[0, k]
    c = np.cumsum(p); c = c/c[-1]; return np.interp(q, c, g)
Tng = 1/fs[0]
hc_fs = lambda k, q: np.sqrt(12*np.pi**2*fs[k]**3*(10**fsq(k, q))**2*Tng)
print(f"\nfit_A over the 20 natural skies (seeds 5100-5119): median {np.median(A):.3e}, 16-84% {np.percentile(A, 16):.3e}-{np.percentile(A, 84):.3e}; reference frequency 1/yr, fitted over bins with 2 nHz <= f < 10 nHz; sources per sky {np.mean(NSRC):.0f}")
print("\n f [nHz] | simulated h_c median [16-84%] (30-yr bin) | NG15 power law A=2.4e-15, gamma=13/3 | ratio | A=6.4e-15 f^-2/3 | NG15 free spectrum (HD) nearest bin: f, h_c median [16-84%] | ratio to free-spectrum median")
out = {}
for fq in (2e-9, 4e-9, 6e-9, 1e-8, 2e-8):
    k = int(np.argmin(np.abs(bc-fq))); m = np.median(HC[:, k]); lo, hi = np.percentile(HC[:, k], [16, 84])
    pl = 2.4e-15*(bc[k]/F_YR)**(-2/3); pl64 = 6.4e-15*(bc[k]/F_YR)**(-2/3); kk = int(np.argmin(np.abs(fs-fq))); a, b_, c = hc_fs(kk, 0.5), hc_fs(kk, 0.16), hc_fs(kk, 0.84)
    print(f" {bc[k]*1e9:5.2f} | {m:.2e} [{lo:.2e}, {hi:.2e}] | {pl:.2e} | {m/pl:.2f} | {pl64:.2e} | {fs[kk]*1e9:.2f} nHz: {a:.2e} [{b_:.2e}, {c:.2e}] | {m/a:.2f}")
    out[f"{fq*1e9:g}"] = dict(f=float(bc[k]*1e9), sim=[float(m), float(lo), float(hi)], pl=float(pl), fs=[float(a), float(b_), float(c)], fs_f=float(fs[kk]*1e9))
r = np.median(A)/2.4e-15
print(f"\nratio fit_A / 2.4e-15 = {r:.2f} in strain = {r**2:.1f} in power (= number of sources at fixed masses); RATE_RESIDUAL alone is x{NS['RATE_RESIDUAL']} in number")
json.dump(dict(A_median=float(np.median(A)), A16=float(np.percentile(A, 16)), A84=float(np.percentile(A, 84)), rows=out), open("job56_data/part0.json", "w"), indent=1)
