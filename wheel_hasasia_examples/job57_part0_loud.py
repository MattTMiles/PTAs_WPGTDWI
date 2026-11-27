# JOB 57 Part 0.2: loudness of the 200 holodeck skies (unrescaled, CW upper-limit cut applied) beside NANOGrav 15 yr
import os, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "4"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import job50_common as C
C.J.load(verbose=False); NS = C.NS; YR = NS["YR_S"]; F_YR = NS["F_YR"]; T45 = 45*YR; be = NS["bin_edges"]; bc = NS["bin_cent"]; T_OBS = NS["T_OBS"]
HC = []; A = []; NSRC = []; NAB = []
for r in range(200):
    d = C.holodeck_load(r); e = d["e45"]; fc = 0.5*(e[1:]+e[:-1])
    b = np.digitize(d["f"], e)-1; s = np.zeros(len(fc)); np.add.at(s, b, d["h"]**2)
    HC.append(np.sqrt((s+d["s45"])*fc*T45))                 # hc^2 per 45-yr bin = sum h^2 f / df
    b30 = np.digitize(d["f"], be)-1; ok = (b30 >= 0) & (b30 < len(bc)); t30 = np.zeros(len(bc)); np.add.at(t30, b30[ok], (d["h"]**2*d["f"]*T_OBS)[ok])
    A.append(NS["fit_A"](t30+d["sea"])); NSRC.append(len(d["f"])); NAB.append(d["n_above"])
HC = np.array(HC); A = np.array(A)
An = []
for sd in range(5100, 5140):
    f, h, mc, dl, S, nr = NS["draw_population"](seed=sd); b30 = np.digitize(f, be)-1; ok = (b30 >= 0) & (b30 < len(bc)); t = np.zeros(len(bc)); np.add.at(t, b30[ok], (h**2*f*T_OBS)[ok]); An.append(NS["fit_A"](t+S))
print(f"holodeck, 200 skies: fit_A (1/yr, fitted 2-10 nHz, 30-yr bins) median {np.median(A):.3e} [16-84%: {np.percentile(A, 16):.3e}, {np.percentile(A, 84):.3e}]; discrete sources per sky {np.mean(NSRC):.0f}; removed by the CW upper limit per sky {np.mean(NAB):.2f} (max {max(NAB)})")
print(f"hand-built natural, 40 skies: fit_A median {np.median(An):.3e}; count scale to match holodeck: k = (A_holo/A_nat)^2 = {(np.median(A)/np.median(An))**2:.4f} (RATE_RESIDUAL 2.47 -> {2.47*(np.median(A)/np.median(An))**2:.3f})")
FS = json.load(open("job57_data/ng15_freespec_hc.json")) if os.path.exists("job57_data/ng15_freespec_hc.json") else None
print("\n f [nHz] (45-yr bin) | holodeck h_c median [16-84%] | NG15 power law 2.4e-15, gamma 13/3 | holodeck / power law" + (" | NG15 free spectrum (HD) nearest bin" if FS else ""))
out = dict(A=[float(np.median(A)), float(np.percentile(A, 16)), float(np.percentile(A, 84))], k_nat=float((np.median(A)/np.median(An))**2), rows={})
for fq in (2e-9, 4e-9, 6e-9, 1e-8, 2e-8):
    k = int(np.argmin(np.abs(fc-fq))); m, lo, hi = np.percentile(HC[:, k], [50, 16, 84]); pl = 2.4e-15*(fc[k]/F_YR)**(-2/3)
    print(f" {fc[k]*1e9:5.2f} | {m:.2e} [{lo:.2e}, {hi:.2e}] | {pl:.2e} | {m/pl:.2f}")
    out["rows"][f"{fq*1e9:g}"] = dict(f=float(fc[k]*1e9), hc=[float(m), float(lo), float(hi)], pl=float(pl))
np.savez("job57_data/part0_loud.npz", fc=fc, HC=HC, A=A)
json.dump(out, open("job57_data/part0_loud.json", "w"), indent=1)
