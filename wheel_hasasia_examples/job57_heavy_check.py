# JOB 57 addendum Part A: summary of a holodeck realisation set (strain, heaviest binaries, graininess)
#   JOB57_HOLO_DIR=<dir> python job57_heavy_check.py NREAL
import os, sys, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "2"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import job50_common as C
C.J.load(verbose=False); NS = C.NS; YR = NS["YR_S"]; F_YR = NS["F_YR"]; T45 = 45*YR; be = NS["bin_edges"]; bc = NS["bin_cent"]; T_OBS = NS["T_OBS"]
nr = int(sys.argv[1]); HC = []; A = []; M12 = []; N1 = []; N10 = []; S1 = []; S12 = []; FR = []
tau = 1000.0/NS["C_PC_S"]
for r in range(nr):
    d = C.holodeck_load(r); e = d["e45"]; fc = 0.5*(e[1:]+e[:-1]); nb = len(fc)
    b = np.digitize(d["f"], e)-1; p = d["h"]**2; s = np.zeros(nb); np.add.at(s, b, p); tot = s+d["s45"]
    HC.append(np.sqrt(tot*fc*T45))
    b30 = np.digitize(d["f"], be)-1; ok = (b30 >= 0) & (b30 < len(bc)); t30 = np.zeros(len(bc)); np.add.at(t30, b30[ok], (d["h"]**2*d["f"]*T_OBS)[ok]); A.append(NS["fit_A"](t30+d["sea"]))
    band = (d["f"] >= 2e-9) & (d["f"] <= 3e-8); ib = np.where(band)[0]; top = ib[np.argsort(-d["h"][ib])[:12]]
    mz = d["mc"][top]*(1+d["z"][top]); M12 += list(mz)
    tc = (5/256)*(C.TSUN*mz)**(-5/3)*(np.pi*d["f"][top])**(-8/3); FR += list((1+tau/tc)**(-3/8))
    sh = p/tot[b]; kb = (fc >= 2e-9) & (fc <= 3e-8)
    N1.append([(sh[b == k] > 0.01).sum() for k in np.where(kb)[0]]); N10.append([(sh[b == k] > 0.10).sum() for k in np.where(kb)[0]])
    S1.append([sh[b == k].max() if (b == k).any() else 0 for k in np.where(kb)[0]]); S12.append(p[top].sum()/tot[kb].sum())
HC = np.array(HC); q = lambda x, a: np.percentile(x, a)
print(f"{os.environ.get('JOB57_HOLO_DIR', 'standard')}: {nr} realisations; fit_A median {np.median(A):.3e} ({np.median(A)/2.4e-15:.2f} x 2.4e-15)")
print("  h_c / 15-yr power law at 2, 4, 6, 10, 20 nHz: " + ", ".join(f"{np.median(HC[:, int(np.argmin(np.abs(fc-x)))])/(2.4e-15*(fc[int(np.argmin(np.abs(fc-x)))]/F_YR)**(-2/3)):.2f}" for x in (2e-9, 4e-9, 6e-9, 1e-8, 2e-8)))
print(f"  redshifted chirp mass of the 12 loudest (2-30 nHz) per sky: median {np.median(M12):.2e} Msun (10-90% {q(M12, 10):.2e}-{q(M12, 90):.2e}); f_pulsar/f_earth after 1000 pc: median {np.median(FR):.3f} (10-90% {q(FR, 10):.3f}-{q(FR, 90):.3f})")
print(f"  per bin (2-30 nHz): loudest binary's share median {np.median(S1):.3f}; binaries above 1% of the bin: mean {np.mean(N1):.2f}; above 10%: mean {np.mean(N10):.2f}; 12 loudest hold {np.median(S12):.3f} of the band power")
json.dump(dict(A=float(np.median(A)), M12=[float(np.median(M12)), float(q(M12, 10)), float(q(M12, 90))], FR=[float(np.median(FR)), float(q(FR, 10)), float(q(FR, 90))], S1=float(np.median(S1)), N1=float(np.mean(N1)), N10=float(np.mean(N10)), S12=float(np.median(S12)),
               hc_ratio={f"{x*1e9:g}": float(np.median(HC[:, int(np.argmin(np.abs(fc-x)))])/(2.4e-15*(fc[int(np.argmin(np.abs(fc-x)))]/F_YR)**(-2/3))) for x in (2e-9, 4e-9, 6e-9, 1e-8, 2e-8)}),
          open(f"job57_data/heavycheck_{os.path.basename(os.environ.get('JOB57_HOLO_DIR', 'standard'))}.json", "w"), indent=1)
