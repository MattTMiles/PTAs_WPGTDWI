# JOB 57 Part 0.1: how should the faint background ("sea") scale with the data span?
# Test: the same population split two ways (more or fewer sources drawn one by one, the rest in the sea).  The total
# power per bin of the fit must not depend on where the split is put.  Natural draw, seed 5100; spans 15, 45, 90 yr.
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "4"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import job50_common as C
C.J.load(verbose=False); NS = C.NS; T_OBS = NS["T_OBS"]; YR = NS["YR_S"]; be = NS["bin_edges"]; bc = NS["bin_cent"]
P = {}
for sh in (0.0, 0.8):
    f, h, mc, dl, S, nr = NS["draw_population"](seed=5100, split_shift=sh); P[sh] = (f, h**2*f*T_OBS, S)
    print(f"split shift {sh:+.1f} dex: {len(f)} discrete sources; sea / total power in 2-10 nHz: {S[(bc>=2e-9)&(bc<1e-8)].sum()/(S[(bc>=2e-9)&(bc<1e-8)].sum()+P[sh][1][(f>=2e-9)&(f<1e-8)].sum()):.3f}")
print("\nspan | total per-bin power, split +0.8 / split 0, median over bins 2-10 nHz: sea factor T_OBS/T (legacy) | sea factor 1 (fixed)")
for T in (15, 45, 90):
    Ts = T*YR; sc = Ts/T_OBS; fb = np.arange(int(2e-9*Ts)+1, int(1e-8*Ts)+1)/Ts; tot = {}
    for sh, (f, P0, S) in P.items():
        gE = np.zeros(len(fb))
        for lo in range(0, len(f), 4000): gE += (np.sinc((f[lo:lo+4000, None]-fb[None, :])*Ts)**2*P0[lo:lo+4000, None]).sum(0)
        sea = S[np.clip(np.digitize(fb, be)-1, 0, len(bc)-1)]
        tot[sh] = {k: gE*sc+sea*v for k, v in (("legacy", T_OBS/Ts), ("fixed", 1.0))}
    print(f"  {T:3d} yr ({len(fb)} bins) | {np.median(tot[0.8]['legacy']/tot[0.0]['legacy']):.3f} | {np.median(tot[0.8]['fixed']/tot[0.0]['fixed']):.3f}   (mean ratio: {np.mean(tot[0.8]['legacy'])/np.mean(tot[0.0]['legacy']):.3f} | {np.mean(tot[0.8]['fixed'])/np.mean(tot[0.0]['fixed']):.3f})")
