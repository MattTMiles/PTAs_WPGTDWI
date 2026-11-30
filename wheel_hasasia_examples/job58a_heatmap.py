# ================= JOB 58a Part B -- certification on the map =========================================
# Controlled experiment (no skies).  N_s sources, one per bin, each with share beta of its bin:
#     z_k = e^{i kappa_k L_true} (1 + C_k),  C_k complex Gaussian with E|C_k|^2 = P = (1-beta)/beta
# ln-likelihood of the data given L: -sum_k |z_k - e^{i kappa_k L}|^2 / P = const + (2/P) sum_k Re(z_k e^{-i kappa_k L});
# prior N(0, sigma_d).  S(L) = (2/P) sum Re(z_k e^{-i kappa_k L}) - L^2/(2 sigma_d^2); posterior = exp(S)/sum exp(S): EXACT here.
# Frequencies log-uniform in 2-30 nHz per source per realisation; cos(mu) uniform in (-0.9, 0.9); kappa = 2 pi f (1-cos mu)/c,
# rounded to the FFT grid (the data are generated with the rounded kappa, so the statistic is exact for the data).
# Per realisation: right (|L_hat - L_true| <= 0.25 pc), p_peak (posterior mass within 0.25 pc of the tallest peak),
# margin (tallest peak minus the best value more than 0.25 pc away; job52_rest.py:25 definition).
#   python job58a_heatmap.py grid | rows | post
import os, sys, json, time, csv
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np, scipy.fft as sfft, multiprocessing as mp
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
C_PC_S = 9.715611890180196e-09; TW = 0.25
XS = np.geomspace(0.1, 300.0, 20); _lg = np.linspace(np.log(0.02/0.98), np.log(0.98/0.02), 20); BS = 1.0/(1.0+np.exp(-_lg))
NSL = (2, 4, 8, 12, 20, 30); NREAL = 2000; NW = int(os.environ.get("JOB58_NW", "4"))


def cell(args):
    Ns, sigd, beta, nreal, tag = args; P = (1-beta)/beta
    rg = np.random.default_rng([58, 1, Ns, int(round(1e6*sigd)), int(round(1e6*beta)), tag])
    right = np.zeros(nreal, bool); rightw = np.zeros(nreal, bool); pp = np.zeros(nreal); mg = np.zeros(nreal)
    for t in range(nreal):
        fk = 10**rg.uniform(np.log10(2e-9), np.log10(3e-8), Ns); mu = np.arccos(rg.uniform(-0.9, 0.9, Ns)); kap = 2*np.pi*fk*(1-np.cos(mu))/C_PC_S
        dL = min(0.05, (2*np.pi/kap.max())/6.0); N = int(2**np.ceil(np.log2(max(12.0*sigd/dL, 4096)))); dk = 2*np.pi/(N*dL)
        q = np.minimum(np.rint(kap/dk).astype(np.int64), N//2-1); kq = q*dk; M = min(int(np.floor(6*sigd/dL))+1, N); L0 = -3.0*sigd
        # the true distance is drawn ON the grid, from the Gaussian prior restricted to the grid (+-3 sigma): the discrete posterior
        # over grid points is then exact whatever the width of the likelihood peaks (grid step <= 0.05 pc << the 0.25 pc tolerance)
        Lgq = L0+dL*np.arange(M); cpr = np.cumsum(np.exp(-Lgq**2/(2*sigd**2))); it = int(min(np.searchsorted(cpr, rg.uniform()*cpr[-1]), M-1)); Lt = float(Lgq[it])
        z = np.exp(1j*kq*Lt)*(1+(rg.normal(0, 1, Ns)+1j*rg.normal(0, 1, Ns))*np.sqrt(P/2))
        W = (2.0/P)*np.conj(z)*np.exp(1j*kq*L0); arr = np.zeros(N, complex); np.add.at(arr, q, W)
        Lg = L0+dL*np.arange(M); S = sfft.ifft(arr, norm="forward", workers=1).real[:M]-Lg**2/(2*sigd**2)
        # one window for everything: grid points within w0 = floor(0.25 pc / step) of the tallest peak.  The posterior mass is
        # summed over exactly those points, and "right" (for the calibration check) asks whether the truth's nearest grid point
        # is one of them, so the certified probability and the outcome refer to the same event.
        i0 = int(np.argmax(S)); w = int(np.floor(TW/dL+1e-9)); lo = max(i0-w, 0); hi = min(i0+w+1, M)
        e = np.exp(S-S[i0]); pp[t] = e[lo:hi].sum()/e.sum(); right[t] = abs(Lg[i0]-Lt) <= TW
        rightw[t] = abs(it-i0) <= w
        mg[t] = S[i0]-max(S[:lo].max() if lo > 0 else -np.inf, S[hi:].max() if hi < M else -np.inf)
    out = dict(right=float(right.mean()))
    for p in (0.1, 0.01):
        c = pp >= 1-p; out[f"cert{p}"] = float(c.mean()); out[f"pur{p}"] = float(rightw[c].mean()) if c.any() else np.nan; out[f"purstrict{p}"] = float(right[c].mean()) if c.any() else np.nan; out[f"meanp{p}"] = float(pp[c].mean()) if c.any() else np.nan; out[f"ncert{p}"] = int(c.sum())
    # gate used on the skies: margin threshold for 90% purity on the first half, tested on the second half
    h = nreal//2; o = np.argsort(-mg[:h]); cum = np.cumsum(right[:h][o])/np.arange(1, h+1); ok = np.where((cum >= 0.90) & (np.arange(1, h+1) >= 20))[0]
    if len(ok): thr = mg[:h][o][ok[-1]]; s = mg[h:] >= thr; out.update(gate=float(s.mean()), gate_pur=float(right[h:][s].mean()) if s.any() else np.nan, gate_train=float((ok[-1]+1)/h))
    else: out.update(gate=0.0, gate_pur=np.nan, gate_train=0.0)
    out["right_and_cert0.1"] = float((right & (pp >= 0.9)).mean())
    return out


def cross_x(row, xs, level=0.9):
    for a in range(len(xs)-1):
        if row[a] >= level >= row[a+1]:
            f = (row[a]-level)/max(row[a]-row[a+1], 1e-9); return float(10**(np.log10(xs[a])+f*(np.log10(xs[a+1])-np.log10(xs[a]))))
    return np.nan


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    KEYS = ("purstrict0.1", "purstrict0.01", "meanp0.1", "meanp0.01", "right", "cert0.1", "cert0.01", "pur0.1", "pur0.01", "gate", "gate_pur", "ncert0.1", "ncert0.01", "right_and_cert0.1")
    if mode == "grid":
        pool = mp.get_context("fork").Pool(NW); G = {}
        for Ns in NSL:
            R = pool.map(cell, [(Ns, x, b, NREAL, 0) for b in BS for x in XS], chunksize=2)
            for k in KEYS: G[f"{k}|{Ns}"] = np.array([r[k] for r in R], float).reshape(20, 20)
            np.savez("job58a_data/heat_grid.npz", XS=XS, BS=BS, **G); print(f"  N_s = {Ns}: grid done, {time.time()-t0:.0f} s", flush=True)
        pool.close(); pool.join()
    elif mode == "rows":
        pool = mp.get_context("fork").Pool(NW); XR = np.geomspace(0.1, 300.0, 40); out = {}
        for Ns in (12, 4, 30):
            for b in (0.1, 0.2, 0.3, 0.5, 0.8):
                R = pool.map(cell, [(Ns, x, b, NREAL, 1) for x in XR], chunksize=1)
                d = {k: [r[k] for r in R] for k in KEYS}; d["x90"] = {k: cross_x(np.array(d[k], float), XR) for k in ("right", "cert0.1", "cert0.01", "gate")}; out[f"{Ns}|{b}"] = d
                print(f"  N_s = {Ns:2d}, beta = {b}: 90% right at {d['x90']['right']:.3g} pc; 90% certified (p = 0.1) at {d['x90']['cert0.1']:.3g} pc; (p = 0.01) at {d['x90']['cert0.01']:.3g} pc; gate at {d['x90']['gate']:.3g} pc   ({time.time()-t0:.0f} s)", flush=True)
                json.dump(dict(XR=XR.tolist(), rows=out), open("job58a_data/heat_rows.json", "w"))
        pool.close(); pool.join()
    print(f"TOTAL {time.time()-t0:.0f} s")
