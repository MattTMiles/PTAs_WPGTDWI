"""JOB 57 housekeeping, task 3: NANOGrav 15-yr free spectrum (ceffyl KDE product, Zenodo 21844115) as characteristic strain.
density.npy holds the NATURAL LOG of the pdf of log10(rho / s) per frequency bin (exp integrates to 1 on the grid);
rho is the rms timing residual per frequency bin, in seconds.  h_c(f) = sqrt(12 pi^2 f^3 T) * rho,  T = 1/f_1."""
import os, json, numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
OUTJ = "job57_data/ng15_freespec_hc.json"; assert not os.path.exists(OUTJ)
YR = 365.25*86400; FYR = 1/YR; A0 = 2.4e-15; EDGE = 0.5   # dex above the lower grid edge used to test for pile-up
Q = (0.16, 0.5, 0.84, 0.95)
out = {"formula": "h_c = sqrt(12 pi^2 f^3 T) * rho, rho = 10**log10rho [s] = rms residual in the bin, T = 1/f_1 (f_k = k/T)",
       "stored_quantity": "density.npy[0, k, :] = ln p(log10 rho_k) on log10rhogrid (ascending, -9 to -4); exp() integrates to 1 per frequency",
       "classification": f"upper_limit if the posterior mass within {EDGE} dex of the lower grid edge (log10rho < {-9+EDGE}) exceeds 5% (a flat prior alone would put 10% there); otherwise detection",
       "power_law_reference": "h_c = 2.4e-15 (f/yr^-1)^(-2/3)", "quantiles": "16, 50, 84 %; hc_95 = 95% upper limit"}
for v in ("hd", "hdonly", "cp"):
    d = f"data_ng15_freespec/{v}/"; fr = np.load(d+"freqs.npy"); g = np.load(d+"log10rhogrid.npy"); lp = np.load(d+"density.npy")[0]
    dg = g[1]-g[0]; p = np.exp(lp); norm = p.sum(1)*dg; T = 1/fr[0]
    assert np.all(np.diff(g) > 0) and np.allclose(norm, 1, atol=2e-3) and np.allclose(fr, np.arange(1, 31)*fr[0])
    cdf = np.cumsum(p, axis=1)*dg; cdf /= cdf[:, -1:]
    conv = np.sqrt(12*np.pi**2*fr**3*T); rowsj = []
    print(f"\n=== {v}: T = {T/YR:.3f} yr, ln-density min/max {lp.min():.1f}/{lp.max():.2f}, int exp = {norm.min():.4f}-{norm.max():.4f} ===")
    print("  k  f[nHz]  log10rho med [16, 84]      mode   h_c med [16, 84]                 h_c 95% UL  mass<-8.5  power law  hc/PL  class")
    for k in range(30):
        q16, q50, q84, q95 = (float(np.interp(q, cdf[k], g)) for q in Q); mode = float(g[np.argmax(p[k])])
        mlow = float(np.interp(-9+EDGE, g, cdf[k])); cls = "upper_limit" if mlow > 0.05 else "detection"
        pl = A0*(fr[k]/FYR)**(-2/3); h = lambda x: float(conv[k]*10**x)
        rowsj.append(dict(k=k+1, f_nHz=float(fr[k]*1e9), log10rho_median=q50, log10rho_16=q16, log10rho_84=q84, log10rho_mode=mode, hc_median=h(q50), hc_16=h(q16), hc_84=h(q84),
                          hc_95_upper=h(q95), mass_within_0p5dex_of_lower_edge=mlow, hc_powerlaw_2p4em15=float(pl), hc_median_over_powerlaw=h(q50)/float(pl), classification=cls))
        print(f" {k+1:2d} {fr[k]*1e9:6.2f}  {q50:7.3f} [{q16:7.3f}, {q84:7.3f}]  {mode:7.3f}  {h(q50):.2e} [{h(q16):.2e}, {h(q84):.2e}]  {h(q95):.2e}   {mlow:6.3f}   {pl:.2e}  {h(q50)/pl:5.2f}  {cls}")
    det = [r["k"] for r in rowsj if r["classification"] == "detection"]
    print(f"  detections: bins {det}")
    # power-law fit to the KDE product (marginals only, no inter-bin covariance), first NB bins
    res = {}
    for NB in (5, 14):
        la = np.linspace(-15.6, -13.4, 441); ga = np.linspace(0.5, 7, 261)
        ll = np.zeros((len(la), len(ga)))
        for k in range(NB):
            # rho^2 = A^2/(12 pi^2) (f/fyr)^-gamma fyr^-3 / T
            lr = la[:, None] + 0.5*(-ga[None, :]*np.log10(fr[k]/FYR) - 3*np.log10(FYR) - np.log10(12*np.pi**2*T))
            ll += np.interp(lr, g, lp[k], left=-1e3, right=-1e3)
        P = np.exp(ll-ll.max()); pa = P.sum(1); pg = P.sum(0); ca = np.cumsum(pa)/pa.sum(); cg = np.cumsum(pg)/pg.sum()
        j = int(np.argmin(np.abs(ga-13/3))); pf = np.exp(ll[:, j]-ll[:, j].max()); cf = np.cumsum(pf)/pf.sum()
        qa = lambda c, x, q: float(np.interp(q, c, x))
        res[f"first_{NB}_bins"] = dict(fixed_gamma_13over3_log10A=[qa(cf, la, .5), qa(cf, la, .05), qa(cf, la, .95)], free_gamma_log10A=[qa(ca, la, .5), qa(ca, la, .05), qa(ca, la, .95)],
                                      free_gamma_gamma=[qa(cg, ga, .5), qa(cg, ga, .05), qa(cg, ga, .95)], note="median, 5%, 95%; flat priors in log10A and gamma; product of per-bin KDE marginals; reference frequency 1/yr")
        r = res[f"first_{NB}_bins"]
        print(f"  power-law fit to KDE product, first {NB} bins: gamma=13/3: A = {10**r['fixed_gamma_13over3_log10A'][0]:.2e} (90%: {10**r['fixed_gamma_13over3_log10A'][1]:.2e}-{10**r['fixed_gamma_13over3_log10A'][2]:.2e});"
              f" free gamma: A = {10**r['free_gamma_log10A'][0]:.2e} (90%: {10**r['free_gamma_log10A'][1]:.2e}-{10**r['free_gamma_log10A'][2]:.2e}), gamma = {r['free_gamma_gamma'][0]:.2f} ({r['free_gamma_gamma'][1]:.2f}-{r['free_gamma_gamma'][2]:.2f})")
    out[v] = dict(T_yr=float(T/YR), bins=rowsj, detection_bins=det, powerlaw_fit_from_kde_product=res)
    # what the Job 56 attempt did: quantiles of the cumulative sum of the LN-density
    c = np.cumsum(lp[0]); c = c/c[-1]; bad = float(np.interp(0.5, c, g))
    print(f"  Job 56 attempt (cumsum of ln-density treated as a pdf), bin 1: 'median' log10rho = {bad:.3f} -> h_c = {conv[0]*10**bad:.2e}  (correct: {rowsj[0]['hc_median']:.2e})")
json.dump(out, open(OUTJ, "w"), indent=1); print("\nwrote", OUTJ)
