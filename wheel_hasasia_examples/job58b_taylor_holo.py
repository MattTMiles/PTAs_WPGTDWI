"""JOB 58b Part E step 3 input: average holodeck sky (200 realisations) as characteristic strain per 30-yr machine bin.
hc^2(bin) = <sum_i h_i^2 f_i T_OBS (discrete, after the upper-limit cut) + sea(bin)> over realisations r = 0..199.
Also the native holodeck numbers on the 45-yr bins: hc_bg^2 + sum hc_ss^2 (no cut), as a cross-check.
Compared with the power law hc = 3.07e-15 (f yr)^(-2/3).  Run: MPLBACKEND=Agg python job58b_taylor_holo.py (env discotech)."""
import os, json, numpy as np
import job50_common as C
C.J.load(verbose=False)
be = np.asarray(C.NS["bin_edges"]); T = float(C.NS["T_OBS"]); nb = len(be)-1
acc = np.zeros((200, nb)); acc_d = np.zeros((200, nb)); nat = []
for r in range(200):
    d = C.holodeck_load(r)
    k = np.digitize(d["f"], be)-1; ok = (k >= 0) & (k < nb)
    P0 = d["h"]**2*d["f"]*T
    acc_d[r] = np.bincount(k[ok], P0[ok], nb); acc[r] = acc_d[r]+d["sea"]
    ss = np.asarray(d["hc_ss"]).reshape(len(d["hc_bg"]), -1); nat.append(np.asarray(d["hc_bg"])**2+(ss**2).sum(-1))
    if r == 0: print("shapes", d["f"].shape, d["sea"].shape, np.asarray(d["hc_bg"]).shape, ss.shape, "T_OBS yr", T/C.NS.get("YR", 3.15576e7), "bin width*T", np.diff(be)[:3]*T, "n_above", d["n_above"], flush=True)
bc = 0.5*(be[1:]+be[:-1]); YR = 3.15576e7
hc2 = acc.mean(0); pl2 = (3.07e-15*(bc*YR)**(-2./3.))**2
fc45 = np.asarray(d["fcent"]); nat = np.array(nat); hc2n = nat.mean(0)
out = dict(f=bc.tolist(), hc2_mean=hc2.tolist(), hc2_median=np.median(acc, 0).tolist(), hc2_discrete_mean=acc_d.mean(0).tolist(), pl2=pl2.tolist(),
           f45=fc45.tolist(), hc2_native_mean=hc2n.tolist(), T_OBS=T)
for ft in (5e-9, 1e-8, 2e-8):
    j = np.argmin(abs(bc-ft)); j45 = np.argmin(abs(fc45-ft))
    # average over a +-20% band in f (weights hc^2 f^(4/3), flat for the power law) to tame single-bin scatter
    m = (bc > ft/1.2) & (bc < ft*1.2)
    rb = np.mean(hc2[m]/pl2[m])
    print(f"f {ft*1e9:.0f} nHz: bin f {bc[j]*1e9:.3f}  hc_mean {np.sqrt(hc2[j]):.3e}  hc_median {np.sqrt(np.median(acc[:, j])):.3e}  power law {np.sqrt(pl2[j]):.3e}  "
          f"ratio hc2 mean/pl {hc2[j]/pl2[j]:.3f}  band(+-20%, {m.sum()} bins) {rb:.3f}  median/pl {np.median(acc[:, j])/pl2[j]:.3f}  discrete share {acc_d.mean(0)[j]/hc2[j]:.2f}  "
          f"native45 f {fc45[j45]*1e9:.3f} ratio {hc2n[j45]/(3.07e-15*(fc45[j45]*YR)**(-2./3.))**2:.3f}", flush=True)
    out[f"ratio_{ft*1e9:.0f}"] = dict(bin=float(hc2[j]/pl2[j]), band=float(rb), median=float(np.median(acc[:, j])/pl2[j]))
json.dump(out, open("job58b_data/taylor_holo_sky.json", "w"))
