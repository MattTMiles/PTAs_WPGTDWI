# T1: compare a fresh job48b_results.npz with the tracked one (git HEAD) and print the knees by the old recipe (ratio of medians)
#   python t1_compare.py NEW.npz TRACKED.npz
import sys, numpy as np
new = np.load(sys.argv[1]); ref = np.load(sys.argv[2]); g = ref["grid"]; assert np.array_equal(new["grid"], g)
def knee(x, y, lev=0.5):
    for a in range(len(x)-1):
        if y[a] >= lev > y[a+1]:
            f = (y[a]-lev)/(y[a]-y[a+1]); return float(np.exp(np.log(x[a])+f*(np.log(x[a+1])-np.log(x[a]))))
    return np.nan
with np.errstate(all="ignore"):
    for k in ("B8", "B4", "B2", "B1", "SF"):
        cm = np.max(np.abs(new[k+"_CM"]-ref[k+"_CM"])/ref[k+"_CM"]); a, b = new[k+"_MM"], ref[k+"_MM"]; cn, cr = new[k+"_CM"][:, g-1], ref[k+"_CM"][:, g-1]
        m = np.isfinite(a) & np.isfinite(b); dn = new[k+"_nok"].astype(int)-ref[k+"_nok"].astype(int)
        kn = [knee(g, np.nan_to_num(np.nanmedian(d[k+"_MM"], 0))/np.median(d[k+"_CM"], 0)[g-1]) for d in (new, ref)]
        print(f"{k}: knee new {kn[0]:.1f} tracked {kn[1]:.1f} | conditional: largest relative difference {cm:.1e} | marginal: largest |difference| / conditional {np.max((np.abs(a-b)/cr)[m]):.1e}"
              f" ({m.sum()} of {np.isfinite(b).sum()} tracked finite values compared; finite in one file only: {int((np.isfinite(a) ^ np.isfinite(b)).sum())})"
              f" | Cholesky breakdown point: equal in {int((dn == 0).sum())}/{len(dn)} realisations, largest shift {int(np.abs(dn).max())} sources, new min/median {new[k+'_nok'].min()}/{int(np.median(new[k+'_nok']))}, tracked {ref[k+'_nok'].min()}/{int(np.median(ref[k+'_nok']))}")
