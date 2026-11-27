"""JOB 58b Part E step 4 table from job58b_data/taylor_like_src*{tag}.npz (job58b_taylor_like.py).
usage: job58b_taylor_likepost.py TAG   (TAG e.g. _b2e+07, _sky_b2e+06, _b5e+06_fine)"""
import os, sys, glob, re, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "job58b_data")
tag = sys.argv[1]
fns = sorted(f for f in glob.glob(os.path.join(OUT, "taylor_like_src*.npz")) if re.fullmatch(r"taylor_like_src\d+" + re.escape(tag) + r"\.npz", os.path.basename(f)))
m = lambda x: f"{np.median(x):.3g} [{np.min(x):.2g}, {np.max(x):.2g}]"
L = [np.load(f) for f in fns]; kf = L[0]["kfac"]; res = {}
print(f"tag {tag}: {len(L)} sources; grid step {m([float(l['h_deg']) for l in L])} deg; cells {m([float(l['n_cells']) for l in L])}; time/source {m([float(l['t_total_s']) for l in L])} s")
print("factor | n_phased | SNR_P of phased | Fisher Taylor marg 90% | Fisher Taylor cond 90% | Fisher same-model 90% | likelihood 90% | like/F_cond | like/F_same | islands | truth-island deg2 | pmin/h | n(like/F_cond<2) | n(like/F_cond<3)")
for q, k in enumerate(kf):
    j = [list(l["nd"]).index(l["nph"][q]) for l in L]
    a = np.array([l["A90"][jj] for l, jj in zip(L, j)]); fc = np.array([l["f_taylor_cond"][q] for l in L]); ft = np.array([l["f_taylor"][q] for l in L])
    fs = np.array([l["f_same"][jj] for l, jj in zip(L, j)]); isl = np.array([l["n_isl"][jj] for l, jj in zip(L, j)]); ti = np.array([l["A_truth_isl"][jj] for l, jj in zip(L, j)])
    nph = np.array([l["nph"][q] for l in L]); sp = np.sqrt(np.array([l["snr2p_ph"][jj] for l, jj in zip(L, j)])); pm = np.array([l["pmin_over_h"][jj] for l, jj in zip(L, j)])
    print(f"{k:g} | {m(nph)} | {m(sp)} | {m(ft)} | {m(fc)} | {m(fs)} | {m(a)} | {m(a/fc)} | {m(a/fs)} | {m(isl)} | {m(ti)} | {m(pm)} | {int(np.sum(a/fc<2))} | {int(np.sum(a/fc<3))}")
    res[f"{k:g}"] = dict(nph=nph.tolist(), like=a.tolist(), f_cond=fc.tolist(), f_marg=ft.tolist(), f_same=fs.tolist(), islands=isl.tolist(), truth_island=ti.tolist(), pmin_over_h=pm.tolist(), snrP_phased=sp.tolist())
# per source: smallest n_phased from which like/F_cond stays below 2 (and 3)
for thr in (2.0, 3.0):
    first = []
    for l in L:
        r = np.array([l["A90"][list(l["nd"]).index(n)] for n in l["nph"]]) / l["f_taylor_cond"]; ok = r < thr
        idx = [q for q in range(len(kf)) if ok[q:].all()]
        first.append((float(kf[idx[0]]), int(l["nph"][idx[0]])) if idx else (np.nan, -1))
    print(f"per source, largest factor from which like/F_cond < {thr:g} holds (factor, n_phased):", first)
    res[f"first_follow_{thr:g}"] = first
for nm, jj in (("none phased", 0), ("all phased", -1)):
    a = np.array([l["A90"][jj] for l in L]); fs = np.array([l["f_same"][jj] for l in L]); print(f"{nm}: likelihood 90% {m(a)}, Fisher same-model {m(fs)}, ratio {m(a/fs)}")
json.dump(res, open(os.path.join(OUT, f"taylor_likepost{tag}.json"), "w"))
