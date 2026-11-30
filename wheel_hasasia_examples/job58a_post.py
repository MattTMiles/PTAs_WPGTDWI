# JOB 58a Part B: grids, contours, table, figure (Letter Figure 3 candidate) + CSVs in PAPER_figures/
import os, json, csv
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter
from scipy.special import erf
from scipy.optimize import brentq
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/")
Z = np.load("job58a_data/heat_grid.npz"); XS, BS = Z["XS"], Z["BS"]; NSL = [n for n in (2, 4, 8, 12, 20, 30) if f"right|{n}" in Z.files]
Q = (("right", "right"), ("cert0.1", "certified_exact_p0.1"), ("cert0.01", "certified_exact_p0.01"), ("gate", "certified_gate_90pct"))
rows = []
for n in NSL:
    for iy, b in enumerate(BS):
        for ix, x in enumerate(XS):
            rows.append([n, f"{x:.5g}", f"{b:.5f}"] + [f"{Z[f'{k}|{n}'][iy, ix]:.4f}" for k, _ in Q] + [f"{Z[f'pur0.1|{n}'][iy, ix]:.4f}", f"{Z[f'pur0.01|{n}'][iy, ix]:.4f}", f"{Z[f'gate_pur|{n}'][iy, ix]:.4f}", int(Z[f"ncert0.1|{n}"][iy, ix]), int(Z[f"ncert0.01|{n}"][iy, ix])])
with open(PF+"job58a_cert_heatmap.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["N_s", "prior_width_pc", "beta"] + [f"frac_{nm}" for _, nm in Q] + ["purity_among_certified_p0.1", "purity_among_certified_p0.01", "purity_gate_heldout", "n_certified_p0.1_of_2000", "n_certified_p0.01_of_2000"]); w.writerows(rows)
lg = np.log(BS/(1-BS)); crow = []
fig0, ax0 = plt.subplots()
for n in NSL:
    for k, nm in Q:
        cs = ax0.contour(np.log10(XS), lg, uniform_filter(Z[f"{k}|{n}"], size=3, mode="nearest"), levels=[0.5, 0.9])
        for lev, segs in zip(cs.levels, cs.allsegs):
            for si, seg in enumerate(segs): crow += [[n, nm, lev, si, f"{10**p[0]:.5g}", f"{1/(1+np.exp(-p[1])):.5f}"] for p in seg]
plt.close(fig0)
with open(PF+"job58a_cert_contours.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["N_s", "quantity", "level", "segment", "prior_width_pc", "beta"]); w.writerows(crow)
# calibration check: among certified, fraction right must be >= 1 - p
print("== check: purity among exactly-certified pulsars (pooled over all cells of a panel; must be >= 1 - p)")
for n in NSL:
    for p in (0.1, 0.01):
        nc = Z[f"ncert{p}|{n}"]; pu = Z[f"pur{p}|{n}"]; m = nc > 0; tot = nc[m].sum(); pooled = (pu[m]*nc[m]).sum()/tot
        cells = m & (nc >= 200); worst = np.nanmin(pu[cells]) if cells.any() else np.nan
        print(f"   N_s = {n:2d}, p = {p}: certified {int(tot)} of {nc.size*2000}; fraction right among them {pooled:.4f} (required >= {1-p}); lowest cell with >= 200 certified: {worst:.3f}")
    g = Z[f"gate|{n}"]; gp = Z[f"gate_pur|{n}"]; mm = g > 0.01; print(f"   N_s = {n:2d}, gate: held-out purity, median over cells where it certifies > 1%: {np.nanmedian(gp[mm]):.3f} (10th percentile {np.nanpercentile(gp[mm], 10):.3f})")
# table from the dedicated rows
if os.path.exists("job58a_data/heat_rows.json"):
    R = json.load(open("job58a_data/heat_rows.json"))["rows"]; s_pr = brentq(lambda s: erf(0.25/(np.sqrt(2)*s))-0.9, 0.01, 10)
    print(f"\n== prior width [pc] at which 90% are right / certified (dedicated rows, 40 widths, 2000 realisations each); prior alone gives 90% right at {s_pr:.3f} pc")
    print("   N_s | beta | 90% right | 90% certified, exact p = 0.1 | ratio | exact p = 0.01 | gate")
    trow = []
    for key, d in R.items():
        n, b = key.split("|"); x = dict(d["x90"])
        for kk in x:
            if x[kk] != x[kk]: x[kk] = 999.0 if min(d[kk]) >= 0.9 else 0.0
        f = lambda v: "beyond 300" if v == 999.0 else ("below 0.1" if v == 0.0 else f"{v:.3g}")
        print(f"   {n:>3s} | {b} | {f(x['right'])} | {f(x['cert0.1'])} | {x['right']/x['cert0.1'] if 0 < x['cert0.1'] < 999 and 0 < x['right'] < 999 else float('nan'):.2f} | {f(x['cert0.01'])} | {f(x['gate'])}")
        trow.append([n, b, x["right"], x["cert0.1"], x["cert0.01"], x["gate"]])
    with open(PF+"job58a_cert_table.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["N_s", "beta", "width_90pct_right_pc", "width_90pct_certified_p0.1_pc", "width_90pct_certified_p0.01_pc", "width_90pct_certified_gate_pc"]); w.writerows(trow)
# figure: for each N_s, right (colour) with 0.9 contours of right, certified p=0.1, certified p=0.01, gate
dl = lg[1]-lg[0]; ye = np.concatenate([[lg[0]-dl/2], lg+dl/2]); lx = np.log10(XS); dx = lx[1]-lx[0]; xe = 10**np.concatenate([[lx[0]-dx/2], lx+dx/2])
yt = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98]); lt = np.log(yt/(1-yt))
fig, axs = plt.subplots(2, 3, figsize=(15, 8.6)); col = {"right": "k", "cert0.1": "#d62728", "cert0.01": "#ff7f0e", "gate": "#2ca02c"}; lab = {"right": "right", "cert0.1": "certified (exact, p = 0.1)", "cert0.01": "certified (exact, p = 0.01)", "gate": "certified (margin gate)"}
for ax, n in zip(axs.ravel(), NSL):
    pc = ax.pcolormesh(xe, ye, Z[f"cert0.1|{n}"], cmap="Blues", vmin=0, vmax=1, shading="flat")
    for k in ("right", "cert0.1", "cert0.01", "gate"):
        ax.contour(XS, lg, uniform_filter(Z[f"{k}|{n}"], size=3, mode="nearest"), levels=[0.9], colors=[col[k]], linewidths=1.5, linestyles="-" if k != "gate" else "--")
        ax.plot([], [], color=col[k], ls="-" if k != "gate" else "--", label="90%: "+lab[k])
    ax.set_xscale("log"); ax.set_yticks(lt); ax.set_yticklabels([f"{v:g}" for v in yt]); ax.set_ylim(ye[0], ye[-1]); ax.set_xlim(xe[0], xe[-1]); ax.set_title(f"$N_s$ = {n} binaries", fontsize=10)
    ax.axvline(brentq(lambda s: erf(0.25/(np.sqrt(2)*s))-0.9, 0.01, 10), color="0.4", ls=":", lw=1)
for ax in axs[1]: ax.set_xlabel(r"prior width $\sigma_d$ [pc]")
for ax in axs[:, 0]: ax.set_ylabel(r"$\beta$ = each binary's share of its bin")
axs[0, 0].legend(fontsize=7, frameon=True, loc="lower right")
fig.tight_layout(rect=(0, 0, 0.93, 1)); cax = fig.add_axes([0.945, 0.15, 0.012, 0.7]); fig.colorbar(pc, cax=cax, label="fraction certified (exact, p = 0.1)")
fig.savefig(PF+"job58a_cert_heatmap.png", dpi=160); print("\nwrote PAPER_figures/job58a_cert_heatmap.png, job58a_cert_heatmap.csv, job58a_cert_contours.csv" + (", job58a_cert_table.csv" if os.path.exists("job58a_data/heat_rows.json") else ""))
