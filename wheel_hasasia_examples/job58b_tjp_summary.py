"""JOB 58b Part D steps 4-6: tables, crossings, figure and CSV.  Reads job58b_data/tjp_c3_*.npz, tjp_c4_*.npz and the
Job 58a step-3 baseline job58a_data/tjp_step3_n100_L300_snr*_seed*_b1e+07.npz.  numpy + matplotlib, CPU.
`crossing` is job58a_tjp_summary.crossing (first N_dist at which the median area <= area(N_dist=0)/factor)."""
import os, glob, csv, sys, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "job58b_data"); DA = os.path.join(HERE, "job58a_data")
FIG = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures")
LAM_PC = 299792458.0 / 1e-8 / 3.0856775814913673e16
SNRS = (10, 20)
BUD = sys.argv[1] if len(sys.argv) > 1 else "1e+07"


def crossing(nd, med, fac):
    j = np.where(med <= med[0] / fac)[0]
    return int(nd[j[0]]) if len(j) else None


def cr(x): return "not reached" if x is None else str(x)


def g(x): return f"{x:.3g}"


def load(mode, snr):
    fs = sorted(glob.glob(os.path.join(D, f"tjp_{mode}_snr{snr}_id*_b{BUD}.npz")), key=lambda f: int(f.split("_id")[1].split("_")[0]))
    return [dict(np.load(f)) for f in fs], [int(f.split("_id")[1].split("_")[0]) for f in fs]


def series(ds, lab):
    """nd [K'], A [n, K'], isl [n, K'], rho2 of the known set [n, K'], pmin/h [n, K']; N_dist = 0 row prepended."""
    out = []
    for d in ds:
        m = d["lab"] == lab; z = np.where((d["sets"].sum(1) == 0))[0][0]
        k = np.concatenate([[z], np.where(m)[0]]) if 0 not in d["ndist"][m] else np.where(m)[0]
        n0 = np.array([np.sin(d["src"][0]) * np.cos(d["src"][1]), np.sin(d["src"][0]) * np.sin(d["src"][1]), np.cos(d["src"][0])])
        cmu = d["p_hats"] @ n0; per = LAM_PC / (d["L_pc"] * np.sqrt(np.clip(1 - cmu ** 2, 1e-12, None)))
        pm = np.array([np.inf if d["sets"][j].sum() == 0 else np.degrees(per[d["sets"][j] > 0].min()) / d["h_deg"] for j in k])
        out.append((d["ndist"][k] * (d["sets"][k].sum(1) > 0), d["A90"][k], d["n_isl"][k], d["sets"][k] @ d["rho2_p"], pm, d["truth_in"][k]))
    nd = out[0][0]
    return nd, *[np.array([o[i] for o in out]) for i in range(1, 6)]


def table(title, nd, A, isl, extra=None):
    med = np.median(A, 0); print(f"\n### {title}  ({A.shape[0]} cases)")
    print("| N_dist | area [deg2] median | min | max | islands median |" + (" 58a step 3 (300 pc) area | islands |" if extra else "") + "\n|---|---|---|---|---|" + ("---|---|" if extra else ""))
    for j, n in enumerate(nd):
        e = ""
        if extra:
            jj = np.where(extra[0] == n)[0]
            e = f" {g(np.median(extra[1][:, jj[0]]))} | {np.median(extra[2][:, jj[0]]):.0f} |" if len(jj) else " | |"
        print(f"| {n} | {g(med[j])} | {g(A[:, j].min())} | {g(A[:, j].max())} | {np.median(isl[:, j]):.0f} |" + e)
    c10, c1000 = crossing(nd, med, 10), crossing(nd, med, 1000)
    per = [[crossing(nd, a, f) for a in A] for f in (10, 1000)]
    rng = lambda p: "/".join(cr(x) for x in p)
    print(f"median: /10 at N_dist = {cr(c10)}, /1000 at {cr(c1000)}.  per case /10: {rng(per[0])};  /1000: {rng(per[1])}")
    return med, c10, c1000, per


def rho_at(nd, R, per):
    v = [R[i, list(nd).index(p)] for i, p in enumerate(per) if p is not None]
    return f"{np.median(v):.1f} [{np.min(v):.1f}, {np.max(v):.1f}] (n={len(v)})" if v else "-"


if __name__ == "__main__":
    rows = []; S = {}
    for snr in SNRS:
        print(f"\n\n================ SNR {snr} ================")
        # ---- baseline: 58a step 3 on the same seeds as the Change 3 runs
        d3, ids3 = load("c3", snr)
        if d3:
            base = [np.load(os.path.join(DA, f"tjp_step3_n100_L300_snr{snr}_seed{i}_b1e+07.npz")) for i in ids3]
            bnd = base[0]["nd"]; bA = np.array([b["A90"] for b in base]); bI = np.array([b["n_isl"] for b in base])
            m, c10, c1000, per = table(f"58a step 3 (all at 300 pc), same {len(ids3)} arrays (seeds {ids3}), SNR {snr}", bnd, bA, bI)
            S[("58a step 3: 100 psr at 300 pc", snr)] = (bnd, bA, bI)
            bR = np.array([np.concatenate([[0], np.cumsum(b["rho2_p"][b["order"]])])[bnd] for b in base])
            print("known-set pulsar-term SNR^2 at /10:", rho_at(bnd, bR, per[0]), " at /1000:", rho_at(bnd, bR, per[1]), " whole array:", g(np.median([b["rho2_p"].sum() for b in base])))
            for lab, name in (("rand", "random subset"), ("near", "nearest first")):
                nd, A, I, R, PM, TI = series(d3, lab)
                m, c10, c1000, per = table(f"CHANGE 3, real distances, {name}, SNR {snr}", nd, A, I, extra=(bnd, bA, bI))
                print("known-set pulsar-term SNR^2 at /10:", rho_at(nd, R, per[0]), " at /1000:", rho_at(nd, R, per[1]),
                      " whole array:", g(np.median([d["rho2_p"].sum() for d in d3])), f"| truth in set: {TI.mean():.3f}")
                print("finest fringe of the known set / grid step (median over arrays):", " ".join(f"{n}:{np.median(PM[:, j]):.1f}" for j, n in enumerate(nd) if n > 0))
                S[(f"Change 3: real distances, {name}", snr)] = (nd, A, I)
            print("grid step h [deg]:", " ".join(g(d["h_deg"]) for d in d3), "| L_pc median/min/max:", g(np.median([np.median(d["L_pc"]) for d in d3])),
                  g(min(d["L_pc"].min() for d in d3)), g(max(d["L_pc"].max() for d in d3)))
        # ---- Change 4
        d4, ids4 = load("c4", snr)
        if d4:
            names = dict(i="(i) best-timed first", ii="(ii) nearest first", rand="random order", pt="largest pulsar-term SNR^2 first")
            for lab in ("i", "ii", "rand", "pt"):
                nd, A, I, R, PM, TI = series(d4, lab)
                m, c10, c1000, per = table(f"CHANGE 4, real 135-pulsar array, {names[lab]}, SNR {snr}", nd, A, I)
                print("known-set pulsar-term SNR^2 at /10:", rho_at(nd, R, per[0]), " at /1000:", rho_at(nd, R, per[1]),
                      " whole array: median", g(np.median([d["rho2_p"].sum() for d in d4])), "range", g(min(d["rho2_p"].sum() for d in d4)), g(max(d["rho2_p"].sum() for d in d4)), f"| truth in set: {TI.mean():.3f}")
                print("finest fringe of the known set / grid step (median over sources):", " ".join(f"{n}:{np.median(PM[:, j]):.1f}" for j, n in enumerate(nd) if n > 0))
                S[(f"Change 4: {names[lab]}", snr)] = (nd, A, I)
            print(f"\n### CHANGE 4 ordering (iii): pulsars with sigma_d < lambda/(1 - cos xi), SNR {snr}")
            print("| source | RA [deg] | Dec [deg] | N_qual | area N_dist=0 [deg2] | area with those known [deg2] | ratio | islands | their pulsar-term SNR^2 | whole-array pulsar-term SNR^2 | grid step [deg] |\n|---|---|---|---|---|---|---|---|---|---|---|")
            q = []
            for d, i in zip(d4, ids4):
                k = np.where(d["lab"] == "iii")[0][0]; z = np.where(d["sets"].sum(1) == 0)[0][0]
                q.append((d["ndist"][k], d["A90"][z], d["A90"][k], d["n_isl"][k], d["sets"][k] @ d["rho2_p"]))
                print(f"| {i} | {np.degrees(d['src'][1]):.1f} | {90-np.degrees(d['src'][0]):.1f} | {d['ndist'][k]} | {g(d['A90'][z])} | {g(d['A90'][k])} | {g(d['A90'][z]/d['A90'][k])} | {d['n_isl'][k]:.0f} | {q[-1][4]:.2f} | {d['rho2_p'].sum():.1f} | {g(d['h_deg'])} |")
                rows.append(("Change 4: (iii) sigma_d < lambda/(1-cos xi)", snr, int(d["ndist"][k]), f"source {i}", d["A90"][k], d["A90"][k], d["A90"][k], d["n_isl"][k]))
            q = np.array(q)
            print(f"median N_qual {np.median(q[:,0]):.0f}; median area {g(np.median(q[:,2]))} [{g(q[:,2].min())}, {g(q[:,2].max())}] against {g(np.median(q[:,1]))} at N_dist=0; median ratio {g(np.median(q[:,1]/q[:,2]))} [{g((q[:,1]/q[:,2]).min())}, {g((q[:,1]/q[:,2]).max())}]")
            S[("iii", snr)] = q
            print("\nper-source top pulsar-term SNR^2 shares (fraction of the whole-array pulsar-term SNR^2 in the top 1, 3, 5 pulsars):")
            for d, i in zip(d4, ids4):
                r = np.sort(d["rho2_p"])[::-1]; print(f"  source {i}: {r[0]/r.sum():.2f} {r[:3].sum()/r.sum():.2f} {r[:5].sum()/r.sum():.2f}")
    # ---- CSV + figure
    for (name, snr), v in S.items():
        if name == "iii": continue
        nd, A, I = v
        for j, n in enumerate(nd):
            rows.append((name, snr, int(n), "median over cases", np.median(A[:, j]), A[:, j].min(), A[:, j].max(), np.median(I[:, j])))
    with open(os.path.join(FIG, "job58b_D_area_vs_ndist.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["series", "snr", "n_dist", "statistic", "area90_deg2", "area90_min_deg2", "area90_max_deg2", "islands"])
        for r in rows: w.writerow([r[0], r[1], r[2], r[3]] + [f"{x:.6g}" for x in r[4:]])
    sty = [("58a step 3: 100 psr at 300 pc", "#666666", "s", "--", "Job 58a step 3: 100 pulsars, all at 300 pc"),
           ("Change 3: real distances, random subset", "#257de0", "o", "-", "Change 3: 100 pulsars, real distances"),
           ("Change 4: (i) best-timed first", "#f47230", "D", "-", "Change 4 (i): real array, best-timed first"),
           ("Change 4: (ii) nearest first", "#00b894", "^", "-", "Change 4 (ii): real array, nearest first"),
           ("Change 4: random order", "#f2a600", "v", "-", "Change 4: real array, random order")]
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.2), sharey=True)
    for ax, snr in zip(axs, SNRS):
        for key, col, mk, ls, lab in sty:
            if (key, snr) not in S: continue
            nd, A, I = S[(key, snr)]; x = nd + 0.5
            ax.fill_between(x, A.min(0), A.max(0), color=col, alpha=0.13, lw=0)
            ax.plot(x, np.median(A, 0), ls, color=col, marker=mk, ms=5, lw=2, label=lab, mec="white", mew=0.6)
        if ("iii", snr) in S:
            q = S[("iii", snr)]
            ax.plot(q[:, 0] + 0.5, q[:, 2], "*", color="#191919", ms=11, mec="white", mew=0.6, ls="none", label=r"Change 4 (iii): $\sigma_d<\lambda/(1-\cos\xi)$, one star per source")
        ax.set_xscale("log"); ax.set_yscale("log")
        tk = [0, 1, 2, 4, 8, 16, 30, 60, 135]; ax.set_xticks([t + 0.5 for t in tk]); ax.set_xticklabels([str(t) for t in tk]); ax.minorticks_off()
        ax.set_xlabel(r"$N_{\rm dist}$ (pulsars with known distance)"); ax.set_title(f"whole-array signal-to-noise ratio {snr}", fontsize=11, color="#191919")
        ax.grid(True, color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    axs[0].set_ylabel(r"90% credible sky area [deg$^2$]")
    hd, lb = axs[1].get_legend_handles_labels()
    fig.legend(hd, lb, fontsize=9, frameon=False, loc="lower center", ncol=3)
    fig.suptitle("Sky area against number of known pulsar distances (lines: median; bands: full range over arrays or source positions)", fontsize=10.5, color="#191919")
    fig.tight_layout(rect=(0, 0.11, 1, 1)); fig.savefig(os.path.join(FIG, "job58b_D_area_vs_ndist.png"), dpi=170)
    print("\nwrote", os.path.join(FIG, "job58b_D_area_vs_ndist.png"), "and .csv")
