# ================= JOB 57 -- analysis, Parts 1 to 4 (tables, Figures P1, P1b, P2, P3 and their CSVs) ===============
# holodeck skies (unrescaled, CW upper-limit cut), corrected machine, enlarged candidate pool, sea scale fixed.
import os, sys, csv, json, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
import multiprocessing as mp
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import i0e, i1e, erf
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac, TW
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = {}
SPANS = [T for T in (45, 30, 20, 15) if os.path.exists(f"job57_data/run_joint_main_T{T}.pkl")]
R = {T: pickle.load(open(f"job57_data/run_joint_main_T{T}.pkl", "rb"))["rec"] for T in SPANS}
S = {T: pickle.load(open(f"job57_data/run_stat_main_T{T}.pkl", "rb"))["info"] for T in SPANS}
NL = (1, 3, 7, 12, 30, 100, 300, "all", "det", "detopt"); SIGS = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0)
LAB = {"det": "detectable set (strict)", "detopt": "detectable set (optimal combination)", "all": "every candidate"}
def W(name, header, rows):
    with open(PF+name, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(header); w.writerows(rows)
    print(f"   wrote PAPER_figures/{name} ({len(rows)} rows)")
def prep(rec):
    sky = np.array([r["sky"] for r in rec]); K = np.array([r["Kco|12"] for r in rec])
    cl = {"all": np.ones(len(rec), bool), "K<10": K < 10, "K10-60": (K >= 10) & (K < 60), "K60-600": (K >= 60) & (K < 600), "K>600": K >= 600}
    return sky, cl
def fr(rec, key, sky, m=None):
    return frac(~np.array([r[key] for r in rec]), np.ones(len(rec), bool) if m is None else m, sky)
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"

# =============================== Part 1 =========================================================================
print("================ Part 1: the curve ================")
rowsP1 = []; rowsP1b = []
for T in SPANS:
    rec = R[T]; sky, cl = prep(rec); nsk = len(np.unique(sky)); st = S[T]
    nd = np.array([int((d["arr_bg"] >= 3).sum()) for d in st]); no = np.array([int((d["arr_opt"] >= 3).sum()) for d in st]); nc = np.array([d["ncand"] for d in st])
    po = {c: float(np.mean(np.abs(np.array([r["Ltrue"] for r in rec])[m]) <= TW)) for c, m in cl.items()}
    print(f"\n-- span {T} yr: {nsk} skies, {len(rec)} pulsars; classes (K from the coarsest tooth of the 12 top-ranked binaries): " + ", ".join(f"{c} {int(m.sum())}" for c, m in cl.items()))
    print(f"   detectable set per sky: strict (arr_bg >= 3) median {np.median(nd):.0f} (10-90%: {np.percentile(nd, 10):.0f}-{np.percentile(nd, 90):.0f}; mean {nd.mean():.2f}; skies with none {int((nd == 0).sum())}); optimal (arr_bg_opt >= 3) median {np.median(no):.0f} ({np.percentile(no, 10):.0f}-{np.percentile(no, 90):.0f}; mean {no.mean():.2f}); candidates {nc.mean():.0f}")
    print(f"   prior only: " + ", ".join(f"{c} {v:.4f}" for c, v in po.items()))
    OUT[f"det|{T}"] = dict(strict=[float(np.median(nd)), float(np.percentile(nd, 10)), float(np.percentile(nd, 90)), float(nd.mean())], opt=[float(np.median(no)), float(np.percentile(no, 10)), float(np.percentile(no, 90)), float(no.mean())], ncand=float(nc.mean()), prior_only=po)
    xnum = {"all": float(nc.mean()), "det": float(np.median(nd)), "detopt": float(np.median(no))}
    for arm, alab in (("ref", "reference"), ("A", "earth_terms_removed")):
        for tl, tlab in (("t1", "x1"), ("t10", "x10"), ("tinf", "perfect")):
            for n in NL:
                k = f"w|{arm}|{n}|{tl}"
                if not all(k in r for r in rec): continue
                a = {c: fr(rec, k, sky, m) for c, m in cl.items()}
                row = [T, alab, tlab, n, f"{xnum.get(n, n):.1f}" if n in xnum else n] + [f"{v:.4f}" for c in cl for v in a[c][:3]] + [f"{a['all'][0]*79:.2f}"] + [f"{po[c]:.4f}" for c in cl]
                rowsP1b.append(row)
                if T == 45 and arm == "ref": rowsP1.append(row)
                OUT[f"{T}|{arm}|{n}|{tl}"] = {c: list(a[c][:3]) for c in cl}
                if tl == "t1" or n in (12, "det", "all"):
                    print(f"   {T} yr {alab:<19s} {tlab:<7s} N={str(n):>6s}: all {f3(a['all'])} | " + " | ".join(f"{c} {a[c][0]:.3f}" for c in list(cl)[1:]) + f" | {a['all'][0]*79:.1f} of 79")
hdr = ["span_yr", "arm", "timing", "N_known", "N_known_number"] + [f"frac_{c}{s}" for c in ("all", "Klt10", "K10to60", "K60to600", "Kgt600") for s in ("", "_lo95", "_hi95")] + ["pulsars_right_per_sky_of_79"] + [f"prior_only_{c}" for c in ("all", "Klt10", "K10to60", "K60to600", "Kgt600")]
W("job57_P1_curve.csv", hdr, rowsP1); W("job57_P1b_curve_by_span.csv", hdr, rowsP1b)
# Figure P1
if 45 in SPANS:
    rec = R[45]; sky, cl = prep(rec); o = OUT["det|45"]; fig, ax = plt.subplots(figsize=(6.6, 4.6)); Nn = (1, 3, 7, 12, 30, 100, 300); xa = o["ncand"]
    ax.axvspan(o["strict"][1], o["opt"][2], color="0.88", lw=0, label="detectable binaries per sky (10–90%, both definitions)")
    for tl, lab, col, mk in (("t1", "timing ×1", "#1f77b4", "o"), ("t10", "timing ×10 better", "#ff7f0e", "^"), ("tinf", "perfect timing", "#d62728", "v")):
        y = np.array([OUT[f"45|ref|{n}|{tl}"]["all"] for n in Nn+("all",)]); x = list(Nn)+[xa]
        ax.errorbar(x, y[:, 0], yerr=[y[:, 0]-y[:, 1], y[:, 2]-y[:, 0]], fmt=mk+"-", color=col, ms=4, capsize=2, lw=1.2 if tl == "t1" else 0.8, label=lab)
    for tok, mk in (("det", "s"), ("detopt", "D")):
        y = OUT[f"45|ref|{tok}|t1"]["all"]; x = o["strict"][0] if tok == "det" else o["opt"][0]
        ax.errorbar([x], [y[0]], yerr=[[y[0]-y[1]], [y[2]-y[0]]], fmt=mk, color="k", ms=6, capsize=2, label=LAB[tok]+" known")
    ax.axhline(o["prior_only"]["all"], color="k", ls=":", lw=1, label="prior only"); ax.set_xscale("log"); ax.set_ylim(0, None)
    ax.set_xlabel("number of binaries known exactly (last point: every candidate)"); ax.set_ylabel("fraction of pulsars with the right distance")
    s2 = ax.secondary_yaxis("right", functions=(lambda y: y*80, lambda y: y/80)); s2.set_ylabel("pulsars of 80"); ax.legend(fontsize=7, frameon=False, loc="upper left")
    plt.tight_layout(); plt.savefig(PF+"job57_P1_curve.png", dpi=180); plt.close()
    # Figure P1b
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.4)); cols = {45: "#1f77b4", 30: "#2ca02c", 20: "#ff7f0e", 15: "#d62728"}
    for T in SPANS:
        x = list(Nn)+[OUT[f"det|{T}"]["ncand"]]
        for arm, ls in (("ref", "-"), ("A", "--")):
            y = np.array([OUT[f"{T}|{arm}|{n}|t1"]["all"][0] for n in Nn+("all",)]); axs[0].plot(x, y, ls, marker="o", ms=3, color=cols[T], label=f"{T} yr" + (", Earth terms removed" if arm == "A" else ""))
    axs[0].set_xscale("log"); axs[0].set_xlabel("number of binaries known exactly"); axs[0].set_ylabel("fraction right, all pulsars"); axs[0].legend(fontsize=6.5, frameon=False, ncol=2)
    for c, col in (("K<10", "#2ca02c"), ("K10-60", "#1f77b4"), ("K60-600", "#ff7f0e"), ("K>600", "#d62728")):
        y = np.array([OUT[f"45|ref|{n}|t1"][c] for n in Nn+("all",)]); axs[1].errorbar(list(Nn)+[xa], y[:, 0], yerr=[y[:, 0]-y[:, 1], y[:, 2]-y[:, 0]], fmt="o-", ms=3, capsize=2, color=col, label=c.replace("K", "K ").replace("-", "–"))
    axs[1].set_xscale("log"); axs[1].set_xlabel("number of binaries known exactly"); axs[1].set_ylabel("fraction right, by prior class (45 yr, reference)"); axs[1].legend(fontsize=7, frameon=False)
    for n, col in ((12, "#1f77b4"), ("det", "k"), ("detopt", "0.5"), ("all", "#d62728")):
        for arm, ls in (("ref", "-"), ("A", "--")):
            axs[2].plot(SPANS, [OUT[f"{T}|{arm}|{n}|t1"]["all"][0] for T in SPANS], ls, marker="o", ms=4, color=col, label=f"{LAB.get(n, 'N = %s' % n)}" + (", Earth terms removed" if arm == "A" else ""))
    axs[2].set_xlabel("data span [yr]"); axs[2].set_ylabel("fraction right, all pulsars"); axs[2].set_yscale("log"); axs[2].legend(fontsize=6, frameon=False)
    plt.tight_layout(); plt.savefig(PF+"job57_P1b_curve_by_span.png", dpi=160); plt.close(); print("   wrote Figures P1, P1b")

rec = R[45]; sky, cl = prep(rec); one = np.ones(len(rec), bool)
# =============================== Part 2 =========================================================================
print("\n================ Part 2: prior width and certification (45 yr) ================")
pri = np.array([r["pri"] for r in rec]); Ltu = np.array([r["Ltrue"] for r in rec])/pri
def crossx(y, level):
    x = np.array(SIGS)
    for a in range(len(x)-1):
        if y[a] >= level >= y[a+1]:
            f = (y[a]-level)/max(y[a]-y[a+1], 1e-12); return float(10**(np.log10(x[a])+f*(np.log10(x[a+1])-np.log10(x[a]))))
    return float("nan")
po_s = [float(np.mean(np.abs(Ltu*s) <= TW)) for s in SIGS]; rows = [[s, f"{p:.4f}", f"{erf(0.25/(np.sqrt(2)*s)):.4f}"] for s, p in zip(SIGS, po_s)]
print("   prior only: " + "  ".join(f"{s:g} pc {p:.3f}" for s, p in zip(SIGS, po_s)) + f" | crosses 0.9/0.5/0.1 at {crossx(po_s, 0.9):.2f}/{crossx(po_s, 0.5):.2f}/{crossx(po_s, 0.1):.2f} pc")
SIGSETS = [("ref", 12), ("ref", "det"), ("ref", "all"), ("A", 12)]; FS = {}
for (v, n) in SIGSETS:
    F = np.array([fr(rec, f"w|{v}|{n}|t1|s{s:g}", sky)[:3] for s in SIGS]); FS[(v, n)] = F
    print(f"   {v:>3s} {LAB.get(n, 'N = %s' % n):<26s}: " + "  ".join(f"{s:g}: {f[0]:.3f}" for s, f in zip(SIGS, F)) + f" | crosses 0.9/0.5/0.1 at {crossx(F[:, 0], 0.9):.2f}/{crossx(F[:, 0], 0.5):.2f}/{crossx(F[:, 0], 0.1):.1f} pc")
    OUT[f"sig|{v}|{n}"] = dict(frac=F.tolist(), cross=[crossx(F[:, 0], x) for x in (0.9, 0.5, 0.1)])
    for i, s in enumerate(SIGS): rows[i] += [f"{x:.4f}" for x in F[i]]
W("job57_P2_prior_width.csv", ["prior_width_pc", "prior_only_measured", "prior_only_analytic"] + [f"{'reference' if v == 'ref' else 'earth_terms_removed'}_{n}{sfx}" for (v, n) in SIGSETS for sfx in ("", "_lo95", "_hi95")], rows)
fig, ax = plt.subplots(figsize=(6.4, 4.4))
for (v, n), col in zip(SIGSETS[:3], ("#1f77b4", "k", "#d62728")):
    F = FS[(v, n)]; ax.errorbar(SIGS, F[:, 0], yerr=[F[:, 0]-F[:, 1], F[:, 2]-F[:, 0]], fmt="o-", ms=4, capsize=2, color=col, label=LAB.get(n, f"{n} binaries") + " known")
ax.plot(SIGS, po_s, "k:", label="prior only"); ax.set_xscale("log"); ax.set_xlabel("prior width of every pulsar [pc]"); ax.set_ylabel("fraction of pulsars with the right distance")
for yy in (0.9, 0.5, 0.1): ax.axhline(yy, color="0.85", lw=0.6, zorder=0)
ax.legend(fontsize=8, frameon=False); plt.tight_layout(); plt.savefig(PF+"job57_P2_prior_width.png", dpi=180); plt.close()
print("   certification (Job 52 Part 3 gate, unchanged: train even skies, held out odd); largest 0.90-pure catalogue per sky of 79, and the fraction of it with K < 3")
def smooth7(y): return np.array([y[max(i-3, 0):i+4].mean() for i in range(len(y))])
G = np.arange(0.5, 100.01, 0.5); rowsG = []
def gate(mk, wk, Kk, lab, pw):
    tr = sky % 2 == 0; nho = len(np.unique(sky[~tr])); m = np.array([r[mk] for r in rec], float); ok = ~np.array([r[wk] for r in rec]); m = np.where(np.isfinite(m), m, -np.inf)
    K = np.array([r.get(Kk, np.nan) for r in rec], float)
    o = np.argsort(-m[tr]); okt = ok[tr][o]; mt = m[tr][o]; ps = smooth7(np.array([okt[:max(int(round(g/100*len(okt))), 1)].mean() for g in G]))
    if not (ps >= 0.90).any():
        print(f"      {pw:>9s} | {lab:<32s}: none (best smoothed train purity {ps.max():.3f}; ungated {ok[~tr].sum()/nho:.1f} right per sky)"); rowsG.append([pw, lab, 0, "", "", "", f"{ps.max():.3f}", f"{ok[~tr].sum()/nho:.2f}"]); OUT[f"gate|{pw}|{lab}"] = None; return
    gi = np.where(ps >= 0.90)[0][-1]; thr = mt[max(int(round(G[gi]/100*len(okt))), 1)-1]; sel = (~tr) & (m >= thr); pu = frac(ok, sel, sky); k3 = float(np.nanmean(K[sel] < 3)) if sel.sum() else float("nan")
    print(f"      {pw:>9s} | {lab:<32s}: {sel.sum()/nho:6.2f} per sky at purity {pu[0]:.3f} [{pu[1]:.3f}, {pu[2]:.3f}]; K < 3: {k3:.2f} of the catalogue (ungated {ok[~tr].sum()/nho:.1f} right per sky)")
    rowsG.append([pw, lab, f"{sel.sum()/nho:.3f}", f"{pu[0]:.3f}", f"{pu[1]:.3f}", f"{pu[2]:.3f}", f"{k3:.3f}", f"{ok[~tr].sum()/nho:.2f}"]); OUT[f"gate|{pw}|{lab}"] = dict(per_sky=float(sel.sum()/nho), purity=list(pu[:3]), k3=k3)
for (v, n) in [("ref", 12), ("ref", "det"), ("ref", "detopt"), ("ref", "all"), ("A", 12), ("A", "det")]:
    gate(f"m|{v}|{n}|t1", f"w|{v}|{n}|t1", f"Kco|{n}", f"{v}, {LAB.get(n, 'N = %s' % n)}", "census")
for s in SIGS:
    for (v, n) in SIGSETS: gate(f"m|{v}|{n}|t1|s{s:g}", f"w|{v}|{n}|t1|s{s:g}", f"Kco|{n}|s{s:g}", f"{v}, {LAB.get(n, 'N = %s' % n)}", f"{s:g} pc")
W("job57_P2_certification.csv", ["priors", "arm_and_known_set", "catalogue_pulsars_per_sky_of_79", "purity", "purity_lo95", "purity_hi95", "fraction_of_catalogue_K_lt_3_or_best_train_purity_if_none", "ungated_right_per_sky"], rowsG)

# =============================== Part 3 =========================================================================
print("\n================ Part 3: the mechanism (45 yr) ================")
def rice(beta):
    s2 = (1-beta)/beta; k = 1.0/s2; c = np.sqrt(np.pi*k)/2*(i0e(k/2)+i1e(k/2)); rg = np.random.default_rng(1)
    return float(c), float(np.sqrt(np.mean(np.angle(1+np.sqrt(s2/2)*(rg.normal(size=200000)+1j*rg.normal(size=200000)))**2)))
rowsJ = []; rowsH = []; hb = np.concatenate([[0], np.geomspace(1e-3, 1.0, 61)])
for sfx, lab in (("", "N = 12"), ("@det", "detectable set (strict)")):
    for st in ("on", "off"):
        bu = np.concatenate([r[f"d_bun_{st}{sfx}"] for r in rec if f"d_bun_{st}{sfx}" in r]).astype(float); dp = np.concatenate([r[f"d_dphi_{st}{sfx}"] for r in rec if f"d_dphi_{st}{sfx}" in r]).astype(float)
        q = np.percentile(bu, [10, 50, 90]); print(f"   share of its bin held by a known pulsar term, {lab}, retardation {st}: {len(bu)} pairs; 10/50/90% {q.round(4)}; above 0.1: {np.mean(bu > 0.1):.3f}; above 0.5: {np.mean(bu > 0.5):.3f}")
        OUT[f"share|{lab}|{st}"] = dict(n=int(len(bu)), q=q.tolist(), gt01=float(np.mean(bu > 0.1)), gt05=float(np.mean(bu > 0.5)))
        rowsH.append((lab, st, np.histogram(bu, bins=hb)[0]))
        be8 = np.quantile(bu, np.linspace(0, 1, 9)); be8[-1] += 1e-9; nin = 0
        for a, b in zip(be8[:-1], be8[1:]):
            m = (bu >= a) & (bu < b); bm = float(np.median(bu[m])); ex = [rice(x) for x in np.quantile(bu[m], np.linspace(0.05, 0.95, 10))]; c = np.cos(dp[m]); se = c.std()/np.sqrt(m.sum()); cex = float(np.mean([e[0] for e in ex]))
            nin += abs(c.mean()-cex) <= 2*se
            rowsJ.append([lab, st, f"{a:.5f}", f"{b:.5f}", f"{bm:.5f}", int(m.sum()), f"{c.mean():.4f}", f"{se:.4f}", f"{np.sqrt(np.mean(dp[m]**2)):.4f}", f"{cex:.4f}", f"{np.mean([e[1] for e in ex]):.4f}", f"{(c.mean()-cex)/se:.2f}"])
        print(f"      phase error against share, 8 equal-count bins: measured <cos dphi> within 2 standard errors of the exact (Rice) value in {nin} of 8")
        OUT[f"rice|{lab}|{st}"] = int(nin)
W("job57_P3_phase_error.csv", ["known_set", "retardation", "share_lo", "share_hi", "share_median", "n_pairs", "cos_dphi_measured", "cos_dphi_se", "rms_dphi_measured_rad", "cos_dphi_exact_rice", "rms_dphi_exact_rice_rad", "deviation_in_se"], rowsJ)
W("job57_P3_share_hist.csv", ["share_lo", "share_hi"] + [f"n_pairs_{l.replace(' ', '_')}_retardation_{s}" for l, s, _ in rowsH], [[f"{hb[k]:.5g}", f"{hb[k+1]:.5g}"] + [int(h[k]) for _, _, h in rowsH] for k in range(len(hb)-1)])
fig, ax = plt.subplots(figsize=(6.2, 4.4)); bx = np.geomspace(0.003, 0.99, 80); ax.plot(bx, [rice(x)[0] for x in bx], "k-", lw=1.2, label="exact (Rice)")
ax.plot(bx, np.exp(-(1-bx)/(2*bx)), color="0.6", ls="--", lw=1, label=r"Gaussian phase, $\sigma^2=(1-\beta)/\beta$")
for (lab, st, col, mk) in (("N = 12", "on", "#d62728", "o"), ("detectable set (strict)", "on", "#1f77b4", "s")):
    t = [r for r in rowsJ if r[0] == lab and r[1] == st]; ax.errorbar([float(r[4]) for r in t], [float(r[6]) for r in t], yerr=[2*float(r[7]) for r in t], fmt=mk, color=col, ms=4, capsize=2, label=f"measured, {lab} known (holodeck skies)")
ax.set_xscale("log"); ax.set_xlabel(r"share $\beta$ of its bin held by the known pulsar term"); ax.set_ylabel(r"$\langle\cos\delta\phi\rangle$"); ax.legend(fontsize=7.5, frameon=False)
plt.tight_layout(); plt.savefig(PF+"job57_P3_phase_error.png", dpi=180); plt.close()

# ---- 3.3 per-bin model fed the real shares -------------------------------------------------------------------
def dec(z, kap, w, sd, Lt):
    dL = min(0.05, (2*np.pi/float(kap.max()))/6.0); M = int(np.floor(6*sd/dL))+1; best = -np.inf; Lb = 0.0
    for c0 in range(0, M, 16384):
        L = -3*sd+dL*np.arange(c0, min(c0+16384, M)); Sx = (w[:, None]*np.real(z[:, None]*np.exp(-1j*kap[:, None]*L[None, :]))).sum(0)-L**2/(2*sd**2); k = int(np.argmax(Sx))
        if Sx[k] > best: best = Sx[k]; Lb = L[k]
    return abs(Lb-Lt) <= TW
def one_psr(q):
    r = rec[q]; rg = np.random.default_rng([57, 3, q]); kap = r["d_kap_on"]; b = np.clip(r["d_bun_on"].astype(float), 1e-9, 1-1e-9); n = len(kap); P = (1-b)/b
    C = (rg.normal(0, 1, n)+1j*rg.normal(0, 1, n))*np.sqrt(P/2); res = {}
    for tag, sd in [("census", float(r["pri"]))]+[(f"{s:g}", float(s)) for s in SIGS]:
        Lt = r["Ltrue"]/r["pri"]*sd; res[tag] = dec(np.exp(1j*kap*Lt)*(1+C), kap, 2.0/P, sd, Lt)
    return res
if __name__ == "__main__":
    pick = np.sort(np.random.default_rng(573).choice(len(rec), min(6000, len(rec)), replace=False))
    with mp.get_context("fork").Pool(int(os.environ.get("JOB57_NW", "8"))) as pool: MR = pool.map(one_psr, [int(q) for q in pick], chunksize=20)
    print(f"   per-bin model fed the real shares, tooth constants and offsets of {len(pick)} (pulsar, N = 12 known set) cases | sky result (same pulsars) | model | difference"); rows = []; worst = 0
    for tag in ["census"]+[f"{s:g}" for s in SIGS]:
        key = "w|ref|12|t1" if tag == "census" else f"w|ref|12|t1|s{tag}"; sk = float(np.mean([not rec[q][key] for q in pick])); md = float(np.mean([x[tag] for x in MR])); se = np.sqrt(max(md*(1-md), 1e-9)/len(pick)); worst = max(worst, abs(md-sk))
        print(f"      {tag:>7s} | {sk:.3f} | {md:.3f} +- {se:.3f} | {md-sk:+.3f}"); rows.append([tag, f"{sk:.4f}", f"{md:.4f}", f"{se:.4f}", f"{md-sk:+.4f}"])
    print(f"      largest |difference| {worst:.3f}"); OUT["model_worst"] = float(worst)
    W("job57_P3_per_bin_model.csv", ["prior_width_pc_or_census", "sky_fraction_right", "per_bin_model_fraction_right", "model_se", "model_minus_sky"], rows)

    # ---- 3.4 the running tally ---------------------------------------------------------------------------------
    print("   the running tally (fraction right, all pulsars [95%]; of 80)"); rows = []
    for n in (12, "det"):
        for order, s2, l2, l3 in (("background_first", "q2", "add the faint background", "add every other binary"), ("binaries_first", "q2s", "add every other binary", "add the faint background")):
            seq = [("1", "known binaries + timing noise only (quiet sky)", 45, f"w|q1|{n}|t1"), ("2", l2, 45, f"w|{s2}|{n}|t1"), ("3", l3, 45, f"w|off|{n}|t1"), ("4", "add the pulsar term's time delay (the reference)", 45, f"w|ref|{n}|t1"),
                   ("5", "timing x10 better", 45, f"w|ref|{n}|t10"), ("6", "perfect timing", 45, f"w|ref|{n}|tinf")] + [(f"7_{T}yr", f"{T}-year span (timing x1)", T, f"w|ref|{n}|t1") for T in (30, 20, 15) if T in SPANS]
            line = []
            for step, lab, T, key in seq:
                rr = R[T]; a = fr(rr, key, np.array([r["sky"] for r in rr])); rows.append([n, order, step, lab, T, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[0]*80:.2f}"]); line.append(f"{a[0]*80:.1f}")
            print(f"      {LAB.get(n, 'N = %s' % n):<26s} {order:<17s}: " + " -> ".join(line)); OUT[f"ladder|{n}|{order}"] = line
    W("job57_P3_running_tally.csv", ["known_set", "order", "step", "what_is_added", "span_yr", "frac_all", "frac_all_lo95", "frac_all_hi95", "count_of_80_pulsars"], rows)

    # =============================== Part 4 =====================================================================
    print("\n================ Part 4: the older, weaker pulsar term (45 yr) ================")
    for n in (12, "det", "all"):
        v = {a: fr(rec, f"w|{a}|{n}|t1", sky) for a in ("off", "ot", "fo", "ao", "ref")}; lo = v["ot"][0]-v["ref"][0]
        print(f"   {LAB.get(n, 'N = %s' % n):<26s}: " + "; ".join(f"{nm} {f3(v[a])}" for a, nm in (("off", "off"), ("ot", "others only"), ("fo", "frequency only"), ("ao", "amplitude only"), ("ref", "on"))) + f" | off/on {v['off'][0]/v['ref'][0]:.2f}; of the loss (others-only -> on): frequency only {(v['ot'][0]-v['fo'][0])/lo:.2f}, amplitude only {(v['ot'][0]-v['ao'][0])/lo:.2f}")
        OUT[f"split|{n}"] = {a: list(v[a][:3]) for a in v}
    pf = np.concatenate([r["d_pf"] for r in rec]); mv = np.concatenate([r["d_mov"] for r in rec])
    print(f"   N = 12 pairs: retarded / unretarded pulsar-term power 10/50/90% {np.percentile(pf, [10, 50, 90]).round(3)}; bins moved {np.percentile(mv, [10, 50, 90]).round(2)}")
    for st in ("on", "off"):
        c = np.concatenate([r[f"d_cmp_{st}"] for r in rec]).astype(float); tot = c.sum(1); q = lambda x: np.percentile(x, [10, 50, 90]).round(3)
        print(f"   what a known pulsar term competes with (N = 12, retardation {st}): pulsar terms of other binaries (+ half the faint background) {q((c[:, 1]+c[:, 2]+c[:, 3]/2)/tot)}; Earth terms (+ half) {q((c[:, 0]+c[:, 3]/2)/tot)}; faint background in all {q(c[:, 3]/tot)}; timing noise {q(c[:, 4]/tot)}; arrivals from > 1 bin higher {q(c[:, 1]/tot)}")
        OUT[f"cmp|{st}"] = dict(pulsar=q((c[:, 1]+c[:, 2]+c[:, 3]/2)/tot).tolist(), earth=q((c[:, 0]+c[:, 3]/2)/tot).tolist(), sea=q(c[:, 3]/tot).tolist(), timing=q(c[:, 4]/tot).tolist())
    Pon = np.array([r["b_PP_on"] for r in rec], float); Pof = np.array([r["b_PP_off"] for r in rec], float); fb = np.arange(1, Pon.shape[1]+1)/(45*365.25*86400)*1e9
    for cls, m in (("below 5 nHz", fb < 5), ("5-10 nHz", (fb >= 5) & (fb < 10)), ("10-20 nHz", (fb >= 10) & (fb < 20)), ("above 20 nHz", fb >= 20)):
        rp = Pon[:, m].sum(1)/Pof[:, m].sum(1); print(f"   pulsar-term power of all binaries, retarded / unretarded, {cls}: median over pulsars {np.median(rp):.3f} (10-90% {np.percentile(rp, 10):.3f}-{np.percentile(rp, 90):.3f})"); OUT[f"band|{cls}"] = float(np.median(rp))
    print("   shares against data span (machine runs):"); rows = []
    for T in sorted(SPANS):
        for sfx, lab in (("", "N = 12"), ("@det", "detectable set (strict)")):
            bu = np.concatenate([r[f"d_bun_on{sfx}"] for r in R[T] if f"d_bun_on{sfx}" in r]).astype(float)
            if len(bu) == 0: continue
            q = np.percentile(bu, [10, 50, 90]); print(f"      {T:3d} yr {lab:<24s}: {len(bu):6d} pairs; share 10/50/90% {q.round(4)}; above 0.1: {np.mean(bu > 0.1):.3f}"); rows.append([T, lab, len(bu)] + [f"{x:.5f}" for x in q] + [f"{np.mean(bu > 0.1):.4f}", f"{np.mean(bu > 0.5):.4f}"]); OUT[f"span_share|{T}|{lab}"] = q.tolist()
    for T in (100, 200):
        fn = f"job57_data/run_joint_main_S{T}.pkl"
        if os.path.exists(fn):
            rr = pickle.load(open(fn, "rb"))["rec"]; bu = np.concatenate([r["d_bun_on"] for r in rr]).astype(float); q = np.percentile(bu, [10, 50, 90]); mvv = np.concatenate([r["d_mov"] for r in rr])
            a = fr(rr, "w|ref|12|t1", np.array([r["sky"] for r in rr])); print(f"      {T:3d} yr N = 12 ({len(np.unique([r['sky'] for r in rr]))} skies): share 10/50/90% {q.round(4)}; fraction right {f3(a)}; bins moved median {np.median(mvv):.1f}")
            rows.append([T, "N = 12", len(bu)] + [f"{x:.5f}" for x in q] + [f"{np.mean(bu > 0.1):.4f}", f"{np.mean(bu > 0.5):.4f}"]); OUT[f"span_share|{T}|N = 12"] = q.tolist(); OUT[f"S{T}|ref|12"] = list(a[:3])
    W("job57_P4_share_vs_span.csv", ["span_yr", "known_set", "n_pairs", "share_p10", "share_median", "share_p90", "fraction_above_0.1", "fraction_above_0.5"], rows)
    json.dump(OUT, open("job57_data/analysis.json", "w"), indent=1); print("\nwrote job57_data/analysis.json")
