"""JOB 58a Part D: tables, factor-10 / factor-1000 crossings, figure and CSV for steps 1-3.
Reads job58a_data/tjp_step1_*.npz, tjp_step2_*.npz, tjp_step3_*.npz. Default python (numpy, matplotlib)."""
import os, glob, csv, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import gamma, pi

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "job58a_data")
FIG = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures")
DEG2 = (180 / np.pi) ** 2; SKY = 4 * np.pi * DEG2
SNRS = (10, 20)


def pct(A):
    return np.median(A, 0), np.percentile(A, 16, 0), np.percentile(A, 84, 0)


def crossing(nd, med, fac):
    j = np.where(med <= med[0] / fac)[0]
    return int(nd[j[0]]) if len(j) else None


def torus(n, snr):
    return 1.0 if n == 0 else 2 * pi ** (n / 2) / gamma(n / 2 + 1) * (n / snr) ** (n / 2) / (2 * pi) ** n


def load_step1_full(name="tjp_step1_full_ns70_pterm.npz"):
    d = np.load(os.path.join(OUT, name)); S = {}
    for a, nu in enumerate(d["nus"]):
        for b, snr in enumerate(d["snrs"]):
            A = 4 * np.pi * d["f_sky"][a, b] / snr * DEG2
            S[(int(nu), int(snr))] = dict(nd=d["nd"], A=A, isl=d["n_isl"][a, b])
    return S


def load_step1_flat():
    """nu=300 flat-sky model. Returns per SNR: measured patch fraction (median, 16, 84), N-ball formula, central-peak
    area, and the full-sky extrapolation area = (4 pi F + A_peak)/SNR, with F = measured fraction of the patch outside
    the central peak while that is resolved (> 3 x peak/patch), else the N-ball formula."""
    d = np.load(os.path.join(OUT, "tjp_step1_flat_physical.npz")); S = {}
    Lp2 = float(d["Lp"]) ** 2
    for b, snr in enumerate(d["snrs"]):
        f = d["f_patch"][b]; nd = d["nd"]
        med, lo, hi = pct(f)
        pk = np.nanmedian(d["peak_area_sr"][b], 0)
        pk[:2] = pk[2]                                           # N = 0, 1: no closed peak; placeholder
        ball = np.array([torus(int(n), snr) for n in nd])
        use_meas = med > 3 * pk / Lp2
        F = np.where(use_meas, med, ball); Flo = np.where(use_meas, lo, ball); Fhi = np.where(use_meas, hi, ball)
        pk0 = np.where(nd >= 2, pk, 0.0)
        A = (4 * np.pi * F + pk0) / snr * DEG2
        A[0] = SKY / snr
        S[int(snr)] = dict(nd=nd, f_med=med, f_lo=lo, f_hi=hi, ball=ball, peak_sr=pk, use_meas=use_meas, A=A,
                           A_lo=(4 * np.pi * Flo + pk0) / snr * DEG2, A_hi=(4 * np.pi * Fhi + pk0) / snr * DEG2,
                           isl=np.median(d["n_isl"][b], 0), n_sat=int(nd[np.where((4 * np.pi * F < pk) & (nd >= 2))[0][0]]),
                           A_floor=pk[-1] / snr * DEG2, Lp=float(d["Lp"]))
    return S


def load_step2(name):
    fn = os.path.join(OUT, f"tjp_step2_{name}.npz")
    if not os.path.exists(fn):
        return None
    d = np.load(fn); S = {}
    for b, snr in enumerate(d["snrs"]):
        A = d["A_above_deg2"][:, :, b] / snr
        isl = np.full(len(d["nd"]), np.nan)
        if d["n_isl"].size:
            for j, n in enumerate(d["isl_nd"]):
                isl[list(d["nd"]).index(n)] = np.median(d["n_isl"][:, j, b])
        S[int(snr)] = dict(nd=d["nd"], A=A, isl=isl, n_place=A.shape[0])
    return S


def load_step3(n_psr=100, L=300):
    S = {}
    for snr in SNRS:
        fs = sorted(glob.glob(os.path.join(OUT, f"tjp_step3_n{n_psr}_L{L}_snr{snr}_seed*_b1e+07.npz")))
        if not fs:
            continue
        ds = [np.load(f) for f in fs]
        S[snr] = dict(nd=ds[0]["nd"], A=np.array([d["A90"] for d in ds]), isl=np.array([d["n_isl"] for d in ds]),
                      truth_in=np.array([d["truth_in"] for d in ds]), pmin_over_h=np.array([d["pmin_over_h"] for d in ds]),
                      h_deg=np.array([d["h_deg"] for d in ds]), n_place=len(ds))
    return S


def table(title, nd, A, isl, show=None):
    med, lo, hi = pct(A) if A.ndim == 2 else (A, A, A)
    im = np.nanmedian(isl, 0) if isl.ndim == 2 else isl
    print(f"\n### {title}")
    print("| N_dist | area [deg2] median | 16% | 84% | fraction of sky | islands (median) |\n|---|---|---|---|---|---|")
    for j, n in enumerate(nd):
        if show is not None and n not in show:
            continue
        print(f"| {n} | {med[j]:.3g} | {lo[j]:.3g} | {hi[j]:.3g} | {med[j]/SKY:.2e} | {'-' if np.isnan(im[j]) else f'{im[j]:.0f}'} |")
    c10, c1000 = crossing(nd, med, 10), crossing(nd, med, 1000)
    print(f"factor 10 below N_dist=0 first at N_dist = {c10 if c10 is not None else 'not reached'}; "
          f"factor 1000 at N_dist = {c1000 if c1000 is not None else 'not reached'} (largest N_dist run: {nd[-1]})")
    return med, lo, hi, c10, c1000


if __name__ == "__main__":
    SHOW = list(range(0, 17)) + [20, 25, 30, 40, 50, 60, 80, 100]
    full = load_step1_full(); flat = load_step1_flat()
    s2 = {k: load_step2(k) for k in ("n100_nu309", "n4800_nu309", "n100_nu309_pterm", "n100_nu2", "n100_nu4", "n100_nu8", "n4800_nu2", "n4800_nu4", "n4800_nu8")}
    s3 = load_step3()
    series = {}
    for snr in SNRS:
        print(f"\n\n================ SNR {snr} ================")
        for nu in (2, 4, 8):
            r = full[(nu, snr)]
            m = table(f"Step 1 (as published), full sky, nu={nu}, SNR {snr}: diffraction formula (1/nu)^2/SNR^2 = {(1/nu)**2/snr**2*DEG2:.3g} deg2, "
                      f"one N_side=70 pixel/SNR = {SKY/58800/snr:.3g} deg2", r["nd"], r["A"], r["isl"], SHOW)
            series[(f"step1_fullsky_nu{nu}", snr)] = (r["nd"], *m[:3])
            sl = np.polyfit(r["nd"][0:4], np.log10(m[0][0:4]), 1)[0]
            print(f"slope over N_dist 0..3: {sl:.3f} dex per pulsar (their Eq. 8: {-0.5*np.log10(snr):.3f})")
        r = flat[snr]
        print(f"\n### Step 1 (as published), flat sky nu=300, SNR {snr}: patch {r['Lp']} rad square")
        print("| N_dist | fraction of patch above threshold: median | 16% | 84% | N-ball formula | used | full-sky area (4 pi F + peak)/SNR [deg2] | fraction of sky | islands in patch |\n|---|---|---|---|---|---|---|---|---|")
        for j, n in enumerate(r["nd"]):
            print(f"| {n} | {r['f_med'][j]:.3g} | {r['f_lo'][j]:.3g} | {r['f_hi'][j]:.3g} | {r['ball'][j]:.3g} | {'measured' if r['use_meas'][j] else 'formula'} | {r['A'][j]:.3g} | {r['A'][j]/SKY:.2e} | {r['isl'][j]:.0f} |")
        sel = (r["nd"] >= 1) & r["use_meas"]
        sl = np.polyfit(r["nd"][sel], np.log10(r["f_med"][sel]), 1)[0]
        print(f"slope of log10(fraction) vs N_dist over measured range N={r['nd'][sel][0]}..{r['nd'][sel][-1]}: {sl:.3f} dex per pulsar; "
              f"their Eq. 8 (1/SNR)^(N/2): {-0.5*np.log10(snr):.3f}")
        print(f"central peak area {r['peak_sr'][-1]:.3g} sr = {r['peak_sr'][-1]*DEG2*3600:.3g} arcmin2; floor area/SNR = {r['A_floor']:.3g} deg2 "
              f"(their formula (1/nu)^2/SNR^2 = {(1/300)**2/snr**2*DEG2:.3g} deg2); full-sky saturation (spurious area < central peak) at N_dist = {r['n_sat']}")
        print(f"factor 10: N_dist = {crossing(r['nd'], r['A'], 10)}; factor 1000: N_dist = {crossing(r['nd'], r['A'], 1000)}")
        series[("step1_flatsky_nu300_fullsky_extrap", snr)] = (r["nd"], r["A"], r["A_lo"], r["A_hi"])
        for k, lab in (("n4800_nu2", "N_psr=4800, nu=2"), ("n4800_nu4", "N_psr=4800, nu=4"), ("n4800_nu8", "N_psr=4800, nu=8"), ("n4800_nu309", "N_psr=4800, nu=309 (300 pc)"),
                       ("n100_nu2", "N_psr=100, nu=2"), ("n100_nu4", "N_psr=100, nu=4"), ("n100_nu8", "N_psr=100, nu=8"),
                       ("n100_nu309", "N_psr=100, nu=309 (300 pc)"), ("n100_nu309_pterm", "N_psr=100, nu=309, pulsar-term-only variant")):
            if s2[k] is None:
                continue
            r = s2[k][snr]
            m = table(f"Step 2 (one map, true share), {lab}, SNR {snr}, {r['n_place']} placements", r["nd"], r["A"], r["isl"], SHOW)
            series[(f"step2_{k}", snr)] = (r["nd"], *m[:3])
        if snr in s3:
            r = s3[snr]
            m = table(f"Step 3 (90% credible area, likelihood), N_psr=100 at 300 pc, timing SNR {snr}, {r['n_place']} arrays", r["nd"], r["A"], r["isl"], SHOW)
            series[("step3_like_n100_300pc", snr)] = (r["nd"], *m[:3])
            print(f"truth inside 90% set: {r['truth_in'].mean():.3f}; grid step {r['h_deg'].min():.2e}-{r['h_deg'].max():.2e} deg; finest fringe / step >= {np.min(r['pmin_over_h'][:, 1:]):.1f}")
    fs = sorted(glob.glob(os.path.join(OUT, "tjp_step3_n100_L300_snr10_seed*_ndfine.npz")))
    if fs:
        ds = [np.load(f) for f in fs]
        print("\n\n================ Step 3, SNR 10, finer N_dist list around the cliff ================")
        table(f"Step 3 (90% credible area), N_psr=100 at 300 pc, timing SNR 10, finer N_dist list, {len(fs)} arrays (same arrays)",
              ds[0]["nd"], np.array([d["A90"] for d in ds]), np.array([d["n_isl"] for d in ds]))
    # ---------------------------------------------------------------- figure + CSV
    INK, INK2 = "#191919", "#666666"
    PLOT = [("step1_fullsky_nu8", "Step 1: as published, full sky, nu=8", "#f2a600", "-"),
            ("step1_flatsky_nu300_fullsky_extrap", "Step 1: as published, flat sky nu=300, scaled to 4 pi", "#257de0", "-"),
            ("step2_n4800_nu309", "Step 2: one map, 4800 pulsars, nu=309", "#00b894", "-"),
            ("step2_n100_nu309", "Step 2: one map, 100 pulsars, nu=309", "#f47230", "-"),
            ("step3_like_n100_300pc", "Step 3: 90% credible area, 100 pulsars at 300 pc", "#6a4ce2", "-")]
    fig, axs = plt.subplots(1, 2, figsize=(11, 5.4), sharey=True)
    rows = []
    for ax, snr in zip(axs, SNRS):
        for key, lab, col, ls in PLOT:
            if (key, snr) not in series:
                continue
            nd, med, lo, hi = series[(key, snr)]
            if key.startswith("step1_fullsky"):
                nd, med, lo, hi = nd[:17], med[:17], lo[:17], hi[:17]
            ax.fill_between(nd, lo, hi, color=col, alpha=0.15, lw=0)
            ax.plot(nd, med, ls, color=col, lw=2, marker="o", ms=3.5, label=lab)
            rows += [[key, snr, int(n), a, b, c, a / SKY] for n, a, b, c in zip(nd, med, lo, hi)]
        g = np.arange(0, 17)
        ref = SKY / snr * (1.0 / snr) ** (g / 2)
        ax.plot(g, ref, ":", color=INK2, lw=1.2, label=r"their Eq. 8 slope: $(1/{\rm SNR})^{N_{\rm dist}/2}$, from 4$\pi$/SNR")
        rows += [["eq8_reference_slope", snr, int(n), a, np.nan, np.nan, a / SKY] for n, a in zip(g, ref)]
        ax.set_yscale("log"); ax.set_xscale("symlog", linthresh=16, linscale=2.2)
        ax.set_xticks([0, 2, 4, 6, 8, 10, 12, 14, 16, 30, 50, 100]); ax.set_xticklabels(["0", "2", "4", "6", "8", "10", "12", "14", "16", "30", "50", "100"])
        ax.set_xlim(0, 100); ax.set_ylim(1e-5, 1e4)
        ax.axvline(16, color=INK2, lw=0.6, ls="--"); ax.text(16.6, 3e3, "axis compressed", fontsize=7, color=INK2, va="center")
        ax.set_xlabel(r"number of pulsars with known distance, $N_{\rm dist}$", color=INK)
        ax.set_title(f"SNR {snr}", color=INK, fontsize=11)
        ax.grid(True, which="major", color="#e6e6e6", lw=0.6); ax.set_axisbelow(True); ax.tick_params(colors=INK2)
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    axs[0].set_ylabel("localisation area [deg$^2$]\n(steps 1-2: paper's threshold rule; step 3: 90% credible)", color=INK)
    hh, ll = axs[0].get_legend_handles_labels()
    fig.legend(hh, ll, fontsize=8, frameon=False, loc="lower center", ncol=3, labelcolor=INK)
    fig.suptitle("Sky area against number of known-distance pulsars: median and 16-84% over random placements", color=INK, fontsize=11)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, f"job58a_tjp_area_vs_ndist.{ext}"), dpi=200)
    with open(os.path.join(FIG, "job58a_tjp_area_vs_ndist.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["series", "snr", "N_dist", "area_median_deg2", "area_p16_deg2", "area_p84_deg2", "median_fraction_of_sky"]); w.writerows(rows)
