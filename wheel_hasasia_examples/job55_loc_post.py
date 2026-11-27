"""JOB 55 Part 3 post-processing: tables, numbers, figures."""
import numpy as np, os, glob, json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "job55_data")
NPH = [0, 1, 2, 3, 4, 6, 10, 20, 30, 40, 80, 116]; NN = len(NPH)
X0 = 0.45


def q3(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return [float("nan")] * 3 if len(x) == 0 else [float(np.median(x)), float(np.percentile(x, 16)), float(np.percentile(x, 84))]


def load(mode, snr):
    fs = sorted(glob.glob(os.path.join(D, "sky", f"{mode}_s???_snr{snr}.npz")))
    if not fs:
        return None
    o = {}
    for fn in fs:
        d = np.load(fn)
        for k in ("A90", "n_isl", "A_truth_isl", "zoom_frac", "n_base_members_out", "pmin_over_h", "truth_in", "max_rel", "rho2_p", "isrc", "h_deg", "n_cells"):
            o.setdefault(k, []).append(d[k])
    o = {k: np.array(v) for k, v in o.items()}
    res = o["pmin_over_h"] >= 4
    o["area_ok"] = res | (o["zoom_frac"] >= 0.9) | (o["n_base_members_out"] >= 1000)      # same rule as Job 54 (job54_loc_post.load_b)
    o["isl_ok"] = res | (o["n_base_members_out"] == 0)
    o["A"] = np.where(o["area_ok"], o["A90"], np.nan); o["isl"] = np.where(o["isl_ok"], o["n_isl"], np.nan)
    return o


def cross(A, fac):
    """n_ph at which A first falls to A[0]/fac; log-log interpolation (linear in n between 0 and 1)."""
    A = np.asarray(A, float); tgt = A[0] / fac
    for i in range(1, len(A)):
        if np.isfinite(A[i]) and A[i] <= tgt:
            j = i - 1
            while j > 0 and not np.isfinite(A[j]):
                j -= 1
            t = (np.log(A[j]) - np.log(tgt)) / (np.log(A[j]) - np.log(A[i]))
            return float(NPH[j] + t * (NPH[i] - NPH[j])) if NPH[j] == 0 else float(np.exp(np.log(NPH[j]) + t * (np.log(NPH[i]) - np.log(NPH[j]))))
    return float("nan")


def snr_stats(rho2):
    """rho2 [n_src, P] pulsar-term SNR^2 per pulsar."""
    r = np.sqrt(rho2); half = []
    for x in rho2:
        s = np.sort(x)[::-1]; half.append(int(np.searchsorted(np.cumsum(s), 0.5 * s.sum()) + 1))
    return dict(p10=float(np.median(np.percentile(r, 10, 1))), p50=float(np.median(np.percentile(r, 50, 1))), p90=float(np.median(np.percentile(r, 90, 1))),
                max=float(np.median(r.max(1))), n_half=q3(half), total_pterm_snr=float(np.median(np.sqrt(rho2.sum(1)))))


def fmt(v):
    return "–" if not np.isfinite(v[0]) else f"{v[0]:.3g} [{v[1]:.3g}, {v[2]:.3g}]"


def main():
    J = {}; md = []
    eq = {s: load("eq", s) for s in (10, 15, 20, 30, 50)}; un = load("uneq", 10)
    blk = lambda o, io: slice(io * NN, (io + 1) * NN)
    # ---------------- task 1
    if un is not None:
        e10 = eq[10]
        md.append(f"\n**Table 1. Unequal noise (30 ns – 1 us, log-uniform), array SNR 10, 10 nHz, {len(un['isrc'])} sources.** 90% area in deg^2, median [16th, 84th]; islands = median count (n.r. = not resolved).\n")
        md.append("| n_ph | equal noise, nearest | unequal, nearest | islands | unequal, best pulsar-term SNR | islands | truth-island area, best (deg^2) | unresolved near/best |")
        md.append("|---|---|---|---|---|---|---|---|")
        for j, n in enumerate(NPH):
            i1, i2 = q3(un["isl"][:, j])[0], q3(un["isl"][:, NN + j])[0]
            md.append(f"| {n if n < 116 else 'all'} | {fmt(q3(e10['A'][:, j])) if e10 is not None else '–'} | {fmt(q3(un['A'][:, j]))} | {'n.r.' if not np.isfinite(i1) else f'{i1:.0f}'} | "
                      f"{fmt(q3(un['A'][:, NN + j]))} | {'n.r.' if not np.isfinite(i2) else f'{i2:.0f}'} | {q3(np.where(un['isl_ok'][:, NN + j], un['A_truth_isl'][:, NN + j], np.nan))[0]:.3g} | "
                      f"{int((~un['area_ok'][:, j]).sum())}/{int((~un['area_ok'][:, NN + j]).sum())} |")
        J["uneq"] = dict(n_src=len(un["isrc"]), snr_stats=snr_stats(un["rho2_p"]),
                         n10_median_curve={o: cross(np.nanmedian(un["A"][:, blk(un, io)], 0), 10) for io, o in enumerate(("near", "best"))},
                         n1000_median_curve={o: cross(np.nanmedian(un["A"][:, blk(un, io)], 0), 1000) for io, o in enumerate(("near", "best"))},
                         n10_per_source={o: q3([cross(a, 10) for a in un["A"][:, blk(un, io)]]) for io, o in enumerate(("near", "best"))},
                         n1000_per_source={o: q3([cross(a, 1000) for a in un["A"][:, blk(un, io)]]) for io, o in enumerate(("near", "best"))},
                         max_rel=float(un["max_rel"].max()), h_deg=[float(un["h_deg"].min()), float(un["h_deg"].max())],
                         truth_in_frac=float(un["truth_in"].mean()), isl_resolved_best=[int(x) for x in un["isl_ok"][:, NN:].sum(0)],
                         gain_best={str(n): float(np.nanmedian(un["A"][:, NN]) / np.nanmedian(un["A"][:, NN + j])) for j, n in enumerate(NPH)},
                         gain_near={str(n): float(np.nanmedian(un["A"][:, 0]) / np.nanmedian(un["A"][:, j])) for j, n in enumerate(NPH)})
    # ---------------- task 2
    md.append("\n**Table 2. Equal noise, nearest-first, 10 nHz: median 90% area (deg^2) against n_ph and array SNR.**\n")
    md.append("| n_ph | " + " | ".join(f"SNR {s}" for s in eq if eq[s] is not None) + " |"); md.append("|---|" + "---|" * sum(v is not None for v in eq.values()))
    for j, n in enumerate(NPH):
        md.append(f"| {n if n < 116 else 'all'} | " + " | ".join(f"{np.nanmedian(eq[s]['A'][:, j]):.3g}" for s in eq if eq[s] is not None) + " |")
    md.append("\n**Table 2b. n_ph at which the area first falls 10x and 1000x below n_ph = 0** (log–log interpolation between run values; 'median curve' uses the median area over sources, 'per source' is median [16th, 84th] of the per-source crossings).\n")
    md.append("| array SNR | sources | per-pulsar pulsar-term SNR, 10/50/90% | pulsars holding half the pulsar-term SNR^2 | n_ph for 10x (median curve) | per source | n_ph for 1000x (median curve) | per source | 10x n_ph times (SNR/10)^2 | cases unresolved |")
    md.append("|---|---|---|---|---|---|---|---|---|---|")
    J["snr"] = {}
    for s in eq:
        o = eq[s]
        if o is None:
            continue
        A = o["A"][:, :NN]; st = snr_stats(o["rho2_p"])
        e = dict(n_src=len(o["isrc"]), stats=st, n10=cross(np.nanmedian(A, 0), 10), n1000=cross(np.nanmedian(A, 0), 1000),
                 n10_src=q3([cross(a, 10) for a in A]), n1000_src=q3([cross(a, 1000) for a in A]), unresolved=int((~o["area_ok"][:, :NN]).sum()),
                 isl_median=[q3(o["isl"][:, j])[0] for j in range(NN)], area_median=[float(x) for x in np.nanmedian(A, 0)], h_deg=[float(o["h_deg"].min()), float(o["h_deg"].max())],
                 max_rel=float(o["max_rel"].max()))
        J["snr"][str(s)] = e
        md.append(f"| {s} | {e['n_src']} | {st['p10']:.2f} / {st['p50']:.2f} / {st['p90']:.2f} | {st['n_half'][0]:.0f} | {e['n10']:.1f} | {fmt(e['n10_src'])} | {e['n1000']:.1f} | {fmt(e['n1000_src'])} | {e['n10'] * (s / 10) ** 2:.0f} | {e['unresolved']} |")
    ss = np.array([int(s) for s in J["snr"]]); n10 = np.array([J["snr"][str(s)]["n10"] for s in ss]); n1k = np.array([J["snr"][str(s)]["n1000"] for s in ss])
    if len(ss) > 2:
        J["snr_slope_n10"] = float(np.polyfit(np.log(ss), np.log(n10), 1)[0]); J["snr_slope_n1000"] = float(np.polyfit(np.log(ss), np.log(n1k), 1)[0])
    # ---------------- task 3
    o = eq[10]
    if o is not None and o["A"].shape[1] >= 6 * NN:
        md.append(f"\n**Table 3. Ordering: equal noise, SNR 10, 10 nHz, {len(o['isrc'])} sources.** Median 90% area (deg^2) for nearest-first and five random nested orderings (seeds 5500–5504).\n")
        md.append("| n_ph | nearest | random 1 | random 2 | random 3 | random 4 | random 5 | min–max of the five | max/min | cases unresolved (of 100) |"); md.append("|---|---|---|---|---|---|---|---|---|---|")
        J["ordering"] = {}
        for j, n in enumerate(NPH):
            if n > 40:
                continue
            m = [float(np.nanmedian(o["A"][:, io * NN + j])) for io in range(6)]
            J["ordering"][str(n)] = dict(nearest=m[0], random=m[1:], gain_random=[m[0] and float(np.nanmedian(o["A"][:, io * NN]) / m[io]) for io in range(1, 6)])
            md.append(f"| {n} | {m[0]:.3g} | " + " | ".join(f"{x:.3g}" for x in m[1:]) + f" | {min(m[1:]):.3g}–{max(m[1:]):.3g} | {max(m[1:]) / min(m[1:]):.2f} | {int((~o['area_ok'][:, NN:][:, [io * NN + j for io in range(5)]]).sum())} |")
        J["ordering_n10"] = [cross(np.nanmedian(o["A"][:, blk(o, io)], 0), 10) for io in range(6)]
    # ---------------- task 4
    J["profile"] = {}
    for s in (10, 20):
        fs = sorted(glob.glob(os.path.join(D, "profile", f"prof_s???_snr{s}.npz")))
        if not fs:
            continue
        P = [np.load(f) for f in fs]; k1 = P[0]["k1d"]; k2 = P[0]["k2d"]
        Ab = np.array([p["A_b"] for p in P]); Nb = np.array([p["N_b"] for p in P]); Af = np.array([p["A_b2f"] for p in P]); A2 = np.array([p["A_b2"] for p in P])
        ok = Nb >= 30
        e = dict(sources=[int(p["isrc"]) for p in P], k1d=k1.tolist(), k2d=k2.tolist(), sigma_lnf=q3([p["sigma_lnf"] for p in P]), sigma_lnMc=q3([p["sigma_lnMc"] for p in P]),
                 grid=[[int(p["nf"]), int(p["nq"]), int(p["nf1"])] for p in P], n_pts=int(P[0]["n_pts"]), N_b_pts_median=np.median(Nb, 0).tolist(),
                 A_b=[q3(np.where(ok[:, j], Ab[:, j], np.nan)) for j in range(len(k1))], A_b2f=[q3(Af[:, j]) for j in range(len(k1))], A_b2=[q3(A2[:, j]) for j in range(len(k2))],
                 ratio_f=[q3(np.where(ok[:, j], Af[:, j] / Ab[:, j], np.nan)) for j in range(len(k1))],
                 ratio_fm=[q3(np.where(ok[:, j], A2[:, j] / Ab[:, j], np.nan)) for j in range(len(k2))], n_ok=ok.sum(0).tolist(),
                 A_b2_over_A_b2_n0=[q3(A2[:, j] / A2[:, 0]) for j in range(len(k2))], t_s=[float(p["t_s"]) for p in P])
        if eq[s] is not None:      # MC (b) against the grid (b)
            g = eq[s]; gi = {int(i): r for i, r in zip(g["isrc"], g["A90"])}
            e["mc_over_grid_b"] = [q3([Ab[i, j] / gi[int(P[i]["isrc"])][NPH.index(int(k))] if ok[i, j] else np.nan for i in range(len(P))]) for j, k in enumerate(k1)]
        J["profile"][str(s)] = e
        md.append(f"\n**Table 4, SNR {s}.** 10 nHz, nearest-first, sources {e['sources']}. Areas from {e['n_pts']} weighted random sky points per source. (b): f and Mc at truth. (b2-f): maximised over f. (b2): maximised over f and Mc. Ratios are per source, median [16th, 84th].\n")
        md.append("| n_ph | (b) area, sampled (deg^2) | sampled (b) / grid (b) | (b2-f) / (b) | (b2) / (b) | (b2) area (deg^2) | sources with >= 30 points in the (b) set |"); md.append("|---|---|---|---|---|---|---|")
        for j, k in enumerate(k1):
            r2 = fmt(e["ratio_fm"][j]) if j < len(k2) else "not run"; a2 = fmt(e["A_b2"][j]) if j < len(k2) else "not run"
            md.append(f"| {k} | {fmt(e['A_b'][j])} | {fmt(e['mc_over_grid_b'][j]) if 'mc_over_grid_b' in e else '–'} | {fmt(e['ratio_f'][j])} | {r2} | {a2} | {e['n_ok'][j]} of {len(P)} |")
    open(os.path.join(D, "tables.md"), "w").write("\n".join(md)); json.dump(J, open(os.path.join(D, "numbers.json"), "w"), indent=1, default=float)
    print("\n".join(md)); print(json.dumps({k: J[k] for k in J if k not in ("profile",)}, default=float)[:6000])

    # ---------------- figures
    xs = np.array([X0 if n == 0 else n for n in NPH], float)
    def style(ax):
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(X0 * 0.8, 150)
        ax.set_xticks([X0, 1, 2, 3, 4, 6, 10, 20, 30, 40, 80, 116]); ax.set_xticklabels(["0", "1", "2", "3", "4", "6", "10", "20", "30", "40", "80", "all"])
        ax.minorticks_off(); ax.grid(True, color="#e4e3dc", lw=0.6); ax.set_axisbelow(True); ax.axvline(0.7, color="#c3c2b7", lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_xlabel("number of phased pulsars n_ph (of 116; sigma_L = 0.01 pc)")
    if un is not None:
        fig, ax = plt.subplots(figsize=(8.5, 5.6))
        series = [("equal 100 ns, nearest-first", eq[10]["A"][:, :NN] if eq[10] is not None else None, "#6b6a63", ":", "^"),
                  ("unequal noise, nearest-first", un["A"][:, :NN], "#2a78d6", "-", "o"), ("unequal noise, best pulsar-term SNR first", un["A"][:, NN:], "#eb6834", "-", "s")]
        for lab, A, col, ls, mk in series:
            if A is None:
                continue
            v = np.array([q3(A[:, j]) for j in range(NN)])
            ax.fill_between(xs, v[:, 1], v[:, 2], color=col, alpha=0.13, lw=0); ax.plot(xs, v[:, 0], ls, color=col, lw=2, marker=mk, ms=5, label=lab)
        a0 = np.nanmedian(un["A"][:, 0]); ax.axhline(a0 / 10, color="#8f8e84", lw=0.8, ls="--"); ax.text(60, a0 / 10 * 1.3, "10x below n_ph = 0", fontsize=8, color="#3d3d3a", ha="center")
        style(ax); ax.set_ylabel("90% sky area (deg$^2$)"); ax.legend(fontsize=8, frameon=False, loc="lower left")
        ax.set_title(f"10 nHz, array SNR 10, measure (b): unequal pulsar noise (30 ns – 1 us). Median and 16–84% over {len(un['isrc'])} sources.", fontsize=9, loc="left")
        fig.tight_layout(); fig.savefig(os.path.join(HERE, "job55_fig1_area_unequal_noise.png"), dpi=140); plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw=dict(width_ratios=[1.5, 1]))
    ramp = {10: "#9ec5f4", 15: "#6da7ec", 20: "#3987e5", 30: "#1c5cab", 50: "#0d366b"}
    for s in eq:
        if eq[s] is None:
            continue
        v = np.array([q3(eq[s]["A"][:, j] / eq[s]["A"][:, 0]) for j in range(NN)])
        axs[0].fill_between(xs, v[:, 1], v[:, 2], color=ramp[s], alpha=0.12, lw=0); axs[0].plot(xs, v[:, 0], "-o", color=ramp[s], lw=2, ms=4, label=f"array SNR {s}")
    for lv, lab in ((0.1, "10x"), (1e-3, "1000x")):
        axs[0].axhline(lv, color="#8f8e84", lw=0.8, ls="--"); axs[0].text(0.5, lv * 1.25, lab + " below n_ph = 0", fontsize=8, color="#3d3d3a")
    style(axs[0]); axs[0].set_ylabel("90% area / area at n_ph = 0 (per source)"); axs[0].legend(fontsize=8, frameon=False, loc="lower left")
    axs[0].set_title("Equal noise, nearest-first, 10 nHz, measure (b). Median and 16–84% over 20 sources.", fontsize=9, loc="left")
    if len(ss) > 1:
        axs[1].plot(ss, n10, "-o", color="#2a78d6", lw=2, label="area 10x below n_ph = 0"); axs[1].plot(ss, n1k, "-s", color="#eb6834", lw=2, label="area 1000x below n_ph = 0")
        axs[1].plot(ss, n10[0] * (ss / ss[0]) ** -2.0, ":", color="#6b6a63", lw=1.2, label="SNR$^{-2}$ through the SNR 10 point")
        axs[1].plot(ss, n1k[0] * (ss / ss[0]) ** -2.0, ":", color="#6b6a63", lw=1.2)
        axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].set_xticks(ss); axs[1].set_xticklabels([str(s) for s in ss]); axs[1].minorticks_off()
        axs[1].set_xlabel("array SNR"); axs[1].set_ylabel("n_ph at the crossing (median curve)"); axs[1].legend(fontsize=8, frameon=False)
        axs[1].grid(True, color="#e4e3dc", lw=0.6); axs[1].set_axisbelow(True)
        for sp in ("top", "right"):
            axs[1].spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "job55_fig2_area_vs_snr.png"), dpi=140); plt.close(fig)


if __name__ == "__main__":
    main()
