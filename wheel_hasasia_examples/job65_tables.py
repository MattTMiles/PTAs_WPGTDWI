# ================= JOB 65 -- tables.  CPU only. =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job65_tables.py
import os, sys, csv, json, pickle, subprocess
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
from scipy.special import erf
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); sys.path.insert(0, WD)
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/"); SK = range(100, 300); NSKY = len(SK); NPSR = 135
HEAD = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip(); OUT = {}; MD = {}
FIX = (0.1, 0.25, 0.5, 1.0, 2.0); WIN = [f"fixed {w:g} pc" for w in FIX]+["phase π/2 (quarter of shortest spacing)", "phase π/4 (eighth of shortest spacing)"]
SETS = (("det", "detectable set"), ("12", "twelve loudest"))
pa = lambda s, w: np.maximum(1.0-erf(np.asarray(w, float)/(np.sqrt(2)*np.asarray(s, float)))/erf(3/np.sqrt(2)), 0.0)
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"; g3 = lambda x: f"{x:.3g}"


def table(name, head, rows):
    MD[name] = "| "+" | ".join(head)+" |\n|"+"---|"*len(head)+"\n"+"\n".join("| "+" | ".join(str(c) for c in r)+" |" for r in rows)+"\n"
    open(f"job65_data/T_{name}.md", "w").write(MD[name]); print("\n"+MD[name])


def wcsv(fn, note, head, rows):
    with open(PF+fn, "w", newline="") as fh:
        fh.write(f"# Job 65 ({note}; job65_run.py, job65_tables.py), HEAD {HEAD}. Job 61 configuration, skies 100-299, timing x1. Fractions are of pulsar cases; brackets = 95% over skies.\n")
        w = csv.writer(fh); w.writerow(head); w.writerows(rows)


def case(R, tag, var):
    """arrays over pulsar cases: right[7], po[7] (probability outside the window), window in pc [7], offset of the peak from the truth [pc], shortest spacing [pc]"""
    n = len(R); right = np.zeros((n, 7), bool); po = np.ones((n, 7)); w = np.zeros((n, 7)); off = np.full(n, np.nan); smin = np.full(n, np.nan); fine = np.zeros(n, bool); has = np.zeros(n, bool); cap = np.zeros(n, bool)
    for a, r in enumerate(R):
        nk = r["n3"] if tag == "det" else 12; k = f"{var}|{nk}|t1"
        if nk == 0:                      # empty known set: the prior decides (Job 61); phase windows fall back to 0.25 pc
            ww = np.array(list(FIX)+[0.25, 0.25]); right[a] = abs(r["Ltrue"]) <= ww; po[a] = pa(r["pri"], ww); w[a] = ww; continue
        has[a] = True; right[a, :5] = abs(r["di|"+k]) <= r["nw|"+k]; po[a, :5] = r["po|"+k]; w[a, :5] = FIX
        right[a, 5:] = abs(r["dip|"+k]) <= r["nwp|"+k]; po[a, 5:] = r["pp|"+k]; w[a, 5:] = r["pw|"+k]
        off[a] = abs(r["di|"+k])*r["dL|"+k]; smin[a] = 4*r["pw|"+k][0]; fine[a] = r["fine|"+k]; cap[a] = r["cap|"+k]
    return dict(right=right, po=po, w=w, off=off, smin=smin, fine=fine, has=has, cap=cap)


DATA = {T: [r for j in SK for r in pickle.load(open(f"job65_data/parts_{T}/sky_{j:03d}.pkl", "rb"))] for T in (45, 20)}
# ---------------- check: the 0.25 pc window reproduces Job 61 ----------------
for T in (45, 20):
    old = [r for j in SK for r in pickle.load(open(f"job61_data/parts_main_{T}/joint_{j:03d}.pkl", "rb"))[0]]; assert [(r["sky"], r["psr"]) for r in old] == [(r["sky"], r["psr"]) for r in DATA[T]]
    for tag, _ in SETS:
        c = case(DATA[T], tag, "ref"); wo = np.array([r[f"w|ref|{tag}|t1"] for r in old]); poo = np.array([r[f"po|ref|{tag}|t1"] for r in old])
        OUT[f"check|{T}|{tag}"] = dict(flags_differ=int((c["right"][:, 1] == wo).sum()), max_dpo=float(np.abs(c["po"][:, 1]-poo).max()))
        print(f"check {T} yr {tag}: cases where 'right' differs from Job 61: {int((c['right'][:, 1] == wo).sum())} of {len(wo)}; largest difference in probability {np.abs(c['po'][:, 1]-poo).max():.2e}")

# ---------------- Part 1 ----------------
rows = []; crow = []; wrow = []
for T in (45, 20):
    R = DATA[T]; sky = np.array([r["sky"] for r in R]); one = np.ones(len(R), bool); Lt = np.abs(np.array([r["Ltrue"] for r in R])); pri = np.array([r["pri"] for r in R])
    for tag, lab in SETS:
        c = case(R, tag, "ref")
        for k, wn in enumerate(WIN):
            ok = c["right"][:, k]; a = frac(ok, one, sky); c1 = c["po"][:, k] <= 0.1; c2 = c["po"][:, k] <= 0.01
            pok = Lt <= c["w"][:, k]; b = frac(pok, one, sky); pp = pa(pri, c["w"][:, k]); p1 = pp <= 0.1; p2 = pp <= 0.01
            fr = lambda m, o: f"{o[m].mean():.3f}" if m.any() else "—"
            row = [f"{T} yr", lab, wn, f3(a), f"{c1.sum()/NSKY:.2f}", f"{c2.sum()/NSKY:.2f}", fr(c1, ok), fr(c2, ok), f3(b), f"{p1.sum()/NSKY:.2f}", f"{p2.sum()/NSKY:.2f}", fr(p1, pok), f"{a[0]-b[0]:+.3f}"]
            rows.append(row); crow.append([T, lab, wn]+[f"{x:.4f}" for x in a[:3]]+[row[4], row[5], row[6], row[7]]+[f"{x:.4f}" for x in b[:3]]+[row[9], row[10], row[11]])
            OUT[f"P1|{T}|{tag}|{k}"] = dict(window=wn, right=list(a[:3]), cert01=float(c1.sum()/NSKY), cert001=float(c2.sum()/NSKY), right_of_cert01=float(ok[c1].mean()) if c1.any() else None, prior_right=list(b[:3]), prior_cert01=float(p1.sum()/NSKY), prior_cert001=float(p2.sum()/NSKY))
        h = c["has"]
        for k in (5, 6):
            q = np.percentile(c["w"][h, k], [10, 50, 90]); wrow.append([f"{T} yr", lab, WIN[k], g3(q[0]), g3(q[1]), g3(q[2]), f"{(c['w'][h, k] < 0.25).mean():.3f}", f"{c['fine'][h].mean():.3f}", int(c["cap"][h].sum()), f"{(~h).sum()/NPSR:.0f}"])
        OUT[f"P1w|{T}|{tag}"] = dict(pi2_p10_50_90=list(np.percentile(c["w"][h, 5], [10, 50, 90])), frac_refined=float(c["fine"][h].mean()), skies_empty=float((~h).sum()/NPSR))
H1 = ["Span", "Known set", "Window", "Fraction right [95%]", "Certified per sky, p = 0.1", "Certified per sky, p = 0.01", "Right among certified (0.1)", "Right among certified (0.01)", "Prior alone: right [95%]", "Prior alone: certified per sky, 0.1", "Prior alone: 0.01", "Prior alone: right among certified (0.1)", "Fit minus prior"]
table("P1", H1, rows)
wcsv("job65_windows.csv", "Part 1: headline rows under different windows", ["span_yr", "known_set", "window", "frac_right", "lo95", "hi95", "certified_per_sky_p0.1", "certified_per_sky_p0.01", "frac_right_among_certified_p0.1", "frac_right_among_certified_p0.01", "prior_alone_frac_right", "lo95", "hi95", "prior_alone_certified_per_sky_p0.1", "prior_alone_certified_per_sky_p0.01", "prior_alone_frac_right_among_certified_p0.1"], crow)
table("P1w", ["Span", "Known set", "Window", "10th pct [pc]", "Median [pc]", "90th pct [pc]", "Fraction of pulsars with window < 0.25 pc", "Fraction on a refined grid", "Cases with the grid capped", "Skies with an empty known set"], wrow)
wcsv("job65_phase_window_sizes.csv", "Part 1: size of the phase-based windows over pulsar cases", ["span", "known_set", "window", "p10_pc", "median_pc", "p90_pc", "frac_window_below_0.25pc", "frac_on_refined_grid", "cases_grid_capped", "skies_with_empty_known_set"], wrow)

# ---------------- Part 2 (45 yr, window 0.25 pc) ----------------
R = DATA[45]; rows = []; sky = np.array([r["sky"] for r in R])
for tag, lab in SETS:
    for var, vl in (("ref", "realistic sky (tally step 4)"), ("q1", "known binaries + timing noise only (tally step 1)")):
        c = case(R, tag, var); h = c["has"]; wr = h & ~c["right"][:, 1]; o = c["off"][wr]; s = o/c["smin"][wr]; nr = c["right"][h, 1].sum()/NSKY; nw_ = wr.sum()/NSKY
        rows.append([lab, vl, f"{nr:.1f}", f"{nw_:.1f}", f"{(o <= 0.5).mean():.3f}", f"{(o <= 1).mean():.3f}", f"{(o <= 2).mean():.3f}", f"{(s <= 0.25).mean():.3f}", f"{(s <= 1).mean():.3f}", g3(np.median(o)), g3(np.median(s)),
                     f"{(s <= 0.25).sum()/NSKY:.2f}", f"{((s > 0.25) & (s <= 1)).sum()/NSKY:.2f}", f"{(s > 1).sum()/NSKY:.1f}"])
        OUT[f"P2|{tag}|{var}"] = dict(right_per_sky=float(nr), wrong_per_sky=float(nw_), within_05pc=float((o <= 0.5).mean()), within_1pc=float((o <= 1).mean()), within_2pc=float((o <= 2).mean()), within_quarter_spacing=float((s <= 0.25).mean()), within_one_spacing=float((s <= 1).mean()), median_pc=float(np.median(o)), median_spacings=float(np.median(s)))
H2 = ["Known set", "Sky", "Right per sky (of 135)", "Wrong per sky", "Of the wrong: within 0.5 pc", "within 1 pc", "within 2 pc", "within a quarter of the shortest spacing", "within one shortest spacing", "Median miss [pc]", "Median miss [shortest spacings]", "Wrong per sky within a quarter spacing", "between a quarter and one", "beyond one spacing"]
table("P2", H2, rows); wcsv("job65_wrong_offsets.csv", "Part 2: how far the wrong estimates are from the truth, 45 yr, window 0.25 pc", [x.lower().replace(" ", "_") for x in H2], rows)
rows = []
for T in (45, 20):
    for tag, lab in SETS:
        sp = []; rho = []
        for r in DATA[T]:
            nk = r["n3"] if tag == "det" else 12
            if nk: sp.append(r[f"sp|{nk}"]); rho.append(r[f"rho|{nk}"])
        sp = np.concatenate(sp); rho = np.concatenate(rho).astype(float); wd = sp/(2*np.pi*np.maximum(rho, 1e-300))
        rows.append([f"{T} yr", lab, len(sp), g3(np.percentile(sp, 10)), g3(np.median(sp)), g3(np.percentile(sp, 90)), f"{(sp < 0.5).mean():.3f}", f"{(sp < 0.25).mean():.3f}", g3(np.median(rho)), g3(np.median(wd)), f"{(wd > 0.25).mean():.3f}", f"{(wd > sp/4).mean():.3f}"])
        OUT[f"P2pairs|{T}|{tag}"] = dict(pairs=len(sp), spacing_p10_50_90=list(np.percentile(sp, [10, 50, 90])), frac_spacing_lt_05=float((sp < 0.5).mean()), median_rho=float(np.median(rho)), median_width=float(np.median(wd)), frac_width_gt_025=float((wd > 0.25).mean()))
H3 = ["Span", "Known set", "Pairs", "Spacing, 10th pct [pc]", "Median [pc]", "90th pct [pc]", "Fraction with spacing < 0.5 pc", "< 0.25 pc", "Median ρ", "Median peak width [pc]", "Fraction with peak width > 0.25 pc", "Fraction with peak width > a quarter of its own spacing (ρ < 2/π)"]
table("P2pairs", H3, rows); wcsv("job65_peak_widths.csv", "Part 2.3: peak spacing 2 pi / kappa (retarded) and peak width = spacing / (2 pi rho) per (known binary, pulsar) pair; rho^2 = 2 sum_bins |template|^2 / Pun", [x.lower().replace(" ", "_") for x in H3], rows)

# ---------------- Part 3: tally, 45 yr ----------------
rows = []; one = np.ones(len(R), bool)
for tag, lab in SETS:
    for step, var, sl in ((1, "q1", "known binaries + timing noise"), (2, "q2", "+ faint background"), (3, "off", "+ every other binary"), (4, "ref", "+ time delay")):
        c = case(R, tag, var); a = frac(c["right"][:, 1], one, sky); b = frac(c["right"][:, 5], one, sky); d = frac(c["right"][:, 6], one, sky)
        rows.append([lab, step, sl, f3(a), f"{a[0]*NPSR:.1f}", f3(b), f"{b[0]*NPSR:.1f}", f3(d), f"{d[0]*NPSR:.1f}"]); OUT[f"P3|{tag}|{step}"] = dict(fixed025=list(a[:3]), pi2=list(b[:3]), pi4=list(d[:3]))
H4 = ["Known set", "Step", "Sky contains", "Right, 0.25 pc (Job 61) [95%]", "Pulsars of 135", "Right, phase π/2 [95%]", "Pulsars of 135", "Right, phase π/4 [95%]", "Pulsars of 135"]
table("P3", H4, rows); wcsv("job65_tally.csv", "Part 3: first four steps of the running tally, 45 yr, under the 0.25 pc and the phase-based windows", [x.lower().replace(" ", "_") for x in H4], rows)
json.dump(OUT, open("job65_data/job65.json", "w"), indent=1)
