# JOB 67 -- tables.  python job67_tables.py   reads job67_data/parts_<T>/joint_XXX.pkl (+ Job 66's parts for the identity check);
# writes PAPER_figures/paper_v2/job67_*.csv and job67_data/tables.md
import os, sys, csv, glob, pickle, numpy as np
BASE = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/"); os.chdir(BASE); sys.path.insert(0, BASE)
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper_v2/"); TW = 0.25; MD = []
FT = [("d66", "Per bin (paper run)"), ("time", "From residuals, bins independent"), ("timeb", "From residuals, bins independent, paper run's variance"), ("timec", "From residuals, correlations between bins kept"),
      ("tm", "Timing model removed, bins independent"), ("tmc", "Timing model removed, correlations kept"), ("neg", "Per bin + negative-frequency term"), ("wt", "Per bin + leakage weighted at the bin's frequency")]
SETS = [("det", "Detectable"), (12, "Twelve loudest")]
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
def md(title, head, rows):
    MD.append(f"\n**{title}**\n\n| "+" | ".join(head)+" |\n|"+"---|"*len(head)+"\n"+"\n".join("| "+" | ".join(str(x) for x in r)+" |" for r in rows)+"\n")
def wcsv(name, note, head, rows):
    with open(PF+name, "w", newline="") as f: f.write("# "+note+"\n"); csv.writer(f).writerows([head]+rows)
R = {}
for T in (20, 45):
    rec = []; fl = sorted(glob.glob(f"job67_data/parts_{T}/joint_*.pkl")); nd = 0
    for fn in fl:
        r = pickle.load(open(fn, "rb"))[0]; o = pickle.load(open(fn.replace("job67_data/parts_", "job66_data/parts_main_"), "rb"))[0]
        nd += sum((a[f"w|ref|{s}|t1"] != b[f"w|d66|{s}"]) or abs(a[f"po|ref|{s}|t1"]-b[f"po|d66|{s}"]) > 1e-9 for a, b in zip(o, r) for s in ("det", 12)); rec += r
    R[T] = rec; chk = {k: max(x[k] for x in rec) for k in ("chk_bin", "chk_cov", "chk_d_time", "chk_d_tm", "chk_t_time", "chk_t_tm")}
    binsame = sum(x[f"w|bin|{s}"] != x[f"w|d66|{s}"] for x in rec for s in ("det", 12))
    print(f"{T} yr: {len(fl)} skies, {len(rec)} cases; flags or probabilities differing from Job 66's own parts: {nd}; this file's 'bin' flags differing from d66: {binsame}; worst checks {chk}")
    MD.append(f"\nChecks {T} yr ({len(fl)} skies, {len(rec)} pulsar cases): right/wrong flags or probabilities that differ from Job 66's stored run: {nd}; this job's own per-bin code against Job 66's: {binsame} flags differ; largest relative errors: data assembly {chk['chk_bin']:.1e}, closed-form transform against the transform of the time series {max(chk['chk_d_time'], chk['chk_d_tm']):.1e} (data), {max(chk['chk_t_time'], chk['chk_t_tm']):.1e} (template), covariance diagonal {chk['chk_cov']:.1e}.\n")
rows_csv = []; drow = []
for T in (20, 45):
    rec = R[T]; sky = np.array([x["sky"] for x in rec]); nsky = len(np.unique(sky)); one = np.ones(len(rec), bool)
    for s, sl in SETS:
        g = lambda q, ft: np.array([x[f"{q}|{ft}|{s}"] for x in rec]); w0 = g("w", "d66"); p0 = g("po", "d66"); L0 = g("Lh", "d66")
        nk = np.array([min(x["n3"] if s == "det" else 12, x["nC"]) for x in rec]); low = np.array([bool(n and (x["fPT"][:n] < 3).any()) for x, n in zip(rec, nk)])
        rows = []; rlow = []
        for ft, fl_ in FT:
            w = g("w", ft); po = g("po", ft); L = g("Lh", ft); a = frac(~w, one, sky); c1 = po <= 0.1; c2 = po <= 0.01; rc = frac(~w, c1, sky) if c1.any() else (np.nan,)*3
            agw = np.mean(w == w0); agc1 = np.mean(c1 == (p0 <= 0.1)); agc2 = np.mean(c2 == (p0 <= 0.01)); dif = np.abs(L-L0); br = ~w & ~w0 & np.isfinite(dif); bw = w & w0 & np.isfinite(dif)
            q = lambda m, p: float(np.percentile(dif[m], p)) if m.any() else np.nan
            rows.append([fl_, f3(a), f"{c1.sum()/nsky:.2f}", f"{c2.sum()/nsky:.2f}", f"{rc[0]:.3f}", f"{agw:.3f}", f"{agc1:.3f}", f"{agc2:.3f}"])
            rows_csv.append([T, sl, ft, fl_, nsky, len(rec)]+[f"{v:.4f}" for v in a[:3]]+[f"{c1.sum()/nsky:.3f}", f"{c2.sum()/nsky:.3f}", f"{rc[0]:.4f}", f"{agw:.4f}", f"{agc1:.4f}", f"{agc2:.4f}"])
            if ft != "d66":
                drow.append([T, sl, ft, fl_, int(br.sum()), f"{q(br, 50):.4f}", f"{q(br, 90):.4f}", f"{q(br, 100):.4f}", int(bw.sum()), f"{q(bw, 50):.3f}", f"{q(bw, 10):.3f}", f"{q(bw, 90):.3f}", f"{np.mean(dif[bw] <= TW) if bw.any() else np.nan:.3f}"])
            al = frac(~w, low, sky); rlow.append([fl_, int(low.sum()), f3(al), f"{np.mean((w == w0)[low]):.3f}", f"{(c1 & low).sum()/nsky:.2f}"])
            rows_csv.append([T, sl+", cases with a known pulsar term below 3/T", ft, fl_, nsky, int(low.sum())]+[f"{v:.4f}" for v in al[:3]]+[f"{(c1 & low).sum()/nsky:.3f}", f"{(c2 & low).sum()/nsky:.3f}", "", f"{np.mean((w == w0)[low]):.4f}", "", ""])
        md(f"{T} yr, {sl.lower()} ({nsky} skies, {len(rec)} pulsar cases)", ["Fit", "Fraction right [95%]", "Certified per sky, p = 0.1", "p = 0.01", "Right among certified (p = 0.1)", "Same right/wrong as per bin", "Same certified/not, p = 0.1", "p = 0.01"], rows)
        md(f"{T} yr, {sl.lower()}: only cases where a known pulsar term lies below 3/T", ["Fit", "Cases", "Fraction right [95%]", "Same right/wrong as per bin", "Certified per sky, p = 0.1"], rlow)
wcsv("job67_fits_compared.csv", "Job 67: per-bin fit (Job 66 paper run) against fits made from timing residuals; skies 100-119, 135 pulsars, arm ref, timing x1", ["span_yr", "known_set", "fit", "fit_label", "n_skies", "n_cases", "frac_right", "lo95", "hi95", "certified_per_sky_p0.1", "certified_per_sky_p0.01", "frac_right_among_certified_p0.1", "frac_same_right_wrong_as_per_bin", "frac_same_certified_p0.1", "frac_same_certified_p0.01"], rows_csv)
dh = ["span_yr", "known_set", "fit", "fit_label", "n_both_right", "abs_diff_pc_median", "p90", "max", "n_both_wrong", "abs_diff_pc_median", "p10", "p90", "frac_both_wrong_within_0.25pc"]
wcsv("job67_estimate_differences.csv", "Job 67: |estimate from this fit - estimate per bin| in pc, cases where both are right and where both are wrong", dh, drow)
md("Difference between the two distance estimates [pc]", ["Span", "Known set", "Fit", "Both right: cases", "median", "90th pct", "largest", "Both wrong: cases", "median", "10th pct", "90th pct", "Both wrong and within 0.25 pc of each other"], [[r[0], r[1], r[3]]+r[4:] for r in drow if r[2] in ("time", "timec", "tm", "tmc")])
# ---- Part 2: power removed from a known pulsar term (twelve loudest, at the true distance) ----
prow = []
for T in (20, 45):
    rec = R[T]; fr = np.concatenate([x["pr_frac"] for x in rec]); fT = np.concatenate([x["fPT"][:len(x["pr_frac"])] for x in rec]); yb = 3.15576e7*0+T      # 1/yr = bin T
    lowm = fT < 2; ann = ~lowm & ((np.abs(fT-T) < 1) | (np.abs(fT-2*T) < 1)); oth = ~lowm & ~ann
    for nm, m in (("below 2/T", lowm), ("within one bin of 1/yr or 2/yr", ann), ("elsewhere", oth), ("all", np.ones(len(fr), bool))):
        prow.append([T, nm, int(m.sum()), f"{m.mean():.3f}"]+([f"{np.percentile(fr[m], p):.4f}" for p in (50, 10, 90)] if m.any() else ["", "", ""]))
wcsv("job67_power_removed.csv", "Job 67 Part 2: fraction of a known pulsar term's power (time domain, twelve loudest, true distance) removed by fitting a quadratic + annual + semi-annual sinusoids", ["span_yr", "where_the_pulsar_term_lies", "n_terms", "share_of_terms", "median", "p10", "p90"], prow)
md("Fraction of a known pulsar term's power removed by the timing-model fit (twelve loudest, all pulsars and skies)", ["Span", "Pulsar term lies", "Terms", "Share of terms", "Median", "10th pct", "90th pct"], prow)
# ---- unmodelled power per bin: exact transform over the paper run ----
urow = []
for T in (20, 45):
    rec = R[T]; P = np.array([x["Pun_ratio"] for x in rec]); P2 = np.array([x["Pun_tm_ratio"] for x in rec])
    for b in range(P.shape[1]): urow.append([T, b+1]+[f"{np.percentile(P[:, b], p):.3f}" for p in (50, 10, 90)]+[f"{np.percentile(P2[:, b], p):.3f}" for p in (50, 10, 90)])
    md(f"{T} yr: power per bin of everything not in the template (twelve known), exact transform divided by the paper run's value; median over pulsar cases", ["Bin"]+[str(b+1) for b in range(0, P.shape[1], max(1, P.shape[1]//12))], [["Ratio"]+[f"{np.median(P[:, b]):.1f}" for b in range(0, P.shape[1], max(1, P.shape[1]//12))]])
    rm = np.array([x["rms_ns"] for x in rec if "rms_ns" in x]); MD.append(f"\nResidual rms {T} yr, first pulsar of each sky, median [ns]: white noise {np.median(rm[:, 0]):.0f}, faint background {np.median(rm[:, 1]):.0f}, binaries outside the candidate list {np.median(rm[:, 2]):.0f}, candidates {np.median(rm[:, 3]):.0f}.\n")
wcsv("job67_unmodelled_power_ratio.csv", "Job 67: variance per bin of everything not in the template (twelve loudest known): exact transform of residuals / paper run's per-bin value; over pulsar cases", ["span_yr", "bin", "ratio_median", "p10", "p90", "with_timing_model_median", "p10", "p90"], urow)
open("job67_data/tables.md", "w").write("".join(MD)); print("".join(MD))
