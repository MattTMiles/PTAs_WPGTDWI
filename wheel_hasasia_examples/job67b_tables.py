# JOB 67b -- tables.  python job67b_tables.py
#   reads job67_data/parts_<T> (Job 67), parts_<T>_A (covariance from the spectrum), parts_<T>_B (common Earth-term phases), job67_data/pop_spec.pkl;
#   writes PAPER_figures/paper_v2/job67_spectrum_covariance.csv, job67_common_earth.csv, job67_population_spectrum.csv, job67_assumed_variance.csv
#   and job67_data/tables_b.md.  A span whose parts are incomplete is left out and named.
import os, sys, csv, glob, pickle, numpy as np
BASE = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/"); os.chdir(BASE); sys.path.insert(0, BASE)
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper_v2/"); MD = []; NSKY = 20
SETS = [("det", "Detectable"), (12, "Twelve loudest")]
FA = [("d66", "", "Per bin (paper run)"), ("timec", "", "Residuals, exact covariance (Job 67 'correlations kept')"), ("sm1", "_A", "1. Covariance from this pulsar's own smooth spectrum"),
      ("sm2", "_A", "2. Covariance from the population-mean spectrum"), ("sm3", "_A", "3. Covariance from one 13/3 power law + white noise"),
      ("tmc", "", "Timing model removed, exact covariance (Job 67)"), ("sm1tm", "_A", "Timing model removed, version 1")]
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
def md(title, head, rows):
    MD.append(f"\n**{title}**\n\n| "+" | ".join(head)+" |\n|"+"---|"*len(head)+"\n"+"\n".join("| "+" | ".join(str(x) for x in r)+" |" for r in rows)+"\n")
def wcsv(name, note, head, rows):
    with open(PF+name, "w", newline="") as f: f.write("# "+note+"\n"); csv.writer(f).writerows([head]+rows)
def load(T, sfx):
    fl = sorted(glob.glob(f"job67_data/parts_{T}{sfx}/joint_*.pkl"))
    return [r for fn in fl for r in pickle.load(open(fn, "rb"))[0]] if len(fl) == NSKY else None

ra = []; rb = []; rv = []
for T in (20, 45):
    R = {s: load(T, s) for s in ("", "_A", "_B")}; base = R[""]; sky = np.array([x["sky"] for x in base]); one = np.ones(len(base), bool); nsky = len(np.unique(sky))
    for s in ("_A", "_B"):
        if R[s] is None: MD.append(f"\n{T} yr: parts{s} incomplete -- left out.\n"); print(T, s, "incomplete")
    # ---- Part A ----
    if R["_A"] is not None:
        A = R["_A"]; same = sum(a[f"w|d66|{s}"] != b[f"w|d66|{s}"] or abs(a[f"po|d66|{s}"]-b[f"po|d66|{s}"]) > 1e-6 for a, b in zip(base, A) for s in ("det", 12))
        ck = max(x["chk_gts"] for x in A if "chk_gts" in x)
        MD.append(f"\nChecks {T} yr, Part A: per-bin flags or probabilities that differ between this run and Job 67's (same data): {same} of {2*len(base)}; covariance built through time series against the closed form, largest relative error {ck:.1e}.\n")
        for s, sl in SETS:
            w0 = np.array([x[f"w|d66|{s}"] for x in base]); rows = []
            for ft, sfx, lab in FA:
                rec = R[sfx]; w = np.array([x[f"w|{ft}|{s}"] for x in rec]); po = np.array([x[f"po|{ft}|{s}"] for x in rec]); a = frac(~w, one, sky); c1 = po <= 0.1; c2 = po <= 0.01
                r1 = (~w)[c1].mean() if c1.any() else np.nan; r2 = (~w)[c2].mean() if c2.any() else np.nan; ag = np.mean(w == w0)
                rows.append([lab, f3(a), f"{c1.sum()/nsky:.2f}", f"{r1:.3f}", f"{c2.sum()/nsky:.2f}", f"{r2:.3f}", f"{ag:.3f}"])
                ra.append([T, sl, ft, lab, nsky, len(rec)]+[f"{v:.4f}" for v in a[:3]]+[f"{c1.sum()/nsky:.3f}", f"{r1:.4f}", f"{c2.sum()/nsky:.3f}", f"{r2:.4f}", f"{ag:.4f}"])
            md(f"Part A, {T} yr, {sl.lower()} ({nsky} skies, {len(base)} pulsar cases)", ["Fit", "Fraction right [95%]", "Certified per sky, p = 0.1", "Right among them", "Certified per sky, p = 0.01", "Right among them", "Same right/wrong as per bin"], rows)
        for ft in ("sm1", "sm2", "sm3"):
            D = np.array([x[f"dg_{ft}"] for x in A]); rv += [[T, ft, b+1]+[f"{np.percentile(D[:, b], p):.3f}" for p in (50, 10, 90)] for b in range(D.shape[1])]
        st = max(1, D.shape[1]//10); cols = list(range(0, D.shape[1], st))
        md(f"{T} yr: variance per bin the fit assumes divided by the true value (twelve known), median over pulsar cases", ["Version"]+[f"bin {b+1}" for b in cols],
           [[ft]+[f"{np.median(np.array([x[f'dg_{ft}'] for x in A])[:, b]):.2f}" for b in cols] for ft in ("sm1", "sm2", "sm3")])
    # ---- Part B ----
    if R["_B"] is not None:
        Bc = R["_B"]
        for s, sl in SETS:
            rows = []
            for rec, vl in ((base, "Independent phase per pulsar (Job 67 Part 1)"), (Bc, "One phase shared by all pulsars")):
                for ft, lab in (("d66", "per bin"), ("timec", "residuals, correlations kept")):
                    w = np.array([x[f"w|{ft}|{s}"] for x in rec]); po = np.array([x[f"po|{ft}|{s}"] for x in rec]); a = frac(~w, one, sky); c1 = po <= 0.1; c2 = po <= 0.01
                    nr = np.array([(~w)[sky == j].sum() for j in np.unique(sky)]); r1 = (~w)[c1].mean() if c1.any() else np.nan
                    rows.append([vl, lab, f3(a), f"{c1.sum()/nsky:.2f}", f"{r1:.3f}", f"{c2.sum()/nsky:.2f}", f"{nr.mean():.2f}", f"{nr.std(ddof=1):.2f}"])
                    rb.append([T, sl, vl, ft, nsky, len(rec)]+[f"{v:.4f}" for v in a[:3]]+[f"{c1.sum()/nsky:.3f}", f"{r1:.4f}", f"{c2.sum()/nsky:.3f}", f"{nr.mean():.3f}", f"{nr.std(ddof=1):.3f}"])
            md(f"Part B, {T} yr, {sl.lower()} ({nsky} skies)", ["Earth-term phases", "Fit", "Fraction right [95%]", "Certified per sky, p = 0.1", "Right among them", "Certified per sky, p = 0.01", "Pulsars right per sky, mean", "Standard deviation across skies"], rows)
        ck = max(x["chk_bin"] for x in Bc); MD.append(f"\nCheck {T} yr, Part B: this job's per-bin data against job54_common.setup with the shared phases, largest relative error {ck:.1e}.\n")
if ra: wcsv("job67_spectrum_covariance.csv", "Job 67b Part A: fit on residuals with the covariance of the unmodelled binaries built from a smooth spectrum; skies 100-119, 135 pulsars",
            ["span_yr", "known_set", "fit", "fit_label", "n_skies", "n_cases", "frac_right", "lo95", "hi95", "certified_per_sky_p0.1", "frac_right_among_certified_p0.1", "certified_per_sky_p0.01", "frac_right_among_certified_p0.01", "frac_same_right_wrong_as_per_bin"], ra)
if rv: wcsv("job67_assumed_variance.csv", "Job 67b Part A: variance per bin assumed by the fit / true variance of everything not in the template (twelve known); over pulsar cases", ["span_yr", "version", "bin", "ratio_median", "p10", "p90"], rv)
if rb: wcsv("job67_common_earth.csv", "Job 67b Part B: Earth-term phase of every binary shared by all pulsars, against an independent phase per pulsar; skies 100-119, 135 pulsars",
            ["span_yr", "known_set", "earth_term_phases", "fit", "n_skies", "n_cases", "frac_right", "lo95", "hi95", "certified_per_sky_p0.1", "frac_right_among_certified_p0.1", "certified_per_sky_p0.01", "n_right_per_sky_mean", "n_right_per_sky_sd"], rb)
if os.path.exists("job67_data/pop_spec.pkl"):
    P = pickle.load(open("job67_data/pop_spec.pkl", "rb")); rp = []; g = 13.0/3.0
    for (T, lab), p in sorted(P.items()):
        R_ = p["R"]; nb = len(p["sea"]); pl = lambda lo, hi: p["A"]*(lo**(1-g)-hi**(1-g))/(g-1)
        for k in range(len(R_)):
            lo = max(k-0.5, p["flo"]); rp.append([T, lab, k, f"{R_[k]*1e18:.5g}", f"{p['sea'][k-1]*1e18:.5g}" if 1 <= k <= nb else "", f"{pl(lo, k+0.5)*1e18:.5g}" if k+0.5 > lo else "0"])
        MD.append(f"\nPopulation spectrum {T} yr, known set {lab}: {p['nsky']} skies; power law amplitude {p['A']*1e18:.4g} ns^2 at f = 1/T per unit f T, low cut-off {p['flo']:.3f}/T; mean power below 0.5/T is {R_[0]/R_[1]:.2f} of bin 1.\n")
    wcsv("job67_population_spectrum.csv", "Job 67b: residual variance [ns^2] per bin k = round(f T) of the unmodelled binaries, mean over skies 100-299 and 135 pulsars (bin 0 = below 0.5/T; top bin = everything above); faint background; the fitted 13/3 power law (binaries + background)",
         ["span_yr", "known_set", "bin", "binaries_ns2", "faint_background_ns2", "power_law_ns2"], rp)
open("job67_data/tables_b.md", "w").write("".join(MD)); print("".join(MD))
