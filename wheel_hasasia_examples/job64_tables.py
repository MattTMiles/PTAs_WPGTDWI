# ================= JOB 64 -- tables of Part 1 (and Part 2 if its parts exist).  CPU only. =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job64_tables.py
import os, sys, csv, json, pickle, subprocess
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
from scipy.special import erf
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); sys.path.insert(0, WD)
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/"); SK = range(100, 300); SPANS = (45, 20); SETS = (("det", "detectable set"), ("12", "twelve loudest")); TW = 0.25
HEAD = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip(); OUT = {}; MD = {}
TSUN = 4.925491e-6
mc_of = lambda tc, f: (256.0*tc/5.0)**(-0.6)*(np.pi*f)**(-1.6)/TSUN       # observer-frame chirp mass [Msun] from the chirp time the machine uses
pa = lambda s: 1.0-erf(TW/(np.sqrt(2)*np.asarray(s, float)))/erf(3/np.sqrt(2))
comb = lambda s: (np.sum(1.0/np.asarray(s, float)**2))**-0.5 if len(s) else np.inf
g3 = lambda x: f"{x:.3g}"


def table(name, head, rows):
    MD[name] = "| "+" | ".join(head)+" |\n|"+"---|"*len(head)+"\n"+"\n".join("| "+" | ".join(str(c) for c in r)+" |" for r in rows)+"\n"
    open(f"job64_data/T_{name}.md", "w").write(MD[name]); print("\n"+MD[name])


crow = []; prow = []; urow = []; trow = []; TOP = {}
for T in SPANS:
    P = [pickle.load(open(f"job64_data/parts_{T}/sky_{j:03d}.pkl", "rb")) for j in SK]
    for tag, lab in SETS:
        dfb = []; sl = []; pair = []; R = []
        for rec, info in P:
            for r in rec:
                sd = r["pri"]; have = f"c_sLf|{tag}" in r
                s = r[f"c_sLf|{tag}"] if have else np.zeros(0); rho = r[f"c_rho|{tag}"] if have else np.zeros(0); d = np.abs(r[f"c_dfb|{tag}"]) if have else np.zeros(0)
                sc = comb(s); sc3 = comb(s[rho >= 3]); se = (sd**-2+sc**-2)**-0.5; se3 = (sd**-2+sc3**-2)**-0.5
                R.append((r["sky"], r["name"], sd, len(s), d.max() if have else 0.0, sc, se, se3, rho.max() if have else 0.0))
                crow.append([T, lab, r["sky"], r["name"], f"{sd:.4f}", len(s), f"{(d.max() if have else 0.0):.5g}", f"{sc:.5g}", f"{se:.5g}", f"{se/sd:.5f}", f"{se3:.5g}"])
                if have:
                    dfb.append(d); sl.append(s)
                    for k in range(len(s)): pair.append((s[k], r["sky"], r["name"], sd, r["L_pc"], mc_of(r[f"c_tc|{tag}"][k], r[f"c_fE|{tag}"][k]), r[f"c_fE|{tag}"][k], r[f"c_fP|{tag}"][k], rho[k], d[k]))
        dfb = np.concatenate(dfb); sky = np.array([x[0] for x in R]); sd = np.array([x[2] for x in R]); se = np.array([x[6] for x in R]); se3 = np.array([x[7] for x in R]); q = se/sd; q3 = se3/sd; one = np.ones(len(R), bool)
        rho_all = np.array([p[8] for p in pair])
        prow.append([f"{T} yr", lab, len(dfb), g3(np.median(dfb)), g3(np.percentile(dfb, 90)), g3(np.percentile(dfb, 99)), g3(dfb.max()), f"{(dfb > 0.1).mean():.3f}", f"{(dfb > 1).mean():.3f}", g3(np.median(rho_all)), f"{(rho_all >= 3).mean():.3f}"])
        f09, f05, f01 = (frac(q < x, one, sky) for x in (0.9, 0.5, 0.1)); n1 = (se < 1.0); nsky = len(SK)
        f = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
        urow.append([f"{T} yr", lab, f"{np.median(q):.3f}", f"{np.percentile(q, 10):.3f}", g3(q.min()), f(f09), f(f05), f(f01), f"{n1.sum()/nsky:.2f}", f"{(n1 & (sd >= 3)).sum()/nsky:.2f}", f"{(sd < 1).sum()/nsky:.2f}"])
        g09, g05, g01 = (frac(q3 < x, one, sky) for x in (0.9, 0.5, 0.1))
        urow.append([f"{T} yr", lab+", only pairs with ρ ≥ 3", f"{np.median(q3):.3f}", f"{np.percentile(q3, 10):.3f}", g3(q3.min()), f(g09), f(g05), f(g01), f"{(se3 < 1).sum()/nsky:.2f}", f"{((se3 < 1) & (sd >= 3)).sum()/nsky:.2f}", f"{(sd < 1).sum()/nsky:.2f}"])
        OUT[f"{T}|{tag}"] = dict(pairs=len(dfb), dfb_median=float(np.median(dfb)), dfb_p90=float(np.percentile(dfb, 90)), dfb_p99=float(np.percentile(dfb, 99)), dfb_max=float(dfb.max()), dfb_gt01=float((dfb > 0.1).mean()), dfb_gt1=float((dfb > 1).mean()),
                                 ratio_median=float(np.median(q)), ratio_p10=float(np.percentile(q, 10)), ratio_min=float(q.min()), lt09=list(f09[:3]), lt05=list(f05[:3]), lt01=list(f01[:3]), lt1pc_per_sky=float(n1.sum()/nsky),
                                 lt1pc_with_sigd_ge3_per_sky=float((n1 & (sd >= 3)).sum()/nsky), rho3_lt05=list(g05[:3]), rho3_ratio_median=float(np.median(q3)))
        pair.sort(key=lambda p: p[0]); TOP[(T, tag)] = pair[:10]
        for p in pair[:10]: trow.append([f"{T} yr", lab, p[1], p[2], f"{p[3]:.1f}", f"{p[4]:.0f}", f"{p[5]:.3g}", f"{p[6]*1e9:.2f}", f"{p[7]*1e9:.2f}", f"{p[8]:.1f}", f"{p[9]:.2f}", g3(p[0])])
table("pairs", ["Span", "Known set", "Pairs", "Median [bins]", "90th pct", "99th pct", "Maximum", "Fraction > 0.1 bin", "Fraction > 1 bin", "Median ρ", "Fraction with ρ ≥ 3"], prow)
table("pulsars", ["Span", "Known set", "Median σ_eff/σ_d", "10th pct", "Minimum", "Fraction < 0.9 [95%]", "Fraction < 0.5 [95%]", "Fraction < 0.1 [95%]", "Per sky with σ_eff < 1 pc", "… of which σ_d ≥ 3 pc", "Per sky with σ_d < 1 pc (for scale)"], urow)
table("top10", ["Span", "Known set", "Sky", "Pulsar", "σ_d [pc]", "Distance [pc]", "Chirp mass, observer frame [M☉]", "Earth-term f [nHz]", "Pulsar-term f [nHz]", "ρ", "Change across prior [bins]", "σ_L,f [pc]"], trow)
with open(PF+"job64_chirp_information.csv", "w", newline="") as fh:
    fh.write(f"# Job 64 Part 1 (job64_run.py, job64_tables.py), HEAD {HEAD}. Job 61 configuration, skies 100-299. One row per pulsar per sky per known set per span.\n")
    fh.write("# sigma_L_chirp = (sum_k sigma_L,f,k^-2)^-1/2 [pc], sigma_L,f = sqrt(6)/(2 pi T rho) / |d f_pulsar/dL|; rho^2 = 2 sum_bins |pulsar-term template|^2 / Pun; sigma_eff = (sigma_d^-2 + sigma_L_chirp^-2)^-1/2 [pc];\n")
    fh.write("# max_abs_freq_change_bins = largest over the known binaries of |f_P(L+3 sigma_d) - f_P(L-3 sigma_d)| * T; sigma_eff_rho_ge3_pc uses only the pairs with rho >= 3. inf = no known binary.\n")
    w = csv.writer(fh); w.writerow(["span_yr", "known_set", "sky", "pulsar", "sigma_d_pc", "n_known", "max_abs_freq_change_bins", "sigma_L_chirp_pc", "sigma_eff_pc", "sigma_eff_over_sigma_d", "sigma_eff_rho_ge3_pc"]); w.writerows(crow)
with open(PF+"job64_top_pairs.csv", "w", newline="") as fh:
    fh.write(f"# Job 64 Part 1, HEAD {HEAD}: the ten (known binary, pulsar) pairs with the smallest sigma_L,f per span and known set.\n")
    w = csv.writer(fh); w.writerow(["span_yr", "known_set", "sky", "pulsar", "sigma_d_pc", "distance_pc", "chirp_mass_observer_frame_Msun", "f_earth_nHz", "f_pulsar_nHz", "rho", "freq_change_across_prior_bins", "sigma_L_f_pc"]); w.writerows([[r[0].split()[0]]+r[1:] for r in trow])

# ---------------- Part 2 (if run): prior width sigma_eff, beside Job 61 ----------------
rows2 = []
for T in SPANS:
    for tag, lab in (("det", "detectable set, every pair"), ("det_r3", "detectable set, only pairs with ρ ≥ 3"), ("12", "twelve loudest, every pair"), ("12_r3", "twelve loudest, only pairs with ρ ≥ 3")):
        if not all(os.path.exists(f"job64_data/parts2_{T}/sky_{j:03d}.pkl") for j in SK): continue
        new = [r for j in SK for r in pickle.load(open(f"job64_data/parts2_{T}/sky_{j:03d}.pkl", "rb"))]
        old = [r for j in SK for r in pickle.load(open(f"job61_data/parts_main_{T}/joint_{j:03d}.pkl", "rb"))[0]]
        assert [(r["sky"], r["psr"]) for r in new] == [(r["sky"], r["psr"]) for r in old]
        sky = np.array([r["sky"] for r in new]); one = np.ones(len(new), bool); nsky = len(SK); k61 = tag.split("_")[0]
        a0 = frac(~np.array([r[f"w|ref|{k61}|t1"] for r in old]), one, sky); a1 = frac(~np.array([r[f"w|{tag}"] for r in new]), one, sky)
        c0 = np.array([r[f"po|ref|{k61}|t1"] for r in old]) <= 0.1; c1 = np.array([r[f"po|{tag}"] for r in new]) <= 0.1
        ok0 = ~np.array([r[f"w|ref|{k61}|t1"] for r in old]); ok1 = ~np.array([r[f"w|{tag}"] for r in new])
        rows2.append([f"{T} yr", lab, f"{a0[0]:.3f} [{a0[1]:.3f}, {a0[2]:.3f}]", f"{a1[0]:.3f} [{a1[1]:.3f}, {a1[2]:.3f}]", f"{a1[0]-a0[0]:+.3f}", f"{c0.sum()/nsky:.2f}", f"{c1.sum()/nsky:.2f}", f"{ok0[c0].mean():.3f}", f"{ok1[c1].mean():.3f}"])
        OUT[f"P2|{T}|{tag}"] = dict(job61_right=list(a0[:3]), sigma_eff_right=list(a1[:3]), job61_cert_per_sky=float(c0.sum()/nsky), sigma_eff_cert_per_sky=float(c1.sum()/nsky), job61_cert_right=float(ok0[c0].mean()), sigma_eff_cert_right=float(ok1[c1].mean()))
if rows2:
    h2 = ["Span", "Known set", "Fraction right, Job 61 [95%]", "Fraction right, prior σ_eff [95%]", "Change", "Certified per sky (p = 0.1), Job 61", "Certified per sky, prior σ_eff", "Certified and right, Job 61", "Certified and right, prior σ_eff"]
    table("part2", h2, rows2)
    with open(PF+"job64_part2_sigma_eff.csv", "w", newline="") as fh:
        fh.write(f"# Job 64 Part 2 (job64_part2.py, job64_tables.py), HEAD {HEAD}. Job 61 headline rows rerun with each pulsar's prior width replaced by sigma_eff; 200 skies, timing x1. Fractions of pulsar cases; brackets = 95% over skies.\n")
        w = csv.writer(fh); w.writerow(["span", "known_set", "frac_right_job61", "frac_right_sigma_eff", "change", "certified_per_sky_p0.1_job61", "certified_per_sky_p0.1_sigma_eff", "frac_of_certified_right_job61", "frac_of_certified_right_sigma_eff"]); w.writerows(rows2)
json.dump(OUT, open("job64_data/job64.json", "w"), indent=1)
