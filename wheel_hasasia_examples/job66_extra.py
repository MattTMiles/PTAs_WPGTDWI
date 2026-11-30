# ================= JOB 66 -- everything job66_analysis.py (= job61_analysis.py) does not make: Job 61 beside Job 66, windows, checks, README =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job66_extra.py          (after job66_analysis.py; CPU only)
import os, sys, csv, json, glob, pickle, subprocess, re
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"
import multiprocessing as mp
import numpy as np
from scipy.special import erf
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); sys.path.insert(0, WD)
from job53_lib import frac
import job66_analysis as A
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper_v2/"); HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
N61 = json.load(open("job61_data/job61.json")); N66 = json.load(open("job66_data/job66.json")); OUT = {}; MD = {}; FILES = []; TW = 0.25
SETS = ["det", "det5", 1, 3, 7, 12, 30, 100, "all"]; lab = A.lab; f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"; pa = lambda s, w: np.maximum(1.0-erf(w/(np.sqrt(2)*np.asarray(s, float)))/erf(3/np.sqrt(2)), 0.0)


def table(name, head, rows):
    MD[name] = "| "+" | ".join(head)+" |\n|"+"---|"*len(head)+"\n"+"\n".join("| "+" | ".join(str(c) for c in r)+" |" for r in rows)+"\n"; open(f"job66_data/T_{name}.md", "w").write(MD[name]); print("\n"+MD[name])


def W(name, head, rows, note):
    with open(PF+name, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job66_extra.py; {A.CFGS}; {note}"]); w.writerow(head); w.writerows(rows)
    FILES.append((name, "job66_extra.py", note)); print(f"   wrote paper_v2/{name} ({len(rows)} rows)")


def parts(job, tag):
    return [r for f in sorted(glob.glob(f"job{job}_data/parts_{tag}/joint_*.pkl")) for r in pickle.load(open(f, "rb"))[0]]


# ---------------- E1: headline, Job 61 beside Job 66 ----------------
rows = []; crow = []
for T, tl in [(45, "t1"), (45, "t10"), (45, "tinf"), (30, "t1"), (20, "t1"), (15, "t1")]:
    for v, sets in (("ref", SETS), ("A", ("det", 12))):
        if v == "A" and tl != "t1": continue
        for n in sets:
            k = f"P1|{T}|{tl}|{v}|{n}"
            if k not in N66: continue
            b = N66[k]; a = N61.get(k); nm = lab(n)+(", unknown Earth terms removed" if v == "A" else ""); g = lambda d, q: "—" if d is None else f"{d[q]:.2f}"
            rows.append([f"{T} yr", {"t1": "×1", "t10": "×10", "tinf": "perfect"}[tl], nm, f"{b['known'][0]:.0f}", "—" if a is None else f"{a['right'][0]:.3f}", f3(b["right"]), "—" if a is None else f"{b['right'][0]-a['right'][0]:+.3f}", f"{b['right'][0]*135:.1f}",
                         g(a, "cert01"), g(b, "cert01"), f"{b['right01'][0]:.3f}", g(a, "cert001"), g(b, "cert001"), f"{b['right001'][0]:.3f}"])
            crow.append([T, tl, nm, f"{b['known'][0]:.0f}", "" if a is None else f"{a['right'][0]:.4f}"]+[f"{x:.4f}" for x in b["right"]]+["" if a is None else f"{b['right'][0]-a['right'][0]:+.4f}", "" if a is None else f"{a['cert01']:.3f}", f"{b['cert01']:.3f}", f"{b['right01'][0]:.4f}", "" if a is None else f"{a['cert001']:.3f}", f"{b['cert001']:.3f}", f"{b['right001'][0]:.4f}"])
    if tl == "t1":
        p = N66[f"P1|{T}|prior"]; rows.append([f"{T} yr", "—", "prior alone", "0", f"{N61[f'P1|{T}|prior']['right'][0]:.3f}", f3(p["right"]), "+0.000", f"{p['right'][0]*135:.1f}", f"{N61[f'P1|{T}|prior']['cert01']:.2f}", f"{p['cert01']:.2f}", "—", f"{N61[f'P1|{T}|prior']['cert001']:.2f}", f"{p['cert001']:.2f}", "—"])
H1 = ["Span", "Timing", "Known", "Known per sky (median)", "Right, Job 61", "Right, Job 66 [95%]", "Change", "of 135", "Certified per sky p = 0.1, Job 61", "Job 66", "right among them (Job 66)", "Certified per sky p = 0.01, Job 61", "Job 66", "right among them (Job 66)"]
table("E1", H1, rows); W("table1_headline_vs_job61.csv", ["span_yr", "timing", "known_set", "known_per_sky_median", "frac_right_job61", "frac_right_job66", "lo95", "hi95", "change", "certified_per_sky_p0.1_job61", "certified_per_sky_p0.1_job66", "frac_right_among_certified_p0.1_job66", "certified_per_sky_p0.01_job61", "certified_per_sky_p0.01_job66", "frac_right_among_certified_p0.01_job66"], crow, "Part 1: every headline row beside its Job 61 value")

# ---------------- E2: windows (detectable set, twelve loudest; 45 and 20 yr; ref and A) ----------------
J65 = json.load(open("job65_data/job65.json")); WN = (0.1, 0.25, 0.5, 1.0, 2.0); rows = []; DATA = {}
for T in (45, 20):
    R = parts(66, f"main_{T}"); DATA[T] = R; sky = np.array([r["sky"] for r in R]); one = np.ones(len(R), bool); nsky = len(np.unique(sky)); Lt = np.abs(np.array([r["Ltrue"] for r in R])); pri = np.array([r["pri"] for r in R])
    for tag, k65 in (("det", "det"), (12, "12")):
        for v in ("ref", "A"):
            for kw, w in enumerate(WN):
                if w == 0.25: ok = np.array([not r[f"w|{v}|{tag}|t1"] for r in R]); po = np.array([r[f"po|{v}|{tag}|t1"] for r in R])
                else:
                    q = (0.1, 0.5, 1.0, 2.0).index(w); has = np.array([f"ww|{v}|{tag}|t1" in r for r in R])     # no key = empty known set: the prior decides
                    ok = np.array([(not r[f"ww|{v}|{tag}|t1"][q]) if h else abs(r["Ltrue"]) <= w for r, h in zip(R, has)]); po = np.array([r[f"pw|{v}|{tag}|t1"][q] if h else float(pa(r["pri"], w)) for r, h in zip(R, has)])
                a = frac(ok, one, sky); c1 = po <= 0.1; c2 = po <= 0.01; pr_ = frac(Lt <= w, one, sky); o65 = J65.get(f"P1|{T}|{k65}|{kw}") if v == "ref" else None
                rows.append([f"{T} yr", lab(tag)+(", Earth terms removed" if v == "A" else ""), f"{w:g}", "—" if o65 is None else f"{o65['right'][0]:.3f}", f3(a), f"{a[0]-pr_[0]:+.3f}", "—" if o65 is None else f"{o65['cert01']:.2f}", f"{c1.sum()/nsky:.2f}", f"{c2.sum()/nsky:.2f}", f"{ok[c1].mean():.3f}" if c1.any() else "—", f"{pr_[0]:.3f}"])
                OUT[f"win|{T}|{tag}|{v}|{w:g}"] = dict(right=list(a[:3]), cert01=float(c1.sum()/nsky), cert001=float(c2.sum()/nsky), prior=float(pr_[0]))
H2 = ["Span", "Known", "Window [pc]", "Right, Job 65 (old template)", "Right, Job 66 [95%]", "Job 66 minus prior alone", "Certified per sky p = 0.1, Job 65", "Job 66", "Certified per sky p = 0.01, Job 66", "Right among certified (0.1)", "Prior alone: right"]
table("E2", H2, rows); W("table1_windows.csv", [x.lower().replace(" ", "_") for x in H2], rows, "Part 1: fixed windows 0.1 to 2 pc for 'right' and 'certified'; 200 skies, timing x1")

# ---------------- E3: what did not change (delay-off arms, diagnostics) and the grid ----------------
O45 = parts(61, "main_45"); R45 = DATA[45]; assert [(r["sky"], r["psr"]) for r in O45] == [(r["sky"], r["psr"]) for r in R45]
offk = [k for k in O45[0] if k[:2] == "w|" and k.split("|")[1] in ("q1", "q2", "q2s", "off")]; ndiff = sum(a[k] != b[k] for a, b in zip(O45, R45) for k in offk if k in a and k in b)
dk = ("d_bun", "d_bunE", "d_dphi", "d_cmp", "d_kap", "d_mov", "d_pf"); dmax = max(float(np.max(np.abs(np.asarray(a[k+s], float)-np.asarray(b[k+s], float)))) for a, b in zip(O45, R45) for k in dk for s in ("@12", "@det") if k+s in a and np.size(a[k+s]))
OUT["unchanged"] = dict(delay_off_flags=len(offk)*len(O45), delay_off_differ=int(ndiff), diagnostics_max_abs_diff=dmax); print(f"delay-off arms: {ndiff} of {len(offk)*len(O45)} flags differ from Job 61; diagnostics (shares, phase errors, ...) largest difference {dmax:.2e}")
rows = []
for T in (45, 30, 20, 15):
    R = DATA.get(T) or parts(66, f"main_{T}"); x = np.array([r["j_dL"]/r["j66_dL"] for r in R if "j66_dL" in r]); M = np.array([r["j66_M"] for r in R if "j66_dL" in r]); neg = np.mean([r["j66_neg"] for r in R if "j66_dL" in r]); cap = sum(r["j66_cap"] for r in R if "j66_dL" in r)
    rows.append([f"{T} yr", f"{np.median(x):.3f}", f"{np.percentile(x, 90):.3f}", f"{x.max():.2f}", f"{(x > 1.001).mean():.3f}", f"{np.median(M):.0f}", f"{M.max():.0f}", f"{neg:.3f}", cap]); OUT[f"grid|{T}"] = dict(median=float(np.median(x)), p90=float(np.percentile(x, 90)), max=float(x.max()), frac_finer=float((x > 1.001).mean()), neg=float(neg), cap=int(cap))
table("E3grid", ["Span", "Grid finer than Job 61's by: median", "90th pct", "maximum", "Fraction of pulsar cases with a finer grid", "Grid points: median", "maximum", "Fraction of cases where the range reaches distance zero (template held at zero distance there)", "Cases capped"], rows)

# ---------------- E4: tally step 4 old and new; time delay ----------------
rows = []
for n in ("det", 12):
    for step, what, T in (("1", "known binaries and timing noise only", 45), ("2", "add the faint background", 45), ("3", "add every other binary", 45), ("4", "add the time delay", 45), ("5", "timing ×10", 45), ("6", "perfect timing", 45), ("7", "30-year span", 30), ("7", "20-year span", 20), ("7", "15-year span", 15), ("2 swapped", "binaries first (no faint background)", 45)):
        k = f"tally|{n}|{step}|{T}"; a = N61[k]; b = N66[k]; rows.append([lab(n), step, what, f"{a[0]*135:.1f}", f"{b[0]*135:.1f}", f"{(b[0]-a[0])*135:+.1f}", f"{a[0]:.3f}", f3(b)])
H4 = ["Known", "Step", "What is added", "Right of 135, Job 61 template", "Job 66 template", "Change", "Fraction, Job 61", "Fraction, Job 66 [95%]"]
table("E4", H4, rows); W("table3_running_tally_vs_job61.csv", [x.lower().replace(" ", "_") for x in H4], rows, "Part 3: the running tally under the old and the new template (steps 1-3 and '2 swapped' have the time delay off and are identical by construction)")

# ---------------- E5: per-bin model with sigma_eff (Job 64) as the prior width, 45 yr ----------------
rows = []
if os.environ.get("JOB66_MODEL", "1") == "1":
    S64 = {(r["sky"], r["psr"]): r for j in range(100, 300) for r in pickle.load(open(f"job64_data/parts_45/sky_{j:03d}.pkl", "rb"))[0]}
    def one(a):
        q, sfx, tag = a; r = R45[q]; rg = np.random.default_rng([61, 4, q, len(sfx)]); kap = r["d_kap"+sfx]; b = np.clip(r["d_bun"+sfx].astype(float), 1e-9, 1-1e-9); n = len(kap); Pn = (1-b)/b
        Cn = (rg.normal(0, 1, n)+1j*rg.normal(0, 1, n))*np.sqrt(Pn/2); s = S64[(r["sky"], r["psr"])]; sd = float(r["pri"]); se = (sd**-2+np.sum(1.0/s[f"c_sLf|{tag}"]**2))**-0.5
        return A.model_dec(lambda Lt: np.exp(1j*kap*Lt)*(1+Cn), kap, 2.0/Pn, sd, r["Ltrue"]), A.model_dec(lambda Lt: np.exp(1j*kap*Lt)*(1+Cn), kap, 2.0/Pn, se, r["Ltrue"]/sd*se)
    _ONE = one
    def _c(a): return _ONE(a)
    with mp.get_context("fork").Pool(int(os.environ.get("JOB61_NW", "10"))) as pool:
        for sfx, nm, tag in (("@det", "det", "det"), ("@12", 12, "12")):
            cand = np.array([q for q, r in enumerate(R45) if "d_kap"+sfx in r]); pick = np.sort(np.random.default_rng(613).choice(cand, min(4000, len(cand)), replace=False)); MR = pool.map(_c, [(int(q), sfx, tag) for q in pick], chunksize=20)
            sk66 = np.mean([not R45[q][f"w|ref|{nm}|t1"] for q in pick]); sk61 = np.mean([not O45[q][f"w|ref|{nm}|t1"] for q in pick]); c66 = np.mean([R45[q][f"po|ref|{nm}|t1"] <= 0.1 for q in pick]); c61 = np.mean([O45[q][f"po|ref|{nm}|t1"] <= 0.1 for q in pick])
            m0 = np.mean([x[0][0] for x in MR]); m1 = np.mean([x[1][0] for x in MR]); mc0 = np.mean([x[0][1] <= 0.1 for x in MR]); mc1 = np.mean([x[1][1] <= 0.1 for x in MR])
            rows.append([lab(nm), len(pick), f"{sk61:.3f}", f"{sk66:.3f}", f"{m0:.3f}", f"{m0-sk66:+.3f}", f"{m1:.3f}", f"{m1-sk66:+.3f}", f"{c61:.3f}", f"{c66:.3f}", f"{mc0:.3f}", f"{mc1:.3f}"])
            OUT[f"model_seff|{nm}"] = dict(sky61=float(sk61), sky66=float(sk66), model=float(m0), model_seff=float(m1), cert61=float(c61), cert66=float(c66), model_cert=float(mc0), model_seff_cert=float(mc1))
    H5 = ["Known", "Pulsar cases", "Sky, Job 61 template", "Sky, Job 66 template", "Per-bin model, real priors", "minus sky (Job 66)", "Per-bin model, prior width σ_eff", "minus sky (Job 66)", "Certified p = 0.1: sky Job 61", "sky Job 66", "model", "model with σ_eff"]
    table("E5", H5, rows); W("table4_per_bin_model_sigma_eff.csv", [x.lower().replace(" ", "_") for x in H5], rows, "Part 4.3: the per-bin model (phase only) with real priors and with Job 64's sigma_eff as the prior width, against the sky result; 45 yr; same pulsar cases")

# ---------------- E6: robustness beside Job 61; E7: every quotable number ----------------
rows = []
for k in N66:
    if k[:4] != "rob|": continue
    _, labl, T = k.split("|"); b = N66[k]; a = N61.get(k)
    rows.append([labl, f"{T} yr", b["nsky"], f"{b['n3']:.0f}", "—" if a is None else f"{a['det'][0]:.3f}", f3(b["det"]), "—" if a is None else f"{b['det'][0]-a['det'][0]:+.3f}", "—" if a is None else f"{a['n12'][0]:.3f}", f3(b["n12"]), "—" if a is None else f"{b['n12'][0]-a['n12'][0]:+.3f}",
                 "—" if a is None else f"{a['cert_det']:.2f}", f"{b['cert_det']:.2f}", "—" if a is None else f"{a['cert12']:.2f}", f"{b['cert12']:.2f}"])
H6 = ["Case", "Span", "Skies", "Detectable per sky (median)", "Detectable set right, Job 61", "Job 66 [95%]", "Change", "N = 12 right, Job 61", "Job 66 [95%]", "Change", "Certified per sky p = 0.1, detectable: Job 61", "Job 66", "N = 12: Job 61", "Job 66"]
table("E6", H6, rows); W("table5_robustness_vs_job61.csv", [x.lower().replace(" ", "_") for x in H6], rows, "Part 5: every robustness row beside its Job 61 value")
rows = []; full = []
def add(what, a, b, d=3, note=""): rows.append([what, f"{a:.{d}f}", f"{b:.{d}f}", f"{b-a:+.{d}f}", note])
for T in (45, 30, 20, 15):
    for n in ("det", 12, "all"): add(f"Fraction right, {lab(n)}, {T} yr", N61[f"P1|{T}|t1|ref|{n}"]["right"][0], N66[f"P1|{T}|t1|ref|{n}"]["right"][0])
for tl, tn in (("t10", "timing ×10"), ("tinf", "perfect timing")):
    for n in ("det", 12): add(f"Fraction right, {lab(n)}, 45 yr, {tn}", N61[f"P1|45|{tl}|ref|{n}"]["right"][0], N66[f"P1|45|{tl}|ref|{n}"]["right"][0])
for n in ("det", 12): add(f"Fraction right, {lab(n)}, 45 yr, unknown Earth terms removed", N61[f"P1|45|t1|A|{n}"]["right"][0], N66[f"P1|45|t1|A|{n}"]["right"][0])
for T in (45, 20, 15):
    for n in ("det", 12, "all"):
        for q, p in (("cert01", "0.1"), ("cert001", "0.01")): add(f"Certified per sky (p = {p}), {lab(n)}, {T} yr", N61[f"P1|{T}|t1|ref|{n}"][q], N66[f"P1|{T}|t1|ref|{n}"][q], 2)
for n in ("det", 12): add(f"Fraction right among certified (p = 0.1), {lab(n)}, 45 yr", N61[f"P1|45|t1|ref|{n}"]["right01"][0], N66[f"P1|45|t1|ref|{n}"]["right01"][0])
for n in ("det", 12):
    add(f"Tally step 4 (time delay on), {lab(n)}, pulsars of 135", N61[f"tally|{n}|4|45"][0]*135, N66[f"tally|{n}|4|45"][0]*135, 1); add(f"Fraction right with the time delay off, {lab(n)}, 45 yr", N61[f"delay|{n}|45"]["off"][0], N66[f"delay|{n}|45"]["off"][0], 3, "unchanged by construction")
    add(f"Per-bin model against sky, largest difference in fraction right, {lab(n)}", N61[f"model|{n}"]["worst_right"], N66[f"model|{n}"]["worst_right"]); add(f"same, fraction certified", N61[f"model|{n}"]["worst_cert"], N66[f"model|{n}"]["worst_cert"])
    add(f"Median share of its bins held by a known pulsar term, {lab(n)}, 45 yr", N61[f"share|45|{n}|pulsar term"]["q"][1], N66[f"share|45|{n}|pulsar term"]["q"][1], 3, "does not depend on the fit")
    for s in ("1", "10", "100"): add(f"Fraction right, every pulsar given prior width {s} pc, {lab(n)}, 45 yr", N61[f"width|{n}|{s}"]["right"][0], N66[f"width|{n}|{s}"]["right"][0])
for k in N66:
    if k[:4] == "rob|" and k in N61:
        _, labl, T = k.split("|"); add(f"Fraction right, twelve loudest, {labl}, {T} yr", N61[k]["n12"][0], N66[k]["n12"][0]); add(f"Fraction right, detectable set, {labl}, {T} yr", N61[k]["det"][0], N66[k]["det"][0])
table("P7", ["Quantity", "JOB61.md", "Job 66", "Difference", "Note"], rows); W("table7_supersedes_job61.csv", ["quantity", "job61_value", "job66_value", "difference", "note"], rows, "Part 7: numbers of JOB61.md the paper might quote, and their values with the full template")
for k in N66:                       # the complete list, every key the two analyses share
    a = N61.get(k); b = N66[k]
    if isinstance(b, dict) and a is not None:
        for q, v in b.items():
            v0 = a.get(q); x = v[0] if isinstance(v, list) and v and isinstance(v[0], (int, float)) else v; x0 = v0[0] if isinstance(v0, list) and v0 and isinstance(v0[0], (int, float)) else v0
            if isinstance(x, (int, float)) and isinstance(x0, (int, float)): full.append([k, q, f"{x0:.6g}", f"{x:.6g}", f"{x-x0:+.4g}"])
W("all_numbers_vs_job61.csv", ["key_in_job61_json", "field", "job61_value", "job66_value", "difference"], full, "every number the two analyses share (job61_data/job61.json against job66_data/job66.json)")
json.dump(OUT, open("job66_data/job66_extra.json", "w"), indent=1); json.dump(FILES, open("job66_data/files_extra.json", "w"), indent=1)
