# ================= JOB 59 -- tables for Parts 1-3 (reads job59_data/parts_{std,pat}_<span>/joint_XXX.pkl) =================
# Writes CSVs to PAPER_figures/job59_*.csv, markdown tables to job59_data/T_*.md, numbers to job59_data/job59.json.
import os, sys, csv, json, pickle
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac
import job58b_common as B
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = {}; NP = 135; ARR = B.load_array("flat")
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
def W(name, header, rows):
    with open(PF+name, "w", newline="") as fh: w = csv.writer(fh); w.writerow(header); w.writerows(rows)
    print(f"   wrote PAPER_figures/{name} ({len(rows)} rows)")
def MD(name, header, rows):
    s = "| " + " | ".join(header) + " |\n|" + "---|"*len(header) + "\n" + "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows) + "\n"
    open(f"job59_data/T_{name}.md", "w").write(s); print(f"\n--- {name} ---\n{s}")
def ld(tag, T, s0, s1):
    fs = [f"job59_data/parts_{tag}_{T}/joint_{j:03d}.pkl" for j in range(s0, s1)]
    if not all(os.path.exists(f) for f in fs): return None, None
    rec = []; info = []
    for f in fs: r_, i_ = pickle.load(open(f, "rb")); rec += r_; info += i_
    return rec, info
R = {}; I = {}
for T in (45, 20, 15):
    r_, i_ = ld("std", T, 100, 300)
    if r_ is not None: R[T] = r_; I[T] = i_
SKY = {T: np.array([r["sky"] for r in R[T]]) for T in R}; ONE = {T: np.ones(len(R[T]), bool) for T in R}
col = lambda T, k: np.array([r[k] for r in R[T]])
TM = {"t1": "×1", "t10": "×10", "tinf": "perfect"}; KN = {12: "12 binaries", "all": "every candidate", "com": "detectable set (common count)"}

# ---------------------------------------------------------------- Part 1
print("================ Part 1: the detectable set, background common to all pulsars ================")
rows = []; md = []
for T in sorted(R, reverse=True):
    n3 = np.array([d["n3"] for d in I[T]]); n5 = np.array([d["n5"] for d in I[T]]); ni = np.array([d["n_ind"] for d in I[T]]); nsk = len(n3)
    OUT[f"P1|{T}|count"] = dict(median=float(np.median(n3)), mean=float(n3.mean()), p10=float(np.percentile(n3, 10)), p90=float(np.percentile(n3, 90)), none=float((n3 == 0).mean()),
                                median5=float(np.median(n5)), mean5=float(n5.mean()), none5=float((n5 == 0).mean()), ind_median=float(np.median(ni)), ind_mean=float(ni.mean()))
    po = frac(np.abs(col(T, "Ltrue")) < 0.25, ONE[T], SKY[T]); OUT[f"P1|{T}|prior"] = list(po[:3])
    for t in ("t1", "t10"):
        k = f"w|ref|com|{t}"
        if not all(k in r for r in R[T]): continue
        a = frac(~col(T, k), ONE[T], SKY[T]); OUT[f"P1|{T}|{t}"] = list(a[:3])
        c = OUT[f"P1|{T}|count"]
        row = [f"{T} yr", TM[t], f"{c['median']:.0f}", f"{c['p10']:.0f}–{c['p90']:.0f}", f"{c['mean']:.2f}", f"{c['none']:.2f}", f"{c['median5']:.0f} ({c['mean5']:.2f})", f"{c['none5']:.2f}", f"{c['ind_median']:.0f}", f3(a), f"{a[0]*NP:.1f}"]
        md.append(row); rows.append([T, t, nsk] + [c[k_] for k_ in ("median", "p10", "p90", "mean", "none", "median5", "mean5", "none5", "ind_median", "ind_mean")] + [f"{x:.4f}" for x in a[:3]] + [f"{a[0]*NP:.2f}"])
    print(f"   {T} yr: prior alone {f3(po)}; skies with at least one detectable binary {1-OUT[f'P1|{T}|count']['none']:.3f} (threshold 5: {1-OUT[f'P1|{T}|count']['none5']:.3f})")
MD("P1_headline", ["Span", "Timing", "Detectable per sky, median", "10th–90th pct", "mean", "Skies with none", "At threshold 5: median (mean)", "Skies with none at 5", "Old count (independent), median", "Fraction right [95%]", "of 135"], md)
W("job59_P1_detectable.csv", ["span_yr", "timing", "n_skies", "detectable_median", "p10", "p90", "mean", "frac_skies_none", "thr5_median", "thr5_mean", "thr5_frac_skies_none", "independent_count_median", "independent_count_mean", "frac_right", "lo95", "hi95", "pulsars_right_of_135"], rows)
# fraction right by number detectable in the sky (45 yr)
if 45 in R:
    n3r = col(45, "n3"); ok = ~col(45, "w|ref|com|t1"); md = []
    for lo, hi in ((0, 0), (1, 2), (3, 4), (5, 7), (8, 99)):
        m = (n3r >= lo) & (n3r <= hi)
        if m.sum(): a = frac(ok, m, SKY[45]); md.append([f"{lo}" if lo == hi else (f"{lo}–{hi}" if hi < 99 else f"{lo} or more"), len(np.unique(SKY[45][m])), f3(a)])
    MD("P1_by_count", ["Detectable binaries in the sky", "Skies", "Fraction right [95%]"], md)
    rows = []; md = []
    for order, s2, l2, l3 in (("background first", "q2", "Add the faint background", "Add every other binary"), ("binaries first", "q2s", "Add every other binary", "Add the faint background")):
        seq = [("1", "Known binaries and timing noise only", 45, "w|q1|com|t1"), ("2", l2, 45, f"w|{s2}|com|t1"), ("3", l3, 45, "w|off|com|t1"), ("4", "Add the pulsar term's time delay (the reference)", 45, "w|ref|com|t1"),
               ("5", "Timing ×10", 45, "w|ref|com|t10"), ("6", "Perfect timing", 45, "w|ref|com|tinf")] + [(f"7", f"{T}-year span (timing ×1)", T, "w|ref|com|t1") for T in (20, 15) if T in R]
        for step, lab, T, key in seq:
            a = frac(~col(T, key), ONE[T], SKY[T]); rows.append([order, step, lab, T, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[0]*NP:.2f}"])
            if order == "background first": md.append([step, lab, f"{a[0]*NP:.1f}", f3(a)])
        OUT[f"P1|tally|{order}"] = [r[-1] for r in rows[-len(seq):]]
    md.append(["2–3 swapped", "Binaries first, then the faint background", " → ".join(OUT["P1|tally|binaries first"][:3]), ""])
    MD("P1_tally", ["Step", "What is added", "Right, of 135", "Fraction [95%]"], md)
    W("job59_P1_running_tally.csv", ["order", "step", "what_is_added", "span_yr", "frac_right", "lo95", "hi95", "count_of_135"], rows)

# ---------------------------------------------------------------- Part 2
print("\n================ Part 2: certified = posterior probability within 0.25 pc of the tallest peak >= 1 - p ================")
def smooth7(y): return np.array([y[max(i-3, 0):i+4].mean() for i in range(len(y))])
GG = np.arange(0.5, 100.01, 0.5)
def gate(m, ok, sky):
    """Job 52/57/58b margin gate: threshold for 90% purity on even skies, applied to odd skies.  Returns (per sky, purity tuple) or None"""
    m = np.where(np.isfinite(m), m, -np.inf); tr = sky % 2 == 0; nho = len(np.unique(sky[~tr])); o = np.argsort(-m[tr]); okt = ok[tr][o]; mt = m[tr][o]
    ps = smooth7(np.array([okt[:max(int(round(g/100*len(okt))), 1)].mean() for g in GG]))
    if not (ps >= 0.90).any(): return None
    gi = np.where(ps >= 0.90)[0][-1]; thr = mt[max(int(round(GG[gi]/100*len(okt))), 1)-1]; sel = (~tr) & (m >= thr)
    return sel.sum()/nho, frac(ok, sel, sky), sel
rows = []; md = []; who = {}
names = np.array(ARR["psr"]); sig = np.asarray(ARR["sig_pc"])
for T in sorted(R, reverse=True):
    nsk = len(np.unique(SKY[T])); psr = col(T, "psr")
    for kn in (12, "com", "all"):
        for t in ("t1", "t10"):
            wk = f"w|ref|{kn}|{t}"
            if not all(wk in r for r in R[T]): continue
            ok = ~col(T, wk); po = col(T, f"po|ref|{kn}|{t}").astype(float); m = col(T, f"m|ref|{kn}|{t}").astype(float)
            g = gate(m, ok, SKY[T]); gs = "none reaches 90%" if g is None else f"{g[0]:.1f} (purity {g[1][0]:.2f})"
            line = [f"{T} yr", TM[t], KN[kn], gs]; crow = [T, t, kn, nsk, "" if g is None else f"{g[0]:.3f}", "" if g is None else f"{g[1][0]:.4f}"]
            for p in (0.1, 0.01):
                c = po <= p; nc = int(c.sum()); pu = frac(ok, c, SKY[T]) if nc else (np.nan,)*3; claim = float(1-po[c].mean()) if nc else np.nan
                se = np.sqrt(max(claim*(1-claim), 1e-12)/nc) if nc else np.nan; z = (pu[0]-claim)/se if nc else np.nan
                few = (sig[psr[c]] < 6).mean() if nc else np.nan
                line += [f"{nc/nsk:.2f}", (f"{pu[0]:.3f} [{pu[1]:.3f}, {pu[2]:.3f}]" if nc else "—"), (f"{claim:.3f}" if nc else "—")]
                crow += [f"{nc/nsk:.4f}", nc] + ([f"{pu[0]:.4f}", f"{pu[1]:.4f}", f"{pu[2]:.4f}", f"{claim:.4f}", f"{z:.2f}", f"{few:.3f}"] if nc else [""]*6)
                OUT[f"P2|{T}|{kn}|{t}|p{p}"] = dict(per_sky=nc/nsk, n=nc, purity=list(pu[:3]) if nc else None, claimed=claim, z=z, frac_sigma_lt_6=float(few) if nc else None)
                who[(T, kn, t, p)] = np.bincount(psr[c], minlength=NP)/nsk; who[(T, kn, t, p, "ok")] = np.bincount(psr[c & ok], minlength=NP)
            OUT[f"P2|{T}|{kn}|{t}|gate"] = None if g is None else dict(per_sky=float(g[0]), purity=list(g[1][:3]))
            if g is not None: who[(T, kn, t, "gate")] = np.bincount(psr[g[2]], minlength=NP)/len(np.unique(SKY[T][SKY[T] % 2 == 1]))
            md.append(line); rows.append(crow)
MD("P2_certified", ["Span", "Timing", "Known", "Gate: certified per sky", "p = 0.1: certified per sky", "right among them [95%]", "mean claimed", "p = 0.01: certified per sky", "right among them [95%]", "mean claimed"], md)
W("job59_P2_certified.csv", ["span_yr", "timing", "known_set", "n_skies", "gate_per_sky", "gate_purity", "p0.1_per_sky", "p0.1_n", "p0.1_frac_right", "lo95", "hi95", "p0.1_mean_claimed", "p0.1_right_minus_claimed_in_std_err", "p0.1_frac_sigma_d_lt_6pc",
                             "p0.01_per_sky", "p0.01_n", "p0.01_frac_right", "lo95", "hi95", "p0.01_mean_claimed", "p0.01_right_minus_claimed_in_std_err", "p0.01_frac_sigma_d_lt_6pc"], rows)
# who is certified
o = np.argsort(sig); rows = []; md = []
keys = [(45, 12, "t1"), (45, 12, "t10"), (45, "com", "t1"), (20, 12, "t1"), (15, 12, "t1")]
for i in o:
    row = [names[i], f"{sig[i]:.2f}"]
    for (T, kn, t) in keys:
        for p in (0.1, 0.01, "gate"):
            x = who.get((T, kn, t, p)); row.append("" if x is None else f"{x[i]:.3f}")
    rows.append(row)
    if len(md) < 14: md.append([names[i].replace("-", "−"), f"{sig[i]:.2f}"] + [row[2+3*k+q] for k in (0, 2, 1) for q in (0, 1, 2)] + [row[2+3*3], row[2+3*4]])
hdr = ["psr", "sigma_d_pc"] + [f"{T}yr_{kn}_{t}_{'gate' if p == 'gate' else 'p'+str(p)}" for (T, kn, t) in keys for p in (0.1, 0.01, "gate")]
W("job59_P2_who.csv", hdr, rows)
MD("P2_who", ["Pulsar", "σ_d [pc]", "12 known: p = 0.1", "p = 0.01", "gate", "Detectable set: p = 0.1", "p = 0.01", "gate", "12 known, timing ×10: p = 0.1", "p = 0.01", "gate", "12 known, 20 yr: p = 0.1", "12 known, 15 yr: p = 0.1"], md)
for (T, kn, t) in keys:
    for p in (0.1, 0.01):
        if (T, kn, t, p) not in who: continue
        x = who[(T, kn, t, p)]; tot = x.sum(); top = np.argsort(-x)[:8]
        OUT[f"P2|who|{T}|{kn}|{t}|p{p}"] = dict(total=float(tot), five=float(x[sig < 6].sum()), top=[(names[i], float(x[i])) for i in top if x[i] > 0])
        print(f"   {T} yr, {KN[kn]}, timing {TM[t]}, p = {p}: {tot:.2f} per sky; the five with sigma_d < 6 pc hold {x[sig < 6].sum():.2f}; top: " + ", ".join(f"{names[i]} {x[i]:.2f}" for i in top if x[i] > 0))
# prior alone: which pulsars the prior certifies with no data at all
from scipy.special import erf
pp = 1.0-erf(0.25/(np.sqrt(2)*np.maximum(sig, 0.05)))/erf(3/np.sqrt(2)); OUT["P2|prior_alone"] = dict(p01=[names[i] for i in np.where(pp <= 0.1)[0]], p001=[names[i] for i in np.where(pp <= 0.01)[0]], J0437=float(pp[o[0]]))
print(f"   prior alone certifies at p = 0.1: {OUT['P2|prior_alone']['p01']}; at p = 0.01: {OUT['P2|prior_alone']['p001']}  (probability outside for {names[o[0]]}: {pp[o[0]]:.4f})")

# ---------------------------------------------------------------- Part 3
print("\n================ Part 3: antenna patterns in the distance fit (skies 100-199, twelve known) ================")
rows = []; md = []; md10 = []; rows10 = []
for T in (45, 15):
    Pr, Pi = ld("pat", T, 100, 200)
    if Pr is None or T not in R: print(f"   {T} yr: not run"); continue
    Sr = [r for r in R[T] if r["sky"] < 200]
    for lab, rec in (("as Job 58b (same amplitude in every pulsar)", Sr), ("with antenna patterns", Pr)):
        sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool); ok = ~np.array([r["w|ref|12|t1"] for r in rec]); po = np.array([r["po|ref|12|t1"] for r in rec]); nsk = len(np.unique(sky))
        a = frac(ok, one, sky); sh = np.concatenate([r["d_bun_on"] for r in rec]); q = np.percentile(sh, [10, 50, 90]); c1 = po <= 0.1; c2 = po <= 0.01
        pu1 = frac(ok, c1, sky) if c1.sum() else (np.nan,)*3; pu2 = frac(ok, c2, sky) if c2.sum() else (np.nan,)*3
        md.append([f"{T} yr", lab, f3(a), f"{a[0]*NP:.1f}", f"{c1.sum()/nsk:.2f}", f"{pu1[0]:.3f}", f"{c2.sum()/nsk:.2f}", f"{pu2[0]:.3f}", f"{q[0]:.3f} / {q[1]:.3f} / {q[2]:.3f}"])
        rows.append([T, lab, nsk, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{c1.sum()/nsk:.4f}", f"{pu1[0]:.4f}", f"{c2.sum()/nsk:.4f}", f"{pu2[0]:.4f}", f"{q[0]:.4f}", f"{q[1]:.4f}", f"{q[2]:.4f}"])
        OUT[f"P3|{T}|{'pat' if rec is Pr else 'std'}"] = dict(frac=list(a[:3]), cert01=float(c1.sum()/nsk), pur01=float(pu1[0]), cert001=float(c2.sum()/nsk), pur001=float(pu2[0]), share=list(map(float, q)))
    if T == 45:
        g = np.concatenate([r["g12"] for r in Pr]); OUT["P3|gain"] = dict(mean=float(g.mean()), q=list(map(float, np.percentile(g, [10, 50, 90]))))
        print(f"   antenna-pattern power factor of the twelve known binaries in a pulsar: mean {g.mean():.3f}, 10th / median / 90th pct {np.percentile(g, 10):.3f} / {np.median(g):.3f} / {np.percentile(g, 90):.3f}")
    for i in o[:10]:
        v = []
        for rec in (Sr, Pr):
            rr = [r for r in rec if r["psr"] == i]; v += [np.mean([not r["w|ref|12|t1"] for r in rr]), np.mean([r["po|ref|12|t1"] <= 0.1 for r in rr])]
        rows10.append([T, names[i], f"{sig[i]:.2f}"] + [f"{x:.2f}" for x in v])
        if T == 45: md10.append([names[i].replace("-", "−"), f"{sig[i]:.2f}"] + [f"{x:.2f}" for x in v])
    if T == 15:
        for k, i in enumerate(o[:10]): md10[k] += rows10[-10+k][3:]
if md:
    MD("P3_headline", ["Span", "Fit", "Fraction right [95%]", "of 135", "Certified per sky, p = 0.1", "right among them", "Certified per sky, p = 0.01", "right among them", "Share of its bins held by a known pulsar term: 10th / median / 90th pct"], md)
    MD("P3_ten", ["Pulsar", "σ_d [pc]", "45 yr right, as 58b", "certified", "right, patterns", "certified", "15 yr right, as 58b", "certified", "right, patterns", "certified"], md10)
    W("job59_P3_patterns.csv", ["span_yr", "fit", "n_skies", "frac_right", "lo95", "hi95", "certified_per_sky_p0.1", "frac_right_among_p0.1", "certified_per_sky_p0.01", "frac_right_among_p0.01", "share_p10", "share_median", "share_p90"], rows)
    W("job59_P3_ten_tightest.csv", ["span_yr", "psr", "sigma_d_pc", "right_as_58b", "certified_p0.1_as_58b", "right_patterns", "certified_p0.1_patterns"], rows10)
json.dump(OUT, open("job59_data/job59.json", "w"), indent=1)
