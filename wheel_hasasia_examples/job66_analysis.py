# ================= JOB 66 -- analysis: job66_analysis.py on the full-template run (job66_data/), output in PAPER_figures/paper_v2/ =================
# job61_analysis.py on the full-template run.  Population: the NEW skies (job66_data/holo_ng15: gsmf_phi0_log10 = -2.18, amplitude 2.43e-15 at 1/yr; Matt, 28 Nov).
#   python job66_analysis.py        reads job66_data/parts_ng_*/joint_XXX.pkl; writes PAPER_figures/paper_v2/*.csv|json|png, job66_data/an_ng/T_*.md, job66_data/an_ng/job66.json
#   45 yr: parts_ng_45_full (kind full).  20 yr: parts_ng_20 (no "every candidate"), skies 100-149 replaced by parts_ng_20_all.  30, 15 yr: "every candidate" on skies 100-149 only.
#   A known set stored for only some skies is reported over those skies (the label says how many).  Runs with whatever spans and variants exist.
# "Right": tallest posterior peak within 0.25 pc of the truth (same grid window as the probability).
# "Certified at p": posterior probability more than 0.25 pc from the tallest peak <= p.
import os, sys, csv, json, glob, pickle, subprocess
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import multiprocessing as mp
import numpy as np
from scipy.special import erf, i0e, i1e
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
BASE = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/"); os.chdir(BASE); sys.path.insert(0, BASE)
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/"); os.makedirs(PF, exist_ok=True)
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
OD = "job66_data/an_ng"+__import__("os").environ.get("JOB66_SFX", "")+"/"; os.makedirs(OD, exist_ok=True); POP = "ng"
DIRS = {"ng_45": ["ng_45_full"], "ng_20": ["ng_20", "ng_20_all"]}
CFGS = "Job 66: full pulsar-term template (frequency, amplitude and phase follow the trial distance); holodeck skies with gsmf_phi0_log10 = -2.18 (amplitude 2.43e-15 at 1/yr, the NANOGrav 15-yr value; job66_holo_gen.py; upper-limit cut, faint background fixed); 135 pulsars of ipta_array.csv; 100 ns per 14 d; antenna patterns on; known sets ranked by common-background array SNR"
TW = 0.25; TOOTH = 9.7156e-9/1e-8; SIGS = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0); NL = (1, 3, 7, 12, 30, 100)
SETS = ["det", "det5", 1, 3, 7, 12, 30, 100, "all"]; LAB = {"det": "detectable set (SNR ≥ 3)", "det5": "detectable set at SNR ≥ 5", "all": "every candidate"}; lab = lambda n: LAB.get(n, f"{n} loudest")
OUT = {}; MD = {}; FILES = []
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
pa = lambda s: 1.0-erf(TW/(np.sqrt(2)*np.asarray(s, float)))/erf(3/np.sqrt(2))


def W(name, header, rows, func, note=""):
    with open(PF+name, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job66_analysis.py:{func}; {CFGS}{'; '+note if note else ''}"]); w.writerow(header); w.writerows(rows)
    FILES.append((name, f"job66_analysis.py:{func}", note)); print(f"   wrote paper_v2/{name} ({len(rows)} rows)")


def ld(tag):
    fs = {}
    for d in DIRS.get(tag, [tag]): fs.update({os.path.basename(f): f for f in sorted(glob.glob(f"job66_data/parts_{d}/joint_*.pkl"))})       # later directories replace earlier ones, sky by sky
    fs = [fs[k] for k in sorted(fs)]; rec = []; info = []
    for f in fs:
        r, i = pickle.load(open(f, "rb")); rec += r; info += i
    return (rec, info) if fs else (None, None)


class Run:
    def __init__(self, tag):
        self.tag = tag; self.rec, self.info = ld(tag); self.ok = self.rec is not None
        if self.ok:
            self.sky = np.array([r["sky"] for r in self.rec]); self.nsky = len(np.unique(self.sky)); self.one = np.ones(len(self.rec), bool); self.npsr = len(self.rec)/self.nsky
            self.pri = np.array([r["pri"] for r in self.rec]); self.Lt = np.array([r["Ltrue"] for r in self.rec])
    def has(self, key): return any(key in r for r in self.rec)
    def m(self, key): return np.array([key in r for r in self.rec])                      # records that store this key (a known set run on only some skies)
    def nsk(self, key): return len(np.unique(self.sky[self.m(key)]))
    def right(self, key): return ~np.array([r[key] for r in self.rec if key in r])
    def fr(self, key): m = self.m(key); return frac(self.right(key), self.one[m], self.sky[m])
    def po(self, key): return np.array([r[key] for r in self.rec if key in r])
    def cert(self, v, n, t, p, sfx=""):
        kw = f"w|{v}|{n}|{t}{sfx}"; sky = self.sky[self.m(kw)]; c = self.po(f"po|{v}|{n}|{t}{sfx}") <= p; ok = self.right(kw); a = frac(ok, c, sky) if c.any() else (np.nan, np.nan, np.nan, 0)
        return c.sum()/len(np.unique(sky)), a, float(np.mean(1-self.po(f"po|{v}|{n}|{t}{sfx}")[c])) if c.any() else np.nan
    def known(self, n, key=None):
        inf = self.info if key is None else [d for d in self.info if d["sky"] in set(self.sky[self.m(key)].tolist())]
        if n == "det": x = np.array([d["n3"] for d in inf])
        elif n == "det5": x = np.array([d["n5"] for d in inf])
        elif n == "all": x = np.array([d["ncand"] for d in inf])
        else: x = np.array([min(n, d["ncand"]) for d in inf])
        return x


def rice(beta):
    s2 = (1-beta)/beta; k = 1.0/s2; return float(np.sqrt(np.pi*k)/2*(i0e(k/2)+i1e(k/2)))


def model_dec(z_of, kap, w, sd, Lt0):
    """per-bin model on the fit's own grid rule: returns (right, probability outside the window of the tallest peak)"""
    dL = min(0.05, (2*np.pi/float(kap.max()))/6.0); M = int(np.floor(6*sd/dL))+1
    if M > 2**22: dL = 6.0*sd*1.001/2**22; M = int(np.floor(6*sd/dL))+1
    L0 = -3*sd; it = int(np.clip(np.rint((Lt0-L0)/dL), 0, M-1)); Lt = L0+dL*it; z = z_of(Lt); S = np.empty(M)
    for c0 in range(0, M, 16384):
        L = L0+dL*np.arange(c0, min(c0+16384, M)); S[c0:c0+len(L)] = (w[:, None]*np.real(z[:, None]*np.exp(-1j*kap[:, None]*L[None, :]))).sum(0)-L**2/(2*sd**2)
    i0 = int(np.argmax(S)); nwf = int(np.floor(TW/dL+1e-9)); e = np.exp(S-S[i0]); return abs(i0-it) <= nwf, 1.0-e[max(i0-nwf, 0):i0+nwf+1].sum()/e.sum()


_MREC = None
def model_one(a):
    q, sfx = a; r = _MREC[q]; rg = np.random.default_rng([61, 4, q, len(sfx)]); kap = r["d_kap"+sfx]; b = np.clip(r["d_bun"+sfx].astype(float), 1e-9, 1-1e-9); n = len(kap); Pn = (1-b)/b
    Cn = (rg.normal(0, 1, n)+1j*rg.normal(0, 1, n))*np.sqrt(Pn/2); res = {}
    for tag, sd in [("census", float(r["pri"]))]+[(f"{s:g}", float(s)) for s in SIGS]:
        res[tag] = model_dec(lambda Lt: np.exp(1j*kap*Lt)*(1+Cn), kap, 2.0/Pn, sd, r["Ltrue"]/r["pri"]*sd)
    return res


def md_table(name, header, rows):
    MD[name] = "| " + " | ".join(header) + " |\n|" + "---|"*len(header) + "\n" + "\n".join("| " + " | ".join(str(x) for x in r) + " |" for r in rows) + "\n"


if __name__ == "__main__":
    R = {T: Run(f"{POP}_{T}") for T in (45, 30, 20, 15)}; R = {T: r for T, r in R.items() if r.ok}; M45 = R[45]
    print("runs:", {T: (r.nsky, len(r.rec)) for T, r in R.items()})
    # ============================== Part 1: headline ==============================================================
    print("\n================ Part 1: headline ================"); rows = []; mrows = []
    def row1(run, T, tl, n, v="ref", label=None):
        if not run.has(f"w|{v}|{n}|{tl}"): return
        ns_ = run.nsk(f"w|{v}|{n}|{tl}"); label = (label or lab(n))+(f" ({ns_} skies)" if ns_ != run.nsky else "")
        k = run.known(n, f"w|{v}|{n}|{tl}"); kq = (np.median(k), np.percentile(k, 10), np.percentile(k, 90)); a = run.fr(f"w|{v}|{n}|{tl}"); c1 = run.cert(v, n, tl, 0.1); c2 = run.cert(v, n, tl, 0.01)
        nm = label or lab(n); OUT[f"P1|{T}|{tl}|{v}|{n}"] = dict(known=list(map(float, kq)), right=list(a[:3]), cert01=float(c1[0]), right01=list(c1[1][:3]), claimed01=c1[2], cert001=float(c2[0]), right001=list(c2[1][:3]), claimed001=c2[2])
        rows.append([T, tl, nm, f"{kq[0]:.0f}", f"{kq[1]:.0f}", f"{kq[2]:.0f}"] + [f"{x:.4f}" for x in a[:3]] + [f"{a[0]*run.npsr:.2f}", f"{c1[0]:.3f}"] + [f"{x:.4f}" for x in c1[1][:3]] + [f"{c1[2]:.4f}", f"{c2[0]:.3f}"] + [f"{x:.4f}" for x in c2[1][:3]] + [f"{c2[2]:.4f}"])
        mrows.append([f"{T} yr", {"t1": "×1", "t10": "×10", "tinf": "perfect"}[tl], nm, f"{kq[0]:.0f} ({kq[1]:.0f}–{kq[2]:.0f})", f3(a), f"{a[0]*run.npsr:.1f}", f"{c1[0]:.2f}", f"{c1[1][0]:.3f}" if c1[1][3] else "—", f"{c2[0]:.2f}", f"{c2[1][0]:.3f}" if c2[1][3] else "—"])
        print(f"   {T} yr {tl:4s} {nm:<28s}: known {kq[0]:.0f} ({kq[1]:.0f}-{kq[2]:.0f})  right {f3(a)} = {a[0]*run.npsr:5.1f}  certified/sky p=0.1 {c1[0]:6.2f} (right {c1[1][0]:.3f}, claimed {c1[2]:.3f})  p=0.01 {c2[0]:6.2f} (right {c2[1][0]:.3f}, claimed {c2[2]:.3f})")
    for T, tl in [(45, "t1"), (45, "t10"), (45, "tinf"), (30, "t1"), (20, "t1"), (15, "t1")]:
        if T not in R: continue
        for n in SETS: row1(R[T], T, tl, n)
        if tl == "t1":
            run = R[T]; ok = np.abs(run.Lt) <= TW; a = frac(ok, run.one, run.sky); pp = pa(run.pri); c1 = pp <= 0.1; c2 = pp <= 0.01; OUT[f"P1|{T}|prior"] = dict(right=list(a[:3]), cert01=float(c1.sum()/run.nsky), cert001=float(c2.sum()/run.nsky), right01=float(ok[c1].mean()) if c1.any() else None)
            rows.append([T, "", "prior alone", 0, 0, 0] + [f"{x:.4f}" for x in a[:3]] + [f"{a[0]*run.npsr:.2f}", f"{c1.sum()/run.nsky:.3f}", f"{ok[c1].mean():.4f}" if c1.any() else "", "", "", "", f"{c2.sum()/run.nsky:.3f}", "", "", "", ""])
            mrows.append([f"{T} yr", "—", "prior alone", "0", f3(a), f"{a[0]*run.npsr:.1f}", f"{c1.sum()/run.nsky:.2f}", f"{ok[c1].mean():.3f}" if c1.any() else "—", f"{c2.sum()/run.nsky:.2f}", "—"])
            print(f"   {T} yr      prior alone: right {f3(a)}; certified by the prior alone per sky: p=0.1 {c1.sum()/run.nsky:.2f}, p=0.01 {c2.sum()/run.nsky:.2f}")
    for n in ("det", 12): row1(M45, 45, "t1", n, v="A", label=lab(n)+", unknown Earth terms removed")
    W("table1_headline.csv", ["span_yr", "timing", "known_set", "known_per_sky_median", "p10", "p90", "frac_right", "lo95", "hi95", "right_of_array", "certified_per_sky_p0.1", "frac_right_among_certified_p0.1", "lo95", "hi95", "mean_claimed_p0.1", "certified_per_sky_p0.01", "frac_right_among_certified_p0.01", "lo95", "hi95", "mean_claimed_p0.01"], rows, "Part 1")
    md_table("P1", ["Span", "Timing", "Known", "Known per sky, median (10th–90th)", "Fraction right [95%]", "of 135", "Certified per sky, p = 0.1", "right among them", "Certified per sky, p = 0.01", "right among them"], mrows)
    for T, run in R.items():
        n3 = run.known("det"); n5 = run.known("det5"); ni = np.array([d["n_ind"] for d in run.info]); OUT[f"count|{T}"] = dict(n3=[float(np.median(n3)), float(np.percentile(n3, 10)), float(np.percentile(n3, 90)), float(n3.mean())], none3=float((n3 == 0).mean()), n5=[float(np.median(n5)), float(n5.mean())], none5=float((n5 == 0).mean()), old=float(np.median(ni)))
        print(f"   {T} yr detectable per sky: median {np.median(n3):.0f} (10-90%: {np.percentile(n3, 10):.0f}-{np.percentile(n3, 90):.0f}; mean {n3.mean():.2f}); skies with none {np.mean(n3 == 0):.3f}; at 5: median {np.median(n5):.0f} (mean {n5.mean():.2f}), none {np.mean(n5 == 0):.3f}; independent-background count median {np.median(ni):.0f}")
    ov = np.array([len(set(d["top12"]) & set(d["top12_old"])) for d in M45.info]); OUT["top12_overlap"] = float(ov.mean()); print(f"   twelve loudest: mean overlap with the Job 58b ranking (no patterns, independent background) {ov.mean():.1f} of 12")
    # ---- Part 1b: fixed windows 0.1 to 2 pc (detectable set, twelve loudest; reference fit and unknown Earth terms removed) ----
    WN = (0.1, 0.25, 0.5, 1.0, 2.0); rows = []; paw = lambda s_, w_: np.maximum(1.0-erf(w_/(np.sqrt(2)*np.asarray(s_, float)))/erf(3/np.sqrt(2)), 0.0)
    for T in (45, 20):
        if T not in R: continue
        run = R[T]; Rr = run.rec; Lta = np.abs(run.Lt)
        for tag in ("det", 12):
            for v in ("ref", "A"):
                if not run.has(f"w|{v}|{tag}|t1"): continue
                for w in WN:
                    if w == 0.25: ok = np.array([not r[f"w|{v}|{tag}|t1"] for r in Rr]); po = np.array([r[f"po|{v}|{tag}|t1"] for r in Rr])
                    else:
                        q = (0.1, 0.5, 1.0, 2.0).index(w); hs = np.array([f"ww|{v}|{tag}|t1" in r for r in Rr])     # no key = empty known set: the prior decides
                        ok = np.array([(not r[f"ww|{v}|{tag}|t1"][q]) if h else abs(r["Ltrue"]) <= w for r, h in zip(Rr, hs)]); po = np.array([r[f"pw|{v}|{tag}|t1"][q] if h else float(paw(r["pri"], w)) for r, h in zip(Rr, hs)])
                    a = frac(ok, run.one, run.sky); c1 = po <= 0.1; c2 = po <= 0.01; pr_ = frac(Lta <= w, run.one, run.sky)
                    rows.append([f"{T} yr", lab(tag)+(", Earth terms removed" if v == "A" else ""), f"{w:g}", f3(a), f"{pr_[0]:.3f}", f"{a[0]-pr_[0]:+.3f}", f"{c1.sum()/run.nsky:.2f}", f"{c2.sum()/run.nsky:.2f}", f"{ok[c1].mean():.3f}" if c1.any() else "—"])
                    OUT[f"win|{T}|{tag}|{v}|{w:g}"] = dict(right=list(a[:3]), cert01=float(c1.sum()/run.nsky), cert001=float(c2.sum()/run.nsky), prior=float(pr_[0]))
    HW = ["Span", "Known", "Window [pc]", "Fraction right [95%]", "Prior alone: right", "Fit minus prior alone", "Certified per sky, p = 0.1", "Certified per sky, p = 0.01", "Right among certified (p = 0.1)"]
    W("table1_windows.csv", [x.lower().replace(" ", "_") for x in HW], rows, "Part 1b", "fixed windows 0.1 to 2 pc for 'right' and 'certified'; timing x1"); md_table("P1_windows", HW, rows)
    # ============================== Part 2: by pulsar =============================================================
    print("\n================ Part 2: by pulsar ================"); names = {}; rows = []; mrows = []
    for r in M45.rec: names[r["psr"]] = (r["name"], r["pri"])
    order = sorted(names, key=lambda i: names[i][1]); BY = {}
    for T in (45, 15):
        if T not in R: continue
        run = R[T]; ps = np.array([r["psr"] for r in run.rec])
        for n in ("det", 12):
            w = run.right(f"w|ref|{n}|t1"); po = run.po(f"po|ref|{n}|t1")
            for i in order: m = ps == i; BY[(T, n, i)] = (w[m].mean(), (po[m] <= 0.1).mean(), (po[m] <= 0.01).mean())
        for i in order: BY[(T, "prior", i)] = float((np.abs(run.Lt[ps == i]) <= TW).mean())
    for i in order:
        nm, sd = names[i]; pr = float(erf(TW/(np.sqrt(2)*sd))/erf(2.9/np.sqrt(2))) ; row = [nm, f"{sd:.2f}", f"{6*sd/TOOTH:.1f}", f"{min(pr, 1):.4f}", f"{float(pa(sd)):.4f}"]
        for T in (45, 15):
            for n in ("det", 12): row += [f"{x:.3f}" for x in BY.get((T, n, i), (np.nan,)*3)]
        rows.append(row)
    W("table2_by_pulsar.csv", ["pulsar", "sigma_d_pc", "K_10nHz_90deg", "prior_alone_frac_right_analytic", "prior_alone_prob_outside_0.25pc"] + [f"{T}yr_{n}_{q}" for T in (45, 15) for n in ("detectable", "N12") for q in ("frac_right", "frac_certified_p0.1", "frac_certified_p0.01")], rows, "Part 2", "one row per pulsar, sorted by sigma_d; fractions are over the 200 skies")
    md_table("P2", ["Pulsar", "σ_d [pc]", "K at 10 nHz, 90°", "Prior alone: right", "45 yr detectable: right", "cert. p = 0.1", "p = 0.01", "45 yr N = 12: right", "cert. p = 0.1", "p = 0.01", "15 yr detectable: right", "cert. p = 0.1", "15 yr N = 12: right", "cert. p = 0.1"], [[r[0], r[1], r[2], r[3], r[5], r[6], r[7], r[8], r[9], r[10], r[11], r[12], r[14], r[15]] for r in rows[:20]])
    OUT["by_psr"] = {names[i][0]: dict(sd=names[i][1], det45=list(map(float, BY[(45, "det", i)])), n12_45=list(map(float, BY[(45, 12, i)]))) for i in order[:8]}
    for n in ("det", 12):
        for p_, k in ((0.1, 1), (0.01, 2)):
            tot = sum(BY[(45, n, i)][k] for i in order); five = sum(BY[(45, n, i)][k] for i in order if names[i][1] < 6); j0 = BY[(45, n, order[0])][k]
            OUT[f"who|{n}|{p_}"] = dict(total=float(tot), five=float(five), j0437=float(j0)); print(f"   45 yr {lab(n)}: certified per sky at p={p_}: {tot:.2f}; of which sigma_d < 6 pc: {five:.2f} ({five/max(tot, 1e-9):.2f}); {names[order[0]][0]}: {j0:.2f} ({j0/max(tot, 1e-9):.2f})")
    # ============================== Part 3: running tally =========================================================
    print("\n================ Part 3: running tally ================"); rows = []; mrows = []
    for n in ("det", 12):
        seq = [("1", "known binaries and timing noise only", 45, f"w|q1|{n}|t1"), ("2", "add the faint background", 45, f"w|q2|{n}|t1"), ("3", "add every other binary", 45, f"w|off|{n}|t1"), ("4", "add the pulsar term's time delay (the reference)", 45, f"w|ref|{n}|t1"),
               ("5", "timing ×10", 45, f"w|ref|{n}|t10"), ("6", "perfect timing", 45, f"w|ref|{n}|tinf")] + [("7", f"{T}-year span (timing ×1)", T, f"w|ref|{n}|t1") for T in (30, 20, 15) if T in R] + [("2 swapped", "binaries first: add every other binary (no faint background)", 45, f"w|q2s|{n}|t1")]
        line = []
        for step, what, T, key in seq:
            a = R[T].fr(key); rows.append([lab(n), step, what, T, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[0]*135:.2f}"]); mrows.append([lab(n), step, what, f"{a[0]*135:.1f}", f3(a)]); line.append(f"{a[0]*135:.1f}"); OUT[f"tally|{n}|{step}|{T}"] = list(a[:3])
        print(f"   {lab(n)}: " + " -> ".join(line))
    W("table3_running_tally.csv", ["known_set", "step", "what_is_added", "span_yr", "frac_right", "lo95", "hi95", "right_of_135"], rows, "Part 3")
    md_table("P3", ["Known", "Step", "What is added", "Right, of 135", "Fraction [95%]"], mrows)
    # ============================== Part 4: mechanism ============================================================
    print("\n================ Part 4: mechanism ================"); rows = []; mrows = []; SH = {}
    cat = lambda run, k: np.concatenate([r[k] for r in run.rec if k in r]).astype(float)
    for T in (15, 20, 30, 45):
        if T not in R: continue
        for sfx, nm in (("@det", "det"), ("@12", 12)):
            for key, term in (("d_bun", "pulsar term"), ("d_bunE", "Earth term")):
                x = cat(R[T], key+sfx); q = np.percentile(x, [10, 50, 90]); SH[(T, nm, term)] = q; OUT[f"share|{T}|{nm}|{term}"] = dict(q=q.tolist(), gt01=float(np.mean(x > 0.1)), gt05=float(np.mean(x > 0.5)), n=int(len(x)))
                rows.append([T, lab(nm), term, len(x)] + [f"{v:.5f}" for v in q] + [f"{np.mean(x > 0.1):.4f}", f"{np.mean(x > 0.5):.4f}"]); mrows.append([f"{T} yr", lab(nm), term, f"{q[0]:.3f} / {q[1]:.3f} / {q[2]:.3f}", f"{np.mean(x > 0.1):.2f}", f"{np.mean(x > 0.5):.2f}"])
                print(f"   {T} yr {lab(nm):<26s} share as {term:<12s}: 10/50/90% {q.round(4)}; above 0.1 {np.mean(x > 0.1):.3f}; above 0.5 {np.mean(x > 0.5):.3f}  ({len(x)} pairs)")
    W("table4_shares.csv", ["span_yr", "known_set", "term", "n_pairs", "share_p10", "share_median", "share_p90", "frac_above_0.1", "frac_above_0.5"], rows, "Part 4.1", "share = own power in its bins / (own + unmodelled power of the reference fit in the same bins, weighted by its leakage profile)")
    md_table("P4_shares", ["Span", "Known", "As", "Share 10th / median / 90th pct", "Fraction above 0.1", "above 0.5"], mrows)
    # 4.2 phase error against share
    rowsJ = []; hb = np.concatenate([[0], np.geomspace(1e-4, 1.0, 81)]); HH = {}; mrows = []; xs = np.geomspace(1e-4, 0.999, 200); TP = [T for T in (45, 20) if T in R]; fig, ax = plt.subplots(len(TP), 2, figsize=(11, 4.2*len(TP)), squeeze=False)
    for kT, T in enumerate(TP):
        ax[kT, 0].plot(xs, [rice(x) for x in xs], "k-", lw=1, label="exact relation")
        for (sfx, nm), col in zip((("@det", "det"), ("@12", 12)), ("C1", "C0")):
            bu = cat(R[T], "d_bun"+sfx); dp = cat(R[T], "d_dphi"+sfx); HH[(T, nm)] = np.histogram(bu, bins=hb)[0]; be8 = np.quantile(bu, np.linspace(0, 1, 9)); be8[-1] += 1e-9; nin = 0; pts = []
            for a, b in zip(be8[:-1], be8[1:]):
                m = (bu >= a) & (bu < b); bm = float(np.median(bu[m])); cex = float(np.mean([rice(x) for x in np.quantile(bu[m], np.linspace(0.025, 0.975, 20))])); c = np.cos(dp[m]); se = c.std()/np.sqrt(m.sum()); ok = abs(c.mean()-cex) <= 2*se; nin += ok
                rowsJ.append([T, lab(nm), f"{a:.6f}", f"{b:.6f}", f"{bm:.6f}", int(m.sum()), f"{c.mean():.4f}", f"{se:.4f}", f"{cex:.4f}", f"{(c.mean()-cex)/se:.2f}"]); pts.append((bm, c.mean(), se))
                mrows.append([f"{T} yr", lab(nm), f"{a:.4f}–{b:.4f}", int(m.sum()), f"{c.mean():.3f} ± {se:.3f}", f"{cex:.3f}", f"{(c.mean()-cex)/se:+.1f}"])
            OUT[f"rice|{T}|{nm}"] = int(nin); print(f"   phase error against share, {T} yr, {lab(nm)}: measured <cos dphi> within 2 standard errors of the exact relation in {nin} of 8 bins; largest |deviation| {max(abs(float(r[6])-float(r[8])) for r in rowsJ[-8:]):.3f}")
            pts = np.array(pts); ax[kT, 0].errorbar(pts[:, 0], pts[:, 1], yerr=2*pts[:, 2], fmt="o", color=col, ms=4, capsize=2, label=f"{lab(nm)}, {T} yr"); ax[kT, 1].step(hb[1:], HH[(T, nm)]/HH[(T, nm)].sum(), color=col, where="pre", label=f"{lab(nm)}, {T} yr")
        ax[kT, 0].set_xscale("log"); ax[kT, 0].set_xlabel("share of its bins held by the known pulsar term"); ax[kT, 0].set_ylabel(r"$\langle\cos\delta\phi\rangle$"); ax[kT, 0].legend(fontsize=8, frameon=False)
        ax[kT, 1].set_xscale("log"); ax[kT, 1].set_xlabel("share of its bins held by the known pulsar term"); ax[kT, 1].set_ylabel("fraction of (pulsar, binary) pairs"); ax[kT, 1].legend(fontsize=8, frameon=False)
    plt.tight_layout(); plt.savefig(PF+"fig1_phase_error_vs_share.png", dpi=160); plt.close()
    W("fig1_phase_error_vs_share.csv", ["span_yr", "known_set", "share_lo", "share_hi", "share_median", "n_pairs", "cos_dphi_measured", "standard_error", "cos_dphi_exact", "deviation_in_se"], rowsJ, "Part 4.2 / figure 1", "45 and 20 yr; eight equal-count bins of share; exact relation: <cos dphi> = sqrt(pi k)/2 exp(-k/2) [I0(k/2) + I1(k/2)], k = share/(1-share)")
    W("fig1_exact_curve.csv", ["share", "cos_dphi_exact"], [[f"{x:.6g}", f"{rice(x):.6f}"] for x in xs], "Part 4.2 / figure 1")
    W("fig1_share_histogram.csv", ["span_yr", "share_lo", "share_hi", "n_pairs_detectable_set", "n_pairs_12_loudest"], [[T, f"{hb[k]:.6g}", f"{hb[k+1]:.6g}", int(HH[(T, "det")][k]), int(HH[(T, 12)][k])] for T in TP for k in range(len(hb)-1)], "Part 4.2 / figure 1", "known pulsar terms")
    FILES.append(("fig1_phase_error_vs_share.png", "job66_analysis.py:Part 4.2 / figure 1", "quick look")); md_table("P4_rice", ["Span", "Known", "Share bin", "Pairs", "Measured ⟨cos δφ⟩ ± s.e.", "Exact", "Deviation [s.e.]"], mrows)
    # 4.3 per-bin model fed these shares; figure 5
    _MREC = M45.rec; rows = []; mrows = []; rows5 = []; worst = {}
    with mp.get_context("fork").Pool(int(os.environ.get("JOB61_NW", "10"))) as pool:
        for sfx, nm in (("@det", "det"), ("@12", 12)):
            cand = np.array([q for q, r in enumerate(M45.rec) if "d_kap"+sfx in r]); pick = np.sort(np.random.default_rng(613).choice(cand, min(4000, len(cand)), replace=False)); MR = pool.map(model_one, [(int(q), sfx) for q in pick], chunksize=20)
            for tag in ["census"]+[f"{s:g}" for s in SIGS]:
                sx = "" if tag == "census" else f"|s{tag}"; wk = f"w|ref|{nm}|t1{sx}"; pk = f"po|ref|{nm}|t1{sx}"
                sk = float(np.mean([not M45.rec[q][wk] for q in pick])); skc = float(np.mean([M45.rec[q][pk] <= 0.1 for q in pick])); md = float(np.mean([x[tag][0] for x in MR])); mdc = float(np.mean([x[tag][1] <= 0.1 for x in MR])); se = np.sqrt(max(md*(1-md), 1e-9)/len(pick))
                worst[(nm, "right")] = max(worst.get((nm, "right"), 0), abs(md-sk)); worst[(nm, "cert")] = max(worst.get((nm, "cert"), 0), abs(mdc-skc))
                rows.append([lab(nm), tag, len(pick), f"{sk:.4f}", f"{md:.4f}", f"{se:.4f}", f"{md-sk:+.4f}", f"{skc:.4f}", f"{mdc:.4f}", f"{mdc-skc:+.4f}"]); mrows.append([lab(nm), "real priors" if tag == "census" else f"{tag} pc", f"{sk:.3f}", f"{md:.3f}", f"{md-sk:+.3f}", f"{skc:.3f}", f"{mdc:.3f}", f"{mdc-skc:+.3f}"])
                print(f"   per-bin model, {lab(nm):<26s} {tag:>7s}: right sky {sk:.3f} model {md:.3f} ({md-sk:+.3f}) | certified p=0.1 sky {skc:.3f} model {mdc:.3f} ({mdc-skc:+.3f})")
            OUT[f"model|{nm}"] = dict(worst_right=float(worst[(nm, "right")]), worst_cert=float(worst[(nm, "cert")]), n=int(len(pick)))
    W("table4_per_bin_model.csv", ["known_set", "prior_width_pc_or_census", "n_pulsar_cases", "sky_frac_right", "model_frac_right", "model_se", "model_minus_sky", "sky_frac_certified_p0.1", "model_frac_certified_p0.1", "model_minus_sky"], rows, "Part 4.3", "45 yr; model: each known pulsar term = unit phasor + complex Gaussian of variance (1-share)/share, the fit's grid and prior; same pulsars in both columns")
    md_table("P4_model", ["Known", "Prior width", "Right: sky", "model", "difference", "Certified p = 0.1: sky", "model", "difference"], mrows)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2)); mrows = []
    for nm, col in (("det", "C1"), (12, "C0")):
        FR = []; CE = []
        for s in SIGS:
            a = M45.fr(f"w|ref|{nm}|t1|s{s:g}"); c = (M45.po(f"po|ref|{nm}|t1|s{s:g}") <= 0.1); cf = frac(c, M45.one, M45.sky); c2 = frac(M45.po(f"po|ref|{nm}|t1|s{s:g}") <= 0.01, M45.one, M45.sky); pr = float(erf(TW/(np.sqrt(2)*s))/erf(2.9/np.sqrt(2)))
            FR.append(a); CE.append(cf); rows5.append([lab(nm), s] + [f"{x:.4f}" for x in a[:3]] + [f"{x:.4f}" for x in cf[:3]] + [f"{x:.4f}" for x in c2[:3]] + [f"{min(pr, 1):.4f}", int(float(pa(s)) <= 0.1)]); OUT[f"width|{nm}|{s:g}"] = dict(right=list(a[:3]), cert=list(cf[:3]))
            mrows.append([lab(nm), f"{s:g}", f3(a), f3(cf), f3(c2), f"{min(pr, 1):.3f}"])
        FR = np.array(FR); CE = np.array(CE); ax[0].errorbar(SIGS, FR[:, 0], yerr=[FR[:, 0]-FR[:, 1], FR[:, 2]-FR[:, 0]], fmt="o-", color=col, ms=4, capsize=2, label=lab(nm)); ax[1].errorbar(SIGS, CE[:, 0], yerr=[CE[:, 0]-CE[:, 1], CE[:, 2]-CE[:, 0]], fmt="o-", color=col, ms=4, capsize=2, label=lab(nm))
    sx_ = np.geomspace(0.05, 500, 200); ax[0].plot(sx_, np.minimum(erf(TW/(np.sqrt(2)*sx_))/erf(2.9/np.sqrt(2)), 1), "k--", lw=1, label="prior alone"); ax[1].plot(sx_, (pa(sx_) <= 0.1).astype(float), "k--", lw=1, label="prior alone")
    for a_, yl in zip(ax, ("fraction of pulsars right", "fraction of pulsars certified (p = 0.1)")): a_.set_xscale("log"); a_.set_xlabel("prior width given to every pulsar [pc]"); a_.set_ylabel(yl); a_.legend(fontsize=8, frameon=False)
    plt.tight_layout(); plt.savefig(PF+"fig5_vs_prior_width.png", dpi=160); plt.close(); FILES.append(("fig5_vs_prior_width.png", "job66_analysis.py:Part 4.3 / figure 5", "quick look"))
    W("fig5_vs_prior_width.csv", ["known_set", "prior_width_pc", "frac_right", "lo95", "hi95", "frac_certified_p0.1", "lo95", "hi95", "frac_certified_p0.01", "lo95", "hi95", "prior_alone_frac_right", "prior_alone_certified_p0.1"], rows5, "Part 4.3 / figure 5", "45 yr, timing x1, 200 skies; every pulsar given the same prior width, truth kept at the same number of widths from the centre")
    md_table("P4_width", ["Known", "Prior width [pc]", "Fraction right [95%]", "Fraction certified, p = 0.1 [95%]", "p = 0.01 [95%]", "Prior alone: right"], mrows)
    # 4.4 the time delay
    mrows = []
    for nm, sfx in (("det", "@det"), (12, "@12")):
        row = [lab(nm)]
        for T in (45, 15):
            if T in R and R[T].has(f"w|off|{nm}|t1"): a = R[T].fr(f"w|off|{nm}|t1"); b = R[T].fr(f"w|ref|{nm}|t1"); row += [f3(a), f3(b)]; OUT[f"delay|{nm}|{T}"] = dict(off=list(a[:3]), on=list(b[:3]))
            else: row += ["—", "—"]
        pf = cat(M45, "d_pf"+sfx); mv = cat(M45, "d_mov"+sfx); c = np.concatenate([r["d_cmp"+sfx] for r in M45.rec if "d_cmp"+sfx in r]).astype(float); tot = c.sum(1); q = lambda x: np.percentile(x, [10, 50, 90])
        qq = dict(pf=q(pf), mv=q(mv), pulsar=q((c[:, 1]+c[:, 2]+c[:, 3]/2)/tot), earth=q((c[:, 0]+c[:, 3]/2)/tot), sea=q(c[:, 3]/tot), timing=q(c[:, 4]/tot), far=q(c[:, 1]/tot)); OUT[f"delay_diag|{nm}"] = {k: v.tolist() for k, v in qq.items()} | dict(mv_gt1=float(np.mean(mv > 1)))
        t3 = lambda v, d=2: " / ".join(f"{x:.{d}f}" for x in v); row += [t3(qq["pf"]), t3(qq["mv"], 1), f"{np.mean(mv > 1):.2f}", t3(qq["pulsar"]), t3(qq["earth"]), t3(qq["timing"], 3), t3(qq["sea"], 3)]; mrows.append(row)
        print(f"   time delay, {lab(nm)}: " + " | ".join(row[1:]))
    md_table("P4_delay", ["Known", "45 yr right, delay off", "delay on", "15 yr right, delay off", "delay on", "Power kept (10/50/90 pct)", "Bins moved (10/50/90)", "moved > 1 bin", "Competes with: other pulsar terms", "Earth terms", "timing noise", "faint background (in the two above)"], mrows)
    W("table4_time_delay.csv", ["known_set", "frac_right_45yr_delay_off", "frac_right_45yr_delay_on", "frac_right_15yr_delay_off", "frac_right_15yr_delay_on", "power_kept_p10_p50_p90", "bins_moved_p10_p50_p90", "frac_moved_more_than_1_bin", "share_of_unmodelled_other_pulsar_terms_p10_p50_p90", "share_of_unmodelled_earth_terms_p10_p50_p90", "share_of_unmodelled_timing_noise_p10_p50_p90", "share_of_unmodelled_faint_background_p10_p50_p90"], mrows, "Part 4.4", "45 yr diagnostics; half the faint background is counted with pulsar terms and half with Earth terms")
    # ============================== Part 5: robustness ============================================================
    print("\n================ Part 5: robustness ================"); rows = []; mrows = []
    V = [("ng", "this configuration (same 40 skies)", 40), ("ng_h0.7", "strain × 0.7 (every binary and the faint background)", 40), ("ng_h1.4", "strain × 1.4", 40), ("ngraw", "no upper-limit cut", 40), ("heavy", "heavy-binary case (Job 57 skies, amplitude 2.45e-15)", 40),
         ("ng_n60", "array resampled to 60 pulsars", 40), ("ng_n240", "array resampled to 240 pulsars", 40), ("ng_n480", "array resampled to 480 pulsars", 40), ("ng_nopat", "antenna patterns off", 40)]
    def rob(run, T, labl, nsk):
        m = run.sky < 100+nsk
        if m.sum() != len(m): run.rec = [r for r, k in zip(run.rec, m) if k]; run.info = [d for d in run.info if d["sky"] < 100+nsk]; run.sky = run.sky[m]; run.one = run.one[m]; run.pri = run.pri[m]; run.Lt = run.Lt[m]; run.nsky = len(np.unique(run.sky)); run.npsr = len(run.rec)/run.nsky
        n3 = run.known("det"); a = run.fr("w|ref|det|t1"); b = run.fr("w|ref|12|t1"); c1 = run.cert("ref", "det", "t1", 0.1)[0]; c2 = run.cert("ref", 12, "t1", 0.1)[0]; sh = float(np.median(cat(run, "d_bun@12")))
        rows.append([labl, T, run.nsky, f"{run.npsr:.0f}", f"{np.median(n3):.0f}", f"{n3.mean():.2f}"] + [f"{x:.4f}" for x in a[:3]] + [f"{x:.4f}" for x in b[:3]] + [f"{c1:.3f}", f"{c2:.3f}", f"{sh:.4f}"])
        mrows.append([labl, f"{T} yr", run.nsky, f"{np.median(n3):.0f} ({n3.mean():.1f})", f3(a), f3(b), f"{c1:.2f}", f"{c2:.2f}", f"{sh:.3f}"]); OUT[f"rob|{labl}|{T}"] = dict(det=list(a[:3]), n12=list(b[:3]), n3=float(np.median(n3)), cert_det=float(c1), cert12=float(c2), share=sh, nsky=int(run.nsky), npsr=float(run.npsr))
        print(f"   {labl:<38s} {T:3d} yr ({run.nsky} skies): detectable median {np.median(n3):.0f}; right det {f3(a)}; N=12 {f3(b)}; certified/sky p=0.1 det {c1:.2f}, N=12 {c2:.2f}; median share {sh:.3f}")
    for tag, labl, nsk in V:
        for T in (45, 15):
            run = Run(f"{tag}_{T}")
            if run.ok: rob(run, T, labl, nsk)
            else: print(f"   {labl} {T} yr: not run")
    for T, nsk in ((100, 20), (200, 10)):
        run = Run(f"{POP}_{T}")
        if run.ok: rob(run, T, f"{T}-year span", nsk)
    W("table5_robustness.csv", ["case", "span_yr", "n_skies", "n_pulsars", "detectable_median", "detectable_mean", "frac_right_detectable", "lo95", "hi95", "frac_right_N12", "lo95", "hi95", "certified_per_sky_p0.1_detectable", "certified_per_sky_p0.1_N12", "median_share_known_pulsar_term_N12"], rows, "Part 5", "skies 100-139 unless n_skies says otherwise")
    md_table("P5", ["Case", "Span", "Skies", "Detectable per sky, median (mean)", "Detectable set: fraction right [95%]", "N = 12: fraction right [95%]", "Certified per sky p = 0.1, detectable", "N = 12", "Median share, N = 12"], mrows)
    # ============================== Part 6: figure data 3 and 4 ==================================================
    json.dump(dict(head=HEAD, made_by="job66_analysis.py:Part 6.3", config=CFGS, share_known_pulsar_term_p10_p50_p90={f"{T}yr|{lab(nm)}": SH[(T, nm, "pulsar term")].tolist() for T in R for nm in ("det", 12)},
                   share_known_earth_term_p10_p50_p90={f"{T}yr|{lab(nm)}": SH[(T, nm, "Earth term")].tolist() for T in R for nm in ("det", 12)}, pulsars=[names[i][0] for i in order], sigma_d_pc=[names[i][1] for i in order]), open(PF+"fig3_map_overlay.json", "w"), indent=1)
    FILES.append(("fig3_map_overlay.json", "job66_analysis.py:Part 6.3", "shares of known pulsar terms (10th / median / 90th percentile) and the 135 sigma_d values, for overlay on the Job 58a map"))
    rows = []; fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for T, col in ((45, "C0"), (30, "C2"), (20, "C1"), (15, "C3")):
        if T not in R: continue
        xs_ = []; ys = []; cs = []
        for n in (1, 3, 7, 12, 30, 100, "all"):
            if f"P1|{T}|t1|ref|{n}" not in OUT: continue
            o = OUT[f"P1|{T}|t1|ref|{n}"]; x = o["known"][0]; xs_.append(x); ys.append(o["right"]); cs.append(o["cert01"]/135); rows.append([T, lab(n), f"{x:.0f}"] + [f"{v:.4f}" for v in o["right"]] + [f"{o['cert01']:.3f}", f"{o['cert001']:.3f}"])
        ys = np.array(ys); ax[0].errorbar(xs_, ys[:, 0], yerr=[ys[:, 0]-ys[:, 1], ys[:, 2]-ys[:, 0]], fmt="o-", color=col, ms=4, capsize=2, label=f"{T} yr"); ax[1].plot(xs_, np.array(cs)*135, "o-", color=col, ms=4, label=f"{T} yr")
        o = OUT[f"P1|{T}|t1|ref|det"]; rows.append([T, "detectable set (SNR >= 3)", f"{o['known'][0]:.0f}"] + [f"{v:.4f}" for v in o["right"]] + [f"{o['cert01']:.3f}", f"{o['cert001']:.3f}"])
        c = OUT[f"count|{T}"]["n3"]; rows.append([T, "detectable range p10-p90", f"{c[1]:.0f}-{c[2]:.0f}", "", "", "", "", ""])
        if T == 45:
            for a_ in ax: a_.axvspan(max(c[1], 0.8), c[2], color="0.85", zorder=0, label="detectable, 45 yr (10th–90th pct)")
    for a_, yl in zip(ax, ("fraction of pulsars right", "pulsars certified per sky (p = 0.1)")): a_.set_xscale("log"); a_.set_xlabel("number of binaries known (loudest first)"); a_.set_ylabel(yl); a_.legend(fontsize=8, frameon=False)
    ax[1].set_yscale("log"); plt.tight_layout(); plt.savefig(PF+"fig4_vs_number_known.png", dpi=160); plt.close(); FILES.append(("fig4_vs_number_known.png", "job66_analysis.py:Part 6.4", "quick look"))
    W("fig4_vs_number_known.csv", ["span_yr", "known_set", "binaries_known_median", "frac_right", "lo95", "hi95", "certified_per_sky_p0.1", "certified_per_sky_p0.01"], rows, "Part 6.4", "timing x1; 'every candidate' plotted at the median number of candidates")
    json.dump(OUT, open(OD+"job66.json", "w"), indent=1); json.dump(FILES, open(OD+"files_analysis.json", "w"), indent=1)
    for k, v in MD.items(): open(OD+f"T_{k}.md", "w").write(v)
    print("\nwrote", OD+"job66.json and", len(MD), "markdown tables")
