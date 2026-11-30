# JOB 61 Part 7: each sky-based number of Jobs 57, 58b, 59 the paper might quote, and its value in the Job 61 configuration.
import json, csv, subprocess, os
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
N = json.load(open("job61_data/job61.json")); A = json.load(open("job58b_data/partA_200.json")); J57 = json.load(open("job57_data/analysis.json"))
g = lambda k, q="right": N[k][q][0] if isinstance(N[k][q], list) else N[k][q]
f = lambda x, d=3: f"{x:.{d}f}"
P = lambda T, n, t="t1", v="ref": f"P1|{T}|{t}|{v}|{n}"
rows = []
def add(what, src, old, new, note=""): rows.append([what, src, old, new, note])
j57 = lambda k: f(J57[k]["all"][0]); a58 = lambda k: f(A[k][0])
add("Fraction right, twelve known, 45 yr", "JOB57 (79 synthetic pulsars)", j57("45|ref|12|t1"), f(g(P(45, 12))), "twelve now ranked by common-background SNR with patterns")
add("same", "JOB58b (real array, 100 ns, no patterns)", a58("flat|45|12|t1"), f(g(P(45, 12))))
add("same, with antenna patterns in the fit only", "JOB59 Part 3 (100 skies)", "0.132", f(g(P(45, 12))))
add("Fraction right, twelve known, 15 yr", "JOB57", j57("15|ref|12|t1"), f(g(P(15, 12))))
add("same", "JOB58b", a58("flat|15|12|t1"), f(g(P(15, 12))))
add("Fraction right, twelve known, 20 yr", "JOB58b", a58("flat|20|12|t1"), f(g(P(20, 12))))
add("Fraction right, twelve known, 45 yr, timing ×10", "JOB57", j57("45|ref|12|t10"), f(g(P(45, 12, "t10"))))
add("same", "JOB58b", a58("flat|45|12|t10"), f(g(P(45, 12, "t10"))))
add("Fraction right, twelve known, Earth terms removed, 45 yr", "JOB58b", a58("flat|45|12|A"), f(g(P(45, 12, "t1", "A"))))
add("Fraction right, twelve known, time delay off, 45 yr", "JOB58b", a58("flat|45|12|off"), f(N["delay|12|45"]["off"][0]))
add("Detectable binaries per sky, 45 yr (median)", "JOB57 (independent background)", "10", f(N["count|45"]["n3"][0], 0), "common background, patterns and inclination in the signal")
add("same", "JOB58b (independent background)", "11", f(N["count|45"]["n3"][0], 0))
add("same", "JOB59 Part 1 (common background, no inclination)", "5 (mean 4.66)", f"{N['count|45']['n3'][0]:.0f} (mean {N['count|45']['n3'][3]:.2f})")
add("Detectable per sky, 20 yr / 15 yr (median)", "JOB59 Part 1", "1 / 1", f"{N['count|20']['n3'][0]:.0f} / {N['count|15']['n3'][0]:.0f}")
add("Skies with at least one detectable binary, 15 yr", "JOB59 Part 1", "0.71", f(1-N["count|15"]["none3"], 2))
add("Fraction right, detectable set, 45 yr", "JOB57 (strict set, median 10)", j57("45|ref|det|t1"), f(g(P(45, "det"))))
add("same", "JOB58b (strict set)", a58("flat|45|det|t1"), f(g(P(45, "det"))))
add("same", "JOB59 Part 1 (common count)", "0.051", f(g(P(45, "det"))))
add("Fraction right, detectable set, 45 yr, timing ×10", "JOB59 Part 1", "0.068", f(g(P(45, "det", "t10"))))
add("Fraction right, detectable set, 20 yr / 15 yr", "JOB59 Part 1", "0.017 / 0.014", f"{g(P(20, 'det')):.3f} / {g(P(15, 'det')):.3f}")
add("Fraction right, every candidate known, 45 yr", "JOB57", j57("45|ref|all|t1"), f(g(P(45, "all"))))
add("same", "JOB58b", a58("flat|45|all|t1"), f(g(P(45, "all"))))
add("Prior alone, fraction right", "JOB59", "0.012", f(N["P1|45|prior"]["right"][0]))
add("Certified per sky, twelve known, 45 yr", "JOB57 (margin gate, 90% purity)", "1.5", f"{g(P(45, 12), 'cert01'):.2f} (p = 0.1)", "the margin gate is retired")
add("same", "JOB58b Part A (margin gate)", "3.6", f"{g(P(45, 12), 'cert01'):.2f} (p = 0.1)")
add("same, posterior test p = 0.1 / 0.01", "JOB59 Part 2", "2.50 / 1.33", f"{g(P(45, 12), 'cert01'):.2f} / {g(P(45, 12), 'cert001'):.2f}")
add("Certified per sky, twelve known, timing ×10, p = 0.1 / 0.01", "JOB59 Part 2", "4.63 / 2.15", f"{g(P(45, 12, 't10'), 'cert01'):.2f} / {g(P(45, 12, 't10'), 'cert001'):.2f}")
add("Certified per sky, detectable set, 45 yr, p = 0.1 / 0.01", "JOB59 Part 2", "1.25 / 0.87", f"{g(P(45, 'det'), 'cert01'):.2f} / {g(P(45, 'det'), 'cert001'):.2f}")
add("Certified per sky, every candidate, 45 yr, p = 0.1 / 0.01", "JOB59 Part 2", "77.3 / 53.5", f"{g(P(45, 'all'), 'cert01'):.1f} / {g(P(45, 'all'), 'cert001'):.1f}")
add("Certified per sky, twelve known, 20 yr / 15 yr, p = 0.1", "JOB59 Part 2", "1.06 / 1.03", f"{g(P(20, 12), 'cert01'):.2f} / {g(P(15, 12), 'cert01'):.2f}")
add("Median share of its bins held by a known pulsar term, twelve known, 45 yr", "JOB57", f(J57["share|N = 12|on"]["q"][1]), f(N["share|45|12|pulsar term"]["q"][1]))
add("same", "JOB59 Part 3 (no patterns / patterns in the fit only)", "0.171 / 0.092", f(N["share|45|12|pulsar term"]["q"][1]), "known set now chosen with the patterns")
add("Phase error follows the exact relation (bins of 8)", "JOB57", "8 of 8", f"{N['rice|12']} of 8 (twelve known); {N['rice|det']} of 8 (detectable set)")
add("Per-bin model against sky result, largest difference (right)", "JOB57", "0.011", f"{N['model|12']['worst_right']:.3f} (twelve known); {N['model|det']['worst_right']:.3f} (detectable set)")
t = lambda n, s, T=45: N[f"tally|{n}|{s}|{T}"][0]*135
add("Tally, twelve known: quiet → + background → + binaries → + delay → ×10 → 30 → 20 → 15 yr", "JOB57 (of 80)", "78 → 68 → 16 → 10 → 12 → 5.5 → 3.4 → 2.7", " → ".join(f"{t(12, s, T):.1f}" for s, T in (("1", 45), ("2", 45), ("3", 45), ("4", 45), ("5", 45), ("7", 30), ("7", 20), ("7", 15))) + " (of 135)")
add("Tally, detectable set: quiet → + background → + binaries → + delay → ×10 → perfect", "JOB59 Part 1 (of 135)", "66.3 → 36.0 → 9.7 → 6.8 → 9.2 → 9.3", " → ".join(f"{t('det', s):.1f}" for s in "123456"))
for lab_, tag in (("strain × 0.7", "strain × 0.7"), ("strain × 1.4", "strain × 1.4"), ("no upper-limit cut", "no upper-limit cut"), ("heavy-binary case", "heavy-binary case (Job 57)")):
    k = f"rob|{tag}|45"
    if k in N: add(f"Fraction right, twelve known, 45 yr, {lab_} (40 skies)", "JOB57 Part 5 / addendum", {"strain × 0.7": "0.121", "strain × 1.4": "0.077", "no upper-limit cut": "0.130", "heavy-binary case": "0.216"}[lab_], f(N[k]["n12"][0]))
for n_ in (60, 240, 480):
    k = f"rob|array resampled to {n_} pulsars|45"
    if k in N: add(f"Fraction right, twelve known, 45 yr, array resampled to {n_}", "JOB58b Part C (100 ns)", {60: "0.132", 240: "0.130", 480: "0.135"}[n_], f(N[k]["n12"][0]))
for T_, old in ((100, "0.364"), (200, "0.742")):
    k = f"rob|{T_}-year span|{T_}"
    if k in N: add(f"Fraction right, twelve known, {T_} yr", "JOB57 Part 5 (79 synthetic pulsars)", old, f(N[k]["n12"][0]))
with open(PF+"table7_supersedes.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job61_supersede.py; old values from job57_data/analysis.json, job58b_data/partA_200.json and JOB59.md"]); w.writerow(["quantity", "earlier_report", "earlier_value", "job61_value", "note"]); w.writerows(rows)
open("job61_data/T_P7.md", "w").write("| Quantity | Earlier report | Earlier value | Job 61 | Note |\n|---|---|---|---|---|\n" + "\n".join("| " + " | ".join(r) + " |" for r in rows) + "\n")
print("wrote table7_supersedes.csv,", len(rows), "rows")
