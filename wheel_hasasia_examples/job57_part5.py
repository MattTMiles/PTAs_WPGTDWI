# JOB 57 Part 5: does the answer depend on the population?  (40 skies each; N = 12 and the detectable set; 45 and 15 yr)
import os, sys, pickle, json, csv
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = {}; rows = []
def ld(tag):
    f = f"job57_data/run_joint_{tag}.pkl"; return pickle.load(open(f, "rb"))["rec"] if os.path.exists(f) else None
V = (("main", "standard holodeck (same 40 skies)", "T"), ("s07", "holodeck, strain x 0.7 (counts x 0.49)", "S"), ("s14", "holodeck, strain x 1.4 (counts x 1.96)", "S"),
     ("raw", "holodeck, no upper-limit cut", "S"), ("natr", "hand-built, renormalised to the holodeck amplitude (counts x 0.236)", "S"), ("heavy", "holodeck, heavy-binary case", "H"))
print("variant | span | N = 12: fraction right [95%] | detectable set (strict): fraction right [95%], median size | detectable (optimal): fraction right, median size | Earth terms removed, N = 12 | retardation off, N = 12 | median share of a known pulsar term")
for var, lab, pre in V:
    for T in (45, 15):
        rec = ld(f"{var}_{pre}{T}")
        if rec is None: print(f"{lab} | {T} yr | not available"); continue
        rec = [r for r in rec if r["sky"] < 140]; sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool)
        F = lambda k: frac(~np.array([r[k] for r in rec]), one, sky) if all(k in r for r in rec) else (np.nan,)*4
        a = F("w|ref|12|t1"); d = F("w|ref|det|t1"); o = F("w|ref|detopt|t1"); A = F("w|A|12|t1"); off = F("w|off|12|t1"); bu = np.median(np.concatenate([r["d_bun_on"] for r in rec]))
        nd = np.median([r["ndet"] for r in rec]); no = np.median([r["ndopt"] for r in rec])
        print(f"{lab} | {T} yr | {a[0]:.3f} [{a[1]:.3f}, {a[2]:.3f}] | {d[0]:.3f} [{d[1]:.3f}, {d[2]:.3f}], {nd:.0f} | {o[0]:.3f}, {no:.0f} | {A[0]:.3f} | {off[0]:.3f} | {bu:.3f}  ({len(np.unique(sky))} skies)")
        rows.append([lab, T, len(np.unique(sky))] + [f"{x:.4f}" for x in a[:3]] + [f"{x:.4f}" for x in d[:3]] + [f"{nd:.0f}", f"{o[0]:.4f}", f"{no:.0f}", f"{A[0]:.4f}", f"{off[0]:.4f}", f"{bu:.4f}"])
        OUT[f"{var}|{T}"] = dict(n12=list(a[:3]), det=list(d[:3]), ndet=float(nd), share=float(bu))
with open(PF+"job57_P5_population_variants.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["population", "span_yr", "n_skies", "frac_right_N12", "lo95", "hi95", "frac_right_detectable", "lo95", "hi95", "median_detectable_set_size", "frac_right_detectable_optimal", "median_optimal_set_size", "frac_right_N12_earth_terms_removed", "frac_right_N12_retardation_off", "median_share_known_pulsar_term"]); w.writerows(rows)
for T, tag in ((100, "main_S100"), (200, "main_S200")):
    rec = ld(tag)
    if rec is None: print(f"span {T} yr: not available"); continue
    sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool); F = lambda k: frac(~np.array([r[k] for r in rec]), one, sky)
    bu = np.concatenate([r["d_bun_on"] for r in rec]); mv = np.concatenate([r["d_mov"] for r in rec]); cap = np.mean([r["j_cap"] for r in rec])
    print(f"span {T} yr ({len(np.unique(sky))} skies): N = 12 {F('w|ref|12|t1')[0]:.3f}; detectable set {F('w|ref|det|t1')[0]:.3f} (median size {np.median([r['ndet'] for r in rec]):.0f}); retardation off {F('w|off|12|t1')[0]:.3f}; share 10/50/90% {np.percentile(bu, [10, 50, 90]).round(3)}; bins a known pulsar term moves 10/50/90% {np.percentile(mv, [10, 50, 90]).round(1)}; grid cap bound for {cap:.3f} of pulsars; candidates {np.mean([r['nC'] for r in rec]):.0f}")
    OUT[f"span{T}"] = dict(n12=float(F("w|ref|12|t1")[0]), det=float(F("w|ref|det|t1")[0]), share=[float(x) for x in np.percentile(bu, [10, 50, 90])], mov=[float(x) for x in np.percentile(mv, [10, 50, 90])])
json.dump(OUT, open("job57_data/part5.json", "w"), indent=1)
