# ================= JOB 66 interim tables: Job 66 beside Job 61, same skies =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job66_interim.py            (CPU; reads job66_data/parts_main_<T>/ and job61_data/parts_main_<T>/)
# Writes PAPER_figures/paper_v2/table1_headline_vs_job61.csv (every span and timing level finished so far) and prints markdown tables.
# right = tallest posterior peak within 0.25 pc of the truth; certified = posterior probability outside that window <= 0.1.
# A known set missing from a sky's file (JOB66_ALL: "every candidate" on 50 skies at 30 and 15 yr) is averaged over the skies that have it.
import os, sys, glob, pickle, subprocess
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
SETS = ("det", "det5", 1, 3, 7, 12, 30, 100, "all"); LAB = {"det": "Detectable (SNR >= 3)", "det5": "Detectable at 5", "all": "Every candidate"}; lab = lambda s: LAB.get(s, f"{s} loudest")
VARL = {"ref": "full sky", "A": "unknown Earth terms removed"}


def stats(d, T, key):
    fs = sorted(glob.glob(f"job66_data/parts_main_{T}/joint_*.pkl")); w = []; c = []; ns = 0
    for fn in fs:
        f2 = f"{d}/parts_main_{T}/"+os.path.basename(fn)
        if not os.path.exists(f2): continue
        rec = pickle.load(open(f2, "rb"))[0]
        if "w|"+key not in rec[0]: continue
        ns += 1; w += [bool(r["w|"+key]) for r in rec]; c += [float(r["po|"+key]) <= 0.1 for r in rec]
    if not ns: return None
    w = np.array(w); c = np.array(c); return dict(ns=ns, right=float((~w).mean()), cert=float(c.sum()/ns), rc=float((~w[c]).mean()) if c.any() else np.nan)


def table(T, var="ref", tls=("t1",)):
    out = []
    for tl in tls:
        for s in SETS:
            if var != "ref" and s not in ("det", 12): continue
            k = f"{var}|{s}|{tl}"; a = stats("job61_data", T, k); b = stats("job66_data", T, k)
            if b is not None: out.append((T, var, tl, s, a, b))
    return out


if __name__ == "__main__":
    rows = []
    for T in (45, 30, 20, 15):
        if not glob.glob(f"job66_logs/DONE_main_{T}_100_299"): continue
        rows += table(T, "ref", ("t1", "t10", "tinf") if T == 45 else ("t1",)); rows += table(T, "A")
    g = lambda a, k: "" if a is None else f"{a[k]:.4f}"
    with open(PF+"table1_headline_vs_job61.csv", "w") as f:
        f.write(f"# Job 66 Part 1: headline with the full pulsar-term template (frequency, amplitude and phase of each known pulsar term follow the trial distance), Job 61 (phase only) beside it on the same skies\n")
        f.write(f"# standard holodeck sky, 135 real pulsars, 100 ns per 14 d (timing t1; t10 = ten times better; tinf = perfect), antenna patterns on, skies 100-299; known sets ranked by common-background SNR.  Made by job66_interim.py from job66_run.py parts.  HEAD {HEAD}\n")
        f.write("# right = share of pulsars whose tallest posterior peak is within 0.25 pc of the truth; certified = posterior probability outside that window <= 0.1, per sky (135 pulsars); sky = full sky | unknown Earth terms removed\n")
        f.write("span_yr,sky,timing,known_set,n_skies_job66,right_job61,right_job66,right_difference,certified_per_sky_job61,certified_per_sky_job66,right_among_certified_job61,right_among_certified_job66\n")
        for T, var, tl, s, a, b in rows: f.write(f"{T},{VARL[var]},{tl},{s},{b['ns']},{g(a,'right')},{g(b,'right')},{'' if a is None else format(b['right']-a['right'],'.4f')},{g(a,'cert')},{g(b,'cert')},{g(a,'rc')},{g(b,'rc')}\n")
    want = sys.argv[1:] or ["20"]
    for T, var, tl in sorted({(r[0], r[1], r[2]) for r in rows}):
        if str(T) not in want: continue
        print(f"\n**{T} yr, {VARL[var]}, timing {tl}**\n\n| Known set | Skies | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |\n|---|---|---|---|---|---|---|")
        for r in rows:
            if (r[0], r[1], r[2]) != (T, var, tl): continue
            a, b = r[4], r[5]
            if a is None: print(f"| {lab(r[3])} | {b['ns']} | (not in Job 61) | {b['right']:.3f} | | -> {b['cert']:.2f} | -> {b['rc']:.3f} |")
            else: print(f"| {lab(r[3])} | {b['ns']} | {a['right']:.3f} | {b['right']:.3f} | {b['right']-a['right']:+.3f} | {a['cert']:.2f} -> {b['cert']:.2f} | {a['rc']:.3f} -> {b['rc']:.3f} |")
