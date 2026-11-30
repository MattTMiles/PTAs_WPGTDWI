# ================= JOB 66: the "louder population" rows -- headline rows on the OLD skies (gsmf_phi0_log10 = -2.0, 3.07e-15), full template =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job66_oldtable.py     (CPU; reads job66_data/parts_main_45 and parts_main_20; no new runs)
# Definitions as job66_ngtable.py (right, certified, share); the share was stored on these skies only for the twelve loudest and the detectable set.
import os, glob, pickle, json, subprocess
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
SETS = ("det", 1, 3, 7, 12, 30, 100); lab = lambda s: "Detectable (SNR >= 3)" if s == "det" else f"{s} loudest"; rg = np.random.default_rng(66)
AMP = json.load(open("job66_data/amp_main"+__import__("os").environ.get("JOB66_SFX", "")+".json"))


def row(T, s):
    R = []; C1 = []; C2 = []; RC1 = []; NK = []; SH = []
    for fn in sorted(glob.glob(f"job66_data/parts_main_{T}/joint_*.pkl")):
        rec, inf = pickle.load(open(fn, "rb")); k = f"ref|{s}|t1"
        w = np.array([bool(r["w|"+k]) for r in rec]); po = np.array([float(r["po|"+k]) for r in rec])
        R.append((~w).mean()); C1.append((po <= 0.1).sum()); C2.append((po <= 0.01).sum()); RC1.append((~w[po <= 0.1]).sum()); NK.append(inf[0]["n3"] if s == "det" else s)
        sfx = "@det" if s == "det" else f"@{s}"; SH += [np.asarray(r["d_bun"+sfx], float) for r in rec if "d_bun"+sfx in r]
    R = np.array(R); ns = len(R); lo, hi = np.percentile(R[rg.integers(0, ns, (2000, ns))].mean(1), [2.5, 97.5])
    return dict(ns=ns, known=np.mean(NK), right=R.mean(), lo=lo, hi=hi, c1=np.mean(C1), c2=np.mean(C2), rc1=np.sum(RC1)/max(np.sum(C1), 1), share=np.median(np.concatenate(SH)) if SH else np.nan)


f4 = lambda x: "" if not np.isfinite(x) else f"{x:.4f}"
with open(PF+"table_robustness_louder_population.csv", "w") as f:
    f.write("# Job 66: headline rows on the old 200 skies (the louder population: gsmf_phi0_log10 = -2.0), full pulsar-term template, timing x1 (100 ns per 14 d), 135 real pulsars, antenna patterns on\n")
    f.write(f"# amplitude at 1/yr (median over skies of the gamma = 13/3 fit): {AMP['A_median']:.3e} (16-84% {AMP['A_p16']:.2e}-{AMP['A_p84']:.2e}, {AMP['n_real']} skies).  Made by job66_oldtable.py from job66_data/parts_main_45, parts_main_20 (job66_run.py).  HEAD {HEAD}\n")
    f.write("# right = share of pulsars with the tallest posterior peak within 0.25 pc of the truth, 95% interval by bootstrap over skies; certified per sky = pulsars (of 135) with posterior probability outside the window <= p; share = median share of a known binary's bins held by its own pulsar term (stored for twelve and detectable only)\n")
    f.write("span_yr,known_set,n_skies,binaries_known_per_sky,right,right_lo95,right_hi95,certified_per_sky_p0.1,certified_per_sky_p0.01,right_among_certified_p0.1,median_share_known_pulsar_term\n")
    for T in (45, 20):
        print(f"\n**{T} yr, old skies ({AMP['A_median']:.2e})**\n\n| Known set | Binaries known per sky | Fraction right [95%] | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |\n|---|---|---|---|---|---|---|")
        for s in SETS:
            r = row(T, s); f.write(f"{T},{s},{r['ns']},{r['known']:.2f},{r['right']:.4f},{r['lo']:.4f},{r['hi']:.4f},{r['c1']:.3f},{r['c2']:.3f},{f4(r['rc1'])},{f4(r['share'])}\n")
            print(f"| {lab(s)} | {r['known']:.2f} | {r['right']:.3f} [{r['lo']:.3f}, {r['hi']:.3f}] | {r['c1']:.2f} | {r['c2']:.2f} | {r['rc1']:.3f} | {'n/a' if not np.isfinite(r['share']) else format(r['share'], '.3f')} |")
