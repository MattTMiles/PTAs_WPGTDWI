# ================= JOB 66 Part 6.1 -- which sky the likelihood figure shows, and how common each outcome is =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job66_figsel.py        (CPU; reads job66_data/parts_ng_<T>_clean/joint_XXX.pkl, made by JOB61_VAR=ng JOB61_KIND=clean job66_run.py: the new skies, gsmf_phi0_log10 = -2.18)
# Rule (Matt, 28 Nov): keep Job 63's pulsar; take the first sky from 100 upward in which, at 20 yr with the twelve loudest known, the clean sky
# (known binaries + timing noise only, time delay on) is right and the realistic sky is wrong.  Full template, timing x1.
# Outcome shares: over every (pulsar, sky) case, 135 pulsars x 200 skies, at each span.
import os, sys, json, pickle, glob, subprocess
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
F63 = json.load(open("job63_data/fig.json")); IP = int(F63["index"]); NAME = F63["pulsar"]; SPANS = (15, 20, 30, 45); out = dict(pulsar=NAME, index=IP, shares={}, per_sky={})
rows = []
for T in SPANS:
    fs = sorted(glob.glob(f"job66_data/parts_ng_{T}_clean/joint_*.pkl")); c = np.zeros((2, 2)); mine = {}
    for fn in fs:
        rec = pickle.load(open(fn, "rb"))[0]
        for r in rec:
            cr = not r["w|q1on|12|t1"]; rr = not r["w|ref|12|t1"]; c[int(cr), int(rr)] += 1
            if r["psr"] == IP: mine[int(r["sky"])] = (bool(cr), bool(rr))
    n = c.sum(); out["shares"][T] = dict(n_skies=len(fs), n_cases=int(n), clean_right_real_right=c[1, 1]/n, clean_right_real_wrong=c[1, 0]/n, clean_wrong_real_right=c[0, 1]/n, clean_wrong_real_wrong=c[0, 0]/n)
    out["per_sky"][T] = {str(k): v for k, v in sorted(mine.items())}; cm = np.zeros((2, 2))
    for v in mine.values(): cm[int(v[0]), int(v[1])] += 1
    rows.append((T, len(fs), int(n), c[1, 1]/n, c[1, 0]/n, c[0, 1]/n, c[0, 0]/n, *(cm[a, b]/max(cm.sum(), 1) for a, b in ((1, 1), (1, 0), (0, 1), (0, 0)))))
m20 = out["per_sky"][20]; sk = sorted(int(k) for k in m20); pick = next(j for j in sk if m20[str(j)][0] and not m20[str(j)][1]); skipped = [j for j in sk if j < pick]
out.update(sky=pick, skipped=skipped, n_skipped=len(skipped), skipped_outcomes_20yr={str(j): m20[str(j)] for j in skipped}, outcome_of_picked_sky={T: out["per_sky"][T].get(str(pick)) for T in SPANS})
json.dump(out, open("job66_data/figsel_ng"+__import__("os").environ.get("JOB66_SFX", "")+".json", "w"), indent=1)
with open(PF+"fig1_outcome_shares.csv", "w") as f:
    f.write(f"# Job 66 Part 6.1: share of (pulsar, sky) cases with each outcome of the fit with the twelve loudest binaries known, full pulsar-term template, timing x1 (100 ns per 14 d), antenna patterns on, 135 real pulsars, holodeck skies with gsmf_phi0_log10 = -2.18 (amplitude 2.43e-15 at 1/yr; job66_holo_gen.py)\n")
    f.write(f"# clean = known binaries + timing noise only (time delay on); realistic = the full sky; right = tallest posterior peak within 0.25 pc of the truth.  Made by job66_figsel.py from job66_run.py (JOB61_VAR=ng JOB61_KIND=clean).  HEAD {HEAD}\n")
    f.write(f"# figure pulsar {NAME}; figure sky {pick} (first sky from 100 upward with clean right and realistic wrong at 20 yr); skies skipped: {len(skipped)} {skipped}\n")
    f.write("span_yr,n_skies,n_cases,share_clean_right_realistic_right,share_clean_right_realistic_wrong,share_clean_wrong_realistic_right,share_clean_wrong_realistic_wrong,figure_pulsar_share_rr,figure_pulsar_share_rw,figure_pulsar_share_wr,figure_pulsar_share_ww\n")
    for r in rows: f.write(",".join(str(r[0:3][k]) for k in range(3))+","+",".join(f"{x:.4f}" for x in r[3:])+"\n")
print(f"figure sky {pick}; skipped {len(skipped)}: {[(j, m20[str(j)]) for j in skipped]}"); print("picked sky outcome (clean right, realistic right):", out["outcome_of_picked_sky"])
print("| Span (yr) | Skies | Clean right, realistic right | Clean right, realistic wrong | Clean wrong, realistic right | Clean wrong, realistic wrong |\n|---|---|---|---|---|---|")
for r in rows: print(f"| {r[0]} | {r[1]} | {r[3]:.3f} | {r[4]:.3f} | {r[5]:.3f} | {r[6]:.3f} |")
