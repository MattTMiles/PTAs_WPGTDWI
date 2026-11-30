# ================= JOB 70 -- share of a modelled pulsar term against the number of binaries modelled =================
#   python job70_share_by_number.py     (CPU; reads job66_data/parts_ng_45_full and parts_ng_20, run with JOB66_DIAGALL=1)
#   -> PAPER_figures/<HSYMT_PAPER>/table4_share_by_number.csv
# Share exactly as table4_shares.csv (job61_common d_bun: own power in its bins / (own + unmodelled power of the reference fit in the same
# bins, weighted by its leakage profile)), pooled over every (pulsar, known binary) pair of every sky; 10th percentile, median, 90th percentile.
import os, sys, csv, glob, pickle, subprocess
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD)
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip(); rows = []
SETS = ((1, "1 loudest"), (3, "3 loudest"), (7, "7 loudest"), (12, "12 loudest"), (30, "30 loudest"), (100, "100 loudest"), ("det", "detectable set (SNR ≥ 3)"))
for T, d in ((20, "job66_data/parts_ng_20"), (45, "job66_data/parts_ng_45_full")):
    fs = sorted(glob.glob(d+"/joint_*.pkl")); X = {n: [] for n, _ in SETS}; XE = {n: [] for n, _ in SETS}
    for f in fs:
        for r in pickle.load(open(f, "rb"))[0]:
            for n, _ in SETS:
                if f"d_bun@{n}" in r: X[n].append(np.asarray(r[f"d_bun@{n}"], float)); XE[n].append(np.asarray(r[f"d_bunE@{n}"], float))
    for n, lab in SETS:
        if not X[n]: print(f"{T} yr {lab}: not stored (run without JOB66_DIAGALL=1?)"); continue
        x = np.concatenate(X[n]); e = np.concatenate(XE[n]); q = np.percentile(x, [10, 50, 90]); qe = np.percentile(e, [10, 50, 90])
        rows.append([T, lab, len(fs), len(x)]+[f"{v:.5f}" for v in q]+[f"{np.mean(x > 0.1):.4f}", f"{np.mean(x > 0.5):.4f}"]+[f"{v:.5f}" for v in qe])
        print(f"{T} yr {lab:<26s}: pulsar-term share 10/50/90% {q[0]:.4f} / {q[1]:.4f} / {q[2]:.4f}  ({len(x)} pairs, {len(fs)} skies)")
with open(PF+"table4_share_by_number.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow([f"# HEAD {HEAD}; made by job70_share_by_number.py from job66_run.py (JOB61_VAR=ng, JOB66_DIAGALL=1; sky set {os.environ.get('JOB66_NG_DIR', 'job66_data/holo_ng15')}); share of a modelled pulsar term = own power in its bins / (own + unmodelled power of the reference fit in the same bins, weighted by its leakage profile), as table4_shares.csv; pooled over every (pulsar, modelled binary) pair; full template, timing x1, 135 pulsars, antenna patterns on"])
    w.writerow(["span_yr", "known_set", "n_skies", "n_pairs", "share_p10", "share_median", "share_p90", "frac_above_0.1", "frac_above_0.5", "earth_term_share_p10", "earth_term_share_median", "earth_term_share_p90"]); w.writerows(rows)
print("wrote", PF+"table4_share_by_number.csv")
