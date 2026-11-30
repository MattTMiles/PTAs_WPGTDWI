# JOB 56 Part B2 post: python job56_holo_post.py TAG   (TAG = cut_T45, raw_T45, cut_T15)  -> job56_data/holo_b2_TAG.json
import os, sys, json, pickle, glob
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac, TW
TAG = sys.argv[1]; PD = f"job56_data/holo_parts_{TAG}"
rec = []; st = []; nj = 0
for fn in sorted(glob.glob(f"{PD}/joint_*.pkl")):
    r_, i_ = pickle.load(open(fn, "rb")); rec += r_; nj += 1
for fn in sorted(glob.glob(f"{PD}/stat_*.pkl")): st += pickle.load(open(fn, "rb"))[1]
OUT = dict(tag=TAG, n_stat_skies=len(st), n_joint_files=nj)
for key in ("arr_bg", "arr_opt"):
    n = np.array([(d[key] >= 3).sum() for d in st]); OUT[f"det_{key}"] = [float(n.mean()), float(np.percentile(n, 10)), float(np.percentile(n, 90)), int(n.min()), int(n.max())]
    f = np.concatenate([d["fc"][d[key] >= 3] for d in st] + [np.zeros(0)])*1e9
    if len(f): OUT[f"det_{key}_f_nHz_10_50_90"] = [float(x) for x in np.percentile(f, [10, 50, 90])]
OUT["ncand"] = float(np.mean([d["ncand"] for d in st])) if st else None
OUT["n_rej_ul"] = None
if rec:
    sky = np.array([r["sky"] for r in rec]); one = np.ones(len(rec), bool); nsky = len(np.unique(sky))
    OUT.update(n_joint_skies=int(nsky), n_pulsars=len(rec), pulsars_per_sky=len(rec)/nsky,
               prior_only=float(np.mean(np.abs(np.array([r["Ltrue"] for r in rec])) <= TW)))
    for k in sorted(k for k in rec[0] if k.startswith("w|")):
        a = frac(~np.array([r[k] for r in rec]), one, sky); OUT[k] = [float(a[0]), float(a[1]), float(a[2]), float(a[0]*80)]
    bu = np.concatenate([np.atleast_1d(r["d_bun_on"]) for r in rec]); OUT["share_known_pulsar_term_10_50_90"] = [float(x) for x in np.percentile(bu, [10, 50, 90])]
    OUT["Kc_median"] = float(np.nanmedian([r["Kc"] for r in rec]))
json.dump(OUT, open(f"job56_data/holo_b2_{TAG}.json", "w"), indent=1)
for k, v in OUT.items(): print(k, [round(x, 4) for x in v] if isinstance(v, list) else v)
if TAG == "cut_T45":            # hand-built natural skies, same sky indices 100-139, from the Job 55 run (reference, not rerun)
    nat = [r for r in pickle.load(open("job55_data/run_mainbg.pkl", "rb"))["rec"] if 100 <= r["sky"] < 140]
    s = np.array([r["sky"] for r in nat]); o = np.ones(len(nat), bool)
    for k in ("w|ref|12|t1", "w|ref|30|t1", "w|ref|7|t1", "w|ref|13|t1", "w|A|12|t1"):
        a = frac(~np.array([r[k] for r in nat]), o, s); print("natural skies 100-139 (job55 run_mainbg)", k, [round(float(x), 4) for x in a[:3]])
