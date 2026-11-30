# JOB 56 Part B2: append machine quantities to talk_data/holodeck_compare.csv (idempotent).  python job56_holo_csv_b2.py
import os, pickle, json
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
fn = "talk_data/holodeck_compare.csv"
keep = [l for l in open(fn) if "machine_" not in l]
rows = []
for pop, f in (("holodeck_ulcut", "job56_data/holo_run_stat_cut_T45.pkl"), ("handbuilt", "job55_data/run_statbg.pkl")):
    st = pickle.load(open(f, "rb"))["info"]
    for key in ("arr_bg", "arr_opt"):
        n = np.array([(d[key] >= 3).sum() for d in st]); p = np.percentile(n, [50, 16, 84])
        rows.append(f"{pop},machine_binaries_per_sky_{key}_ge3_45yr,sky,{p[0]:.6g},{p[1]:.6g},{p[2]:.6g},16-84 across {len(st)} skies (mean {n.mean():.2f})\n")
b = json.load(open("job56_data/holo_b2_cut_T45.json"))
for k in ("w|ref|12|t1", "w|ref|30|t1", "w|q1|12|t1", "w|q2|12|t1", "w|off|12|t1"):
    a = b[k]; rows.append(f"holodeck_ulcut,machine_fraction_pulsars_right_distance_{k.replace('|', '_')[2:]},sky,{a[0]:.6g},{a[1]:.6g},{a[2]:.6g},value and 95% interval resampling 40 skies\n")
open(fn, "w").writelines(keep+rows); print("".join(rows))
