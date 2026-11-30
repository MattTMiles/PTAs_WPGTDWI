# JOB 56 Part B2: default behaviour of job50_common unchanged -- natural sky 100 ranking run vs job55_data/parts/statbg_100.pkl
import os, sys, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C, job52_common as H52
C.J.load(verbose=False); os.chdir(C.J.BASE)
res = C.collect50([100], hook=H52.Stat52(store=False), arms=[("on", "all", "full"), ("off", "all", "full")], marg=False, rate=1.0,
                  sens_n=1.0, fine=False, priors="census", sky="natural", cand_bg=300)
old = pickle.load(open("job55_data/parts/statbg_100.pkl", "rb"))
a, b = res[1][0], old[1][0]
same_info = all(np.array_equal(np.asarray(a[k]), np.asarray(b[k])) for k in ("arr_bg", "arr_opt", "cand", "fc"))
def eq(x, y):
    try: return bool(np.array_equal(np.asarray(x), np.asarray(y), equal_nan=True))
    except Exception: return x == y
same_rec = len(res[0]) == len(old[0]) and all(eq(r[k], s[k]) for r, s in zip(res[0], old[0]) for k in r)
print("REGRESS natural sky 100: sky info identical", same_info, "| records identical", same_rec, "| n records", len(res[0]))
