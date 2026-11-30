# GPU port, step 5: the collector's own sinc sums on the GPU (collect_gpu) against the production ranking part.
#   python gpuport_collect_test.py [SKY]      (wheelgpu venv)
import os, sys, time, pickle, cProfile, pstats, io
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP
C = GP.C; H52 = GP.H52
if __name__ == "__main__":
    j = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    GP.preload(); t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    pr = cProfile.Profile(); t0 = time.time(); pr.enable()
    rec, info = GP.collect_gpu([j], hook=H52.Stat52(store=False), arms=GP.FUL, **GP.base_kw(45)); pr.disable(); dt = time.time()-t0
    print(f"=== ranking pass, sky {j}, GPU collector: wall {dt:.1f} s; GPU memory nvidia-smi {GP.smi_mem()} MiB", flush=True)
    s = io.StringIO(); pstats.Stats(pr, stream=s).sort_stats("tottime").print_stats(14); print(s.getvalue()[:3500], flush=True)
    old, oinfo = pickle.load(open(f"job57_data/parts_main_T45/stat_{j:03d}.pkl", "rb"))
    GP.compare(rec, old, f"GPU collector vs production stat_{j:03d}.pkl (records, all keys)")
    a, b = info[0], oinfo[0]; print("--- sky info", flush=True)
    for k in b:
        x, y = np.asarray(a[k]), np.asarray(b[k])
        if x.dtype.kind in "fc":
            d = np.abs(x-y); print(f"   {k:12s} max|diff| {float(np.nanmax(d)) if d.size else 0:.2e}  max rel {float(np.nanmax(d/np.maximum(np.abs(y), 1e-300))) if d.size else 0:.2e}")
        else: print(f"   {k:12s} equal {np.array_equal(x, y)}")
    for k in ("arr_bg", "arr_opt"):
        print(f"   rank order by {k} identical: {np.array_equal(np.argsort(a[k]), np.argsort(b[k]))};  count >= 3: {int((a[k] >= 3).sum())} vs {int((b[k] >= 3).sum())};"
              f"  smallest relative gap between neighbours in rank {float(np.min(np.diff(np.sort(b[k]))/np.sort(b[k])[1:])):.1e}")
    pickle.dump((rec, info), open(f"gpuport_data/gpu_stat_{j:03d}.pkl", "wb"))
