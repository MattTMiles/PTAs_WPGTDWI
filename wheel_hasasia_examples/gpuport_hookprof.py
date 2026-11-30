# cProfile of the GPU hook on natural sky 100 (or, with argument holo, holodeck sky 100 full) (host-side cost of the GPU calls).  wheelgpu venv.
import os, sys, time, pickle, cProfile, pstats, io
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP
if __name__ == "__main__":
    GP.preload(); GP.C.J.load(verbose=False); hooks = []
    def wrap(hk):
        f = hk.psr; pr = cProfile.Profile(); hooks.append((hk, pr))
        def g(loc):
            pr.enable(); r = f(loc); pr.disable(); return r
        hk.psr = g; return hk
    t0 = time.time()
    if "holo" in sys.argv:
        res = GP.run_joint(100, "full", 45, GP.JointGPU, wrap_hook=wrap, collect=GP.collect_gpu)
        GP.compare(res[0], pickle.load(open("job57_data/parts_main_T45/joint_100.pkl", "rb"))[0], "GPU hook + GPU collector vs production joint_100.pkl", keys=lambda k: k.split("|")[0] in ("w", "m", "Lh", "i", "wb") or k.startswith("d_"))
    else: GP.run_nat(100, GP.JointGPU, wrap_hook=wrap, collect=GP.collect_gpu)
    print(f"=== wall {time.time()-t0:.1f} s (profiler on)", hooks[0][0].t, f"free policy {GP.FREE}", flush=True)
    s = io.StringIO(); pstats.Stats(hooks[0][1], stream=s).sort_stats("tottime").print_stats(28); print(s.getvalue()[:6000], flush=True)
