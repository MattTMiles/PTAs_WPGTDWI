# GPU port, step 3: validation of JointGPU against saved CPU results.   Run with the wheelgpu venv python.
#   python gpuport_validate.py [nat] [holo] [small]
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None); os.environ.setdefault("GPUPORT_MEMLOG", "1")
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP
C = GP.C; H = GP.H
if __name__ == "__main__":
    what = sys.argv[1:] or ["nat", "holo"]
    GP.preload()            # before the machine loads: see gpuport_common.preload
    t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    hooks = []; keep = lambda hk: (hooks.append(hk), hk)[1]; RES = {}
    for w in what:
        hooks.clear(); t0 = time.time()
        if w == "nat":
            rec, info = GP.run_nat(100, GP.JointGPU, wrap_hook=keep); dt = time.time()-t0
            old = pickle.load(open("job53_data/parts/main_nat_100.pkl", "rb"))[0]
            assert len(rec) == len(old) == 79
            for a in GP.nat_arms():                      # the job54_test.py gate
                k = f"w|{a[0]}|{a[1]}|{a[2]}"
                if k not in old[0]: continue
                same = sum(r[k] == o[k] for r, o in zip(rec, old)); dm = max(abs(r["m"+k[1:]]-o["m"+k[1:]]) for r, o in zip(rec, old))
                print(f"natural sky 100, arm {a}: flags equal Job 53 for {same}/79 pulsars; max |margin diff| {dm:.1e}", flush=True)
            RES["nat_vs_job53"] = GP.compare(rec, old, "GPU vs Job 53 file (natural 100)", keys=lambda k: k.split("|")[0] in ("w", "m") or k == "d_bun_on")
            if os.path.exists("gpuport_data/cpu_nat100_test.pkl"):
                RES["nat_vs_cpu"] = GP.compare(rec, pickle.load(open("gpuport_data/cpu_nat100_test.pkl", "rb"))[0], "GPU vs CPU Joint54 run today (natural 100, all keys)")
            pickle.dump((rec, info), open("gpuport_data/gpu_nat100_test.pkl", "wb"))
            if os.path.exists("gpuport_data/gpu_nat100_test_pass1.pkl"): RES["nat_rerun"] = GP.compare(rec, pickle.load(open("gpuport_data/gpu_nat100_test_pass1.pkl", "rb"))[0], "GPU vs an earlier GPU run of the same sky (run-to-run)")
        else:
            gc = w.endswith("+c"); kind = {"holo": "full", "small": "small"}[w.replace("+c", "")]     # "+c": collector sums on the GPU too
            rec, info = GP.run_joint(100, kind, 45, GP.JointGPU, wrap_hook=keep, collect=GP.collect_gpu if gc else None); dt = time.time()-t0
            pickle.dump((rec, info), open(f"gpuport_data/gpu_holo100_{kind}{'_gpucollector' if gc else ''}.pkl", "wb"))
            ref = "job57_data/parts_main_T45/joint_100.pkl" if kind == "full" else "gpuport_data/cpu_holo100_small.pkl"
            if os.path.exists(ref):
                old, oinfo = pickle.load(open(ref, "rb"))
                RES[w] = GP.compare(rec, old, f"GPU{' (collector sums on GPU too)' if gc else ''} vs CPU {ref} (holodeck 100, {kind}, all keys)")
                print("   sky info equal: " + ", ".join(f"{k} {np.array_equal(np.asarray(info[0][k]), np.asarray(oinfo[0][k]))}" for k in oinfo[0]), flush=True)
            p1 = f"gpuport_data/gpu_holo100_{kind}_pass1.pkl"
            if os.path.exists(p1) and not gc: RES[w+"_rerun"] = GP.compare(rec, pickle.load(open(p1, "rb"))[0], "GPU vs an earlier GPU run of the same sky (run-to-run)")
        hk = hooks[0]; tt = dict(hk.t); hook = sum(tt.values())
        print(f"=== {w}: wall {dt:.1f} s; hook {hook:.1f} s = " + ", ".join(f"{k} {v:.1f}" for k, v in tt.items()) + f"; collector outside hook {dt-hook:.1f} s", flush=True)
        print(f"    GPU memory: pool peak {hk.peak_pool/2**20:.0f} MiB, nvidia-smi for this process {getattr(hk, 'peak_smi', -1)} MiB", flush=True)
        RES[w+"_time"] = dict(wall=dt, t=tt, pool=hk.peak_pool, smi=getattr(hk, "peak_smi", -1))
        pickle.dump(RES, open(f"gpuport_data/validate_{'_'.join(what)}.pkl", "wb"))
