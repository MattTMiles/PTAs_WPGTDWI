# ================= GPU port: the JOINT stage of job57_run.py with a selectable hook ===============
#   python gpuport_run.py NWORKERS CONFIG SKY0 SKY1 [gpu|gpu2|cpu] [stat]      (variant via JOB57_VAR, as job57_run.py)
# Reads the ranking parts job57_data/parts_<VAR>_<CONFIG>/stat_XXX.pkl (never writes there by default) and writes
# joint_XXX.pkl to GPUPORT_OUT (default gpuport_data/parts_<VAR>_<CONFIG>_<mode>).  Existing files are skipped.
#   gpu   JointGPU hook, collector on the CPU (job50_common.collect50 itself): validated, flags identical to the CPU
#   gpu2  JointGPU hook + the collector's three sinc sums on the GPU (collect_gpu): joint-fit outputs as "gpu"; the
#         collector's own record fields (i|.., Pn12_on, wb|..) agree with the CPU to ~1e-6 only (float32 sums)
#   cpu   job54_common.Joint54 through the same code path (for like-for-like timing and checks)
#   stat  (6th argument, gpu2 only, EXPERIMENTAL) also run the ranking pass with the GPU collector into the output
#         directory and use it; the ranking then agrees with the CPU to ~3e-6, so near-tied ranks can swap
# Run with /home/mattm/venvs/wheelgpu/bin/python.  Each worker opens its own GPU context after the fork.
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
VAR = os.environ.get("JOB57_VAR", "main")
VARS = {"main": dict(sky="holodeck"), "legacy": dict(sky="holodeck", sea_scale="legacy"),
        "s07": dict(sky="holodeck", dir="job57_data/holo_s07"), "s14": dict(sky="holodeck", dir="job57_data/holo_s14"),
        "raw": dict(sky="holodeck", ul="raw"), "heavy": dict(sky="holodeck", dir="job57_data/holo_heavy"), "nat": dict(sky="natural"), "natr": dict(sky="natural", nat_scale=True)}
V = dict(VARS[VAR])
if "dir" in V: os.environ["JOB57_HOLO_DIR"] = os.path.abspath(os.path.join((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"), V.pop("dir")))
if "ul" in V: os.environ["JOB56_HOLO_UL"] = V.pop("ul")
NATR = V.pop("nat_scale", False)
import multiprocessing as mp
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP
C = GP.C; H = GP.H
os.chdir(C.J.BASE)
CFG = {"T45": (45, "full"), "T30": (30, "span"), "T20": (20, "span"), "T15": (15, "span"), "H45": (45, "heavy"), "H15": (15, "heavy"), "S45": (45, "small"), "S15": (15, "small"), "S100": (100, "small"), "S200": (200, "small")}
if __name__ == "__main__":
    nw = int(sys.argv[1]); cfg = sys.argv[2]; SK = range(int(sys.argv[3]), int(sys.argv[4])); MODE = sys.argv[5] if len(sys.argv) > 5 else "gpu"
    STAT = len(sys.argv) > 6 and sys.argv[6] == "stat"; assert MODE in ("gpu", "gpu2", "cpu") and (MODE == "gpu2" or not STAT)
    TT, KIND = CFG[cfg]; TAG = f"{VAR}_{cfg}"; SRC = os.environ.get("GPUPORT_STAT", f"job57_data/parts_{TAG}")
    PD = os.environ.get("GPUPORT_OUT", f"gpuport_data/parts_{TAG}_{MODE}"); os.makedirs(PD, exist_ok=True)
    KW = dict(V); KW.pop("sky", None)
    if STAT: SRC = PD
    COLLECT = GP.collect_gpu if MODE == "gpu2" else None

    def work(j):
        fn = f"{PD}/joint_{j:03d}.pkl"
        if os.path.exists(fn): return j, 0.0, {}
        t0 = time.time(); hooks = []
        if STAT and not os.path.exists(f"{PD}/stat_{j:03d}.pkl"):
            kw = GP.base_kw(TT); kw.update(sky=V["sky"], **KW)
            r_ = GP.collect_gpu([j], hook=GP.H52.Stat52(store=False), arms=GP.FUL, **kw)
            pickle.dump(r_, open(f"{PD}/stat_{j:03d}.pkl.tmp", "wb")); os.replace(f"{PD}/stat_{j:03d}.pkl.tmp", f"{PD}/stat_{j:03d}.pkl")
            print(f"  [{TAG} stat sky {j} {MODE}] {time.time()-t0:.0f} s", flush=True)
        res = GP.run_joint(j, KIND, TT, H.Joint54 if MODE == "cpu" else GP.JointGPU, PD=SRC, wrap_hook=lambda hk: (hooks.append(hk), hk)[1], collect=COLLECT, sky=V["sky"], **KW)
        pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn); dt = time.time()-t0; hk = hooks[0]
        print(f"  [{TAG} joint sky {j} {MODE}] {dt:.0f} s  records {len(res[0])}" + (f"  hook {sum(hk.t.values()):.0f} s  pool peak {hk.peak_pool/2**20:.0f} MiB  nvidia-smi {getattr(hk, 'peak_smi', -1)} MiB" if MODE != "cpu" else ""), flush=True)
        return j, dt, (dict(hk.t) if MODE != "cpu" else {})

    if MODE != "cpu": GP.preload()            # before the machine loads: see gpuport_common.preload (opens no GPU context)
    t0 = time.time(); C.J.load(verbose=False)
    if NATR:
        k = float(os.environ["JOB57_NAT_K"]); C.NS["n_per_bin"] = C.NS["n_per_bin"]*k; print(f"natural population: source counts x {k:.4f}", flush=True)
    print(f"[load] {time.time()-t0:.0f} s  {TAG}  skies {SK[0]}-{SK[-1]}  mode {MODE}  workers {nw}  out {PD}", flush=True)
    t1 = time.time(); todo = [j for j in SK if STAT or os.path.exists(f"{SRC}/stat_{j:03d}.pkl")]
    if len(todo) < len(SK): print(f"skies without a ranking part in {SRC} (skipped): {sorted(set(SK)-set(todo))}", flush=True)
    if nw <= 1: out = [work(j) for j in todo]
    else:
        with mp.get_context("fork").Pool(nw) as pool: out = list(pool.imap_unordered(work, todo))
    dt = time.time()-t1; n = sum(1 for o in out if o[1] > 0)
    print(f"DONE {n} skies in {dt:.0f} s wall = {dt/max(n, 1):.1f} s per sky = {3600*n/max(dt, 1e-9):.0f} skies per hour ({nw} workers, {MODE})", flush=True)
