# GPU port, step 1: CPU profile of the joint pass (1 core).  Creates only gpuport_data/*, gpuport_logs/*.
#   python gpuport_profile.py            (holodeck sky 100 "full", stat pass, natural sky 100 with the job54_test arms)
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import scipy.fft as sfft
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import gpuport_common as GP
C = GP.C; H = GP.H; H52 = GP.H52
os.makedirs("gpuport_data", exist_ok=True)
T = {}; CALLS = []
def add(k, dt): T[k] = T.get(k, 0.0)+dt
def wrap(mod, name):
    f = getattr(mod, name)
    def g(*a, **k):
        t0 = time.perf_counter(); r = f(*a, **k); add(name, time.perf_counter()-t0); return r
    setattr(mod, name, g)

def stat_fft_timed(B, Gd, G, var, n, d, Pun):      # job54_common.stat_fft line for line, with timers
    pc = time.perf_counter; t0 = pc()
    kst = H.VAR[var][0]; ck = B["ST"][kst]["cP"][:n]; qo = G[kst]["q"][:n]; N = Gd["N"]; dk = Gd["dk"]; L0 = Gd["L0"]
    if B.get("phi") is not None: ck = ck*np.exp(1j*B["phi"][:n])[:, None]
    W = 2.0*(ck @ (np.conj(d)/Pun))*np.exp(1j*qo*dk*L0); t1 = pc()
    arr = np.zeros(N, complex)
    arr += np.bincount(qo, weights=W.real, minlength=N)+1j*np.bincount(qo, weights=W.imag, minlength=N); t2 = pc()
    cw = ck/np.sqrt(Pun)[None, :]; Gm = cw @ np.conj(cw).T; t3 = pc()
    dq = (qo[:, None]-qo[None, :]); ph = np.exp(1j*dq*(dk*L0)); dq = dq % N
    Gp = (Gm*ph).ravel(); dq = dq.ravel(); t4 = pc()
    arr -= np.bincount(dq, weights=Gp.real, minlength=N)+1j*np.bincount(dq, weights=Gp.imag, minlength=N); t5 = pc()
    S = sfft.ifft(arr, norm="forward", workers=1).real[:Gd["M"]]; t6 = pc()
    add("fft:W matmul", t1-t0); add("fft:zeros+bincount W", t2-t1); add("fft:Gram matmul", t3-t2); add("fft:Gram phase", t4-t3)
    add("fft:Gram bincount", t5-t4); add("fft:ifft", t6-t5); CALLS.append((N, Gd["M"], n, t6-t0))
    return S

def timed_hook(hk):
    f = hk.psr
    def g(loc):
        t0 = time.perf_counter(); r = f(loc); add("hook.psr total", time.perf_counter()-t0); return r
    hk.psr = g; return hk

if __name__ == "__main__":
    what = sys.argv[1:] or ["holo", "stat", "nat"]
    t0 = time.time(); C.J.load(verbose=False); print(f"[load] {time.time()-t0:.0f} s", flush=True)
    for nm in ("build", "grid", "phasors", "setup"): wrap(H, nm)
    H.stat_fft = stat_fft_timed
    res = {}
    for w in what:
        T.clear(); CALLS.clear(); t0 = time.time()
        if w == "holo":
            out = GP.run_joint(100, "full", 45, H.Joint54, wrap_hook=timed_hook)
            pickle.dump(out, open("gpuport_data/cpu_holo100_full.pkl", "wb"))
        elif w == "small":
            out = GP.run_joint(100, "small", 45, H.Joint54, wrap_hook=timed_hook)
            pickle.dump(out, open("gpuport_data/cpu_holo100_small.pkl", "wb"))
        elif w == "stat":
            out = C.collect50([100], hook=timed_hook(H52.Stat52(store=False)), arms=GP.FUL, **GP.base_kw(45))
            ref = pickle.load(open("job57_data/parts_main_T45/stat_100.pkl", "rb"))
            print("stat pass arr_opt identical to production:", np.array_equal(out[1][0]["arr_opt"], ref[1][0]["arr_opt"]), flush=True)
        elif w == "nat":
            out = GP.run_nat(100, H.Joint54, wrap_hook=timed_hook)
            pickle.dump(out, open("gpuport_data/cpu_nat100_test.pkl", "wb"))
        tot = time.time()-t0; res[w] = dict(total=tot, T=dict(T), calls=list(CALLS))
        print(f"=== {w}: wall {tot:.1f} s", flush=True)
        for k, v in sorted(T.items(), key=lambda x: -x[1]): print(f"   {k:28s} {v:8.1f} s  {100*v/tot:5.1f} %", flush=True)
        pickle.dump(res, open(f"gpuport_data/profile_cpu_{'_'.join(what)}.pkl", "wb"))
