# ================= JOB 57 addendum Parts B and D: the strongest binaries as Earth terms and as pulsar terms ========
# For every pulsar: every binary's share of its frequency bin as an Earth term and as a pulsar term (45 yr, bins k/T to
# 100 nHz, nearest bin, no leakage).  Bin total = all Earth terms + all pulsar terms landing there + the sea (both halves).
#   JOB57_VAR=main|heavy python job57_six.py NWORKERS SKY0 SKY1
import os, sys, time, pickle
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
VAR = os.environ.get("JOB57_VAR", "main")
if VAR == "heavy": os.environ["JOB57_HOLO_DIR"] = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/job57_data/holo_heavy")
import multiprocessing as mp
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C
os.chdir(C.J.BASE); PD = f"job57_data/six_{VAR}"; os.makedirs(PD, exist_ok=True)
BASE = dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", cand_bg=300, noskip=True, sea_scale="fixed", sky="holodeck", T=45, arms=[("on", "all", "oracle"), ("off", "all", "oracle")])
FULL_SKIES = (100,)            # skies for which every pulsar's dot-plot arrays are kept (Part D)


class Six:
    def __init__(self): self.rows = []; self.full = {}
    def sky(self, loc): return {}
    def psr(self, loc):
        j, i = loc["j"], loc["i"]; f2, P0, sc, Ts, rt = loc["f2"], loc["P0"], loc["sc"], loc["Ts"], loc["rt"]
        fP, pf = loc["fP_all"], loc["pf_all"]; nb = int(1.0e-7*Ts)+1; fb = np.arange(1, nb+1)/Ts
        bE = np.clip(np.rint(f2*Ts).astype(int)-1, 0, nb-1); bP = np.clip(np.rint(fP*Ts).astype(int)-1, 0, nb-1)
        PE = P0*sc; PP = P0*pf*sc
        tE = np.bincount(bE, weights=PE, minlength=nb); tP = np.bincount(bP, weights=PP, minlength=nb); tP0 = np.bincount(bE, weights=PE, minlength=nb)
        sea = 2.0*np.atleast_1d(loc["bsea"](fb))*rt; tot = tE+tP+sea; tot_off = tE+tP0+sea
        sE = PE/tot[bE]; sP = PP/tot[bP]
        band = (f2 >= 2e-9) & (f2 <= 3e-8); ib = np.where(band)[0]; six = ib[np.argsort(-sE[ib])[:6]]
        d = C.holodeck_load(j-C.HOLO_J0); mz = d["mc"][six]*(1+d["z"][six])
        row = dict(sky=j, psr=i, sE=sE[six], sP=sP[six], fr=fP[six]/f2[six], pr=pf[six], fE=f2[six], fP=fP[six], PE=PE[six], PP=PP[six], mz=mz, z=d["z"][six],
                   s_amp=(PP/tot[bE])[six], s_frq=(PE/tot[bP])[six], sE_off=(PE/tot_off[bE])[six], mov=((f2-fP)*Ts)[six], L_pc=float(loc["Lpc"]), pri=float(loc["pri"][i]))
        self.rows.append(row)
        if j in FULL_SKIES:
            Nb = (loc["Pc"]*sc*2.0/np.maximum(loc["rho_off"], 1e-300)**2/loc["fc"]**3)[0]*fb**3
            keep = np.argsort(-np.maximum(PE, PP)*(f2 <= 1e-7))[:4000]; keep = np.union1d(keep, six)
            self.full[(j, i)] = dict(fb=fb, tE=tE.astype(np.float32), tP=tP.astype(np.float32), sea=sea.astype(np.float32), Nb=Nb.astype(np.float32), idx=keep, fE=f2[keep], fP=fP[keep],
                                     PE=PE[keep].astype(np.float32), PP=PP[keep].astype(np.float32), sE=sE[keep].astype(np.float32), sP=sP[keep].astype(np.float32),
                                     mz=(d["mc"][keep]*(1+d["z"][keep])).astype(np.float32), z=d["z"][keep].astype(np.float32), six=six)
        return {}


def work(j):
    fn = f"{PD}/six_{j:03d}.pkl"
    if os.path.exists(fn): return j
    t0 = time.time(); h = Six(); C.collect50([j], hook=h, **BASE)
    pickle.dump(dict(rows=h.rows, full=h.full), open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn); print(f"  [{VAR} six sky {j}] {time.time()-t0:.0f} s", flush=True); return j


if __name__ == "__main__":
    nw = int(sys.argv[1]); SK = range(int(sys.argv[2]), int(sys.argv[3])); t0 = time.time(); C.J.load(verbose=False)
    with mp.get_context("fork").Pool(nw) as pool:
        for k, _ in enumerate(pool.imap_unordered(work, SK)): pass
    print(f"TOTAL {time.time()-t0:.0f} s", flush=True); open(f"job57_logs/DONE_six_{VAR}", "w").write(time.ctime())
