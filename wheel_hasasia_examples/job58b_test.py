# Job 58b A2 test: the real-array option of job50_common.collect50 (one holodeck sky, CPU)
#  (1) geometry: the matrix cos(mu) over (pulsar, source) has rank 3 with array=..., i.e. one sky position per source
#      (the synthetic machine draws every angle independently: full rank);
#  (2) noise: timing-noise power per bin of pulsar i = reference / nfac_i^2;
#  (3) priors: prior width = sigma_d of the row; true offset within 2.9 sigma.
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
sys.path.insert(0, (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"))
import job50_common as C, job58b_common as B
os.chdir(C.J.BASE); C.J.load(verbose=False)
class Spy:
    def __init__(self): self.cm = []; self.nb = []; self.pri = []; self.lt = []; self.nf = []
    def psr(self, loc):
        self.cm.append(np.cos(loc["mu_all"][:400])); self.nb.append(float((loc["Pc"]*loc["sc"]*2.0/loc["rho_off"]**2/loc["fc"]**3)[0]))
        self.pri.append(float(loc["pri"][loc["i"]])); self.lt.append(loc["Lt"]); self.nf.append(float(loc["nfac"][loc["i"]]) if "nfac" in loc else 1.0); return {}
    def sky(self, loc): return {}
kw = dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", cand_bg=300, noskip=True, sea_scale="fixed", sky="holodeck", T=45, arms=[("on", "all", "oracle"), ("off", "all", "oracle")])
a = B.load_array("own"); akw = {k: a[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}
for lab, extra in (("real array", dict(array=akw)), ("synthetic 120 (Job 57)", {})):
    sp = Spy(); rec, info = C.collect50([100], hook=sp, **kw, **extra); cm = np.array(sp.cm); sv = np.linalg.svd(cm, compute_uv=False)
    nb = np.array(sp.nb); nf = np.array(sp.nf)
    print(f"{lab}: {len(rec)} pulsars; cos(mu) matrix {cm.shape}: singular values 1-5 / first = {np.round(sv[:5]/sv[0], 6)}; rank(1e-9) = {(sv > 1e-9*sv[0]).sum()}; |cos mu| max {np.abs(cm).max():.4f}")
    print(f"   timing-noise power x nfac^2, max/min over pulsars: {(nb*nf**2).max()/(nb*nf**2).min():.12f}; nfac range {nf.min():.3f}-{nf.max():.3f}")
    if extra: print(f"   prior widths equal the table: {np.allclose(sp.pri, a['sig_pc'])}; max |true offset| / sigma_d = {np.max(np.abs(sp.lt)/np.array(sp.pri)):.2f}")
