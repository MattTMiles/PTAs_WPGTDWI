# JOB 57 -- holodeck realisations (job56_holo_gen.py with an output directory and a number-density scale)
#   python job57_holo_gen.py R0 NR [OUTDIR] [COUNT_SCALE]   (COUNT_SCALE multiplies the galaxy number density: strain scales as its square root)
# JOB 56 Part B -- holodeck realisations (run in the holodeck venv, NOT discotech).
#   /home/mattm/projects/HSYMT/CW_lnL_check/.venv-holodeck/bin/python job56_holo_gen.py R0 NR
# Model: holodeck.librarian.param_spaces_classic.PS_Classic_Phenom_Uniform.model_for_params (holodeck 1.5.2)
# Single sources + background: sam.gwb(edges, hard, realize, loudest=1000, params=True)
#   (-> holodeck.single_sources.ss_gws_redz).  Nothing is rescaled.
import os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import holodeck as holo
from holodeck import cosmo
from holodeck.constants import MSOL, GYR, PC
import holodeck.librarian.param_spaces_classic as psc

OUT = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples/job56_data/holodeck")
YR_S = 365.25*86400.0; T45 = 45.0*YR_S
KMAX = 142                                   # edges k/T45, k = 1..142  ->  0.704 nHz .. 100.0 nHz (141 bins)
EDGES = np.arange(1, KMAX+1)/T45
NLOUD = 1000
# hand-built values (notebook cell 3): NG_PSI0, NG_MPSI0, NG_MU, NG_EPS ; hardening at holodeck fiducials
PARAMS = dict(gsmf_phi0_log10=-2.0, gsmf_mchar0_log10=11.4, mmb_mamp_log10=8.60, mmb_scatter_dex=0.30,
              hard_time=3.0, hard_gamma_inner=-1.0)

if __name__ == "__main__":
    r0 = int(sys.argv[1]); nr = int(sys.argv[2]); t0 = time.time()
    if len(sys.argv) > 3: OUT = sys.argv[3]; os.makedirs(OUT, exist_ok=True)
    if len(sys.argv) > 4: PARAMS["gsmf_phi0_log10"] = PARAMS["gsmf_phi0_log10"]+np.log10(float(sys.argv[4]))
    if len(sys.argv) > 5: PARAMS["mmb_mamp_log10"] = float(sys.argv[5])          # heavy case: black-hole-to-bulge mass normalisation
    if len(sys.argv) > 6: PARAMS["gsmf_mchar0_log10"] = float(sys.argv[6])       # heavy case: characteristic galaxy stellar mass
    print("PARAMS", PARAMS, "OUT", OUT, flush=True)
    np.random.seed(56000+r0)
    space = psc.PS_Classic_Phenom_Uniform(nsamples=1, seed=1)
    sam, hard = space.model_for_params(PARAMS)
    settings = dict(space.DEFAULTS); settings.update(PARAMS)
    hc_ss, hc_bg, sspar, bgpar = sam.gwb(EDGES, hard, realize=nr, loudest=NLOUD, params=True)
    print("gwb", hc_ss.shape, hc_bg.shape, sspar.shape, f"{time.time()-t0:.0f} s", flush=True)
    fc = 0.5*(EDGES[1:]+EDGES[:-1])
    for r in range(nr):
        ok = hc_ss[:, r, :] > 0
        b = np.where(ok)[0]                                  # 45-yr bin index of each kept source
        mt = sspar[0][:, r, :][ok]/MSOL; q = sspar[1][:, r, :][ok]
        zi = sspar[2][:, r, :][ok]; zf = sspar[3][:, r, :][ok]
        dc_cm = cosmo.comoving_distance(zf).cgs.value
        np.savez_compressed(f"{OUT}/real_{r0+r:03d}.npz", edges45=EDGES, fcent=fc, bin=b.astype(np.int32),
                            mtot_msun=mt, mrat=q, z_init=zi, z_final=zf, dcom_m=dc_cm/100.0,
                            hc_ss=hc_ss[:, r, :][ok], hc_bg=hc_bg[:, r], nloud=NLOUD, T45=T45,
                            params=np.array(sorted(settings.items()), dtype=object), seed=56000+r0,
                            holodeck_version=holo.__version__)
    print(f"saved {nr} realisations from {r0}, {time.time()-t0:.0f} s", flush=True)
