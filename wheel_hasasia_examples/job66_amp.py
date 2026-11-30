# ================= JOB 66 addition: background amplitude of each set of skies, measured from the skies =================
#   JOB57_HOLO_DIR=<dir> [JOB56_HOLO_UL=raw] /home/mattm/miniforge3/envs/discotech/bin/python job66_amp.py NAME NREAL [STRAIN_SCALE]
# As job57_heavy_check.py: per realisation, all binaries kept by the loader (upper-limit cut unless raw) + holodeck's faint background, summed as
# characteristic strain squared per 30-yr machine bin, fitted with A (f / 1 yr^-1)^(-2/3) by the notebook's fit_A.  Reported: median over realisations and 16-84%.
import os, sys, json
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "2"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
import job50_common as C
C.J.load(verbose=False); NS = C.NS; be = NS["bin_edges"]; bc = NS["bin_cent"]; T_OBS = NS["T_OBS"]
name = sys.argv[1]; nr = int(sys.argv[2]); s = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0; A = []; NB = []
for r in range(nr):
    d = C.holodeck_load(r); b30 = np.digitize(d["f"], be)-1; ok = (b30 >= 0) & (b30 < len(bc)); t30 = np.zeros(len(bc)); np.add.at(t30, b30[ok], (d["h"]**2*d["f"]*T_OBS)[ok])
    A.append(float(NS["fit_A"](s*s*(t30+d["sea"])))); NB.append(int(len(d["f"])))
out = dict(name=name, dir=C.HOLO_DIR, ul=C.HOLO_UL, n_real=nr, strain_scale=s, A_median=float(np.median(A)), A_p16=float(np.percentile(A, 16)), A_p84=float(np.percentile(A, 84)), A_mean=float(np.mean(A)), ratio_to_2p4e15=float(np.median(A)/2.4e-15), n_binaries_median=float(np.median(NB)), A=A)
json.dump(out, open((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + f"/wheel_hasasia_examples/job66_data/amp_{name}.json"), "w"), indent=1)
print(f"{name}: {nr} skies, A median {out['A_median']:.3e} (16-84% {out['A_p16']:.2e}-{out['A_p84']:.2e}), {out['ratio_to_2p4e15']:.3f} x 2.4e-15; binaries per sky (median, loudest 1000 per bin kept by holodeck, after the cut) {out['n_binaries_median']:.0f}")
