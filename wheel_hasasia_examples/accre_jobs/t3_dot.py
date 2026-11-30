# T3: rebuild the dot-plot file of the figure pulsar (J1629-6902, sky 100, 45 yr) and compare it with the tracked
# PAPER_figures/paper_v2/fig2_dotplot_45yr.json.  The dot-plot block of job66_fig.py, 45 yr only; nothing tracked is written.
#   $PY_GPU accre_jobs/t3_dot.py        (GPU)   -> accre_logs/t3_fig2_dotplot_45yr.json
import os, sys, json, pickle
os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["MPLBACKEND"] = "Agg"; os.environ.pop("DISPLAY", None)
import numpy as np
WD = os.environ["HSYMT_ROOT"]+"/wheel_hasasia_examples"; sys.path.insert(0, WD); os.environ["JOB57_HOLO_DIR"] = WD+"/job66_data/holo_ng15"
import gpuport_common as GP, job58b_common as B58, job61_common as M
C = GP.C; os.chdir(C.J.BASE); T = 45
F63 = json.load(open("job63_data/fig.json")); IP = int(F63["index"]); NAME = F63["pulsar"]; JS = int(json.load(open("job66_data/figsel_ng.json"))["sky"])
arr = B58.load_array("flat"); assert arr["psr"][IP] == NAME; print("pulsar", NAME, "index", IP, "sky", JS, flush=True)
GP.preload(); C.J.load(verbose=False); akw = {k: arr[k] for k in ("ra", "dec", "dist_pc", "sig_pc", "nfac")}; l = lambda x: [float(v) for v in np.asarray(x)]
kw = GP.base_kw(T); kw.update(array=akw); os.makedirs(f"job66_data/parts_ng_{T}", exist_ok=True); sfn = f"job66_data/parts_ng_{T}/stat_{JS:03d}.pkl"
if not os.path.exists(sfn):                         # the ranking part, made exactly as job66_run.work makes it (and left where job66_run looks for it)
    r_ = GP.collect_gpu([JS], hook=B58.Stat58(store=False), arms=GP.FUL, **kw); pickle.dump(r_, open(sfn+".tmp", "wb")); os.replace(sfn+".tmp", sfn)
st = pickle.load(open(sfn, "rb"))[1][0]; snr = np.sqrt(np.maximum(M.com_snr2(st, arr, JS), 0)); n3 = int((snr >= 3).sum())
dot = M.Dot(IP); GP.collect_gpu([JS], hook=M.Pat61(dot), arms=GP.ORA, **kw); F = dot.full
idx = F["idx"]; top = st["cand"][np.argsort(snr)[::-1][:12]]; det = set(int(x) for x in top[:n3]); tw = set(int(x) for x in top)-det; hd = C.holodeck_load(JS-C.HOLO_J0)
mark = np.array(["detectable" if int(i) in det else "twelve_only" if int(i) in tw else "" for i in idx])
new = dict(meta=dict(sky=JS, span_yr=T, pulsar=NAME, pulsar_index=IP, true_distance_pc=F["L_pc"], sigma_d_pc=F["pri"], detectable_set_size=n3),
           bins=dict(frequency_nHz=l(F["fb"]*1e9), earth_terms=l(F["tE"]), pulsar_terms=l(F["tP"]), sea_earth_plus_pulsar=l(F["sea"]), timing_noise=l(F["Nb"]), total_gw=l(F["tE"]+F["tP"]+F["sea"])),
           sources=dict(f_earth_nHz=l(F["fE"]*1e9), f_pulsar_nHz=l(F["fP"]*1e9), power_earth=l(F["PE"]), power_pulsar=l(F["PP"]), share_earth=l(F["sE"]), share_pulsar=l(F["sP"]), chirp_mass_redshifted_msun=l(hd["mc"][idx]*(1+hd["z"][idx])), redshift=l(hd["z"][idx]), marked=[bool(m) for m in mark], marked_as=[str(m) for m in mark]))
json.dump(new, open("accre_logs/t3_fig2_dotplot_45yr.json", "w"))
ref = json.load(open(os.environ["HSYMT_ROOT"]+"/PAPER_figures/paper_v2/fig2_dotplot_45yr.json")); ok = True
for k in ("true_distance_pc", "sigma_d_pc", "detectable_set_size"):
    same = new["meta"][k] == ref["meta"][k]; ok &= same; print(f"meta {k}: new {new['meta'][k]!r} tracked {ref['meta'][k]!r} {'same' if same else 'DIFFERENT'}")
for grp in ("bins", "sources"):
    for k, v in ref[grp].items():
        a = new[grp][k]
        if len(a) != len(v): ok = False; print(f"{grp}.{k}: LENGTH new {len(a)} tracked {len(v)}"); continue
        if k in ("marked", "marked_as"): nd = sum(x != y for x, y in zip(a, v)); ok &= nd == 0; print(f"{grp}.{k}: {len(v)} entries, {nd} differ"); continue
        a = np.array(a, float); v = np.array(v, float); d = np.abs(a-v); rel = np.max(d/np.maximum(np.abs(v), 1e-300)); ok &= bool(rel < 1e-6)
        print(f"{grp}.{k}: {len(v)} entries, identical {int((a == v).sum())}, largest relative difference {rel:.2e}")
print("T3", "PASS: the binaries match the tracked file" if ok else "FAIL")
