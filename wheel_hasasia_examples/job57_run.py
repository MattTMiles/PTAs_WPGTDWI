# ================= JOB 57 -- the paper run on holodeck skies ======================================
# Corrected machine (job54_common.Joint54, randph=True), enlarged candidate pool (cand_bg=300), faint background scaled
# correctly with span (sea_scale="fixed"), no sky skipped (noskip=True), census priors.
#   python job57_run.py NWORKERS CONFIG [SKY0 SKY1]        CONFIG in CFG below; variant via JOB57_VAR (see VARS)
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
import job50_common as C, job52_common as H52, job54_common as H
os.chdir(C.J.BASE)
ORA = [("on", "all", "oracle"), ("off", "all", "oracle")]; FUL = [("on", "all", "full"), ("off", "all", "full")]
BASE = dict(marg=False, rate=1.0, sens_n=1.0, fine=False, priors="census", cand_bg=300, noskip=True, sea_scale=V.pop("sea_scale", "fixed"), **V)
NL = (1, 3, 7, 12, 30, 100, 300, "all", "det", "detopt"); KEY = (12, "det", "detopt", "all"); SIGS = (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0); TW = 0.25
def arms_cfg(kind):
    if kind == "full":      # 45 yr
        a = [(v, n, "t1") for v in ("ref", "A") for n in NL] + [("ref", n, t) for n in NL for t in ("t10", "tinf")]
        a += [(v, n, "t1") for n in (12, "det") for v in ("q1", "q2", "q2s", "off", "fo", "ao", "ot")] + [(v, "all", "t1") for v in ("off", "fo", "ao", "ot")]
        return a, [("ref", n, "t1") for n in (12, "det", "all")] + [("A", 12, "t1")], SIGS
    if kind == "span":      # other spans
        a = [(v, n, "t1") for v in ("ref", "A") for n in NL] + [("ref", n, t) for n in KEY for t in ("t10", "tinf")] + [("off", n, "t1") for n in (12, "det")]
        return a, [], ()
    if kind == "heavy":     # addendum Part C
        return [(v, n, t) for v in ("ref", "off") for n in (12, "det") for t in ("t1", "t10")] + [(v, n, "t1") for n in (12, "det") for v in ("q1", "q2", "q2s", "fo", "ao", "ot", "A")], [], ()
    if kind == "small":     # population variants, long spans
        return [(v, n, "t1") for v in ("ref", "A") for n in (12, "det", "detopt")] + [("off", 12, "t1")], [], ()
CFG = {"T45": (45, "full"), "T30": (30, "span"), "T20": (20, "span"), "T15": (15, "span"), "H45": (45, "heavy"), "H15": (15, "heavy"), "S45": (45, "small"), "S15": (15, "small"), "S100": (100, "small"), "S200": (200, "small")}
cfg = sys.argv[2]; TT, KIND = CFG[cfg]; TAG = f"{VAR}_{cfg}"; PD = f"job57_data/parts_{TAG}"; os.makedirs(PD, exist_ok=True)
SK = range(int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else range(100, 300)
BASE["T"] = TT


def work(task):
    name, j = task; kw = dict(BASE); fn = f"{PD}/{name}_{j:03d}.pkl"
    if os.path.exists(fn): return name
    t0 = time.time()
    if name == "stat":
        res = C.collect50([j], hook=H52.Stat52(store=False), arms=FUL, **kw)
    else:
        src = pickle.load(open(f"{PD}/stat_{j:03d}.pkl", "rb"))[1][0]
        nd = int((src["arr_bg"] >= 3).sum()); no = int((src["arr_opt"] >= 3).sum()); rep = {"det": nd, "detopt": no}
        arms, sig_arms, sigs = arms_cfg(KIND)
        sub = lambda al: list(dict.fromkeys((v, rep.get(n, n), t) for (v, n, t) in al if rep.get(n, n) != 0))
        hk = H.Joint54({src["sky"]: (src["cand"], src["arr_opt"])}, sub(arms), diag=True, sig_arms=sub(sig_arms), sigs=sigs, randph=True)
        hk.diag_ns = ((12, ""),) + (((nd, "@det"),) if nd >= 1 else ())
        res = C.collect50([j], hook=hk, arms=ORA, **kw)
        for r in res[0]:
            r["ndet"] = nd; r["ndopt"] = no
            for tok, n in rep.items():
                if n == 0:        # empty known set: the prior decides
                    for (v, n_, t) in arms:
                        if n_ == tok: r[f"w|{v}|{tok}|{t}"] = bool(abs(r["Ltrue"]) > TW); r[f"m|{v}|{tok}|{t}"] = float("nan")
                    for (v, n_, t) in sig_arms:
                        if n_ == tok:
                            for s in sigs: r[f"w|{v}|{tok}|{t}|s{s:g}"] = bool(abs(r["Ltrue"]/r["pri"]*s) > TW); r[f"m|{v}|{tok}|{t}|s{s:g}"] = float("nan")
                    continue
                for k in list(r.keys()):
                    p = k.split("|")
                    if len(p) >= 3 and p[0] in ("w", "m", "Lh") and p[2] == str(n): r["|".join(p[:2]+[tok]+p[3:])] = r[k]
                    if len(p) >= 2 and p[0] in ("Kfin", "Kco") and p[1] == str(n): r["|".join([p[0], tok]+p[2:])] = r[k]
        for d in res[1]: d["ndet"] = nd; d["ndopt"] = no
    pickle.dump(res, open(fn+".tmp", "wb")); os.replace(fn+".tmp", fn)
    print(f"  [{TAG} {name} sky {j}] {time.time()-t0:.0f} s  records {len(res[0])}", flush=True)
    return name


if __name__ == "__main__":
    nw = int(sys.argv[1]); t0 = time.time(); C.J.load(verbose=False)
    if NATR:      # hand-built population renormalised: scale the source counts (equivalent to RATE_RESIDUAL x k)
        k = float(os.environ["JOB57_NAT_K"]); C.NS["n_per_bin"] = C.NS["n_per_bin"]*k; print(f"natural population: source counts x {k:.4f}", flush=True)
    print(f"[load] {time.time()-t0:.0f} s  {TAG}  skies {SK[0]}-{SK[-1]}  kwargs {BASE}", flush=True)
    for n in ("stat", "joint"):
        with mp.get_context("fork").Pool(nw) as pool:
            for k, name in enumerate(pool.imap_unordered(work, [(n, j) for j in SK])):
                if k % 20 == 0: print(f"[progress] {n} {k+1}/{len(SK)}, {time.time()-t0:.0f} s", flush=True)
        rec = []; info = []
        for j in SK:
            r_, i_ = pickle.load(open(f"{PD}/{n}_{j:03d}.pkl", "rb")); rec += r_; info += i_
        rec.sort(key=lambda r: (r["sky"], r["psr"])); info.sort(key=lambda d: d["sky"])
        pickle.dump(dict(rec=rec, info=info), open(f"job57_data/run_{n}_{TAG}.pkl", "wb")); print(f"[{n}] records {len(rec)} skies {len(info)}", flush=True)
    print(f"TOTAL {time.time()-t0:.0f} s", flush=True); open(f"job57_logs/DONE_{TAG}", "w").write(time.ctime())
