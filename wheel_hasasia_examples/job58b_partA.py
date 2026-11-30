# ================= JOB 58b Part A -- tables A3 (headline on the real array) and A4 (by pulsar) =================
import os, sys, csv, json, pickle
os.environ["MPLBACKEND"] = "Agg"
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac
import job58b_common as B
PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/"); OUT = {}
def W(name, header, rows):
    with open(PF+name.replace(".csv", SFX+".csv"), "w", newline="") as fh: w = csv.writer(fh); w.writerow(header); w.writerows(rows)
    print(f"   wrote PAPER_figures/{name} ({len(rows)} rows)")
S0, S1 = [int(x) for x in os.environ.get("JOB58B_SKIES", "100,200").split(",")]; SFX = os.environ.get("JOB58B_SFX", "")      # sky range; suffix of the outputs
def ld(nz, c, kind="joint"):
    """merge the per-sky parts of one run (the merged run_*.pkl files hold only the last sky range that was run)"""
    fs = [f"job58b_data/parts_{nz}_{c}/{kind}_{j:03d}.pkl" for j in range(S0, S1)]
    if not all(os.path.exists(f) for f in fs): return None
    rec = []; info = []
    for f in fs: r_, i_ = pickle.load(open(f, "rb")); rec += r_; info += i_
    return dict(rec=rec, info=info)
R = {(nz, T): ld(nz, f"B{T}") for nz in ("own", "flat") for T in (45, 20, 15)}; RI = {k: v["info"] for k, v in R.items() if v is not None}; R = {k: v["rec"] for k, v in R.items() if v is not None}
S = {(nz, T): ld(nz, f"B{T}", "stat")["info"] for (nz, T) in R}
LAB = {12: "12 binaries known", "det": "detectable set (strict)", "detopt": "detectable set (optimal)", "all": "every candidate"}
NZ = {"own": "own noise", "flat": "100 ns for all"}
f3 = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"
print("================ A2: noise each pulsar gets ================")
for nz in ("own", "flat"):
    a = B.load_array(nz); s = a["s14_us"]*1e3
    print(f"   {NZ[nz]}: per 14 days [ns] min {s.min():.0f}, 10% {np.percentile(s, 10):.0f}, median {np.median(s):.0f}, 90% {np.percentile(s, 90):.0f}, max {s.max():.0f}; from own par file {int(a['s14_own'].sum())}, given the median {int((~a['s14_own']).sum()) if nz == 'own' else 0}; equivalent number of 100-ns pulsars {np.sum(a['nfac']**2):.1f}")
print("\n================ A3: fraction of pulsars with the right distance (within 0.25 pc), holodeck skies ================")
rows = []
for (nz, T), rec in sorted(R.items(), key=lambda x: (x[0][0] != "own", -x[0][1])):
    sky = np.array([r["sky"] for r in rec]); nsk = len(np.unique(sky)); npsr = len(rec)/nsk; one = np.ones(len(rec), bool)
    po = frac(np.array([abs(r["Ltrue"]) < 0.25 for r in rec]), one, sky)
    nd = np.array([d["ndet"] for d in RI[(nz, T)]]); no = np.array([d["ndopt"] for d in RI[(nz, T)]]); nc = np.array([d["ncand"] for d in S[(nz, T)]])
    print(f"   {NZ[nz]}, {T} yr ({nsk} skies, {npsr:.0f} pulsars per sky): prior only {f3(po)}; detectable binaries per sky: strict median {np.median(nd):.0f} (10-90% {np.percentile(nd, 10):.0f}-{np.percentile(nd, 90):.0f}), optimal {np.median(no):.0f}; candidates {np.median(nc):.0f}")
    OUT[f"{nz}|{T}|ndet"] = [float(np.median(nd)), float(np.median(no)), float(np.median(nc))]; OUT[f"{nz}|{T}|prior"] = list(po[:3])
    for n in (1, 3, 7, 12, 30, 100, "det", "detopt", "all"):
        for t in ("t1", "t10", "tinf"):
            k = f"w|ref|{n}|{t}"
            if not all(k in r for r in rec): continue
            a = frac(~np.array([r[k] for r in rec]), one, sky); OUT[f"{nz}|{T}|{n}|{t}"] = list(a[:3])
            rows.append([nz, T, n, {"t1": "x1", "t10": "x10", "tinf": "perfect"}[t], nsk, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[0]*npsr:.2f}"])
            if n in LAB: print(f"      {LAB[n]:<26s} timing {rows[-1][3]:<8s}: {f3(a)}  = {a[0]*npsr:5.1f} of {npsr:.0f}")
    for v in ("A", "off"):
        k = f"w|{v}|12|t1"
        if all(k in r for r in rec): a = frac(~np.array([r[k] for r in rec]), one, sky); OUT[f"{nz}|{T}|12|{v}"] = list(a[:3]); print(f"      12 known, {'Earth terms removed' if v == 'A' else 'retardation off':<20s}       : {f3(a)}")
W("job58b_A3_headline.csv", ["noise", "span_yr", "known_set", "timing", "n_skies", "frac_right", "lo95", "hi95", "pulsars_right_of_135"], rows)
TOOTH = 9.7156e-9/1e-8      # c / f at 10 nHz and 90 deg [pc]  (c = 9.7156e-9 pc/s, the machine's C_PC_S)
print("\n================ A3: the 90%-pure catalogue (gate on the margin; threshold from even skies, tested on odd skies) ================")
def smooth7(y): return np.array([y[max(i-3, 0):i+4].mean() for i in range(len(y))])
G = np.arange(0.5, 100.01, 0.5); rowsG = []; THR = {}
KB = (("K < 3", 0, 3), ("3-10", 3, 10), ("10-60", 10, 60), ("> 60", 60, np.inf))
for (nz, T), rec in sorted(R.items(), key=lambda x: (x[0][0] != "own", -x[0][1])):
    sky = np.array([r["sky"] for r in rec]); tr = sky % 2 == 0; nho = len(np.unique(sky[~tr]))
    for n in (12, "det", "detopt", "all"):
        for t in ("t1", "t10"):
            mk, wk = f"m|ref|{n}|{t}", f"w|ref|{n}|{t}"
            if not all(wk in r for r in rec): continue
            m = np.array([r[mk] for r in rec], float); m = np.where(np.isfinite(m), m, -np.inf); ok = ~np.array([r[wk] for r in rec]); K = np.array([r.get(f"Kco|{n}", np.nan) for r in rec], float)
            o = np.argsort(-m[tr]); okt = ok[tr][o]; mt = m[tr][o]; ps = smooth7(np.array([okt[:max(int(round(g/100*len(okt))), 1)].mean() for g in G]))
            lab = f"{NZ[nz]}, {T} yr, {LAB[n]}, timing {'x1' if t == 't1' else 'x10'}"
            if not (ps >= 0.90).any():
                print(f"   {lab}: none (best train purity {ps.max():.3f})"); rowsG.append([nz, T, n, t, 0, "", "", "", "", "", "", "", f"{ok[~tr].sum()/nho:.2f}"]); continue
            gi = np.where(ps >= 0.90)[0][-1]; thr = mt[max(int(round(G[gi]/100*len(okt))), 1)-1]; sel = (~tr) & (m >= thr); pu = frac(ok, sel, sky); THR[(nz, T, n, t)] = thr
            mk_ = [float(np.mean((K[sel] >= a) & (K[sel] < b))) if sel.sum() else np.nan for (_, a, b) in KB]
            K10 = 6*np.array([r["pri"] for r in rec])/TOOTH; mk10 = [float(np.mean((K10[sel] >= a) & (K10[sel] < b))) if sel.sum() else np.nan for (_, a, b) in KB]
            print(f"   {lab}: {sel.sum()/nho:5.2f} per sky, purity {f3(pu)}; make-up by K: " + ", ".join(f"{l} {x:.2f}" for (l, _, _), x in zip(KB, mk_)) + "; by the pulsar's K at 10 nHz, 90 deg: " + ", ".join(f"{l} {x:.2f}" for (l, _, _), x in zip(KB, mk10)) + f" (right without the gate: {ok[~tr].sum()/nho:.1f} per sky)")
            rowsG.append([nz, T, n, t, f"{sel.sum()/nho:.3f}", f"{pu[0]:.3f}", f"{pu[1]:.3f}", f"{pu[2]:.3f}"] + [f"{x:.3f}" for x in mk_] + [f"{ok[~tr].sum()/nho:.2f}"] + [f"{x:.3f}" for x in mk10])
            OUT[f"gate|{nz}|{T}|{n}|{t}"] = dict(per_sky=float(sel.sum()/nho), purity=list(pu[:3]), K=mk_, K10=mk10, thr=float(thr))
            if (nz, T, n, t) in (("own", 45, 12, "t1"), ("flat", 45, 12, "t1")):
                names = np.array([r["name"] for r in rec])[sel]; u, c = np.unique(names, return_counts=True); oo = np.argsort(-c)
                print("        who is in it: " + ", ".join(f"{u[i]} {c[i]}/{nho}" for i in oo[:12]))
W("job58b_A3_certification.csv", ["noise", "span_yr", "known_set", "timing", "catalogue_per_sky_of_135", "purity", "lo95", "hi95", "frac_K_lt_3", "frac_K_3_10", "frac_K_10_60", "frac_K_gt_60", "right_per_sky_without_gate", "frac_K10nHz_lt_3", "frac_K10nHz_3_10", "frac_K10nHz_10_60", "frac_K10nHz_gt_60"], rowsG)
print("\n================ A3: the running tally out of 135 (12 binaries known) ================")
rows = []
for nz in ("own", "flat"):
    if (nz, 45) not in R: continue
    for order, s2, l2, l3 in (("background_first", "q2", "add the faint background", "add every other binary"), ("binaries_first", "q2s", "add every other binary", "add the faint background")):
        seq = [("1", "known binaries + timing noise only", 45, "w|q1|12|t1"), ("2", l2, 45, f"w|{s2}|12|t1"), ("3", l3, 45, "w|off|12|t1"), ("4", "add the pulsar term's time delay (the reference)", 45, "w|ref|12|t1"),
               ("5", "timing x10 better", 45, "w|ref|12|t10"), ("6", "perfect timing", 45, "w|ref|12|tinf")] + [(f"7_{T}yr", f"{T}-year span (timing x1)", T, "w|ref|12|t1") for T in (20, 15) if (nz, T) in R]
        line = []
        for step, lab, T, key in seq:
            rr = R[(nz, T)]; sk = np.array([r["sky"] for r in rr]); a = frac(~np.array([r[key] for r in rr]), np.ones(len(rr), bool), sk)
            rows.append([nz, order, step, lab, T, f"{a[0]:.4f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[0]*135:.2f}"]); line.append(f"{a[0]*135:.1f}")
        print(f"   {NZ[nz]:<15s} {order:<17s}: " + " -> ".join(line)); OUT[f"tally|{nz}|{order}"] = line
W("job58b_A3_running_tally.csv", ["noise", "order", "step", "what_is_added", "span_yr", "frac_right", "lo95", "hi95", "count_of_135"], rows)
print("\n================ A4: by pulsar (12 binaries known, 45 yr, timing x1) ================")
TOOTH = 9.7156e-9/1e-8      # c / f at 10 nHz and 90 deg [pc]  (c = 9.7156e-9 pc/s, the machine's C_PC_S)
a_own = B.load_array("own"); rows = []
for i in np.argsort(a_own["sig_pc"]):
    row = [a_own["psr"][i], f"{a_own['dist_pc'][i]:.1f}", f"{a_own['sig_pc'][i]:.2f}", int(a_own["rule"][i]), f"{6*a_own['sig_pc'][i]/TOOTH:.1f}", f"{a_own['s14_us'][i]*1e3:.0f}", "own" if a_own["s14_own"][i] else "median"]
    for nz in ("own", "flat"):
        if (nz, 45) not in R: row += ["", ""]; continue
        rr = [r for r in R[(nz, 45)] if r["psr"] == i]; ok = np.array([not r["w|ref|12|t1"] for r in rr]); thr = THR.get((nz, 45, 12, "t1"), np.inf)
        ho = np.array([r["sky"] % 2 == 1 for r in rr]); ce = np.array([r["m|ref|12|t1"] >= thr for r in rr])
        row += [f"{ok.mean():.2f}", f"{ce[ho].mean():.2f}"]
    rows.append(row)
W("job58b_A4_by_pulsar.csv", ["psr", "dist_pc", "sigma_d_pc", "rule", "K_10nHz_90deg", "noise_ns_per_14d_own", "noise_source", "frac_skies_right_own_noise", "frac_skies_certified_own_noise", "frac_skies_right_100ns", "frac_skies_certified_100ns"], rows)
OUT["A4"] = rows; json.dump(OUT, open(f"job58b_data/partA{SFX}.json", "w"), indent=1)
for r in rows[:25]: print("   " + " | ".join(str(x) for x in r))
r_ = np.array([[float(x) if x != "" else np.nan for x in r[7:]] for r in rows]); K = np.array([float(r[4]) for r in rows])
for lab, m in (("K < 3", K < 3), ("3 <= K < 10", (K >= 3) & (K < 10)), ("10 <= K < 60", (K >= 10) & (K < 60)), ("60 <= K < 600", (K >= 60) & (K < 600)), ("K >= 600", K >= 600)):
    print(f"   {lab:<14s}: {m.sum():3d} pulsars; mean fraction right own {np.nanmean(r_[m, 0]):.3f}, certified {np.nanmean(r_[m, 1]):.3f}; 100 ns right {np.nanmean(r_[m, 2]):.3f}, certified {np.nanmean(r_[m, 3]):.3f}")
