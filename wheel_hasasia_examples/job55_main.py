# ================= JOB 55 Part 1: the curve with the full detectable set ===========================
# corrected machine (random pulsar-term phases), natural skies 100-299 (200 populations), census priors, 45 yr
import os, sys, csv, json, pickle
import numpy as np
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); sys.path.insert(0, ".")
from job53_lib import frac, classes, TW
OUT = {}; NL = (1, 2, 3, 5, 7, 12, 13, 20, 30, 60, 100, 300, "all")
new = pickle.load(open("job55_data/run_mainbg.pkl", "rb"))["rec"]; st = pickle.load(open("job55_data/run_statbg.pkl", "rb"))["info"]
old = pickle.load(open("job54_data/run_mainr.pkl", "rb"))["rec"]; o13 = pickle.load(open("job55_data/run_old13.pkl", "rb"))["rec"]
so = pickle.load(open("job53_data/run_stat_nat.pkl", "rb"))["info"]
assert [(r["sky"], r["psr"]) for r in new] == [(r["sky"], r["psr"]) for r in old] == [(r["sky"], r["psr"]) for r in o13]
for a, b in zip(old, o13): a.update({k: v for k, v in b.items() if "|13|" in k})
sky = np.array([r["sky"] for r in new]); cl = classes(new); one = np.ones(len(new), bool); nsky = len(np.unique(sky))
assert np.allclose([r["Kc"] for r in new], [r["Kc"] for r in old], equal_nan=True)
fr = lambda rec, k, m=None: frac(~np.array([r[k] for r in rec]), one if m is None else m, sky)
po = [float(np.mean(np.abs(np.array([r["Ltrue"] for r in new])[m]) <= TW)) for m in cl.values()]
print(f"{nsky} natural populations, {len(new)} pulsars; classes K>=60 {int(cl['K60'].sum())}, K>=600 {int(cl['K600'].sum())}; prior only {po[0]:.4f} / {po[1]:.4f} / {po[2]:.4f}")
# ---- 2. detectable binaries per sky ------------------------------------------------------------------
print("\n== binaries per sky detectable against the background")
DET = {}
for lab, S in (("old pool", so), ("enlarged pool", st)):
    for key, nm in (("arr_bg", "arr_bg >= 3"), ("arr_opt", "arr_bg_opt >= 3")):
        n = np.array([(d[key] >= 3).sum() for d in S]); hi = np.array([((d[key] >= 3) & (d["fc"] > 1.5e-8)).sum() for d in S])
        f = np.concatenate([d["fc"][d[key] >= 3] for d in S])*1e9
        print(f"   {lab:<13s} {nm:<15s}: mean {n.mean():.2f} per sky (10th-90th percentile {np.percentile(n, 10):.0f}-{np.percentile(n, 90):.0f}; min {n.min()}, max {n.max()}); above 15 nHz: {hi.mean():.2f} per sky ({hi.sum()/n.sum():.2f} of them); frequency 10/50/90% {np.percentile(f, [10, 50, 90]).round(1)} nHz")
        DET[(lab, key)] = (float(n.mean()), float(np.percentile(n, 10)), float(np.percentile(n, 90)), float(hi.mean()))
    print(f"   {lab:<13s} candidates per sky {np.mean([d['ncand'] for d in S]):.0f}")
OUT["det"] = {f"{k[0]}|{k[1]}": v for k, v in DET.items()}
# ---- 1, 3. the curve, both pools ---------------------------------------------------------------------
rows = []; print("\n== fraction right: all / K>=60 / K>=600 [95% interval, populations resampled] | right per sky of 79")
ncm = {"enlarged": float(np.mean([r["nC"] for r in new])), "old": float(np.mean([r["nC"] for r in old]))}
for pool, rec, dk in (("enlarged", new, "enlarged pool"), ("old", old, "old pool")):
    for arm, lab in (("ref", "reference"), ("A", "earth_terms_removed")):
        for tl, tlab in (("t1", "x1"), ("t10", "x10"), ("tinf", "zero")):
            for n in NL:
                k = f"w|{arm}|{n}|{tl}"
                if k not in rec[0]: continue
                a = [fr(rec, k, m) for m in cl.values()]
                rows.append([pool, lab, tlab, n if n != "all" else "every_candidate", f"{ncm[pool]:.0f}" if n == "all" else n] + [f"{v:.4f}" for t in a for v in t[:3]] + [f"{a[0][0]*79:.3f}"] + [f"{x:.4f}" for x in po] + [f"{DET[(dk, 'arr_bg')][0]:.3f}", f"{DET[(dk, 'arr_opt')][0]:.3f}"])
                OUT[f"{pool}|{arm}|{n}|{tl}"] = [list(t[:3]) for t in a]
                print(f"   {pool:<8s} {lab:<19s} {tlab:<4s} N={str(n):>3s}: {a[0][0]:.3f} [{a[0][1]:.3f}, {a[0][2]:.3f}] / {a[1][0]:.3f} [{a[1][1]:.3f}, {a[1][2]:.3f}] / {a[2][0]:.3f} [{a[2][1]:.3f}, {a[2][2]:.3f}] | {a[0][0]*79:.2f}")
with open("talk_data/curve_full_detectable.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["candidate_pool", "arm", "timing", "N_known", "N_known_number", "frac_all", "frac_all_lo95", "frac_all_hi95", "frac_K60", "frac_K60_lo95", "frac_K60_hi95", "frac_K600", "frac_K600_lo95", "frac_K600_hi95",
                                    "pulsars_right_per_sky_of_79", "prior_only_all", "prior_only_K60", "prior_only_K600", "detectable_per_sky_arr_bg_ge3", "detectable_per_sky_arr_bg_opt_ge3"]); w.writerows(rows)
print(f"wrote talk_data/curve_full_detectable.csv: {len(rows)} rows")
# known-set make-up
f12 = np.concatenate([d["fc"][np.argsort(d["arr_opt"])[::-1][:12]] for d in st])*1e9; f30 = np.concatenate([d["fc"][np.argsort(d["arr_opt"])[::-1][:30]] for d in st])*1e9
bu = np.concatenate([r["d_bun_on"] for r in new]); buo = np.concatenate([r["d_bun_on"] for r in old])
print(f"\n   enlarged pool: Earth frequency of the top 12 by arr_bg_opt 10/50/90% {np.percentile(f12, [10, 50, 90]).round(1)} nHz ({np.mean(f12 > 15)*12:.1f} of 12 above 15 nHz); top 30: {np.percentile(f30, [10, 50, 90]).round(1)} ({np.mean(f30 > 15)*30:.1f} of 30)")
print(f"   beta_unmod, N = 12 pairs, 10/50/90%: old pool {np.percentile(buo, [10, 50, 90]).round(4)}; enlarged {np.percentile(bu, [10, 50, 90]).round(4)}; K of the N = 12 known set (finest tooth) median: {np.median([r['Kfin|12'] for r in old]):.0f} -> {np.median([r['Kfin|12'] for r in new]):.0f}")
# ---- 4. certification --------------------------------------------------------------------------------
print("\n== certification (Job 52 Part 3 gate, unchanged: train even skies, held out odd)")
def smooth7(y): return np.array([y[max(i-3, 0):i+4].mean() for i in range(len(y))])
G = np.arange(0.5, 100.01, 0.5)
def gate(rec, v, n, lab):
    tr = sky % 2 == 0; nho = len(np.unique(sky[~tr])); m = np.array([r[f"m|{v}|{n}|t1"] for r in rec]); ok = ~np.array([r[f"w|{v}|{n}|t1"] for r in rec])
    o = np.argsort(-m[tr]); okt = ok[tr][o]; mt = m[tr][o]; ps = smooth7(np.array([okt[:max(int(round(g/100*len(okt))), 1)].mean() for g in G]))
    if not (ps >= 0.90).any(): print(f"   {lab}: no 0.90 catalogue (best smoothed train purity {ps.max():.3f}; ungated {ok[~tr].sum()/nho:.1f} right per sky)"); OUT["gate|"+lab] = dict(none=True, best=float(ps.max())); return
    gi = np.where(ps >= 0.90)[0][-1]; thr = mt[max(int(round(G[gi]/100*len(okt))), 1)-1]; sel = (~tr) & (m >= thr); pu = frac(ok, sel, sky)
    us = np.unique(sky[~tr]); c = np.array([sel[sky == s].sum() for s in us]); rg = np.random.default_rng(5); cb = [c[ii].mean() for ii in rg.integers(0, len(us), (1000, len(us)))]
    K = np.array([r["Kc"] for r in rec])
    print(f"   {lab}: {sel.sum()/nho:.2f} [{np.percentile(cb, 2.5):.2f}, {np.percentile(cb, 97.5):.2f}] pulsars per sky at purity {pu[0]:.3f} [{pu[1]:.3f}, {pu[2]:.3f}] (ungated {ok[~tr].sum()/nho:.1f} right per sky); of the catalogue K<3 {np.mean(K[sel] < 3):.2f}, K>=60 {np.mean(K[sel] >= 60):.2f}")
    OUT["gate|"+lab] = dict(per_sky=float(sel.sum()/nho), lo=float(np.percentile(cb, 2.5)), hi=float(np.percentile(cb, 97.5)), purity=list(pu[:3]))
for pool, rec in (("enlarged", new), ("old", old)):
    for v in ("ref", "A"):
        for n in (12, 13, 30, "all"): gate(rec, v, n, f"{pool} pool, {v}, N={n}")
# ---- 5. ladder, N = 30, enlarged pool -------------------------------------------------------------------
rows = []; print("\n== ladder, N = 30, enlarged pool")
def lrow(order, step, label, key):
    kb = np.array([r["Kc"] for r in new]); kk = np.array([r["Kco|30"] for r in new])
    a = fr(new, key); b = fr(new, key, kb >= 60); c = fr(new, key, kk >= 60)
    rows.append([30, order, step, label, "all 200", nsky, len(new)] + [f"{v:.3f}" for v in a[:3]] + [f"{a[0]*80:.2f}"] + [f"{v:.3f}" for v in b[:3]] + [b[3]] + [f"{v:.3f}" for v in c[:3]] + [c[3]])
    print(f"   {order:<14s} {step}: {a[0]:.3f} [{a[1]:.3f}, {a[2]:.3f}] | K>=60 {b[0]:.3f} | of 80: {a[0]*80:.1f} | {label}")
for order, s2, l2, l3 in (("sea_first", "q2", "add the sea", "add every other binary (no retardation anywhere)"), ("binaries_first", "q2s", "add every other binary (no sea, no retardation)", "add the sea")):
    lrow(order, "1", "known binaries + timing noise only (quiet sky, no retardation)", "w|q1|30|t1"); lrow(order, "2", l2, f"w|{s2}|30|t1"); lrow(order, "3", l3, "w|off|30|t1")
    lrow(order, "4", "add retardation (the reference)", "w|ref|30|t1"); lrow(order, "5", "step 4 with timing x10 better", "w|ref|30|t10"); lrow(order, "6", "step 4 with timing noise / 1e6", "w|ref|30|tinf")
with open("talk_data/ladder_N30.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["N_known", "order", "step", "what_is_added", "skies", "n_skies", "n_pulsars", "frac_all", "frac_all_lo95", "frac_all_hi95", "count_of_80_pulsars",
                 "frac_K60_booked_list", "frac_K60_booked_lo95", "frac_K60_booked_hi95", "n_pulsars_K60_booked", "frac_K60_known_set", "frac_K60_known_lo95", "frac_K60_known_hi95", "n_pulsars_K60_known"]); w.writerows(rows)
print("wrote talk_data/ladder_N30.csv")
json.dump(OUT, open("job55_data/main.json", "w"), indent=1)
