# ================= JOB 66: headline rows on the skies set by the NANOGrav 15-yr amplitude, beside the old skies =================
#   /home/mattm/miniforge3/envs/sculpt/bin/python job66_ngtable.py       (CPU; reads job66_data/parts_main_<T>/ (old skies, 3.07e-15) and job66_data/parts_ng_<T>/ (new skies))
# Full pulsar-term template, timing x1 (100 ns per 14 d), 135 real pulsars, antenna patterns on, 200 skies each.
# right = tallest posterior peak within 0.25 pc of the truth; [95%] = bootstrap over skies (2,000 resamples); certified = posterior probability outside the window <= p;
# share = median over every known binary of every pulsar of the share of its bins' power that is its own pulsar term (job61_common d_bun);
#         on the old skies it was stored only for the twelve loudest and the detectable set.
import os, sys, glob, pickle, json, subprocess
import numpy as np
WD = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples"); os.chdir(WD); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/" + __import__("os").environ.get("HSYMT_PAPER", "paper_v2") + "/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
SETS = ("det", 1, 3, 7, 12, 30, 100); LAB = {"det": "Detectable (SNR >= 3)"}; lab = lambda s: LAB.get(s, f"{s} loudest"); rg = np.random.default_rng(66)
AMP = {k: json.load(open(f"job66_data/amp_{k}{__import__("os").environ.get('JOB66_SFX', '')}.json")) for k in ("main", "ng15") if os.path.exists(f"job66_data/amp_{k}{__import__("os").environ.get('JOB66_SFX', '')}.json")}


def row(tag, T, s):
    fs = sorted(glob.glob(f"job66_data/parts_{tag}_{T}/joint_*.pkl")); R = []; C1 = []; C2 = []; RC1 = []; RC2 = []; NK = []; SH = []
    for fn in fs:
        rec, inf = pickle.load(open(fn, "rb")); n3 = inf[0]["n3"]; k = f"ref|{s}|t1"
        if "w|"+k not in rec[0]: continue
        w = np.array([bool(r["w|"+k]) for r in rec]); po = np.array([float(r["po|"+k]) for r in rec])
        R.append((~w).mean()); C1.append((po <= 0.1).sum()); C2.append((po <= 0.01).sum()); RC1.append((~w[po <= 0.1]).sum()); RC2.append((~w[po <= 0.01]).sum()); NK.append(n3 if s == "det" else s)
        sfx = "@det" if s == "det" else f"@{s}"
        for r in rec:
            if "d_bun"+sfx in r: SH.append(np.asarray(r["d_bun"+sfx], float))
    if not R: return None
    R = np.array(R); C1 = np.array(C1, float); C2 = np.array(C2, float); RC1 = np.array(RC1, float); RC2 = np.array(RC2, float); ns = len(R); bi = rg.integers(0, ns, (2000, ns)); lo, hi = np.percentile(R[bi].mean(1), [2.5, 97.5])
    return dict(ns=ns, known=float(np.mean(NK)), right=float(R.mean()), lo=float(lo), hi=float(hi), c1=float(C1.mean()), c2=float(C2.mean()), rc1=float(RC1.sum()/max(C1.sum(), 1)), rc2=float(RC2.sum()/max(C2.sum(), 1)), share=float(np.median(np.concatenate(SH))) if SH else np.nan)


rows = [(T, s, tag, row(tag, T, s)) for T in (45, 20) for s in SETS for tag in ("main", "ng")]; rows = [r for r in rows if r[3] is not None]
NM = {"main": "old skies (gsmf_phi0_log10 = -2.0)", "ng": "new skies (NANOGrav 15-yr amplitude)"}; f4 = lambda x: "" if not np.isfinite(x) else f"{x:.4f}"
with open(PF+"table1_headline_ng15_amplitude.csv", "w") as f:
    f.write("# Job 66: headline rows with the full pulsar-term template on 200 skies whose galaxy mass function normalisation is set by the NANOGrav 15-yr amplitude, beside the old 200 skies\n")
    f.write(f"# standard holodeck model (PS_Classic_Phenom_Uniform, holodeck 1.5.2), 135 real pulsars, 100 ns per 14 d, antenna patterns on, known sets ranked by common-background SNR.  Made by job66_ngtable.py from job66_run.py (JOB61_VAR=ng; skies job66_holo_gen.py).  HEAD {HEAD}\n")
    f.write("# amplitude at 1/yr (median over skies of the gamma = 13/3 fit, job66_amp.py): " + "; ".join(f"{NM[{'main': 'main', 'ng15': 'ng'}[k]]}: {v['A_median']:.3e} (16-84% {v['A_p16']:.2e}-{v['A_p84']:.2e}, {v['n_real']} skies)" for k, v in AMP.items()) + "\n")
    f.write("# right = share of pulsars with the tallest posterior peak within 0.25 pc of the truth, 95% interval by bootstrap over skies; certified per sky = pulsars (of 135) with posterior probability outside the window <= p; share = median share of a known binary's bins held by its own pulsar term (old skies: stored for twelve and detectable only)\n")
    f.write("span_yr,known_set,skies,n_skies,binaries_known_per_sky,right,right_lo95,right_hi95,certified_per_sky_p0.1,certified_per_sky_p0.01,right_among_certified_p0.1,right_among_certified_p0.01,median_share_known_pulsar_term\n")
    for T, s, tag, r in rows: f.write(f"{T},{s},{NM[tag]},{r['ns']},{r['known']:.2f},{r['right']:.4f},{r['lo']:.4f},{r['hi']:.4f},{r['c1']:.3f},{r['c2']:.3f},{f4(r['rc1'])},{f4(r['rc2'])},{f4(r['share'])}\n")
for T in (20, 45):
    print(f"\n**{T} yr, timing x1** (old skies -> new skies)\n\n| Known set | Binaries known per sky | Fraction right [95%], old | Fraction right [95%], new | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |\n|---|---|---|---|---|---|---|---|")
    for s in SETS:
        d = {tag: r for (T_, s_, tag, r) in rows if T_ == T and s_ == s}
        if "ng" not in d or "main" not in d: continue
        a, b = d["main"], d["ng"]; sh = lambda r: "n/a" if not np.isfinite(r["share"]) else f"{r['share']:.3f}"
        print(f"| {lab(s)} | {a['known']:.2f} -> {b['known']:.2f} | {a['right']:.3f} [{a['lo']:.3f}, {a['hi']:.3f}] | {b['right']:.3f} [{b['lo']:.3f}, {b['hi']:.3f}] | {a['c1']:.2f} -> {b['c1']:.2f} | {a['c2']:.2f} -> {b['c2']:.2f} | {a['rc1']:.3f} -> {b['rc1']:.3f} | {sh(a)} -> {sh(b)} |")
