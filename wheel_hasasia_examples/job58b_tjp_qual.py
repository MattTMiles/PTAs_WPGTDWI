"""JOB 58b Part D ordering (iii): how many pulsars have sigma_d < lambda / (1 - cos xi), over source positions.
CPU, numpy only.  20000 isotropic source positions (rng 58700) + the 8 run sources (rng 58500, as job58b_tjp_run.sources)."""
import csv, json, numpy as np
CSV = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/ipta_array.csv")
LAM = 299792458.0 / 1e-8 / 3.0856775814913673e16
R = list(csv.DictReader(open(CSV)))
ra = np.radians([float(r["ra_deg"]) for r in R]); dec = np.radians([float(r["dec_deg"]) for r in R])
p = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], 1)
sd = np.array([float(r["sigma_d_pc"]) for r in R]); name = np.array([r["psr"] for r in R])
def vec(th, ph): return np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1)
rng = np.random.default_rng(58700); n = vec(np.arccos(rng.uniform(-1, 1, 20000)), rng.uniform(0, 2 * np.pi, 20000))
Q = sd[None, :] < LAM / np.clip(1 - n @ p.T, 1e-12, None)
cnt = Q.sum(1)
print(f"lambda = {LAM:.4f} pc; sigma_d sorted (pc):", np.sort(sd)[:6].round(2))
print("count distribution over 20000 isotropic source positions:")
for k in range(cnt.max() + 1): print(f"  N_qual = {k}: {np.mean(cnt == k):.4f}")
print("median", np.median(cnt), "mean", cnt.mean().round(3), "max", cnt.max())
fr = Q.mean(0); o = np.argsort(-fr)[:8]
print("fraction of sky over which each pulsar qualifies:")
for j in o: print(f"  {name[j]} sigma_d {sd[j]:.2f} pc: {fr[j]:.4f}  (needs xi < {np.degrees(np.arccos(np.clip(1 - LAM / sd[j], -1, 1))):.1f} deg)")
rng = np.random.default_rng(58500); th = np.arccos(rng.uniform(-1, 1, 8)); ph = rng.uniform(0, 2 * np.pi, 8)
n8 = vec(th, ph); Q8 = sd[None, :] < LAM / np.clip(1 - n8 @ p.T, 1e-12, None)
for i in range(8): print(f"run source {i}: RA {np.degrees(ph[i]):.1f} Dec {90-np.degrees(th[i]):.1f} deg: N_qual {Q8[i].sum()}:", list(name[Q8[i]]))
json.dump(dict(lam_pc=LAM, hist={int(k): float(np.mean(cnt == k)) for k in range(cnt.max() + 1)}, frac_psr={name[j]: float(fr[j]) for j in o}),
          open("job58b_data/tjp_qual_counts.json", "w"), indent=1)
