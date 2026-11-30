# assembles JOB58b.md from job58b_data/partA_200.json, partC.json and the Part D / E drafts
import json, numpy as np
A2 = json.load(open("job58b_data/partA_200.json")); A1 = json.load(open("job58b_data/partA.json")); C = json.load(open("job58b_data/partC.json"))
f = lambda O, k: "{:.3f} [{:.3f}, {:.3f}]".format(*O[k]) if k in O else "—"
n135 = lambda O, k: "{:.1f}".format(O[k][0]*135) if k in O else "—"
def gate(O, nz, T, n, t):
    g = O.get(f"gate|{nz}|{T}|{n}|{t}")
    return "none reaches 90% | — | —" if not g else "{:.1f} | {:.2f} [{:.2f}, {:.2f}] | {}".format(g["per_sky"], *g["purity"], " / ".join(f"{x:.2f}" for x in g["K"]))
L = []; W = L.append
W("# Job 58b — the real array: 135 pulsars with checked distances\n")
W("Written 2026-11-26. Repository `HSYMT`, branch `MM_playground`, HEAD `31d823b`; everything staged, nothing committed. Holodeck skies and the corrected machine as Job 57 left them. Part A in full (first pass, 100 skies, and the table by pulsar): `JOB58b_partA.md`.\n")
W("## Five lines\n")
W(f"1. **Headline, 200 skies, twelve binaries known, 45 years:** {A2['own|45|12|t1'][0]*100:.1f}% of the 135 pulsars come out right with each pulsar's own noise, {A2['flat|45|12|t1'][0]*100:.1f}% with 100 ns for all. At 20 years {A2['own|20|12|t1'][0]*100:.1f}% and {A2['flat|20|12|t1'][0]*100:.1f}%; at 15 years {A2['own|15|12|t1'][0]*100:.1f}% and {A2['flat|15|12|t1'][0]*100:.1f}%.")
W(f"2. **A larger array does not help a given known set.** With twelve known the fraction right is {min(C[f'own|{n}|12']['frac'][0] for n in (60,120,240,480)):.3f}–{max(C[f'own|{n}|12']['frac'][0] for n in (60,120,240,480)):.3f} (own noise) and {min(C[f'flat|{n}|12']['frac'][0] for n in (60,120,240,480)):.3f}–{max(C[f'flat|{n}|12']['frac'][0] for n in (60,120,240,480)):.3f} (100 ns) from 60 to 480 pulsars. It helps only by making more binaries detectable.")
W(f"3. **The detectable count has been too generous.** Treating the background's Earth term as one wave field common to all pulsars, a 480-pulsar array at 100 ns detects {C['flat|480|det']['counts']['com']:.1f} binaries per sky, not {C['flat|480|det']['counts']['ind']:.1f}. It still grows faster than the square root of array size (index {C['flat|slope|com']:.2f}; own noise {C['own|slope|com']:.2f}).")
W("4. **Localisation with a few known distances (Part D):** on the real array the two best-timed pulsars' distances cut the sky area tenfold, because five pulsars hold 65–83% of the pulsar-term signal. The twelve nearest, or the 1–6 whose distances are good enough today, give a factor 2–8.")
W("5. **Fisher localisation (Part E):** at today's distances Fisher says 0.2 deg²; the likelihood says 100 deg². They agree only once 40–76 of the 135 pulsars are phased (distance errors 600–1,000 times smaller than today). An average sky moves the Fisher curve by less than a factor 2 in distance error at 10 nHz.\n")
W("## Where the prompt and the code disagree\n")
W("- **Part A:** see `JOB58b_partA.md` (no per-pulsar noise in the machine before this job; the table's rms is per sub-banded arrival time; no antenna pattern in the machine; no par directory covers the 135).")
W("- **Part C, \"the Job 51 definition\"** of detectable treats all gravitational-wave power from other binaries as independent in each pulsar. That is not right for its Earth-term half (below). Every \"detectable set\" in Jobs 51–57 and in Part A uses it.")
W("- **Part C, I4:** the count of detectable binaries grows faster than the square root of array size under both treatments.")
W("- **Part D:** Job 58a's Change 2 put pulsars at 300 pc (309 wavelengths), not \"a few to 160 wavelengths\". I5b is wrong for best-timed-first.")
W("- **Part D:** the rule \"known set's pulsar-term SNR² of 13–26\" from Job 58a is not sufficient on the real array; the signal must also be spread over several pulsars.")
W("- **Part E:** the fall of the Fisher area starts at 100 times today's distance errors, not at 1, so the grid 1 to 10⁻⁴ misses its start; the slope is 1.4, not 2.")
W("- **Part E:** Fisher too small by 2 × 10² to 7 × 10⁴ here; 10⁶ was not reached.\n")
W("## Part A — the paper's array (second pass, 200 skies)\n")
W("Skies 100–299; 135 pulsars per sky; fraction with the recovered distance within 0.25 pc, [95% interval over skies]. `job58b_partA.py` with `JOB58B_SKIES=100,300`; CSVs `PAPER_figures/job58b_A3_*_200.csv`, `job58b_A4_by_pulsar_200.csv`. Noise each pulsar gets, the machine option and its test: `JOB58b_partA.md`.\n")
W("| Span | Timing | Known | Own noise | of 135 | 100 ns for all | of 135 |\n|---|---|---|---|---|---|---|")
for T, t, tl in ((45, "t1", "×1"), (45, "t10", "×10"), (20, "t1", "×1"), (15, "t1", "×1")):
    for n, nl in ((12, "12 binaries"), ("det", "detectable set (strict)"), ("detopt", "detectable set (optimal)"), ("all", "every candidate")):
        W(f"| {T} yr | {tl} | {nl} | {f(A2, f'own|{T}|{n}|{t}')} | {n135(A2, f'own|{T}|{n}|{t}')} | {f(A2, f'flat|{T}|{n}|{t}')} | {n135(A2, f'flat|{T}|{n}|{t}')} |")
W("")
W("First pass (100 skies) for comparison, twelve known, 45 yr: own noise " + f(A1, "own|45|12|t1") + ", 100 ns " + f(A1, "flat|45|12|t1") + ".\n")
W("| | Own noise 45 / 20 / 15 yr | 100 ns 45 / 20 / 15 yr |\n|---|---|---|")
W("| Detectable binaries per sky, strict (median) | " + " | ".join(" / ".join("{:.0f}".format(A2[f"{nz}|{T}|ndet"][0]) for T in (45, 20, 15)) for nz in ("own", "flat")) + " |")
W("| Detectable, optimal (median) | " + " | ".join(" / ".join("{:.0f}".format(A2[f"{nz}|{T}|ndet"][1]) for T in (45, 20, 15)) for nz in ("own", "flat")) + " |")
W("| 12 known, Earth terms removed | " + " | ".join(" / ".join("{:.3f}".format(A2[f"{nz}|{T}|12|A"][0]) for T in (45, 20, 15)) for nz in ("own", "flat")) + " |")
W("| 12 known, retardation off | " + " | ".join(" / ".join("{:.3f}".format(A2[f"{nz}|{T}|12|off"][0]) for T in (45, 20, 15)) for nz in ("own", "flat")) + " |\n")
W("**The 90%-pure catalogue** (threshold from the 100 even skies, tested on the 100 odd skies). Make-up = fractions with K < 3 / 3–10 / 10–60 / > 60, K from the known set's coarsest tooth.\n")
W("| Noise | Span | Timing | Known | Certified per sky | Purity, held out | Make-up by K |\n|---|---|---|---|---|---|---|")
for nz, nl in (("own", "own"), ("flat", "100 ns")):
    for T, t, tl in ((45, "t1", "×1"), (45, "t10", "×10"), (20, "t1", "×1"), (15, "t1", "×1")):
        for n, nn in ((12, "12 binaries"), ("det", "detectable (strict)"), ("all", "every candidate")):
            W(f"| {nl} | {T} yr | {tl} | {nn} | {gate(A2, nz, T, n, t)} |")
W("")
W("**Running tally out of 135, twelve known:**\n")
W("| Step | Own noise | 100 ns for all |\n|---|---|---|")
to, tf = A2["tally|own|background_first"], A2["tally|flat|background_first"]
for k, lab in enumerate(["1. Known binaries and timing noise only", "2. Add the faint background", "3. Add every other binary", "4. Add the pulsar term's time delay (the reference)", "5. Timing ×10", "6. Perfect timing", "7. 20-year span (timing ×1)", "8. 15-year span (timing ×1)"]):
    W(f"| {lab} | {to[k]} | {tf[k]} |")
W("")
rows = A2["A4"]
W("**By pulsar (200 skies), the ten tightest priors.** Full table of 135: `PAPER_figures/job58b_A4_by_pulsar_200.csv`; the 100-sky version is printed in `JOB58b_partA.md`.\n")
W("| Pulsar | σ_d [pc] | K (10 nHz, 90°) | Noise per 14 d [ns] | Right, own noise | Certified, own noise | Right, 100 ns | Certified, 100 ns |\n|---|---|---|---|---|---|---|---|")
for r in rows[:10]: W(f"| {r[0].replace('-', '−')} | {r[2]} | {float(r[4]):.1f} | {r[5]} | {r[7]} | {r[8]} | {r[9]} | {r[10]} |")
W("")
W("## Part C — does a larger array help?\n")
W("The 135 rows resampled with replacement (position, distance, σ_d and noise together) to 60, 120, 240, 480 pulsars; a fresh resample per sky; 40 holodeck skies (100–139); 45 years; timing ×1. Runs `job58b_run.py C45` with `JOB58B_NPSR`; analysis `job58b_partC.py` → `job58b_logs/partC.log`, `PAPER_figures/job58b_C_array_size.{png,csv}`, `job58b_C_detectable_vs_size.csv`.\n")
W("### C.1 and C.3 — fraction right, number right, and how many of those have K < 3\n")
W("K < 3 columns: by the known set's coarsest tooth / by the pulsar's own K at 10 nHz and 90°.\n")
W("| Noise | Pulsars | 12 known: fraction right | number right | of those, K < 3 | Detectable set (strict): size (median) | fraction right | number right | of those, K < 3 |\n|---|---|---|---|---|---|---|---|---|")
rc = {}
import csv
for r in csv.DictReader(open((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/job58b_C_array_size.csv"))): rc[(r["noise"], int(r["n_pulsars"]), r["known_set"])] = r
for nz, nl in (("own", "own"), ("flat", "100 ns")):
    for n in (60, 120, 240, 480):
        a = C[f"{nz}|{n}|12"]; d = C[f"{nz}|{n}|det"]
        W(f"| {nl} | {n} | {a['frac'][0]:.3f} [{a['frac'][1]:.3f}, {a['frac'][2]:.3f}] | {a['right']:.1f} | {a['k3']:.2f} / {a['k3_10']:.2f} | {rc[(nz, n, 'det')]['median_detectable_strict']} | {d['frac'][0]:.3f} [{d['frac'][1]:.3f}, {d['frac'][2]:.3f}] | {d['right']:.1f} | {d['k3']:.2f} / {d['k3_10']:.2f} |")
W("")
W("- Twelve known: the fraction right does not move with array size (spread 0.007 with own noise, 0.005 at 100 ns). The number right grows in proportion to the array.")
W("- Detectable set known: the fraction right grows, because a larger array detects more binaries (\"strict\" here is the independent-background count; see C.2).")
W("- Of the pulsars that come out right with twelve known, 30% (own noise) and 16–20% (100 ns) have K < 3 by the known-set definition; 9% and 5–6% by their own K at 10 nHz. Array size does not change this.\n")
W("### C.2 — detectable binaries per sky, two treatments of the background\n")
W("Mean over 40 skies of the number of candidates whose Earth term has array signal-to-noise ratio ≥ 3.\n")
W("| Noise | Pulsars | Worth this many 100-ns pulsars | Independent in each pulsar (Job 51) | Same, with real antenna patterns | Earth-term background common to all pulsars |\n|---|---|---|---|---|---|")
for nz, nl in (("own", "own"), ("flat", "100 ns")):
    for n in (60, 120, 240, 480):
        c = C[f"{nz}|{n}|det"]["counts"]; W(f"| {nl} | {n} | {c['neff']:.0f} | {c['ind']:.1f} | {c['ind_pat']:.1f} | {c['com']:.1f} |")
W("")
W(f"Growth with array size, 60 to 480 pulsars (power-law index; square root = 0.50): independent {C['own|slope|ind']:.2f} (own noise), {C['flat|slope|ind']:.2f} (100 ns); common {C['own|slope|com']:.2f}, {C['flat|slope|com']:.2f}.\n")
W("**How \"common\" is computed** (`job58b_partC.py`, function `detect`). For each candidate, SNR² = Σ over the two polarisations of sᵀ C⁻¹ s. C has, on the diagonal, each pulsar's timing noise plus the pulsar-term power of all other binaries at that frequency (independent between pulsars); and, between every pair of pulsars, the Earth-term power of all other binaries and of the faint background times the Hellings–Downs correlation for their separation (1 on the diagonal). s is the candidate's real antenna response in each pulsar for its sky position, normalised so that its sky average equals the machine's factor 0.2. With the off-diagonal terms set to zero it returns the independent count (third numeric column: within 3% of the machine's own).\n")
W("**Which is right, and why.** The common treatment. The Earth term of every other binary is the same wave arriving at every pulsar; two pulsars see it with a known correlation, so adding pulsars does not average it away as it does timing noise. Only the differences between the candidate's response pattern across the array and the background's correlation pattern let the array tell them apart, and that improves with array size more slowly. The independent treatment is right only for the pulsar-term half. The common treatment here is still approximate: it uses the sky-averaged background per frequency, treats it as Gaussian and isotropic, and resampled arrays contain duplicated positions.\n")
W("**Consequence for the detectable set elsewhere.** On the 135-pulsar array (between the 120 and 240 rows) the common count is about 1.7 per sky with own noise and 3.6 at 100 ns, against 5 and 10 by the independent definition used for every \"detectable set\" row in Part A and in Job 57. With three binaries known the fraction right is 0.026 (own noise) and 0.031 (100 ns) (Part A curve). The \"twelve binaries known\" rows do not depend on this.\n")
W("### C.4 — one sentence for the paper\n")
W("> A larger array does not make a known binary more useful for measuring a pulsar's distance — with twelve binaries known the fraction of pulsars recovered is the same from 60 to 480 pulsars — it only raises the number of binaries that can be detected, and that number grows more slowly once the background is treated as the common signal it is.\n")
W(open("job58b_data/PARTD_DRAFT.md").read().rstrip()+"\n")
W(open("job58b_data/PARTE_DRAFT.md").read().rstrip()+"\n")
W("## Verdicts\n")
W("| | Expectation | Result | Verdict |\n|---|---|---|---|")
W("| I1 | Three pulsars at or below 3 pc unless a par file adds one; median above 100 pc | Three; none added; median 232 pc | **Holds** |")
g1, g2 = A2["gate|own|45|12|t1"], A2["gate|flat|45|12|t1"]
W(f"| I2 | Twelve known, 45 yr: 5–20% right; certified set almost entirely K < 3 | {A2['own|45|12|t1'][0]*100:.1f}% (own noise), {A2['flat|45|12|t1'][0]*100:.1f}% (100 ns), 200 skies. Certified with K < 3: {g1['K'][0]*100:.0f}% (own), {g2['K'][0]*100:.0f}% (100 ns) | **First half holds; second half holds with own noise only** |")
W(f"| I4 | Fraction right does not change with array size (within 0.02); detectable binaries grow slower than √N with a common background | Twelve known: spread 0.007 (own), 0.005 (100 ns). Common-background index {C['own|slope|com']:.2f} (own), {C['flat|slope|com']:.2f} (100 ns) | **First half holds; second half wrong** (slower than the independent count, faster than √N) |")
W("| I5b | A few known distances still not enough at Change 4 for orderings (i) and (ii) | (i) best-timed first: area ÷10 at 2 pulsars (SNR 10), 1 (SNR 20); ÷1000 at 25 and 4. (ii) nearest first: ÷10 at 60 and 16 | **Wrong for (i), holds for (ii)** |")
W("| I6 | With the sky in, the Fisher fall is delayed by less than ×10 in σ_L; the likelihood does not follow Fisher until most of the array is phased | Delay ×1.4–1.8 at 10 nHz (median; worst source ×4), up to ×11–20 for the worst sources at 5 nHz. Likelihood within ×2 of Fisher for 0 of 8 sources below 28 pulsars phased; all 8 only at 55–76 (sky in) | **Holds** (fails for the worst source positions at 5 nHz) |\n")
W("## Time each part took\n")
W("Part A: A1 about 1 h; A2 25 min; first pass 29 min on the GPU; second pass 59 min wall (sharing the GPU with Part D). Part C: 47 min on the GPU (8 runs of 40 skies), analysis 4 min. Part D: 86 min wall, 46 of them waiting for the GPU. Part E: 30 min, CPU only.\n")
W("## Limits\n")
W("- Own noise is white, averaged from the par files' rms; 47 pulsars carry the median; no red noise.")
W("- The machine has no antenna pattern in the distance fit; the common-background detectable count (C.2) does use real patterns.")
W("- The joint fits for \"detectable set\" use the independent-background count throughout; rerunning with the common count would lower those rows.")
W("- Parts D and E: one frequency (10 nHz) for the likelihood work, 8 source positions, noise-free expected likelihood, other source parameters at truth; island counts above 10⁴ are lower bounds.")
W("- The MPTA par-file parallax errors were used as written (16 of 83 files have reduced χ² above 2).\n")
W("## Files\n")
W("Reports: `JOB58b.md`, `JOB58b_partA.md`, `JOB58b_STATUS.md`. Code: `job50_common.py` (`array=` option), `job58b_common.py`, `job58b_run.py`, `job58b_test.py`, `job58b_partA.py`, `job58b_partC.py`, `job58b_report.py`, `job58b_array.py`, `job58b_tjp_*.py`, `job58b_taylor_*.py`. Data: `job58b_data/` (per-sky parts, `partA.json`, `partA_200.json`, `partC.json`, drafts). Figures and CSVs in `PAPER_figures/`: `ipta_array.csv`, `job58b_A3_*`, `job58b_A4_*`, `job58b_C_*`, `job58b_D_area_vs_ndist.*`, `job58b_E_fisher_area.*`.")
open("JOB58b.md", "w").write("\n".join(L)+"\n"); print(len(L))
