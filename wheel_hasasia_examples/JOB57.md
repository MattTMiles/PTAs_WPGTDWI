# JOB 57 — The paper run, on holodeck skies

HEAD: `31d823b` (branch `MM_playground`); Jobs 55–58 files uncommitted (staged). Written 2026-11-25.

**Configuration everywhere unless stated:** holodeck skies (15-year "Phenom + Uniform" model at the Job 56 parameter values, unrescaled, continuous-wave upper-limit cut applied), 200 skies (realisations 0–199 as skies 100–299), 79 pulsars per sky, census priors, corrected machine (every source's pulsar term with its own random phase), candidate pool enlarged (`cand_bg=300`), faint background scaled correctly with span (Part 0), no sky skipped, joint fit, retardation on, timing ×1, 45 years. "Right" = recovered distance within 0.25 pc of the truth. Intervals are 95%, from resampling skies.

**Time each part took** (wall): Part 0: 25 min. Holodeck realisations: 20 min (160 new + 40 heavy + 80 variants). Main runs: 45 yr 2 h 15 min on 20 CPU cores; 15 yr 1 h 20 min on CPU; 30 and 20 yr 35 min together once the joint fit moved to the GPU. Part 5 variants: about 2 h wall (ranking on 20 CPU cores, about 4 min per 40 skies per pass when the machine was free; joint fits on the GPU at 8–15 s per sky). Addendum: trials 25 min, runs 1 h 40 min on 4 CPU cores. Part 6: 12 min. Analysis: 6 min.

## Five-line summary

1. **Headline.** With the twelve loudest binaries known exactly, **12.0% [11.2, 12.7] of pulsars get the right distance at 45 years** (9.5 of 79; prior alone 0.6%). With the detectable set known (median 10 binaries per sky): **10.0% [9.2, 10.9]**. At 15 years: 3.4% and 1.5%.
2. **Can they be trusted?** With real priors, about 1.5 pulsars per sky can be certified at 90% purity with twelve binaries known (1.2 with the detectable set), and 59% of those were nearly decided by their prior (K < 3).
3. **The mechanism holds on these skies.** A known pulsar term holds a median 16% of its bin (5% to 42%); the phase error follows the exact relation in 8 of 8 bins; the per-bin model fed the real shares reproduces every sky result within 0.011.
4. **Tally of 80 pulsars, twelve binaries known:** quiet sky 78 → add the faint background 68 → add the other binaries 16 → add the pulsar term's time delay **10** → timing ×10 12 → 30 years 5.5 → 20 years 3.4 → 15 years 2.7.
5. **Better timing now helps, a little** (12.0% → 15.1% at ×10, nothing more beyond), and removing unknown Earth terms perfectly would double everything (22.7%). The heavy-binary case (addendum) gives 21.6%.

## Where the prompt and the code disagree

- **The faint background was mis-scaled with span in every job since 43.** It is a bug (Part 0); fixed behind a switch and the fixed version is used here. Effect at 45 years: N = 12 from 0.120 to 0.111 on the same 40 skies.
- **Z2 is wrong: timing matters on holodeck skies.** These skies are quiet enough that the known binaries above 15 nHz are limited by timing noise in their own bins.
- **Z3 is partly wrong:** a little can be certified beyond K < 3 (0.6 pulsars per sky at N = 12).
- **"The detectable set" needs a definition.** Two are used throughout: strict (every other gravitational-wave contribution counted as noise in each pulsar, `arr_bg` ≥ 3: median 10 per sky) and optimal (only what combining pulsars cannot remove, `arr_bg_opt` ≥ 3: median 18). "The detectable set" without qualification means strict. Its members are the top-ranked binaries by `arr_bg_opt`, as many as pass the strict test on that sky.
- **Prior classes use K from the coarsest tooth of the twelve top-ranked binaries**, which is defined on every sky and at every span. (Jobs 52–55 used the booked list, which does not exist on some skies at short spans.)
- **Holodeck at these parameters is not at the 15-year amplitude:** 3.07 × 10⁻¹⁵, a factor 1.2 to 1.3 above the γ = 13/3 line at 2–6 nHz (Part 0). Job 56 quoted 0.90 as a median over bins from 2 to 30 nHz; both are right, the spectrum is steeper than −2/3 above 10 nHz.
- **The free-spectrum file on disk stores the logarithm of the density**, which is why Job 56's conversion failed. Decoded now (Part 0).
- **Part 5.1: no 15-year astrophysical posterior chains are on disk**, so the fallback (strain × 0.7 and × 1.4) was run.
- **Addendum:** a heavy case at the 15-year amplitude stops near 7 × 10⁹ M☉ for the twelve loudest, not 8 × 10⁹; and the six binaries with the largest share of their bin are not the heavy ones (they are light binaries above 15 nHz alone in their bins). Details in the addendum.
- **Three holodeck generation batches died silently** (probably memory); found by counting files, regenerated before any run used them.

## Method and provenance

| Item | Where (all uncommitted, 2026-11-25) |
|---|---|
| Realisations | `job57_holo_gen.py` (Job 56's script with an output directory and scale arguments), holodeck 1.5.2, `PS_Classic_Phenom_Uniform`, parameters `gsmf_phi0_log10 = −2.0`, `gsmf_mchar0_log10 = 11.4`, `mmb_mamp_log10 = 8.60`, `mmb_scatter_dex = 0.30`, `hard_time = 3.0` Gyr, `hard_gamma_inner = −1.0`, everything else at the class defaults; `sam.gwb(edges, hard, realize, loudest=1000, params=True)`; 45-year bins from 0.70 to 100 nHz; nothing rescaled |
| Machine | `job50_common.collect50(sky="holodeck", cand_bg=300, noskip=True, sea_scale="fixed")`; fit `job54_common.Joint54(randph=True)` |
| Runs | `job57_run.py` (configurations `T45`, `T30`, `T20`, `T15`; variants via `JOB57_VAR`); joint fits for 30 and 20 years and the variants by `gpuport_run.py` in mode `gpu2` (GPU; flags identical to the CPU on every sky compared: 0 of 122,000 differ) |
| Analysis | `job57_analysis.py` → `job57_logs/analysis.log`, `job57_data/analysis.json`; figures and CSVs in `PAPER_figures/job57_*` |

---

## Part 0 — Two checks

### 0.1 The faint background

**Where.** `job50_common.py` (before this job): `bsea = lambda f: sea[np.clip(np.digitize(f, be)-1, 0, len(bc)-1)]*(T_OBS/Ts)`, inherited from `job43c_rebooking.py:503`: `res=(c.sum()-P0[k]*(T/T_OBS)+sea[b]*(T_OBS/T))*rate`.

**Why it is a bug.** `sea[b]` is the summed h² f T_OBS of the faint sources in one 30-year bin: the same units as a discrete source's power. A bin of the fit at span T is T_OBS/T as wide, so it holds T_OBS/T times as many faint sources, each carrying T/T_OBS times the power: the product is 1. The code multiplied by T_OBS/T instead: the faint background was too weak by 1.5 at 45 years and too strong by 2 at 15 years.

**Test** (`job57_part0_sea.py`): the same population split two ways (18,468 sources drawn one by one, or only the 767 loudest with the rest in the faint background). The total power per bin must not depend on where the split is put.

| Span | Total power, coarse split ÷ fine split (mean over bins 2–10 nHz): old scaling | Correct scaling |
|---|---|---|
| 15 yr | 1.28 | 1.07 |
| 45 yr | 0.90 | 1.005 |
| 90 yr | 0.78 | 1.03 |

**Fix.** `collect50(sea_scale="fixed")`; the default stays "legacy" so earlier jobs reproduce. The booked-list routine `inv_rate` keeps the old factor (it only sets which binaries are "booked", not used here).

**Effect, same 40 holodeck skies, 45 years** (Job 56's run against this job's):

| | Old scaling | Fixed |
|---|---|---|
| N = 12 | 0.120 | 0.111 |
| N = 30 | 0.274 | 0.252 |
| Earth terms removed, N = 12 | 0.235 | 0.228 |
| known binaries + faint background only | 0.889 | 0.850 |
| median share of a known pulsar term | 0.173 | 0.169 |

### 0.2 Loudness (200 holodeck skies; `job57_part0_loud.py`)

Fitted amplitude at 1/yr (`fit_A`, 2–10 nHz, slope −2/3): **3.07 × 10⁻¹⁵** (16–84%: 2.85–3.28). 141,000 discrete sources per sky; the upper-limit cut removes 0.44 per sky (at most 4).

| Frequency (nHz) | Holodeck h_c, median [16–84%] | 15-yr power law (2.4 × 10⁻¹⁵, γ = 13/3) | Ratio | 15-yr free spectrum, nearest bin: median [16–84%] |
|---|---|---|---|---|
| 1.8 | 2.05 × 10⁻¹⁴ [1.97, 2.18] | 1.65 × 10⁻¹⁴ | 1.24 | 2.0 nHz: 6.6 × 10⁻¹⁵ [4.3, 9.7] |
| 3.9 | 1.23 × 10⁻¹⁴ [1.12, 1.42] | 9.74 × 10⁻¹⁵ | 1.26 | 4.0 nHz: 9.3 × 10⁻¹⁵ [7.3, 11.7] |
| 6.0 | 8.83 × 10⁻¹⁵ [7.84, 10.8] | 7.29 × 10⁻¹⁵ | 1.21 | 5.9 nHz: 7.9 × 10⁻¹⁵ [5.9, 10.3] |
| 10.2 | 5.46 × 10⁻¹⁵ [4.51, 7.36] | 5.11 × 10⁻¹⁵ | 1.07 | 9.9 nHz: 7.6 × 10⁻¹⁵ [2.8, 12.2] (borderline detection) |
| 20.1 | 2.73 × 10⁻¹⁵ [2.08, 4.21] | 3.25 × 10⁻¹⁵ | 0.84 | upper limit only |

- **Which reference.** The free-spectrum posteriors on disk were used (`data_ng15_freespec/hd`; `job57_hk_ng15_freespec.py`). The stored array is the natural logarithm of the density. Bins 2 to 4 sit on the 2.4 × 10⁻¹⁵ line (ratios 0.97, 1.07, 0.92); bin 1 is a factor 2.3 below it.
- 2.4 × 10⁻¹⁵ at γ = 13/3 is found in the repository only in two files marked "[VERIFY]"; a fit of the γ = 13/3 power law to the stored free spectrum gives 2.3 × 10⁻¹⁵ (90%: 1.8–2.9), and 6.3 × 10⁻¹⁵ with γ free (3.24). So the notebook's 6.4 × 10⁻¹⁵ is the free-γ value.
- Holodeck skies here are 1.2 to 1.3 times the γ = 13/3 line in strain at 2–6 nHz, inside the free-spectrum intervals at 4 and 6 nHz and above the interval at 2 nHz.

---

## Part 1 — The curve

**The detectable set per sky:** strict: median 10 (10th–90th percentile 6–13); optimal: median 18 (13–22). Candidates per sky: 725.

### 45 years (Figure P1: `job57_P1_curve.png`, CSV `job57_P1_curve.csv`)

Fraction right, all pulsars [95%]; then by prior class; pulsars right per sky of 79. Prior only: 0.006 (K < 10: 0.117; 10–60: 0.008; 60–600: 0.002; > 600: 0.000). Pulsars per class: 590 / 1,604 / 8,123 / 5,483.

| Known set | All pulsars | K < 10 | 10–60 | 60–600 | > 600 | of 79 | Earth terms removed |
|---|---|---|---|---|---|---|---|
| N = 1 | 0.010 [0.008, 0.012] | 0.19 | 0.02 | 0.002 | 0.000 | 0.8 | 0.011 |
| N = 3 | 0.026 [0.023, 0.029] | 0.41 | 0.05 | 0.010 | 0.001 | 2.0 | 0.035 |
| N = 7 | 0.064 [0.060, 0.069] | 0.59 | 0.17 | 0.044 | 0.007 | 5.1 | 0.119 |
| **N = 12** | **0.120 [0.112, 0.127]** | 0.71 | 0.30 | 0.105 | 0.025 | 9.4 | 0.227 [0.213, 0.241] |
| N = 30 | 0.261 [0.248, 0.273] | 0.86 | 0.54 | 0.274 | 0.095 | 20.6 | 0.487 |
| N = 100 | 0.503 [0.488, 0.518] | 0.95 | 0.80 | 0.565 | 0.278 | 39.8 | 0.784 |
| N = 300 | 0.690 [0.677, 0.702] | 0.99 | 0.93 | 0.771 | 0.468 | 54.5 | 0.909 |
| every candidate (725) | 0.730 [0.719, 0.741] | 0.99 | 0.94 | 0.814 | 0.517 | 57.7 | 0.928 |
| **detectable set, strict** | **0.100 [0.092, 0.109]** | 0.66 | 0.25 | 0.086 | 0.018 | 7.9 | 0.188 [0.172, 0.203] |
| detectable set, optimal | 0.173 [0.161, 0.185] | 0.78 | 0.41 | 0.169 | 0.047 | 13.7 | 0.335 |

**Timing (reference, all pulsars):**

| Known set | ×1 | ×10 | perfect |
|---|---|---|---|
| N = 12 | 0.120 | 0.151 [0.141, 0.161] | 0.149 |
| detectable set, strict | 0.100 | 0.126 [0.115, 0.137] | 0.126 |
| every candidate | 0.730 | 0.790 | 0.790 |

All the timing gain is reached at ×10. Every N at every timing level is in the CSV.

### By span (Figure P1b: `job57_P1b_curve_by_span.png`, CSV `job57_P1b_curve_by_span.csv`)

| Span | Detectable set, strict / optimal (median) | N = 12 | N = 12, timing ×10 | Detectable set, strict | Every candidate | N = 12, Earth terms removed |
|---|---|---|---|---|---|---|
| 45 yr | 10 / 18 | 0.120 [0.112, 0.127] | 0.151 | 0.100 [0.092, 0.109] | 0.730 | 0.227 |
| 30 yr | 6 / 11 | 0.068 [0.063, 0.074] | 0.091 | 0.042 [0.038, 0.046] | 0.414 | 0.133 |
| 20 yr | 4 / 7 | 0.042 [0.039, 0.046] | 0.056 | 0.021 [0.019, 0.024] | 0.208 | 0.077 |
| 15 yr | 3 / 5 | 0.034 [0.031, 0.037] | 0.038 | 0.015 [0.013, 0.017] | 0.107 | 0.053 |

- At 15 years 13 of 200 skies have no detectable binary by the strict test (4 at 20 years, none at 30 or 45); for those the "detectable set" result is the prior's.
- By prior class at 15 years, N = 12: K < 10: 0.37; 10–60: 0.08; 60–600: 0.017; > 600: 0.004. All classes and arms: the CSV.

---

## Part 2 — Can any of them be trusted?

### Fraction right against prior width (Figure P2: `job57_P2_prior_width.png`, CSV `job57_P2_prior_width.csv`; 45 years; every pulsar given the same width)

| Known set | 0.1 pc | 0.3 | 1 | 3 | 10 | 30 | 100 | 300 | crosses 0.9 / 0.5 / 0.1 at (pc) |
|---|---|---|---|---|---|---|---|---|---|
| prior only | 0.988 | 0.599 | 0.195 | 0.066 | 0.019 | 0.007 | 0.002 | 0.001 | 0.13 / 0.40 / 2.2 |
| **N = 12** | 0.992 | 0.905 | 0.738 | 0.548 | 0.352 | 0.220 | 0.116 | 0.064 | **0.31 / 4.0 / 140** |
| detectable set, strict | 0.991 | 0.884 | 0.695 | 0.497 | 0.306 | 0.182 | 0.094 | 0.054 | 0.25 / 3.0 / 92 |
| every candidate | 1.000 | 0.996 | 0.990 | 0.974 | 0.942 | 0.895 | 0.825 | 0.738 | 27 / above 300 / above 300 |
| N = 12, Earth terms removed | 0.997 | 0.959 | 0.872 | 0.740 | 0.567 | 0.412 | 0.264 | 0.169 | 0.68 / 16 / above 300 |

### The largest 90%-pure catalogue per sky (of 79), by the gate of Jobs 52–54 (train on even skies, apply blind to odd skies; CSV `job57_P2_certification.csv`)

| Priors | N = 12 | Detectable set, strict | Every candidate | N = 12, Earth terms removed |
|---|---|---|---|---|
| **census** | **1.5** at 0.93; 59% of it K < 3 | **1.2** at 0.96; 56% K < 3 | 57.9 at 0.89; 9% K < 3 | 5.6 at 0.91; 24% K < 3 |
| 0.1 pc | 79 (all K < 3) | 79 | 79 | 79 |
| 0.3 pc | 78.9 at 0.91 (all K < 3) | 74.9 at 0.91 | 79 | 79 |
| 1 pc | 46.0 at 0.90; 95% K < 3 | 38.9 at 0.90; 91% K < 3 | 79 | 74.2 |
| 3 pc | 16.7 at 0.90; 34% K < 3 | 13.5 at 0.91; 30% K < 3 | 79 | 49.3 |
| 10 pc | 3.3 at 0.91; none K < 3 | 3.2 at 0.89 | 79 at 0.94 | 23.7 |
| 30 pc | none (best 0.84) | none | 79 at 0.89 | 9.3 |
| 100 pc | none | none | 66.5 at 0.92 | 2.5 |
| 300 pc | none | none | 55.4 at 0.90 | none |

The detectable set by the optimal test, census priors: 4.0 per sky at 0.89; 32% K < 3.

Reading: with the binaries an array can detect and real priors, between one and two pulsars per sky can be certified, and most are pulsars whose prior nearly decided them. A certified catalogue of a useful size needs priors of 3 pc or better.

---

## Part 3 — The mechanism, on these skies

### 3.1 Shares (share of its bin held by a known pulsar term; CSV `job57_P3_share_hist.csv`)

| Known set | Retardation | Pairs | 10th / median / 90th | Above 0.1 | Above 0.5 |
|---|---|---|---|---|---|
| N = 12 | on | 189,600 | 0.052 / **0.165** / 0.415 | 0.75 | 0.057 |
| N = 12 | off | 189,600 | 0.140 / 0.254 / 0.570 | 0.99 | 0.152 |
| detectable set, strict | on | 151,759 | 0.055 / 0.191 / 0.446 | 0.79 | 0.070 |
| detectable set, strict | off | 151,759 | 0.178 / 0.291 / 0.599 | 1.00 | 0.186 |

### 3.2 Phase error against share (Figure P3: `job57_P3_phase_error.png`, CSV `job57_P3_phase_error.csv`)

Measured ⟨cos δφ⟩ in eight equal-count bins of share, against the exact (Rice) relation: within 2 standard errors in **8 of 8** bins (N = 12, retardation on); 7 of 8 for the detectable set; 6 of 8 and 7 of 8 with retardation off.

### 3.3 The per-bin model check (CSV `job57_P3_per_bin_model.csv`)

The heatmap decoder (one source per bin, complex Gaussian for the rest, joint fit) fed the real shares, tooth constants and true offsets of 6,000 (pulsar, N = 12 known set) cases:

| Prior | Skies (same pulsars) | Per-bin model | Difference |
|---|---|---|---|
| census | 0.123 | 0.121 ± 0.004 | −0.002 |
| 0.1 pc | 0.993 | 0.992 | 0.000 |
| 0.3 pc | 0.902 | 0.906 | +0.005 |
| 1 pc | 0.741 | 0.742 | +0.001 |
| 3 pc | 0.546 | 0.554 | +0.008 |
| 10 pc | 0.353 | 0.363 | +0.011 |
| 30 pc | 0.215 | 0.223 | +0.007 |
| 100 pc | 0.112 | 0.119 | +0.007 |
| 300 pc | 0.063 | 0.065 | +0.002 |

**Agreement within 0.02: yes** (largest difference 0.011).

### 3.4 The running tally, of 80 pulsars (CSV `job57_P3_running_tally.csv`)

| Step | N = 12 | Detectable set, strict |
|---|---|---|
| quiet sky (known binaries + timing noise) | 78.0 | 69.4 |
| + faint background | 67.5 | 55.0 |
| + other binaries | 15.7 | 13.3 |
| + the pulsar term's time delay (the reference) | **9.6** | **8.0** |
| timing ×10 | 12.1 | 10.1 |
| perfect timing | 11.9 | 10.1 |
| 30 years | 5.5 | 3.4 |
| 20 years | 3.4 | 1.7 |
| 15 years | 2.7 | 1.2 |

Other order of the second and third steps: 78.0 → + other binaries 16.6 → + faint background 15.7 (N = 12); 69.4 → 13.6 → 13.3 (detectable set). The other binaries do the damage in either order.

---

## Part 4 — The older, weaker pulsar term

### 4.1 Retardation on against off (45 years; all pulsars)

| Known set | Off | Others only | Frequency only | Amplitude only | On | Off ÷ on | Share of the loss: frequency only / amplitude only |
|---|---|---|---|---|---|---|---|
| N = 12 | 0.197 [0.183, 0.210] | 0.205 | 0.179 | 0.127 | 0.120 | 1.65 | 0.30 / 0.91 |
| detectable set, strict | 0.166 [0.151, 0.182] | 0.173 | 0.152 | 0.105 | 0.100 | 1.66 | 0.29 / 0.93 |
| every candidate | 0.894 | 0.895 | 0.847 | 0.767 | 0.730 | 1.22 | 0.29 / 0.78 |

- A known pulsar term keeps a median 0.72 of its unretarded power (10th–90th percentile 0.26–0.96) and moves 2.4 bins (0.2–11).
- **What it competes with** (N = 12, retardation on; 10th / median / 90th percentile of the share of the unmodelled power): pulsar terms of other binaries (with half the faint background) 0.28 / **0.44** / 0.50; Earth terms (with the other half) 0.31 / **0.49** / 0.55; timing noise 0.002 / 0.05 / 0.38; the faint background in all 0.02 / 0.055 / 0.13; pulsar terms that arrived from more than one bin higher 0.003 / 0.075 / 0.17.
- **Pulsar-term power of all binaries per band, retarded ÷ unretarded** (median over pulsars): below 5 nHz 0.995; 5–10 nHz 0.93; 10–20 nHz 0.79; above 20 nHz 0.55. The low-frequency end is not made louder by the migration.

As on the hand-built skies: the loss is the known binary's own pulsar term arriving weaker, more than its moving.

### 4.2 The dot plot (Figure P4)

In the addendum (Part D): `PAPER_figures/dotplot_standard.json` and `.png`, bins and sources to 100 nHz.

### 4.3 Shares against data span, from the machine (CSV `job57_P4_share_vs_span.csv`)

| Span | N = 12: 10th / median / 90th | Above 0.1 | Detectable set, strict: 10th / median / 90th | Above 0.1 |
|---|---|---|---|---|
| 15 yr | 0.016 / 0.052 / 0.175 | 0.23 | 0.025 / 0.137 / 0.309 | 0.63 |
| 20 yr | 0.023 / 0.075 / 0.228 | 0.36 | 0.033 / 0.149 / 0.347 | 0.68 |
| 30 yr | 0.034 / 0.113 / 0.316 | 0.57 | 0.042 / 0.166 / 0.397 | 0.73 |
| 45 yr | 0.052 / 0.165 / 0.415 | 0.75 | 0.055 / 0.191 / 0.446 | 0.79 |

The twelve loudest binaries' median share grows roughly in proportion to the span (0.052 → 0.165 from 15 to 45 years). The detectable set's share changes little, because at short spans it holds only the few binaries that are detectable (3 at 15 years).

---
## Part 5 — population variants and longer spans

**Variants: 40 skies each (skies 100–139), corrected fit, sea fixed, census priors, timing ×1.** Made by `job57_part5.py` from `job57_data/run_joint_<variant>_{S45,S15}.pkl` (ranking on CPU, joint fit on GPU; flags identical to the CPU fit on the validation skies). "Standard" here is the same 40 skies cut from the 200-sky run, so rows compare like with like. Fraction right = recovered distance within 0.25 pc of truth, with 95% interval over skies. CSV: `PAPER_figures/job57_P5_population_variants.csv`.

| Population | Span | N = 12 right [95%] | Strict detectable set right [95%] (median size) | Optimal detectable set right (median size) | Earth terms removed, N = 12 | Retardation off, N = 12 | Median share of a known pulsar term |
|---|---|---|---|---|---|---|---|
| Standard holodeck | 45 yr | 0.111 [0.094, 0.129] | 0.093 [0.075, 0.113] (10) | 0.164 (18) | 0.228 | 0.190 | 0.169 |
| | 15 yr | 0.027 [0.021, 0.033] | 0.015 [0.010, 0.019] (2) | 0.017 (5) | 0.051 | 0.032 | 0.054 |
| Strain × 0.7 (counts × 0.49) | 45 yr | 0.121 [0.105, 0.137] | 0.091 [0.076, 0.107] (8) | 0.152 (15) | 0.235 | 0.176 | 0.172 |
| | 15 yr | 0.028 [0.023, 0.034] | 0.011 [0.008, 0.014] (2) | 0.016 (4) | 0.051 | 0.029 | 0.052 |
| Strain × 1.4 (counts × 1.96) | 45 yr | 0.077 [0.065, 0.090] | 0.074 [0.058, 0.091] (10) | 0.148 (21) | 0.180 | 0.171 | 0.141 |
| | 15 yr | 0.022 [0.017, 0.027] | 0.011 [0.007, 0.015] (3) | 0.017 (6) | 0.045 | 0.034 | 0.045 |
| No upper-limit cut | 45 yr | 0.130 [0.111, 0.151] | 0.106 [0.087, 0.128] (10) | 0.188 (18) | 0.258 | 0.232 | 0.176 |
| | 15 yr | 0.032 [0.026, 0.037] | 0.016 [0.011, 0.020] (3) | 0.017 (5) | 0.059 | 0.046 | 0.057 |
| Hand-built population, renormalised to the holodeck amplitude (counts × 0.236) | 45 yr | 0.071 [0.061, 0.082] | 0.066 [0.053, 0.078] (10) | 0.130 (21) | 0.154 | 0.178 | 0.121 |
| | 15 yr | 0.022 [0.017, 0.028] | 0.010 [0.007, 0.013] (3) | 0.015 (6) | 0.041 | 0.035 | 0.038 |
| Heavy-binary case (addendum) | 45 yr | 0.216 [0.196, 0.239] | 0.214 [0.194, 0.235] (12) | not run (21) | 0.388 | 0.386 | 0.212 |
| | 15 yr | 0.046 [0.039, 0.053] | 0.017 [0.012, 0.022] (3) | not run (6) | 0.083 | 0.066 | 0.058 |

**How far the headline moves.** At 45 years N = 12 runs from 0.071 (hand-built, renormalised) to 0.130 (no cut) against 0.111 for standard holodeck on the same skies: −0.040 to +0.019. The heavy case is the only one outside that, at 0.216. At 15 years every variant sits at 0.022–0.032 (heavy 0.046).

- More binaries hurts: doubling the counts takes N = 12 from 0.111 to 0.077, and the median share from 0.169 to 0.141. Halving the counts barely helps (0.121): the twelve loudest get weaker along with their competition.
- The upper-limit cut costs about 0.02 (0.130 without it).
- The hand-built population at the same amplitude does worse than holodeck (0.071 against 0.111): its loud binaries hold a smaller share (0.121 against 0.169). So the gain from moving to holodeck in Part 1 is the population's shape, not only its amplitude.
- No posterior chains for the 15-year population fit are on disk, so "draws from the posterior" was not run; the ×0.7 / ×1.4 pair stands in for the amplitude uncertainty.

**Longer spans (standard holodeck).** 100 years: 20 skies (100–119). 200 years: 10 skies (100–109).

| Span | Skies | N = 12 right | Strict detectable set right (median size) | Retardation off, N = 12 | Share of a known pulsar term, 10 / 50 / 90% | Bins a known pulsar term moves, 10 / 50 / 90% | Candidates per sky |
|---|---|---|---|---|---|---|---|
| 45 yr | 200 | 0.120 | 0.100 (10) | 0.197 | 0.052 / 0.165 / 0.415 | — | 725 |
| 100 yr | 20 | 0.364 | 0.611 (24) | 0.561 | 0.123 / 0.342 / 0.667 | 0.5 / 4.7 / 23 | 1,200 |
| 200 yr | 10 | 0.742 | 0.972 (44) | 0.914 | 0.272 / 0.549 / 0.830 | 1.0 / 8.5 / 45 | 1,488 |

- The method does work in the end: at 200 years the detectable set (44 binaries) gets 97% of pulsars right. The span needed is the problem, not the idea.
- Nothing broke in the code at these spans: the distance-grid cap bound for 0 pulsars. What changes is that pulsar terms move many bins (median 8.5 at 200 years), so retardation costs less (off ÷ on 1.54 at 100 years, 1.23 at 200, against 1.65 at 45).
- Caveats: few skies (10 at 200 years, no interval quoted); the population has no binaries that merge or appear within 200 years; frequency evolution within the span is still treated as in the 45-year machine.


---

## Part 6 — Housekeeping

1. **Fisher figures regenerated** (`job57_hk_fisher.py`): `PAPER_figures/job57_fisher_fixed_per_source_strain.png`, `job57_fisher_fixed_total_power.png`, `job57_fisher_surviving_fraction.png`, each with a CSV. They correspond to `job46_info_fixed_per_source_strain.png`, `job46_info_fixed_total_power.png`, `job46_info_surviving_fraction.png`, use the June file `CW_transition/prong2_results.npz` (which the current script reproduces to 6 × 10⁻⁷: Job 52 Part 8), and are identical to the originals pixel for pixel. Knee 422.6 sources; surviving fraction 0.99 / 0.87 / 0.53 / 0.08 at 1 / 100 / 398 / 1,000 sources. `P6_the_transition.png` also reads this file and its caption quotes a knee of 412; not regenerated.
2. **hasasia curve from 1/T** (`job57_hk_hasasia.py`): `PAPER_figures/job57_sensitivity_hasasia.csv`, `.png`. **The dip below 2.6 nHz was a grid-edge effect**: `hasasia.sim.sim_pta` builds the background covariance as a sum over the frequency grid it is given (`hasasia/sim.py:117-121`), so a grid starting at 2 nHz had no background power below 2 nHz. The Job 56 curve was too low by a factor 3.0 at 2 nHz, 16% at 2.6 nHz, 3% at 5 nHz; above 10 nHz it agrees to 0.6%. New curve: covariance grid from 0.1/T in steps of 0.1/T, evaluated from 1/T (0.70 nHz) to 100 nHz. Binaries of sky 100 above it (2–16 nHz | 2–100 nHz): none known 6 | 12 (was 7 | 13); all known 19 | 34 (was 20 | 35).
3. **`PAPER_figures/README.md`** written: every Job 57 and 58a figure, its script and data file, and the sky type.
4. **What this job supersedes in `JOB52`–`JOB54`:** see the list at the end.

---

## Addendum — the heavy-binary case

Source: `job57_holo_gen.py` (heavy parameters), `job57_heavy_check.py`, `job57_six.py`, `job57_heavy.py` → `job57_logs/heavy_check.log`, `job57_logs/heavy.log`, `job57_data/heavy.json`. 40 heavy skies; standard holodeck beside it.

### Where this addendum's prompt and the code disagree

- **The twelve loudest cannot reach 8 × 10⁹ M☉ at the 15-year amplitude with this model.** Raising the black-hole mass normalisation and lowering the number density saturates near 6–7 × 10⁹ M☉; further and the spectrum above 6 nHz collapses (too few sources). Raising the galaxy mass cut-off as well made it worse. The case used reaches 7.3 × 10⁹.
- **"Within 10% of the 15-year value at 2–10 nHz" holds for the fitted amplitude (1.02) but not bin by bin**: 1.47 at 2 nHz, 0.51 at 10 nHz. Fewer, heavier binaries make the spectrum steeper and lumpier.
- **The six binaries with the largest Earth-term share of their bin are not the heavy ones.** They are light binaries (1.4–1.6 × 10⁹ M☉) at about 20 nHz, where a bin holds few sources. They chirp far in frequency (median f_pulsar/f_earth 0.79) because they are at high frequency, not because they are heavy. A figure that marks "the strongest binaries" by share will mark these. To show heavy binaries sliding, mark the loudest by strain instead (the twelve loudest move by only 3%: f_pulsar/f_earth 0.97).
- **H2 is wrong for the heavy skies:** the six keep a median share of 0.33 as pulsar terms, not below 0.1.

### Part A — the heavy case

**Parameters:** as standard holodeck (Method table) except `mmb_mamp_log10 = 9.30` (standard 8.60) and `gsmf_phi0_log10 = −3.0` (standard −2.0; number density × 0.10). Chosen by trial: four trial sets of five realisations (`job57_logs/gen_heavy_t*.log`), taking the heaviest that kept the fitted amplitude at the 15-year value.

| | Standard holodeck | Heavy case |
|---|---|---|
| Fitted amplitude ÷ 2.4 × 10⁻¹⁵ | 1.28 | **1.02** |
| h_c ÷ 15-year line at 2 / 4 / 6 / 10 / 20 nHz | 1.25 / 1.22 / 1.27 / 1.06 / 0.79 | 1.47 / 1.08 / 1.01 / 0.51 / 0.34 |
| Redshifted chirp mass of the 12 loudest, median (10–90%) | 3.2 × 10⁹ (1.3–7.2) M☉ | **7.3 × 10⁹ (3.0–15) M☉** |
| f_pulsar/f_earth of those over 1,000 pc | 0.984 | 0.969 |
| Loudest binary's share of its bin (median over bins, 2–30 nHz) | 0.27 | 0.42 |
| Binaries per bin above 1% / above 10% of the bin | 11.2 / 1.5 | 9.4 / 1.9 |
| Share of band power held by the 12 loudest | 0.20 | 0.60 |
| Detectable per sky, strict / optimal, 45 yr | 9.6 / 17.8 | 11.8 / 21.1 |
| Detectable per sky, strict / optimal, 15 yr | 2.6 / 5.0 | 3.6 / 6.4 |

### Part B — the six binaries with the largest Earth-term share of their bin, per pulsar (2–30 nHz, 45 years)

Standard: 200 skies (15,800 pulsars). Heavy: 40 skies (3,160 pulsars). Median (10th–90th percentile). Shares are of the bin's total: all Earth terms, all pulsar terms landing there, both halves of the faint background.

| | Standard holodeck | Heavy case |
|---|---|---|
| Share as an Earth term | 0.55 (0.35–0.83) | 0.79 (0.59–0.96) |
| Share as a pulsar term | 0.22 (0.036–0.57) | 0.33 (0.048–0.77) |
| Pulsar-term share ÷ Earth-term share | 0.42 (0.066–0.95) | 0.44 (0.063–0.95) |
| f_pulsar ÷ f_earth | 0.79 (0.48–0.96) | 0.78 (0.46–0.95) |
| Pulsar-term power ÷ Earth-term power | 0.57 (0.18–0.90) | 0.55 (0.16–0.90) |
| Bins moved | 5.9 (1.0–17) | 5.3 (0.9–17) |
| Of the six, still above 10% of their bin as pulsar terms | 4.4 (median 5; 2–6) | 4.9 (median 5; 3–6) |
| Share with only the weakening applied | 0.28 | 0.41 |
| Share with only the move applied | 0.39 | 0.64 |
| Of the loss (in the logarithm of the share): from weakening alone / from the move alone | 0.65 / 0.35 | 0.72 / 0.28 |
| Earth-term frequency of the six | 22 (12–28) nHz | 20 (7.9–28) nHz |
| Their redshifted chirp mass | 1.4 × 10⁹ (0.56–3.5) M☉ | 1.6 × 10⁹ (0.52–6.0) M☉ |

The two populations behave alike: the strongest binaries by share lose a little over half their share as pulsar terms, about two thirds of that from being weaker.

### Part C — the run on the heavy skies (census priors; 40 skies)

| | Heavy, 45 yr | Standard, 45 yr | Heavy, 15 yr | Standard, 15 yr |
|---|---|---|---|---|
| N = 12, retardation on, timing ×1 | **0.216 [0.196, 0.239]** | 0.120 [0.112, 0.127] | 0.046 [0.039, 0.053] | 0.034 [0.031, 0.037] |
| N = 12, timing ×10 | 0.238 | 0.151 | 0.050 | 0.038 |
| N = 12, retardation off, ×1 | 0.386 [0.346, 0.428] | 0.197 | 0.066 | 0.040 |
| N = 12, retardation off, ×10 | 0.514 | not run | 0.099 | not run |
| N = 12, off ÷ on | **1.78** | 1.65 | 1.43 | 1.18 |
| Detectable set (median size), on, ×1 | 0.214 [0.194, 0.235] (12) | 0.100 (10) | 0.017 (3) | 0.015 (3) |
| Detectable set, timing ×10 | 0.247 | 0.126 | 0.017 | 0.016 |
| Detectable set, retardation off | 0.371 | 0.166 | 0.020 | 0.014 |
| Largest 90%-pure catalogue per sky, N = 12 | 5.9 (held-out purity 0.82); 25% of it K < 3 | 1.5 at 0.93; 59% K < 3 | none (best 0.65) | none (best 0.62) |
| Largest 90%-pure catalogue, detectable set | 5.0 at 0.90; 28% K < 3 | 1.2 at 0.96; 56% K < 3 | none | none |
| Median share of a known pulsar term (N = 12) | 0.21 (0.07–0.52) | 0.16 (0.05–0.42) | 0.058 | 0.052 |

**Running tally of 80** (N = 12): heavy, 45 yr: quiet 79 → + faint background 80 → + other binaries 31 → + time delay **17** → timing ×10 19. Heavy, 15 yr: 77 → 59 → 5.3 → 3.7 → 4.0. Detectable set, heavy, 45 yr: 79 → 78 → 30 → 17 → 20. Other order (binaries first), heavy 45 yr: 79 → 31 → 31. Standard: Part 3.4.

Reading: as favourable as the 15-year amplitude allows, twelve known binaries give 22% of pulsars at 45 years, and about 5 to 6 per sky can be certified (the gate's held-out purity fell to 0.82 on these 40 skies for N = 12, so that count is optimistic). At 15 years the heavy case changes little: 4.6%.

### Part D — the figure data

Rule, fixed before looking: the first sky (100); the pulsar whose six-binary median Earth-term share is closest to the population median of Part B.

| | File | Pulsar chosen | Its six: Earth-term share → pulsar-term share |
|---|---|---|---|
| Standard | `PAPER_figures/dotplot_standard.json`, `.png` | sky 100, pulsar 82 (median share 0.540; population 0.545) | 0.78, 0.73, 0.54, 0.54, 0.49, 0.36 → 0.21, 0.64, 0.07, 0.13, 0.48, 0.19 |
| Heavy | `PAPER_figures/dotplot_heavy.json`, `.png` | sky 100, pulsar 63 (0.792; population 0.791) | 0.90, 0.86, 0.81, 0.77, 0.73, 0.73 → 0.27, 0.48, 0.16, 0.43, 0.78, 0.57 |

Format as `talk_data/spectrum_example.json`: `bins` (142 bins to 100 nHz: Earth terms, pulsar terms, faint background, timing noise, total), `sources` (the 3,000 strongest by either term plus the six: Earth- and pulsar-term frequency, power, share, redshifted chirp mass, redshift, and a `marked` flag), and `marked_six`. The PNGs show Earth terms, pulsar terms with arrows for the six, and the two histograms of share.

---

## Verdicts

| | Expectation | Result | Verdict |
|---|---|---|---|
| Z1 | N = 12, 45 years: 0.10–0.14; detectable set 0.10–0.25 | 0.120; strict detectable set 0.100 (optimal 0.173) | **Holds** (the strict set is on the lower edge) |
| Z2 | Timing ×10 and perfect change the fraction right by less than 0.02 at every N | +0.031 at N = 12, +0.026 for the detectable set, +0.060 for every candidate | **Wrong** |
| Z3 | With census priors nothing can be certified beyond K < 3, for N = 12 and the detectable set | 1.5 and 1.2 pulsars per sky certified; 41% and 44% of them have K ≥ 3 (about 0.6 and 0.5 per sky) | **Mostly holds**: small, but not nothing |
| Z4 | Measured phase error follows the exact relation in at least 7 of 8 bins | 8 of 8 (N = 12); 7 of 8 (detectable set) | **Holds** |
| Z5 | Median share 0.12–0.22; retardation costs less than a factor 1.4 | 0.165; factor 1.65 | **Half**: share right, retardation costs more |
| Z6 | 50% point of the prior-width slice between 1 and 5 pc for N = 12 | 4.0 pc | **Holds** |
| Z7 | N = 12 at 45 years stays within 0.06–0.25 across the population variants | 0.071 to 0.130 across the four variants (standard 0.111 on the same skies); heavy case 0.216 | **Holds** |
| H1 | A heavy case within 10% of the 15-year strain exists with the 12 loudest at 6–10 × 10⁹ M☉ | fitted amplitude 1.02 ×; 12 loudest 7.3 × 10⁹ M☉; bin by bin 1.47 to 0.51 | **Holds by the fitted amplitude, not bin by bin** |
| H2 | Heavy skies: the six hold a median share above 0.3 as Earth terms and below 0.1 as pulsar terms; on standard holodeck the drop is less than a factor 3 | heavy: 0.79 → 0.33 (factor 2.3); standard: 0.55 → 0.22 (factor 2.3) | **Wrong for the heavy skies**; the standard half holds |
| H3 | Heavy skies, N = 12, 45 years: 0.08–0.25 right; nothing beyond K < 3 can be certified | 0.216; 5.9 per sky certified, 75% of it K ≥ 3 | **Half**: fraction right holds, certification does not |
| H4 | Retardation costs more on the heavy skies | off ÷ on 1.78 against 1.65 (45 yr); 1.43 against 1.18 (15 yr) | **Holds**, modestly |

## What this job supersedes in the reports of Jobs 52–54 (and 55)

Everything sky-based in those reports was on hand-built skies 2.4–2.7 times too loud, most of it with the faint background mis-scaled, and Jobs 52–53 with the phase defect. For the paper use this report. In particular:

| Earlier number | Where | Now |
|---|---|---|
| N = 7 to 12: 4.2–5.3% (constructed), 2.9–4.6% (natural), 2.8–4.1% (corrected) | `JOB52_MAIN.md` Part 1; `JOB53_MAIN.md` Part 3a; `JOB54_DATA.md` | 6.4–12.0% |
| "every binary an array can detect: 4.1% to 9.8%, none to 1.3 certified" | `JOB55_MAIN.md` Part 1 | 10.0% (strict set) to 17.3% (optimal set); 1.2 to 4.0 certified per sky |
| every candidate 0.27 / 0.26 / 0.24 / 0.60 | `JOB52_MAIN.md`, `JOB53_MAIN.md`, `JOB54_DATA.md`, `JOB55_MAIN.md` | 0.73 (725 candidates); still pool-dependent |
| detectable per sky 6.5–10.8, then 12.2 / 29.7 | `JOB52_MAIN.md`; `JOB55_MAIN.md` | 10 / 18 (medians) |
| "better timing changes nothing" | `JOB52_MAIN.md` P2, `JOB53_MAIN.md` Part 3a | ×10 adds 0.03 at N = 12 |
| Earth terms removed doubles: N = 12 0.098 / 0.083 / 0.079 | `JOB52_MAIN.md` Arm A; `JOB53_MAIN.md`; `JOB54_DATA.md` | 0.227 (still a doubling) |
| prior-width slice N = 12: 0.79 / 0.50 / 0.29 at 0.3 / 1 / 3 pc; 50% at 1.0 pc | `JOB54_DATA.md` | 0.91 / 0.74 / 0.55; 50% at 4.0 pc |
| certification: none at census; 3.9 per sky at 1 pc; none at 3 pc | `JOB54_DATA.md` | 1.5 per sky at census; 46 at 1 pc; 17 at 3 pc |
| share of a known pulsar term: median 0.055–0.060 | `JOB52_REST.md` Part 4, `JOB53_SKIES.md`, `JOB54_DATA.md` | 0.165 |
| retardation costs ×2.7 / ×1.7 | `JOB52_REST.md` Part 5; `JOB53_MAIN.md` Part 1 | ×1.65 |
| amplitude-only 82–103%, frequency-only 48–55% of the loss | `JOB54_DATA.md` Part 4 | 91% and 30% |
| ladder 80 → 60 → 6 → 3 (N = 12); 80 → 80 → 29 → 8 (N = 30) | `JOB54_DATA.md`; `JOB55_MAIN.md` | 78 → 68 → 16 → 10 |
| span: N = 12 0.023 (25 yr), 0.015 (15 yr) | `JOB54_DATA.md` | 0.068 (30 yr), 0.042 (20 yr), 0.034 (15 yr) |
| per-bin model matches skies within 0.007 | `JOB54_DATA.md` Part 3 | within 0.011 (still holds) |
| phase error follows the exact relation | `JOB52_REST.md` Part 4 | still holds (8 of 8) |

Not superseded: the heatmap (no skies), the localisation results of Jobs 54–55 (one source, no background), the Fisher figures, the six-worlds audit.

## Limits

- "Known exactly" grants frequency, sky position, amplitude and chirp mass with no error; removing unknown Earth terms perfectly is a bound.
- One holodeck parameter set (Part 5 varies the amplitude, drops the upper-limit cut, and swaps in the hand-built population); the population is 1.2–1.3 times the 15-year line at low frequency.
- Each pulsar–source angle is drawn independently; 79 identical pulsars with 100 ns white noise (Job 58b replaces both).
- Holodeck places sources at bin centres; frequencies here are drawn uniformly inside each 45-year bin, and nothing exists below 0.70 nHz.
- The fit treats bins as independent and stops at 33 nHz.
