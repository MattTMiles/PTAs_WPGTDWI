# Job 66 interim tables (HEAD 2fcd956)

Appended as each item of the revised order lands. Final report: JOB66.md.

## Part 0 checks (sent 01:50, 28 Nov)

**Check 1 (new code, old behaviour forced, sky 100, 45 yr): PASS.** 11,340 right/wrong flags, 0 differ from Job 61; largest difference in probability outside the window 2.3e-12; diagnostics identical.

**Check 2 (20 yr, skies 100-119, timing x1): PASS** (all within 0.01).

| Known set | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), Job 61 -> Job 66 |
|---|---|---|---|---|
| Detectable | 0.024 | 0.025 | +0.001 | 1.00 -> 1.00 |
| Twelve loudest | 0.084 | 0.087 | +0.003 | 1.40 -> 1.40 |
| Every candidate | 0.303 | 0.302 | -0.002 | 7.60 -> 8.25 |

**Check 3 (picture): PAPER_figures/paper_v2/check3_old_vs_new_template.png (+ .json).** Pulsar J1629-6902, sky 100, realistic sky, twelve loudest binaries known together (not one binary), timing x1. Columns 15, 20, 30, 45 yr; top log-posterior, bottom log-likelihood; grey Job 61 template, red full template.

| Span (yr) | Job 61 template: peak minus truth (pc) | Full template: peak minus truth (pc) | Largest frequency change of a known binary across the prior range (bins) |
|---|---|---|---|
| 15 | +446.5 (wrong) | +264.2 (wrong) | 1.48 |
| 20 | +311.2 (wrong) | +0.1 (right) | 1.97 |
| 30 | +458.8 (wrong) | +393.6 (wrong) | 2.95 |
| 45 | +497.3 (wrong) | +81.8 (wrong) | 5.96 |

**Grid (step of Job 61 / step of Job 66, per pulsar, 200 skies at 45 yr; 98 skies at 20 yr so far).**

| Span (yr) | Median | Mean | 90th percentile | Largest | Pulsars with a finer grid | Median grid points | Pulsars whose range reaches zero distance |
|---|---|---|---|---|---|---|---|
| 45 | 1.00 | 1.04 | 1.14 | 1.80 | 37% | 29,982 | 7.1% |
| 20 | 1.00 | 1.02 | 1.08 | 1.77 | 20% | 29,141 | 7.2% |

**Time (wall, whole run, 200 skies).**

| Run | Job 61 (3 workers) | Job 66 (4 workers) | Ratio |
|---|---|---|---|
| 45 yr main (every arm) | 794 s (4.0 s per sky) | 6,649 s (33 s per sky) | 8.4 |
| 20 yr main | 475 s (2.4 s per sky) | about 9 s per sky (check skies: 182 s for 20) | 3.8 |

**Cost by known set.** The template is built once per pulsar, binary by binary in rank order; smaller sets are snapshots. Share of the template work (candidates per pulsar: median 730 at 45 yr, 443 at 20 yr):

| Span (yr) | Up to twelve | Up to N = 30 | Up to N = 100 | Every candidate |
|---|---|---|---|---|
| 45 | 1.6% | 4.1% | 13.7% | 100% (86% is beyond N = 100) |
| 20 | 2.7% | 6.8% | 22.5% | 100% (78% is beyond N = 100) |

## 45 yr main, timing x1, 200 skies (first look; full tables follow)

| Known set | Right, Job 61 | Right, Job 66 | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |
|---|---|---|---|---|
| Detectable | 0.064 | 0.080 | 1.71 -> 1.83 | 0.965 -> 0.965 |
| Twelve loudest | 0.160 | 0.191 | 3.45 -> 4.20 | 0.974 -> 0.975 |
| Twelve loudest, unknown Earth terms removed | 0.275 | 0.327 | 8.80 -> 12.44 | 0.970 -> 0.971 |

## Item 1: 20 yr main, timing x1, 200 skies (run 1,626 s; Job 61: 475 s)

**20 yr, unknown Earth terms removed, timing t1**

| Known set | Skies | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 200 | (not in Job 61) | 0.024 | | -> 1.01 | -> 0.985 |
| 12 loudest | 200 | (not in Job 61) | 0.116 | | -> 2.08 | -> 0.971 |

**20 yr, full sky, timing t1**

| Known set | Skies | Right, Job 61 | Right, Job 66 | Difference | Certified per sky (p = 0.1), 61 -> 66 | Right among certified, 61 -> 66 |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 200 | 0.020 | 0.021 | +0.001 | 0.97 -> 0.97 | 0.985 -> 0.985 |
| Detectable at 5 | 200 | 0.015 | 0.015 | +0.000 | 0.99 -> 0.99 | 0.975 -> 0.975 |
| 1 loudest | 200 | 0.016 | 0.016 | +0.000 | 0.96 -> 0.96 | 0.974 -> 0.974 |
| 3 loudest | 200 | 0.024 | 0.025 | +0.001 | 0.95 -> 0.95 | 0.989 -> 0.989 |
| 7 loudest | 200 | 0.043 | 0.044 | +0.001 | 1.12 -> 1.12 | 0.991 -> 0.991 |
| 12 loudest | 200 | 0.067 | 0.069 | +0.002 | 1.29 -> 1.31 | 0.992 -> 0.992 |
| 30 loudest | 200 | 0.119 | 0.123 | +0.004 | 1.97 -> 2.02 | 0.980 -> 0.980 |
| 100 loudest | 200 | 0.207 | 0.211 | +0.003 | 4.16 -> 4.24 | 0.966 -> 0.962 |
| Every candidate | 200 | 0.287 | 0.289 | +0.002 | 7.74 -> 7.97 | 0.967 -> 0.964 |

CSV: PAPER_figures/paper_v2/table1_headline_vs_job61.csv (45 yr rows included).

## New skies at the NANOGrav 15-yr amplitude (03:18, 28 Nov)

gsmf_phi0_log10 = -2.18 (was -2.0), everything else unchanged; 200 skies, new seeds (job66_holo_gen.py, job66_data/holo_ng15). Amplitude at 1/yr, median over 200 skies of the gamma = 13/3 fit (job66_amp.py): 2.433e-15 (16-84% 2.30e-15 to 2.64e-15); old skies 3.068e-15. Runs: 20 yr 714 s, 45 yr 1,298 s. Share on old skies stored only for twelve and detectable.

**20 yr, timing x1** (old skies -> new skies)

| Known set | Binaries known per sky | Fraction right [95%], old | Fraction right [95%], new | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 1.62 -> 1.57 | 0.021 [0.019, 0.023] | 0.022 [0.020, 0.024] | 0.97 -> 1.00 | 0.46 -> 0.52 | 0.985 -> 0.970 | 0.182 -> 0.199 |
| 1 loudest | 1.00 -> 1.00 | 0.016 [0.015, 0.017] | 0.016 [0.015, 0.017] | 0.96 -> 0.97 | 0.45 -> 0.46 | 0.974 -> 0.979 | n/a -> 0.187 |
| 3 loudest | 3.00 -> 3.00 | 0.025 [0.023, 0.026] | 0.027 [0.025, 0.029] | 0.95 -> 1.03 | 0.59 -> 0.68 | 0.989 -> 0.976 | n/a -> 0.131 |
| 7 loudest | 7.00 -> 7.00 | 0.044 [0.041, 0.047] | 0.049 [0.046, 0.052] | 1.12 -> 1.11 | 0.69 -> 0.77 | 0.991 -> 0.991 | n/a -> 0.087 |
| 12 loudest | 12.00 -> 12.00 | 0.069 [0.064, 0.073] | 0.070 [0.066, 0.074] | 1.31 -> 1.34 | 0.81 -> 0.88 | 0.992 -> 0.974 | 0.060 -> 0.061 |
| 30 loudest | 30.00 -> 30.00 | 0.123 [0.117, 0.129] | 0.124 [0.117, 0.130] | 2.02 -> 2.10 | 1.01 -> 1.10 | 0.980 -> 0.969 | n/a -> 0.029 |
| 100 loudest | 100.00 -> 100.00 | 0.211 [0.202, 0.220] | 0.206 [0.197, 0.217] | 4.24 -> 4.46 | 1.72 -> 1.73 | 0.962 -> 0.956 | n/a -> 0.008 |

**45 yr, timing x1** (old skies -> new skies)

| Known set | Binaries known per sky | Fraction right [95%], old | Fraction right [95%], new | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 4.59 -> 4.30 | 0.080 [0.072, 0.090] | 0.078 [0.070, 0.087] | 1.84 -> 1.96 | 1.00 -> 1.11 | 0.965 -> 0.974 | 0.232 -> 0.256 |
| 1 loudest | 1.00 -> 1.00 | 0.017 [0.016, 0.019] | 0.019 [0.018, 0.021] | 0.94 -> 0.99 | 0.49 -> 0.54 | 0.974 -> 0.980 | n/a -> 0.344 |
| 3 loudest | 3.00 -> 3.00 | 0.043 [0.040, 0.047] | 0.045 [0.041, 0.049] | 1.18 -> 1.27 | 0.75 -> 0.85 | 0.992 -> 0.988 | n/a -> 0.269 |
| 7 loudest | 7.00 -> 7.00 | 0.109 [0.102, 0.117] | 0.115 [0.107, 0.123] | 2.11 -> 2.29 | 1.14 -> 1.25 | 0.974 -> 0.976 | n/a -> 0.191 |
| 12 loudest | 12.00 -> 12.00 | 0.191 [0.180, 0.202] | 0.198 [0.186, 0.210] | 4.20 -> 4.71 | 1.84 -> 2.10 | 0.975 -> 0.969 | 0.138 -> 0.143 |
| 30 loudest | 30.00 -> 30.00 | 0.388 [0.372, 0.403] | 0.400 [0.383, 0.416] | 16.89 -> 17.74 | 6.94 -> 7.33 | 0.969 -> 0.971 | n/a -> 0.078 |
| 100 loudest | 100.00 -> 100.00 | 0.659 [0.643, 0.675] | 0.665 [0.649, 0.681] | 52.60 -> 52.73 | 29.85 -> 29.71 | 0.979 -> 0.982 | n/a -> 0.026 |

CSV: PAPER_figures/paper_v2/table1_headline_ng15_amplitude.csv. Amplitudes of every sky set: job66_data/amp_*.json.

## Decisions of 28 Nov, 23:10 — everything that remains runs on the new skies

- Population: new skies only (`gsmf_phi0_log10 = −2.18`, amplitude 2.433e-15 at 1/yr, 200 skies in `job66_data/holo_ng15/`). Not regenerated.
- Old skies: no further runs. One table from data in hand (below): the "louder population" row of the robustness table.
- Queue started 23:15 (`job66_logs/ng_chain3.sh`, then `ng_chain4.sh`): a. 45-yr main, full; b. 30- and 15-yr main; c. figure; d. tables; e. shares data of Jobs 62/63; f. variants and array sizes; g. 100/200-yr spans.

### Old skies (louder population, amplitude 3.07e-15): headline rows, full template, timing ×1, 200 skies

File: `PAPER_figures/paper_v2/table_robustness_louder_population.csv` (made by `job66_oldtable.py`; no new runs). Share stored on these skies only for the twelve loudest and the detectable set.

**45 yr, old skies (3.07e-15)**

| Known set | Binaries known per sky | Fraction right [95%] | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 4.59 | 0.080 [0.072, 0.090] | 1.84 | 1.00 | 0.965 | 0.232 |
| 1 loudest | 1.00 | 0.017 [0.016, 0.019] | 0.94 | 0.49 | 0.974 | n/a |
| 3 loudest | 3.00 | 0.043 [0.040, 0.046] | 1.18 | 0.75 | 0.992 | n/a |
| 7 loudest | 7.00 | 0.109 [0.102, 0.117] | 2.11 | 1.14 | 0.974 | n/a |
| 12 loudest | 12.00 | 0.191 [0.181, 0.201] | 4.20 | 1.84 | 0.975 | 0.138 |
| 30 loudest | 30.00 | 0.388 [0.372, 0.403] | 16.89 | 6.94 | 0.969 | n/a |
| 100 loudest | 100.00 | 0.659 [0.643, 0.673] | 52.60 | 29.85 | 0.979 | n/a |

**20 yr, old skies (3.07e-15)**

| Known set | Binaries known per sky | Fraction right [95%] | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) | Median share of a known pulsar term |
|---|---|---|---|---|---|---|
| Detectable (SNR >= 3) | 1.62 | 0.021 [0.019, 0.023] | 0.97 | 0.46 | 0.985 | 0.182 |
| 1 loudest | 1.00 | 0.016 [0.015, 0.017] | 0.96 | 0.45 | 0.974 | n/a |
| 3 loudest | 3.00 | 0.025 [0.023, 0.026] | 0.95 | 0.59 | 0.989 | n/a |
| 7 loudest | 7.00 | 0.044 [0.041, 0.046] | 1.12 | 0.69 | 0.991 | n/a |
| 12 loudest | 12.00 | 0.069 [0.064, 0.073] | 1.31 | 0.81 | 0.992 | 0.060 |
| 30 loudest | 30.00 | 0.123 [0.116, 0.130] | 2.02 | 1.01 | 0.980 | n/a |
| 100 loudest | 100.00 | 0.211 [0.202, 0.220] | 4.24 | 1.72 | 0.962 | n/a |

## Item a (new skies): 45-yr main, full — finished 00:44, 29 Nov; run 5,306 s

200 skies, 135 pulsars, full template. "of 135" = pulsars right per sky. ×1 rows for the detectable set and N = 1–100 reproduce the earlier new-sky run exactly. Detectable per sky: median 4 (10th–90th 2–6, mean 4.30); 1.0% of skies have none. File: `PAPER_figures/paper_v2/table1_headline.csv` (`job66_analysis.py`).

| Span | Timing | Known | Known per sky, median (10th–90th) | Fraction right [95%] | of 135 | Certified per sky, p = 0.1 | right among them | Certified per sky, p = 0.01 | right among them |
|---|---|---|---|---|---|---|---|---|---|
| 45 yr | ×1 | detectable set (SNR ≥ 3) | 4 (2–6) | 0.078 [0.070, 0.087] | 10.6 | 1.96 | 0.974 | 1.11 | 0.996 |
| 45 yr | ×1 | detectable set at SNR ≥ 5 | 1 (0–3) | 0.031 [0.027, 0.035] | 4.2 | 1.17 | 0.983 | 0.62 | 0.984 |
| 45 yr | ×1 | 1 loudest | 1 (1–1) | 0.019 [0.018, 0.020] | 2.6 | 0.99 | 0.980 | 0.54 | 0.981 |
| 45 yr | ×1 | 3 loudest | 3 (3–3) | 0.045 [0.041, 0.049] | 6.1 | 1.27 | 0.988 | 0.85 | 1.000 |
| 45 yr | ×1 | 7 loudest | 7 (7–7) | 0.115 [0.107, 0.123] | 15.5 | 2.29 | 0.976 | 1.25 | 0.996 |
| 45 yr | ×1 | 12 loudest | 12 (12–12) | 0.198 [0.186, 0.210] | 26.7 | 4.71 | 0.969 | 2.10 | 1.000 |
| 45 yr | ×1 | 30 loudest | 30 (30–30) | 0.400 [0.383, 0.416] | 53.9 | 17.74 | 0.971 | 7.33 | 0.997 |
| 45 yr | ×1 | 100 loudest | 100 (100–100) | 0.665 [0.649, 0.679] | 89.7 | 52.73 | 0.982 | 29.71 | 0.999 |
| 45 yr | ×1 | every candidate | 550 (529–572) | 0.823 [0.811, 0.834] | 111.1 | 85.36 | 0.987 | 60.40 | 0.999 |
| 45 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 45 yr | ×10 | detectable set (SNR ≥ 3) | 4 (2–6) | 0.117 [0.103, 0.130] | 15.7 | 3.36 | 0.973 | 1.92 | 1.000 |
| 45 yr | ×10 | detectable set at SNR ≥ 5 | 1 (0–3) | 0.039 [0.033, 0.045] | 5.3 | 1.31 | 0.989 | 0.74 | 0.993 |
| 45 yr | ×10 | 1 loudest | 1 (1–1) | 0.021 [0.019, 0.022] | 2.8 | 0.99 | 0.985 | 0.58 | 0.991 |
| 45 yr | ×10 | 3 loudest | 3 (3–3) | 0.061 [0.056, 0.067] | 8.2 | 1.49 | 0.987 | 1.05 | 1.000 |
| 45 yr | ×10 | 7 loudest | 7 (7–7) | 0.180 [0.167, 0.192] | 24.3 | 4.91 | 0.971 | 2.45 | 1.000 |
| 45 yr | ×10 | 12 loudest | 12 (12–12) | 0.300 [0.283, 0.316] | 40.5 | 12.25 | 0.977 | 5.63 | 0.997 |
| 45 yr | ×10 | 30 loudest | 30 (30–30) | 0.542 [0.523, 0.562] | 73.2 | 37.35 | 0.977 | 20.80 | 0.999 |
| 45 yr | ×10 | 100 loudest | 100 (100–100) | 0.780 [0.764, 0.794] | 105.3 | 77.19 | 0.987 | 55.17 | 0.999 |
| 45 yr | ×10 | every candidate | 550 (529–572) | 0.893 [0.883, 0.902] | 120.6 | 103.68 | 0.991 | 84.53 | 0.999 |
| 45 yr | perfect | detectable set (SNR ≥ 3) | 4 (2–6) | 0.118 [0.105, 0.132] | 16.0 | 3.44 | 0.972 | 1.95 | 1.000 |
| 45 yr | perfect | detectable set at SNR ≥ 5 | 1 (0–3) | 0.039 [0.033, 0.044] | 5.2 | 1.30 | 0.989 | 0.76 | 0.993 |
| 45 yr | perfect | 1 loudest | 1 (1–1) | 0.020 [0.019, 0.022] | 2.7 | 0.99 | 0.985 | 0.60 | 0.992 |
| 45 yr | perfect | 3 loudest | 3 (3–3) | 0.062 [0.057, 0.068] | 8.4 | 1.49 | 0.987 | 1.05 | 1.000 |
| 45 yr | perfect | 7 loudest | 7 (7–7) | 0.182 [0.169, 0.194] | 24.5 | 5.02 | 0.969 | 2.45 | 1.000 |
| 45 yr | perfect | 12 loudest | 12 (12–12) | 0.302 [0.285, 0.318] | 40.8 | 12.62 | 0.977 | 5.80 | 0.997 |
| 45 yr | perfect | 30 loudest | 30 (30–30) | 0.545 [0.525, 0.564] | 73.6 | 37.83 | 0.977 | 21.12 | 0.998 |
| 45 yr | perfect | 100 loudest | 100 (100–100) | 0.780 [0.764, 0.794] | 105.3 | 77.71 | 0.987 | 55.63 | 0.999 |
| 45 yr | perfect | every candidate | 550 (529–572) | 0.893 [0.883, 0.902] | 120.5 | 103.86 | 0.991 | 85.09 | 0.999 |
| 45 yr | ×1 | detectable set (SNR ≥ 3), unknown Earth terms removed | 4 (2–6) | 0.119 [0.106, 0.133] | 16.1 | 3.23 | 0.988 | 1.75 | 1.000 |
| 45 yr | ×1 | 12 loudest, unknown Earth terms removed | 12 (12–12) | 0.331 [0.314, 0.348] | 44.6 | 12.11 | 0.976 | 5.25 | 0.999 |

## Item b (new skies): 30-, 20- and 15-yr main — finished 01:52, 29 Nov

Runs: 30 yr 1,420 s; 15 yr 872 s; 20-yr "every candidate" on 50 skies 384 s. 200 skies, timing ×1; "every candidate" on skies 100–149 only. Detectable per sky (mean; share of skies with none): 30 yr 2.66 (3.5%); 20 yr 1.57 (17%); 15 yr 1.07 (30.5%). File: `PAPER_figures/paper_v2/table1_headline.csv`, `fig4_vs_number_known.csv`.

| Span | Timing | Known | Known per sky, median (10th–90th) | Fraction right [95%] | of 135 | Certified per sky, p = 0.1 | right among them | Certified per sky, p = 0.01 | right among them |
|---|---|---|---|---|---|---|---|---|---|
| 30 yr | ×1 | detectable set (SNR ≥ 3) | 3 (1–4) | 0.036 [0.032, 0.040] | 4.8 | 1.15 | 0.983 | 0.74 | 1.000 |
| 30 yr | ×1 | detectable set at SNR ≥ 5 | 1 (0–2) | 0.018 [0.016, 0.020] | 2.5 | 1.05 | 0.976 | 0.37 | 1.000 |
| 30 yr | ×1 | 1 loudest | 1 (1–1) | 0.016 [0.015, 0.018] | 2.2 | 0.98 | 0.980 | 0.55 | 1.000 |
| 30 yr | ×1 | 3 loudest | 3 (3–3) | 0.033 [0.031, 0.036] | 4.5 | 1.08 | 0.982 | 0.73 | 1.000 |
| 30 yr | ×1 | 7 loudest | 7 (7–7) | 0.072 [0.067, 0.077] | 9.7 | 1.48 | 0.973 | 0.90 | 1.000 |
| 30 yr | ×1 | 12 loudest | 12 (12–12) | 0.114 [0.107, 0.122] | 15.4 | 2.04 | 0.966 | 1.11 | 1.000 |
| 30 yr | ×1 | 30 loudest | 30 (30–30) | 0.223 [0.212, 0.234] | 30.1 | 5.60 | 0.966 | 2.00 | 1.000 |
| 30 yr | ×1 | 100 loudest | 100 (100–100) | 0.387 [0.372, 0.402] | 52.2 | 15.94 | 0.969 | 6.37 | 0.998 |
| 30 yr | ×1 | every candidate (50 skies) | 443 (422–457) | 0.507 [0.479, 0.539] | 68.4 | 27.20 | 0.968 | 12.38 | 0.995 |
| 30 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 20 yr | ×1 | detectable set (SNR ≥ 3) | 1 (0–3) | 0.022 [0.020, 0.024] | 3.0 | 1.00 | 0.970 | 0.52 | 0.981 |
| 20 yr | ×1 | detectable set at SNR ≥ 5 | 0 (0–1) | 0.015 [0.014, 0.017] | 2.1 | 0.98 | 0.975 | 0.17 | 1.000 |
| 20 yr | ×1 | 1 loudest | 1 (1–1) | 0.016 [0.015, 0.017] | 2.2 | 0.97 | 0.979 | 0.46 | 1.000 |
| 20 yr | ×1 | 3 loudest | 3 (3–3) | 0.027 [0.025, 0.029] | 3.7 | 1.03 | 0.976 | 0.68 | 0.993 |
| 20 yr | ×1 | 7 loudest | 7 (7–7) | 0.049 [0.045, 0.052] | 6.6 | 1.11 | 0.991 | 0.77 | 1.000 |
| 20 yr | ×1 | 12 loudest | 12 (12–12) | 0.070 [0.066, 0.075] | 9.5 | 1.34 | 0.974 | 0.88 | 1.000 |
| 20 yr | ×1 | 30 loudest | 30 (30–30) | 0.124 [0.117, 0.130] | 16.7 | 2.10 | 0.969 | 1.10 | 0.995 |
| 20 yr | ×1 | 100 loudest | 100 (100–100) | 0.206 [0.197, 0.216] | 27.8 | 4.46 | 0.956 | 1.73 | 0.994 |
| 20 yr | ×1 | every candidate (50 skies) | 368 (354–378) | 0.264 [0.243, 0.286] | 35.6 | 7.20 | 0.964 | 2.20 | 1.000 |
| 20 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |
| 15 yr | ×1 | detectable set (SNR ≥ 3) | 1 (0–2) | 0.017 [0.016, 0.019] | 2.3 | 1.01 | 0.985 | 0.43 | 0.989 |
| 15 yr | ×1 | detectable set at SNR ≥ 5 | 0 (0–1) | 0.013 [0.013, 0.014] | 1.8 | 0.99 | 0.975 | 0.15 | 1.000 |
| 15 yr | ×1 | 1 loudest | 1 (1–1) | 0.016 [0.015, 0.017] | 2.1 | 0.99 | 0.980 | 0.49 | 0.990 |
| 15 yr | ×1 | 3 loudest | 3 (3–3) | 0.024 [0.022, 0.026] | 3.2 | 1.00 | 0.980 | 0.62 | 1.000 |
| 15 yr | ×1 | 7 loudest | 7 (7–7) | 0.039 [0.037, 0.042] | 5.3 | 1.10 | 0.973 | 0.71 | 0.986 |
| 15 yr | ×1 | 12 loudest | 12 (12–12) | 0.051 [0.048, 0.054] | 6.9 | 1.18 | 0.974 | 0.77 | 0.993 |
| 15 yr | ×1 | 30 loudest | 30 (30–30) | 0.080 [0.075, 0.085] | 10.8 | 1.36 | 0.982 | 0.86 | 0.994 |
| 15 yr | ×1 | 100 loudest | 100 (100–100) | 0.124 [0.117, 0.130] | 16.7 | 1.80 | 0.972 | 1.07 | 0.991 |
| 15 yr | ×1 | every candidate (50 skies) | 336 (325–344) | 0.151 [0.139, 0.166] | 20.4 | 2.34 | 0.957 | 1.14 | 1.000 |
| 15 yr | — | prior alone | 0 | 0.012 [0.012, 0.013] | 1.7 | 1.00 | 0.975 | 0.00 | — |

## Item d (new skies): tables from the 45-yr full run (and the span runs)

### Running tally, 45 yr (`table3_running_tally.csv`)

| Known | Step | What is added | Right, of 135 | Fraction [95%] |
|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 1 | known binaries and timing noise only | 54.0 | 0.400 [0.357, 0.442] |
| detectable set (SNR ≥ 3) | 2 | add the faint background | 28.4 | 0.210 [0.185, 0.237] |
| detectable set (SNR ≥ 3) | 3 | add every other binary | 10.3 | 0.076 [0.067, 0.086] |
| detectable set (SNR ≥ 3) | 4 | add the pulsar term's time delay (the reference) | 10.6 | 0.078 [0.070, 0.087] |
| detectable set (SNR ≥ 3) | 5 | timing ×10 | 15.7 | 0.117 [0.103, 0.130] |
| detectable set (SNR ≥ 3) | 6 | perfect timing | 16.0 | 0.118 [0.105, 0.132] |
| detectable set (SNR ≥ 3) | 7 | 30-year span (timing ×1) | 4.8 | 0.036 [0.032, 0.040] |
| detectable set (SNR ≥ 3) | 7 | 20-year span (timing ×1) | 3.0 | 0.022 [0.020, 0.024] |
| detectable set (SNR ≥ 3) | 7 | 15-year span (timing ×1) | 2.3 | 0.017 [0.016, 0.019] |
| detectable set (SNR ≥ 3) | 2 swapped | binaries first: add every other binary (no faint background) | 10.4 | 0.077 [0.068, 0.087] |
| 12 loudest | 1 | known binaries and timing noise only | 130.1 | 0.963 [0.954, 0.972] |
| 12 loudest | 2 | add the faint background | 97.6 | 0.723 [0.702, 0.743] |
| 12 loudest | 3 | add every other binary | 28.3 | 0.210 [0.197, 0.223] |
| 12 loudest | 4 | add the pulsar term's time delay (the reference) | 26.7 | 0.198 [0.186, 0.210] |
| 12 loudest | 5 | timing ×10 | 40.5 | 0.300 [0.283, 0.316] |
| 12 loudest | 6 | perfect timing | 40.8 | 0.302 [0.285, 0.318] |
| 12 loudest | 7 | 30-year span (timing ×1) | 15.4 | 0.114 [0.107, 0.122] |
| 12 loudest | 7 | 20-year span (timing ×1) | 9.5 | 0.070 [0.066, 0.075] |
| 12 loudest | 7 | 15-year span (timing ×1) | 6.9 | 0.051 [0.048, 0.054] |
| 12 loudest | 2 swapped | binaries first: add every other binary (no faint background) | 29.7 | 0.220 [0.207, 0.233] |

### Fixed windows 0.1 to 2 pc, reference fit and unknown Earth terms removed (`table1_windows.csv`)

| Span | Known | Window [pc] | Fraction right [95%] | Prior alone: right | Fit minus prior alone | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (p = 0.1) |
|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set (SNR ≥ 3) | 0.1 | 0.070 [0.062, 0.078] | 0.007 | +0.063 | 1.25 | 0.40 | 0.960 |
| 45 yr | detectable set (SNR ≥ 3) | 0.25 | 0.078 [0.070, 0.087] | 0.012 | +0.066 | 1.96 | 1.11 | 0.974 |
| 45 yr | detectable set (SNR ≥ 3) | 0.5 | 0.082 [0.074, 0.091] | 0.017 | +0.065 | 2.08 | 1.38 | 0.983 |
| 45 yr | detectable set (SNR ≥ 3) | 1 | 0.087 [0.079, 0.096] | 0.025 | +0.063 | 2.24 | 1.49 | 0.978 |
| 45 yr | detectable set (SNR ≥ 3) | 2 | 0.097 [0.090, 0.106] | 0.039 | +0.059 | 2.75 | 1.71 | 0.978 |
| 45 yr | detectable set (SNR ≥ 3), Earth terms removed | 0.1 | 0.111 [0.098, 0.125] | 0.007 | +0.104 | 2.50 | 0.90 | 0.972 |
| 45 yr | detectable set (SNR ≥ 3), Earth terms removed | 0.25 | 0.119 [0.106, 0.133] | 0.012 | +0.107 | 3.23 | 1.75 | 0.988 |
| 45 yr | detectable set (SNR ≥ 3), Earth terms removed | 0.5 | 0.121 [0.108, 0.136] | 0.017 | +0.105 | 3.34 | 1.99 | 0.990 |
| 45 yr | detectable set (SNR ≥ 3), Earth terms removed | 1 | 0.125 [0.112, 0.140] | 0.025 | +0.101 | 3.51 | 2.10 | 0.990 |
| 45 yr | detectable set (SNR ≥ 3), Earth terms removed | 2 | 0.135 [0.122, 0.150] | 0.039 | +0.097 | 4.05 | 2.37 | 0.984 |
| 45 yr | 12 loudest | 0.1 | 0.184 [0.172, 0.195] | 0.007 | +0.176 | 3.72 | 0.97 | 0.965 |
| 45 yr | 12 loudest | 0.25 | 0.198 [0.186, 0.210] | 0.012 | +0.185 | 4.71 | 2.10 | 0.969 |
| 45 yr | 12 loudest | 0.5 | 0.201 [0.190, 0.213] | 0.017 | +0.185 | 4.91 | 2.34 | 0.971 |
| 45 yr | 12 loudest | 1 | 0.205 [0.193, 0.216] | 0.025 | +0.180 | 5.15 | 2.48 | 0.971 |
| 45 yr | 12 loudest | 2 | 0.211 [0.200, 0.223] | 0.039 | +0.172 | 5.48 | 2.75 | 0.972 |
| 45 yr | 12 loudest, Earth terms removed | 0.1 | 0.316 [0.300, 0.333] | 0.007 | +0.309 | 10.56 | 3.44 | 0.970 |
| 45 yr | 12 loudest, Earth terms removed | 0.25 | 0.331 [0.314, 0.348] | 0.012 | +0.318 | 12.11 | 5.25 | 0.976 |
| 45 yr | 12 loudest, Earth terms removed | 0.5 | 0.334 [0.317, 0.351] | 0.017 | +0.317 | 12.36 | 5.47 | 0.975 |
| 45 yr | 12 loudest, Earth terms removed | 1 | 0.336 [0.320, 0.353] | 0.025 | +0.312 | 12.64 | 5.70 | 0.977 |
| 45 yr | 12 loudest, Earth terms removed | 2 | 0.341 [0.325, 0.358] | 0.039 | +0.302 | 12.96 | 6.01 | 0.977 |
| 20 yr | detectable set (SNR ≥ 3) | 0.1 | 0.016 [0.015, 0.018] | 0.007 | +0.009 | 0.26 | 0.04 | 0.902 |
| 20 yr | detectable set (SNR ≥ 3) | 0.25 | 0.022 [0.020, 0.024] | 0.012 | +0.010 | 1.00 | 0.52 | 0.970 |
| 20 yr | detectable set (SNR ≥ 3) | 0.5 | 0.027 [0.025, 0.029] | 0.017 | +0.010 | 1.10 | 1.02 | 1.000 |
| 20 yr | detectable set (SNR ≥ 3) | 1 | 0.034 [0.032, 0.036] | 0.025 | +0.010 | 1.17 | 1.05 | 0.991 |
| 20 yr | detectable set (SNR ≥ 3) | 2 | 0.047 [0.044, 0.049] | 0.039 | +0.008 | 1.99 | 1.15 | 0.975 |
| 20 yr | detectable set (SNR ≥ 3), Earth terms removed | 0.1 | 0.019 [0.017, 0.022] | 0.007 | +0.012 | 0.37 | 0.08 | 0.878 |
| 20 yr | detectable set (SNR ≥ 3), Earth terms removed | 0.25 | 0.025 [0.022, 0.028] | 0.012 | +0.013 | 1.06 | 0.60 | 0.972 |
| 20 yr | detectable set (SNR ≥ 3), Earth terms removed | 0.5 | 0.029 [0.027, 0.032] | 0.017 | +0.013 | 1.17 | 1.04 | 0.996 |
| 20 yr | detectable set (SNR ≥ 3), Earth terms removed | 1 | 0.036 [0.034, 0.039] | 0.025 | +0.012 | 1.25 | 1.09 | 0.988 |
| 20 yr | detectable set (SNR ≥ 3), Earth terms removed | 2 | 0.049 [0.046, 0.052] | 0.039 | +0.010 | 2.08 | 1.21 | 0.974 |
| 20 yr | 12 loudest | 0.1 | 0.060 [0.056, 0.064] | 0.007 | +0.053 | 0.68 | 0.11 | 0.948 |
| 20 yr | 12 loudest | 0.25 | 0.070 [0.066, 0.075] | 0.012 | +0.058 | 1.34 | 0.88 | 0.974 |
| 20 yr | 12 loudest | 0.5 | 0.075 [0.071, 0.080] | 0.017 | +0.058 | 1.48 | 1.12 | 0.986 |
| 20 yr | 12 loudest | 1 | 0.080 [0.075, 0.084] | 0.025 | +0.055 | 1.65 | 1.22 | 0.982 |
| 20 yr | 12 loudest | 2 | 0.088 [0.084, 0.093] | 0.039 | +0.050 | 2.17 | 1.47 | 0.982 |
| 20 yr | 12 loudest, Earth terms removed | 0.1 | 0.104 [0.097, 0.111] | 0.007 | +0.097 | 1.36 | 0.27 | 0.967 |
| 20 yr | 12 loudest, Earth terms removed | 0.25 | 0.118 [0.111, 0.125] | 0.012 | +0.105 | 2.10 | 1.23 | 0.976 |
| 20 yr | 12 loudest, Earth terms removed | 0.5 | 0.122 [0.115, 0.128] | 0.017 | +0.105 | 2.31 | 1.41 | 0.976 |
| 20 yr | 12 loudest, Earth terms removed | 1 | 0.126 [0.119, 0.133] | 0.025 | +0.102 | 2.58 | 1.52 | 0.977 |
| 20 yr | 12 loudest, Earth terms removed | 2 | 0.134 [0.127, 0.141] | 0.039 | +0.095 | 3.04 | 1.89 | 0.977 |

### Prior width, 45 yr, timing ×1, all 200 skies (`fig5_vs_prior_width.csv`)

Every pulsar given the same prior width; truth kept at the same number of widths from the centre.

| Known | Prior width [pc] | Fraction right [95%] | Fraction certified, p = 0.1 [95%] | p = 0.01 [95%] | Prior alone: right |
|---|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 0.1 | 0.994 [0.993, 0.995] | 0.991 [0.990, 0.993] | 0.906 [0.897, 0.915] | 0.991 |
| detectable set (SNR ≥ 3) | 0.3 | 0.847 [0.836, 0.858] | 0.517 [0.485, 0.547] | 0.239 [0.213, 0.265] | 0.598 |
| detectable set (SNR ≥ 3) | 1 | 0.600 [0.579, 0.621] | 0.196 [0.172, 0.220] | 0.066 [0.053, 0.080] | 0.198 |
| detectable set (SNR ≥ 3) | 3 | 0.395 [0.372, 0.416] | 0.065 [0.052, 0.079] | 0.019 [0.013, 0.026] | 0.067 |
| detectable set (SNR ≥ 3) | 10 | 0.215 [0.198, 0.233] | 0.016 [0.010, 0.022] | 0.004 [0.002, 0.006] | 0.020 |
| detectable set (SNR ≥ 3) | 30 | 0.117 [0.104, 0.130] | 0.005 [0.002, 0.008] | 0.001 [0.000, 0.002] | 0.007 |
| detectable set (SNR ≥ 3) | 100 | 0.065 [0.055, 0.074] | 0.002 [0.001, 0.004] | 0.001 [0.000, 0.001] | 0.002 |
| detectable set (SNR ≥ 3) | 300 | 0.045 [0.038, 0.054] | 0.002 [0.000, 0.003] | 0.000 [0.000, 0.001] | 0.001 |
| 12 loudest | 0.1 | 0.996 [0.996, 0.997] | 0.993 [0.991, 0.994] | 0.939 [0.933, 0.945] | 0.991 |
| 12 loudest | 0.3 | 0.920 [0.914, 0.926] | 0.752 [0.734, 0.768] | 0.443 [0.417, 0.467] | 0.598 |
| 12 loudest | 1 | 0.789 [0.778, 0.800] | 0.453 [0.429, 0.476] | 0.199 [0.179, 0.219] | 0.198 |
| 12 loudest | 3 | 0.640 [0.625, 0.654] | 0.240 [0.220, 0.260] | 0.081 [0.069, 0.093] | 0.067 |
| 12 loudest | 10 | 0.452 [0.435, 0.468] | 0.096 [0.083, 0.109] | 0.023 [0.017, 0.030] | 0.020 |
| 12 loudest | 30 | 0.313 [0.297, 0.327] | 0.035 [0.028, 0.044] | 0.008 [0.005, 0.011] | 0.007 |
| 12 loudest | 100 | 0.201 [0.188, 0.214] | 0.015 [0.011, 0.021] | 0.004 [0.002, 0.005] | 0.002 |
| 12 loudest | 300 | 0.148 [0.135, 0.160] | 0.012 [0.008, 0.017] | 0.002 [0.001, 0.004] | 0.001 |

### Time delay and what the known pulsar terms compete with (`table4_time_delay.csv`)

| Known | 45 yr right, delay off | delay on | 15 yr right, delay off | delay on | Power kept (10/50/90 pct) | Bins moved (10/50/90) | moved > 1 bin | Competes with: other pulsar terms | Earth terms | timing noise | faint background (in the two above) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| detectable set (SNR ≥ 3) | 0.076 [0.067, 0.086] | 0.078 [0.070, 0.087] | 0.018 [0.017, 0.020] | 0.017 [0.016, 0.019] | 0.24 / 0.70 / 0.97 | 0.2 / 2.7 / 13.0 | 0.70 | 0.19 / 0.43 / 0.50 | 0.20 / 0.46 / 0.53 | 0.004 / 0.095 / 0.578 | 0.008 / 0.033 / 0.103 |
| 12 loudest | 0.210 [0.197, 0.223] | 0.198 [0.186, 0.210] | 0.057 [0.054, 0.061] | 0.051 [0.048, 0.054] | 0.33 / 0.80 / 0.98 | 0.1 / 1.6 / 9.8 | 0.60 | 0.22 / 0.44 / 0.50 | 0.22 / 0.46 / 0.51 | 0.003 / 0.090 / 0.544 | 0.011 / 0.044 / 0.124 |

### Share of its bins held by a known term (`table4_shares.csv`)

| Span | Known | As | Share 10th / median / 90th pct | Fraction above 0.1 | above 0.5 |
|---|---|---|---|---|---|
| 15 yr | detectable set (SNR ≥ 3) | pulsar term | 0.003 / 0.176 / 0.607 | 0.60 | 0.18 |
| 15 yr | detectable set (SNR ≥ 3) | Earth term | 0.019 / 0.337 / 0.678 | 0.77 | 0.28 |
| 15 yr | 12 loudest | pulsar term | 0.001 / 0.042 / 0.243 | 0.28 | 0.02 |
| 15 yr | 12 loudest | Earth term | 0.003 / 0.061 / 0.304 | 0.36 | 0.04 |
| 20 yr | detectable set (SNR ≥ 3) | pulsar term | 0.004 / 0.199 / 0.631 | 0.63 | 0.20 |
| 20 yr | detectable set (SNR ≥ 3) | Earth term | 0.023 / 0.356 / 0.706 | 0.79 | 0.31 |
| 20 yr | 12 loudest | pulsar term | 0.002 / 0.061 / 0.314 | 0.38 | 0.04 |
| 20 yr | 12 loudest | Earth term | 0.004 / 0.090 / 0.382 | 0.47 | 0.06 |
| 30 yr | detectable set (SNR ≥ 3) | pulsar term | 0.005 / 0.227 / 0.658 | 0.65 | 0.22 |
| 30 yr | detectable set (SNR ≥ 3) | Earth term | 0.023 / 0.362 / 0.728 | 0.79 | 0.33 |
| 30 yr | 12 loudest | pulsar term | 0.003 / 0.096 / 0.417 | 0.49 | 0.07 |
| 30 yr | 12 loudest | Earth term | 0.007 / 0.139 / 0.487 | 0.59 | 0.09 |
| 45 yr | detectable set (SNR ≥ 3) | pulsar term | 0.007 / 0.256 / 0.688 | 0.68 | 0.25 |
| 45 yr | detectable set (SNR ≥ 3) | Earth term | 0.025 / 0.380 / 0.756 | 0.80 | 0.35 |
| 45 yr | 12 loudest | pulsar term | 0.004 / 0.143 / 0.527 | 0.58 | 0.11 |
| 45 yr | 12 loudest | Earth term | 0.010 / 0.203 / 0.597 | 0.68 | 0.16 |

Timing ×10 and perfect: rows in item a.

## Item c (new skies): Part 6.1 figure — 02:22, 29 Nov

Clean/realistic pairs, twelve loudest known, 200 skies × 4 spans: 378 + 356 + 410 + 467 s. Pulsar J1629−6902. Sky rule (first sky from 100 upward where, at 20 yr with the twelve loudest known, clean is right and realistic wrong): **sky 100, none skipped**. Files: `fig1_likelihood_surfaces.json/.png`, `fig1_outcome_shares.csv`, `fig2_dotplot_{15,20,30,45}yr.json`.

Figure pulsar on sky 100: 15 yr clean wrong (+175.8 pc), realistic wrong (+370.0 pc); 20 yr clean right, realistic wrong (+274.5 pc); 30 yr clean right, realistic wrong (+101.8 pc); 45 yr clean right, realistic wrong (+130.9 pc). Each agrees with the 200-sky runs.

Share of all 27,000 (pulsar, sky) cases with each outcome:

| Span (yr) | Skies | Clean right, realistic right | Clean right, realistic wrong | Clean wrong, realistic right | Clean wrong, realistic wrong |
|---|---|---|---|---|---|
| 15 | 200 | 0.050 | 0.844 | 0.001 | 0.104 |
| 20 | 200 | 0.070 | 0.862 | 0.001 | 0.068 |
| 30 | 200 | 0.114 | 0.852 | 0.000 | 0.034 |
| 45 | 200 | 0.198 | 0.787 | 0.000 | 0.015 |

## Item e, first part (new skies): shares data

Stacked histograms (`fig2_stacked_histograms.csv/.png`), counts above 1%, 10%, 50% (`fig2_share_counts.csv`), dot plots for the figure pulsar and sky (`fig2_dotplot_<T>yr.json`), phase-error points at 45 and 20 yr (`fig1_phase_error_vs_share.csv`: within 2 s.e. of the exact relation in 7, 8, 7, 7 of 8 bins for 45-yr detectable, 45-yr twelve, 20-yr detectable, 20-yr twelve; largest deviation 0.015).

| Span | Binaries | Holding | As Earth terms: J1629-6902, sky 100 | array mean | As pulsar terms: J1629-6902, sky 100 | array mean | Array mean, Earth ÷ pulsar |
|---|---|---|---|---|---|---|---|
| 15 yr | all binaries | more than 1% | 318 | 278.1 | 247 | 215.4 | 1.29 |
| 15 yr | all binaries | more than 10% | 58 | 51.1 | 25 | 28.6 | 1.78 |
| 15 yr | all binaries | more than 50% | 7 | 9.73 | 1 | 3.02 | 3.23 |
| 15 yr | at or below 33 nHz | more than 1% | 104 | 92.1 | 94 | 77.1 | 1.19 |
| 15 yr | at or below 33 nHz | more than 10% | 15 | 11.2 | 6 | 7.36 | 1.52 |
| 15 yr | at or below 33 nHz | more than 50% | 0 | 1.04 | 0 | 0.35 | 2.95 |
| 20 yr | all binaries | more than 1% | 386 | 364.3 | 312 | 290.6 | 1.25 |
| 20 yr | all binaries | more than 10% | 81 | 67.9 | 37 | 40.3 | 1.69 |
| 20 yr | all binaries | more than 50% | 14 | 13.3 | 1 | 4.61 | 2.88 |
| 20 yr | at or below 33 nHz | more than 1% | 140 | 122.3 | 118 | 104.7 | 1.17 |
| 20 yr | at or below 33 nHz | more than 10% | 20 | 15.4 | 10 | 10.5 | 1.46 |
| 20 yr | at or below 33 nHz | more than 50% | 0 | 1.57 | 0 | 0.60 | 2.62 |
| 30 yr | all binaries | more than 1% | 562 | 531.3 | 471 | 439.5 | 1.21 |
| 30 yr | all binaries | more than 10% | 109 | 100.9 | 57 | 64.6 | 1.56 |
| 30 yr | all binaries | more than 50% | 17 | 20.3 | 5 | 8.18 | 2.48 |
| 30 yr | at or below 33 nHz | more than 1% | 192 | 181.2 | 168 | 159.1 | 1.14 |
| 30 yr | at or below 33 nHz | more than 10% | 26 | 23.8 | 16 | 17.1 | 1.39 |
| 30 yr | at or below 33 nHz | more than 50% | 1 | 2.65 | 0 | 1.19 | 2.23 |
| 45 yr | all binaries | more than 1% | 795 | 769.2 | 698 | 661.0 | 1.16 |
| 45 yr | all binaries | more than 10% | 144 | 148.9 | 98 | 102.9 | 1.45 |
| 45 yr | all binaries | more than 50% | 26 | 30.6 | 11 | 14.2 | 2.15 |
| 45 yr | at or below 33 nHz | more than 1% | 281 | 269.2 | 260 | 242.0 | 1.11 |
| 45 yr | at or below 33 nHz | more than 10% | 33 | 36.8 | 25 | 27.9 | 1.32 |
| 45 yr | at or below 33 nHz | more than 50% | 2 | 4.45 | 1 | 2.26 | 1.97 |

## Item e, second part (new skies): Job 62 share stack, 45 yr — 02:28, 29 Nov (run 335 s)

Files: `fig2_stacked_pairs.csv`, `fig2_stacked_conditional.csv`, `fig2_stacked_counts.csv`, `fig2_stacked.png` (made by `JOB62_POP=ng job62_stack.py`). 27,000 (pulsar, sky) cases. Definition check against the fit's own share (twelve loudest): pulsar term median 0.141 here against 0.143, pair-by-pair ratio median 1.01.

| Version | Share as an Earth term | Pairs per pulsar | Median share as a pulsar term | Median ratio (pulsar ÷ Earth share) | Per pulsar above 0.1: Earth terms | pulsar terms | Per pulsar above 0.5: Earth terms | pulsar terms |
|---|---|---|---|---|---|---|---|---|
| all binaries (Earth-term frequency <= 100 nHz) | above 0.5 | 30.634 | 0.328 | 0.47 | 148.86 | 103.02 | 30.634 | 14.259 |
| all binaries (Earth-term frequency <= 100 nHz) | 0.2–0.5 | 53.351 | 0.142 | 0.47 | 148.86 | 103.02 | 30.634 | 14.259 |
| all binaries (Earth-term frequency <= 100 nHz) | 0.1–0.2 | 64.871 | 0.079 | 0.57 | 148.86 | 103.02 | 30.634 | 14.259 |
| all binaries (Earth-term frequency <= 100 nHz) | 0.03–0.1 | 211.110 | 0.033 | 0.79 | 148.86 | 103.02 | 30.634 | 14.259 |
| Earth-term frequency <= 33 nHz | above 0.5 | 4.448 | 0.416 | 0.62 | 36.80 | 27.95 | 4.448 | 2.258 |
| Earth-term frequency <= 33 nHz | 0.2–0.5 | 13.240 | 0.208 | 0.75 | 36.80 | 27.95 | 4.448 | 2.258 |
| Earth-term frequency <= 33 nHz | 0.1–0.2 | 19.118 | 0.108 | 0.93 | 36.80 | 27.95 | 4.448 | 2.258 |
| Earth-term frequency <= 33 nHz | 0.03–0.1 | 71.906 | 0.039 | 0.97 | 36.80 | 27.95 | 4.448 | 2.258 |
| twelve loudest | above 0.5 | 2.461 | 0.460 | 0.67 | 8.58 | 6.90 | 2.461 | 1.276 |
| twelve loudest | 0.2–0.5 | 4.153 | 0.248 | 0.92 | 8.58 | 6.90 | 2.461 | 1.276 |
| twelve loudest | 0.1–0.2 | 1.964 | 0.115 | 0.89 | 8.58 | 6.90 | 2.461 | 1.276 |
| twelve loudest | 0.03–0.1 | 1.648 | 0.036 | 0.66 | 8.58 | 6.90 | 2.461 | 1.276 |
| detectable set (subset of the twelve) | above 0.5 | 1.814 | 0.502 | 0.70 | 3.64 | 2.96 | 1.814 | 0.981 |
| detectable set (subset of the twelve) | 0.2–0.5 | 1.482 | 0.292 | 0.92 | 3.64 | 2.96 | 1.814 | 0.981 |
| detectable set (subset of the twelve) | 0.1–0.2 | 0.345 | 0.071 | 0.49 | 3.64 | 2.96 | 1.814 | 0.981 |
| detectable set (subset of the twelve) | 0.03–0.1 | 0.306 | 0.022 | 0.37 | 3.64 | 2.96 | 1.814 | 0.981 |

## Item f (new skies): population variants and array sizes, 40 skies each — 03:11, 29 Nov

Runs 43–441 s each (16 runs, 2,252 s in all). Known sets: detectable and twelve loudest. Strain ×0.7 / ×1.4: every binary and the faint background scaled (amplitudes 1.70e-15 / 3.41e-15), upper-limit cut applied after scaling. Heavy-binary case: the 40 Job 57 heavy skies unchanged (measured amplitude 2.452e-15). File: `table5_robustness.csv`.

| Case | Span | Skies | Detectable per sky, median (mean) | Detectable set: fraction right [95%] | N = 12: fraction right [95%] | Certified per sky p = 0.1, detectable | N = 12 | Median share, N = 12 |
|---|---|---|---|---|---|---|---|---|
| this configuration (same 40 skies) | 45 yr | 40 | 4 (4.1) | 0.071 [0.052, 0.092] | 0.195 [0.171, 0.221] | 1.93 | 4.62 | 0.138 |
| this configuration (same 40 skies) | 15 yr | 40 | 1 (1.1) | 0.016 [0.013, 0.019] | 0.051 [0.043, 0.061] | 0.95 | 1.05 | 0.041 |
| strain × 0.7 (every binary and the faint background) | 45 yr | 40 | 3 (3.5) | 0.053 [0.040, 0.070] | 0.161 [0.142, 0.184] | 1.32 | 3.12 | 0.122 |
| strain × 0.7 (every binary and the faint background) | 15 yr | 40 | 1 (1.1) | 0.014 [0.012, 0.017] | 0.047 [0.042, 0.053] | 0.93 | 0.95 | 0.036 |
| strain × 1.4 | 45 yr | 40 | 4 (4.5) | 0.067 [0.049, 0.090] | 0.189 [0.165, 0.216] | 2.25 | 4.22 | 0.143 |
| strain × 1.4 | 15 yr | 40 | 1 (0.9) | 0.017 [0.013, 0.020] | 0.050 [0.043, 0.057] | 0.95 | 1.10 | 0.044 |
| no upper-limit cut | 45 yr | 40 | 4 (4.2) | 0.075 [0.054, 0.099] | 0.202 [0.175, 0.233] | 2.30 | 5.03 | 0.136 |
| no upper-limit cut | 15 yr | 40 | 1 (1.3) | 0.018 [0.014, 0.024] | 0.054 [0.045, 0.065] | 0.95 | 1.05 | 0.041 |
| heavy-binary case (Job 57 skies, amplitude 2.45e-15) | 45 yr | 40 | 6 (5.8) | 0.165 [0.133, 0.204] | 0.310 [0.274, 0.350] | 5.20 | 12.78 | 0.174 |
| heavy-binary case (Job 57 skies, amplitude 2.45e-15) | 15 yr | 40 | 2 (1.9) | 0.028 [0.022, 0.035] | 0.078 [0.064, 0.094] | 1.10 | 1.50 | 0.044 |
| array resampled to 60 pulsars | 45 yr | 40 | 2 (2.0) | 0.042 [0.029, 0.056] | 0.205 [0.177, 0.235] | 0.38 | 2.05 | 0.140 |
| array resampled to 60 pulsars | 15 yr | 40 | 0 (0.5) | 0.012 [0.008, 0.017] | 0.051 [0.041, 0.062] | 0.40 | 0.42 | 0.038 |
| array resampled to 240 pulsars | 45 yr | 40 | 5 (5.0) | 0.087 [0.066, 0.111] | 0.193 [0.169, 0.219] | 3.92 | 8.30 | 0.136 |
| array resampled to 240 pulsars | 15 yr | 40 | 1 (1.4) | 0.017 [0.013, 0.020] | 0.055 [0.048, 0.063] | 1.70 | 2.05 | 0.045 |
| array resampled to 480 pulsars | 45 yr | 40 | 6 (6.8) | 0.115 [0.089, 0.144] | 0.180 [0.156, 0.206] | 9.93 | 16.27 | 0.130 |
| array resampled to 480 pulsars | 15 yr | 40 | 2 (1.9) | 0.020 [0.017, 0.024] | 0.049 [0.043, 0.056] | 3.58 | 4.17 | 0.045 |
| antenna patterns off | 45 yr | 40 | 4 (4.2) | 0.057 [0.044, 0.071] | 0.145 [0.127, 0.163] | 1.35 | 2.77 | 0.162 |
| antenna patterns off | 15 yr | 40 | 1 (1.3) | 0.015 [0.012, 0.017] | 0.035 [0.029, 0.041] | 0.90 | 0.95 | 0.051 |

## Item g (new skies): 100- and 200-yr spans — 03:22, 29 Nov

Runs 322 s (100 yr, 20 skies) and 319 s (200 yr, 10 skies); timing ×1; no "every candidate". Not dropped: the whole new-sky queue took 4 h 07 min (23:15–03:22). Rows also in `table5_robustness.csv`.

| Span | Skies | Known set | Fraction right | Certified per sky, p = 0.1 | p = 0.01 | Right among certified (p = 0.1) |
|---|---|---|---|---|---|---|
| 100 yr | 20 | detectable (median 10, mean 10.3) | 0.444 [0.355, 0.534] | 28.10 | 16.85 | 0.980 |
| 100 yr | 20 | 1 loudest | 0.028 | 0.95 | 0.55 | 1.000 |
| 100 yr | 20 | 3 loudest | 0.117 | 2.75 | 1.65 | 1.000 |
| 100 yr | 20 | 7 loudest | 0.318 | 13.35 | 6.65 | 0.989 |
| 100 yr | 20 | 12 loudest | 0.500 [0.441, 0.563] | 29.95 | 17.60 | 0.980 |
| 100 yr | 20 | 30 loudest | 0.809 | 84.35 | 61.25 | 0.989 |
| 100 yr | 20 | 100 loudest | 0.978 | 127.35 | 120.05 | 0.998 |
| 200 yr | 10 | detectable (median 23, mean 22.3) | 0.947 [0.923, 0.969] | 118.50 | 105.90 | 0.992 |
| 200 yr | 10 | 1 loudest | 0.044 | 0.90 | 0.60 | 1.000 |
| 200 yr | 10 | 3 loudest | 0.289 | 11.90 | 5.80 | 0.975 |
| 200 yr | 10 | 7 loudest | 0.587 | 47.10 | 31.90 | 0.987 |
| 200 yr | 10 | 12 loudest | 0.816 [0.739, 0.881] | 82.20 | 64.30 | 0.994 |
| 200 yr | 10 | 30 loudest | 0.982 | 128.80 | 120.80 | 0.996 |
| 200 yr | 10 | 100 loudest | 1.000 | 135.00 | 135.00 | 1.000 |
