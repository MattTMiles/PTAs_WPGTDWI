# Job 65 — Does the 0.25 pc tolerance shape the headline numbers?

Made at HEAD `2fcd956`. Configuration of Job 61 (holodeck skies 100–299, the real 135 pulsars, 100 ns, antenna patterns, timing ×1). All 200 skies, fits rerun (posteriors were not stored). Scripts: `job65_run.py`, `job65_tables.py`.

## Five lines

1. **No. The window barely matters.** Between fixed windows of 0.1 and 2 pc the detectable set goes from 0.057 to 0.081 right at 45 years and the twelve loudest from 0.149 to 0.172, and most of that rise is the prior alone getting easier. The gain over the prior is flat or falls (0.050 to 0.042; 0.142 to 0.133).
2. **The phase-based window is smaller than 0.25 pc, not larger,** for 91% of pulsars (detectable set) and 99.8% (twelve loudest) at 45 years: median 0.13 pc and 0.10 pc. Under it the numbers drop slightly: 0.064 to 0.058 and 0.160 to 0.143.
3. **Wrong estimates are wrong by hundreds of peak spacings.** Median miss 144 pc (detectable set) and 179 pc (twelve loudest); 0.3% of wrong estimates lie within 0.5 pc of the truth. The shortfall is ambiguity between peaks, not the window, in the realistic sky and in the clean sky alike.
4. **Single peaks are often wider than 0.25 pc** (56% of detectable-binary pairs) but that does not matter: the joint peak is set by the known binary with the shortest spacing, and the estimate is either on it or far away.
5. The 0.25 pc window can stay. The 0.25 pc check reproduces Job 61 exactly (0 of 108,000 flags differ).

## Where the brief and the code disagree

- **"The detectable set is mostly low-frequency binaries, so the fixed window is strict."** The shortest peak spacing among a pulsar's known binaries has a median of 0.51 pc (detectable set) and 0.39 pc (twelve loudest) at 45 years. A quarter of that is below 0.25 pc for nearly every pulsar. The fixed window is the lenient one.
- **"It can span more than one of their peaks."** Hardly ever: 0.5% of pairs have a spacing below 0.25 pc, and 15% below 0.5 pc (the full width of the window).
- **Peak-spacing formula.** The brief writes ΔL = π / [ω(1 − cos μ)]. With ω the orbital angular frequency this is the code's 2π/κ, κ = 2πf(1 − cos μ)/c with f the gravitational-wave frequency (`job50_common.py:324`). I used 2π/κ, from the unrounded κ.
- **Tally steps 1–3 have the time delay off,** so their phase window uses the spacing at the Earth-term frequency; step 4 uses the retarded frequency.
- **Empty known set.** With no known binary there is no phase window; those pulsars fall back to 0.25 pc and the prior decides, as in Job 61 (1 sky at 45 years, 35 skies at 20 years, detectable set only).
- **Grid refinement was the rule, not the exception.** The π/4 window was under two steps of Job 61's grid for 82% (detectable set) and 99% (twelve loudest) of pulsar cases at 45 years (56% and 98% at 20 years). Those cases were refitted for the phase windows on a grid of step = window/4, with the truth moved to the nearest point of that grid. No grid hit the size cap.

## Part 1 — headline rows under different windows

"Fit minus prior" is the fraction right minus what the prior alone gets with the same window.

| Span | Known set | Window | Fraction right [95%] | Certified per sky, p = 0.1 | Certified per sky, p = 0.01 | Right among certified (0.1) | Right among certified (0.01) | Prior alone: right [95%] | Prior alone: certified per sky, 0.1 | Prior alone: 0.01 | Prior alone: right among certified (0.1) | Fit minus prior |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set | fixed 0.1 pc | 0.057 [0.050, 0.064] | 1.10 | 0.36 | 0.955 | 0.958 | 0.007 [0.006, 0.008] | 0.00 | 0.00 | — | +0.050 |
| 45 yr | detectable set | fixed 0.25 pc | 0.064 [0.057, 0.071] | 1.72 | 0.98 | 0.965 | 0.995 | 0.012 [0.012, 0.013] | 1.00 | 0.00 | 0.975 | +0.051 |
| 45 yr | detectable set | fixed 0.5 pc | 0.067 [0.060, 0.074] | 1.86 | 1.28 | 0.973 | 0.996 | 0.017 [0.016, 0.018] | 1.00 | 1.00 | 1.000 | +0.050 |
| 45 yr | detectable set | fixed 1 pc | 0.072 [0.065, 0.079] | 2.04 | 1.41 | 0.973 | 0.996 | 0.025 [0.023, 0.026] | 1.00 | 1.00 | 1.000 | +0.047 |
| 45 yr | detectable set | fixed 2 pc | 0.081 [0.075, 0.088] | 2.60 | 1.65 | 0.985 | 1.000 | 0.039 [0.037, 0.041] | 2.00 | 1.00 | 0.985 | +0.042 |
| 45 yr | detectable set | phase π/2 (quarter of shortest spacing) | 0.058 [0.052, 0.065] | 1.09 | 0.41 | 0.945 | 0.975 | 0.007 [0.007, 0.008] | 0.09 | 0.03 | 0.944 | +0.051 |
| 45 yr | detectable set | phase π/4 (eighth of shortest spacing) | 0.047 [0.041, 0.053] | 0.40 | 0.06 | 0.900 | 1.000 | 0.004 [0.004, 0.005] | 0.03 | 0.01 | 1.000 | +0.043 |
| 45 yr | twelve loudest | fixed 0.1 pc | 0.149 [0.141, 0.158] | 2.73 | 0.77 | 0.963 | 0.987 | 0.007 [0.006, 0.008] | 0.00 | 0.00 | — | +0.142 |
| 45 yr | twelve loudest | fixed 0.25 pc | 0.160 [0.151, 0.168] | 3.45 | 1.69 | 0.974 | 1.000 | 0.012 [0.012, 0.013] | 1.00 | 0.00 | 0.975 | +0.147 |
| 45 yr | twelve loudest | fixed 0.5 pc | 0.162 [0.154, 0.171] | 3.65 | 1.93 | 0.975 | 1.000 | 0.017 [0.016, 0.018] | 1.00 | 1.00 | 1.000 | +0.146 |
| 45 yr | twelve loudest | fixed 1 pc | 0.167 [0.158, 0.175] | 3.94 | 2.06 | 0.972 | 0.998 | 0.025 [0.023, 0.026] | 1.00 | 1.00 | 1.000 | +0.142 |
| 45 yr | twelve loudest | fixed 2 pc | 0.172 [0.164, 0.181] | 4.38 | 2.44 | 0.976 | 1.000 | 0.039 [0.037, 0.041] | 2.00 | 1.00 | 0.985 | +0.133 |
| 45 yr | twelve loudest | phase π/2 (quarter of shortest spacing) | 0.143 [0.135, 0.152] | 2.10 | 0.45 | 0.957 | 1.000 | 0.006 [0.005, 0.007] | 0.00 | 0.00 | — | +0.137 |
| 45 yr | twelve loudest | phase π/4 (eighth of shortest spacing) | 0.111 [0.103, 0.118] | 0.44 | 0.01 | 0.977 | 1.000 | 0.003 [0.003, 0.004] | 0.00 | 0.00 | — | +0.107 |
| 20 yr | detectable set | fixed 0.1 pc | 0.014 [0.013, 0.016] | 0.27 | 0.04 | 0.944 | 1.000 | 0.007 [0.006, 0.008] | 0.00 | 0.00 | — | +0.007 |
| 20 yr | detectable set | fixed 0.25 pc | 0.020 [0.019, 0.022] | 0.97 | 0.46 | 0.985 | 0.989 | 0.012 [0.012, 0.013] | 1.00 | 0.00 | 0.975 | +0.008 |
| 20 yr | detectable set | fixed 0.5 pc | 0.025 [0.023, 0.026] | 1.05 | 0.99 | 1.000 | 1.000 | 0.017 [0.016, 0.018] | 1.00 | 1.00 | 1.000 | +0.008 |
| 20 yr | detectable set | fixed 1 pc | 0.032 [0.030, 0.034] | 1.10 | 1.03 | 0.995 | 1.000 | 0.025 [0.023, 0.026] | 1.00 | 1.00 | 1.000 | +0.007 |
| 20 yr | detectable set | fixed 2 pc | 0.044 [0.041, 0.045] | 1.97 | 1.14 | 0.985 | 1.000 | 0.039 [0.037, 0.041] | 2.00 | 1.00 | 0.985 | +0.005 |
| 20 yr | detectable set | phase π/2 (quarter of shortest spacing) | 0.021 [0.019, 0.022] | 0.81 | 0.32 | 0.994 | 1.000 | 0.012 [0.011, 0.013] | 0.47 | 0.17 | 0.979 | +0.009 |
| 20 yr | detectable set | phase π/4 (eighth of shortest spacing) | 0.017 [0.015, 0.018] | 0.46 | 0.13 | 0.978 | 1.000 | 0.008 [0.007, 0.009] | 0.30 | 0.09 | 1.000 | +0.008 |
| 20 yr | twelve loudest | fixed 0.1 pc | 0.056 [0.052, 0.060] | 0.70 | 0.14 | 0.943 | 1.000 | 0.007 [0.006, 0.008] | 0.00 | 0.00 | — | +0.049 |
| 20 yr | twelve loudest | fixed 0.25 pc | 0.067 [0.063, 0.071] | 1.29 | 0.81 | 0.992 | 1.000 | 0.012 [0.012, 0.013] | 1.00 | 0.00 | 0.975 | +0.054 |
| 20 yr | twelve loudest | fixed 0.5 pc | 0.071 [0.067, 0.075] | 1.47 | 1.11 | 0.990 | 1.000 | 0.017 [0.016, 0.018] | 1.00 | 1.00 | 1.000 | +0.054 |
| 20 yr | twelve loudest | fixed 1 pc | 0.077 [0.073, 0.081] | 1.67 | 1.21 | 0.991 | 1.000 | 0.025 [0.023, 0.026] | 1.00 | 1.00 | 1.000 | +0.053 |
| 20 yr | twelve loudest | fixed 2 pc | 0.085 [0.081, 0.089] | 2.17 | 1.50 | 0.993 | 1.000 | 0.039 [0.037, 0.041] | 2.00 | 1.00 | 0.985 | +0.047 |
| 20 yr | twelve loudest | phase π/2 (quarter of shortest spacing) | 0.052 [0.049, 0.056] | 0.47 | 0.05 | 0.947 | 1.000 | 0.006 [0.006, 0.007] | 0.00 | 0.00 | — | +0.046 |
| 20 yr | twelve loudest | phase π/4 (eighth of shortest spacing) | 0.037 [0.034, 0.041] | 0.03 | 0.00 | 1.000 | — | 0.004 [0.003, 0.004] | 0.00 | 0.00 | — | +0.034 |

### Size of the phase-based windows

| Span | Known set | Window | 10th pct [pc] | Median [pc] | 90th pct [pc] | Fraction of pulsars with window < 0.25 pc | Fraction on a refined grid | Cases with the grid capped | Skies with an empty known set |
|---|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set | phase π/2 (quarter of shortest spacing) | 0.0785 | 0.127 | 0.243 | 0.907 | 0.824 | 0 | 1 |
| 45 yr | detectable set | phase π/4 (eighth of shortest spacing) | 0.0392 | 0.0633 | 0.121 | 0.984 | 0.824 | 0 | 1 |
| 45 yr | twelve loudest | phase π/2 (quarter of shortest spacing) | 0.0702 | 0.0984 | 0.144 | 0.998 | 0.988 | 0 | 0 |
| 45 yr | twelve loudest | phase π/4 (eighth of shortest spacing) | 0.0351 | 0.0492 | 0.0718 | 1.000 | 0.988 | 0 | 0 |
| 20 yr | detectable set | phase π/2 (quarter of shortest spacing) | 0.0944 | 0.179 | 0.576 | 0.677 | 0.557 | 0 | 35 |
| 20 yr | detectable set | phase π/4 (eighth of shortest spacing) | 0.0472 | 0.0897 | 0.288 | 0.879 | 0.557 | 0 | 35 |
| 20 yr | twelve loudest | phase π/2 (quarter of shortest spacing) | 0.0754 | 0.108 | 0.158 | 0.997 | 0.977 | 0 | 0 |
| 20 yr | twelve loudest | phase π/4 (eighth of shortest spacing) | 0.0377 | 0.0539 | 0.0789 | 1.000 | 0.977 | 0 | 0 |

## Part 2 — where the fixed window fails (45 years, window 0.25 pc)

### Misses of the estimates counted wrong

"Shortest spacing" is the shortest peak spacing among that pulsar's known binaries. A wrong estimate within a quarter of it is on the correct peak and failed only the window.

| Known set | Sky | Right per sky (of 135) | Wrong per sky | Of the wrong: within 0.5 pc | within 1 pc | within 2 pc | within a quarter of the shortest spacing | within one shortest spacing | Median miss [pc] | Median miss [shortest spacings] | Wrong per sky within a quarter spacing | between a quarter and one | beyond one spacing |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| detectable set | realistic sky (tally step 4) | 8.6 | 125.8 | 0.003 | 0.009 | 0.019 | 0.000 | 0.004 | 144 | 263 | 0.04 | 0.47 | 125.2 |
| detectable set | known binaries + timing noise only (tally step 1) | 56.5 | 77.8 | 0.001 | 0.005 | 0.013 | 0.000 | 0.001 | 177 | 502 | 0.02 | 0.07 | 77.8 |
| twelve loudest | realistic sky (tally step 4) | 21.5 | 113.5 | 0.003 | 0.009 | 0.015 | 0.000 | 0.002 | 179 | 442 | 0.00 | 0.24 | 113.2 |
| twelve loudest | known binaries + timing noise only (tally step 1) | 131.2 | 3.8 | 0.000 | 0.000 | 0.005 | 0.000 | 0.000 | 315 | 1.3e+03 | 0.00 | 0.00 | 3.8 |

In the clean sky the detectable set gets 56.5 of 135 right. Of the 77.8 wrong, 0.02 per sky are on the correct peak and 0.07 within one spacing; the remaining 77.8 are on a different peak far away. **The clean-sky shortfall is all ambiguity between peaks.** With a median of five known binaries there are too few different spacings to single out one peak across a prior hundreds of parsecs wide.

### Peak spacing and peak width per (known binary, pulsar) pair

Width = spacing ÷ (2π ρ), ρ the matched-filter ratio of that pulsar term against the fit's noise (ρ² = 2 Σ_bins |template|²/Pun, as Job 64).

| Span | Known set | Pairs | Spacing, 10th pct [pc] | Median [pc] | 90th pct [pc] | Fraction with spacing < 0.5 pc | < 0.25 pc | Median ρ | Median peak width [pc] | Fraction with peak width > 0.25 pc | Fraction with peak width > a quarter of its own spacing (ρ < 2/π) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 45 yr | detectable set | 123930 | 0.437 | 1.01 | 5.16 | 0.153 | 0.005 | 0.797 | 0.287 | 0.556 | 0.422 |
| 45 yr | twelve loudest | 324000 | 0.446 | 1.07 | 5.76 | 0.144 | 0.003 | 0.582 | 0.415 | 0.708 | 0.538 |
| 20 yr | detectable set | 43875 | 0.44 | 1.01 | 4.97 | 0.152 | 0.004 | 0.695 | 0.335 | 0.618 | 0.471 |
| 20 yr | twelve loudest | 324000 | 0.487 | 1.16 | 6.25 | 0.110 | 0.002 | 0.375 | 0.715 | 0.874 | 0.745 |

## Part 3 — the running tally at 45 years, first four steps

| Known set | Step | Sky contains | Right, 0.25 pc (Job 61) [95%] | Pulsars of 135 | Right, phase π/2 [95%] | Pulsars of 135 | Right, phase π/4 [95%] | Pulsars of 135 |
|---|---|---|---|---|---|---|---|---|
| detectable set | 1 | known binaries + timing noise | 0.418 [0.374, 0.462] | 56.5 | 0.410 [0.366, 0.453] | 55.3 | 0.405 [0.361, 0.448] | 54.6 |
| detectable set | 2 | + faint background | 0.240 [0.211, 0.271] | 32.4 | 0.234 [0.205, 0.265] | 31.6 | 0.218 [0.190, 0.247] | 29.4 |
| detectable set | 3 | + every other binary | 0.079 [0.069, 0.089] | 10.7 | 0.073 [0.064, 0.083] | 9.9 | 0.061 [0.053, 0.070] | 8.3 |
| detectable set | 4 | + time delay | 0.064 [0.057, 0.071] | 8.6 | 0.058 [0.052, 0.065] | 7.9 | 0.047 [0.041, 0.053] | 6.3 |
| twelve loudest | 1 | known binaries + timing noise | 0.972 [0.964, 0.979] | 131.2 | 0.971 [0.963, 0.978] | 131.0 | 0.962 [0.953, 0.971] | 129.9 |
| twelve loudest | 2 | + faint background | 0.737 [0.718, 0.757] | 99.6 | 0.726 [0.705, 0.746] | 98.0 | 0.656 [0.634, 0.678] | 88.6 |
| twelve loudest | 3 | + every other binary | 0.211 [0.198, 0.224] | 28.5 | 0.188 [0.176, 0.202] | 25.4 | 0.151 [0.139, 0.163] | 20.4 |
| twelve loudest | 4 | + time delay | 0.160 [0.151, 0.168] | 21.5 | 0.143 [0.135, 0.152] | 19.3 | 0.111 [0.103, 0.118] | 14.9 |

The steps lose the same share under either window. The phase-based window costs most where confusion is largest (steps 3 and 4), because it is the smaller window.

## Verdicts

| | Expectation | Verdict |
|---|---|---|
| T1 | Twelve loudest: fraction right moves by less than 0.03 between 0.1 and 1 pc | **Holds.** 0.149 to 0.167 at 45 yr (+0.018); 0.056 to 0.077 at 20 yr (+0.021) |
| T2 | Detectable set: rises with the window by more than the prior alone; higher under phase π/2 than under 0.25 pc; 0.08 to 0.20 at 45 yr | **Wrong on all three.** It rises less than the prior does (fit minus prior 0.050 to 0.042). Phase π/2 gives 0.058, below 0.064. No window reaches 0.08 except 2 pc (0.081) |
| T3 | More than a quarter of detectable pairs have a peak wider than 0.25 pc | **Holds** (56% at 45 yr, 62% at 20 yr), but it has no effect on the result |
| T4 | Detectable set below 0.3 right at 45 yr, below 0.15 at 20 yr, under 5 certified per sky, for every window | **Holds.** Largest values 0.081, 0.044 and 2.60 |

## What this means for the paper

- The headline numbers do not depend on the tolerance in any way that matters. One sentence and the 0.1 to 2 pc row range would cover a referee.
- A phase-based window is not a better definition here. It is smaller than 0.25 pc, costs a grid refinement for nearly every pulsar, and changes nothing in the conclusions.
- Certification stays honest under every window (94% to 100% of certified pulsars right at p = 0.1), except the π/4 window for the detectable set at 45 years (90%, on 0.4 pulsars per sky).

## Files

- `PAPER_figures/paper/job65_windows.csv` (Part 1), `job65_phase_window_sizes.csv`, `job65_wrong_offsets.csv` and `job65_peak_widths.csv` (Part 2), `job65_tally.csv` (Part 3).
- `job65_data/job65.json`, `T_*.md`; per-sky parts in `job65_data/parts_*` (not staged).

## Time

23:06 to 23:22, 16 minutes in all. One run served all three parts: 45 years 7.4 minutes, 20 years 5.0 minutes (4 workers, one GPU process). Code and the one-sky test took 2 minutes, tables and report 2 minutes.
