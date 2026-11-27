# PAPER_figures/paper — the paper run (Job 61)

Made 2026-11-26. Job 61 files were made at HEAD `31d823b`, Job 62 and Job 63 files (`fig2_stacked_*`, `fig1_likelihood_surfaces.*`, `fig2_dotplot_<span>yr.json`) at `d3c8588`; each file's first line gives the HEAD it was made at, the function and the configuration. Reports: `wheel_hasasia_examples/JOB61.md`, `JOB62.md`, `JOB63.md`.

## Sky configuration (all files except the Fisher ones)

- Skies: standard holodeck (Job 57), upper-limit cut applied, faint background fixed with span; skies 100–299 unless the file says otherwise.
- Array: the 135 pulsars of `PAPER_figures/ipta_array.csv`; real positions; published σ_d, not inflated; true distance drawn from the prior.
- Noise: 100 ns per 14 days, white, every pulsar.
- Antenna patterns on: one inclination and polarisation draw per binary per sky (`job61_common.draw_pat`, seed `[59, 3, 8000, sky]`), used by the fit, by the choice of known binaries and by the detectable count.
- Known sets: detectable set = common-background array SNR ≥ 3 (also ≥ 5); the N loudest by the same SNR; every candidate.
- Right: tallest posterior peak within 0.25 pc of the truth. Certified: posterior probability within 0.25 pc of the tallest peak ≥ 1 − p (p = 0.1, 0.01).
- Reference: 45 years, timing ×1, pulsar-term time delay on.
- Code: `job61_common.py` (hooks), `job61_run.py` (runs, GPU), `job61_analysis.py` (tables), in `wheel_hasasia_examples/`. Per-sky results: `wheel_hasasia_examples/job61_data/parts_*/`.

## Files

| File | Made by | Configuration / content |
|---|---|---|
| `table1_headline.csv` | `job61_analysis.py:Part 1` | Job 61 sky configuration (below) |
| `table2_by_pulsar.csv` | `job61_analysis.py:Part 2` | one row per pulsar, sorted by sigma_d; fractions are over the 200 skies |
| `table3_running_tally.csv` | `job61_analysis.py:Part 3` | Job 61 sky configuration (below) |
| `table4_shares.csv` | `job61_analysis.py:Part 4.1` | share = own power in its bins / (own + unmodelled power of the reference fit in the same bins, weighted by its leakage profile) |
| `fig1_phase_error_vs_share.csv` | `job61_analysis.py:Part 4.2 / figure 1` | 45 yr; eight equal-count bins of share; exact relation: <cos dphi> = sqrt(pi k)/2 exp(-k/2) [I0(k/2) + I1(k/2)], k = share/(1-share) |
| `fig1_exact_curve.csv` | `job61_analysis.py:Part 4.2 / figure 1` | Job 61 sky configuration (below) |
| `fig1_share_histogram.csv` | `job61_analysis.py:Part 4.2 / figure 1` | 45 yr, known pulsar terms |
| `fig1_phase_error_vs_share.png` | `job61_analysis.py:Part 4.2 / figure 1` | quick look |
| `table4_per_bin_model.csv` | `job61_analysis.py:Part 4.3` | 45 yr; model: each known pulsar term = unit phasor + complex Gaussian of variance (1-share)/share, the fit's grid and prior; same pulsars in both columns |
| `fig5_vs_prior_width.png` | `job61_analysis.py:Part 4.3 / figure 5` | quick look |
| `fig5_vs_prior_width.csv` | `job61_analysis.py:Part 4.3 / figure 5` | 45 yr, timing x1, 200 skies; every pulsar given the same prior width, truth kept at the same number of widths from the centre |
| `table4_time_delay.csv` | `job61_analysis.py:Part 4.4` | 45 yr diagnostics; half the faint background is counted with pulsar terms and half with Earth terms |
| `table5_robustness.csv` | `job61_analysis.py:Part 5` | skies 100-139 unless n_skies says otherwise |
| `fig3_map_overlay.json` | `job61_analysis.py:Part 6.3` | shares of known pulsar terms (10th / median / 90th percentile) and the 135 sigma_d values, for overlay on the Job 58a map |
| `fig4_vs_number_known.png` | `job61_analysis.py:Part 6.4` | quick look |
| `fig4_vs_number_known.csv` | `job61_analysis.py:Part 6.4` | timing x1; 'every candidate' plotted at the median number of candidates |
| `table7_supersedes.csv` | `job61_supersede.py` | earlier values from job57_data/analysis.json, job58b_data/partA_200.json, JOB59.md |
| `fig2_dotplot.json` | `job61_dot.py (hook job61_common.Dot)` | sky 100, 45 yr, one pulsar chosen by the rule in the file's `meta.rule`; format of PAPER_figures/dotplot_standard.json plus `marked_as`, `marked_detectable`, `marked_rest_of_twelve` |
| `fig2_dotplot.png` | `job61_dot.py` | quick look |
| `fig2_stacked_pairs.csv` | `job62_stack.py (hook Stack; tables)` | Job 62: 45 yr, all 200 skies x 135 pulsars; two-dimensional histogram of (share as an Earth term, share as a pulsar term); share as fig2_dotplot.json; versions all / le33 / twelve / detectable |
| `fig2_stacked_conditional.csv` | `job62_stack.py` | Job 62: percentiles of pulsar-term share and median frequency ratio, power ratio, Earth-term frequency and redshifted chirp mass in 20 bins of Earth-term share |
| `fig2_stacked_counts.csv` | `job62_stack.py` | Job 62: mean number of binaries per pulsar above a share threshold, as Earth terms and as pulsar terms, with the 16-84% range over pulsars |
| `fig2_stacked.png` | `job62_stack.py` | quick look at the three files above |
| `fig1_likelihood_surfaces.json` | `job63_fig.py (hook job63_common.Surf)` | Job 63: the figure pulsar J1629-6902 on sky 100, twelve loudest known, at 15, 20, 30, 45 yr; log-posterior S(L) and log-likelihood for the realistic sky and two clean skies; whole prior range (block maximum) and +-15 pc window; prior; tallest peaks; the twelve known binaries |
| `fig1_likelihood_surfaces.png` | `job63_fig.py` | quick look |
| `fig2_dotplot_15yr.json, fig2_dotplot_20yr.json, fig2_dotplot_30yr.json, fig2_dotplot_45yr.json` | `job63_fig.py (hook job61_common.Dot)` | Job 63: the figure pulsar on sky 100, format of fig2_dotplot.json, bins of width 1/span |
| `fig2_stacked_histograms.csv` | `job63_tables.py (hook job63_common.Stack63, run job63_run.py)` | Job 63: mean number of binaries per pulsar in 60 logarithmic bins of share (1e-5 to 1), as Earth terms and as pulsar terms, all binaries and Earth-term frequency <= 33 nHz, at 15, 20, 30, 45 yr; 16-84% over pulsars |
| `fig2_stacked_histograms.png` | `job63_tables.py` | quick look |
| `fisher_array_size.png` | `job61_fisher_fig.py (data: job61_fisher.py:one_sky)` | Fisher, Job 48b set-up: isotropic synthetic pulsars at 1 kpc, 15 yr weekly, 100 ns, binaries log-uniform 3–20 nHz, equal strain, 200 skies per array size (30, 58, 116, 232, 464); arm `ipta`: the 135 real pulsars, 45 yr, 100 ns per 14 d, binaries log-uniform 2–33 nHz, 100 skies. Left: information against number of binaries; right: against binaries per pulsar. Dashed: others unknown, distances fixed; dotted: full estimator; blue: others held at truth; vertical lines: knees |
| `fisher_array_size_fraction.png` | `job61_fisher_fig.py` | surviving fraction against binaries per pulsar (the collapse), same data |
| `fisher_array_size.csv` | `job61_fisher_fig.py` | Fisher, Job 48b set-up: isotropic synthetic pulsars at 1 kpc, 15 yr weekly, 100 ns, binaries log-uniform 3–20 nHz, equal strain, 200 skies per array size (30, 58, 116, 232, 464); arm `ipta`: the 135 real pulsars, 45 yr, 100 ns per 14 d, binaries log-uniform 2–33 nHz, 100 skies |
| `fisher_array_size_knees.csv` | `job61_fisher_fig.py` | knees, bootstrap intervals, turnover |
| `fisher_fixed_per_source_strain.png / .csv` | `job57_hk_fisher.py:info_plot (copied from PAPER_figures/job57_fisher_fixed_per_source_strain.*)` | CW_transition/prong2_results.npz (June), 116 pulsars, 30 skies |
| `fisher_fixed_total_power.png / .csv` | `job57_hk_fisher.py:info_plot (copied)` | same file |
| `fisher_surviving_fraction.png / .csv` | `job57_hk_fisher.py (copied)` | same file |
