# PAPER_figures/paper_v2 — the paper run with the full pulsar-term template (Job 66)

Made 2026-11-29 at HEAD `b9190f0` (a few files earlier; each file's first line gives its own HEAD and the script that made it). Report: `wheel_hasasia_examples/JOB66.md`; every table with intervals: `JOB66_interim.md`. The Job 61 files in `PAPER_figures/paper/` are untouched.

## Sky configuration (every file unless its row says OLD skies)

- Skies: holodeck `PS_Classic_Phenom_Uniform` with `gsmf_phi0_log10 = -2.18` (Job 57's model had -2.0), new seeds, `job66_holo_gen.py`; amplitude at 1/yr 2.433e-15 (median of the gamma = 13/3 fit over 200 skies; `job66_data/amp_ng15.json`). Upper-limit cut applied, faint background fixed with span; skies 100-299 unless the file says otherwise.
- Array: the 135 pulsars of `PAPER_figures/ipta_array.csv`; real positions; published sigma_d, not inflated; true distance drawn from the prior.
- Noise: 100 ns per 14 days, white, every pulsar. Antenna patterns on (one inclination and polarisation draw per binary per sky).
- Fit: full pulsar-term template: the retarded frequency, amplitude and phase of each known pulsar term follow the trial distance (`job66_common.py`).
- Known sets: detectable set = common-background array SNR >= 3 (also >= 5); the N loudest by the same SNR; every candidate (200 skies at 45 yr; skies 100-149 at 30, 20, 15 yr).
- Right: tallest posterior peak within 0.25 pc of the truth. Certified: posterior probability within 0.25 pc of the tallest peak >= 1 - p (p = 0.1, 0.01).
- Code, in `wheel_hasasia_examples/`: `job66_common.py` (fit), `job66_run.py` (runs, GPU; `JOB61_VAR=ng`), `job66_analysis.py` (tables). Per-sky results: `job66_data/parts_ng_*/` (not in git).
- Robustness rows: strain x0.7 and x1.4 scale every binary and the faint background, cut applied after scaling (`JOB66_HSCALE`); heavy-binary case = the Job 57 heavy skies (amplitude 2.452e-15).

## Files

| File | Made by | Content |
|---|---|---|
| `table1_headline.csv` | `job66_analysis.py:Part 1` | sky configuration above |
| `table1_windows.csv` | `job66_analysis.py:Part 1b` | fixed windows 0.1 to 2 pc for 'right' and 'certified'; timing x1 |
| `table2_by_pulsar.csv` | `job66_analysis.py:Part 2` | one row per pulsar, sorted by sigma_d; fractions are over the 200 skies |
| `table3_running_tally.csv` | `job66_analysis.py:Part 3` | sky configuration above |
| `table4_shares.csv` | `job66_analysis.py:Part 4.1` | share = own power in its bins / (own + unmodelled power of the reference fit in the same bins, weighted by its leakage profile) |
| `fig1_phase_error_vs_share.csv` | `job66_analysis.py:Part 4.2 / figure 1` | 45 and 20 yr; eight equal-count bins of share; exact relation: <cos dphi> = sqrt(pi k)/2 exp(-k/2) [I0(k/2) + I1(k/2)], k = share/(1-share) |
| `fig1_exact_curve.csv` | `job66_analysis.py:Part 4.2 / figure 1` | sky configuration above |
| `fig1_share_histogram.csv` | `job66_analysis.py:Part 4.2 / figure 1` | known pulsar terms |
| `fig1_phase_error_vs_share.png` | `job66_analysis.py:Part 4.2 / figure 1` | quick look |
| `table4_per_bin_model.csv` | `job66_analysis.py:Part 4.3` | 45 yr; model: each known pulsar term = unit phasor + complex Gaussian of variance (1-share)/share, the fit's grid and prior; same pulsars in both columns |
| `fig5_vs_prior_width.png` | `job66_analysis.py:Part 4.3 / figure 5` | quick look |
| `fig5_vs_prior_width.csv` | `job66_analysis.py:Part 4.3 / figure 5` | 45 yr, timing x1, 200 skies; every pulsar given the same prior width, truth kept at the same number of widths from the centre |
| `table4_time_delay.csv` | `job66_analysis.py:Part 4.4` | 45 yr diagnostics; half the faint background is counted with pulsar terms and half with Earth terms |
| `table5_robustness.csv` | `job66_analysis.py:Part 5` | skies 100-139 unless n_skies says otherwise |
| `fig3_map_overlay.json` | `job66_analysis.py:Part 6.3` | shares of known pulsar terms (10th / median / 90th percentile) and the 135 sigma_d values, for overlay on the Job 58a map |
| `fig4_vs_number_known.png` | `job66_analysis.py:Part 6.4` | quick look |
| `fig4_vs_number_known.csv` | `job66_analysis.py:Part 6.4` | timing x1; 'every candidate' plotted at the median number of candidates |
| `table1_headline_ng15_amplitude.csv` | `job66_ngtable.py` | first headline rows on the new skies beside the old skies (45 and 20 yr; no 'every candidate') |
| `table_robustness_louder_population.csv` | `job66_oldtable.py` | OLD skies (gsmf_phi0_log10 = -2.0, 3.07e-15): 45- and 20-yr headline rows, full template; the 'louder population' row |
| `table1_headline_vs_job61.csv` | `job66_interim.py` | OLD skies: Job 61 (old template) beside Job 66 (full template), 45 and 20 yr |
| `check3_old_vs_new_template.json / .png` | `job66_fig.py (JOB66_POP=main)` | OLD skies, Part 0 check 3: J1629-6902, sky 100, realistic sky under both templates |
| `fig1_likelihood_surfaces.json / .png` | `job66_fig.py` | J1629-6902, sky 100 of the new skies, 15/20/30/45 yr, clean and realistic, twelve loudest known; format of paper/fig1_likelihood_surfaces.json |
| `fig1_outcome_shares.csv` | `job66_figsel.py` | share of the 27,000 (pulsar, sky) cases with each clean/realistic outcome per span; the figure-sky rule |
| `fig2_dotplot_<15,20,30,45>yr.json` | `job66_fig.py (hook job61_common.Dot)` | dot plot of the figure pulsar on the figure sky; format of paper/fig2_dotplot_<span>yr.json |
| `fig2_stacked_histograms.csv / .png, fig2_share_counts.csv` | `job66_hist.py (hook job63_common.Stack63)` | Job 63's stacked share histograms and counts above 1%, 10%, 50%, four spans |
| `fig2_stacked_pairs.csv, fig2_stacked_conditional.csv, fig2_stacked_counts.csv, fig2_stacked.png` | `JOB62_POP=ng job62_stack.py` | Job 62's share stack, 45 yr |
| `job67_*.csv` | `Job 67 (not this job)` | see JOB67.md |
