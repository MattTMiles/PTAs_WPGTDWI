# PAPER_figures — what made each file (Jobs 57 and 58a)

Repository `HSYMT`, branch `MM_playground`; scripts in `wheel_hasasia_examples/` (uncommitted at HEAD `31d823b` when written, 2026-11-25). Every figure has a CSV (or JSON) of exactly what it plots, same base name unless noted. Older files in this directory are described in `CAPTIONS.md`.

| Figure | Data file(s) | Script | Input data | Sky type |
|---|---|---|---|---|
| `job57_P1_curve.png` (Letter: fraction right against number of known binaries, 45 yr, three timing levels) | `job57_P1_curve.csv` | `job57_analysis.py` | `job57_data/run_joint_main_T45.pkl` (`job57_run.py`) | holodeck, 200 skies |
| `job57_P1b_curve_by_span.png` (the same by span, prior class, Earth-terms-removed arm) | `job57_P1b_curve_by_span.csv` | `job57_analysis.py` | `run_joint_main_T{45,30,20,15}.pkl` | holodeck, 200 skies |
| `job57_P2_prior_width.png` (fraction right against prior width) | `job57_P2_prior_width.csv`, `job57_P2_certification.csv` | `job57_analysis.py` | `run_joint_main_T45.pkl` | holodeck, 200 skies |
| `job57_P3_phase_error.png` (phase error against share, with the exact relation) | `job57_P3_phase_error.csv`, `job57_P3_share_hist.csv` | `job57_analysis.py` | `run_joint_main_T45.pkl` | holodeck, 200 skies |
| (table) per-bin model check | `job57_P3_per_bin_model.csv` | `job57_analysis.py` | `run_joint_main_T45.pkl` | holodeck |
| (table) running tally | `job57_P3_running_tally.csv` | `job57_analysis.py` | `run_joint_main_T*.pkl` | holodeck |
| (table) shares against span | `job57_P4_share_vs_span.csv` | `job57_analysis.py` | `run_joint_main_T*.pkl` | holodeck |
| (table) population variants | `job57_P5_population_variants.csv` | `job57_part5.py` | `run_joint_{s07,s14,raw,natr}_S{45,15}.pkl`, `run_joint_heavy_H*.pkl` | holodeck variants; hand-built renormalised |
| `dotplot_standard.png` (P4: every binary's share as an Earth term and as a pulsar term) | `dotplot_standard.json` | `job57_six.py`, `job57_heavy.py` | `job57_data/six_main/` | holodeck, sky 100, pulsar 82 |
| `dotplot_heavy.png` | `dotplot_heavy.json` | `job57_six.py`, `job57_heavy.py` | `job57_data/six_heavy/` | holodeck heavy case, sky 100, pulsar 63 |
| `job57_fisher_fixed_per_source_strain.png`, `job57_fisher_fixed_total_power.png`, `job57_fisher_surviving_fraction.png` | same names `.csv` | `job57_hk_fisher.py` (plotting code of `job46_partA_figure.py`) | `CW_transition/prong2_results.npz` (commit f0e7827) | Fisher code's own random skies |
| `job57_sensitivity_hasasia.png` | `job57_sensitivity_hasasia.csv` (curves), `job57_sensitivity_hasasia_fig.csv` (what the figure plots) | `job57_hk_hasasia.py`, `job57_hk_hasasia_fig.py` | hasasia 1.2.3; background amplitude from hand-built natural sky 100 | 116-pulsar array; binaries of hand-built sky 100 |
| `job58a_cert_heatmap.png` (Letter: certification on the map) | `job58a_cert_heatmap.csv`, `job58a_cert_contours.csv`, `job58a_cert_table.csv` | `job58a_heatmap.py`, `job58a_post.py` | `job58a_data/heat_grid.npz`, `heat_rows.json` | none (controlled experiment) |
| `job58a_tjp_area_vs_ndist.png` / `.pdf` (Tsai, Jow & Pen reproduced, then changed) | `job58a_tjp_area_vs_ndist.csv` | `job58a_tjp_step1.py`, `job58a_tjp_step2.py`, `job58a_tjp_like.py`, `job58a_tjp_summary.py` | `job58a_data/tjp_*.npz` | none (one source, no background) |
| `job58a_taylor_anchor.png` / `.pdf` (Taylor's ring case) | `job58a_taylor_anchor.csv` | `job58a_taylor_fisher.py`, `job58a_taylor_fig.py` | `job58a_data/taylor_*.csv` | none |
| (table) the real array | `ipta_array.csv` | `job58b_array.py` | par files and the checked distance table (see `wheel_hasasia_examples/job58b_data/A1_DRAFT.md`) | — |
