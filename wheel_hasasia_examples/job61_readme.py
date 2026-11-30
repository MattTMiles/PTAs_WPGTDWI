# JOB 61: PAPER_figures/paper/README.md -- every table and figure file, the function that made it, its configuration.
import json, os, subprocess
os.chdir((__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/wheel_hasasia_examples")); PF = (__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "/PAPER_figures/paper/")
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
F = [tuple(x) for x in json.load(open("job61_data/files_analysis.json"))]
SKY = "Job 61 sky configuration (below)"
FIS = "Fisher, Job 48b set-up: isotropic synthetic pulsars at 1 kpc, 15 yr weekly, 100 ns, binaries log-uniform 3–20 nHz, equal strain, 200 skies per array size (30, 58, 116, 232, 464); arm `ipta`: the 135 real pulsars, 45 yr, 100 ns per 14 d, binaries log-uniform 2–33 nHz, 100 skies"
F += [("table7_supersedes.csv", "job61_supersede.py", "earlier values from job57_data/analysis.json, job58b_data/partA_200.json, JOB59.md"),
      ("fig2_dotplot.json", "job61_dot.py (hook job61_common.Dot)", "sky 100, 45 yr, one pulsar chosen by the rule in the file's `meta.rule`; format of PAPER_figures/dotplot_standard.json plus `marked_as`, `marked_detectable`, `marked_rest_of_twelve`"),
      ("fig2_dotplot.png", "job61_dot.py", "quick look"),
      ("fig2_stacked_pairs.csv", "job62_stack.py (hook Stack; tables)", "Job 62: 45 yr, all 200 skies x 135 pulsars; two-dimensional histogram of (share as an Earth term, share as a pulsar term); share as fig2_dotplot.json; versions all / le33 / twelve / detectable"),
      ("fig2_stacked_conditional.csv", "job62_stack.py", "Job 62: percentiles of pulsar-term share and median frequency ratio, power ratio, Earth-term frequency and redshifted chirp mass in 20 bins of Earth-term share"),
      ("fig2_stacked_counts.csv", "job62_stack.py", "Job 62: mean number of binaries per pulsar above a share threshold, as Earth terms and as pulsar terms, with the 16-84% range over pulsars"),
      ("fig2_stacked.png", "job62_stack.py", "quick look at the three files above"),
      ("fig1_likelihood_surfaces.json", "job63_fig.py (hook job63_common.Surf)", "Job 63: the figure pulsar J1629-6902 on sky 100, twelve loudest known, at 15, 20, 30, 45 yr; log-posterior S(L) and log-likelihood for the realistic sky and two clean skies; whole prior range (block maximum) and +-15 pc window; prior; tallest peaks; the twelve known binaries"),
      ("fig1_likelihood_surfaces.png", "job63_fig.py", "quick look"),
      ("fig2_dotplot_15yr.json, fig2_dotplot_20yr.json, fig2_dotplot_30yr.json, fig2_dotplot_45yr.json", "job63_fig.py (hook job61_common.Dot)", "Job 63: the figure pulsar on sky 100, format of fig2_dotplot.json, bins of width 1/span"),
      ("fig2_stacked_histograms.csv", "job63_tables.py (hook job63_common.Stack63, run job63_run.py)", "Job 63: mean number of binaries per pulsar in 60 logarithmic bins of share (1e-5 to 1), as Earth terms and as pulsar terms, all binaries and Earth-term frequency <= 33 nHz, at 15, 20, 30, 45 yr; 16-84% over pulsars"),
      ("fig2_stacked_histograms.png", "job63_tables.py", "quick look"),
      ("job64_chirp_information.csv", "job64_tables.py (hook job64_run.Chirp64)", "Job 64 Part 1: per pulsar, sky, known set (detectable, twelve loudest) and span (45, 20 yr): prior width sigma_d [pc], largest pulsar-term frequency change across the prior [bins], distance width from the frequency drift sigma_L_chirp [pc], sigma_eff [pc] (every pair, and only pairs with rho >= 3)"),
      ("job64_top_pairs.csv", "job64_tables.py", "Job 64 Part 1: the ten (known binary, pulsar) pairs with the smallest distance width from the frequency drift, per span and known set"),
      ("job65_windows.csv", "job65_tables.py (hook job65_run.Joint65)", "Job 65 Part 1: Job 61 headline rows (detectable set, twelve loudest; 45, 20 yr) under fixed windows 0.1, 0.25, 0.5, 1, 2 pc and phase-based windows (a quarter and an eighth of the shortest known peak spacing): fraction right, certified per sky at p = 0.1 and 0.01, right among certified; the same for the prior alone"),
      ("job65_phase_window_sizes.csv", "job65_tables.py", "Job 65 Part 1: size of the phase-based windows [pc] over pulsar cases, and how often the grid was refined"),
      ("job65_wrong_offsets.csv", "job65_tables.py", "Job 65 Part 2: distance of the wrong estimates from the truth [pc and shortest peak spacings], realistic sky and clean sky, 45 yr"),
      ("job65_peak_widths.csv", "job65_tables.py", "Job 65 Part 2: peak spacing and peak width [pc] per (known binary, pulsar) pair"),
      ("job65_tally.csv", "job65_tables.py", "Job 65 Part 3: first four steps of the running tally at 45 yr under the 0.25 pc and the phase-based windows"),
      ("job64_part2_sigma_eff.csv", "job64_tables.py (run job64_part2.py)", "Job 64 Part 2: Job 61 headline rows rerun with each pulsar's prior width replaced by sigma_eff, beside the Job 61 values; fraction right, certified per sky (p = 0.1)"),
      ("fisher_array_size.png", "job61_fisher_fig.py (data: job61_fisher.py:one_sky)", FIS + ". Left: information against number of binaries; right: against binaries per pulsar. Dashed: others unknown, distances fixed; dotted: full estimator; blue: others held at truth; vertical lines: knees"),
      ("fisher_array_size_fraction.png", "job61_fisher_fig.py", "surviving fraction against binaries per pulsar (the collapse), same data"),
      ("fisher_array_size.csv", "job61_fisher_fig.py", FIS), ("fisher_array_size_knees.csv", "job61_fisher_fig.py", "knees, bootstrap intervals, turnover"),
      ("fisher_fixed_per_source_strain.png / .csv", "job57_hk_fisher.py:info_plot (copied from PAPER_figures/job57_fisher_fixed_per_source_strain.*)", "CW_transition/prong2_results.npz (June), 116 pulsars, 30 skies"),
      ("fisher_fixed_total_power.png / .csv", "job57_hk_fisher.py:info_plot (copied)", "same file"),
      ("fisher_surviving_fraction.png / .csv", "job57_hk_fisher.py (copied)", "same file")]
txt = f"""# PAPER_figures/paper — the paper run (Job 61)

Made 2026-11-26. Job 61 files were made at HEAD `31d823b`, Job 62 and Job 63 files (`fig2_stacked_*`, `fig1_likelihood_surfaces.*`, `fig2_dotplot_<span>yr.json`) at `d3c8588`; each file's first line gives the HEAD it was made at, the function and the configuration. Job 64 and Job 65 files (`job64_*`, `job65_*`) at `2fcd956`. Reports: `wheel_hasasia_examples/JOB61.md`, `JOB62.md`, `JOB63.md`, `JOB64.md`, `JOB65.md`.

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
""" + "\n".join(f"| `{a}` | `{b}` | {c or SKY} |" for a, b, c in F) + "\n"
open(PF+"README.md", "w").write(txt); print("wrote README.md,", len(F), "entries")
missing = [b for a, _, _ in F if " / " not in a for b in a.split(", ") if not os.path.exists(PF+b)]; print("listed but missing:", missing)
have = sorted(os.listdir(PF)); listed = set(b for a, _, _ in F for b in a.split(", ")) | {"README.md"} | {f"fisher_{k}{e}" for k in ("fixed_per_source_strain", "fixed_total_power", "surviving_fraction") for e in (".png", ".csv")}
print("present but not listed:", [h for h in have if h not in listed])
