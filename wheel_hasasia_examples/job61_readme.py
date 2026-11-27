# JOB 61: PAPER_figures/paper/README.md -- every table and figure file, the function that made it, its configuration.
import json, os, subprocess
os.chdir("/home/mattm/projects/HSYMT/wheel_hasasia_examples"); PF = "/home/mattm/projects/HSYMT/PAPER_figures/paper/"
HEAD = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()
F = [tuple(x) for x in json.load(open("job61_data/files_analysis.json"))]
SKY = "Job 61 sky configuration (below)"
FIS = "Fisher, Job 48b set-up: isotropic synthetic pulsars at 1 kpc, 15 yr weekly, 100 ns, binaries log-uniform 3–20 nHz, equal strain, 200 skies per array size (30, 58, 116, 232, 464); arm `ipta`: the 135 real pulsars, 45 yr, 100 ns per 14 d, binaries log-uniform 2–33 nHz, 100 skies"
F += [("table7_supersedes.csv", "job61_supersede.py", "earlier values from job57_data/analysis.json, job58b_data/partA_200.json, JOB59.md"),
      ("fig2_dotplot.json", "job61_dot.py (hook job61_common.Dot)", "sky 100, 45 yr, one pulsar chosen by the rule in the file's `meta.rule`; format of PAPER_figures/dotplot_standard.json plus `marked_as`, `marked_detectable`, `marked_rest_of_twelve`"),
      ("fig2_dotplot.png", "job61_dot.py", "quick look"),
      ("fisher_array_size.png", "job61_fisher_fig.py (data: job61_fisher.py:one_sky)", FIS + ". Left: information against number of binaries; right: against binaries per pulsar. Dashed: others unknown, distances fixed; dotted: full estimator; blue: others held at truth; vertical lines: knees"),
      ("fisher_array_size_fraction.png", "job61_fisher_fig.py", "surviving fraction against binaries per pulsar (the collapse), same data"),
      ("fisher_array_size.csv", "job61_fisher_fig.py", FIS), ("fisher_array_size_knees.csv", "job61_fisher_fig.py", "knees, bootstrap intervals, turnover"),
      ("fisher_fixed_per_source_strain.png / .csv", "job57_hk_fisher.py:info_plot (copied from PAPER_figures/job57_fisher_fixed_per_source_strain.*)", "CW_transition/prong2_results.npz (June), 116 pulsars, 30 skies"),
      ("fisher_fixed_total_power.png / .csv", "job57_hk_fisher.py:info_plot (copied)", "same file"),
      ("fisher_surviving_fraction.png / .csv", "job57_hk_fisher.py (copied)", "same file")]
txt = f"""# PAPER_figures/paper — the paper run (Job 61)

Made 2026-11-26 at HEAD `{HEAD}` (files staged, not committed). Report: `wheel_hasasia_examples/JOB61.md`. Every CSV starts with a `#` line giving HEAD, the function and the configuration.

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
missing = [a for a, _, _ in F if " / " not in a and not os.path.exists(PF+a)]; print("listed but missing:", missing)
have = sorted(os.listdir(PF)); listed = set(a for a, _, _ in F) | {"README.md"} | {f"fisher_{k}{e}" for k in ("fixed_per_source_strain", "fixed_total_power", "surviving_fraction") for e in (".png", ".csv")}
print("present but not listed:", [h for h in have if h not in listed])
