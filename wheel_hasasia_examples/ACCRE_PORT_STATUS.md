# ACCRE port — running status

Started 30 Nov 2026, 01:40 CST. Clone: `/data/taylor_group/matt_miles/HSYMT` (group storage), branch `MM_accre` from `origin/MM_playground` at `6551949`. Nothing is committed; changes are staged for Matt.

**Home quota.** `/home/milesmt` is over its soft quota (221 GB used; soft 186 GB, hard 233 GB). The first attempt put the clone and two environments in home, hit the hard limit at about 01:50 and home refused writes until about 02:05. Everything of this port was then moved out of home; home now holds 3 GB less than before the port started. Nothing of Matt's was deleted (only pip and conda cache entries that the port itself had just downloaded). `/nobackup/userspace` is not mounted on the DGX GPU nodes, so environments and caches are on group storage too.

## How to run anything here

```
source /data/taylor_group/matt_miles/HSYMT/wheel_hasasia_examples/accre_env.sh     # HSYMT_ROOT, PY_HOLO, PY_GPU, PY_AN, PY_JAX, GPUPORT_NVIDIA, caches
```

Job scripts: `accre_jobs/`. Logs: `accre_logs/`. No compute on the login node (`sbatch`, or `srun` for steps of a minute).

| What | SLURM |
|---|---|
| GPU | `-A dsi_dgx_iacc -p interactive_gpu --qos=dgx_iacc --gres=gpu:nvidia_a100-sxm4-80gb:1` (A100 80 GB, node dgx03, driver 580.178) |
| CPU | `-A taylor_group -p batch` |

## Environments (in `/data/taylor_group/matt_miles/HSYMT_env/envs/`, build logs in `../logs/`)

| Cronus | ACCRE | Versions |
|---|---|---|
| `CW_lnL_check/.venv-holodeck` (skies) | `holodeck` (new, conda prefix + pip) | Python 3.11.18, holodeck-gw 1.5.2, numpy 1.26.4 (the holodeck wheel is built against numpy 1.x and does not import with numpy 2), scipy 1.17.1, astropy 7.2.0 (as cronus), healpy 1.17.3, kalepy 1.4.3, numba 0.68.1 |
| `venvs/wheelgpu` = discotech + CuPy (GPU fit) | `wheelgpu` (new). ACCRE's own `discotech` is an older build (numpy 1.26, no hasasia, no torch), so it was not reused or touched | Python 3.12, numpy 2.4.2, scipy 1.17.1, cupy-cuda12x 14.2.0, hasasia 1.2.3, matplotlib 3.11.2, torch 2.15.0+cpu, astropy 8.0.3, CUDA 12.9 wheels (`GPUPORT_NVIDIA`) |
| conda `sculpt` (CPU analysis) | `wheelgpu`, or `jug-gpu` for numpy-only steps | as above |
| JAX (Fisher) | `~/miniforge3/envs/jug-gpu` (already on ACCRE from the earlier campaigns, reused) | Python 3.12.13, jax 0.10.1 + CUDA 12 plugin, numpy 2.4.6, scipy 1.17.1, matplotlib 3.10.9 |

## Paths (Part 2)

Scripted substitution, `accre_port_paths.py apply`: 330 string literals in 210 tracked `.py` files under `wheel_hasasia_examples`, `PAPER_figures`, `CW_transition`, `CW_lnL_check`. Each `"/home/mattm/projects/HSYMT…"` became `(__import__("os").environ.get("HSYMT_ROOT", "/home/mattm/projects/HSYMT") + "…")`, on the same line. Checked: every file still compiles, no line count changed, and with the root folded back in the syntax trees equal the originals. List of files: `git diff --cached --stat`.

## Log

- 01:43 clone, branch, path substitution staged.
- 01:50 **T1 PASS** (job 15123225, A100, 47 s): knees 428.8 / 274.2 / 158.4 / 102.0 / 56.9, equal to the tracked file; conditional information identical bit for bit; marginal differs by at most 3e-11 of the conditional; the Cholesky breakdown point of the 1-bin and single-frequency arms moves by up to 10 sources (ratio there about 1e-11). Compare: `accre_jobs/t1_compare.py`. The tracked npz was restored; the ACCRE output is `accre_logs/t1_job48b_results_accre.npz`.
- 01:50 **T2 PASS** (job 15123226, 16 cores, 79 s): N_s = 12, 400 cells. `frac_certified_exact_p0.1`, `p0.01` and the certified counts identical in 400/400 cells; `frac_right` identical in 399/400, one cell differs by one draw of 2,000. Output `accre_logs/t2_heat_grid_Ns12.npz`.
- 02:25 **5a done** (Job 48c): `PAPER_figures/job48c_run.py`, `job48c_plot.py`. Knees 507.3 / 319.1 / 185.0 / 117.3 / 67.6 = expected. Needed: the number of binaries drawn is 1000 x 135/116 = 1164 per realisation (as `job61_fisher.config` scales it), not 1000; with 1000 the knees come out 508.3 / 319.9 / 185.1 / 117.5 / 67.7.
- 02:25 5b (Job 61b, `job61b_fisher.py`, array job 15123296): n34, n68, n135, n270, ipta done; n540 running (about 18 s per realisation, 200 realisations).
- 02:22 skies 100-119 generated (array job 15123323, `accre_jobs/gen_skies.sbatch --array=0-3`, 170 s per block of 5). Sky j = realisation j-100; blocks of 5, R0 = 0, 5, 10, 15.
- 02:27 **T3 FAIL** (job 15123335). J1629-6902 on sky 100 at 45 yr: the pulsar's distance (1326.2 pc) and sigma_d (225.94 pc) equal the tracked file, the sky does not: 3 detectable binaries against 2, 3,135 kept binaries against 3,143, bin powers differ by factors of up to 500. The amplitudes at 1/yr of skies 100-119 (`accre_logs/t3/amp_accre_first20.json`) differ from the tracked `job66_data/amp_ng15.json` in all 20 skies (by up to 16%; same population, different realisations).
  - **Cause, checked:** holodeck 1.5.2 draws each realisation's binaries in `cyutils.pyx` from `PCG64()` with no seed (fresh entropy at every call). `np.random.seed(66000 + R0)` in `job66_holo_gen.py` does not reach it. Rerunning block R0 = 0 on ACCRE with the same command gave five different skies again (job 15123345). So the 200 skies cannot be regenerated on any machine, cronus included; they exist only in cronus's `job66_data/holo_ng15/` (and the Job 56/57 skies likewise).
  - **Stopped here as instructed.** Not run: T4, skies 120-299, 5d (it needs cronus's sky 100).
  - The 20 ACCRE skies are kept in `job66_data/holo_ng15_ACCRE_not_cronus/` (with a README) so they cannot be mistaken for cronus's; the ranking part made from them was deleted.

## Ready but not run (blocked by T3)

- T4: `sbatch -J t4_run accre_jobs/gpu.sbatch 'JOB61_VAR=ng JOB61_KIND=full JOB61_PDSFX=_full $PY_GPU job66_run.py 4 45:100:120'`, then `job66_analysis.py` (it overwrites the tracked `paper_v2` tables: copy them aside and `git checkout` afterwards). Needs `job66_data/holo_ng15/real_000..019.npz`.
- 5d: `job68_deep.py fig` (the four deep dot-plot files), `job68_deep.py counts NW 100 300` then `job68_deep.py table`. Written, not executed.
- The machine load rewrites three tracked plots in `wheel_hasasia_examples/` (`fig_seed_robustness.png`, `fig_v1_population.png`, `fig_v2_curves.png`); restore with `git checkout` after any GPU run.

## Job 69 (likelihood-combs figure) — not run, blocked by T3

- 02:35 Job 69 prompt received. Its precondition (Part 4 passed: same sky, same fit) is not met: T3 failed, T4 has not run, and cronus's sky 100 (`job66_data/holo_ng15/real_000.npz`) is not on ACCRE and cannot be regenerated (unseeded PCG64 in holodeck, see T3). `fig1_likelihood_surfaces.json` holds only the curves and the twelve binaries' frequencies, shares and spacings, not the sky or the noise draw, so neither the realistic nor the clean case can be rebuilt from it. Nothing computed, no files written. Unblocked by copying `job66_data/holo_ng15/real_000.npz` (block R0 = 0, holding sky 100) from cronus, then T3, T4, Job 69.

## Part 5 results

| Part | State | Files | Numbers (expected in brackets) |
|---|---|---|---|
| 5a | done | `PAPER_figures/job48c_run.py`, `job48c_plot.py`, `job48_data/job48c_results.npz`; `paper_v2/fig_information_fisher.{png,pdf}`, `fig_information_fraction.{png,pdf}`, `fig_information.csv` | knees 507.3, 319.1, 185.0, 117.3, 67.6 (same); single-frequency arm fails at N_b = 135, median R zero from the next grid point (140) |
| 5b | done | `job61b_fisher.py`, `job61_data/fisher/b_<arm>.npz`; `paper_v2/fisher_array_size.csv`, `fisher_array_size_knees.csv` | fixed: 124.6, 252.3, 507.3, 1,014.3, 2,032.0; paper array 1,880.2. Full: 116.8, 236.4, 477.2, 953.5, 1,911.6; 1,848.2 (all same). n540 took 59 min, paper arm 7 min (16 cores) |
| 5c | done | `job61c_fig.py`; `paper_v2/fig_array_sizes_fraction.{png,pdf}`, `fig_array_sizes_collapse.{png,pdf}` | largest difference in R between two arrays at the same binaries per pulsar: 0.015 (34 against 135 pulsars, at 4.0 per pulsar); 270 against 540: 0.0025 |
| 5d | **not run** (needs cronus's sky 100) | `job68_deep.py` written, never executed | — |

Image copies: `~/pulsar_dist_paper_plots/` (8 files).

## Part 6 answers

See the final report of the session (30 Nov). In short: (1) `job58a_heatmap.py`: each source gets f log-uniform in 2-30 nHz and cos(mu) uniform in (-0.9, 0.9), wavenumber kappa = 2 pi f (1 - cos mu)/c rounded to the FFT grid, peak spacing 2 pi/kappa (0.17 to 49 pc); S(L) = (2/P) sum Re(z_k e^{-i kappa_k L}) - L^2/(2 sigma_d^2), P = (1-beta)/beta; truth drawn on the grid from the prior N(0, sigma_d) cut at +-3 sigma_d, prior centre fixed at 0; right = tallest peak within 0.25 pc; every source of a cell has exactly the same share. (2) 45 yr. (3) Not in any tracked file; needs the 45-yr run with `JOB66_DIAGALL=1`.

## State at 03:15

Nothing running. Staged on `MM_accre`: the path change (210 files), `accre_port_paths.py`, `accre_env.sh`, `accre_jobs/`, this file, the Job 48c / 61b / 61c / 68 scripts, the 5a-5c figures, tables and result files. Not staged: `accre_logs/`, `job66_data/holo_ng15_ACCRE_not_cronus/`.
