# GPU port of the joint fit — report (2026-11-25)

All numbers below were measured today on holodeck skies 100–119 (run "main", 45 yr, arm list "full" unless stated)
and natural sky 100. No existing file was edited, nothing was committed or staged.

## 1. Answer first

| Mode (`gpuport_run.py … MODE`) | What runs on the GPU | Result compared with the CPU | Time per holodeck sky, joint pass, 1 worker | Safe for the paper runs? |
|---|---|---|---|---|
| `cpu` | nothing (Joint54) | identical, bit for bit (sky 104 checked) | 598–707 s with the CPUs as busy as today; ~215 s on a free core (earlier figure) | reference |
| `gpu` | the joint fit only | every stored value identical bit for bit, except the margins `m\|…`, which differ at rounding level (largest 2e-11). 0 of 36,656 flags differ (4 skies) | 59–65 s at machine load 22–25; 277–300 s at load 33 (the CPU collector is then 205–250 s of it) | **Yes** |
| `gpu2` | the joint fit + the collector's three sinc sums | joint-fit outputs as `gpu`. Three collector quantities (`i\|on\|all\|oracle`, `i\|off\|all\|oracle`, sky-info `share_off`) differ by up to 4.5e-6 (relative) | 15 s at load ~25; 24–35 s at load ~32 | Yes for every joint-fit result; the three collector quantities change in the 6th digit |
| `gpu2 … stat` | also the ranking pass with the GPU collector | ranking values differ by up to 3.3e-6; rank order identical on 13 of 13 skies checked, **but a swap of two near-tied ranks is possible** (see 4.4) | ranking 12–16 s + joint as `gpu2` | **Not bit-safe.** Keep the CPU ranking parts for the paper, or accept the caveat |

The GPU can help, but only fully if the collector's own sums go to the GPU too: with the fit alone on the GPU the
collector (which stays on one CPU core) is 85–90 % of what is left.

## 2. Profile (CPU, 1 core, machine load average 28–34 on 24 cores, so all CPU times are under contention)

Holodeck sky 100, "full": 79 pulsars, 6,794 arm fits (86 per pulsar), FFT lengths 2^15 (51 % of fits) to 2^20 on this sky
(2^22 occurs on other skies), up to 751 known sources.

| Part | Holodeck "full" joint pass | Holodeck "small" joint pass | Natural sky 100, job54_test arms |
|---|---|---|---|
| Wall time | 597.6 s | 357.8 s | 254.0 s |
| Collector outside the hook | 159.9 s (26.8 %) | 179.7 s (50.2 %) | 24.5 s (9.7 %) |
| Hook, total | 437.7 s (73.2 %) | 178.1 s (49.8 %) | 229.5 s (90.3 %) |
| – `build` (sinc leakage sums) | 132.1 s (22.1 %) | 151.4 s (42.3 %) | 18.1 s (7.1 %) |
| – FFT | 84.8 s (14.2 %) | 13.0 s (3.6 %) | 38.0 s (14.9 %) |
| – Gram matrix: scatter (bincount) | 74.9 s (12.5 %) | 5.4 s (1.5 %) | 58.4 s (23.0 %) |
| – Gram matrix: phase factors | 71.0 s (11.9 %) | 0.0 s | 81.0 s (31.9 %) |
| – buffer + scatter of the weights | 43.3 s (7.3 %) | 6.3 s (1.8 %) | 18.6 s (7.3 %) |
| – Gram matrix: matrix product | 18.2 s (3.1 %) | 0.1 s | 8.3 s (3.3 %) |
| – `phasors` | 4.7 s (0.8 %) | 0.6 s | 3.2 s (1.2 %) |
| – weights product, `setup`, `grid` | 2.5 s (0.4 %) | 0.4 s | 1.1 s (0.4 %) |
| – arg-max, runner-up, diagnostics (remainder) | 6.2 s (1.0 %) | 0.9 s | 2.8 s (1.1 %) |

Ranking pass (`Stat52`), holodeck sky 100: 155.6 s, of which the hook is 0.1 s — it is all collector.
So for the joint pass a GPU port of the fit alone cannot give more than 1/0.268 = 3.7x ("full") or 2.0x ("small"),
and nothing at all for the ranking pass. Per sky, both passes together: 753 s, hook 58 %, collector 42 %.

## 3. What was ported

Files (all new): `gpuport_common.py` (class `JointGPU`, `collect_gpu`, helpers), `gpuport_run.py` (driver for the joint stage),
`gpuport_validate.py`, `gpuport_compare.py`, `gpuport_profile.py`, `gpuport_collect_test.py`, `gpuport_hookprof.py`;
data in `gpuport_data/`, logs in `gpuport_logs/`.

* `JointGPU(rank, arms, diag, sig_arms, sigs, randph)` — same constructor and the same output keys as `Joint54`.
  On the GPU (CuPy, float64/complex128): the sinc leakage sums over the non-candidate sources in `build`; per arm the weights,
  the Gram matrix and its phase factors, the scatter into the FFT buffer (float64 atomic adds, the same sums as `np.bincount`),
  the FFT, the prior, the arg-max and the runner-up. All arms of a pulsar that share a grid are sent and read back together.
  Unchanged NumPy code from `job54_common` is called for `phasors`, `setup` and the diagnostics block (copied verbatim).
  All random draws are on the CPU with the same `np.random.default_rng` calls in the same order.
* `collect_gpu` — `job50_common.collect50` with its three sinc field sums (`gEt`, `gE8`, `gPg`) on the GPU. It is generated
  from the current source text of `collect50` at first use (three loops replaced), so it follows any edit of `job50_common.py`;
  if one of those three loops is edited it stops with an error instead of running stale code.
* Default off: nothing in the production scripts imports these files.

## 4. Validation

### 4.1 Natural sky 100, arm list and reference of `job54_test.py`
* Against the Job 53 file: flags equal for 79/79 pulsars in all 16 arms present there (1,264 flags); largest margin difference 5.7e-14.
* Against a CPU `Joint54` run made today (all 28 arms, all keys): 2,212 of 2,212 flags equal; `Lh` identical; margins: largest
  difference 3.6e-11 absolute, 1.9e-11 relative; every diagnostic array (`d_*`, `b_*`) identical bit for bit.

### 4.2 Holodeck, `arms_cfg("full")`, mode `gpu`, against the production parts `job57_data/parts_main_T45/joint_XXX.pkl`
(My copy of the `job57_run.work` call pattern, run with `Joint54`, reproduces production bit for bit: skies 100 and 104.)

| Skies | Records | Flags compared | Flags that differ | Largest margin difference | Everything else (`Lh`, `Kfin`, `Kco`, `d_*`, `b_*`, collector fields, sky info) |
|---|---|---|---|---|---|
| 100–103 (2 workers) | 316 | 36,656 | **0** | 2.0e-11 absolute | identical bit for bit |

The largest *relative* margin difference is 1.3e-8, on a margin of 5e-8 (absolute difference 7e-16); for margins above 1e-3 the
largest relative difference is 7e-11. No arg-max tie had to be explained. Skies 102 and 103 include grids of 2^22 points.

### 4.3 Mode `gpu2` (collector sums on the GPU too)
* Sky 100, "full" and "small", with the production ranking part: 0 flags differ (8,611 and 869 `w|` flags, 158 `wb|` flags);
  margins as above (6.8e-13); `i|…` differs by up to 3.9e-6 relative, sky-info `share_off` by up to 3.5e-6; all else identical.
* Skies 108–119 with the ranking also from the GPU collector: 948 records, 110,047 flags compared, **0 differ**; margins: largest
  difference 1.8e-11; only `i|…` (4.5e-6) and `share_off` differ.

### 4.4 Ranking pass with the GPU collector (`stat`)
* 13 skies (100, 108–119): candidate lists identical, rank order by `arr_opt` identical, `det`/`detopt` counts identical;
  `arr_opt`/`arr_bg` differ by up to 3.3e-6 relative.
* Why it is not exact: two of the collector's sums are float32 in `collect50`; the CPU and the GPU sine functions differ in the
  last float32 bit, and the difference is amplified where a loud source is subtracted from the field.
* Risk: in the 200 production ranking parts, 91 skies have at least one pair of neighbouring ranks closer than 3.3e-6 (111 pairs).
  None swapped in the 13 skies checked, but a swap cannot be excluded. A swap changes only arms whose known set ends exactly
  between those two sources. No value lies within 3.3e-6 of the detection threshold 3 on any of the 200 skies.

### 4.5 Run-to-run
The GPU result is not bit-reproducible from run to run: the scatter uses atomic adds, whose order varies. Two runs of the same sky:
flags identical, margins differ by up to 3.6e-12.

## 5. Speed and memory

CPU times depend strongly on how busy the machine is (load average moved between 21 and 35 during the tests), so each row says
when it was taken. "Same time" means the two runs overlapped.

| Case | CPU (1 core) | GPU (1 worker) | Speed-up |
|---|---|---|---|
| Hook only, holodeck "full" sky 100 | 437.7 s (load ~30) | 8.2 s (load ~25); 12–19 s (load ~32) | 23–53x |
| Hook only, holodeck "small" sky 100 | 178.1 s (load ~33) | 3.6 s (load ~25) | ~50x |
| Hook only, natural sky 100 | 229.5 s (load ~30) | 6.5 s (load ~25) | ~35x |
| Joint pass "full", mode `gpu` | 597.6 s (sky 100, load ~30) | 276.8 s (sky 100, load ~33, earlier code version, hook 71 s) | 2.2x |
| Joint pass "full", mode `gpu` | ~215 s (free core, earlier figure) | 59–65 s (skies 100–103, load 22–25) | ~3.4x |
| Joint pass "full", mode `gpu2`, same time | 707 s (sky 104, load ~32) | 24–35 s (skies 108–111, load ~32) | 20–29x |
| Joint pass "full", mode `gpu2` | ~215 s (free core, earlier figure) | 15.3 s (sky 100, load ~25) | ~14x |
| Joint pass "small", mode `gpu2` | 357.8 s (load ~33) | 10.6 s (load ~25) | ~34x |
| Joint pass "small", mode `gpu` | 357.8 s (load ~33) | 194.3 s (load ~33) | 1.8x |
| Ranking pass | 155.6 s (load ~30) | 12–16 s (load ~32) | ~11x |
| Natural sky 100, joint, mode `gpu` | 254.0 s (load ~30) | 24.0 s (load ~25) | ~10x |

Throughput of the whole chain per sky (ranking + joint "full", mode `gpu2 … stat`, load ~32):

| Workers | Wall per sky | Skies per hour | GPU memory |
|---|---|---|---|
| 1 | 41.1 s | 88 | 0.6–1.0 GB |
| 2 | 19.1 s | 188 | up to 1,028 MiB per worker (nvidia-smi), about 2.1 GB together |
| 4 | not run (my CPU allowance was 2 cores) | — | expected about 4 GB |

Two workers sharing the card scale fully (2.15x): the GPU itself is far from busy, each worker is limited by its own CPU core.
For comparison, the CPU production chain needs about 753 s per sky per core at today's load, i.e. 20 workers give about 95 skies
per hour. GPU memory: CuPy pool peak 224–613 MiB (limit set to 6 GB, never preallocated, unused blocks freed after every
pulsar); 590–1,030 MiB per process in nvidia-smi including the CUDA context.

## 6. Recommended recipe

```
cd /home/mattm/projects/HSYMT/wheel_hasasia_examples
# joint stage only, CPU ranking parts from job57_data/parts_<VAR>_<CONFIG>/ (read-only), output in gpuport_data/parts_<VAR>_<CONFIG>_<MODE>/
JOB57_VAR=main /home/mattm/venvs/wheelgpu/bin/python gpuport_run.py 2 T45 100 300 gpu2      # or: gpu
# check any finished part against CPU parts:
python gpuport_compare.py gpuport_data/parts_main_T45_gpu2 job57_data/parts_main_T45
```
* Paper runs, strict: mode `gpu` — everything identical except margins at 1e-11. Expect about 1 minute per sky per worker when
  cores are free (about 60 skies per hour per worker), 4–5 minutes when they are as busy as today.
* Paper runs, fast: mode `gpu2` with the existing CPU ranking parts — about 100–170 skies per hour per worker ("full"), more
  for "small". Accept that `i|…` and `share_off` change in the 6th digit.
* Workers: 2 tested. Each needs one CPU core and about 1 GB of GPU memory; 4 should fit well under 8 GB but was not run.
* To write straight into a production directory set `GPUPORT_OUT=job57_data/parts_<VAR>_<CONFIG>`; existing files are skipped.
  I did not do this.
* Start-up (loading the machine) took 170–250 s per launch today.

## 7. Environment created (nothing existing was modified)

```
mkdir -p /home/mattm/venvs
/home/mattm/miniforge3/envs/discotech/bin/python -m venv --system-site-packages /home/mattm/venvs/wheelgpu
/home/mattm/venvs/wheelgpu/bin/python -m pip install cupy-cuda12x        # installed cupy-cuda12x 14.2.0 only (298 MB)
```
* The venv sees discotech's packages (numpy 2.4.2, scipy, hasasia) and adds only CuPy. CuPy also created its kernel cache
  `~/.cupy/` (2 MB).
* discotech holds CUDA 12 and CUDA 13 libraries side by side (the torch in it is built for CUDA 13 and cannot use the 550 driver).
  CuPy would pick the CUDA 13 compiler and crash, so `gpuport_common.preload()` loads the CUDA 12 libraries by path and redirects
  CuPy's header lookup to the CUDA 12 headers, inside the running process only. It must be called before the machine is loaded;
  the scripts do this. This is the fragile part of the setup: an update of the CUDA wheels in discotech can break it (it fails
  loudly, with a crash or a compile error, not with wrong numbers).

## 8. What is NOT validated

* Spans other than 45 yr, the arm lists "span" and "heavy", variants other than "main" (`legacy`, `s07`, `s14`, `raw`, `heavy`,
  `nat`, `natr`): they use the same code paths but were not run.
* Grids on the "capped" branch (more than 2^22 points needed, step enlarged): did not occur in any pulsar tested. Grids of exactly
  2^22 points did occur and agree.
* `diag=False`; more than 2 workers; `GPUPORT_FREE=sky` (keeps the pool between pulsars; a switch I added but did not run).
* Mode `gpu` was compared on 4 holodeck skies, `gpu2` on 13, not on all 200.
* The rank-swap risk of the GPU ranking pass (4.4) is estimated, not measured on all skies.

## 9. Everything that changes results

1. Margins `m|…`: rounding level (largest 2e-11 absolute seen), all GPU modes; not bit-reproducible run to run (4.5).
2. Mode `gpu2`: `i|on|all|oracle`, `i|off|all|oracle` and sky-info `share_off` differ by up to 4.5e-6 relative. The `wb|…` flags
   depend on the same sums and could flip in principle; 0 of 2,054 did.
3. `gpu2 … stat`: ranking values differ by up to 3.3e-6; near-tied ranks can swap (4.4).
4. Nothing else: flags `w|…`, `Lh|…`, `Kfin`, `Kco`, all `d_*` and `b_*` arrays, `ndet`, `ndopt` were identical in every comparison.
