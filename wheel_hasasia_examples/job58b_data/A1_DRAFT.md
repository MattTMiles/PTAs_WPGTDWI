# JOB 58b / A1 — ipta_array.csv (135 pulsars) — DRAFT

Table `PAPER_figures/ipta_array.csv` (135 rows), script `job58b_array.py`, log `job58b_logs/array.log`.

## Par files — the instructions do not match the machine
- **No `*_tdb.par` directory covers the 135.** Every one holds the same 83 MeerKAT pulsars. Used `/home/mattm/projects/HSYMT_dump/partim_real/tdb` (byte-identical to `HSYMT_backup/partim_real/tdb`): `fake_pta_maker.py` line 24 points at `HSYMT/partim_real/tdb/`, so it is this project's own copy.
- Release: MPTA 6-yr (internal, repo mpta-gw/mpta-6yr, unpublished). MJD 58526–60838, DE440, TT(BIPM2024), TDB; PINT 1.1.3 re-fits written 2025-08-15. PX differs slightly from the collaboration tempo2 files (J1909: 0.952±0.017 here, 0.960±0.016 there).
- These 83 files carry **no noise model**; reduced chi2 median 1.2, above 2 for 16 (J1909: 32). Their PX errors are probably too small for those 16. A noise-refit set exists (`mpta-6yr/data/fifth_pass/32ch_tdb_noise_refit`, 72 files), not used.
- Other 52, first hit wins: NANOGrav 15-yr v2.1.0 narrowband (36); EPTA DR2full (1: J0751+1807); **NANOGrav 20-yr working files, unreleased** (4: J0154+1833, J0218+4232, J0732+2314, J2022+2534 — all end on rule 4, so only position and DM come from them); IPTA MDC1 simulated pars, position only (2: J0621+1002, J2019+2425; DM from ATNF).
- **No par file anywhere (9):** J0034-0534, J0824+0028, J1327+3423, J1513-2550, J1518+4904, J1710+4923, J1745-0952, J2055+3829, J2205+6012. Position and DM taken from ATNF psrcat v2.9.0 (psrqpy 1.3.3 cache) — a substitution, marked `NONE (...)` in `par_file`. J1518+4904 is rule 1; the other 8 are rule 4.
- Name mappings: B1855+09→J1857+0943, B1937+21→J1939+2134, B1953+29→J1955+2908 (NG15 combined files, not the ao/gbt splits).
- Positions: 86 RAJ/DECJ, 40 ELONG/ELAT (IERS2010), 9 ATNF; all 135 present. Median offset from ATNF 0.04". Three differ by 6–10 arcmin (J0636-3044, J1652-4838, J1705-1903) because ATNF holds coarse discovery positions; the par value for J1705 matches the PPTA par.

## Pulsars by rule
rule 1: 40 · rule 2: 17 · rule 3: 24 · rule 4: 54.

## sigma_d (pc)
| set | min | 10th pct | median | ≤0.3 | ≤1 | ≤3 | ≤10 | ≤30 |
|---|---|---|---|---|---|---|---|---|
| ipta_array (135) | 0.11 | 27.9 | 231.9 | 1 | 2 | 3 | 5 | 14 |
| checked table alone (57) | 0.11 | 13.3 | 164.8 | 1 | 2 | 3 | 5 | 11 |
| job45 census (86) | 1.0 | 30.6 | 242.4 | 0 | 1 | 2 | 3 | 8 |

## Par-file parallax implying sigma_d < 10 pc (3)
- J0437-4715: 6.754±0.120 mas → 148.1±2.6 pc (table 156.96±0.11 kept; par is 3.4 sigma low)
- J1744-1134: 2.567±0.024 mas → 389.6±3.7 pc (adopted, rule 2; table 387.6±4.5)
- J2222-0137: 3.490±0.072 mas → 286.6±5.9 pc (table 268.6±0.97 kept; par is 3.0 sigma high)

## Tensions (par tighter, > 2 sigma away; table kept)
- J1455-3330: table 769±60, par 588±46 (2.4 sigma)
- J1603-7202: table 3400±500, par 1457±432 (2.9 sigma)
- J1614-2230: table 769±54, par 626±21 (2.5 sigma)
- J2241-5236: table 1042±43, par 1322±28 (5.4 sigma)
The table's own TENSION rows (J1713+0747, J1600-3053) did not trigger: their par values are not tighter.

## Rule 2
- Agreeing and tighter (8): J1216-6410, J1327-0755, J1545-4550, J1744-1134, J1801-1417, J1832-0836, J1918-0642, J2124-3358.
- `MPTA-par-supersedes` replaced (9): J0125-2327, J0614-3329, J0636-3044, J1629-6902, J1652-4838, J1757-5322, J1811-2405, J1946-5403, J2322-2650. **J1811-2405 moves 1389±302 → 2479±260 pc (2.7 sigma)**; no agreement test applies to these rows.
- Not replaced, par not tighter (6): J1125-6014, J1421-4409, J1446-4701, J1658-5324, J1933-6211, J2322+2057.

## DM distances
- pygedm 3.3.0, `dm_to_dist` with `method='ymw16'` and `'ne2001'`. `pip install --target` failed (setuptools metadata error), so it lives in a private conda prefix `job58b_data/gedm_env` (python 3.10, conda-forge) and is called as a subprocess. One import shim: `scipy.integrate.simps = simpson`, needed only by pygedm's halo module.
- Agrees with ATNF DIST_DM (YMW16) within 3% and DIST_DM1 (NE2001) within 10% wherever the DM matches; only J1125+7819 differs (NG15 DM 11.22 vs ATNF 12.03).

## Blanks and column meanings
- white_rms_us blank 47 (NG15 pars have no TRES); tspan_yr and n_toa blank 11 (9 ATNF + 2 MDC1).
- red_noise_flag: 1 = red-noise parameters present (12), 0 = noise model without a red term (29), blank = no noise model in the file (94, including all 83 MPTA).
- white_rms_us is TRES, the total post-fit rms, not a white-noise-only rms.
- Positions are at each file's POSEPOCH; no proper-motion propagation.
