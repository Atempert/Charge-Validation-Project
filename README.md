# KSC EFM Charge Retrieval: Koshak et al. (2007) two-charge model vs. IAT tower charge

MATLAB implementation of the Koshak et al. (2007, *J. Atmos. Oceanic Technol.*, vol. 24, Nov 2007) charge-retrieval
method for the Kennedy Space Center / Cape Canaveral Space Force Station (KSC-ER, CCSFS) electric field mill (EFM)
network, used to compare retrieved flash charge against the charge measured at the Instrumented Airborne
Tower (IAT) for triggered/attached cloud-to-ground (CG) strokes.

`run_KSC_Runs1to4.m` solves **Runs 1-4** for one flash and one (pre, post) window, with no sweeps.
The retrieval itself is `src/retrieve_charges_standalone.m`.

---

## 1. Background

### 1.1 What is retrieved

A lightning flash changes the electric field at the ground. At each field mill *i* the observable is

    dE_i = E_after_i - E_before_i          (V/m)

The retrieval finds the charge configuration **moved by the flash** (not the ambient cloud charge) that best
explains the network pattern of dE. The model (Koshak et al. 2007, Eq. 3) is two point charges over a perfectly
conducting ground plane (image charges included):

    dE_i = -[ Q1 z1 / (2 pi eps0 R1_i^3) + Q2 z2 / (2 pi eps0 R2_i^3) ],   R_k,i^2 = (X_i - x_k)^2 + (Y_i - y_k)^2 + z_k^2

Unknowns: (x, y, z, Q) for each of the two charges, 8 parameters in total. For a CG flash the first charge is the
**N region** (negative, main negative charge layer, higher altitude) and the second is the **P region** (positive,
lower positive charge region, LPCR, lower altitude). The IAT-attached CG lowers negative charge to ground, so the
net retrieved charge `Q_N + Q_P` is compared with the tower charge.

### 1.2 The three-stage pipeline (all inside `retrieve_charges_standalone.m`)

| Stage | Method | Free parameters | Role |
|---|---|---|---|
| 1. **OFM** (Optimal Field Method, Koshak Eqs. 17-20) | analytic monopole solve from the `|dE|^(-2/3)` linearisation; N region first, then P region on the residual | 4 + 4 | Fast seed. Fails (by design) when dE is of mixed polarity |
| 2. **DR** (Dimensional Reduction, Eqs. 23-25) | 4-parameter multi-start `fmincon` (SQP) over the N source; the P source is eliminated by an OFM solve on the residual, then a P-region polish | 4 | Seed for JOINT |
| 3. **JOINT** | 8-parameter `fmincon` (SQP) on the full two-charge model, with constraints `|Q_P|/|Q_N| <= Q_ratio_max` and `z_N - z_P >= Min_z_separation` (CG) | 8 | **The reported solution** |

Starts for JOINT: the DR solution (3 variants), the best node of a 4^4 x 3^2 x 3^2 grid, plus
`JOINT_Extra_Starts_N` spread starts (Latin hypercube + farthest-point selection, fixed seed) across the whole
feasible box. The lowest-chi-square feasible result is kept.

### 1.3 Error model and chi-square

* `sigma_i = max(0.10 |dE_i|, 0.01 RMS(dE))`: 10 % error on each mill (Koshak Sec. 2) with a 1 % RMS floor for numerical safety.
* `chi2_red = sum[(E_model_i - dE_i)/sigma_i]^2 / (m - n)` (Koshak Eq. 1) with `m` = number of mills used and
  **n = 8 for JOINT**, **n = 4 for DR**. All JOINT chi-square values reported by this code use DOF = m - 8.
* Because `sigma_i` scales with `|dE_i|`, chi-square is a **ranking heuristic, not a calibrated likelihood**. Do not interpret it as a goodness-of-fit probability.

### 1.4 Known limitations (read before interpreting a result)

* **Non-uniqueness.** A network of surface field mills constrains a two-charge configuration only weakly; several
  (position, charge) combinations give similar chi-square. Results that sit on a box edge (z on a z-box bound,
  `Q_N` at `-Q_max`, `|Q_P|/|Q_N|` at the cap) are **constraint-limited**, not free minima. Report them as such.
* **DR is not reported.** In this data set DR frequently hits the `-100 C` cap and the domain edges; only OFM/DR seeds and the JOINT solution are saved.
* **Mixed-polarity dE** (typical of near-field IAT strokes) makes OFM fail; JOINT then relies on DR/grid/spread starts.
* **Window choice matters.** Multi-stroke flashes (e.g. 6/6/22 F1, 6/20/23 F2) change the answer by tens of percent depending on whether earlier strokes' field changes are inside the pre/post window. The window is a scientific decision, not a code setting; document it for every flash.
* The tower charge for multi-stroke flashes is a combined total unless the stroke is isolated.

---

## 2. Run definitions

All four runs are JOINT retrievals with the same error model, `Q_max`, ratio cap and starts; only the search box changes.

| Run | z boxes | x,y boxes (N and P) | Purpose |
|---|---|---|---|
| **1** | Fixed: N 5000-8000 m, P 1000-6000 m | Unlimited (full network domain x `Domain_Expansion`) | Baseline, closest to the published setup |
| **2** | Same fixed z boxes | N and P within **IAT +/- 15 km** | Adds the horizontal prior (CG attached at the tower) |
| **3** | **Sounding-based**: P = [0 C, -10 C minus 800 m], N = [-10 C plus 800 m, -20 C] | IAT +/- 15 km (N and P) | Physically placed charge layers (KSC morning sounding) |
| **4** | Same as Run 3 | **N centred on the radar max-dBZ point at -20 C** (+/- 15 km); P stays IAT +/- 15 km | Places the N region under the strongest echo |

If the radar box does not move the optimum, Run 4 equals Run 3 (it does for 6/6/22 F1).

> **Verify before publishing:** the Run 1/2 fixed z boxes (`Fixed_N_z`, `Fixed_P_z`) are taken from the Level 1/2
> definitions in the flowchart/handoff notes; the original Run 1/2 logs' exact `Q_max`, ratio cap and number of
> spread starts were not found in a surviving script. They are set to the Run 3/4 values here. Confirm against the Run 1/2 logs.

---

## 3. Repository layout

```
.
|- README.md                     this file
|- CHANGELOG.md                  version history (update on every behavioural change)
|- CLAUDE.md                     notes for Claude Code sessions (conventions, do/don't)
|- run_KSC_Runs1to4.m            single-flash driver: settings, run loop, summary -> log, CSV, MAT
|- checks/                       one-off verification scripts (e.g. legacy Run 2 check)
|- src/
|   |- retrieve_charges_standalone.m   retrieval entry point (~170 lines): calls the pieces below in order
|   |- parse_retrieval_options.m       option defaults/required options -> cfg
|   |- build_retrieval_problem.m       active mills, delta-E, geometry, error model, search domain -> prob
|   |- run_OFM_stages.m                OFM stage 1 (N) and 2 (P on residual)
|   |- run_DR_stage.m                  DR multi-start (seed only, DOF m-4)
|   |- run_JOINT_stage.m               JOINT 8-parameter refinement (reported solution, DOF m-8)
|   |- Charge_Solver_OFM, Kernel_Constructor, OFM_residual_solver   OFM stage
|   |- DR_chi_square, fast_linear_ls, polish_P_region               DR stage
|   |- spread_starts_JOINT, log_fmincon_exit, fmincon_reason,
|   |  fmincon_exit_summary                                         JOINT stage + fmincon logging
|   |- EFM_E_Values_1_charge, EFM_E_Values_2_charges, compute_chi_square   forward model and chi-square
|   |- ksc_mill_registry, parse_mill_input, get_opt, ternary_str    mill registry, input parsing, small helpers
|   |- get_repo_version.m        version string for the results-log header
|   |- latlon2local.m            WGS84 -> local ENU (rebuild of the original built-in; validated to <1 m)
|   |- flash_reference_data.m    per-flash sounding heights + radar max-dBZ point
|   |- load_efield_ts.m          read one EFM sample from the 50 Hz CSV
|   |- parse_timestamps.m        CSV timestamp column -> UTC datetime
|   |- apply_force_exclude.m     null mills chosen in Force_Exclude_Mills
|   `- log_write.m               console + log-file writer
|- data/                         (git-ignored) EFM CSVs, soundings, radar products
|- results/                      (git-ignored) logs, CSV, MAT written by the driver
`- .gitignore
```

### Dependencies

* MATLAB (datetime, table, `detectImportOptions`; developed on a recent release) with the **Optimization Toolbox** (`fmincon`, SQP).
* **`latlon2local(lat, lon, alt, origin) -> [x_m, y_m, z_m]`** (in `src/`): lat/lon to local Cartesian (origin = SW corner of the network `[28.2955560, -80.9352780, 0]`). It is a self-contained rebuild of the MATLAB built-in originally used. The driver prints the IAT local coordinates and warns if they are not within 100 m of the value logged for 6/6/22 (about x = 27240 m, y = 24717 m), which catches a different `latlon2local` implementation.

---

## 4. Input data

### 4.1 EFM CSV (50 Hz)

One timestamp column and one column per mill:

```
Timestamp,FM01,FM02,FM04,...,FM35
2022-06-06 17:15:07.000,12.3,-4.1,...
```

* Column header `Timestamp` (change `Xlsx_timestamp_col` if different), format `yyyy-MM-dd HH:mm:ss.SSS`, **UTC**, 20 ms spacing.
* Mill columns are named `FMnn` (case-insensitive); V/m; empty/NaN = no reading. FM03 never existed.
* The pre/post samples are the CSV rows nearest `Stroke_Time -/+ offset`, within half a sample (10 ms).
* **Clock offset.** The EFM 50 Hz clock is offset from NLDN/UTC by a flash-dependent amount (about 0.97-1.08 s for most flashes; +10.000 s for 8/11/26). `Stroke_Time` must be on the **EFM clock**, i.e. NLDN time plus the offset.

### 4.2 Per-flash reference data

Set `Flash_ID`; sounding heights (0, -10, -20 C) and the radar max-dBZ@-20 C lat/lon come from `src/flash_reference_data.m` (values from `KSC_Strike_Data.xlsx` and `sounding_freezing_levels.py`, as of 2026-10-08). Currently populated: 20180809 F1, 20190726 F1, 20220606 F1, 20220618 F1, 20230620 F1/F2, 20230808 F1/F2, 20260811 F1, 20260905 F1. A new flash needs a new row; a NaN stops the run.

### 4.3 Tower charge

`Exp_Charge_Manual_C` is the IAT charge, stored negative for negative CG. It only enters the percent column.

---

## 5. How to run

1. Clone the repository and open MATLAB in the repo root.
2. (`latlon2local.m` is already in `src/`.)
3. Edit the **SETTINGS** block at the top of `run_KSC_Runs1to4.m`:
   * `Flash_ID`, `Stroke_Time` (EFM clock, UTC), `Pre_Offset_ms`, `Post_Offset_ms`
   * `EFM_csv_path`, `Exp_Charge_Manual_C`, `Force_Exclude_Mills` (document any exclusion)
   * `Runs_To_Run` (default `[1 2 3 4]`)
   * `LPCR_Max_Fraction` (0.50 = Run 5/email convention; 0.20 in older v3 logs), `JOINT_Extra_Starts_N` (10 reproduces the 2026-11 6/6/22 logs; 50 used later), `Radar_R_max_m` (15 km placeholder)
4. Run the script. One flash and one window per execution.

### 5.1 Outputs (in `results/`, prefix `<timestamp>_<Flash_ID>_Runs1to4`)

| File | Content |
|---|---|
| `_log.txt` | Full log (header line `Script` records the repo version from `git describe`; falls back to the CHANGELOG version on a ZIP download): active mills, excluded mills, domains, OFM/DR/JOINT stages, every `fmincon` exit (`Log_Fmincon_Exits`), per-run result lines, summary table |
| `_summary.csv` | One row per run: `m`, `Q_N`, `Q_P`, `Q_total`, `chi2_red` (m-8), `ratio_PN`, `pct_vs_tower`, positions, `Flash_ID`, `pre_ms`, `post_ms`, `tower_C`, `repo_version` |
| `_results.mat` | `rows`, `T`, and `all_ret{1..4}` (the full `retrieve_charges_standalone` result structs: OFM/DR/JOINT parameters, per-mill chi-square, mill positions), options used |

Summary line format: `Q_N`, `Q_P` in C, `pct = (|Q_N+Q_P| - |Q_tower|)/|Q_tower| x 100`, negative = underestimate.

### 5.2 Reference result for regression testing

6/6/22 F1, `Stroke_Time` 17:18:07.700, **pre -40 ms / post +40 ms**, tower -12.377 C, `LPCR_Max_Fraction` 0.50, 10 spread starts (MATLAB log 2026-11-23_19-00-20):

| Run | Q_N (C) | Q_P (C) | Total (C) | chi2_red (m-8) | m | vs tower |
|---|---|---|---|---|---|---|
| 1 | -10.5793 | +5.2896 | -5.2896 | 1.6060 | 29 | -57.3 % |
| 2 | -10.5793 | +5.2897 | -5.2897 | 1.6060 | 29 | -57.3 % |
| 3 | -7.9156 | +1.1011 | -6.8145 | 2.4509 | 29 | -44.9 % |
| 4 | same as Run 3 (to ~1e-6 C) | | | | | |

Runs 1-2 are from the 2026-12-04 MATLAB run of the repo driver (log `2026-12-04_11-57-38`; Runs 3-4 reproduced the 2026-11-23 values above). Pins to report: Runs 1/2 sit on the ratio cap (|Q_P|/|Q_N| = 0.500, so total = 0.5 Q_N); Runs 3/4 sit on the P-region lower z bound (z_P = 4595.4 m = 0 C level). Runs 1 and 2 find the same optimum (N at x=32019, y=23882 m, inside the IAT +/- 15 km box).

Because OFM attempts 2-100 use random noise, tiny differences are possible unless `Global_RNG_Seed` is set; the JOINT minimum should agree to the displayed precision when the same basin is found.

---

## 6. Using the code on a new flash: checklist

1. Establish the stroke time on the **EFM clock** (NLDN UTC + that day's offset) and confirm with the EFM time series.
2. Check for **preceding strokes**: choose `Pre_Offset_ms` so the pre sample is after the previous stroke's field change, and `Post_Offset_ms` so the post sample is before the next one. Document the choice.
3. Add the flash's sounding heights and radar point to `src/flash_reference_data.m`.
4. Inspect the log: mills used (`m`), excluded mills (NaN, zero dE, decommissioned), OFM validity, and the JOINT exit summary (`converged` vs `hit limit`).
5. Report pins: if z, `Q_N` or the ratio sit on a bound, say so.
6. Compare Runs 1-4 together; the spread across runs is the (non-)uniqueness of the retrieval for that flash.

---

## 7. Version control with git and Claude Code

```bash
git init
git add README.md CHANGELOG.md CLAUDE.md .gitignore run_KSC_Runs1to4.m src/
git commit -m "v1.0.0: no-sweep Runs 1-4 driver and cleaned retrieval function"
git branch -M main
git remote add origin <your GitHub URL>
git push -u origin main
```

Conventions that keep the science traceable:

* One behavioural change per commit; update `CHANGELOG.md` in the same commit.
* Tag the version used for any figure/table/paper number: `git tag v1.0.0`; record the tag in the results log header.
* Never commit raw data or `results/`; commit the **summary CSV** of anything published if it is small (remove it from `.gitignore` for that file only).
* Any change to the retrieval defaults, chi-square DOF, constraints or error model is a **breaking change**: bump the minor version and re-run the regression case in 5.2.

---

## 8. References

* Koshak, W. J., et al., 2007: charge retrieval of lightning from ground-based electric field mill networks. *J. Atmos. Oceanic Technol.*, 24 (November 2007). *Complete the author list, title and page range from `Koshak_etal_CHargeRetrieval_JTECH2007.pdf` before citing in the paper.*

---

## 9. Contact / provenance

Graduate research, Florida Institute of Technology (advisor Dr. Rassoul); collaborators Drs. Cummins, Nag, Eack.
The retrieval code evolved through the `v3 NoSweep` scripts (2026-10 to 2026-11); `v1.0.0` consolidates them into a single driver for Runs 1-4.
